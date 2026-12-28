# Known limitations and troubleshooting

## Known limitations

See `docs/AUDIT.md` section 3 for details. In short: completion/hang
detection in `auto_hotstart.py` is heuristic; monthly grouping spans whole
calendar months; ERA5/GloFAS have no extra pad day for the last group; a
corrupt-day run crossing a month boundary is not caught by the >3-day rule;
`setup_run` is duplicated between `schism`/`schism_wwm` and
`ufs_schism`/`ufs_schism_ww3`; the vendored TPXO code is unchanged. Build
templates track upstream branches (`master`, `feature/coastal_app`) by
default, so a rebuild after changing the recipe may pick up newer sources
(pin `ref` to avoid it); `--new-project` needs the repository checkout
(editable install); the `run_test` executable and (for UFS) modulefile names
are checked by `--check-fix` but only the WW3 and CICE `srun` executables are
rewritten by `setup_run`.

Found while running (Nov 2026):

- **`bctides.in` and SCHISM master.** Since SCHISM 9a53ad68 (17 Nov 2026,
  dynamic nodal factors) the first line of `bctides.in` is read as `nf_flag`
  (0 static, 1 dynamic nodal factors). `gen_bctides` now writes
  `0 !nf_flag (0: static nodal factors); <start date> UTC` there (static
  factors, as before; older SCHISM builds skip line 1). A `bctides.in` made
  before this change (first line a `!` comment) is rejected by a master build
  ("list-directed I/O syntax error, unit 31, bctides.in"): fix it with
  `sed -i '1s/^!/0 !nf_flag (0: static nodal factors); /' I{ID}_<group>/bctides.in`,
  or move `bctides.done` aside and re-run `gen_bctides`. Dynamic nodal factors
  (`nf_flag = 1`, a different file layout) are not offered yet.
- **Old-I/O combine and the 8 h QOS.** `combine_output11_MPI` combines one
  stack per rank: a stack's time grows with the number of variables written,
  not with the rank count. On the 200 m Alaska mesh a day of output with the
  3D extras (`iof_hydro` 20-24, 28) is ~72 GB and one week took 7.5-8+ h. The
  `nos-surge` QOS (`batch`, `windfall`) allows 8 h; `long` (16 h) is not
  available to the account. Turn off unneeded 3D outputs in UFS runs.
- **Ice models.** `ufs_schism_cice` builds public UFS-Coastal with one
  local CICE patch (`cice_coastal_snow.patch`: in coastal mode the CICE cap
  took snow only from negative `Faxa_rain`, so ERA5 snow reached the ice as
  rain); boundary restoring needs `BRY_<year>.nc` files the workflow does
  not make, and the first group starts ice free (or from a given CICE
  restart). In `schism_wwm_mice` WWM does not see the ice. Both ice models
  need the ice mask on meshes with land or intertidal nodes
  ([Ice mask](phases.md#ice-mask)).
- **WW3 in very shallow water.** With the PDLIB implicit scheme and
  implicit source terms (`IMPSOURCE = T` in `namelists.nml`, the template's
  setting until Dec 2026), WW3's source routine returns before the Miche-style
  depth limiter (`MLIM`), and depth-induced breaking alone did not hold the
  energy of large swell running onto very shallow nodes: on the Alaska mesh
  (coast clipped to 0 m, a western area clipped to 3 m) Hs grew to 1.5 x the
  water depth over hours of a February 2025 storm until WW3 crashed in
  `w3sin4` (segmentation fault). `IMPSOURCE = F` (explicit source terms) with
  `FMICHE = 0.8` (Hs at most 0.8 x depth) kept Hs/depth at 0.33 in the same
  storm at no measurable cost; the `ufs_schism_ww3` template now has both. `&UNST` and `&MISC` are read by `ww3_grid` and
  stored in `mod_def.ww3`: after changing them, move `fix/mod_def.ww3`,
  `ST4TABUHF2.bin` and `ww3_ESMFmesh.nc` aside and re-run `gen_ww3_mesh`.
- **Settings changed after preprocessing.** A run reads some files from its
  group's own copy in `I{ID}_<group>/` (`param.nml`, `fd_ufs.yaml`,
  `ufs.configure`, `ice_in`, `datm_in`, ...) and others through a link to
  `fix/` (`namelists.nml`, `mod_def.ww3`, `ice_mask.gr3`, the mesh files);
  `ls -l R{ID}_<group>/` shows which. An executable is copied into the run
  folder by `setup_run`: after a rebuild, copy the new one into the run
  folders of groups not yet run.

## Troubleshooting

| Symptom | Fix |
|---------|-----|
| `coho: command not found` | `pip install -e $WF` in `coho_main`, or `cd $WF; python -m coho ...` |
| `ncks` / `cdo` not found | activate `coho_main` or `module load nco cdo` |
| `import yaml` fails | `conda install -c conda-forge pyyaml python-dateutil` |
| Download "not a DTN" | run on the DTN, or `export ALLOW_NON_DTN=1` |
| `sbatch not found` | submit SLURM steps from a login node, not the DTN |
| `--only X` rejected | `X` belongs to another `--phase`; the message names it |
| Change to `chain_hotstart` / executable ignored | delete `R{ID}_*/setup_run.done` and re-run `setup_run` |
| `unreplaced placeholder` warning/error | a template key is missing from the Python substitutions; the message names the key |
| Download phase stops with failures | a gap that cannot be filled (the summary marks it): re-run the download; valid files are skipped |
| HYCOM stale-data warning | re-download that month |
| `gen_nudge` / `gen_3Dth` / `gen_hotstart` failed | the job log prints the utility's exit status, `fort.11` and the end of `fort.20`; a HYCOM day with holes or a changed land mask is caught by the download check |
| Build target failed | `M{ID}/logs/build_<target>.out` / `.err`; fix and re-run `--phase build` (finished targets are skipped) |
| `has local modifications` in the build step | the checkout under `build.source_root` is managed by the workflow; clean it or use another `source_root` |
| Compile of `gen_*`/combiner crashes or the run job stops on `stack` | the utilities need `ulimit -s unlimited` (the templates set it) |
| `plot_hycom_outputs` FAIL: `... constant (10)`/`(0)` | the boundary file holds the `outside_temp/sal` constants: every node was outside the HYCOM grid (longitude mismatch). Check the `Longitude check` lines printed before submitting `gen_3Dth`; fix `hycom_lon_shift` or the mesh/HYCOM convention, delete `gen_3Dth.done` and re-run |
| `Longitude check ... ERROR: no mesh node falls inside the HYCOM longitude range` | `fix/hgrid.ll` and the HYCOM download use different longitude conventions or boxes (`lon_reference`, `lon_min/lon_max`) |
| `ERROR: invalid mesh in fix/` (clockwise or zero-area elements), or SCHISM aborts with `Negative elem. areas` | regenerate the mesh with counter-clockwise elements (the workflow does not fix meshes), then redo `vgrid.in`, `partition.prop` and the property files; `python utils/check_mesh_orientation.py fix/hgrid.gr3 fix/hgrid.ll` checks a mesh by hand |
| `--check-fix` warns that `run_test` runs a different executable or modulefile | edit `fix/run_test` (or `executables:`) so they agree with the build |
| SCHISM stops at start-up: `list-directed I/O syntax error, unit 31, ... bctides.in` | a `bctides.in` made before the `nf_flag` change, run with a SCHISM master build: see Known limitations |
| `ERROR: setup settings must be in modelsetup.yaml ... found in domain.yaml` | the config comes from an older project: move the key (e.g. `estuary_depth_threshold`) to `modelsetup.yaml` |
| `sbatch: error: QOSMaxWallDurationPerJobLimit` / `Invalid qos specification` | the walltime exceeds the QOS limit (8 h for `batch`/`windfall`) or the account may not use that QOS (`sacctmgr show assoc user=$USER format=QOS%60`) |
| combine job ended `TIMEOUT`; `schout_N.nc.incomplete` files | the per-rank files are kept: shorten the job (fewer outputs) and re-run `submit_run`; if a combine did complete but was not recorded (monitor stopped), check the `schout_N.nc` sizes against an earlier group and `touch outputs/combine_output.done` before re-running |
| the terminal running `submit_run` disconnected | the SLURM jobs keep going; re-run the same `submit_run` command, it resumes from where the group is (completed model run -> combine, chain, next group) |
| UFS+CICE run: no `Fioi_meltw` in the cap object, or SCHISM gets no ice | the build lost `UFS_CICE` for the cap: see `compile_definitions` |
| next group aborts reading its hotstart (`mice_init: nc ...`, `init: nc time1`) and the earlier combine "COMPLETED" | `combine_hotstart7` stopped early (it exits 0) because its per-core files disappeared; `myout_cmb` in the earlier group's `outputs/` says `Input hot not there`. The monitor now waits for a running combine and checks the combined file before deleting the per-core files; update the monitors of an existing project with `utils/refresh_monitors.py`. A truncated hotstart whose per-core files are gone can only be remade by rerunning that group |
| Icepack abort `step_therm1` (MICE in `nonfatal_*`, CICE in `myout`): `zTin > Tmax` with salinity ~0, then an energy conservation error | ice on land or intertidal nodes of an unclipped mesh: make `fix/ice_mask.gr3` (`gen_ice_mask`), remake the CICE grid, rerun from the first group |
| WW3 segmentation fault in `w3sin4` after days of a storm | Hs above the water depth at very shallow nodes: see "WW3 in very shallow water" in [Known limitations](#known-limitations) |
| hundreds of GB of `PET*.ESMF_LogFile` in UFS run folders | an ESMF/NUOPC error at start (e.g. `Si_hi is not a StandardName`) makes `ESMF_LOGKIND_Multi_On_Error` write everything: fix the cause (`Si_hi` is in the template `fd_ufs.yaml`; existing groups read `I{ID}_<group>/fd_ufs.yaml`) |
| WW3 setup or first step: `AREA SMALLER ZERO IN PDLIB` | an element collapses in single precision (WW3 stores node coordinates as 4-byte reals): move the nodes apart or remake the mesh with a minimum edge length |
