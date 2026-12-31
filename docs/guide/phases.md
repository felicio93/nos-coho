# Steps by phase

## Steps by phase

Legend: **S** = schism, **2** = schism_2d, **W** = schism_wwm, **I** =
schism_mice (sea ice), **U** = ufs_schism, **R** = ufs_schism_ww3 (WW3),
**C** = ufs_schism_cice (CICE; also runs every U step); "all" includes 2D and I
unless noted.
Steps not valid for a model print `[N/A]`.

### Phase B: build (`--phase build`, first in `--phase all`)

| Step | Context | Models | Description |
|------|---------|--------|-------------|
| `build_executables` | login node + SLURM job per target | all | every target of `build.yaml` (skipped when up to date); `--only <target>` builds one |

### Ice mask

A mesh that is not clipped to a minimum depth includes land above MSL and
intertidal flats. SCHISM handles them with wetting and drying, but an ice
model there gets the surface salinity and temperature of nodes that are
mostly dry: the initial estuary salinity (`estuary_sal`, 0 psu) or a stale
value, and the ground temperature. The ice made from them is fresh, which the
mushy thermodynamics (`ktherm = 2`) cannot represent: Icepack resets its
enthalpy and later aborts (`zTin > Tmax`, energy conservation error). This
stopped UFS SCHISM+CICE on Gaea (M15, November 2024, day 26.7); MICE runs
the same Icepack checks and computed ice at the same nodes.

`gen_ice_mask` (setup) allows ice only where the node stays under water at
low tide: `depth > A + margin_m`, with `A` the sum of the TPXO9 elevation
amplitudes of the forced constituents at the node (an upper bound of the
lowest astronomical tide; TPXO land cells take the nearest ocean value). So
the cutoff follows the tide: about 5 m and more in Cook Inlet, about 1 m in
Norton Sound. `min_depth_m` sets a fixed minimum on top. Check
`fix/ice_mask.jpg` before running.

- MICE (`schism_mice`, `schism_wwm_mice`): the `mice_ice_mask` patch reads
  `ice_mask.gr3` (linked into every run folder), skips the ice
  thermodynamics at its 0 nodes and removes any ice there (initial, restart
  or advected) each ice step. Without the file every node may carry ice.
- CICE (`ufs_schism_cice`): `gen_cice_grid` makes the cells that are not
  mostly ice-allowed land in `kmt`; CICE then has no ice and no exchange
  there.

The hydrodynamics are not changed: tides, inundation and wetting and drying
at those nodes are as without ice.

### Setup (`--phase setup`, after the build in `--phase all`)

Once per project, in this order; settings in `modelsetup.yaml`.

| Step | Context | Models | Description |
|------|---------|--------|-------------|
| `gen_vgrid` | interactive | all but 2 | `fix/vgrid.in` from `hgrid.gr3` and the `vgrid:` block (see [modelsetup.yaml](configuration.md#modelsetupyaml)); an existing file is kept |
| `gen_partition` | interactive | S, 2, W | `fix/partition.prop` for `run_test`'s compute cores (`-n` minus the scribes, the last `srun` argument) with `bin/partition_offline.pl` in `M{ID}/partition_work/`; a matching file is kept, a stale one renamed `partition.prop.replaced_<time>`. `--check-fix` reports a `partition.prop` that does not match the mesh or the core count |
| `gen_constant_gr3` | interactive | S, 2, W | one-value property files from `constant_gr3` (2D: `manning.gr3`, `windrot_geo2proj.gr3`); existing files kept |
| `replicate_fix` | interactive | all but 2 | property files from another project or a folder of fix files covering this domain (e.g. STOFS-3D-Atlantic; mesh from `hgrid.ll`, `hgrid.gr3` or a property `.gr3`): property `.gr3` files (linear, incl. `drag`/`manning`/`rough`; `watertype` and `estuary` nearest) and `tvd.prop` (nearest element) interpolated from `replicate_from`, `station.in`/`source_*.csv` linked, job files copied if still the starter templates; `replicate_depth: true` also takes the source mesh's depths (off by default). Never overwrites; QA in `fix/replicate_fix.txt` |
| `gen_nudge_gr3` | interactive | all but 2 | `fix/TEM_nudge.gr3` + `SAL_nudge.gr3`: STOFS-3D-Atlantic / pyschism linear ramp from `1/(rnu_day*86400)` on the open boundary to 0 at `rlmax` (`nudge_gr3`; degrees, or great-circle km with `units: km`; settings per boundary with `per_boundary`); overlapping zones keep the largest value; existing files kept |
| `gen_estuary` | interactive | all but 2 | `fix/estuary.gr3` + `bin/gen_*_from_nc.in` |
| `gen_ice_mask` | interactive | I, C | `fix/ice_mask.gr3`: 1 where sea ice may exist, 0 at land and intertidal nodes (`depth > sum of the TPXO amplitudes of the tidal constituents + margin_m`; `ice_mask:` in `modelsetup.yaml`), plus `ice_mask_tide.gr3` (the amplitude sum) and `ice_mask.jpg`. Read by MICE (`mice_ice_mask` patch) and by `gen_cice_grid`. See [Ice mask](#ice-mask). Kept if present |
| `gen_wwmbnd` | interactive | W | `fix/wwmbnd.gr3` |
| `gen_ww3_mesh` | interactive + 1 SLURM job | R | once per project: `mesh.msh` (from `hgrid.ll`, same node numbering; each quad split into two triangles along its shorter diagonal, since WW3 reads triangles only and the coupling is node-based; every triangle checked for collapse in single precision), `mod_def.ww3` + `ST4TABUHF2.bin` (`ww3_grid` from the UFS build), `ww3_ESMFmesh.nc` (`ESMF_Scrip2Unstruct`). Files already in `fix/` are kept and checked, never overwritten |
| `gen_cice_grid` | 1 SLURM job | C | once per project: `fix/cice/` grid, `kmt`, bathymetry and ESMF mesh from `hgrid.ll` (`cice_grid:` in `modelsetup.yaml`); a cell is ocean when it is inside the mesh and mostly ice-allowed in `fix/ice_mask.gr3` (`use_ice_mask`, `min_ice_fraction`); kept if present |
| `gen_ww3_points` | interactive | R | once: `ww3_points.list` from `fix/station.in`, one point per distinct lon/lat (surface only), named by station id (`KU2`, `KU2b`, ...). A `ww3_points.list` already in `fix/` is kept |
| `inspect_mesh` | SLURM | all | plots of `fix/` inputs, resolution, layers -> `D{ID}/D{ID}_fix/` (JPEG) |

### Phase 1-3: preprocess (`coho --run`)

| Step | Context | Models | Description |
|------|---------|--------|-------------|
| `download_hycom` | DTN | all but 2 | daily SSH/TS/UV via OPeNDAP; corrupt days (<=3 in a row) are interpolated |
| `download_hycom_ice` | DTN | I | HYCOM `sic/sih/siu/siv` at `start_date` 00 UTC -> `raw/hycom/ice/` (only when `fix/mice.nml` has `ihot_mice = 2`) |
| `download_era5` | DTN | all | monthly ERA5 (CDS API), snowfall rate included (written to sflux for ice models) |
| `download_glofas` | DTN | all | annual GloFAS discharge (EWDS) |
| `aggregate_hycom` | SLURM array (waits) | all but 2 | daily -> `SSH_1/TS_1/UV_1` stacks per group, one job per group and variable on compute nodes (`slurm.aggregate_hycom_mem`/`_walltime`; `aggregate_hycom_mode: local` runs it in the terminal, also the fallback without `sbatch`); missing days inside a group are interpolated (<=3 in a row), otherwise that stack fails |
| `plot_hycom`, `plot_sflux` | SLURM array | all (`plot_hycom` not 2) | debug GIFs |
| `gen_sflux` | SLURM array | all | ERA5 -> sflux files per group (I: `srate` in `sflux_prc`) |
| `gen_bctides` | interactive | all | `bctides.in` from TPXO9 |
| `gen_source` | interactive | all | `source.nc` from GloFAS |
| `gen_param` | interactive | all | `param.nml` per group (dates, `rnday`, `nhot_write`, `ihot`) |
| `gen_mice_nml` | interactive | I | `mice.nml` per group: `ihot_mice` from `fix/` for the first group, `1` (ice restart) for the others |
| `gen_hotstart` | SLURM | all but 2 (cold start) | `hotstart.nc` (first group only) |
| `gen_ice_hotstart` | SLURM (after `gen_hotstart`) | I | HYCOM ice -> `sic2/sih2/siu2/siv2` in the first `hotstart.nc` (only when `ihot_mice = 2`) |
| `gen_3Dth`, `gen_nudge` | SLURM array | all but 2 | `*.th.nc`, `TEM/SAL_nu.nc` |
| `plot_hycom_outputs` | SLURM array (after the three above, `afterany`) | all but 2 | verifies the HYCOM-derived inputs and plots them (below) |
| `gen_wwminput` | interactive | W | `wwminput.nml` per group (`BEGTC/ENDTC` from `param.nml`) |
| `gen_datm`, `plot_datm` | SLURM | U, R | sflux -> CDEPS DATM forcing; debug GIFs |
| `gen_esmf_mesh` | SLURM | U, R | ESMF mesh of the DATM grid |
| `gen_datm_in`, `gen_datm_streams`, `gen_model_configure`, `gen_ufs_configure` | interactive | U, R, C | UFS config files per group |
| `gen_ice_in` | interactive | C | CICE `ice_in` per group from `fix/ice_in` |
| `copy_fd_ufs`, `copy_noahmptable`, `copy_modulefiles` | interactive | U, R | copy static UFS files into each `I{ID}_*` |
| `gen_ww3_shel`, `gen_ww3_ounp` | interactive | R | `ww3_shel.nml`, `ww3_ounp.inp` per group |

`gen_hotstart`, `gen_3Dth` and `gen_nudge` first run the longitude preflight
(chooses the plain or `_lonshift` executable, see the build section), set
`ulimit -s unlimited`, and write their `.done` sentinel only if `fort.11` (the
fatal-error log; a Fortran `stop` still exits 0) is empty and the outputs exist
with time records.

`plot_hycom_outputs` (for one group by hand, in `coho_plot`:
`python -m coho.diagnostics.plot_hycom --config $CFG --group <id> --outputs`)
checks, per group, the
open-boundary files, the nudging files and (first group) the hotstart:
**FAIL** (non-zero exit, no sentinel, so `--phase all` stops) if a file is
missing, has no time records, holds non-finite values or is **constant** (the
signature of HYCOM data not being used); **WARN** for values outside the
expected range or a large mean difference from the nearest HYCOM value at the
open boundary (day 0). Figures and `plot_hycom_outputs.txt` go to
`D{ID}/D{ID}_{g}/` (boundary vs HYCOM, nudging fields, hotstart surface T/S).

For UFS models a SLURM barrier waits for `gen_datm` + `gen_esmf_mesh` before
the interactive config steps that read their output (only when no `--only`).

### Phase 4: run (`--phase run`)

`setup_run` (interactive) and `submit_run` (blocking, use `screen`/`tmux`).

### Phase 5: postprocess (`--phase postprocess`)

The evaluation steps, the models they apply to and how they run: see
[Evaluation](evaluation/index.md#steps).
