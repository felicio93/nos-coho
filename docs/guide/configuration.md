# Configuration reference

## Configuration reference

All files in the config directory are merged into one flat dict by
`coho.core.config.load_config`:

`project.yaml` + `domain.yaml` + `steps.yaml` + `envs.yaml` +
`<model_type>.yaml` + optional `modelsetup.yaml`, `postprocess.yaml` and
`build.yaml` (the latter
keeps everything under one `build:` key; see
[Building the executables](build.md#building-the-executables-build-phase)).

Later files win; **nested blocks (`slurm:`, `executables:`, `conda_envs:`) are
replaced, not merged**, and a warning is printed if two files define the same
block. Only the active model's yaml is loaded: `ufs_schism_ww3.yaml` does
**not** inherit from `ufs_schism.yaml`, and the SCHISM keys of `schism.yaml`
are not loaded for derived models. All SCHISM keys have code defaults; copy
the ones you want to change into your `<model_type>.yaml`.

### project.yaml

| Field | Description |
|-------|-------------|
| `project_id` | two digits (`"01"`), optionally a variant suffix of up to three letters or digits (`"24A"`, `"24D1"`) -> `M01`, `I01`, ... |
| `model_type` | `schism`, `schism_2d`, `schism_wwm`, `schism_mice`, `schism_wwm_mice`, `ufs_schism`, `ufs_schism_ww3`, `ufs_schism_cice` |
| `project_dir` | absolute parent directory on HPC |
| `start_date` / `end_date` | inclusive, `YYYY-MM-DD` |
| `grouping` | `monthly` (default), `ndays`, or alias `daily` / `weekly` / `biweekly` |
| `group_ndays` | required with `grouping: ndays`; ignored (with a warning) when an alias is used |
| `slurm:` | account, partition, mail_user, per-step walltime/mem (see template), `build_cpus/mem/walltime` (+ `build_ufs_mem/walltime`) for the build jobs |
| `executables:` | executable names in `M{id}/bin/` (`gen_hotstart`, `gen_3Dth`, `gen_nudge`, and per model `schism` / `schism_2d` / `schism_wwm` / `ufs_schism` / `ufs_schism_ww3`, `combine_hotstart`, `combine_output`, `ww3_ounp`) |

With monthly grouping use a `start_date` on the 1st; a warning is printed
otherwise. SLURM site defaults (`nos-surge`, `hercules-2`, mail user) are
defined once in `coho/core/slurm.py` and overridden by `slurm:`.

### domain.yaml

`lon_min/lon_max/lat_min/lat_max` (download box), `lon_reference` (`"360"`
or `"180"`; Bering Sea domains crossing 180 use `"360"`), plot
ranges/colormaps.

### modelsetup.yaml

Settings of the setup phase, and only there (`load_config` stops with an
error naming the file if one of these keys is found elsewhere):

| Key | Step | Meaning |
|-----|------|---------|
| `vgrid:` | `gen_vgrid` | vertical grid (below) |
| `replicate_from`, `replicate_depth` | `replicate_fix` | project, or folder of fix files (e.g. STOFS-3D-Atlantic), whose property files are interpolated onto this mesh; also take its depths |
| `nudge_gr3` | `gen_nudge_gr3` | `rlmax` (zone width, degrees or km), `rnu_day` (relaxation time on the boundary, days), optional `units` (`deg` default, `km` great-circle), `boundaries`, `per_boundary` (own `rlmax` / `rnu_day` per boundary; `rlmax: 0` = not nudged) |
| `estuary_depth_threshold` | `gen_estuary` | nodes this shallow or shallower are estuary in `estuary.gr3` |
| `constant_gr3` | `gen_constant_gr3` | `{file: value}` constant property files |

`gen_vgrid` writes `fix/vgrid.in` (`ivcor = 1`, localized sigma / VQS) in
the layout SCHISM reads since Oct 2021 (bottom level index of every node,
then one line per level). It is a port of SCHISM's `gen_vqs` programs with
every value in the config:

```yaml
vgrid:
  dz_bot_min: 0.1          # minimum bottom layer thickness [m]
  a_vqs0: 0.0              # bias of class 1 (-1 surface, 1 bottom)
  theta_b: 0.0             # S-coordinate bottom parameter
  downward_fix: [2, 3]     # classes forced to step down from the one before
  classes:                 # master grids, depths increasing
    - [1.0, 2, 0.0001]     # [max depth m, levels, theta_f]
    - ...
    - {depth: 1050.0, extend: 18, z: [-400, -460, ...]}   # class 18 + fixed depths
```

A node at most as deep as class 1 gets class 1's levels as plain sigma; a
deeper node interpolates between the two classes that bracket its depth and
keeps levels while they are at least `dz_bot_min` above the bottom. The
templates carry two complete examples as comments: Alaska (`gen_vqs_1.f90`,
10 classes, up to 51 levels) and STOFS-3D-Atlantic (22 classes, up to 49
levels; identical to the STOFS `gen_vqs.py` output). An existing
`fix/vgrid.in` is kept. `M{ID}/vgrid_work/` gets `nlev.gr3` (levels per
node), `vgrid_master.out` and `gen_vgrid.log` (nvrt, prisms, average
layers).

### steps.yaml

Boolean flag per step, grouped by phase (see
[Steps by phase](phases.md#steps-by-phase)). Enable one step, test it, then the next.
`--only <step>` runs one step regardless of the flags and is validated
against the phase given with `--phase`.

### envs.yaml

`conda_base` and `conda_envs.<step>` -> `coho_main` / `coho_plot`. For
interactive steps the name is only checked against the active env (warning
on mismatch); SLURM steps call the env interpreter by full path.

### Model YAMLs

| File | Main keys |
|------|-----------|
| `schism.yaml` | `estuary_temp/sal`, `outside_temp/sal`, `open_boundary_flags`, `tobc`, `sobc`, `vobc` (velocity relaxation `[inflow, outflow]` per boundary, needed for `ifltype` -4/-5: relaxed instead of imposed), `tidal_constituents`, `tidal_cutoff_depth`, `open_boundaries`, `hycom_dt`, `hycom_lon_shift`, `nudge_stride`, `nbin`, `mne_bin`, `chain_hotstart`, `prewet_sources` |
| `schism_2d.yaml` | `open_boundary_flags` (`[[3, 0, 0, 0]]`: tides only), `tidal_constituents`, `tidal_cutoff_depth`, `chain_hotstart` |
| `schism_wwm.yaml` | `wwm_cutoff_freq`, `wwm_outstyle_station`, `wwm_lsp1d`, `wwm_lsp2d`, `wwm_deltc_hotfile`, `wwm_procname` |
| `ufs_schism.yaml` | DATM (`datm_subdir`, `datm_filename_template`, `dt_atmos`), coupling (`coupling_dt`, `*_model`, `cpl_mode`, `coupling_config`, `case_name`), PET lists (`med/atm/ocn_petlist_bounds`), OMP threads |
| `ufs_schism_ww3.yaml` | all of the above (self-contained) + `wav_model`, `wav_petlist_bounds`, `wav_omp_num_threads`, `med_pio_*`, `wav_mesh_file`, `wav_pio_*`, `ww3_point_output_dt`, `ww3_fix_files`, `chain_ww3_restart` |
| `ufs_schism_cice.yaml` | the `ufs_schism.yaml` keys + `ice_model`, `ice_petlist_bounds`, `ice_omp_num_threads`, `ice_dt`, `ice_block_size_x/y`, `ice_eps_imesh`, `ice_initial`, `ice_restore_bry`, `ice_bry_dir`, `ice_history_freq`, `ice_history_n`, `chain_cice_restart` |
| `build.yaml` | `build:` block: `machine`, `source_root`, `sources`, `targets` (see the build section) |
| `postprocess.yaml` | isobaths, `diag_run_vars`, `plot_outputs_*`, `compare_sst_*`, `station_skill_*`, `coops_*`, `ndbc_*`, `argo_*`/`collocate_argo_*`, altimetry and WW3 plot keys (documented inline) |

`chain_hotstart` (default `true`): `true` chains group N -> N+1
automatically; `false` is for **single-group testing**: `submit_run` launches
only the first pending group and stops after it (the later groups have no
`hotstart.nc` link). To go on, put the next group's hotstart (and, for UFS
models, its restarts and pointer files) in place and run `submit_run` again,
or set `true`, re-run `setup_run` for the remaining groups (move their
`setup_run.done` aside) and run `submit_run`.

`prewet_sources` (default `0.05` m; `0` = off): rivers placed on dry land.
SCHISM adds a source's water to its element even when the element is dry,
but a dry element has no outflow, the level at its dry nodes is capped at
the ground at the end of every step (`misc_subs.F90`, `levels1`), and the
element only becomes wet when the depth exceeds `h0` at all its nodes in one
step. A river on dry land (coast clipped at MSL, floodplains above it) would
first fill its nodes up to the ground, then lose every step whose inflow
wets the element by less than `h0` (on 750 m elements, rivers below roughly
80-100 m3/s). `setup_run` therefore raises, in the first group's HYCOM
hotstart only, the water level at the nodes of every source element to at
least `prewet_sources` above the ground; from there the water spreads downhill
through the normal wetting. Deeper nodes are unchanged (no effect on meshes
clipped below MSL); the original `eta2` is saved as
`hotstart_eta2_original.npy`, `prewet_sources.done` prevents a second
application, chained and user hotstarts are never changed. Rain on dry land is
still dropped (no land hydrology in SCHISM). After a run,
`python -m coho.models.schism.run.prewet_sources --config <cfg>` lists how
often each source element was dry (from `dryFlagElement` in `out2d_*.nc`).

`chain_ww3_restart` (UFS+WW3, default `true`): copy the WW3 restart to the
next group; `false` cold-starts WW3 every group (DATM and mediator restarts
are still chained). Configs copied from an older template that contain
`chain_ww3_restart: false` keep cold-starting WW3.

## Plot limits

Colour bars and axis ranges of the evaluation figures are settings in
`postprocess.yaml`, written `[lo, hi]` (either end `null` for automatic) or one
number `v` for a range symmetric about zero. A missing or `null` setting is
automatic (usually a high percentile of the data). The templates carry every
one with a short comment, next to its step's other settings, for example
`tides_error_amp_range`, `cold_pool_area_range`, `cold_pool_diff_range`,
`collocate_argo_plot_*_xlim` / `_hist_ymax`, `compare_seaice_*_range`,
`icesat2_*_range`, `geostrophy_*`, `gliders_limits`,
`station_skill_map_limits`, and `vmin` / `vmax` per variable in
`plot_outputs_vars`, `transects_vars` and `diag_run_vars`. The station
time series keep one y range per variable across all stations
(`station_skill_ylim: global`).

