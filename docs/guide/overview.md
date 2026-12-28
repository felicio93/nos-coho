# Overview and supported models

## Overview

The workflow has five top-level phases, dispatched by a model **driver**
selected from `project.yaml` (`model_type`):

| Phase | CLI | What it does |
|-------|-----|--------------|
| **Build** | `coho --run --phase build` | Compile the model and utility executables from source into `M{ID}/bin/` (skipped when up to date) |
| **Setup** | `coho --run --phase setup` | Build the `fix/` files that depend only on the mesh, once per project: `vgrid.in`, `partition.prop`, property files, wave meshes, mesh plots (settings in `modelsetup.yaml`) |
| **Preprocess** | `coho --run` (default) | Download forcing, generate the per-group model inputs |
| **Run** | `coho --run --phase run` | Populate run directories, launch group runs, chain restarts automatically |
| **Postprocess** | `coho --run --phase postprocess` | Field GIFs, SST/Argo/altimetry comparison, station skill |

`--phase all` runs the five in sequence (build -> setup -> preprocess -> run
-> postprocess).

Preprocessing steps run in different execution contexts:

| Context | Where | Internet | Examples |
|---------|-------|----------|----------|
| Build | login node (git) + SLURM job per target | git only | `build_executables` (SCHISM, UFS-Coastal, HYCOM/combine/partition utilities) |
| Downloads | DTN | yes | `download_hycom`, `download_era5`, `download_glofas`, `download_sst`, `download_coops`, `download_ndbc`, `download_argo`, `download_altimetry` |
| Interactive | any node | no | `gen_vgrid`, `gen_partition`, `gen_estuary`, `gen_bctides`, `gen_source`, `gen_param`, `gen_datm_in`, ... |
| SLURM | login node, runs on compute | no | `aggregate_hycom` (waits for its jobs), `inspect_mesh`, `gen_sflux`, `gen_hotstart`, `gen_3Dth`, `gen_nudge`, `gen_datm`, `gen_esmf_mesh`, plot steps |

## Supported models

| `model_type` | Description | Driver | Status |
|--------------|-------------|--------|--------|
| `schism` | SCHISM standalone | `SchismDriver` | implemented |
| `schism_2d` | SCHISM standalone, 2D barotropic (one layer; tides, wind/pressure, rivers) | `Schism2dDriver(SchismDriver)` | implemented, first test M31 (Norton Sound) |
| `schism_wwm` | SCHISM + WWM (internally coupled waves) | `SchismWwmDriver(SchismDriver)` | implemented |
| `ufs_schism` | UFS-Coastal: DATM + CMEPS + SCHISM (old I/O) | `UfsSchismDriver` | implemented |
| `ufs_schism_ww3` | UFS-Coastal: DATM + CMEPS + SCHISM + WW3 | `UfsSchismWw3Driver(UfsSchismDriver)` | implemented |
| `schism_wwm_mice` | SCHISM + WWM + MICE, both modules internal, one run | `SchismWwmMiceDriver(SchismMiceDriver)` | implemented, not yet built or run |
| `ufs_schism_cice` | UFS-Coastal: DATM + CMEPS + SCHISM + CICE6 | `UfsSchismCiceDriver(UfsSchismDriver)` | implemented; first week run (M61, Oct 2025) |
| `schism_mice` | SCHISM + multi-class sea ice (MICE: Icepack column physics, mEVP dynamics) | `SchismMiceDriver(SchismDriver)` | implemented, not yet run (first test: Alaska mesh, Oct 2025 – Jun 2026) |

Which steps apply to which model is listed in [Steps by phase](phases.md#steps-by-phase).

### SCHISM 2D (`schism_2d`)

SCHISM has no separate 2D code: a `vgrid.in` with one layer (SZ, `nvrt = 2`,
shipped by `--new-project` from the SCHISM manual) makes it depth-averaged, and
`ibc = 1`, `ibtp = 0` make it barotropic (no T/S transport; SCHISM sets T = 10,
S = 0 on a cold start). The template `param.nml` follows the manual's 2D advice
(`indvel = 1`, `ihorcon = ishapiro = 0`, Manning friction `nchi = -1`,
`itur = 0`, `ihconsv = 0`, no nudging) and cold-starts from rest (`ihot = 0`,
tides and wind ramped in over 1 day). Forcing: TPXO tides on the open
boundaries (`open_boundary_flags: [[3, 0, 0, 0]]`), `sflux_air` (`nws = 2`) and
GloFAS river volume (`if_source = -1`; set `if_source = 0` and
`gen_source: false` for none). No HYCOM input is used, so the HYCOM steps, the
hotstart/boundary/nudging steps and the SST/Argo comparisons print `[N/A]`.

- The executable is built **without `PREC_EVAP`** (`executables.schism_2d`):
  `PREC_EVAP` forces the evaporation/precipitation model, and SCHISM aborts
  ("Evap/precip model must be used with heat exchange model") when the heat
  budget is off.
- `gen_constant_gr3` (setup phase) writes `fix/manning.gr3` and
  `fix/windrot_geo2proj.gr3` from `constant_gr3` in `modelsetup.yaml` (files
  already in `fix/` are kept). `gen_vgrid` does not apply: the template's
  one-layer `vgrid.in` is used.
- `gen_partition` makes `partition.prop` with the one-layer `vgrid.in`
  (`metis_prep` weights elements by their level count). Only 2D outputs are
  written, so one scribe is enough (`srun ./<exe> 1`).
- `--check-fix` also warns about a `vgrid.in` with more than one layer, a
  non-barotropic `param.nml`, a missing friction file and a `PREC_EVAP`
  executable.

### SCHISM + waves + sea ice (`schism_wwm_mice`)

SCHISM with both internal modules in one run: WWM as in `schism_wwm` and MICE
as in `schism_mice`. The two exchange nothing directly; they affect each other
only through the shared ocean (wave forces and drag; ice stress, heat and fresh
water). WWM does not see the ice: waves grow and propagate under it.

- **Build**: target `schism_wwm_mice` (`USE_WWM` + `USE_MICE` + `PREC_EVAP`),
  `executables.schism_wwm_mice`
  (`pschism_HERCULES_WWM_NO_PARMETIS_PREC_EVAP_BLD_STANDALONE_SH_MEM_COMM_MICE_TVD-VL`).
- **fix/**: the files of both models (`wwminput.nml`, `mice.nml`,
  `namelist.icepack`; `wwmbnd.gr3` and `hgrid_WWM.gr3` from `gen_wwmbnd`);
  `param.nml` = the MICE one with `icou_elfe_wwm = 1`, `nstep_wwm` and the
  `iof_wwm` outputs.
- **Steps**: the union of both models (`gen_wwmbnd`, `gen_wwminput`;
  `download_hycom_ice`, `gen_mice_nml`, `gen_ice_hotstart`; `wave_skill`,
  altimetry, `download_seaice`, `compare_seaice`). ERA5 snowfall as for
  `schism_mice`. Restarts: the WWM hotfile and the ice (in the SCHISM hotstart)
  are chained by `auto_hotstart`.

### UFS-SCHISM + CICE (`ufs_schism_cice`)

UFS-Coastal app `CSTLSC`: DATM, SCHISM and CICE6 coupled through CMEPS in
coastal mode, set up like the UFS-Coastal Bering Sea case and Scott Durski's
Bering runs on Hercules. Study note:
`handoffs/2026-11-13_ufs-schism-cice-study.md` (outside the repo).

- **Build**: target `ufs_datm2sch2cice` (`fv3_datm2sch2cice.exe`) from source
  `ufs-coastal-cice`: ufs-coastal with SCHISM and its cap (SCHISM-ESMF) moved
  to upstream master (radiation/precipitation restore in the cap, CICE salt
  flux kept in SCHISM); CICE as ufs-coastal pins it. The target sets
  `compile_definitions: [UFS_CICE]`: the cap tests `UFS_CICE`, which
  ufs-coastal does not define for it yet, and its `SCHISM-interface/CMakeLists`
  replaces `CMAKE_Fortran_FLAGS`, so a `-D` in `make_opt` does not reach the cap
  (without the macro the cap's ice coupling compiles out silently). The builder
  adds `compile_definitions` to every directory through
  `-DCMAKE_PROJECT_INCLUDE`. SCHISM master also needs `-DUFS_ATMOS=ON` (the
  old `USE_ATMOS` is ignored).
- **CICE grid** (`gen_cice_grid`, setup, SLURM): a regular lon/lat grid over
  the bounding box of `hgrid.ll` (`cice_grid:` in `modelsetup.yaml`, 4 km by
  default) written to `fix/cice/`: `grid_cice.nc` (radians, cm, as the Bering
  `grid_reg_BER.nc`), `kmt_cice.nc` (ocean where at least half the cell is
  inside the SCHISM mesh), `bathy_cice.nc`, the ESMF mesh `mesh_cice.nc`
  (elementMask = kmt) and `cice_grid.png`.
- **ice_in** (`gen_ice_in`): `fix/ice_in` per group (dates, initial/continue,
  `nprocs` from `ice_petlist_bounds`, grid size, history, restoring).
  Physics from the Bering runs: 5 categories, 7 layers, mushy, EVP, seabed
  stress, prognostic salt flux, coupled tilt.
- **DATM**: datamode `ERA5` (CICE needs `Sa_tbot/Sa_shum/Sa_pbot/Sa_u/Sa_v/
  Sa_z` and the shortwave bands, made from `Faxa_swdn`); `fix/datm.streams`
  maps the extra fields from the same forcing file.
- **ufs.configure**: `ATM OCN ICE MED`, ICE block (`mesh_ice`, `eps_imesh`),
  the Bering run sequence, `coupling_dt` 300 s (= `ice_dt`, the MICE ice step
  of `schism_mice`, so the two ice models compare on equal terms).
- **Run**: `cice_grid/` (-> `fix/cice`), `ice_in` and `history/` in every run
  directory; `auto_hotstart` copies `RESTART/iced.<date>.nc` to the next group
  and writes its `ice.restart_file` (`chain_cice_restart`).
- **Ice vs observations**: `download_seaice` / `compare_seaice` as for
  `schism_mice`; the model concentration is CICE's daily `aice`
  (`history/iceh.<date>.nc`) taken at every SCHISM node from its CICE cell, so
  both ice models go through the same binning, statistics and plots.
- **Not yet**: initial ice from HYCOM (now ice free, or a CICE restart given in
  `ice_initial`), boundary files `BRY_<year>.nc` for `ice_restore_bry` (only
  the north edge is restored in this CICE; a group crossing 1 January keeps
  the boundary year it started with).
  Snowfall: this CICE takes snow only from negative `Faxa_rain` in coastal
  mode, so with ERA5 all precipitation reaches the ice as rain.

### SCHISM + sea ice (`schism_mice`)

SCHISM's multi-class ice module (`USE_MICE`, `src/Multi_ice`): Icepack 1.3.4
column physics at every node (ice thickness categories, snow, melt ponds,
ridging) with SCHISM's EVP/mEVP dynamics and ice advection. Everything else is
standalone 3D SCHISM. Details of the module (forcing, coupling, every
parameter, outputs, known issues) are in the study note
`handoffs/2026-11-12_schism-multi-ice-study.md` (outside the repo).

- **Build**: target `schism_mice` (`USE_MICE: true` with `PREC_EVAP`),
  installed as `executables.schism_mice`.
- **fix/**: `mice.nml` (every `&mice_in` key must be present, used or not;
  `--check-fix` checks it) and `namelist.icepack`, from
  `templates/schism_mice/fix/`; `param.nml` with `nstep_ice` and the
  `iof_mice` outputs. Triangles only; `nws = 2`, `ihconsv = 1`.
- **Snowfall**: `download_era5` gets ERA5 `mean_snowfall_rate` for every
  model (so a raw file serves an ice variant too), and for this model
  `gen_sflux` writes it as `srate` in `sflux_prc` (`0 <= srate <= prate`; the
  ice module takes rain = `prate - srate`). ERA5 files downloaded before
  2026-12-10 lack it: `download_era5` stops and says so.
- **Initial ice** (first group, `ihot_mice` in `fix/mice.nml`): `2` starts the
  ice from HYCOM: `download_hycom_ice` (DTN) gets `sic/sih/siu/siv` at
  `start_date` 00 UTC (GOFS 3.1 GLBy0.08 through 2024-09-04, ESPC-D-V02
  after), and `gen_ice_hotstart` (SLURM, after `gen_hotstart`) adds
  `sic2/sih2/siu2/siv2` to the first `hotstart.nc`. `0` starts ice-free.
- **Restarts**: `gen_mice_nml` writes each group's `mice.nml`; every group
  after the first gets `ihot_mice = 1` and restarts the ice from the Icepack
  state in the hotstart that `auto_hotstart` chains (the combine merges it).
- **Ice vs observations**: `download_seaice` (DTN) gets the daily NOAA/NSIDC
  sea-ice concentration CDR of the domain's hemisphere (`compare_seaice_hemisphere`:
  `auto`, `north`, `south`; 25 km polar stereographic; final G02202 v6,
  else near-real-time G10016 v4) from noaadata.apps.nsidc.org (no login).
  `compare_seaice` averages the model's daily-mean `iceTracer_2` onto the
  NSIDC cells (node-area weighted) and compares on NSIDC ocean cells the mesh
  covers for at least `compare_seaice_min_coverage` (0.5): daily maps of
  model / NSIDC / difference with both 15 % ice edges, and extent, ice area,
  integrated ice-edge error, bias and RMSE (CSV, time series, GIF) in
  `P{ID}/P{ID}_compare_seaice/`: `compare_seaice.gif` (model on its mesh
  above NSIDC, each 25 km cell in lon/lat, in the `compare_sst` layout) and
  `compare_seaice_diff.gif` (model − NSIDC, each node showing its 25 km cell,
  in the `plot_outputs` style). Both steps run in `--phase postprocess` also when `steps.yaml` has
  no line for them (projects made before they existed); `false` skips them.
- **Ice freeboard vs ICESat-2**: `download_icesat2` (DTN) streams the ICESat-2
  ATL10 v007 along-track freeboard over the domain box (OCSTrack
  `get_icesat2`; a free NASA Earthdata Login in `~/.netrc`) and averages it
  in along-track bins (`icesat2_bin_m`, 5 km per beam), into
  `icesat2_obs_dir` (default `M{ID}/obs/icesat2`; several runs can share one
  folder). `collocate_icesat2` compares the model's total freeboard of the
  floes (ice + snow above sea level, from `iceTracer_1/3` / `iceTracer_2`, or
  CICE `hi`, `hs` / `aice`, with Icepack's densities) with the bins: one
  SLURM task per run group, then the merge, skill CSVs, scatter, monthly
  skill and maps in `P{ID}/P{ID}_collocate_icesat2/`. ATL10 only covers ice
  above 50 % concentration and >= 25 km from the coast, so it tests the pack
  ice. Unlike the concentration steps, these two run only when `steps.yaml`
  has them (they need the login). `utils/compare_runs.py icesat2` compares
  runs on their common bins.
- **Outputs** (scribe I/O, `out2d`): `iceTracer_1` (ice volume per area, m),
  `iceTracer_2` (concentration), `iceTracer_3` (snow, m), `iceVelocityX/Y`,
  `iceNetHeatFlux`, `iceFreshwaterFlux`, `iceTopTemperature`,
  `iceStrainRate`. The template `postprocess.yaml` plots the ice fields.
- **Limits of the module**: no ice crosses open boundaries (ice velocity is 0
  at every boundary node); the salt flux of the ice is not passed to the
  ocean; the mEVP cost grows with `mevp_rheol_steps` (raise `nstep_ice` on
  large meshes).
