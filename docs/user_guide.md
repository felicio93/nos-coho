<p align="center"><img src="assets/nos-coho-emblem.svg" alt="NOS-COHO emblem" width="160"></p>

# NOS-COHO user guide

Reference for **NOS-COHO** (Coupled Ocean Hindcast Orchestrator): building,
setting up, preprocessing, running and evaluating SCHISM hindcasts,
standalone or coupled to waves (WWM, WW3) and sea ice (MICE, CICE), in or
outside UFS-Coastal. Developed for the Alaska / Bering Sea domain
(STOFS-3D-AK) on NOAA RDHPC Hercules: downloads run on the DTN, everything
else on login and compute nodes through SLURM.

For a short introduction see the [README](../README.md); for a copy-paste
walkthrough see the [Hercules tutorial](../tutorials/hercules.md).

**Author:** Felicio Cassalho

---

## Table of Contents

1. [Overview](#overview)
2. [Supported models](#supported-models)
3. [Package architecture](#package-architecture)
4. [Repository structure](#repository-structure)
5. [Project directory structure](#project-directory-structure)
6. [Prerequisites and installation](#prerequisites-and-installation)
7. [Starting a new project](#starting-a-new-project)
8. [Building the executables (build phase)](#building-the-executables-build-phase)
9. [Configuration reference](#configuration-reference)
10. [Steps by phase](#steps-by-phase)
11. [Running the workflow](#running-the-workflow)
    - [Running on Gaea C6](#running-on-gaea-c6)
12. [Run management in detail (Phase 4)](#run-management-in-detail-phase-4)
13. [Post-processing (Phase 5)](#post-processing-phase-5)
14. [Variant projects (sharing inputs)](#variant-projects-sharing-inputs)
15. [Sentinels, resuming and `--refresh`](#sentinels-resuming-and---refresh)
16. [Conventions](#conventions)
17. [Adding a new model](#adding-a-new-model)
18. [Known limitations](#known-limitations)
19. [Troubleshooting](#troubleshooting)
20. [Utilities](#utilities)

See also `tutorials/gaea.md` (for new users: a SCHISM year run on Gaea
and its five coupled variants), `tutorials/hercules.md` (copy-paste
walkthrough of every step of a Hercules project) and `docs/AUDIT.md` (code review record, written before
the rename to NOS-COHO).

---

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

---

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

Which steps apply to which model is listed in [Steps by phase](#steps-by-phase).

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

---

## Package architecture

```
                  coho/orchestrator.py  (the coho command)
                                │   reads project.yaml -> model_type
                                ▼
                     coho.models.base.make_driver
                                │
        ┌───────────────────────┼─────────────────────────┐
        ▼                       ▼                         ▼
   SchismDriver           UfsSchismDriver           SchismMiceDriver
        │                       │                    (SCHISM + sea ice)
 SchismWwmDriver        UfsSchismWw3Driver
        │                       │
   preprocess / run / postprocess  (per model)
        │
   ┌────┴───────────────────────────────────┐
   ▼                    ▼                   ▼
coho.downloaders  coho.diagnostics  coho.models.<model>.*
 (HYCOM/ERA5/GloFAS)  (mesh, HYCOM, sflux,  (preprocess/run/postprocess
                       DATM debug plots)     + templates)
        │
   all built on coho.core
   (config, mesh_parser, station_parser, plot_style, slurm, templating, environment)
```

Key ideas:

- A **driver** (`ModelDriver` subclass) owns everything about one model.
  `schism_wwm` and `ufs_schism_ww3` inherit their parent driver and only add
  or override what is wave-specific; `schism_2d` inherits `SchismDriver`,
  marks the 3D/HYCOM steps N/A (`na_steps`) and runs `setup_run` with its own
  run profile (`RunProfile`: executable key, linked files, no first-group
  hotstart).
- **`coho.core`** holds the shared plumbing: config loading and group
  enumeration, `.gr3` and `station.in` parsing, plotting style,
  `SlurmSubmitter` (render `{{KEY}}` templates + `sbatch`), environment
  guards (`check_dtn`, `is_dtn`, `check_cdsapi`, `env_python`, `setup_envs`).
- **`coho.build`** compiles the executables (`recipe.py` machine profiles +
  `build.yaml`, `sources.py` git checkouts, `builder.py` one SLURM job per
  target, `finish.py` install + provenance, `hycom_patches.py`).
- **Downloaders** and **diagnostics** are model-agnostic.
- **SLURM templates** and **model YAML templates** live inside each model
  package (`coho/models/<model>/templates/`).

---

## Repository structure

```
nos-coho/                               <- git repo (clone this to Hercules)
├── pyproject.toml                      <- installable package (pip install -e .)
├── README.md                           <- short introduction
├── docs/user_guide.md                  <- this reference
├── docs/AUDIT.md                       <- code review record (fixed / documented / reported)
├── docs/assets/                        <- logo (emblem, icon, lockups, favicon)
├── docs/vgrid_candidates_alaska.yaml   <- vertical-grid candidates for vgrid_eval
├── tutorials/hercules.md               <- copy-paste steps for a Hercules project
├── utils/                              <- run comparison, source.nc merge, template
│                                          and mesh checks, helper notebooks
├── templates/                          <- one folder per model, mirroring M{ID}/
│   ├── schism/  schism_2d/  schism_wwm/  ufs_schism/  ufs_schism_ww3/
│   │     config/  project.yaml domain.yaml steps.yaml envs.yaml <model>.yaml
│   │              modelsetup.yaml postprocess.yaml build.yaml
│   │     fix/     starter files (param.nml, run_test, run_comb, ...)
│   └── README.md                       <- origin of every template file
└── coho/
    ├── orchestrator.py  the coho command (also python -m coho)
    ├── build/           recipe.py, sources.py, builder.py, finish.py, runner.py,
    │                    hycom_patches.py, machines/<hpc>.yaml (+ UFS modulefile),
    │                    templates/build_*.sbatch
    ├── core/            config.py, mesh_parser.py, station_parser.py, scaffold.py,
    │                    partition.py, plot_style.py, slurm.py, templating.py,
    │                    environment.py, setup_phase.py, vgrid.py, vgrid_eval.py,
    │                    mesh_check.py
    ├── downloaders/     hycom.py, era5.py, glofas.py
    ├── diagnostics/     inspect_mesh.py, plot_hycom.py, plot_sflux.py,
    │                    plot_datm.py, submit_*.py
    ├── tidal/           tides.py, tpxo.py (TPXO9 reader, vendored from pyschism)
    └── models/
        ├── base.py                     ModelDriver ABC + make_driver()
        ├── schism/                     driver, preprocess/, run/, postprocess/,
        │                               templates/{slurm,config,auto_hotstart.py}
        ├── schism_2d/                  driver, preprocess/ (gen_constant_gr3),
        │                               run/setup_run.py (2D run profile)
        ├── schism_wwm/                 driver, preprocess/ (gen_wwmbnd, gen_wwminput),
        │                               run/setup_run.py, postprocess/ (wave_skill,
        │                               altimetry), templates/
        ├── ufs_schism/                 driver, preprocess/ (DATM, ESMF mesh, UFS
        │                               config files), run/, templates/
        ├── ufs_schism_ww3/             driver, preprocess/ (gen_ww3_shel/ounp),
        │                               run/setup_run.py, postprocess/ (wave_skill,
        │                               altimetry, plot_outputs_ww3), templates/
        ├── schism_mice/                driver, mice_nml.py, preprocess/ (gen_mice_nml,
        │                               gen_ice_hotstart), run/setup_run.py, templates/
        ├── schism_wwm_mice/            driver, run/setup_run.py (WWM + MICE run profile)
        └── ufs_schism_cice/            driver, preprocess/ (gen_cice_grid, gen_ice_in),
                                        run/setup_run.py, templates/
```

---

## Project directory structure

For project ID `01` the workflow creates this tree under `project_dir`
(generated data, not part of the git repo):

```
<project_dir>/M01/
├── config/        your edited YAML files (not in git)
├── fix/           fixed mesh + static inputs (single source of truth; symlinked, not copied)
├── bin/           executables installed by the build phase (+ modules.fv3_*.lua for UFS)
│                  and BUILD_INFO.yaml (what each one was built from)
├── build/         build sentinels (<target>.done, holding the recipe hash)
├── raw/           raw downloads (hycom/{ssh,ts,uv}, era5/YYYY, glofas/YYYY); a permanent cache
├── obs/           observations (sst_leo, coops, ndbc, argo, altimetry)
├── I01/           processed inputs, one directory per group:  I01_YYYYMM/ (or I01_YYYYMMDD/)
├── R01/           run directories, one per group:             R01_YYYYMM/
├── D01/           debug plots: D01_YYYYMM/ per group, D01_fix/ (mesh), logs/
├── P01/           postprocessing output, one topic subdirectory per step:
│                  P01_plot_outputs/, P01_compare_sst/, P01_station_skill/,
│                  P01_collocate_argo/, P01_collocate_altimetry/, P01_plot_outputs_ww3/
└── logs/          orchestrator + SLURM logs
```

Group IDs are `YYYYMM` for monthly grouping and `YYYYMMDD` (group start date)
for `ndays` grouping. Rerunning a download skips files already present.

---

## Prerequisites and installation

Two conda environments provide everything (created by `--setup-envs`; the
package specs live in `coho/core/environment.py`):

- `coho_main`: orchestrator, NCO/CDO, downloads (`cdsapi`, `netcdf4`, `xarray`),
  TPXO (`scipy`), `ocstrack`, `matplotlib`/`pandas`.
- `coho_plot`: plotting and SLURM worker jobs (`cartopy`, `imageio`,
  `mpi4py`, `gsw`, `dask`, ...). You never activate it; SLURM jobs call its
  interpreter by absolute path.

```bash
git clone https://github.com/felicio93/nos-coho
export WF=$(pwd)/nos-coho

conda create -n coho_main -c conda-forge python=3.11 pyyaml python-dateutil \
    nco cdo cdsapi netcdf4 xarray scipy pandas matplotlib
conda activate coho_main
pip install -e $WF                       # exposes the `coho` command

coho --setup-envs --config <cfg>     # on the DTN; creates/verifies coho_plot
```

ERA5/GloFAS need a `~/.cdsapirc` on the DTN (Gaea: the login nodes) with
your Copernicus key (`url: https://cds.climate.copernicus.eu/api`,
`key: <uid>:<api-key>`); accept the ERA5 licence on the CDS and the GloFAS
licence on the EWDS (`glofas.py` switches to the EWDS URL itself). Tides need
the TPXO9 files `h_tpxo9.v1.nc` / `u_tpxo9.v1.nc` in `~/.local/share/tpxo/`
(or `TPXO_ELEVATION` / `TPXO_VELOCITY`). The wave models' altimetry download
reads `CCI_FTP_USER` / `CCI_FTP_PASS` (ESA CCI, eftp.ifremer.fr).

The build phase needs `git` on the login node and the compilers, MPI, NetCDF
and cmake modules named in the machine profile
(`coho/build/machines/<hpc>.yaml`); it loads them inside its SLURM jobs.
`coho_main` needs `pyyaml` (it is in the env above).

Running the tool never writes into `$WF`; all generated data goes under
`project_dir` (and the build `source_root`).

---

## Starting a new project

```bash
# one of: schism | schism_2d | schism_wwm | schism_mice | ufs_schism |
#         ufs_schism_ww3 | ufs_schism_cice | schism_wwm_mice
coho --new-project --model ufs_schism_ww3 --id 14 --dir <project_dir> --machine gaeac6   # default: hercules
export CFG=<project_dir>/M14/config

# edit $CFG/project.yaml, domain.yaml, modelsetup.yaml, steps.yaml
#   (dates, domain box, SLURM account, vertical grid, steps)
# put your mesh in <project_dir>/M14/fix/   (hgrid.gr3, hgrid.ll; vgrid.in and
#   partition.prop too unless gen_vgrid / gen_partition make them)

coho --check-fix --config $CFG   # which fix/ files are present / missing / edited; mesh orientation
coho --init      --config $CFG   # create the directory tree (safe to re-run; deletes nothing)
coho --setup-envs --config $CFG  # on the DTN; creates/verifies the conda envs
coho --run --phase all --config $CFG   # build -> setup -> preprocess -> run -> postprocess
```

`--new-project` creates `<project_dir>/M<id>/config/` from
`templates/<model>/config/` (with `project_id`, `project_dir`, the build
`source_root` and the machine's partition, cluster/QOS lines and
`conda_base` filled in; review `mail_user` and `conda_base`) and `M<id>/fix/` from `templates/<model>/fix/`. It
refuses to overwrite a non-empty config directory. (It needs the repository
checkout, i.e. `pip install -e`.) Copying `templates/<model>/config/*.yaml` by
hand works too.

The config templates reproduce the four validated reference runs (M11 schism,
M12 ufs_schism, M13 schism_wwm, M14 ufs_schism_ww3): same paths, short test
period (`2025-09-01` .. `2025-09-08`, `ndays` / `group_ndays: 2`) and every
applicable step `true`. Edit `project_id`, `project_dir`, dates, grouping and
the step flags for your own project; see `templates/README.md`.

### The `fix/` directory

`fix/` is the single source of truth for static inputs. Three kinds of files:

- **Starter files** copied by `--new-project` from `templates/<model>/fix/`:
  `param.nml`, `run_test`, `run_comb` (all models), `vgrid.in` (`schism_2d`,
  one layer), `wwminput.nml` (`schism_wwm`), `datm_in`, `datm.streams`, `fd_ufs.yaml`, `noahmptable.tbl`,
  `model_configure` (UFS), `ww3_shel.nml`, `ww3_ounp.inp`, `namelists.nml`
  (UFS+WW3). They encode choices and must be reviewed for every project;
  `--check-fix` shows which ones you edited. In the job cards
  `@@MODULES:<kind>@@` is replaced by the `module load` lines of the toolchain
  in `build.yaml`, so jobs run with the modules the executables were built
  with. The workflow rewrites `-J`/`-D` (and the WW3 `srun` executable and the
  `combine_hotstart7 -i` step) per run directory; `-N/-n` must match your
  partitioning (and `*_petlist_bounds` for UFS).
- **Mesh-specific files you supply:** `hgrid.gr3`, `hgrid.ll`, `vgrid.in`
  and `partition.prop` (unless `gen_vgrid` / `gen_partition` make them),
  `tvd.prop`, `albedo.gr3`,
  `diffmin.gr3`, `diffmax.gr3`, `watertype.gr3`, `shapiro.gr3`,
  `windrot_geo2proj.gr3`, `rough.gr3`, `TEM_nudge.gr3`, `SAL_nudge.gr3`,
  `station.in`, `source_glofas.csv`, `source_schism.csv`; `schism_wwm` also
  `hgrid_WWM.gr3` (linked to `hgrid.ll` by `gen_wwmbnd` when absent); `ufs_schism_ww3` also `mod_def.ww3`, `ww3_points.list`,
  `ST4TABUHF2.bin`, `ww3_ESMFmesh.nc`, `mesh.msh` (the last four except `ww3_points.list` are made by `gen_ww3_mesh` when absent). Missing optional files are
  skipped with a NOTE by `setup_run`; `--check-fix` marks which are required.
- **Generated by a step** (setup phase): `vgrid.in` (`gen_vgrid`, all but
  `schism_2d`), `partition.prop` (`gen_partition`, standalone SCHISM models;
  off in the 3D templates, whose meshes come with one), `estuary.gr3`
  (`gen_estuary`), `wwmbnd.gr3` (`gen_wwmbnd`), `manning.gr3` and
  `windrot_geo2proj.gr3` (`gen_constant_gr3`, `schism_2d`). `--check-fix`
  lists `vgrid.in` and `partition.prop` as made by a step when that step is
  on.

`bin/` is filled by the build phase (next section). The HYCOM utilities
expect **unpacked** float data (the downloader unpacks with `ncpdq -U`), so
the stock SCHISM utilities must not be used; the build step makes the right
ones.

---

## Building the executables (build phase)

`--phase build` compiles what a project needs and installs it into `M{ID}/bin/`
under the names listed in `executables:` (project.yaml). It is the first phase
of `--phase all`, and a target that is already built is skipped, so it costs
nothing when nothing changed.

```bash
coho --run --phase build --config $CFG                       # every target of build.yaml
coho --run --phase build --only hycom_utils --config $CFG    # one target
python -m coho.build --config $CFG --target schism --dry-run # only render the job script
```

**How it works.** For each target the login node (the only place with git and
network) clones or fetches the source into `build.source_root` and checks out
`ref`; the checkout belongs to the workflow, and the build stops if it has
local modifications. One SLURM job per target then compiles out of tree (no
network needed), installs the products into `M{ID}/bin/`, writes
`M{ID}/bin/BUILD_INFO.yaml` and the sentinel `M{ID}/build/<target>.done`. The
phase waits for the jobs (final states checked with `sacct`) and stops if a
target is not built. Job resources: `slurm.build_cpus` (8), `build_mem`
(`16G`), `build_walltime` (`02:00:00`); UFS targets use `build_ufs_mem`
(`32G`) and `build_ufs_walltime` (`03:00:00`; the UFS+WW3 compile takes about
an hour).

### build.yaml

```yaml
build:
  machine: hercules           # coho/build/machines/hercules.yaml, or a path to your own
  source_root: /abs/path      # clones and build dirs; outside the repo and M*; no default
  sources:                    # one checkout per source
    schism:      {repo: https://github.com/schism-dev/schism.git, ref: master}
    ufs-coastal: {repo: https://github.com/oceanmodeling/ufs-coastal.git, ref: feature/coastal_app}
  targets:
    schism:        {kind: schism, source: schism, toolchain: schism_intel, exe_key: schism,
                    options: {NO_PARMETIS: true, PREC_EVAP: true, BLD_STANDALONE: true,
                              SH_MEM_COMM: true, OLDIO: false, TVD_LIM: VL}}
    hycom_utils:   {kind: hycom_utils, source: schism, toolchain: schism_intel, ssh_max_3Dth: 20}
```

`ref` is a branch, tag or commit. The templates use `master` /
`feature/coastal_app` (track upstream); the resolved commit and every UFS
submodule commit are recorded in `BUILD_INFO.yaml`, so a moving branch is
always traceable. Pin a tag or commit to freeze a version.

**Component overrides.** A source can move some of its git submodules to
another commit, e.g. the SCHISM and SCHISM-ESMF inside UFS-Coastal to their
upstream master (`ufs_schism_cice` does this):

```yaml
  sources:
    ufs-coastal-cice:
      repo: https://github.com/oceanmodeling/ufs-coastal.git
      ref: feature/coastal_app
      submodules:
        SCHISM-interface/SCHISM:      {repo: https://github.com/schism-dev/schism.git, ref: master}
        SCHISM-interface/SCHISM-ESMF: {ref: master}    # repo: the submodule's own remote
```

Give such a variant its own source name: the checkout directory is named after
the source, so other projects' checkouts are untouched. `BUILD_INFO.yaml`
records the override commits.

**Patches.** A source can also list patches kept in coho
(`coho/build/patches/`), applied with `git apply` inside a directory of the
checkout after the checkout and the overrides, and reverted before the next
update (so the checkout counts as clean). Their text is part of the recipe
hash, and `BUILD_INFO.yaml` records them. `ufs_schism_cice` uses
`cice_coastal_snow.patch`: CICE's coastal mode took snow only from a
negative `Faxa_rain`, so ERA5 forcing gave no snow; with the patch it uses
`Faxa_snow` (DATM `SRATE_surface`, from ERA5 `msr` through `sflux_prc`
`srate`) and rain = total - snow. A patched source must not be shared with
unpatched projects:

```yaml
    ufs-coastal-cice:
      ...
      patches:
        - {dir: CICE-interface/CICE, file: cice_coastal_snow.patch}
```

**`compile_definitions`** (UFS targets): preprocessor macros added to every
directory of the build through `-DCMAKE_PROJECT_INCLUDE` (a two-line cmake file
in the build directory). Use it for a macro a component's CMakeLists would
drop: ufs-coastal's `SCHISM-interface/CMakeLists.txt` replaces
`CMAKE_Fortran_FLAGS`, so `-DCMAKE_Fortran_FLAGS=-D...` in `make_opt` never
reaches the SCHISM cap. `ufs_schism_cice` sets `compile_definitions:
[UFS_CICE]`: schism-esmf master tests `UFS_CICE`, which ufs-coastal does not
define for the cap yet; without it the cap's ice coupling compiles out with no
error (check: `strings <build>/ufs_build/SCHISM-interface/CMakeFiles/schism.dir/SCHISM-ESMF/src/schism/schism_nuopc_cap.F90.o | grep -c Fioi_meltw`
must be > 0).

**SCHISM flag names.** SCHISM master (e49b8e04, Nov 2026) renamed
`USE_ATMOS`/`USE_WW3`/`USE_CICE` to `UFS_ATMOS`/`UFS_WW3`/`UFS_CICE` and
silently ignores the old names. A UFS build with an overridden (master) SCHISM
needs the new names in `make_opt` (`-DUFS_ATMOS=ON ...`); the SCHISM that
ufs-coastal pins still uses the old ones.

| `kind` | Builds | Installed into `bin/` as | Notes |
|--------|--------|--------------------------|-------|
| `schism` | standalone SCHISM (`pschism`): `cmake -C <schism>/cmake/<machine cache> -D<options>`, `make pschism` | `executables.<exe_key>` | the built name follows from the options (e.g. `pschism_HERCULES_NO_PARMETIS_PREC_EVAP_BLD_STANDALONE_SH_MEM_COMM_TVD-VL`); `USE_WWM: true` gives the SCHISM+WWM build |
| `ufs` | UFS-Coastal through its own `tests/compile.sh` (`make_opt`, `compile_id`) | `fv3_<compile_id>.exe` (as `executables.<exe_key>`), `modules.fv3_<compile_id>.lua`, `install_tools` (e.g. `ww3_ounp`) | the modulefile comes from the machine profile (ESMF 8.9.0b14 on Hercules) and is the one run jobs load |
| `hycom_utils` | `gen_hot_from_hycom_0`, `gen_3Dth_from_hycom`, `gen_nudge_from_hycom`, each `_noscaling` and `_noscaling_lonshift` | `executables.gen_hotstart/gen_3Dth/gen_nudge` and their `_lonshift` variants | generated at build time from the pristine SCHISM sources (see below) |
| `combine_hotstart` | `combine_hotstart7` | `executables.combine_hotstart` | |
| `combine_output_mpi` | `combine_output11_MPI` (with `mpiifort`, not the GNU `mpif90`) | `executables.combine_output` | UFS models (old I/O) |
| `partition_tools` | `metis_prep`, `gpmetis` (METIS built in a copy of the tree), `partition_offline.pl` | `metis_prep`, `gpmetis`, `partition_offline.pl` | `bin/partition_offline.pl <ncompute>` in a directory with `hgrid.gr3` and `vgrid.in` writes `partition.prop.<ncompute>` (compute cores, excluding scribes) |

**Machine profiles.** `coho/build/machines/<name>.yaml` holds everything
that depends on the HPC: the module list, compilers and MPI wrapper of each
toolchain, the name of SCHISM's own cmake cache for the machine
(`cmake/SCHISM.local.<machine>` ships with SCHISM for many HPCs) and, for UFS,
the modulefile (`hercules_ufs_esmf890.lua`, shipped verbatim). Porting to
another HPC means adding a profile like `hercules.yaml` (and its UFS modulefile).

**Skipping and rebuilding.** A target's sentinel holds a *recipe hash*: its
`build.yaml` block, the source `repo`+`ref`, the toolchain, the modulefile text
and the code that builds it (compile commands, patches, job template). Changing
any of those rebuilds the target; an unchanged recipe is skipped even if
`master` has moved. To force a rebuild delete `M{ID}/build/<target>.done`
(`--refresh` never touches it).

**`BUILD_INFO.yaml`** records, for every installed file: target, build time,
recipe hash, sha256, machine and toolchain, modules, compiler and cmake
versions, options (and the UFS `make_opt`, modulefile sha256 and ESMF
installation), the source repo/ref/commit/describe and submodule commits.

### HYCOM utilities and longitudes

The stock `gen_*_from_hycom` utilities expect scaled shorts and do no longitude
conversion. `hycom_utils` therefore builds, from the pristine upstream source
(`coho/build/hycom_patches.py`; every edit must match exactly once, so an
upstream change fails the build instead of producing a wrong executable):

- `_noscaling`: the `*1.e-3+20` scaling removed, `rjunk = -29999` (fill
  value -30000). `ssh_max_3Dth` sets the |SSH| limit of `gen_3Dth` (stock 6;
  the Bering/Alaska recipe uses 20). The temperature floor is the stock -2.
- `_noscaling_lonshift`: additionally `where (xind > 180) xind = xind - 360`
  right after the HYCOM longitude axis is read (HYCOM 0-360 -> mesh -180..180;
  only valid when the shifted axis is still increasing, i.e. HYCOM does not
  cross 180).

The choice is made **at run time**, before `gen_hotstart` / `gen_3Dth` /
`gen_nudge` submit: the workflow compares `fix/hgrid.ll` with the `xlon` axis of
the first `TS_1.nc`, prints both overlaps and picks the plain or `_lonshift`
executable. `hycom_lon_shift: auto|true|false` (in `<model>.yaml`) overrides it.
It stops before submitting if no mesh node falls inside the HYCOM grid: the
utilities would otherwise fill every node with the constants of
`gen_*_from_nc.in` without any error (see Troubleshooting). Alaska (mesh and
HYCOM both 0-360, `lon_reference: "360"`) uses the plain executables; a
-180..180 mesh with HYCOM downloaded as 0-360 and not crossing 180 (e.g.
STOFS-3D-Atlantic) uses `_lonshift`. Run the utilities with `ulimit -s unlimited`
(the job templates do).

After the jobs, `plot_hycom_outputs` verifies the files and plots them (see
Steps by phase).

---

## Configuration reference

All files in the config directory are merged into one flat dict by
`coho.core.config.load_config`:

`project.yaml` + `domain.yaml` + `steps.yaml` + `envs.yaml` +
`<model_type>.yaml` + optional `modelsetup.yaml`, `postprocess.yaml` and
`build.yaml` (the latter
keeps everything under one `build:` key; see
[Building the executables](#building-the-executables-build-phase)).

Later files win; **nested blocks (`slurm:`, `executables:`, `conda_envs:`) are
replaced, not merged**, and a warning is printed if two files define the same
block. Only the active model's yaml is loaded: `ufs_schism_ww3.yaml` does
**not** inherit from `ufs_schism.yaml`, and the SCHISM keys of `schism.yaml`
are not loaded for derived models. All SCHISM keys have code defaults; copy
the ones you want to change into your `<model_type>.yaml`.

### project.yaml

| Field | Description |
|-------|-------------|
| `project_id` | two-digit string (`"01"`) -> `M01`, `I01`, ... |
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
[Steps by phase](#steps-by-phase)). Enable one step, test it, then the next.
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

---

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
`fix/ice_mask.png` before running.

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
| `gen_vgrid` | interactive | all but 2 | `fix/vgrid.in` from `hgrid.gr3` and the `vgrid:` block (see [modelsetup.yaml](#modelsetupyaml)); an existing file is kept |
| `gen_partition` | interactive | S, 2, W | `fix/partition.prop` for `run_test`'s compute cores (`-n` minus the scribes, the last `srun` argument) with `bin/partition_offline.pl` in `M{ID}/partition_work/`; a matching file is kept, a stale one renamed `partition.prop.replaced_<time>`. `--check-fix` reports a `partition.prop` that does not match the mesh or the core count |
| `gen_constant_gr3` | interactive | S, 2, W | one-value property files from `constant_gr3` (2D: `manning.gr3`, `windrot_geo2proj.gr3`); existing files kept |
| `replicate_fix` | interactive | all but 2 | property files from another project or a folder of fix files covering this domain (e.g. STOFS-3D-Atlantic; mesh from `hgrid.ll`, `hgrid.gr3` or a property `.gr3`): property `.gr3` files (linear, incl. `drag`/`manning`/`rough`; `watertype` and `estuary` nearest) and `tvd.prop` (nearest element) interpolated from `replicate_from`, `station.in`/`source_*.csv` linked, job files copied if still the starter templates; `replicate_depth: true` also takes the source mesh's depths (off by default). Never overwrites; QA in `fix/replicate_fix.txt` |
| `gen_nudge_gr3` | interactive | all but 2 | `fix/TEM_nudge.gr3` + `SAL_nudge.gr3`: STOFS-3D-Atlantic / pyschism linear ramp from `1/(rnu_day*86400)` on the open boundary to 0 at `rlmax` (`nudge_gr3`; degrees, or great-circle km with `units: km`; settings per boundary with `per_boundary`); overlapping zones keep the largest value; existing files kept |
| `gen_estuary` | interactive | all but 2 | `fix/estuary.gr3` + `bin/gen_*_from_nc.in` |
| `gen_ice_mask` | interactive | I, C | `fix/ice_mask.gr3`: 1 where sea ice may exist, 0 at land and intertidal nodes (`depth > sum of the TPXO amplitudes of the tidal constituents + margin_m`; `ice_mask:` in `modelsetup.yaml`), plus `ice_mask_tide.gr3` (the amplitude sum) and `ice_mask.png`. Read by MICE (`mice_ice_mask` patch) and by `gen_cice_grid`. See [Ice mask](#ice-mask). Kept if present |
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

| Step | Context | Models |
|------|---------|--------|
| `diag_run_plots` (enable **before** `setup_run`) | during run | S, 2, I (not W, not UFS) |
| `download_sst`, `compare_sst` | DTN / SLURM | all but 2 |
| `plot_outputs` | SLURM (frames + GIF) | all |
| `download_coops`, `download_ndbc`, `station_skill` | DTN / interactive | all |
| `plot_river_flow` | interactive | all (skipped when `if_source = 0`) |
| `download_argo`, `collocate_argo`, `plot_argo` | DTN / SLURM / interactive | all but 2 |
| `download_gliders`, `collocate_gliders` | DTN / SLURM (group array + merge) | all but 2 |
| `download_cold_pool_obs`, `cold_pool` | DTN / SLURM (group array + analysis) | all but 2 |
| `plot_transects` | SLURM (MPI frames + GIF) | all but 2 |
| `download_coops_harcon`, `tidal_analysis` | DTN / SLURM (node-block array + analysis) | all |
| `download_adt`, `compare_geostrophy` | DTN (Copernicus Marine login) / SLURM (group array + analysis) | all |
| `wave_skill` | interactive | W, R |
| `download_altimetry`, `collocate_altimetry`, `plot_altimetry` | DTN / SLURM / interactive | W, R |
| `plot_outputs_ww3` | SLURM | R |
| `download_seaice`, `compare_seaice` | DTN / SLURM (frames + GIF) | I |
| `download_icesat2`, `collocate_icesat2` | DTN / SLURM (group array + merge) | I |

---

## Running the workflow

```bash
coho --new-project --model <type> --id NN --dir <project_dir>  # scaffold config/ + fix/
coho --check-fix --config $CFG                            # fix/ files: present / missing / edited; mesh orientation
coho --run --phase build --config $CFG                    # compile the executables (up-to-date targets skipped)
coho --run --phase setup --config $CFG                    # fix/ from the mesh (vgrid.in, partition.prop, ...)
coho --run --config $CFG                                  # preprocess (default)
coho --run --only download_hycom --config $CFG            # one step, ignores flags
coho --run --phase run         --only setup_run  --config $CFG
coho --run --phase run         --only submit_run --config $CFG   # blocking: screen/tmux
coho --run --phase postprocess --config $CFG
coho --run --phase all --config $CFG                      # build -> setup -> preprocess -> run -> postprocess
coho --refresh --config $CFG                              # reset sentinels (see below)
```

Notes:

- Download steps refuse to run off a DTN (`export ALLOW_NON_DTN=1` to
  override); with `--phase all` on a login node they print `[N/A]` and
  continue.
- If a download finishes with failures, the preprocess phase stops with an
  error instead of continuing into aggregation. Re-run it (valid files are
  skipped).
- `download_hycom` (DTN, no `sbatch`) and `plot_hycom` (needs `sbatch`) cannot
  both succeed in one invocation on the same node.
- `--phase all` waits for the SLURM jobs of the build, setup and preprocess
  phases
  and stops before the next phase if any of them did not COMPLETE (checked
  with `sacct`). A first build (UFS+WW3 in particular, about an hour) makes
  the first `--phase all` long: run the build phase alone first, in
  `screen`/`tmux`.
- Steps of another phase that are enabled in `steps.yaml` produce a warning;
  `--only` with a name that does not belong to the phase is an error.
- Save output with `... 2>&1 | tee <project_dir>/M01/logs/<name>_$(date +%Y%m%d_%H%M%S).log`.

### Running on Gaea C6

`--new-project --machine gaeac6` takes the site settings from
`coho/build/machines/gaeac6.yaml`: Intel oneAPI 2025.2 / Cray MPICH from
spack-stack 2.1.1 (ESMF 8.9.1 for UFS), partition `batch`, QOS `normal`,
192 cores per node, no memory requests, and `-M c6` added to every
`sbatch`/`squeue`/`sacct`/`scancel` coho runs. Things that differ from
Hercules:

- **Downloads run on the login nodes** (`site.downloads: login`); there is no
  DTN step.
- **Use `-M c6` yourself** for the queue: `squeue -M c6 -u $USER`,
  `sacct -M c6 ...`, `scancel -M c6 <id>`.
- **Jobs may run 16 h** (`batch`). The 1.8 M-node Alaska mesh ran SCHISM,
  WWM and UFS months in 3.5-4 h on 34-40 nodes, MICE and CICE months in
  4-8 h (both given 16 h).
- **One terminal per project.** Run each project's `--phase all` (or
  `--phase run`) in the foreground of its own terminal, `PYTHONUNBUFFERED=1
  coho ... 2>&1 | tee -a logs/<name>.log`, ideally inside `tmux`. Gaea drops
  idle SSH sessions (`ServerAliveInterval 60` in the client's
  `~/.ssh/config` helps). If a terminal closes, the jobs continue; run the
  same command again to resume.
- **Two login nodes** (`gaea64`, `gaea65`): processes started on one are not
  visible to `ps`/`pgrep` on the other, and `tmux` sessions live on the node
  that made them. `squeue -M c6` and the logs are the reliable status.
- **UFS builds** need NCEPLIBS-sp 2.5.0, which spack-stack 2.1.1 lacks: the
  UFS modulefile (`gaeac6_ufs_esmf891.lua`) points `CMAKE_PREFIX_PATH` to a
  copy built once under `/ncrc/proj/nos-surge/`. `conda_base` in the profile
  is the author's Miniforge: set your own in each project's `envs.yaml`.
- **Job layouts used for the Alaska year runs** (6,512 SCHISM compute cores
  and 16 scribes in every model, one `partition.prop` for all):

  | Model | Nodes / tasks | PET lists |
  |---|---|---|
  | `schism`, `schism_wwm`, `schism_mice` | 34 / 6,528 | - |
  | `ufs_schism` | 35 / 6,672 | MED, ATM 0-159; OCN 160-6671 |
  | `ufs_schism_ww3` | 40 / 7,680 | MED, ATM 0-159; OCN 160-6671; WAV 6672-7679 |
  | `ufs_schism_cice` (2 km CICE) | 48 / 9,216 | MED 0-2703; ATM 0-79; ICE 80-2703; OCN 2704-9215 |

- **Cray MPICH** crashed in `PMPI_Alltoallv` with the mediator's default
  `SUBSET` PIO rearranger while writing restarts; the UFS templates set
  `med_pio_rearranger: "BOX"`.

The [Gaea tutorial](../tutorials/gaea.md) walks through a full set of runs and
lists the problems the first ones hit (section 7).

---

## Run management in detail (Phase 4)

**`setup_run`** (interactive, fast) populates each `R{ID}_{group}/`:
symlinks from `fix/` and `I{ID}_{group}/`, copies the executable, creates
`outputs/` with placeholder files (`staout_1..20`, `flux.out`), adapts the
`run_test` / `run_comb` job cards (unique job names, `combine_hotstart -i
<nhot_write>`) and renders `auto_hotstart.py`. UFS models additionally link
`forcing/`, `modulefiles/`, create `RESTART/` and render
`run_combine_output.sbatch`; WW3 adds the WW3 fixed files, namelists and
`convert_ww3_sta.sbatch`. Requires `executables.<model>` and
`executables.combine_hotstart`; UFS models also need `combine_output11_MPI` in
`bin/` (name overridable with `executables.combine_output`). `setup_run.done`
makes it skip a group: **after changing `chain_hotstart`, `diag_run_plots`,
the executable or a run card, delete `R{ID}_*/setup_run.done` and re-run.**

**`submit_run`** (blocking) launches the first pending group's
`auto_hotstart.py`, which:

1. cleans stale `schout_*`, `combine_*.done`, `mirror.out`, `fatal.error`;
2. submits `run_test` and polls `squeue` (60 s x5, 5 min, 20 min, 30 min,
   then every 60 min); a failed `squeue` is retried and never read as
   "job finished";
3. detects a hang (no `TIME STEP` change between polls) and cancels;
4. after the job leaves the queue: a SCHISM/MPI error signature
   (`fatal.error`, `err2.out`, `ABORT`) aborts with the details; any other
   failure is resubmitted up to 5 times;
5. on completion combines hotstarts (`run_comb`), cleans partition files,
   UFS: combines all output stacks (`combine_output11_MPI`), WW3: converts
   point output (`ww3_ounp`);
6. chains to the next group (`chain_hotstart`): symlinks the combined
   `hotstart.nc`; WWM: hotfile; UFS: DATM + mediator restart + rpointer
   files; WW3: restart (`chain_ww3_restart`); then launches the next group.

If `submit_run` is interrupted, re-run it: complete groups (`run.done`) are
skipped and a finished-but-not-chained group is picked up.

---

## Post-processing (Phase 5)

Configured in `postprocess.yaml`. All field plots overlay the 200 m and
2000 m isobaths.

1. **`diag_run_plots`**: per-stack frames during the run (standalone
   SCHISM only), enable before `setup_run`. SCHISM+WWM and UFS models do not
   support in-run diagnostics (the flag is ignored with an `[N/A]` line).
2. **`download_sst` -> `compare_sst`**: LEO L3S-DY satellite SST vs model
   daily mean (two-stage SLURM: frames then GIF).
3. **`plot_outputs`**: full-run field GIFs (variable, layer, cadence from
   `postprocess.yaml`). `layer` is `surface` (last level), `bottom` (first
   wet level) or an integer index.
4. **`download_coops` / `download_ndbc` -> `station_skill`**: station time
   series and `skill_metrics.csv` under `P{ID}/P{ID}_station_skill/`. By
   default every figure of a variable has the same y-axis: the min/max of the
   observed and model values of all stations in the window (+5 %), so
   stations compare directly; the wind components share one range.
   `station_skill_ylim: station` gives each figure its own range.
5. **`download_argo` -> `collocate_argo` -> `plot_argo`**: OCSTrack 3-D
   collocation of T/S profiles.
5a. **`download_gliders` -> `collocate_gliders`** (all with 3D output):
   glider temperature and salinity from an ERDDAP glider server
   (`gliders_server`, default the U.S. IOOS Glider DAC, no login) over the
   domain box, the delayed-mode dataset of a deployment when it exists, its
   quality flags (`<var>_qc` or QARTOD) applied. A glider samples along a
   sawtooth path, so each dive or climb is averaged in depth bins
   (`gliders_bin_m`, 2 m) that keep their own time, position and depth, and
   every bin is compared with the model at that time, position and depth
   (OCSTrack 3D point collocation; new I/O stacks or old I/O schout). One
   SLURM task per run group, then the merge: `collocated_<var>.nc`,
   `gliders_skill.csv` (per variable, deployment and `gliders_depth_bands`),
   track map, scatter, error by depth and depth-time sections along each
   track (`sections/`) in `P{ID}/P{ID}_collocate_gliders/`. Data in
   `gliders_obs_dir` (default `M{ID}/obs/gliders`; several runs can share
   one folder). `utils/compare_runs.py gliders` compares runs on their
   common points.
5a0. **`download_coops_harcon` -> `tidal_analysis`** (all models, off by
   default): tidal harmonic analysis of the water level. Least squares with
   UTide's nodal corrections and astronomical arguments at every time
   (`coho/core/tides.py`; checked against `utide.solve` and against NOAA's
   published constants at Adak): amplitudes in m, Greenwich phase lags in
   degrees (UTC), as NOAA's `phase_GMT`. `tides_constituents` (default
   M2 S2 N2 K2 K1 O1 P1 Q1 2N2 NU2 MU2 L2 M4 MS4 MN4 M6) is cut to what the
   window can separate (Rayleigh criterion, with a message: a year keeps all,
   a month drops K2, P1, NU2, MU2, L2); `tides_start` skips a spin-up.
   **Maps** (`tides_maps`): a SLURM array over `tides_map_chunks` blocks of
   nodes fits every node's water level from out2d / schout (values on the
   hour, dry times left out, nodes valid less than `tides_min_fraction` of
   the time blank), then one job writes `tidal_constants.nc` (amplitude,
   phase per node and constituent) and `map_<C>.jpg` for
   `tides_map_constituents` (amplitude, cotidal lines every
   `tides_phase_interval` degrees, also for every `plot_zooms` box).
   **Stations**: the CO-OPS water-level stations of `fix/station.in`
   (`download_coops` data and the model station output, sampled at the same
   full hours) are fitted the same way: `tides_stations.csv` (observed,
   model and NOAA amplitude and phase, differences, complex error),
   `tides_summary.csv` per constituent (phase statistics only where the
   observed amplitude reaches `tides_min_amplitude`), scatter plots
   (`tides_amplitude.jpg`, `tides_phase.jpg`) and error maps
   (`tides_error_map_<C>.jpg`). `download_coops_harcon` gets NOAA's
   constants to `obs/coops_harcon/` (`tides_harcon_dir` to share them).
   Needs `utide` in coho_main and coho_plot. `utils/compare_runs.py tides`
   compares runs on their common stations: summary, error bars per
   constituent, per-station amplitude and phase, maps side by side.
5a0b. **`download_adt` -> `compare_geostrophy`** (all models, off by
   default): surface geostrophic currents against satellite altimetry.
   `download_adt` gets daily gridded absolute dynamic topography (DUACS,
   Copernicus Marine `geostrophy_dataset`, 0.125°, with the ice flag) over
   the domain box to `geostrophy_obs_dir`; it needs a free Copernicus
   Marine account (`copernicusmarine login` once, in coho_main; this is not
   the CDS/ECMWF key of ERA5). `compare_geostrophy` (one SLURM task per run
   group, then one job) takes the model's daily mean water level with the
   tides removed (`tidal_constants.nc` of `tidal_analysis`, so run that
   first; `geostrophy_detide`) and the inverse barometer added from the
   model's air pressure (`geostrophy_ib`; altimetry has the dynamic
   atmospheric correction removed), puts it on the altimetry grid (cells
   with `geostrophy_min_nodes` nodes or more averaged, others linearly
   interpolated at the centre; optional `geostrophy_smooth_km`), computes
   u = -g/f dh/dy and v = g/f dh/dx for model and altimetry with the same
   differences, removes each day's domain mean (datum), and leaves out
   ice-flagged days, a coastal band (`geostrophy_coast_km`) and the
   equatorial band. Outputs in `P{ID}/P{ID}_geostrophy/`: mean maps over the
   days both have per cell (`geostrophy_mean.jpg`), eddy kinetic energy,
   seasonal means, skill maps (vector correlation, veering, RMS vector
   difference per cell), daily spatial skill (`geostrophy_daily.csv/.jpg`),
   a summary per `geostrophy_depth_bands`, the current across
   `geostrophy_sections`, and a daily GIF. `utils/compare_runs.py
   geostrophy` compares runs.
5a1. **`plot_transects`** (all with 3D output, off by default): vertical
   sections along transects as frames and GIFs. Put SCHISM build-point
   files in `fix/` named `transect_<name>.bp` (first line: number of points,
   then `id lon lat value`; either longitude convention; `transect_<name>__<N>m.bp`
   draws that one down to N m). Each point takes the `transects_n_nearest`
   nearest nodes, inverse-distance weighted level by level; the level depths
   are read from the output (`zCoordinates_*.nc` for new I/O, `zcor` in
   schout), so LSC2 / SZ grids and the free surface are drawn as the model
   has them; points off the mesh are left blank. `transects_vars` lists the
   variables like `plot_outputs_vars` (any 3D node variable), plus
   `crossTransectVelocity` (+ to the left of A -> B, the flow through the
   section) and `alongTransectVelocity`; per entry optional `vmin`/`vmax`,
   `levels` (discrete bands, drawn as filled contours) and `contours` (black
   lines, e.g. `[2]`). One SLURM MPI job, one task per output file and
   transect spread over the ranks (`slurm.plot_transects_max_ntasks`,
   `plot_transects_ranks_per_node`); then one GIF per transect and variable
   (`<name>_<var>.gif`) and a location map per transect (`map_<name>.jpg`)
   in `P{ID}/P{ID}_transects/`. The x axis is the distance from the first
   point (A) in km, the y axis the depth, the bottom grey.
5a2. **`download_cold_pool_obs` -> `cold_pool`** (all with 3D output, off by
   default): bottom temperature on a shelf and the area colder than given
   thresholds, e.g. the Bering Sea cold pool (bottom water below 2 °C).
   One SLURM task per run group takes the model's bottom temperature
   (deepest wet level) on the nodes inside the box (`cold_pool_lon` /
   `cold_pool_lat`, default the domain box; either longitude convention)
   between `cold_pool_depth_min` and `cold_pool_depth_max` (200 m), every
   `cold_pool_every_hours` or as daily means (`cold_pool_match`). The
   analysis job then writes to `P{ID}/P{ID}_cold_pool/`: the area colder
   than each of `cold_pool_thresholds` (2, 1, 0, -1 °C) over time
   (`cold_pool_area.csv` / `.jpg`; optionally only inside
   `cold_pool_area_polygon`); daily maps as a GIF in the field-plot style
   (discrete bands `cold_pool_levels`, blue below `cold_pool_isotherm` and
   warm above, that isotherm thick and black, `cold_pool_isotherm2` dashed,
   water deeper than the shelf grey, `cold_pool_isobaths`, the area below
   the isotherm in a box); the mean over `cold_pool_summer_months` with the
   observations on top. With station observations (a CSV per
   `cold_pool_obs_url`, downloaded by `download_cold_pool_obs`, or
   `cold_pool_obs_file`; column names in `cold_pool_obs_columns`), every
   station gets the model at its time and place (nearest shelf node within
   `cold_pool_obs_max_km`, linear in time): `cold_pool_survey.csv`, skill per
   group with the share of stations below each threshold, observed and
   model (`cold_pool_survey_skill.csv`), a scatter and a difference map.
   The templates show the Bering Sea example with the public NOAA AFSC
   bottom-trawl survey stations (eastern and northern Bering Sea, from the
   `afsc-gap-products/coldpool` repository). `utils/compare_runs.py
   coldpool` compares runs: area per threshold with one line per run, skill
   on the stations all runs share, the summer means side by side.
5b. **`plot_river_flow`**: maps of the river sources over the whole run in
   `P{ID}/P{ID}_river_flow/`, one figure each: maximum, minimum and mean
   prescribed discharge (log colour scale), the dates of the maximum and
   minimum, and the % of output records in which the source element was dry
   (`dryFlagElement`; `wetdry_elem` for old I/O), plus `river_sources.csv`.
   Same boundaries, isobaths, padding and `plot_zooms` as the field plots,
   over the mesh elevation in grey. Keys `river_flow_cmap`,
   `river_flow_background_lim`, `river_flow_marker_size`, `river_flow_dpi`.
6. **`wave_skill`** (W, R): NDBC Hs / period / direction vs WWM or WW3 stations
   (direction metrics are circular).
7. **`download_altimetry` -> `collocate_altimetry` -> `plot_altimetry`** (W, R).
8. **`plot_outputs_ww3`** (R): WW3 field GIFs.
9. **`download_seaice` -> `compare_seaice`** (I, C, `schism_wwm_mice`):
   NOAA/NSIDC sea-ice concentration CDR (25 km, daily) vs the model's daily
   mean concentration (MICE `iceTracer_2` at the nodes; CICE `aice` of
   `history/iceh.<date>.nc` taken at every SCHISM node from its CICE cell),
   averaged onto the NSIDC cells covered by the mesh: daily maps (model and
   NSIDC; model - NSIDC), both 15 % ice edges, extent / area / IIEE / bias /
   RMSE (CSV + time series), GIFs, in `P{ID}/P{ID}_compare_seaice/`. Range:
   `compare_seaice_start/end`; on by default for the ice models.
10. **`download_icesat2` -> `collocate_icesat2`** (I, C, `schism_wwm_mice`):
   ICESat-2 ATL10 along-track total freeboard (NASA Earthdata Login) vs the
   model's floe freeboard from its ice and snow volumes and concentration;
   skill, scatter, monthly skill and maps in `P{ID}/P{ID}_collocate_icesat2/`.
   Range: `icesat2_start/end`; runs only when listed in `steps.yaml`.

### `station.in` convention

`download_coops`, `download_ndbc` and `station_skill` read the comment of
each `station.in` line. A station is used only when it is exactly
`![VARS],<id>,<SOURCE>,<name>`, e.g.
`1 199.496 55.332 0.0 ![WL,T],9459450,CO-OPS,Sand Point` or
`10 182.532 57.034 0.0 ![T],46035,NDBC,Central Bering Sea`. Lines without a
bracket or without the id/source/name triplet are ignored.

VARS tokens: `WL`/`ELEV` (water level, CO-OPS), `T`/`TEMP` (water
temperature), `S`/`SAL`/`SALINITY` (salinity, CO-OPS), `air_pressure`/`PATM`,
`wind`; wave tokens `HS`, `TM01`/`TM02`, `DM` for `wave_skill`. `SOURCE` is
`CO-OPS` or `NDBC`. The model value comes from the `staout_*` column equal to
the station's line index in `station.in` (SCHISM order: 1 elev, 2 air
pressure, 3 windx, 4 windy, 5 T, 6 S). Surface variables use the `z=0`
entry; T/S use the shallowest non-zero depth entry (fallback `z=0`). NDBC has
no salinity.

---

## Variant projects (sharing inputs)

Sensitivity runs often differ from a base project in one `fix/` file or one
`param.nml` value (e.g. M71 = M70 with `tvd.prop` = 1, M72 = M70 with
`shapiro.gr3` = 0). They can reuse the base project's build, downloads and
group inputs instead of redoing them. With base `M70` and variant `M71`:

```bash
R=<project_dir>
mkdir -p $R/M71
cp -r $R/M70/config $R/M70/fix $R/M70/bin $R/M71/      # config, fix files, executables
sed -i 's/^project_id: "70"/project_id: "71"/' $R/M71/config/project.yaml
ln -s $R/M70/raw $R/M71/raw                            # downloads
# ... change the variant's fix/ file(s) ...
coho --init --config $R/M71/config
# after the base project's preprocessing has finished: link its group inputs,
# with param.nml as a real copy (the variant may edit it)
cp -rs $R/M70/I70/I70_202509/. $R/M71/I71/I71_202509/
cp --remove-destination $R/M70/I70/I70_202509/param.nml $R/M71/I71/I71_202509/param.nml
coho --run --phase run --only setup_run --config $R/M71/config
```

`setup_run` links `fix/` files from the variant's own `fix/`, so the changed
file is used. Only do this when the group inputs really are identical (same
mesh and depths, forcing, `param.nml` apart from what you change). Downloads
of two earlier projects can be combined file by file:
`cp -rs $R/M21/raw/hycom $R/M70/raw/` then `cp -rsn $R/M51/raw/hycom/. $R/M70/raw/hycom/`
(HYCOM files are per day, ERA5 per month; GloFAS is one file per year, so
download it for the new period). For a new mesh with the same nodes (only
depths changed), copy the property files from the base `fix/` instead of
interpolating them (`replicate_fix`), and make `vgrid.in` and
`partition.prop` anew.

Check `param.nml` before relying on a file: `shapiro.gr3` is read with
`ishapiro = -1` (filter strength, <= 0.5) and `ishapiro = 2` (coefficient of
the Smagorinsky-like filter, strength = 0.5 tanh(dt |grad u| coef)); `tvd.prop`
applies with `itr_met = 3/4`, and only where the total depth >= `h_tvd`.

`utils/make_variant.py` does the above in one command, and also makes the
same run as another model (coupled waves or ice, or UFS) on the base's mesh
and inputs:

```bash
python utils/make_variant.py --root $R --base 10 --new 11 --model schism_wwm
python utils/make_variant.py --root $R --base 10 --new 12 --model schism_mice
```

With `--model` it creates the project from the model's template on the
base's machine, carries over what the base changed from its own template
(dates, grouping, SLURM values, `domain.yaml`, setup / postprocess / model
yaml blocks, `param.nml` values, the `run_test` size), links the other base
`fix/` files, `raw/` and the group inputs, and leaves `param.nml` for
`gen_param` (a real copy of `hotstart.nc` for ice models: `gen_ice_hotstart`
writes into it). Then run the build, setup, preprocess and run phases of the
new project; finished steps are skipped. A UFS `run_test` has to be sized
by hand.

---

## Sentinels, resuming and `--refresh`

Most steps are resume-safe through `*.done` files and output-presence checks.
Re-run the same command; check logs for `ERROR:`.

**Run monitor.** Each group's monitor (`auto_hotstart.py` in the run
directory) holds `auto_hotstart.lock` (host and process id) while it runs: a
second monitor for the same group stops at once, and the lock of a monitor
that died is taken over. A monitor follows its job by job id, and when a job
of its group is already queued (left by an earlier monitor that was stopped)
it follows that job instead of submitting another. So after stopping a run
phase, re-running it resumes the same job; only one run phase per project
should be active at a time.

**End-of-group combine.** `combine_hotstart7` creates
`outputs/hotstart_it=<n>.nc` when it starts and fills it in over many
minutes, and when it stops early (a missing per-core file, ...) it still
exits 0. So the monitor does not trust the file's presence:
- a combine job of the group that is still queued or running (submitted by
  an earlier monitor) is waited for;
- while the per-core files `hotstart_<rank>_<n>.nc` exist, the combined file
  must hold every variable of rank 0's file (the arrays on node, element and
  side, and the scalars `time`, `iths`, ... that the combiner appends last),
  and `myout_cmb` must not show an early stop;
- an incomplete file is renamed `.incomplete` and the combine is redone; the
  per-core files are deleted only after the check passed. If the redone
  combine is incomplete too, the monitor stops and keeps them.

`setup_run` renders `auto_hotstart.py` once per run folder. To give the run
folders of a running project the current monitor (settings kept, previous
file saved as `auto_hotstart.py.prev`, folders with `run.done` left as they
are): `python utils/refresh_monitors.py <project dir>`. A running monitor
keeps its code; the next group uses the refreshed one.

**Shared `raw/`.** Projects that link one `raw/` (variants) can download,
check and aggregate at the same time: temporary files go to per-project,
per-process folders (`raw/hycom/tmp/M<id>.<pid>/`, `M<id>.<group>.<var>/`).

| Location | Sentinels |
|----------|-----------|
| `I{ID}_{g}/` | `gen_hotstart.done`, `gen_3Dth.done`, `gen_nudge.done`, `bctides.done`, `sflux/gen_sflux.done`, `gen_wwminput.done`, `gen_ww3_shel.done`, `gen_ww3_ounp.done`, `{datm_subdir}/gen_datm.done`, `{datm_subdir}/gen_esmf_mesh.done`, `gen_datm_in.done`, `gen_datm_streams.done`, `gen_model_configure.done`, `gen_ufs_configure.done`, `copy_*.done`, `gen_ice_hotstart.done` (MICE), `gen_ice_in.done` (CICE) |
| `R{ID}_{g}/` | `setup_run.done`, `run.done`, `outputs/combine_output.done`, `convert_ww3_sta.done` |
| `M{ID}/fix/cice/` | `gen_cice_grid.done` (CICE grid; holds nx, ny) |
| `M{ID}/build/` | `<target>.done` (the recipe hash; **not** reset by `--refresh`: delete it to rebuild) |
| `D{ID}_{g}/` | `plot_hycom.done`, `plot_hycom_outputs.done`, `plot_sflux.done`, `plot_datm.done`, `diag/diag_*.done` |
| `P{ID}/P{ID}_*/` | `plot_outputs.done`, `compare_sst.done`, `station_skill.done`, `wave_skill.done`, `collocate_argo.done`, `plot_argo.done`, `collocate_altimetry.done`, `plot_outputs_ww3.done`, `compare_seaice.done`, `.frames_done` |

`coho --refresh` deletes the sentinels of the first three directory
types (except `combine_output.done`, `convert_ww3_sta.done` and the
`diag/` markers, which are intentionally kept because their inputs are
removed after the run) plus the `P{ID}` topic sentinels and the top-level
`inspect_mesh.done`. Raw data and generated NetCDF are never deleted.

HYCOM data quality: after each month the downloader scans every day for
corrupt files: a spatially constant level, a column with a fill value above
valid water, values outside a plausible range, or a number of water points
at some level that differs by more than 1% from the month's other days of
the same product (the land mask is fixed). Up to 3 consecutive corrupt days
are replaced by linear interpolation (original kept as `*.nc.bad`, file
marked `repaired_by_workflow`), more stops the workflow. Days that could not
be downloaded are filled the same way by the preprocessing, so the download
step only fails for gaps that cannot be filled (more than 3 days in a row,
or no good day within 7 days on one side). A stale-data check guards
against wrong-date HYCOM sources. The HYCOM-derived SCHISM inputs are
checked separately by `plot_hycom_outputs` (constant or empty boundary files
fail the step).

---

## Conventions

- **Group** = one run unit (`monthly` or `ndays`). Code uses `group_id`;
  legacy names remain in CLI flags (`--month`, accepted alongside `--group`)
  and in template keys (`{{MONTH}}`, `IS_LAST_MONTH`).
- **Template rendering**: `{{KEY}}` placeholders in `.sbatch` and
  `auto_hotstart.py`; leftover placeholders warn (sbatch) or abort
  (`auto_hotstart.py`).
- **Console output**: `print` with `[STEP]`, `[SKIP]`, `[N/A]`, `[NOTE]`
  tags; step results are summarised, command traces go to `M{ID}/logs/`.
- **Failures**: library code prints `ERROR:` and exits non-zero; resumable
  steps never delete valid outputs.
- **Defaults**: SLURM account/partition/mail user come from
  `coho.core.slurm.DEFAULT_*`, overridden by `project.yaml: slurm:`.
- **Type hints**: `Optional[str]`, `Path` for paths.

---

## Adding a new model

1. Create `coho/models/<name>/driver.py`. For SCHISM-based couplings
   inherit `SchismDriver` (see `SchismWwmDriver`); for UFS-based ones inherit
   `UfsSchismDriver` (see `UfsSchismWw3Driver`); override only what differs.
2. Register it in `coho/models/base.py::make_driver` and add the name to
   `KNOWN_MODEL_TYPES` in `coho/core/config.py` (both lists must match).
3. Add `templates/<name>/config/` (project, domain, steps, envs, a
   self-contained `<name>.yaml` since only the active model's yaml is loaded,
   postprocess and build) and `templates/<name>/fix/` (starter files), register
   the model in `coho/core/scaffold.py` (`MODELS`, `TEMPLATE_FILES`,
   `REQUIRED`) and run `python utils/check_config_templates.py`. List the SLURM
   template directory in `pyproject.toml` package-data.
4. Put SLURM templates under `templates/slurm/` and drive them with a
   `core.slurm.SlurmSubmitter`.
5. Add the new step names to `PREPROCESS_STEPS` / `POSTPROCESS_STEPS` in
   `orchestrator.py` and their sentinels to `_SENTINELS` /
   `reset_sentinels` if they should be reset by `--refresh`.

---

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
  ([Ice mask](#ice-mask)).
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

---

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

---

## Utilities

Stand-alone tools in `utils/` (not workflow steps; run them by hand):

| Tool | Purpose |
|------|---------|
| `compare_runs.py timeseries` | water level (CO-OPS) and water temperature (CO-OPS, NDBC; sensor depth) at every station, observation plus one line per run, bias / RMSE / R² in the legend, one y range per variable over all stations (`--yrange temp=0,20` fixes it), skill CSV per variable |
| `compare_runs.py maps` | side-by-side GIFs (2 x 2 for four runs) of 2D fields or 3D fields at a layer (`--vars temperature salinity verticalVelocity`, or `--vars all` for every `plot_outputs_vars` entry; ranges from the first run's `plot_outputs_vars`), whole mesh and `plot_zooms`; `--max-mb 10` thins frames until each GIF fits. Reads new I/O (`out2d`, per-variable files) and old I/O (UFS `schout_*.nc`), in any mix, so standalone and UFS runs compare directly. Wave fields of a UFS SCHISM+WW3 run (`sigWaveHeight`, `meanWavePeriod`, `meanWaveDirection`, `peakPeriod`) come from WW3's `*.out_grd.ww3.nc`, next to a WWM run's `out2d` fields; `--vars all` adds them when a run has WW3 output. Ice fields of a UFS SCHISM+CICE run (`iceTracer_2` concentration, `iceTracer_1` thickness, `iceTracer_3` snow, `iceVelocityX/Y`: the MICE names) come from CICE's daily history, each node taking the value of its CICE cell as in `compare_seaice`; list the MICE run first so its `plot_outputs_vars` supply the ice entries. Frames already drawn are kept, so a rerun only draws the missing ones. Run on a compute node |
| `compare_runs.py sst` | surface temperature of every run against the LEO L3S satellite SST (`obs/sst_leo` of the first run that has it), each day all runs and the satellite share: daily frames (satellite, each run, each run minus satellite) as a GIF, the time-mean difference map per run, daily / monthly / whole-period bias, RMSE and r over the satellite pixels inside the mesh (CSV), and a daily skill timeseries. Model value: daily mean (default, as `compare_sst`) or `--sst-match noon`. Run on a compute node |
| `compare_runs.py waves` | NDBC wave height, mean period (TM01 / APD) and mean direction at the wave stations of the first run's `station.in`: observation plus one line per run, from SCHISM+WWM `wwm_sta_*.nc` or UFS SCHISM+WW3 `ww3.*_tab.nc` (any mix), bias / RMSE / R² in the legend (direction: wrapped differences, circular R²), `wave_skill.csv` and a median-over-stations summary |
| `compare_runs.py altimetry` | satellite altimeter Hs against every run on the collocations all runs share (each run's `P{id}_collocate_altimetry`, filtered with its `altimetry_plot_*` settings): scatter per run with skill and fit, skill table (common and each run's own points; bias, RMSE, scatter index, R², slope), monthly skill, error by observed Hs, maps of the mean difference per box (`--bin-deg`) |
| `compare_runs.py seaice` | sea-ice concentration of every run against NOAA/NSIDC, from each run's `compare_seaice` (MICE or CICE, any mix), on the days all runs share (so a run that stopped early is compared over its own period): extent, integrated ice-edge error, concentration bias and RMSE in one timeseries figure, summary and monthly tables, side-by-side GIFs of the daily maps and of model minus NSIDC |
| `compare_runs.py fixmaps` | the `inspect_mesh` plots of every run tiled one panel per run |
| `compare_runs.py argo` | Argo profile matrix and skill histograms with one colour per run, on the profiles all runs collocated |

`maps` and `sst` draw in parallel (`--workers`). Each worker holds every
run's mesh and draws all of its triangles, about 1.7 KB per triangle and
run: ~12 GB per worker for two runs of the 3.6 M-element Alaska mesh. The
tool lowers `--workers` to what fits in the job's memory (the SLURM
allocation, else the node's available memory) and prints the number it
uses; on Gaea C6 (384 GB) that is about 28 workers for two runs of that
mesh.
| `make_variant.py` | a variant project from a base: same model with other boundary flags, or (`--model`) another model on the same mesh and inputs; see [Variant projects](#variant-projects-sharing-inputs) |
| `renew_hycom_inputs.py --root $R --new NN [--from MM]` | right after `make_variant`: gives the variant its own HYCOM-derived inputs instead of the base's links (own `raw/hycom/`; HYCOM stacks, `hotstart.nc`, open-boundary `*.th.nc`, `*_nu.nc` and their sentinels removed so `--phase all` makes them again), or with `--from MM` takes them from project MM (links; `hotstart.nc` copied). Used to rebuild M10-M15 as M20-M25 with the detided ESPC daily means (`hycom_espc_source`) |
| `refresh_monitors.py <project dir>` | re-render `auto_hotstart.py` in every run folder without `run.done` from the current template, keeping each folder's settings (previous file kept as `auto_hotstart.py.prev`); a running monitor keeps its code, the next group uses the new one |
| `merge_source_nc.py` | merge `source.nc` files (e.g. GloFAS rivers of `gen_source` plus a USGS gauge); run after `gen_source`, before `setup_run` |
| `check_config_templates.py` | consistency checks of `templates/` |
| `check_mesh_orientation.py` | clockwise / zero-area elements of a mesh |
| `glofas2schism_shp2csv.ipynb`, `shape2station.ipynb` | GloFAS shapefile -> `source_glofas.csv` / `source_schism.csv`; shapefile -> `station.in` |

`python -m coho.core.vgrid_eval --hgrid fix/hgrid.gr3 --candidates
docs/vgrid_candidates_alaska.yaml [--maps DIR]` scores candidate vertical
grids (cost, layer jumps, rx1, shelf layers) before a run.
`python -m coho.models.schism.run.prewet_sources --config <cfg>` reports how
often each river source element was dry in a run.
