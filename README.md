<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/nos-coho-lockup-dark.svg">
    <img src="docs/assets/nos-coho-lockup-light.svg" alt="NOS-COHO: Coupled Ocean Hindcast Orchestrator" width="560">
  </picture>
</p>

**NOS-COHO** (Coupled Ocean Hindcast Orchestrator) takes a SCHISM hindcast
from source code to validation plots. With one configuration folder per
project, it builds the executables, makes the mesh-dependent input files,
downloads and prepares the forcing, runs the simulation month by month with
automatic restarts, and compares the results with observations.

It works for any domain: you provide the mesh and the lon/lat box, and the
model templates are the starting configuration to review. It runs on NOAA
RDHPC **Hercules** and **Gaea C6** (machine profiles in
`coho/build/machines/`; `--machine` picks one for a new project).

## Models

```mermaid
%%{init: {"markdownAutoWrap": false, "flowchart": {"wrappingWidth": 2000, "htmlLabels": true}}}%%
flowchart TB
  m0["SCHISM (2D or 3D)"]:::schism
  mv["make_variant --model · same mesh and inputs"]:::coho
  subgraph SA["SCHISM with built-in modules"]
    direction TB
    mw["schism_wwm"]:::intwave ~~~ mi["schism_mice"]:::intice ~~~ mwi["schism_wwm_mice"]:::intwaveice
  end
  subgraph UFS["UFS-Coastal · DATM atmosphere + CMEPS mediator"]
    direction TB
    u0["ufs_schism"]:::ufsschism ~~~ uw["ufs_schism_ww3"]:::ufswave ~~~ ui["ufs_schism_cice"]:::ufsice ~~~ uwi["ufs_schism_ww3_cice · in progress"]:::planned
  end
  m0 -.-> mv
  mv -.-> SA
  mv -.-> UFS
  classDef user fill:#FFFFFF,stroke:#071A31,stroke-dasharray:4 3,stroke-width:2px,color:#071A31
  classDef coho fill:transparent,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef schism fill:#1F5FA8,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef wave fill:#9BE3E8,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef ice fill:#E9F5FB,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef intwave fill:#9BE3E8,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef intice fill:#E9F5FB,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef intwaveice fill:#A7B4C2,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef ufs fill:transparent,stroke:#F28B6E,stroke-width:2px,color:#071A31
  classDef ufsschism fill:#1F5FA8,stroke:#F28B6E,stroke-width:2px,color:#071A31
  classDef ufswave fill:#9BE3E8,stroke:#F28B6E,stroke-width:2px,color:#071A31
  classDef ufsice fill:#E9F5FB,stroke:#F28B6E,stroke-width:2px,color:#071A31
  classDef planned fill:#A7B4C2,stroke:#F28B6E,stroke-dasharray:6 4,stroke-width:2px,color:#071A31
  classDef tool fill:transparent,stroke:#071A31,stroke-dasharray:4 3,stroke-width:2px,color:#071A31
  style SA fill:transparent,stroke:#071A31,stroke-width:2px,color:#071A31
  style UFS fill:transparent,stroke:#F28B6E,stroke-width:2px,color:#071A31
```

| `model_type` | Configuration |
|---|---|
| `schism` | SCHISM 3D, standalone |
| `schism_2d` | SCHISM 2D (barotropic), tides and rivers |
| `schism_wwm` | SCHISM + WWM waves |
| `schism_mice` | SCHISM + MICE sea ice |
| `schism_wwm_mice` | SCHISM + WWM + MICE |
| `ufs_schism` | UFS-Coastal: DATM + SCHISM |
| `ufs_schism_ww3` | UFS-Coastal: DATM + SCHISM + WW3 |
| `ufs_schism_cice` | UFS-Coastal: DATM + SCHISM + CICE |
| `ufs_schism_ww3_cice` | UFS-Coastal: DATM + SCHISM + WW3 + CICE (in progress) |

## What it does

```mermaid
%%{init: {"markdownAutoWrap": false, "flowchart": {"wrappingWidth": 2000, "htmlLabels": true}}}%%
flowchart TB
  subgraph IN["You provide"]
    direction TB
    mesh["mesh: hgrid.gr3"]:::user ~~~ fixf["optional fix/ files: stations, river points"]:::user ~~~ tpxo["TPXO9 tide files"]:::user
  end
  subgraph BUILD["Build"]
    direction TB
    b1["SCHISM · UFS-Coastal · utilities, compiled from source"]:::coho
  end
  subgraph SETUP["Setup · once per project"]
    direction TB
    s1["vgrid.in · partition.prop · property files · nudging zone"]:::schism ~~~ s2a["wwmbnd.gr3 (WWM)"]:::intwave ~~~ s2b["mesh.msh · mod_def.ww3 (WW3)"]:::ufswave ~~~ s3a["ice_mask.gr3 (MICE, CICE)"]:::ice ~~~ s3b["CICE grid (CICE)"]:::ufsice
  end
  subgraph PRE["Preprocess · every month"]
    direction TB
    dl["coho downloads HYCOM · ERA5 · GloFAS"]:::coho ~~~ p1["tides · rivers · sflux · hotstart · boundary and nudging files"]:::schism ~~~ p4["DATM forcing · UFS configuration"]:::ufs ~~~ p2a["wwminput.nml (WWM)"]:::intwave ~~~ p2b["ww3_shel.nml (WW3)"]:::ufswave ~~~ p3a["mice.nml · ice in hotstart.nc (MICE)"]:::intice ~~~ p3b["ice_in (CICE)"]:::ufsice
  end
  subgraph RUN["Run · monthly chain"]
    direction LR
    r1["month 1"]:::coho -->|hotstart| r2["month 2"]:::coho -->|hotstart| r3["… month N"]:::coho
  end
  subgraph POST["Postprocess"]
    direction TB
    o1["field GIFs · transects · tide gauges and tides · buoys · satellite SST · Argo · gliders · cold pool · geostrophic currents"]:::schism ~~~ o2["wave skill · altimetry (WWM, WW3)"]:::wave ~~~ o3["ice concentration vs NSIDC · ICESat-2 freeboard (MICE, CICE)"]:::ice
  end
  IN --> BUILD --> SETUP --> PRE --> RUN --> POST
  classDef user fill:#FFFFFF,stroke:#071A31,stroke-dasharray:4 3,stroke-width:2px,color:#071A31
  classDef coho fill:transparent,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef schism fill:#1F5FA8,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef wave fill:#9BE3E8,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef ice fill:#E9F5FB,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef intwave fill:#9BE3E8,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef intice fill:#E9F5FB,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef intwaveice fill:#A7B4C2,stroke:#071A31,stroke-width:2px,color:#071A31
  classDef ufs fill:transparent,stroke:#F28B6E,stroke-width:2px,color:#071A31
  classDef ufsschism fill:#1F5FA8,stroke:#F28B6E,stroke-width:2px,color:#071A31
  classDef ufswave fill:#9BE3E8,stroke:#F28B6E,stroke-width:2px,color:#071A31
  classDef ufsice fill:#E9F5FB,stroke:#F28B6E,stroke-width:2px,color:#071A31
  classDef planned fill:#A7B4C2,stroke:#F28B6E,stroke-dasharray:6 4,stroke-width:2px,color:#071A31
  classDef tool fill:transparent,stroke:#071A31,stroke-dasharray:4 3,stroke-width:2px,color:#071A31
  style IN fill:transparent,stroke:#071A31,stroke-width:2px,color:#071A31
  style BUILD fill:transparent,stroke:#071A31,stroke-width:2px,color:#071A31
  style SETUP fill:transparent,stroke:#071A31,stroke-width:2px,color:#071A31
  style PRE fill:transparent,stroke:#071A31,stroke-width:2px,color:#071A31
  style RUN fill:transparent,stroke:#071A31,stroke-width:2px,color:#071A31
  style POST fill:transparent,stroke:#071A31,stroke-width:2px,color:#071A31
```

| Phase | Command | Main steps |
|---|---|---|
| Build | `coho --run --phase build` | SCHISM, UFS-Coastal and utility executables from source |
| Setup | `coho --run --phase setup` | vertical grid, partition, property files, wave meshes, mesh diagnostics |
| Preprocess | `coho --run` | HYCOM, ERA5 and GloFAS downloads; boundary, initial, nudging, atmospheric and river inputs |
| Run | `coho --run --phase run` | run folders, SLURM submission, hotstart chaining between groups |
| Postprocess | `coho --run --phase postprocess` | field GIFs and vertical sections; station skill (CO-OPS, NDBC) and tidal analysis; satellite SST, Argo, gliders, the cold pool, geostrophic currents vs altimetry; wave skill and altimetry; sea ice vs NSIDC and ICESat-2; river source maps |
| Compare | `coho compare <mode>` | finished runs side by side: maps, stations, SST, tides, currents, waves, sea ice, ... |

Downloads run on the DTN (Hercules) or the login nodes (Gaea); the heavy
steps run as SLURM jobs. Every step writes a `.done` marker, so an
interrupted phase resumes where it stopped. A run monitor submits each group
(month), checks and combines its end-of-group hotstart, and starts the next.

Several models can share one mesh and its inputs: `utils/make_variant.py
--model` turns a SCHISM project into its WWM, MICE, UFS, WW3 and CICE
siblings without redoing the preprocessing.

## Project layout

Each project is one folder, here `M00`, a SCHISM + WWM + MICE setup
(`model_type: schism_wwm_mice`) run in monthly groups. `I` holds what goes
**in** (one folder per month), `R` is where it **runs** (each month starts
from the previous month's hotstart) and `P` holds the **products**; `fix/` is
shared by all months and `config/` is the only place you edit.

```text
COHO/                                   project_dir: one folder holds all projects
|-- src/                                shared source checkouts and builds (SCHISM, UFS-Coastal)
`-- M00/                                one project = one model setup
    |-- config/                         what YOU edit (YAML)
    |   |-- project.yaml                dates, grouping (monthly), SLURM, executables
    |   |-- domain.yaml                 lon/lat box for downloads and plots
    |   |-- modelsetup.yaml             vgrid, property files, nudging zone, ice mask
    |   |-- schism_wwm_mice.yaml        tides, open-boundary flags, model options
    |   |-- steps.yaml                  which steps run
    |   |-- postprocess.yaml            plots and skill settings
    |   |-- build.yaml                  what to compile (SCHISM + WWM + MICE, patches)
    |   `-- envs.yaml                   conda environments
    |
    |-- fix/                            time-independent inputs (single source, linked into runs)
    |   |-- hgrid.gr3  hgrid.ll         the mesh                         (you provide)
    |   |-- station.in  source_*.csv    stations, river points           (you provide)
    |   |-- param.nml  run_test  run_comb                                (templates)
    |   |-- wwminput.nml                WWM settings                     (template)
    |   |-- mice.nml  namelist.icepack  MICE / Icepack settings          (templates)
    |   |-- vgrid.in  partition.prop    vertical grid, domain split      (setup phase)
    |   |-- *.gr3  tvd.prop             property files, nudging zone     (setup phase)
    |   |-- wwmbnd.gr3                  WWM boundary types               (setup phase)
    |   `-- ice_mask.gr3                no ice on land / intertidal      (setup phase)
    |
    |-- bin/                            executables + BUILD_INFO.yaml    (build phase)
    |-- build/                          build markers (recipe hashes)
    |
    |-- raw/                            downloads, a permanent cache
    |   |-- hycom/                      ocean: SSH, T/S, currents (+ ice for the start)
    |   |-- era5/                       atmosphere (incl. snowfall)
    |   `-- glofas/                     river discharge
    |
    |-- I00/                            model inputs, one folder per group (month)
    |   |-- I00_202410/
    |   |   |-- param.nml  bctides.in   run settings, tides
    |   |   |-- sflux/                  atmospheric forcing
    |   |   |-- source.nc               rivers
    |   |   |-- elev2D.th.nc  uv3D.th.nc  TEM_3D.th.nc  SAL_3D.th.nc    open boundaries
    |   |   |-- TEM_nu.nc  SAL_nu.nc    nudging
    |   |   |-- hotstart.nc             initial state, ocean + ice (first month only)
    |   |   |-- wwminput.nml  mice.nml  per-month WWM and MICE settings
    |   |   `-- *.done                  step markers (resume after any stop)
    |   |-- I00_202411/
    |   `-- ...
    |
    |-- R00/                            run folders, one per month, chained by hotstarts
    |   |-- R00_202410/
    |   |   |-- (links to fix/ and I00_202410/)
    |   |   |-- pschism_..._WWM_MICE    the executable
    |   |   |-- run_test  run_comb      SLURM job cards (model, hotstart combine)
    |   |   |-- auto_hotstart.py        the run monitor
    |   |   |-- outputs/                SCHISM, WWM and MICE output, mirror.out,
    |   |   |                           hotstart_it=N.nc  ->  starts the next month
    |   |   `-- run.done
    |   |-- R00_202411/                 hotstart.nc -> R00_202410/outputs/hotstart_it=N.nc
    |   `-- ...
    |
    |-- obs/                            observations: tide gauges (+ NOAA tidal constants),
    |                                   buoys, satellite SST, Argo, gliders, altimetry,
    |                                   sea-ice concentration, ICESat-2
    |-- P00/                            postprocessing products
    |   |-- P00_plot_outputs/           field GIFs
    |   |-- P00_station_skill/          model vs tide gauges and buoys
    |   |-- P00_compare_sst/            model vs satellite SST
    |   |-- P00_collocate_argo/         model vs Argo profiles
    |   |-- P00_collocate_altimetry/    waves vs satellite altimetry
    |   |-- P00_tides/                  tidal maps, tidal constituents vs CO-OPS and NOAA
    |   |-- P00_geostrophy/             surface geostrophic currents vs altimetry
    |   |-- P00_transects/              vertical sections along fix/transect*.bp
    |   |-- P00_compare_seaice/         ice concentration vs NSIDC
    |   `-- ...                         gliders, cold pool, ICESat-2, river sources
    |-- D00/                            diagnostic plots (mesh, inputs, during the run)
    `-- logs/                           coho and SLURM logs
```

## Install

```bash
git clone https://github.com/felicio93/nos-coho
conda create -n coho_main -c conda-forge python=3.11 pyyaml python-dateutil \
    nco cdo cdsapi netcdf4 xarray scipy pandas matplotlib
conda activate coho_main
pip install -e nos-coho                  # installs the coho command
coho --setup-envs --config <project>/config   # on the DTN: creates coho_plot
```

ERA5 and GloFAS downloads need a Copernicus key in `~/.cdsapirc`; tides need
the TPXO9 files (`~/.local/share/tpxo/`). Optional evaluation steps need their
own logins: ICESat-2 a NASA Earthdata Login (`~/.netrc`), the geostrophic
currents a Copernicus Marine account (`copernicusmarine login`, a different
account from the CDS key).

## Quick start

```bash
coho --new-project --model schism --id 01 --dir /path/to/projects --machine gaeac6   # or hercules
CFG=/path/to/projects/M01/config
# edit the YAML files in $CFG; put hgrid.gr3 and hgrid.ll in M01/fix/
coho --check-fix --config $CFG          # what fix/ still needs
coho --init      --config $CFG          # directory tree
coho --run --phase all --config $CFG    # build -> setup -> preprocess -> run -> postprocess
```

## Documentation

- [User guide](docs/user_guide.md): configuration, steps by phase, run
  management, [evaluation](docs/guide/evaluation/index.md) (one page per
  topic), utilities, troubleshooting, and the
  [package architecture](docs/guide/architecture.md) (adding a model or an
  evaluation step).
- [Gaea tutorial](tutorials/gaea.md): for new users. One SCHISM year run on
  the Alaska mesh (M10), then the five coupled variants (WWM, MICE, UFS,
  UFS+WW3, UFS+CICE) made from it.
- [Hercules tutorial](tutorials/hercules.md): every step of a project in
  detail, phase by phase.
- [`templates/`](templates/): the starting configuration of every model.
- Tests: `pip install -e ".[test]"` then `pytest` (no HPC needed; also run by
  GitHub Actions on every push).

## Author

Felicio Cassalho (NOAA/NOS)
