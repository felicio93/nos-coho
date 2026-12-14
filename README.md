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

It was developed for the Alaska / Bering Sea domain (STOFS-3D-AK) and runs
on NOAA RDHPC **Hercules** and **Gaea C6** (machine profiles in
`coho/build/machines/`; `--machine` picks one for a new project).

## Models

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

## What it does

| Phase | Command | Main steps |
|---|---|---|
| Build | `coho --run --phase build` | SCHISM, UFS-Coastal and utility executables from source |
| Setup | `coho --run --phase setup` | vertical grid, partition, property files, wave meshes, mesh diagnostics |
| Preprocess | `coho --run` | HYCOM, ERA5 and GloFAS downloads; boundary, initial, nudging, atmospheric and river inputs |
| Run | `coho --run --phase run` | run folders, SLURM submission, hotstart chaining between groups |
| Postprocess | `coho --run --phase postprocess` | field GIFs, station skill (CO-OPS, NDBC), satellite SST, Argo profiles, altimetry, sea ice, river source maps |

Downloads run on the DTN (Hercules) or the login nodes (Gaea); the heavy
steps run as SLURM jobs. Every step writes a `.done` marker, so an
interrupted phase resumes where it stopped. A run monitor submits each group
(month), checks and combines its end-of-group hotstart, and starts the next.

Several models can share one mesh and its inputs: `utils/make_variant.py
--model` turns a SCHISM project into its WWM, MICE, UFS, WW3 and CICE
siblings without redoing the preprocessing.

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
the TPXO9 files (`~/.local/share/tpxo/`).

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
  management, postprocessing, utilities, troubleshooting.
- [Gaea tutorial](tutorials/gaea.md): for new users. One SCHISM year run on
  the Alaska mesh (M10), then the five coupled variants (WWM, MICE, UFS,
  UFS+WW3, UFS+CICE) made from it.
- [Hercules tutorial](tutorials/hercules.md): every step of a project in
  detail, phase by phase.
- [`templates/`](templates/): the starting configuration of every model.

## Author

Felicio Cassalho (NOAA/NOS)
