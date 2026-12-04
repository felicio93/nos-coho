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

It was developed for the Alaska / Bering Sea domain (STOFS-3D-AK) on NOAA
RDHPC Hercules.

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

Downloads run on the DTN; the heavy steps run as SLURM jobs. Every step
writes a `.done` marker, so an interrupted phase resumes where it stopped.

## Install

```bash
git clone https://github.com/felicio93/nos-coho
conda create -n coho_main -c conda-forge python=3.11 pyyaml python-dateutil \
    nco cdo cdsapi netcdf4 xarray scipy pandas matplotlib
conda activate coho_main
pip install -e nos-coho                  # installs the coho command
coho --setup-envs --config <project>/config   # on the DTN: creates coho_plot
```

ERA5 and GloFAS downloads need a Copernicus key in `~/.cdsapirc` on the DTN.

## Quick start

```bash
coho --new-project --model schism --id 01 --dir /path/to/projects
CFG=/path/to/projects/M01/config
# edit the YAML files in $CFG; put hgrid.gr3 and hgrid.ll in M01/fix/
coho --check-fix --config $CFG          # what fix/ still needs
coho --init      --config $CFG          # directory tree
coho --run --phase all --config $CFG    # build -> setup -> preprocess -> run -> postprocess
```

## Documentation

- [User guide](docs/user_guide.md): configuration, steps by phase, run
  management, postprocessing, utilities, troubleshooting.
- [Hercules tutorial](tutorials/hercules.md): a project from start to finish.
- [`templates/`](templates/): the starting configuration of every model.

## Author

Felicio Cassalho (NOAA/NOS)
