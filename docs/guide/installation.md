# Installation and a new project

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
