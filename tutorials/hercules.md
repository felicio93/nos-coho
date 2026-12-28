<p align="center"><img src="../docs/assets/nos-coho-emblem.svg" alt="NOS-COHO emblem" width="140"></p>

# Tutorial — NOS-COHO on Hercules (felicioc)

Copy-paste-ready walkthrough for **my** Hercules setup. Paths and settings
below are hardcoded to my case:

- Repo clone:   `/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/nos-coho`
- Project dir:  `/work2/noaa/nos-surge/felicioc/STOFS_3D_AK`
- Model:        `M01`  (so `M01/`, `I01/`, `R01/`, `P01/`, `D01/`)
- model_type:   `schism` (SCHISM+WWM, UFS-SCHISM and UFS-SCHISM+WW3 differences are in sections 11-14;
                the sea-ice models and variant projects in sections 16-19)
- Executables:  built by the workflow itself (`--phase build`, section 3b) from `build.yaml`
- conda base:   `/work2/noaa/nos-surge/felicioc/envs/miniconda3`
- Envs:         `coho_main` (download + aggregate + SCHISM preproc), `coho_plot` (plotting + mesh diagnostics)
- Dates:        `2024-09-07` → `2026-06-30` (monthly; Sep 7 = first full ESPC-D-V02 day)
- Domain:       lon 150–230, lat 45–78, `lon_reference: "360"`

Shortcuts used below (set these in **every new shell** before running):
```bash
export WF=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/nos-coho
export CFG=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/M01/config
export SWF_PROJ=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK
```

> After `pip install -e $WF` (Step 2), the `coho` command is available in
> the active env. Every command below uses `coho`; `cd $WF; python -m coho`
> does the same without the install.

> Long commands (the run phase, `--phase all`) stay in the foreground: keep
> that terminal open. If it closes, the SLURM jobs keep going; start the same
> command again **only once `squeue -u $USER` shows no job of that project**,
> otherwise the monitor submits a second copy of the running job.

---

## The short version

Once the project exists (sections 1-2), a whole run is five phases. Each
step writes a `.done` marker, so any of these can be repeated after a failure.

```bash
conda activate coho_main
coho --check-fix --config $CFG                       # fix/ complete? mesh ok?
coho --init      --config $CFG                       # directory tree
coho --run --phase build --config $CFG               # login node: executables
coho --run --phase setup --config $CFG               # vgrid, partition, property files, mesh plots
coho --run --config $CFG                             # DTN: downloads, then the rest (SLURM)
coho --run --phase run --config $CFG                 # foreground: runs every group, chains hotstarts
coho --run --phase postprocess --config $CFG         # DTN: observations, plots, skill
```

Checks between phases:
```bash
squeue -u $USER                                      # SLURM jobs still running
/bin/ls $SWF_PROJ/M01/I01/I01_202509 | grep done     # preprocessing markers of a group
tail -2 $SWF_PROJ/M01/R01/R01_202509/outputs/mirror.out   # model time stepping
/bin/ls $SWF_PROJ/M01/R01/R01_202509 | grep run.done # group finished
```

The sections below go through the same path step by step.

---

## 0. One-time: clone the repo

```bash
cd /work2/noaa/nos-surge/felicioc/STOFS_3D_AK
git clone https://github.com/felicio93/nos-coho
# later, to pull updates:
cd nos-coho && git pull
```

---

## 1. One-time: create the project (config + starter `fix/` files)

The config must exist before any other step (including `--setup-envs`).
`--new-project` copies the model's templates: `M01/config/*.yaml` and the
starter files of `M01/fix/` (`param.nml`, `run_test`, `run_comb`, ...).

```bash
export WF=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/nos-coho
export CFG=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/M01/config

# model: schism | schism_2d | schism_wwm | ufs_schism | ufs_schism_ww3 (sections 12-14)
#        schism_mice | ufs_schism_cice | schism_wwm_mice (sections 16-18).
# Needs pyyaml: run it from coho_main (bootstrap in section 2, first command)
# or any env that has it; `coho` exists after `pip install -e $WF`.
coho --new-project --model schism --id 01 \
    --dir /work2/noaa/nos-surge/felicioc/STOFS_3D_AK
```

(Copying `$WF/templates/schism/config/*.yaml` into `$CFG` by hand works too,
but then you also have to copy `templates/schism/fix/*`.)

> The template `steps.yaml` has **every step of the model set to `true`** (it
> reproduces the reference run). This walkthrough enables one step at a time:
> set the flags you are not running yet to `false` (or use `--only <step>`,
> which ignores the flags). The template also carries the reference run's
> test dates (`2025-09-01` .. `2025-09-08`, 2-day groups) and slurm/mail
> settings; set the dates from the header of this tutorial. `--new-project`
> already set `project_id`, `project_dir` and the build `source_root`.

Confirm the templates look right:
```bash
cat $CFG/project.yaml   # model_type: schism, project_dir, dates, slurm, executables
cat $CFG/domain.yaml    # lon 150-230, lat 45-78, lon_reference "360", plot ranges
cat $CFG/envs.yaml      # conda_base, coho_main / coho_plot
cat $CFG/schism.yaml    # T/S constants, open boundaries, dt, hycom_lon_shift, nbin/mne_bin
cat $CFG/build.yaml     # machine, source_root, sources (repo + ref), targets
cat $CFG/steps.yaml     # all flags (set only the ones you want to run)
```

---

## 2. One-time: create conda envs + install the package (on the DTN)

Env creation needs internet; run on the DTN.

```bash
ssh hercules-dtn.hpc.msstate.edu
export WF=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/nos-coho
export CFG=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/M01/config

# First time only: create coho_main manually (bootstrap).
# Includes cdsapi+netcdf4+xarray (ERA5/GloFAS) and scipy (TPXO/bctides).
conda create -y -n coho_main -c conda-forge python=3.11 pyyaml python-dateutil \
    nco cdo cdsapi netcdf4 xarray scipy pandas matplotlib
conda activate coho_main

# Install the workflow package (editable). Exposes the `coho` command.
pip install -e $WF

# Create/verify all envs referenced by the config (creates coho_plot).
coho --setup-envs --config $CFG
```

**CDS/EWDS API credentials (one-time):** ERA5 uses the CDS endpoint; GloFAS uses
the EWDS endpoint. `cdsapi` reads credentials from `~/.cdsapirc`. The workflow
hard-codes the EWDS URL for GloFAS, so `.cdsapirc` only needs the CDS URL:

```bash
cat ~/.cdsapirc
# url: https://cds.climate.copernicus.eu/api
# key: <your-api-key>
```
Register at https://cds.climate.copernicus.eu if missing. The same key works
for both CDS and EWDS.

**GloFAS licence (one-time):** accept the CEMS-FLOODS licence in your browser
while logged in to Copernicus:
https://ewds.climate.copernicus.eu/datasets/cems-glofas-historical?tab=download#manage-licences

---

## 3. One-time: initialize the directory tree

```bash
conda activate coho_main
coho --init --config $CFG
```

Creates under `$SWF_PROJ/M01/`:
```
fix/   bin/   logs/
raw/hycom/{ssh,ts,uv}/   raw/era5/   raw/glofas/
I01/I01_YYYYMM/   R01/R01_YYYYMM/   P01/P01_YYYYMM/
D01/D01_YYYYMM/   D01/D01_fix/   D01/logs/
```

Verify:
```bash
ls $SWF_PROJ/M01
ls $SWF_PROJ/M01/raw
ls $SWF_PROJ/M01/I01 | head
```

**Copy fixed mesh files into `fix/`:**
```bash
cp /path/to/hgrid.gr3              $SWF_PROJ/M01/fix/
cp /path/to/hgrid.ll               $SWF_PROJ/M01/fix/
cp /path/to/vgrid.in               $SWF_PROJ/M01/fix/   # or let gen_vgrid make it (section 4)
cp /path/to/TEM_nudge.gr3          $SWF_PROJ/M01/fix/
cp /path/to/SAL_nudge.gr3          $SWF_PROJ/M01/fix/
cp /path/to/albedo.gr3             $SWF_PROJ/M01/fix/
cp /path/to/diffmin.gr3            $SWF_PROJ/M01/fix/
cp /path/to/diffmax.gr3            $SWF_PROJ/M01/fix/
cp /path/to/watertype.gr3          $SWF_PROJ/M01/fix/
cp /path/to/shapiro.gr3            $SWF_PROJ/M01/fix/
cp /path/to/windrot_geo2proj.gr3   $SWF_PROJ/M01/fix/
cp /path/to/rough.gr3              $SWF_PROJ/M01/fix/   # or drag.gr3 / manning.gr3
```

`--new-project` already copied the starter files `param.nml`, `run_test` and
`run_comb` into `fix/`. Review them (in the job cards `-N/-n` must match your
partitioning: compute cores of `partition.prop` + scribes), then check what
is still missing:

```bash
coho --check-fix --config $CFG
# Required: ... MISSING ...  -> copy those files; Expected: setup_run skips a missing one with a NOTE
```

### 3b. Build the executables

`bin/` is filled by the build phase from `$CFG/build.yaml`: SCHISM (and its
HYCOM, combine and partition utilities for this model) are cloned/fetched into
`build.source_root`, compiled by one SLURM job per target, and installed into
`$SWF_PROJ/M01/bin/` under the names of `executables:` in `project.yaml`.
Run it on a login node (git is only available there), in a terminal you keep
open: the first build takes a while (about an hour for UFS + WW3).

```bash
conda activate coho_main
coho --run --phase build --config $CFG
squeue -u $USER
tail -n 3 $SWF_PROJ/M01/logs/build_*.out      # each ends with "=== build <target> complete ==="
ls -l $SWF_PROJ/M01/bin
head -40 $SWF_PROJ/M01/bin/BUILD_INFO.yaml    # commit, options, modules, sha256 of each file
```

A second run says `up to date ... skipping` for every target. To rebuild one
target delete `$SWF_PROJ/M01/build/<target>.done` (or change its block in
`build.yaml`). Details: README, "Building the executables".

> **IMPORTANT — HYCOM utilities.** `bin/` gets two builds of each of
> `gen_hot_from_hycom_0`, `gen_3Dth_from_hycom` and `gen_nudge_from_hycom`:
> `_noscaling` and `_noscaling_lonshift`. Both expect unpacked float data (our
> HYCOM files are unpacked at download with `ncpdq -U`); the stock SCHISM
> utilities apply `scale_factor * 1e-3 + 20` and give wrong values. The
> utilities do **not** convert longitudes, so mesh and HYCOM must share a
> convention: before submitting `gen_hotstart` / `gen_3Dth` / `gen_nudge` the
> workflow compares `fix/hgrid.ll` with the HYCOM `xlon` (this project:
> both 0-360 -> plain executables) and stops if no mesh node is inside the
> HYCOM grid. Without that, every node falls "outside" the HYCOM grid and the
> utilities silently write the constants of `gen_*_from_nc.in` (this happened
> in the first M11 to M14 runs: open-boundary T=10, S=0, u=v=elev=0).

---

## 3c. Optional — replicate an existing project on a new mesh

For a new mesh of the **same domain** (e.g. M26 = M21 on another mesh), put the
new `hgrid.gr3`, `hgrid.ll` (with the DEM bathymetry) and `vgrid.in` (or
`gen_vgrid`, section 4) in `fix/` and set in `modelsetup.yaml`:

```yaml
replicate_from: /work2/noaa/nos-surge/felicioc/STOFS_3D_AK/M21
replicate_depth: false     # true: take the source mesh's depths instead
```

```bash
coho --run --phase setup --only replicate_fix --config $CFG
```

It writes the property `.gr3` files (linear inside the source mesh, nearest
outside; `watertype` nearest) and `tvd.prop` (nearest element centroid), links
`station.in` and the river CSVs, and copies `param.nml`/`run_test`/`run_comb`
when they are still the starter templates. Files already in `fix/` are kept.
Review `dt` (and `nspool`, `ihfskip`, `nspool_sta`) and the cores in
`run_test`; make `partition.prop` for the new mesh. The distances, the points
outside the source mesh and the value ranges are in `fix/replicate_fix.txt`.

## 4. Setup phase — fix/ files from the mesh (once per project)

The setup phase makes the `fix/` files that depend only on the mesh, in this
order: `gen_vgrid`, `gen_partition`, `replicate_fix`, `gen_estuary` (plus
`gen_wwmbnd` / `gen_ww3_mesh` / `gen_ww3_points` for the wave models), then
`inspect_mesh`. Their settings are in `$CFG/modelsetup.yaml`, their flags in
the `# Setup` section of `$CFG/steps.yaml`. A file already in `fix/` is kept.
`--phase all` runs the setup phase after the build; alone:

```bash
conda activate coho_main
coho --run --phase setup --config $CFG 2>&1 | tee $SWF_PROJ/M01/logs/setup.log
```

### Step 4A — gen_vgrid (optional)

Makes `fix/vgrid.in` (localized sigma) from `fix/hgrid.gr3` when you do not
supply one. Uncomment one of the two examples in `modelsetup.yaml` (Alaska:
up to 51 levels; STOFS-3D-Atlantic: up to 49) or copy one and edit it, then
set `gen_vgrid: true`:

```bash
coho --run --phase setup --only gen_vgrid --config $CFG
cat $SWF_PROJ/M01/vgrid_work/gen_vgrid.log    # nvrt, prisms, average layers
head -c 300 $SWF_PROJ/M01/fix/vgrid.in; echo
```

It stops with a message if the mesh is deeper than the last class, or if a
node would get fewer than 2 levels. `vgrid_work/nlev.gr3` holds the number of
levels at each node (plot it like a `.gr3`). If you change the classes, move
`fix/vgrid.in` aside first and remake `partition.prop` afterwards
(`gen_partition`), since the partition is weighted by the levels.

### Step 4B — gen_estuary (once, interactive)

Creates `fix/estuary.gr3` and the three Fortran `.in` control files in `bin/`.
```bash
coho --run --phase setup --only gen_estuary --config $CFG
```

Verify:
```bash
wc -l $SWF_PROJ/M01/fix/estuary.gr3
wc -l $SWF_PROJ/M01/fix/hgrid.gr3   # node counts should match
ls -lh $SWF_PROJ/M01/bin/*.in
```

### Step 4C — inspect_mesh (SLURM)

Diagnostic plots of all `fix/` input files, mesh resolution, and vertical
layers → `D01/D01_fix/`.

```bash
coho --run --phase setup --only inspect_mesh --config $CFG
```

Monitor and verify:
```bash
squeue -u $USER
cat $SWF_PROJ/M01/logs/inspect_mesh.out
ls -lh $SWF_PROJ/M01/D01/D01_fix/
# expect: bathymetry.jpg  albedo.jpg  diffmin.jpg  diffmax.jpg
#         watertype.jpg   shapiro.jpg  windrot_geo2proj.jpg
#         bottom_friction.jpg  TEM_nudge.jpg  SAL_nudge.jpg
#         mesh_resolution.jpg  vertical_layers.jpg
#         (estuary.jpg once gen_estuary has run)
```

If OOM: increase `inspect_mem` in `$CFG/project.yaml` (default 16G).
Re-run: `rm $SWF_PROJ/M01/D01/D01_fix/inspect_mesh.done` and resubmit.

---

## 5. Step 1 — Download HYCOM (DTN only, internet required)

Edit `$CFG/steps.yaml` — set only `download_hycom: true`.

```bash
ssh hercules-dtn.hpc.msstate.edu
export WF=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/nos-coho
export CFG=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/M01/config
export SWF_PROJ=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK
conda activate coho_main

coho --run --config $CFG \
    2>&1 | tee $SWF_PROJ/M01/logs/hycom_download.log
```

Downloads day-by-day into `raw/hycom/{ssh,ts,uv}/`; resume-safe; runs a
stale-data check after each month and stops if a month looks stale.

Verify:
```bash
ncdump -h $SWF_PROJ/M01/raw/hycom/ts/ts_20241001.nc | grep -E "water_temp|salinity|time ="
```

---

## 5b. Step 1b — Download ERA5 (DTN only, internet required)

Edit `$CFG/steps.yaml` — set only `download_era5: true`.

```bash
ssh hercules-dtn.hpc.msstate.edu
export WF=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/nos-coho
export CFG=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/M01/config
export SWF_PROJ=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK
conda activate coho_main

coho --run --config $CFG \
    2>&1 | tee $SWF_PROJ/M01/logs/era5_download.log
```

Downloads one file per month into `raw/era5/YYYY/era5_YYYYMM.nc`. Resume-safe.

Verify:
```bash
ncdump -h $SWF_PROJ/M01/raw/era5/2024/era5_202409.nc | grep -E "u10|t2m|time ="
```

---

## 5c. Step 1c — Download GloFAS (DTN only, internet required)

GloFAS is downloaded annually (one file per year). The EWDS endpoint is used
regardless of what URL is in `~/.cdsapirc`.

**Prerequisite:** accept the CEMS-FLOODS licence (one-time, in browser):
https://ewds.climate.copernicus.eu/datasets/cems-glofas-historical?tab=download#manage-licences

Edit `$CFG/steps.yaml` — set only `download_glofas: true`.

```bash
ssh hercules-dtn.hpc.msstate.edu
export WF=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/nos-coho
export CFG=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/M01/config
export SWF_PROJ=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK
conda activate coho_main

coho --run --config $CFG \
    2>&1 | tee $SWF_PROJ/M01/logs/glofas_download.log
```

Downloads one file per year into `raw/glofas/YYYY/glofas_YYYY.nc`
(`avg_dis`, m³/s, 0.05° grid, clipped to the domain). Resume-safe.

Verify:
```bash
ncdump -h $SWF_PROJ/M01/raw/glofas/2025/glofas_2025.nc
# expect: avg_dis(valid_time, latitude, longitude)
```

---

## 6. Step 2 — Aggregate HYCOM into monthly SCHISM stacks (any node)

Edit `$CFG/steps.yaml` — set only `aggregate_hycom: true`.

```bash
conda activate coho_main
coho --run --config $CFG \
    2>&1 | tee $SWF_PROJ/M01/logs/hycom_aggregate.log
```

Writes `SSH_1.nc`, `TS_1.nc`, `UV_1.nc` into each `I01_YYYYMM/`. TS is
converted to potential temperature and renamed to `temperature`.

**Critical check:**
```bash
ncdump -h $SWF_PROJ/M01/I01/I01_202410/TS_1.nc | grep -E "temperature|salinity|time ="
# Must show 'temperature' (not 'water_temp') and 'salinity'
```

---

## 6b. Step 2 — Generate sflux files (SLURM array)

Edit `$CFG/steps.yaml` — set only `gen_sflux: true`.

```bash
conda activate coho_main
coho --run --config $CFG
```

Monitor:
```bash
squeue -u $USER
cat $SWF_PROJ/M01/logs/gen_sflux_1.out
ls $SWF_PROJ/M01/I01/I01_202409/sflux/
# expect: sflux_air_1.1.nc ... sflux_prc_1.1.nc ... sflux_rad_1.1.nc ...
#         sflux_inputs.txt  gen_sflux.done
```

Re-run a month: `rm $SWF_PROJ/M01/I01/I01_202410/sflux/gen_sflux.done`.

---

## 7. Step 2 — Debug plots (SLURM job arrays, optional)

HYCOM debug GIFs — set only `plot_hycom: true`; sflux GIFs — set only
`plot_sflux: true`.

```bash
conda activate coho_main
coho --run --config $CFG
```

Monitor:
```bash
squeue -u $USER
ls -lh $SWF_PROJ/M01/D01/D01_202410/
# HYCOM_temperature_202410.gif  HYCOM_salinity_202410.gif  HYCOM_ssh_202410.gif
```

If OOM: increase `plot_mem` / `plot_sflux_mem` in `$CFG/project.yaml`.

---

## 8. Phase 3 — SCHISM preprocessing

### Step 3B — gen_bctides (interactive, once per month)

TPXO9 → `bctides.in` per month. Uses `open_boundary_flags`,
`tidal_constituents`, `tobc`, `sobc` from `$CFG/schism.yaml`.

**Prerequisites:**
```bash
ls ~/.local/share/tpxo/            # expect: h_tpxo9.v1.nc  u_tpxo9.v1.nc
python -c "import scipy; print('scipy OK')"
```

Edit `$CFG/steps.yaml` — set only `gen_bctides: true`.

```bash
conda activate coho_main
coho --run --config $CFG \
    2>&1 | tee $SWF_PROJ/M01/logs/gen_bctides.log
```

Verify:
```bash
ls $SWF_PROJ/M01/I01/I01_*/bctides.done | wc -l   # should equal number of months
head -20 $SWF_PROJ/M01/I01/I01_202409/bctides.in
```

Line 1 is `0 !nf_flag (0: static nodal factors); <start> UTC`: SCHISM master
(since Nov 2026) reads it as the nodal-factor flag; older builds skip it.

Re-run a month: `rm $SWF_PROJ/M01/I01/I01_202410/bctides.done`.

### Step 3C — gen_source (interactive, once per month)

GloFAS discharge → `source.nc` per month.

**Prerequisites — prepare two CSV files (one-time):**
1. In QGIS create `source_glofas.csv` (a point on each GloFAS 0.05° node to
   extract), columns `id,lon,lat`.
2. Copy it as `source_schism.csv`, moving each point to the injection location
   inside the SCHISM mesh (keep the same `id`).
3. Copy both to `fix/`:
```bash
cp /path/to/source_glofas.csv  $SWF_PROJ/M01/fix/
cp /path/to/source_schism.csv  $SWF_PROJ/M01/fix/
```

Edit `$CFG/steps.yaml` — set only `gen_source: true`.

```bash
conda activate coho_main
coho --run --config $CFG \
    2>&1 | tee $SWF_PROJ/M01/logs/gen_source.log
```

The script prints the distance from each `source_schism` point to the nearest
element centroid per month; `*** LARGE ***` (>0.5°) flags a suspect placement.

Verify:
```bash
ncdump -h $SWF_PROJ/M01/I01/I01_202409/source.nc
# expect: source_elem(nsources), vsource(time_vsource, nsources),
#         msource(time_msource, ntracers, nsources)
```

Re-run a month: `rm $SWF_PROJ/M01/I01/I01_202410/source.nc`.

### Step 3D — gen_param (interactive)

Writes `param.nml` per month with correct dates and hotstart chaining. Set only
`gen_param: true`.

```bash
conda activate coho_main
coho --run --config $CFG
```

### Step 3E — gen_hotstart (SLURM, once, first month only)

Set only `gen_hotstart: true`.

```bash
conda activate coho_main
coho --run --config $CFG
```

Monitor:
```bash
squeue -u $USER
cat $SWF_PROJ/M01/logs/gen_hotstart.out
ls -lh $SWF_PROJ/M01/I01/I01_202409/hotstart.nc
```

Before submitting, the console prints the longitude check, e.g.
`Longitude check (gen_hotstart): mesh 157.00..220.00, HYCOM 150.00..230.00`
`mesh nodes inside HYCOM: unshifted 100.0 %, shifted 0.0 %  -> ... no shift`.
The job writes `gen_hotstart.done` only if `fort.11` is empty and
`hotstart.nc` exists.

### Step 3F — gen_3Dth (SLURM array, every month)

Set only `gen_3Dth: true`.

```bash
conda activate coho_main
coho --run --config $CFG
```

Monitor:
```bash
squeue -u $USER
ls -lh $SWF_PROJ/M01/I01/I01_202410/
# expect: elev2D.th.nc  uv3D.th.nc  TEM_3D.th.nc  SAL_3D.th.nc  gen_3Dth.done
```

Re-run a month: `rm $SWF_PROJ/M01/I01/I01_202410/gen_3Dth.done`.

`gen_3Dth.done` is written only if `fort.11` is empty and the four files have
time records (`ncdump -h` shows `time = UNLIMITED ; // (N currently)` with
N > 0). `fort.20` holds progress lines, not errors.

### Step 3G — gen_nudge (SLURM array, every month)

Set only `gen_nudge: true`.

```bash
conda activate coho_main
coho --run --config $CFG
```

Monitor:
```bash
squeue -u $USER
ls -lh $SWF_PROJ/M01/I01/I01_202410/
# expect: TEM_nu.nc  SAL_nu.nc  gen_nudge.done
```

### Step 3H — plot_hycom_outputs (SLURM array, verification + figures)

Set only `plot_hycom_outputs: true`. It runs after `gen_hotstart`, `gen_3Dth`
and `gen_nudge` (when they are submitted in the same invocation it waits for
them with `afterany`) and checks every group:

```bash
conda activate coho_main
coho --run --config $CFG
cat $SWF_PROJ/M01/D01/D01_202410/plot_hycom_outputs.txt     # PASS / FAIL + warnings
ls $SWF_PROJ/M01/D01/D01_202410/HYCOM_outputs_*.jpg         # boundary vs HYCOM, nudging, hotstart
```

`FAIL` (no sentinel; `--phase all` stops) means a boundary or nudging file is
missing, empty or **constant** (e.g. `TEM_3D.th.nc: constant (10)`: HYCOM
was not used). `WARN` lines report values outside the expected range or a
large mean difference from the nearest HYCOM value at the open boundary (day
0; validated runs give about 0.03 degC, 0.02 psu, 0.002 m). Open the boundary
figure once: surface T, S, SSH and speed along the open boundary, SCHISM file
vs HYCOM.

---

## 9. Phase 4 — Run management

### Step 9a — setup_run (interactive, fast)

Populates every `R01/R01_YYYYMM/` run directory: symlinks `fix/` mesh files and
`I01_YYYYMM/` inputs, copies the SCHISM executable, creates `outputs/` with
placeholder files (`staout_1..9`, `flux.out`, `combine_hotstart7.exe`), adapts
`run_test` and `run_comb` job cards with per-month names and the correct
hotstart step number, and renders `auto_hotstart.py` into each run directory.

**Prerequisites:**
- All Phase 3 preprocessing done for every month
- `fix/run_test` and `fix/run_comb` job card templates present in `M01/fix/`
- `bin/pschism_*` and `bin/combine_hotstart7.exe` present in `M01/bin/`
  (built in step 3b; `--check-fix` also warns if `fix/run_test` runs a
  different executable than `executables.schism`)
- The `executables:` block of `$CFG/project.yaml` (already in the template)
  names them; it must agree with `build.yaml`:
  ```yaml
  executables:
    gen_hotstart: gen_hot_from_hycom_0_noscaling.exe
    gen_3Dth:     gen_3Dth_from_hycom_noscaling.exe
    gen_nudge:    gen_nudge_from_hycom_noscaling.exe
    schism:           pschism_HERCULES_NO_PARMETIS_PREC_EVAP_BLD_STANDALONE_SH_MEM_COMM_TVD-VL
    combine_hotstart: combine_hotstart7.exe
  ```
- `chain_hotstart: true` (in `schism.yaml`, already present in the template
  set copied in section 1) enables automatic chaining.

Edit `$CFG/steps.yaml` — set only `setup_run: true`.

```bash
conda activate coho_main
coho --run --phase run --config $CFG \
    2>&1 | tee $SWF_PROJ/M01/logs/setup_run_$(date +%Y%m%d_%H%M%S).log
```

Verify:
```bash
ls -lh $SWF_PROJ/M01/R01/R01_202512/
# expect: hgrid.gr3 (symlink)  vgrid.in (symlink)  bctides.in (symlink)
#         param.nml (symlink)   source.nc (symlink)  sflux/ (symlink)
#         TEM_3D.th.nc (symlink)  SAL_3D.th.nc (symlink)  elev2D.th.nc (symlink)
#         uv3D.th.nc (symlink)  TEM_nu.nc (symlink)  SAL_nu.nc (symlink)
#         hotstart.nc (symlink, month 1 ONLY — -> I01_202512/hotstart.nc)
#         pschism_HERCULES_... (copied executable)
#         run_test  run_comb  auto_hotstart.py  outputs/  setup_run.done

# Job card names
grep "SBATCH -J" $SWF_PROJ/M01/R01/R01_202512/run_test    # -> R01_01
grep "SBATCH -J" $SWF_PROJ/M01/R01/R01_202601/run_test    # -> R01_02

# Combine step in run_comb
grep "combine_hotstart7" $SWF_PROJ/M01/R01/R01_202512/run_comb
# expect: ./combine_hotstart7.exe -i 44640   (step = nhot_write from param.nml)

# outputs/ placeholders
ls $SWF_PROJ/M01/R01/R01_202512/outputs/
# expect: staout_1 .. staout_20  flux.out  combine_hotstart7.exe

# Month 2 should NOT have hotstart.nc yet (chained at run time):
ls -la $SWF_PROJ/M01/R01/R01_202601/hotstart.nc  # should say "No such file"
```

Re-run a month: `rm $SWF_PROJ/M01/R01/R01_YYYYMM/setup_run.done`

---

### Step 9b — submit_run (blocking — keep the terminal open)

Calls `auto_hotstart.py` for the first pending month. That script:
1. Submits `run_test` via sbatch (the SCHISM MPI job)
2. Polls squeue (60 s for the first 5 polls, then 5 / 20 / 30 min, then every
   60 min); checks `outputs/mirror.out` for TIME STEP advancement and cancels a
   hung job. A failed `squeue` call is retried and never treated as "job
   finished". After the job leaves the queue, a SCHISM/MPI error signature
   (`fatal.error`, `err2.out`, `ABORT`) stops the chain with the details; any
   other failure (node failure, OOM, ...) is resubmitted up to 5 times
3. When the run finishes ("Run completed successfully" in `mirror.out`):
   - Submits `run_comb` to run `combine_hotstart7.exe -i <nhot_write>` inside `outputs/`
   - Waits for the combine job to finish
   - Verifies `outputs/hotstart_it=<nhot_write>.nc` was created
   - Symlinks it as `R01_202601/hotstart.nc`
   - Writes `run.done` in this month's run dir
   - Launches `R01_202601/auto_hotstart.py` (if `chain_hotstart: true`)

**This command is BLOCKING.** Run it in a terminal you keep open (if the
connection drops, see "Resume behavior" below):

```bash
export WF=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/nos-coho
export CFG=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK/M01/config
export SWF_PROJ=/work2/noaa/nos-surge/felicioc/STOFS_3D_AK
conda activate coho_main
```

Edit `$CFG/steps.yaml` — set `setup_run: false`, `submit_run: true`.

```bash
coho --run --phase run --config $CFG \
    2>&1 | tee $SWF_PROJ/M01/logs/submit_run_$(date +%Y%m%d_%H%M%S).log
```

Monitor from another terminal while the run is going:
```bash
# Which jobs are running
squeue -u $USER

# Live auto_hotstart output for the current month
tail -f $SWF_PROJ/M01/R01/R01_202512/scrn.out

# SCHISM time stepping
tail -f $SWF_PROJ/M01/R01/R01_202512/outputs/mirror.out

# Which months have finished
ls $SWF_PROJ/M01/R01/R01_*/run.done

# Hotstart chaining check (after month 1 finishes)
ls -la $SWF_PROJ/M01/R01/R01_202601/hotstart.nc
# expect: symlink -> /work2/.../R01_202512/outputs/hotstart_it=44640.nc
```

**Resume behavior:** if your session drops, the SLURM jobs keep running.
Wait until `squeue -u $USER` shows no job of this project, then re-run
`coho --run --phase run --only submit_run --config $CFG` from a fresh
session: months with `run.done` are skipped and the loop resumes from the
first pending month. (Starting it while a job is still queued or running
submits a second copy of that job.)

Re-run a specific month from scratch:
```bash
rm $SWF_PROJ/M01/R01/R01_202512/run.done
# Also remove the next month's hotstart symlink if it was already created:
rm -f $SWF_PROJ/M01/R01/R01_202601/hotstart.nc
coho --run --phase run --only submit_run --config $CFG
```

---

## 10. Phase 5 — Post-processing

All Phase 5 behavior is configured in `postprocess.yaml` (already copied with
the template set in section 1).

Edit it to choose variables, layers, color scales, temporal cadence, the SST
matching mode, and frame retention. All plots overlay the 200 m and 2000 m
isobaths.

### Step 10a — diag_run_plots (per-stack diagnostics DURING the run)

> Only available for `model_type: schism`. SCHISM+WWM and the UFS-based
> models do not support in-run diagnostics; the flag is ignored with an
> `[N/A]` line.

Enable **before** `setup_run` so the hook is baked into each run directory's
`auto_hotstart.py`. (After changing it later, delete
`R01/R01_*/setup_run.done` and re-run `setup_run`.) As each SCHISM output stack (`out2d_N.nc` + its 3D
siblings) finishes, `auto_hotstart.py` submits a small SLURM job that writes
one diagnostic image per timestep per variable to
`D01/D01_YYYYMM/diag/`. No GIFs — this is for watching run health live.

```bash
# In steps.yaml: diag_run_plots: true   (set before running setup_run)
coho --run --phase run --only setup_run  --config $CFG
coho --run --phase run --only submit_run --config $CFG   # foreground; keep the terminal open
# Watch:
ls $SWF_PROJ/M01/D01/D01_202512/diag/
```

### Step 10b — download_sst (DTN, satellite SST)

Downloads the LEO L3S-DY daily satellite SST and subsets it to your domain,
one file per day, into `M01/obs/sst_leo/`.

```bash
ssh hercules-dtn.hpc.msstate.edu
conda activate coho_main
# In steps.yaml: download_sst: true
coho --run --phase postprocess --only download_sst --config $CFG \
    2>&1 | tee $SWF_PROJ/M01/logs/download_sst_$(date +%Y%m%d_%H%M%S).log
# Verify:
ncdump -h $SWF_PROJ/M01/obs/sst_leo/leosst_20251201.nc   # vars: lon, lat, sst (degC)
```

### Step 10c — plot_outputs (full-run field GIFs)

Two SLURM jobs are submitted: a parallel array (one task per output file) that
renders frames, and a serial job (`afterok`) that assembles per-variable GIFs
into `P01/P01_plot_outputs/`.

```bash
conda activate coho_main
# In steps.yaml: plot_outputs: true
coho --run --phase postprocess --only plot_outputs --config $CFG
squeue -u $USER
ls $SWF_PROJ/M01/P01/P01_plot_outputs/*.gif
```

### Step 10d — compare_sst (model vs satellite SST GIF)

Requires `download_sst` to have run. Parallel per-day frames (model daily-mean
SST vs satellite, two panels) + serial GIF assembly into `P01/P01_compare_sst/`.

```bash
conda activate coho_main
# In steps.yaml: compare_sst: true
coho --run --phase postprocess --only compare_sst --config $CFG
squeue -u $USER
ls $SWF_PROJ/M01/P01/P01_compare_sst/compare_sst.gif
```

> **SST matching:** the LEO L3S-DY product is a daily collated field, so the
> model side is a **daily mean** of SCHISM surface temperature by default
> (`sst_match: daily_mean`). Switch to `nearest` in `postprocess.yaml` to use
> the model timestep closest to 12:00Z instead.

### Step 10e — download_coops (DTN, CO-OPS station observations)

Parses `fix/station.in`, downloads NOAA CO-OPS observations for every valid
CO-OPS station (water level, water temperature, air pressure, wind), one CSV
per station/product/month into `M01/obs/coops/`. Resume-safe (existing months
skipped). CO-OPS 6-minute data is capped at one month per request.

```bash
ssh hercules-dtn.hpc.msstate.edu
conda activate coho_main
# In steps.yaml: download_coops: true
coho --run --phase postprocess --only download_coops --config $CFG \
    2>&1 | tee $SWF_PROJ/M01/logs/download_coops_$(date +%Y%m%d_%H%M%S).log
# Verify:
ls $SWF_PROJ/M01/obs/coops/ | head
# e.g. 9459450_water_level_202509.csv  9459450_water_temperature_202509.csv
```

> **station.in convention.** Only lines whose comment is exactly
> `![VARS],<id>,<SOURCE>,<name>` are used, e.g.
> `1 199.496 55.332 0.0 ![WL,T],9459450,CO-OPS,Sand Point`. Lines without a
> bracket (`! modulation1`) or missing the id (`![CU],CO-OPS,UNI1901`) are
> ignored. Datum for water level is set by `coops_datum` in postprocess.yaml
> (default MSL). Restrict variables with `coops_variables`.

### Step 10e.2 — download_ndbc (DTN, NDBC buoy observations)

Parses `fix/station.in`, downloads NOAA NDBC standard-met observations for
every valid NDBC station, one CSV per station/year into `M01/obs/ndbc/`. Past
years use the annual historical file; the current year is assembled from the
completed-month files plus the realtime 45-day file (so there are no gaps).
Resume-safe for past years (immutable); the current year is always refreshed.

```bash
ssh hercules-dtn.hpc.msstate.edu
conda activate coho_main
# In steps.yaml: download_ndbc: true
coho --run --phase postprocess --only download_ndbc --config $CFG \
    2>&1 | tee $SWF_PROJ/M01/logs/download_ndbc_$(date +%Y%m%d_%H%M%S).log
# Verify:
ls $SWF_PROJ/M01/obs/ndbc/     # e.g. 46035_2025.csv
```

> **NDBC variable mapping.** NDBC stdmet columns map to the model as
> WTMP→T (staout_5), PRES→air_pressure (staout_2), WSPD/WDIR→wind (staout_3/4,
> via u/v). NDBC has no water level. Only the variables in each station's VARS
> bracket are assessed by `station_skill`.

### Step 10f — station_skill (interactive, obs vs model + skill CSV)

Requires `download_coops` and/or `download_ndbc` to have run. Reads
`obs/coops/` + `obs/ndbc/` and the model `R01_YYYYMM/outputs/staout_*`,
produces obs-vs-model time-series plots (with bias/RMSE/R² in the legend) and a
`skill_metrics.csv`, into `P01/P01_station_skill/`. Only the variables named in
each station's VARS bracket are assessed.

```bash
conda activate coho_plot   # (or coho_main; matplotlib is in coho_plot)
# In steps.yaml: station_skill: true
coho --run --phase postprocess --only station_skill --config $CFG
ls $SWF_PROJ/M01/P01/P01_station_skill/
cat $SWF_PROJ/M01/P01/P01_station_skill/skill_metrics.csv
```

Variables are chosen from each station's `![VARS]` bracket: `WL`/`ELEV`,
`T`, `S` (salinity; CO-OPS stations with a salinity sensor only), `air_pressure`
and `wind`. The model column is selected by the station's line index in
`station.in`, so stations listed at several depths are handled correctly.

> **Re-running for a sub-period.** Set `station_skill_start` /
> `station_skill_end` in `postprocess.yaml` (format YYYY-MM-DD; null = whole
> run) and re-run `station_skill`. No re-download is needed — it just re-slices
> the already-downloaded observations and model output. `station_skill_resample`
> (default `1H`) sets the cadence for the skill metrics.

> **Y-axes.** All figures of one variable share the same y-axis range (min/max
> of the observed and model values of every station in the window, +5 %; the
> two wind components share one range), so stations can be compared side by
> side; the ranges are printed at the end of the step. `station_skill_ylim:
> station` in `postprocess.yaml` gives each figure its own range instead.

### Step 10g — download_seaice + compare_seaice (sea-ice models)

For `schism_mice`, `ufs_schism_cice` and `schism_wwm_mice` (on by default for
them). `download_seaice` (DTN) gets the daily NOAA/NSIDC sea-ice concentration
CDR into `obs/seaice_nsidc/`; `compare_seaice` (SLURM: one array over the days,
then one job for the GIFs/CSV) compares the model's daily-mean concentration
with it on the 25 km NSIDC cells covered by the mesh.

```bash
coho --run --phase postprocess --only download_seaice --config $CFG   # DTN
coho --run --phase postprocess --only compare_seaice  --config $CFG   # login node
ls $SWF_PROJ/M01/P01/P01_compare_seaice/
# compare_seaice.gif (model and NSIDC), compare_seaice_diff.gif (model - NSIDC),
# compare_seaice_stats.csv, compare_seaice_timeseries.png, frames/, stats/
```

`compare_seaice_start` / `compare_seaice_end` limit the days (e.g. to the part
of a run that has finished). To redo it, move `compare_seaice.done` aside.
Another project's downloads can be used by linking its folder:
`ln -s $SWF_PROJ/M51/obs/seaice_nsidc $SWF_PROJ/M61/obs/seaice_nsidc`.

---

## 11. Phase 5 extras — Argo, waves and altimetry

These steps are configured in `postprocess.yaml` (keys documented inline).
More evaluation steps (tidal analysis, geostrophic currents vs altimetry,
vertical sections, the cold pool, gliders, ICESat-2) are described in the
[evaluation pages](../docs/guide/evaluation/index.md) of the user guide; the
[Gaea tutorial](gaea.md#more-evaluation-tides-currents-sections-cold-pool-gliders-icesat-2)
shows the commands, which are the same here.

```bash
# Argo float profiles vs model T/S (all models)
coho --run --phase postprocess --only download_argo  --config $CFG   # DTN
coho --run --phase postprocess --only collocate_argo --config $CFG   # SLURM array + merge (+ plots if plot_argo: true)
coho --run --phase postprocess --only plot_argo      --config $CFG   # location map, skill histograms, profile matrix

# Waves (SCHISM+WWM and UFS-SCHISM+WW3 only)
coho --run --phase postprocess --only download_ndbc        --config $CFG   # DTN (needs [HS,TM01,DM] tokens in station.in)
coho --run --phase postprocess --only wave_skill           --config $CFG   # NDBC Hs/period/direction vs model stations
coho --run --phase postprocess --only download_altimetry   --config $CFG   # DTN (CCI needs CCI_FTP_USER / CCI_FTP_PASS)
coho --run --phase postprocess --only collocate_altimetry  --config $CFG   # SLURM array + merge
coho --run --phase postprocess --only plot_altimetry       --config $CFG
```

Wave direction (`DM`) metrics use circular statistics (wrapped differences,
circular mean).

---

## 12. SCHISM + WWM (`model_type: schism_wwm`)

Differences from standalone SCHISM:

```bash
coho --new-project --model schism_wwm --id 01 --dir $SWF_PROJ   # reference run M13
```

This set already includes the self-contained `schism_wwm.yaml` (SCHISM keys
+ `wwm_*`); do not keep a separate `schism.yaml` (it would be ignored).
`build.yaml` builds the SCHISM executable with `USE_WWM: true`.

- `fix/wwminput.nml` is a starter file (from M13). `hgrid_WWM.gr3` (the grid WWM reads) is the SCHISM mesh: `gen_wwmbnd` links it to `hgrid.ll` when it is not in `fix/`.
- `schism_wwm.yaml` holds only the WWM keys. SCHISM keys (`estuary_temp`,
  `tidal_constituents`, ...) have code defaults; copy any you want to change
  from `schism.yaml` into `schism_wwm.yaml`.
- In `project.yaml`: `model_type: schism_wwm` and
  `executables.schism_wwm: <WWM-enabled SCHISM executable>`.
- Extra steps (`gen_wwmbnd` in the setup phase, `gen_wwminput` after `gen_param`):

```bash
# steps.yaml: gen_wwmbnd: true  (once)  then  gen_wwminput: true
coho --run --phase setup --only gen_wwmbnd --config $CFG   # fix/wwmbnd.gr3 from hgrid.gr3
coho --run --only gen_wwminput --config $CFG   # I01_<g>/wwminput.nml per group
```

`BEGTC` / `ENDTC` in each `wwminput.nml` come from that group's
`param.nml` (`start_*` and `start + rnday`), so WWM always covers the same
window as SCHISM. The `&STATION` block is generated from `fix/station.in`
(surface entries), not copied from the template.

- `setup_run` / `submit_run` are used as in section 9; the WWM hotfile
  (`hotfile_out_WWM.nc`) is chained to the next group.
- `diag_run_plots` is not supported for `schism_wwm` (ignored with `[N/A]`).

---

## 13. UFS-SCHISM (`model_type: ufs_schism`)

DATM forcing + CMEPS mediator + SCHISM (old I/O: `schout_*.nc`).

```bash
coho --new-project --model ufs_schism --id 01 --dir $SWF_PROJ   # reference run M12
```

- `fix/` additionally holds the starter files `datm_in`, `datm.streams`,
  `fd_ufs.yaml` (the one shipped with the built UFS-Coastal version),
  `noahmptable.tbl`, `model_configure`; the build phase puts the UFS
  executable (`executables.ufs_schism` = `fv3_datm2sch.exe`),
  `modules.fv3_datm2sch.lua`, `combine_output11_MPI` and
  `combine_hotstart7.exe` into `bin/`. `run_test` loads that modulefile.
- Preprocessing order after the SCHISM steps of section 6-8
  (`aggregate_hycom`, `gen_sflux`, `gen_estuary`, `gen_bctides`, `gen_source`,
  `gen_param`, `gen_hotstart`, `gen_3Dth`, `gen_nudge`):

```bash
coho --run --only gen_datm            --config $CFG   # SLURM: sflux -> forcing/datm_<g>.nc
coho --run --only gen_esmf_mesh       --config $CFG   # SLURM: ESMF mesh of the DATM grid
coho --run --only plot_datm           --config $CFG   # optional debug GIFs
# interactive (need the DATM output above):
for s in gen_datm_in gen_datm_streams copy_fd_ufs copy_noahmptable \
         gen_model_configure copy_modulefiles gen_ufs_configure; do
  coho --run --only $s --config $CFG
done
```

  When several of these are enabled in one `coho --run`, the driver waits
  for `gen_datm` + `gen_esmf_mesh` before running the interactive ones.
- `setup_run` additionally links `forcing/` and `modulefiles/`, creates
  `RESTART/`, and renders `run_combine_output.sbatch`. Check:

```bash
ls $SWF_PROJ/M01/R01/R01_202512/
# expect also: forcing/  modulefiles/  RESTART/  run_combine_output.sbatch
#              datm_in  datm.streams  fd_ufs.yaml  model_configure  ufs.configure
```

- During `submit_run`, at the end of each group `auto_hotstart.py` runs
  `combine_output11_MPI` over all output stacks (`run_combine_output.sbatch`),
  combines the hotstart, and chains SCHISM hotstart + DATM restart
  (`ufs.cpld.datm.r.*.nc`, `rpointer.atm`) + mediator restart
  (`RESTART/ufs.cpld.cpl.r.*.nc`, `rpointer.cpl`) into the next group.
- Output is old I/O, so postprocessing (`plot_outputs`, `compare_sst`,
  `collocate_argo`) reads the combined `schout_*.nc` files automatically.
- **No in-run diagnostics**: `diag_run_plots` is not supported (partition
  files are only combined at the end of each group).
- `chain_hotstart: false` is for single-group tests: `submit_run` runs only
  the first pending group. To continue, put the next group's `hotstart.nc`,
  DATM/mediator (and WW3/CICE) restarts and pointer files in place and run
  `submit_run` again, or switch to `true`, move the remaining groups'
  `setup_run.done` aside, re-run `setup_run` and `submit_run`.

---

## 14. UFS-SCHISM + WW3 (`model_type: ufs_schism_ww3`)

Same as section 13 plus WW3:

```bash
coho --new-project --model ufs_schism_ww3 --id 01 --dir $SWF_PROJ   # reference run M14
```

- `ufs_schism_ww3.yaml` is **self-contained** (it does not inherit from
  `ufs_schism.yaml`). Update `*_petlist_bounds` to match your `fix/run_test`
  allocation before `setup_run`.
- `project.yaml`: `executables.ufs_schism_ww3`, optionally `executables.ww3_ounp`.
  The build target `ufs_datm2sch2ww3` (about an hour of compilation, so run
  the build phase alone first) installs `fv3_datm2sch2ww3.exe`,
  `modules.fv3_datm2sch2ww3.lua` and `ww3_ounp` (from the UFS build) into `bin/`.
- `fix/` additionally: the starter files `ww3_shel.nml`, `ww3_ounp.inp`,
  `namelists.nml`, `ww3_grid.nml`, plus `station.in` (yours; `ww3_points.list` is made from it by `gen_ww3_points` unless you provide one) and the
  mesh-specific files listed in `ww3_fix_files`. `mod_def.ww3`,
  `ST4TABUHF2.bin`, `ww3_ESMFmesh.nc` and `mesh.msh` are made by the step
  `gen_ww3_mesh` when they are not in `fix/` (it needs `fix/hgrid.ll`, the
  build's `ww3_grid` in `bin/`, and runs one SLURM job):

```bash
coho --run --phase setup --only gen_ww3_mesh --config $CFG
```

  The template's `fix/namelists.nml` has `IMPSOURCE = F` and
  `FMICHE = 0.800`: with implicit source terms (`T`, the older setting) WW3
  never applies its depth limiter, and in a storm Hs grew above the water
  depth at very shallow nodes until WW3 crashed (user guide, Known
  limitations, "WW3 in very shallow water"). A project made from an older
  template needs both changed before this step.
  `ww3_grid` stores these settings in `mod_def.ww3`; changing them later
  means moving `mod_def.ww3`, `ST4TABUHF2.bin` and `ww3_ESMFmesh.nc` aside and
  running the step again. Also check the mesh for elements that collapse in
  single precision (WW3 aborts with `AREA SMALLER ZERO IN PDLIB`).

  `mesh.msh` is written with the hgrid's node numbering. WW3 numbers its
  nodes in file order and the UFS cap takes element *i* of `ww3_ESMFmesh.nc`
  as WW3 node *i*, so the three files must keep the SCHISM order; the step
  refuses a mesh with nodes that no triangle uses and checks the ESMF mesh
  against `mesh.msh`. WW3 reads triangles only: each quad of the hgrid
  becomes two triangles (shorter diagonal) in `mesh.msh`, while SCHISM keeps
  its quads; the coupling is node-based, so this changes nothing in it. A
  triangle that collapses in single precision (WW3's node coordinates) is
  refused. Files that already exist are kept.
- Extra preprocessing steps (after `gen_param`):

```bash
coho --run --only gen_ww3_shel --config $CFG   # ww3_shel.nml per group (dates, cadences, restart)
coho --run --only gen_ww3_ounp --config $CFG   # ww3_ounp.inp per group
```

- `chain_ww3_restart` (default `true`): copy the WW3 restart
  (`ufs.cpld.ww3.r.*.nc`) into the next group. `false` cold-starts WW3 each
  group; DATM and mediator restarts are still chained. If your config was
  copied from an older template with `chain_ww3_restart: false`, WW3 keeps
  cold-starting until you set it to `true`.
- After each group `auto_hotstart.py` also converts the WW3 point output
  (`ww3_ounp`) to `ww3.<date>_tab.nc` for `wave_skill`.
- Postprocess extras: `plot_outputs_ww3` (field GIFs from
  `*.out_grd.ww3.nc`), `wave_skill`, `download_altimetry`,
  `collocate_altimetry`, `plot_altimetry` (section 11).

---

## 15. Sub-monthly grouping (`ndays`)

```yaml
# project.yaml
grouping: weekly        # aliases: daily (1), weekly (7), biweekly (14)
# or
grouping: ndays
group_ndays: 10
```

Group IDs become `YYYYMMDD` (the group start date): `I01_20250901/`,
`R01_20250901/`, ... The last group is shorter if `end_date` does not fall on
a boundary. Each forcing stack gets 3 extra read-ahead days. Everything else
(hotstart chaining, postprocessing windows) works unchanged. With monthly
grouping keep `start_date` on the 1st of a month; a warning is printed
otherwise.

---

## 16. SCHISM + sea ice (`model_type: schism_mice`)

SCHISM's internal multi-class ice module (MICE, Icepack). Everything of
`schism` applies, plus (README, "SCHISM + sea ice"):

```bash
coho --new-project --model schism_mice --id 51 --dir $SWF_PROJ
# fix/: mice.nml, namelist.icepack (templates), param.nml with nws = 2, ihconsv = 1,
#       nstep_ice and the iof_mice outputs
coho --run --phase build --config $CFG                       # target schism_mice (USE_MICE + PREC_EVAP + 2 patches)
coho --run --phase setup --only gen_ice_mask --config $CFG   # fix/ice_mask.gr3: no ice on land / intertidal nodes
coho --run --only download_hycom_ice --config $CFG           # DTN, only when fix/mice.nml has ihot_mice = 2
coho --run --config $CFG                                     # + gen_mice_nml, gen_ice_hotstart; ERA5 snowfall -> sflux srate
coho --run --phase run --config $CFG
coho --run --phase postprocess --config $CFG                 # + download_seaice / compare_seaice
```

`ihot_mice = 2` starts the ice from HYCOM (`sic/sih/siu/siv` into the first
hotstart); the later groups restart from the ice state in the chained SCHISM
hotstart. A known SCHISM issue loses the HYCOM ice at the first step (see the
MICE study note), so a HYCOM start currently behaves like an ice-free one.

On a mesh that includes land or intertidal flats, `gen_ice_mask` is required:
without it MICE grows fresh ice from the 0 psu salinity of dry nodes and
Icepack aborts (`step_therm1`). Check `fix/ice_mask.png`; `mirror.out` of a
run reports `ice_init: ice_mask.gr3 read; nodes without ice: N`. The ice step
is 300 s (`nstep_ice = 5` at `dt = 60`), the same as CICE in section 17.

---

## 17. UFS-SCHISM + CICE (`model_type: ufs_schism_cice`)

DATM + SCHISM + CICE6 through CMEPS (coastal mode). Everything of
`ufs_schism` applies, plus:

```bash
coho --new-project --model ufs_schism_cice --id 61 --dir $SWF_PROJ
cp <mesh project>/fix/hgrid.gr3 <mesh project>/fix/hgrid.ll $SWF_PROJ/M61/fix/
coho --run --phase build --config $CFG          # ufs_datm2sch2cice + HYCOM/combine/partition tools
coho --run --phase setup --only gen_ice_mask --config $CFG    # fix/ice_mask.gr3 (needs TPXO), before the grid
coho --run --phase setup --only gen_cice_grid --config $CFG   # fix/cice/ (SLURM, ~minutes); kmt uses the ice mask
coho --run --phase setup --only gen_estuary --config $CFG     # bin/gen_hot_from_nc.in for gen_hotstart
coho --init --config $CFG
coho --run --config $CFG                        # + gen_ice_in (one ice_in per group)
coho --run --phase run --only setup_run --config $CFG
coho --run --phase run --only submit_run --config $CFG
```

Checks after the build (`D` = `$SWF_PROJ/src/_build/M61/ufs_datm2sch2cice/ufs_build`):

```bash
grep -E "^(APP|UFS_ATMOS|UFS_CICE|CICE_IO):" $D/CMakeCache.txt     # CSTLSC, ON, ON, NetCDF
strings $D/SCHISM-interface/CMakeFiles/schism.dir/SCHISM-ESMF/src/schism/schism_nuopc_cap.F90.o | grep -c Fioi_meltw   # > 0
```

and after `gen_cice_grid`: `M61/fix/cice/cice_grid.png` (land mask and depth on
the CICE grid). The job layout (`*_petlist_bounds` in `ufs_schism_cice.yaml`)
must match `fix/run_test` (`-N 43 -n 3434` in the template: ATM 80, ICE 160,
SCHISM 3194; `partition.prop` for 3194 cores). CICE steps and couples every
300 s (`ice_dt`, `coupling_dt`), the same ice step as MICE.

In a run directory: `cice_grid -> fix/cice`, `ice_in`, `history/` (daily
`iceh.<date>.nc`), `RESTART/iced.<date>.nc` at the end of the group (chained to
the next group with `ice.restart_file`). `ice_diag.d` is CICE's log (area,
extent, budgets). A `Si_hi is not a StandardName` error in the SCHISM PET
logs is not harmless: any ESMF error at start makes every PET write its full
log (about 600 GB per month on the Alaska mesh). `Si_hi` is in the template
`fd_ufs.yaml`; an older project needs it added to `fix/fd_ufs.yaml` and to
each group's `I{ID}_<group>/fd_ufs.yaml`.

---

## 18. SCHISM + WWM + MICE (`model_type: schism_wwm_mice`)

Both internal modules in one run; the steps are the union of sections 12 and 16:
`gen_wwmbnd` (setup), `gen_wwminput` + the MICE steps (preprocess),
`wave_skill` / altimetry + `compare_seaice` (postprocess). Build target
`schism_wwm_mice` (`USE_WWM` + `USE_MICE` + `PREC_EVAP`); check the executable
name the build reports against `executables.schism_wwm_mice`.

---

## 19. Variant projects (sensitivity runs)

To run a project that differs from a finished or running one only in a
`fix/` file (e.g. M71 = M70 with `tvd.prop` = 1 everywhere; M72 = M70 with
`shapiro.gr3` = 0), reuse its build, downloads and group inputs: README,
"Variant projects (sharing inputs)". The file changes used for M71/M72:

```bash
cd $SWF_PROJ/M71/fix
mv tvd.prop tvd.prop.m70
awk '{print $1, 1}' tvd.prop.m70 > tvd.prop
cd $SWF_PROJ/M72/fix
mv shapiro.gr3 shapiro.gr3.m70
awk 'NR==2{np=$2} NR<=2{print; next} NR<=np+2{print $1, $2, $3, 0; next} {print}' shapiro.gr3.m70 > shapiro.gr3
```

Check that `param.nml` uses the file (`ishapiro = -1` or `2` for
`shapiro.gr3`; `itr_met = 3/4` and `h_tvd` for `tvd.prop`).

**Another model on the same mesh and inputs** (`--model`): e.g. the Gaea year
runs made M11-M15 (WWM, MICE, UFS, UFS+WW3, UFS+CICE) from the SCHISM
project M10 without redoing its preprocessing:

```bash
python $WF/utils/make_variant.py --root $SWF_PROJ --base 10 --new 11 --model schism_wwm
```

Then size each new project's `fix/run_test` (and the PET lists of the UFS
models) and run `--phase all`; the [Gaea tutorial](gaea.md), section 5,
walks through all five.

---

## 20. River sources from a USGS gauge (merging `source.nc` files)

`gen_source` makes `source.nc` from GloFAS (`fix/source_glofas.csv` +
`fix/source_schism.csv`). To replace one river with a gauge record (as in the
Unalakleet run M35), leave that river out of the CSVs, build a `source.nc`
for the gauge with the same number of daily records (group length + 3), and
merge the two after the preprocessing, before the run phase:

```bash
cd $SWF_PROJ/M35/I35/I35_20240701
cp source.nc source_glofas_only.nc
python $WF/utils/merge_source_nc.py --out source.nc source_glofas_only.nc $SWF_PROJ/M35/fix/source_USGS.nc
```
It refuses files with different record counts or time steps, and reports any
element present in both (their discharges are added). `gen_source` leaves an
existing `source.nc` alone, so a later preprocessing run keeps the merged file.
Rivers are matched to the mesh in its own longitude convention (0..360 or
-180..180).

---

## 21. River source maps and comparing runs

`plot_river_flow` (postprocess) maps every river source over the whole run in
`P01/P01_river_flow/`: maximum, minimum and mean discharge, their dates, and
the % of the time the source element was dry, plus `river_sources.csv`. For
an existing project whose `steps.yaml` predates the step:

```bash
coho --run --phase postprocess --only plot_river_flow --config $CFG
```

`utils/compare_runs.py` puts finished runs side by side (one panel or line per
run). Run from `$WF` with the `coho_plot` interpreter:

```bash
PY=/work2/noaa/nos-surge/felicioc/envs/miniconda3/envs/coho_plot/bin/python
OUT=$SWF_PROJ/compare_M70-M74
cd $WF; mkdir -p $OUT
$PY utils/compare_runs.py timeseries --root $SWF_PROJ --runs 70 72 73 74 --out $OUT --yrange temp=0,20
$PY utils/compare_runs.py fixmaps --root $SWF_PROJ --runs 70 72 73 74 --out $OUT
$PY utils/compare_runs.py argo --root $SWF_PROJ --runs 70 72 73 74 --out $OUT
sbatch -A nos-surge -p hercules -N 1 -n 1 -c 40 --mem 200G -t 04:00:00 -J cmp -o $OUT/maps.log \
    --wrap "cd $WF && $PY utils/compare_runs.py maps --root $SWF_PROJ --runs 70 72 73 74 --out $OUT --vars temperature salinity verticalVelocity --every-hours 12 --max-mb 10 --dpi 90 --workers 24"
```
`boundary` compares the vertical velocity near the open boundary (the
open-boundary tests M37-M39): per node the RMS over time of the surface w and
of the largest |w| in the column, against the distance from the open boundary
(median and 90th percentile per bin, maps, `boundary_w.csv`, and a table of
the band within `--near-km` against `--far-km`):
```bash
sbatch -A nos-surge -p hercules -N 1 -n 1 -c 8 --mem 64G -t 01:00:00 -J bw -o $OUT/boundary.log \
    --wrap "cd $WF && $PY utils/compare_runs.py boundary --root $SWF_PROJ --runs 37 38 39 --labels control tides_only relaxed_vel --out $OUT"
```
`sst` compares each run with the LEO satellite SST (daily frames, the
time-mean model minus satellite map, bias / RMSE / r per day, month and
period):
```bash
sbatch -A nos-surge -p hercules -N 1 -n 1 -c 40 --mem 200G -t 04:00:00 -J sst -o $OUT/sst.log \
    --wrap "cd $WF && $PY utils/compare_runs.py sst --root $SWF_PROJ --runs 70 72 73 74 --out $OUT --workers 16"
```
`--labels` gives each run a name (same order as `--runs`). `maps --vars all`
draws every `plot_outputs_vars` entry. Each worker needs about 1.7 KB per
mesh triangle and run, and `--workers` is lowered to fit the job's `--mem`.
`maps` and `sst` read new I/O and old I/O (UFS `schout_*.nc`) outputs; `timeseries` needs the `staout_*` files;
`fixmaps` needs `inspect_mesh` to have run for each project.

---

## Single-step override

To run one step regardless of the `steps.yaml` flags:

```bash
coho --run --only download_hycom --config $CFG
```

---

## Running all phases in one command

To run build → setup → preprocess → run → postprocess in sequence (each
phase waits for the SLURM jobs of the previous one and stops if any did not
complete), in a terminal you keep open:

```bash
conda activate coho_main
coho --run --phase all --config $CFG \
    2>&1 | tee $SWF_PROJ/M01/logs/run_all_$(date +%Y%m%d_%H%M%S).log
```

---

## Re-running from scratch (--refresh)

`--refresh` deletes all `*.done` sentinel files across the project so the
next `--run --phase all` re-runs every step from scratch. Raw downloaded data
and generated NetCDF outputs are **not** deleted — steps with output-presence
checks will skip regenerating files that already exist.

```bash
coho --refresh --config $CFG
```

Output example:
```
============================================================
  --refresh: sentinel reset for M01
  4 month(s): 202509 -> 202512
============================================================

  Deleted 28 sentinel(s):
    I01/I01_202509/gen_nudge.done
    I01/I01_202509/gen_3Dth.done
    ...
    R01/R01_202509/setup_run.done
    R01/R01_202509/run.done
    D01/D01_202509/plot_hycom.done
    ...

  Raw data and NetCDF outputs were NOT deleted.
  Re-run:  coho --run --phase all --config <cfg>
============================================================
```

Then re-run everything:
```bash
coho --run --phase all --config $CFG
```

---

## Quick reference — step, node, env, internet

| Step | Phase | Node | Env | Internet |
|------|-------|------|-----|----------|
| `--setup-envs` | — | DTN | coho_main | yes |
| `--init` | — | any | coho_main | no |
| `gen_vgrid` / `gen_partition` / `replicate_fix` / `gen_estuary` | setup | any | coho_main | no |
| `inspect_mesh` (submit) | setup | login | coho_main | no |
| `gen_cice_grid` (submit; CICE) | setup | login | coho_main (job: coho_plot) | no |
| inspect_mesh job | setup | compute | coho_plot (auto) | no |
| `download_hycom` | 1 | DTN | coho_main | yes |
| `download_era5` | 1 | DTN | coho_main | yes |
| `download_glofas` | 1 | DTN | coho_main | yes |
| `aggregate_hycom` | 2 | any | coho_main | no |
| `gen_sflux` (submit) | 2 | login | coho_main | no |
| gen_sflux jobs | 2 | compute | coho_main (auto) | no |
| `plot_hycom` / `plot_sflux` (submit) | 2 | login | coho_main | no |
| plotting jobs | 2 | compute | coho_plot (auto) | no |
| `gen_bctides` / `gen_source` / `gen_param` | 3 | any | coho_main | no |
| `gen_hotstart` / `gen_3Dth` / `gen_nudge` (submit) | 3 | login | coho_main | no |
| `download_hycom_ice` (MICE) | 1 | DTN | coho_main | yes |
| `gen_mice_nml` (MICE) / `gen_ice_in` (CICE) | 3 | any | coho_main | no |
| `gen_ice_hotstart` (MICE, submit) | 3 | login | coho_main | no |
| gen_* SLURM jobs | 3 | compute | none (Fortran) | no |
| `setup_run` | 4 | login | coho_main | no |
| `submit_run` (auto_hotstart loop) | 4 | login | coho_main | no |
| SCHISM MPI run | 4 | compute | none (MPI) | no |
| `run_comb` (combine hotstart) | 4 | compute | none (Fortran) | no |
| `diag_run_plots` jobs (during run) | 5 | compute | coho_plot (auto) | no |
| `download_sst` | 5 | DTN | coho_main | yes |
| `plot_outputs` frames | 5 | compute | coho_plot (auto) | no |
| `plot_outputs` GIF assembly | 5 | compute | coho_plot (auto) | no |
| `compare_sst` frames | 5 | compute | coho_plot (auto) | no |
| `compare_sst` GIF assembly | 5 | compute | coho_plot (auto) | no |
| `download_coops` | 5 | DTN | coho_main | yes |
| `download_ndbc` | 5 | DTN | coho_main | yes |
| `station_skill` | 5 | login/any | coho_plot | no |
| `download_argo` | 5 | DTN | coho_main | yes |
| `collocate_argo` / `plot_argo` | 5 | compute (SLURM) | coho_plot (auto) | no |
| `wave_skill` (WWM / WW3) | 5 | login/any | coho_main | no |
| `download_altimetry` (WWM / WW3) | 5 | DTN | coho_main | yes |
| `collocate_altimetry` (WWM / WW3) | 5 | compute (SLURM) | coho_plot (auto) | no |
| `download_seaice` (ice models) | 5 | DTN | coho_main | yes |
| `compare_seaice` (ice models) | 5 | compute (SLURM) | coho_plot (auto) | no |

---

## Resuming / re-running steps

| Step | Resume behavior |
|------|----------------|
| `inspect_mesh` | Skips if `D01_fix/inspect_mesh.done` exists |
| `download_hycom` | Skips valid daily files; stops on stale month |
| `download_era5` | Skips existing monthly files; stops on stale month |
| `download_glofas` | Skips existing annual files; stops on stale year |
| `aggregate_hycom` | Skips months where `SSH_1/TS_1/UV_1.nc` exist. Missing days inside a month are interpolated (<= 3 in a row); a longer gap fails that stack |
| `gen_sflux` | Skips months where `sflux/gen_sflux.done` exists |
| `plot_hycom` | Skips months where `D01_YYYYMM/plot_hycom.done` exists |
| `plot_sflux` | Skips months where `D01_YYYYMM/plot_sflux.done` exists |
| `gen_estuary` | Skips if `estuary.gr3` and `bin/*.in` exist |
| `gen_bctides` | Skips months where `bctides.done` exists |
| `gen_source` | Skips months where `source.nc` exists and is non-empty |
| `gen_hotstart` | Skips if `gen_hotstart.done` exists |
| `gen_3Dth` | Skips months where `gen_3Dth.done` exists |
| `gen_nudge` | Skips months where `gen_nudge.done` exists |
| `setup_run` | Skips months where `setup_run.done` exists |
| `submit_run` | Skips months where `run.done` exists; resumes from first pending month |
| `diag_run_plots` | Skips stacks where `D01_YYYYMM/diag/diag_<N>.done` exists |
| `download_sst` | Skips days where `obs/sst_leo/leosst_YYYYMMDD.nc` exists |
| `plot_outputs` | Skips entirely if `P01_plot_outputs/plot_outputs.done` exists. If `P01_plot_outputs/.frames_done` exists (frames done, no GIF), submits GIF assembly only. Otherwise re-renders all frames + GIF. |
| `compare_sst` | Skips entirely if `P01_compare_sst/compare_sst.done` exists. If `P01_compare_sst/.frames_done` exists, submits GIF assembly only. Otherwise re-renders all frames (one array task per day, throttled %50) + GIF. |
| `download_coops` | Skips months where `obs/coops/{id}_{product}_{YYYYMM}.csv` exists |
| `download_ndbc` | Skips past-year files (immutable); always refreshes the current year |
| `station_skill` | Skips if `P01_station_skill/station_skill.done` exists. Re-run by deleting that file (or `--refresh`); re-slices obs+model to station_skill_start/end, overwrites plots + skill_metrics.csv |
| `wave_skill` | Skips if `P01_station_skill/wave_skill.done` exists (delete it or `--refresh` to re-run) |
| `collocate_argo` | Skips if `P01_collocate_argo/collocate_argo.done` exists; `plot_argo.done` guards the plots |
| `collocate_altimetry` | Skips if `P01_collocate_altimetry/collocate_altimetry.done` exists |
| `gen_wwminput` / `gen_ww3_shel` / `gen_ww3_ounp` | Skip groups where the matching `*.done` exists in `I01_<group>/` |

---

## HYCOM data quality

After each month is downloaded, the workflow automatically scans every daily
file for spatially-constant fields (failed HYCOM forecast cycles where a depth
level is filled with a uniform value):

- **1–3 consecutive bad days**: the corrupt file is renamed to
  `ts_YYYYMMDD.nc.bad` and replaced with a linearly interpolated file. A
  `WARNING:` line is printed and the repair is logged. The `repaired_by_workflow`
  global attribute in the repaired file records which neighbors were used.
- **More than 3 consecutive bad days**: the workflow halts with an `ERROR:`
  listing the affected days.

To inspect a repaired file:
```bash
ncdump -h $SWF_PROJ/M01/raw/hycom/ts/ts_20250917.nc | grep repaired
# repaired_by_workflow = "interpolated from ts_20250916.nc (weight 0.500) ..."
ls $SWF_PROJ/M01/raw/hycom/ts/ts_20250917.nc.bad   # original corrupt file
```



- **GOFS 3.1** (`expt_93.0`) covers up to **2024-09-04** — combined ts3z/uv3z.
- **ESPC-D-V02** covers **2024-09-05 → present** — per-day archive files. The
  annual `t3z/YYYY` aggregations are rolling ~70-day windows and silently
  return stale data for older dates; always use archive files for historical
  ESPC data.
- The stale-data check (first vs last day of each month) catches this
  automatically and halts the download with a clear warning.
