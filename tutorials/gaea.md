<p align="center"><img src="../docs/assets/nos-coho-emblem.svg" alt="NOS-COHO emblem" width="140"></p>

# Tutorial: NOS-COHO on Gaea C6, from zero to six coupled runs

This tutorial is for someone who has never used NOS-COHO (`coho`). It walks
you through the same work we did for the STOFS-3D-AK year runs on Gaea C6:

1. **M10**: SCHISM 3D on the Alaska mesh, one year in monthly pieces.
2. **M11 to M15**: the same mesh, inputs and period with other models, made
   from M10 in a few commands:

   | Project | Model (`model_type`) | What it adds |
   |---|---|---|
   | M10 | `schism` | SCHISM 3D standalone (the base) |
   | M11 | `schism_wwm` | + WWM waves, inside SCHISM |
   | M12 | `schism_mice` | + MICE sea ice, inside SCHISM |
   | M13 | `ufs_schism` | UFS-Coastal: DATM atmosphere + SCHISM |
   | M14 | `ufs_schism_ww3` | UFS-Coastal: DATM + SCHISM + WW3 waves |
   | M15 | `ufs_schism_cice` | UFS-Coastal: DATM + SCHISM + CICE sea ice |

Read sections 1 and 2 once; after that the tutorial is mostly copy and paste.
The [user guide](../docs/user_guide.md) explains every setting and step in
depth; this tutorial links to it where it matters.

---

## 1. How coho works (5 minutes of reading)

**One project = one folder `M<ID>/`** (two-digit ID). Inside it:

| Folder | Holds |
|---|---|
| `M10/config/` | YAML files you edit: `project.yaml` (dates, SLURM), `domain.yaml` (lon/lat box), `modelsetup.yaml` (mesh-derived files), `steps.yaml` (which steps run), `<model>.yaml` (model options), `postprocess.yaml`, `build.yaml` (what to compile), `envs.yaml` (conda) |
| `M10/fix/` | files that do not change in time: the mesh (`hgrid.gr3`, `hgrid.ll`), `vgrid.in`, `param.nml`, job cards (`run_test`, `run_comb`), stations, rivers, property files |
| `M10/raw/` | downloads (HYCOM ocean, ERA5 atmosphere, GloFAS rivers) |
| `M10/I10/I10_202410/` | inputs of one **group** (here October 2024): boundary, initial and forcing files |
| `M10/R10/R10_202410/` | the **run folder** of that group: SCHISM runs here, results in `outputs/` |
| `M10/P10/`, `M10/D10/` | postprocessing products and diagnostic plots |
| `M10/bin/`, `M10/logs/` | executables, logs |

**A run is split into groups** (usually calendar months). Each group starts
from the previous group's end state (the *hotstart*), so a year is twelve
SLURM jobs chained one after the other.

**The work happens in phases:**

| Phase | Command | What it does |
|---|---|---|
| build | `coho --run --phase build` | compiles SCHISM / UFS-Coastal and the tools (skipped when up to date) |
| setup | `coho --run --phase setup` | once per project: vertical grid, partition, property files, wave/ice grids |
| preprocess | `coho --run` | downloads, then the inputs of every group (many as SLURM jobs) |
| run | `coho --run --phase run` | makes the run folders and starts the **run monitor** |
| postprocess | `coho --run --phase postprocess` | plots, comparison with observations |
| all | `coho --run --phase all` | all of the above in order |

**Every step leaves a `.done` marker.** Running a phase again skips what is
done and continues where it stopped. You rarely need to delete anything.

**The run monitor** (`auto_hotstart.py` in each run folder) submits the
group's job, watches it, combines the end-of-group hotstart, starts the next
group, and so on to the last month. It lives as long as the `coho` command
that started it, so that command stays open in its own terminal for the
whole run: **one terminal per project** (section 2).

---

## 2. Gaea facts you need

- **Cluster flag.** Gaea's SLURM commands need `-M c6`:
  `squeue -M c6 -u $USER`, `sacct -M c6 ...`, `scancel -M c6 <id>`. coho
  adds it for you in everything it submits.
- **Downloads run on the login nodes** (they reach the internet). No DTN is
  needed for coho on Gaea.
- **One terminal per project.** Run each project's long command in the
  foreground of its own terminal, so you see its messages as they come and
  can tell at a glance where it is. The commands copy everything to the
  project's log with `tee`, so you can also read it later.
- **Keep the terminals connected.** Gaea drops idle SSH sessions. Add to the
  `~/.ssh/config` of the machine you connect from:
  ```text
  Host *gaea*
      ServerAliveInterval 60
  ```
  For extra safety run each project inside `tmux` on the login node
  (`tmux new -s m10`; after a disconnect log in **to the same login node**,
  e.g. `ssh gaea65`, and `tmux attach -t m10`). If a terminal closes anyway,
  the SLURM jobs keep running; only the messages stop. Start the same
  command again: it skips what is done and follows the job already in the
  queue instead of submitting another.
- **Two login nodes.** `gaea65` and `gaea64` are separate machines. A coho
  process started on one is invisible to `ps`/`pgrep` on the other. The
  queue (`squeue -M c6`) and the log files are the reliable status.
- **Batch limits.** Partition `batch`, QOS `normal`, at most 16 h per job,
  whole nodes (192 cores each, no memory requests).
- **Always work in the `coho_main` conda environment** (`conda activate
  coho_main`). The `base` environment lacks NCO and netCDF4.

---

## 3. One-time setup (about an hour)

### 3a. Folders and shell shortcuts

Pick a scratch folder for projects and one for the code. Put these lines in
your `~/.bashrc` so every new shell has them:

```bash
export WF=/gpfs/f6/nos-surge/scratch/$USER/nos-coho      # the coho code
export R=/gpfs/f6/nos-surge/scratch/$USER/COHO           # your projects
alias sqfc='squeue -M c6 -u $USER -o "%.12i %.9T %.10L %.6D %j"'
```

Open a new shell (or `source ~/.bashrc`) and create the projects folder:
`mkdir -p $R`.

### 3b. Conda and the code

Install your own Miniforge in project space (your home quota is small):

```bash
cd /ncrc/proj/nos-surge/$USER        # or another folder you own
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p /ncrc/proj/nos-surge/$USER/miniforge3
/ncrc/proj/nos-surge/$USER/miniforge3/bin/conda init bash      # then open a new shell
```

Get the code and create the main environment:

```bash
git clone https://github.com/felicio93/nos-coho $WF
conda create -y -n coho_main -c conda-forge python=3.11 pyyaml python-dateutil \
    nco cdo cdsapi netcdf4 xarray scipy pandas matplotlib
conda activate coho_main
pip install -e $WF          # installs the `coho` command
coho --help | head -5       # check
```

To update the code later: `cd $WF; git pull`. Because of `pip install -e`,
the new code is used at once.

### 3c. Accounts and data that coho cannot get for you

| What | Needed for | How |
|---|---|---|
| Copernicus CDS key | ERA5 atmosphere | register at cds.climate.copernicus.eu, accept the ERA5 licence, put `url: https://cds.climate.copernicus.eu/api` and `key: <your key>` in `~/.cdsapirc` |
| EWDS access | GloFAS river discharge | same Copernicus login; accept the GloFAS licence at ewds.climate.copernicus.eu (coho switches the URL itself) |
| TPXO9 tide files | tides at the open boundaries, ice mask | `h_tpxo9.v1.nc` and `u_tpxo9.v1.nc` from tpxo.net, in `~/.local/share/tpxo/` (or set `TPXO_ELEVATION` / `TPXO_VELOCITY` to their paths). Ask the team for the shared copy |
| ESA CCI FTP account (optional) | satellite wave heights for the wave models' postprocessing | free at eftp.ifremer.fr; `export CCI_FTP_USER=... CCI_FTP_PASS=...` from a file only you can read (`chmod 600`), sourced in `~/.bashrc` |
| NASA Earthdata Login (optional) | ICESat-2 freeboard for the ice models (`download_icesat2`) | free at urs.earthdata.nasa.gov; a `~/.netrc` line `machine urs.earthdata.nasa.gov login <user> password <pw>` (`chmod 600 ~/.netrc`) |
| Copernicus Marine account (optional) | gridded altimetry for the geostrophic currents (`download_adt`) | free at marine.copernicus.eu (not the CDS key); once: `copernicusmarine login` in coho_main, which saves the credentials in `~/.copernicusmarine/` |

Keep `~/.cdsapirc` private: `chmod 600 ~/.cdsapirc`.

### 3d. What the Gaea machine profile assumes

`--machine gaeac6` (below) fills in Gaea's SLURM settings, modules and
compilers from `coho/build/machines/gaeac6.yaml`. Two entries point to the
team's shared space, which you can read as a nos-surge member:

- `conda_base` is written into each new project's `config/envs.yaml`. **Change
  it to your own Miniforge** (section 4b).
- The UFS build uses an NCEPLIBS-sp 2.5.0 library under
  `/ncrc/proj/nos-surge/Felicio.Cassalho/libs` (not in Gaea's spack-stack).
  Nothing to do unless you lose read access to it.

---

## 4. M10: SCHISM 3D on the Alaska mesh

### 4a. Create the project

```bash
conda activate coho_main
coho --new-project --model schism --id 10 --dir $R --machine gaeac6
export M=$R/M10 CFG=$R/M10/config
```

This writes `M10/config/` and the starter files in `M10/fix/` (`param.nml`,
`run_test`, `run_comb`). Every model's starting configuration lives in
`$WF/templates/<model>/`; the 3D models all start from the tested Alaska
configuration (vertical grid, property files, nudging, output choices).

### 4b. Edit the configuration

Open each file in an editor. The values below are the ones of our year run.

**`config/project.yaml`**
```yaml
start_date: "2024-10-01"
end_date:   "2025-09-30"
grouping: monthly            # one group (and one SLURM job) per month
slurm:
  account: nos-surge
  mail_user: your.name@noaa.gov
```
HYCOM's ESPC-D-V02 analysis starts on 2024-09-07; do not start before it.

**`config/envs.yaml`**: set `conda_base:` to your Miniforge
(`/ncrc/proj/nos-surge/<you>/miniforge3`).

**`config/domain.yaml`**: the lon/lat box used for downloads and plots. It
must cover the whole mesh. For the Alaska mesh, which crosses 180°:
```yaml
lon_min: 150.0
lon_max: 230.0
lat_min:  45.0
lat_max:  78.0
lon_reference: "360"         # longitudes 0..360, as in the mesh
```

**`config/postprocess.yaml`** (optional): `plot_outputs_every_hours: 168`
makes one GIF frame per week instead of one per output.

The other files (`modelsetup.yaml`, `schism.yaml`, `steps.yaml`) can stay as
they are for this tutorial. `schism.yaml` holds the tidal constituents and
the open-boundary flags (`open_boundary_flags`, one line per open boundary
of the mesh; the Alaska mesh has 2).

### 4c. Put the mesh and the site files in `fix/`

| File | What | Where it comes from |
|---|---|---|
| `hgrid.gr3` | the mesh: nodes (lon, lat, depth), elements, boundaries | your mesh generator (OCSMesh for STOFS-3D-AK) |
| `hgrid.ll` | the same mesh in lon/lat | for a lon/lat mesh, a link to `hgrid.gr3` |
| `station.in` | output stations | `utils/shape2station.ipynb`, or the team's file |
| `source_glofas.csv`, `source_schism.csv` | river inflow points | `utils/glofas2schism_shp2csv.ipynb`, or the team's files |

```bash
cp /path/to/hgrid_m10.gr3 $M/fix/
cd $M/fix; ln -s hgrid_m10.gr3 hgrid.gr3; ln -s hgrid_m10.gr3 hgrid.ll; cd -
cp /path/to/station.in /path/to/source_glofas.csv /path/to/source_schism.csv $M/fix/
```

Mesh rules that save you days later:

- **Longitudes 0 to 360** for a domain that crosses 180° (same as
  `lon_reference`).
- **The number of open boundaries** in `hgrid.gr3` must match
  `open_boundary_flags`.
- **If you will run WW3 (M14)**, no triangle may collapse in single
  precision (WW3 stores node coordinates as 4-byte floats; a 0.3 m edge
  crashed our first M14 with "AREA SMALLER ZERO"). Check it now:

```bash
python - $M/fix/hgrid.gr3 <<'EOF'
import sys, itertools, numpy as np
with open(sys.argv[1]) as fh:
    fh.readline(); ne, nn = map(int, fh.readline().split()[:2])
    xy = np.loadtxt(itertools.islice(fh, nn), usecols=(1, 2, 3))
    el = np.loadtxt(itertools.islice(fh, ne), usecols=(2, 3, 4), dtype=np.int64) - 1
    nob = int(fh.readline().split()[0])
print(f"{nn} nodes, {ne} elements, {nob} open boundaries, lon {xy[:, 0].min():.2f}..{xy[:, 0].max():.2f}")
x, y = xy[:, 0].astype(np.float32), xy[:, 1].astype(np.float32)
i1, i2, i3 = el.T
a = ((x[i1] - x[i3]) * (y[i2] - y[i1]) - (y[i1] - y[i3]) * (x[i2] - x[i1])) * np.float32(0.5)
print("triangles degenerate in single precision:", int((a < np.finfo(np.float32).tiny).sum()))
EOF
```
The last number must be 0. (The STOFS3DAK_Mesh package has a `min_edge_m`
option that prevents such edges.)

### 4d. Size the job

SCHISM's job card is `fix/run_test`. On Gaea we ran every SCHISM-based model
on **34 nodes = 6,528 MPI tasks**, of which 16 are I/O "scribes" (the last
number on the `srun` line), leaving 6,512 compute cores. Edit these lines:

```text
#SBATCH -N 34
#SBATCH -n 6528
#SBATCH -t 08:00:00
srun ./pschism_GAEAC6_... 16
```

On the 1.8 M-node Alaska mesh one month then takes about 3.5–4 h. The
partition file (`fix/partition.prop`) is made by the setup phase to match
these numbers, so set them before the setup phase.

### 4e. Check, initialize, and build

```bash
coho --check-fix --config $CFG
```
It lists what `fix/` has, what is still missing (a `MISSING` under
*Required* must be fixed; `vgrid.in` and `partition.prop` are made by the
setup phase), consistency warnings, and checks the mesh orientation.

```bash
coho --init --config $CFG              # creates I10/, R10/, ... for 12 months
coho --run --phase build --config $CFG
```
The build compiles SCHISM and the utilities as SLURM jobs and waits for
them (30–60 min the first time). The executables land in `M10/bin/`, with
`BUILD_INFO.yaml` recording the exact source versions. Running it again
later only says "up to date".

### 4f. Run everything (this terminal now belongs to M10)

```bash
cd $M
PYTHONUNBUFFERED=1 coho --run --phase all --config $CFG 2>&1 | tee -a $M/logs/all_year.log
```
The messages scroll in this terminal (`PYTHONUNBUFFERED=1` makes them
appear at once) and are appended to `logs/all_year.log`. Leave the terminal
open until the year is done; use another terminal for everything else.

What happens, in order:

1. **build**: up to date.
2. **setup**: vertical grid (`vgrid.in`), partition (`partition.prop`),
   property files, nudging zone, estuary file, and mesh diagnostic plots in
   `D10/`.
3. **preprocess**: downloads HYCOM (daily, the longest part: hours to a
   day for a year), ERA5 and GloFAS into `raw/`; then for every month the
   tides (`bctides.in`), rivers (`source.nc`), atmosphere (`sflux/`),
   initial state (first month), boundary and nudging files, mostly as SLURM
   jobs.
4. **run**: makes the 12 run folders and starts October. Each month: run
   (`R10_01`, ...), combine the hotstart (`C10_01`), start the next.
5. **postprocess**: after the last month.

**Only one such command per project at a time.** If it stops (terminal
closed, an error), run the same command again in the same way: finished
steps are skipped and the monitor follows a job that is still queued instead
of submitting a second one.

### 4g. Follow it

The M10 terminal shows each step (`[STEP] ...`), each submitted job and,
during the run phase, a status line at every check (for example
`R10_01: advancing, TIME STEP 12345.`). From a second terminal you can look closer:

```bash
sqfc                                                           # SLURM jobs
tail -2 $M/R10/R10_202410/outputs/mirror.out                   # SCHISM time stepping
find $M/R10 -maxdepth 2 -name run.done | wc -l                 # months finished
grep -aE "^\[STEP\]|ERROR" $M/logs/all_year.log | tail -5      # same messages, from the log
```

`mirror.out` shows `TIME STEP= ...` lines while SCHISM runs (44,640 steps
for a 31-day month at 60 s). A finished month gets `run.done` in its run
folder and `outputs/hotstart_it=<steps>.nc`, which the next month starts
from.

---

## 5. M11 to M15: the other models from M10

Wait until M10's preprocessing is done for all months (its log reaches
`[STEP] setup_run`, or `$M/I10/I10_202509` has `gen_nudge.done`). The
variants then link M10's inputs instead of making them again.

### 5a. Make the five projects

`utils/make_variant.py --model` creates a new project of another model type
on the same mesh: it carries over the dates, domain, SLURM settings and your
changes to M10's configuration, links M10's mesh, partition, downloads and
all monthly inputs, and adds what the new model needs. Ice models get their
own copy of the first hotstart (the ice initial state is added to it).

```bash
cd $WF
for spec in "11 schism_wwm" "12 schism_mice" "13 ufs_schism" "14 ufs_schism_ww3" "15 ufs_schism_cice"; do
    set -- $spec
    python utils/make_variant.py --root $R --base 10 --new $1 --model $2 2>&1 | grep -E "ERROR|Done"
done
```
Each line should end with `Done`.

### 5b. Settings per model

The SCHISM part of every variant uses M10's 6,512-core partition. The UFS
models also need cores for their other components, set as *PET lists*
(ranges of MPI tasks) in `config/<model>.yaml`, and a job card that covers
all of them.

| Project | `#SBATCH -N` / `-n` / `-t` | PET lists in `config/<model>.yaml` |
|---|---|---|
| M11 | 34 / 6528 / 08:00:00 | (none) |
| M12 | 34 / 6528 / **16:00:00** | (none) |
| M13 | 35 / 6672 / 08:00:00 | `med` 0–159, `atm` 0–159, `ocn` 160–6671 |
| M14 | 40 / 7680 / 08:00:00 | `med` 0–159, `atm` 0–159, `ocn` 160–6671, `wav` 6672–7679 |
| M15 | 48 / 9216 / **16:00:00** | `med` 0–2703, `atm` 0–79, `ice` 80–2703, `ocn` 2704–9215 |

The ice models need 16 h per month: the sea-ice dynamics is expensive. The
`ocn` range always has 6,512 tasks, matching `partition.prop`.

Edit the job cards (`M1x/fix/run_test`, the `-N`, `-n`, `-t` lines) and the
PET lists, for example for M14 in `M14/config/ufs_schism_ww3.yaml`:
```yaml
med_petlist_bounds: "0 159"
atm_petlist_bounds: "0 159"
ocn_petlist_bounds: "160 6671"
wav_petlist_bounds: "6672 7679"
```

Model-specific settings:

- **M15 (CICE)**: in `M15/config/modelsetup.yaml`, block `cice_grid:`, set
  `resolution_km: 2.0` (our runs used a 2 km CICE grid).
- **M14 (WW3)**: nothing extra. The template's `fix/namelists.nml` already
  has the shallow-water settings that fixed our February crash
  (`IMPSOURCE = F`, `FMICHE = 0.800`; [section 7](#7-what-we-learned-on-gaea)).
  They are stored in `mod_def.ww3` when the setup phase makes it, so change
  them, if ever, before the setup phase.
- **M12 and M15 (ice)**: nothing extra. The setup step `gen_ice_mask`
  writes `fix/ice_mask.gr3` (no ice on land and intertidal nodes) and both
  ice models use it. Look at `fix/ice_mask.png` after the setup phase.

### 5c. Build, one project at a time

```bash
for n in 11 12 13 14 15; do echo "== M$n"; coho --run --phase build --config $R/M$n/config 2>&1 | grep -E "up to date|Submitted|ERROR" | tail -2; done
```
The loop runs the builds one after the other (two builds at once in the same
source checkout can clash). The UFS builds take the longest (1–2 h each).
M12 and M15 apply small source patches kept in coho (`coho/build/patches/`,
listed in each `build.yaml`).

### 5d. Launch the five runs, one terminal each

Open five new terminals (or five `tmux` windows), one per project. In each,
set the project number and start it; for M11:

```bash
conda activate coho_main
n=11
cd $R/M$n; PYTHONUNBUFFERED=1 coho --run --phase all --config $R/M$n/config 2>&1 | tee -a $R/M$n/logs/all_year.log
```
and the same with `n=12`, `n=13`, `n=14`, `n=15` in the other four. Give
each terminal (or `tmux` window) the project's name so you know which is
which. Each one runs its own setup (WWM boundary file for M11, ice mask for M12 and
M15, WW3 mesh for M14, CICE grid for M15), adds its model-specific inputs
(UFS atmosphere and configuration, ice initial state, snowfall), and starts
its months.

---

## 6. Watching six runs

**Overview:**
```bash
for n in 10 11 12 13 14 15; do echo "M$n | months done: $(find $R/M$n/R$n -maxdepth 2 -name run.done 2>/dev/null | wc -l)/12"; done; sqfc
```

Job names tell you where each run is: `R14_05` is M14's 5th month running,
`C14_05` its hotstart being combined, `diag_...`, `ww3sta_...` small helper
jobs.

Each project's terminal shows its own progress; the overview above is the
quick look across all of them.

**When a month fails**, the project's terminal shows `ERROR` lines (also in
its `logs/all_year.log`) and the command ends. Look, in the month's run folder:

| File | Holds |
|---|---|
| `outputs/fatal.error` | SCHISM's own abort message (empty file = no SCHISM abort) |
| `outputs/mirror.out` | SCHISM's progress; the last `TIME STEP` is where it stopped |
| `err2.out`, `myout` | the job's error and output streams (Fortran tracebacks, MPI errors, model messages) |
| `outputs/nonfatal_*` | per-core warnings (MICE/Icepack messages are here) |
| `PET*.ESMF_LogFile` | UFS models: ESMF/NUOPC errors per task (normally absent) |

```bash
sacct -M c6 -S <date> --name=R14_05 --format=JobID,State,ExitCode,Elapsed   # how the job ended
```

The monitor resubmits a month by itself after an unexplained crash (node or
network problems), but not after a model error: then it stops and waits for
you. After fixing the cause, start the same `--phase all` command again in
that project's terminal; it resumes with the failed month.

**Do not start a second `coho` command for a project while its terminal is
still running one.** With one terminal per project this is easy to see.

**When runs are finished, compare them** with `utils/compare_runs.py`
(details in the user guide, "Utilities"). Stations and Argo are light enough
for the login node; the field maps and the satellite SST need a compute node:
```bash
cd $WF
PY=/ncrc/proj/nos-surge/$USER/miniconda3/envs/coho_plot/bin/python
O=$R/compare/M10_M13; mkdir -p $O
$PY utils/compare_runs.py timeseries --root $R --runs 10 13 --labels SCHISM "UFS SCHISM" --out $O
$PY utils/compare_runs.py argo       --root $R --runs 10 13 --labels SCHISM "UFS SCHISM" --out $O
sbatch -M c6 -A nos-surge -N 1 -t 06:00:00 -J cmpsst -o $R/compare/cmpsst_%j.out --wrap \
  "cd $WF && $PY utils/compare_runs.py sst --root $R --runs 10 13 --labels SCHISM 'UFS SCHISM' --out $O --workers 24"
sbatch -M c6 -A nos-surge -N 1 -t 12:00:00 -J cmpmaps -o $R/compare/cmpmaps_%j.out --wrap \
  "cd $WF && $PY utils/compare_runs.py maps --root $R --runs 10 13 --labels SCHISM 'UFS SCHISM' --out $O/maps --vars all --every-hours 24 --max-mb 20 --workers 24"
```
The wave runs (M11 SCHISM+WWM, M14 UFS SCHISM+WW3) add wave stations and
satellite wave heights, after their `wave_skill` and `collocate_altimetry`
steps:
```bash
O=$R/compare/M11_M14; mkdir -p $O
$PY utils/compare_runs.py waves     --root $R --runs 11 14 --labels "SCHISM+WWM" "UFS SCHISM+WW3" --out $O
$PY utils/compare_runs.py altimetry --root $R --runs 11 14 --labels "SCHISM+WWM" "UFS SCHISM+WW3" --out $O
```
The ice runs (M12 SCHISM+MICE, M15 UFS SCHISM+CICE) compare through their
`compare_seaice` results, over the days both have:
```bash
$PY utils/compare_runs.py seaice --root $R --runs 12 15 --labels "SCHISM+MICE" "UFS SCHISM+CICE" --out $R/compare/M12_M15
```
`utils/compare_runs.py` is the same as `coho compare <mode>` (the command
needs the plotting packages in the environment where `coho` is installed).

### More evaluation: tides, currents, sections, cold pool, gliders, ICESat-2

These steps are off in the templates; switch them on in `steps.yaml`, or run
one with `--only` (the settings are in `postprocess.yaml`, documented inline;
the [evaluation pages](../docs/guide/evaluation/index.md) describe each). All
read the finished run, so they can be added at any time:
```bash
CFG=$R/M10/config
# tides: NOAA constants (login node), then maps + CO-OPS stations (SLURM)
coho --run --phase postprocess --only download_coops_harcon --config $CFG
coho --run --phase postprocess --only tidal_analysis        --config $CFG
# geostrophic currents vs altimetry (after tidal_analysis, which removes the tides;
# Copernicus Marine account; set geostrophy_obs_dir to one shared folder)
coho --run --phase postprocess --only download_adt          --config $CFG
coho --run --phase postprocess --only compare_geostrophy    --config $CFG
# vertical sections: put fix/transect_<name>.bp files first
coho --run --phase postprocess --only plot_transects        --config $CFG
# cold pool (Bering shelf example settings in the template), gliders, ICESat-2 (ice models)
coho --run --phase postprocess --only cold_pool             --config $CFG
coho --run --phase postprocess --only collocate_gliders     --config $CFG
```
Several runs of one domain can share the downloaded observations: point
`geostrophy_obs_dir`, `cold_pool_obs_dir`, `gliders_obs_dir` or
`tides_harcon_dir` of each run's `postprocess.yaml` at one folder and download
once. Then compare the runs, e.g. `coho compare tides --root $R --runs 10 20
--out $R/compare/tides_M10_M20` (`tides`, `geostrophy`, `coldpool`, `gliders`,
`icesat2`).
`maps --vars all --runs 12 15` draws the ice fields side by side as well
(MICE from `out2d`, CICE from its daily history on the mesh).
`maps --vars all` on M11 and M14 also draws the wave fields side by side
(WWM from `out2d`, WW3 from its `*.out_grd.ww3.nc`).
`timeseries` and `argo` need the runs' postprocessing (`station_skill`,
`collocate_argo`) done. `maps` reads both standalone (new I/O) and UFS (old
I/O) outputs; a killed or timed-out `maps` job resumes where it stopped when
submitted again.

---

## 7. What we learned on Gaea

These are the problems the first year runs hit, so you recognise them. All
are fixed in coho or in the templates unless noted.

| Symptom | Cause | Fix |
|---|---|---|
| WW3 setup: `AREA SMALLER ZERO IN PDLIB` | a 0.3 m mesh edge collapses in single precision | move the nodes apart / mesh `min_edge_m`; check in section 4c |
| UFS build stops looking for `sp` | NCEPLIBS-sp missing from spack-stack 2.1.1 | built once; the Gaea UFS modulefile points to it |
| UFS+WW3 restart write crashes in `PMPI_Alltoallv` | Cray MPICH with the mediator's SUBSET I/O rearranger | `med_pio_rearranger: BOX` (template default) |
| UFS run stops on 31 December | DATM streams ended at the old year | `yearLast` covers the read-ahead day (coho) |
| CICE restart write fails (`enddef`) | 2 km restart above 2 GB in CDF1 | `restart_format = 'cdf2'` (template) |
| Month N+1 fails reading its hotstart (`nc sicen_a`, `qsnon_3`, `nc time1`) | a coho restart during a combine job deleted the per-core files the combine was reading, leaving a truncated hotstart | the monitor now waits for a running combine and checks the combined file before deleting anything (`utils/refresh_monitors.py` updates the monitors of a running project) |
| CICE (and MICE) abort in `step_therm1`: energy conservation error, fresh ice (salinity ~0) | the mesh includes land and intertidal flats; ice formed there from the salinity of dry nodes | `gen_ice_mask`: no ice where depth < tidal amplitude sum + 0.5 m (user guide, "Ice mask") |
| WW3 segfault in `w3sin4` after a storm; wave heights larger than the water depth at shallow nodes | WW3's implicit source integration (`IMPSOURCE = T`) skips the depth limiter, and breaking alone does not hold the energy | `IMPSOURCE = F`, `FMICHE = 0.8` in `namelists.nml` (template default now); in an older project change them and remake `mod_def.ww3` |
| ~600 GB of `PET*.ESMF_LogFile` per month (UFS+CICE) | `Si_hi` missing from the field dictionary: one error at start makes ESMF log everything | `Si_hi` added to `fd_ufs.yaml` (template). The run reads each month's copy `I1x/I1x_<month>/fd_ufs.yaml` |
| `compare_runs.py maps` killed after an hour (exit 0:9, MaxRSS 376 GB) | 32 workers x ~12 GB (each holds both runs' 3.6 M-element meshes) exceeded the node | `--workers` is now lowered to fit the job's memory; the rerun resumed from the frames already drawn |
| UFS SCHISM+CICE: coastal ice grows without limit (to 113 m by April), then CICE aborts in `step_therm1` | SCHISM water under CICE land cells has no ice model above it and SCHISM only clamps at `tempmin = -2 C`: it supercools (up to 2 K in fresh water) and CICE turns it into frazil every coupling step | patch `schism_freezing_floor` (template default): SCHISM keeps temperature >= the freezing point of its salinity **only where no CICE ocean cell is above the water** (`fix/cice_cover.gr3`, made from the CICE kmt). A first version applied it everywhere and stopped all freeze-up (31 Oct: 1,168 ice cells against 538,424): CICE's coastal mode makes new ice only from water below its freezing point |
| `plot_outputs_ww3`: `Invalid job array specification` | a year of 6-hourly WW3 files is 1,460 array tasks; Gaea's `MaxArraySize` is 1001 | each task now renders a block of files (`plot_outputs_ww3_max_array_tasks`, default 1000) |
| A rebuilt executable is not used | `setup_run` copies the executable into each run folder once | copy the new `bin/` executable into the run folders of months not yet run |

If a setting must change after preprocessing, remember where the run reads it
from: the month's own copy in `I<ID>/I<ID>_<month>/` (`param.nml`,
`fd_ufs.yaml`, `ufs.configure`, `ice_in`) or a link to `fix/`
(`namelists.nml`, `mod_def.ww3`, `ice_mask.gr3`). `ls -l` in the run folder
shows which.

---

## 8. Cheat sheet

```bash
conda activate coho_main                                  # always
coho --new-project --model <type> --id NN --dir $R --machine gaeac6
coho --check-fix --config $R/MNN/config
coho --init      --config $R/MNN/config
coho --run --phase build --config $R/MNN/config           # login node, waits for the build jobs
cd $R/MNN; PYTHONUNBUFFERED=1 coho --run --phase all --config $R/MNN/config 2>&1 | tee -a logs/all_year.log   # in the project's own terminal
coho --run --phase setup --only <step> --config ...       # one step only (e.g. gen_ice_mask)
python $WF/utils/make_variant.py --root $R --base 10 --new NN --model <type>
python $WF/utils/refresh_monitors.py $R/MNN               # new monitor code for unfinished months
sqfc; sacct -M c6 -S <date> --format=JobID,JobName%10,State,ExitCode,Elapsed
```

Next: the [user guide](../docs/user_guide.md) for every setting, step,
postprocessing product and utility; the [Hercules tutorial](hercules.md) for
a step-by-step walk through each preprocessing step.
