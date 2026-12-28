# Running the workflow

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

The [Gaea tutorial](../../tutorials/gaea.md) walks through a full set of runs and
lists the problems the first ones hit (section 7).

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
