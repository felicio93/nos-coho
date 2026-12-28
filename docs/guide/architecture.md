# Package architecture

## Package architecture

```
                   coho/orchestrator.py  (the coho command; `coho compare` too)
                                 │  reads project.yaml -> model_type
                                 ▼
                      coho.models.base.make_driver
                                 │
   ┌──────────────┬──────────────┼──────────────┬──────────────────┐
   ▼              ▼              ▼              ▼                  ▼
 SchismDriver  Schism2dDriver  SchismWwmDriver SchismMiceDriver  SchismWwmMiceDriver
 UfsSchismDriver   UfsSchismWw3Driver   UfsSchismCiceDriver
   │  build · setup · preprocess · run (per model, coho/models/<model>/)
   │  postprocess: the same for all, coho.evaluation.postprocess_phase
   ▼
 coho.evaluation  ── registry.py: every Phase 5 step (what it calls, per model)
   fields/ stations/ ocean/ waves/ ice/      templates/slurm/
   │
   ├── coho.io.schism     reading SCHISM output (new and old I/O)
   ├── coho.tidal         TPXO boundary tides; harmonic analysis (harmonic.py)
   └── coho.core          config, steps table (steps.py), geo (longitudes),
                          SLURM, parsers, plot style, environment, site
 coho.compare            side-by-side comparison of finished runs (one module per mode)
 coho.build              executables from source   coho.downloaders  HYCOM, ERA5, GloFAS
 coho.diagnostics        mesh, HYCOM, sflux, DATM debug plots
```

Key ideas:

- A **driver** (`ModelDriver` subclass) owns build, setup, preprocessing and
  the run of one model. Derived models inherit their parent driver and add
  or override only what differs; `schism_2d` marks the 3D/HYCOM steps N/A
  (`na_steps`) and runs `setup_run` with its own run profile.
- **Evaluation (Phase 5) is the same code for every model.** The steps are
  listed once in `coho/evaluation/registry.py`: what each calls (a different
  function per model where needed, e.g. `wave_skill` of WWM or WW3), whether
  it downloads (transfer / login node), its default, what it waits for, its
  output folder and markers, a description. Which models a step applies to,
  for every phase, is in `coho/core/steps.py`. The dispatcher, the
  orchestrator's step lists, `--refresh`, the template checker, the tests and
  the [step table](evaluation/index.md#steps) all read these two tables.
- **`coho.io.schism`** reads model output for every step: format detection
  (`out2d_*.nc` new I/O or `schout_*.nc` old I/O), mesh, variable names of
  both formats (`var_name`, `old_name`), layers (surface, bottom, index),
  stacks, node subsets read in contiguous blocks. **`coho.core.geo`** holds
  the longitude conventions: a domain, a mesh and an observation file may
  each use 0..360 or -180..180.
- **`coho.core`** holds the shared plumbing: config loading and group
  enumeration, `.gr3` and `station.in` parsing, plot style, `SlurmSubmitter`
  (render `{{KEY}}` templates + `sbatch`), environment guards (`check_dtn`,
  `is_dtn`, `check_cdsapi`, `env_python`, `setup_envs`), site profiles.
- **`coho.build`** compiles the executables (`recipe.py` machine profiles +
  `build.yaml`, `sources.py` git checkouts, `builder.py` one SLURM job per
  target, `finish.py` install + provenance, `patches/` source patches).
- **Moved modules keep their old names.** Modules moved to `coho.evaluation`
  (and `coho.core.tides`, now `coho.tidal.harmonic`) left a forwarding module
  at the old path, so job scripts, run folders and imports made before the
  move keep working; new code uses the new paths.

## Repository structure

```
nos-coho/                               <- git repo (clone this on the HPC)
├── pyproject.toml                      <- installable package (pip install -e .; extras [test])
├── README.md                           <- short introduction
├── docs/user_guide.md                  <- the guide's contents page
├── docs/guide/                         <- the guide, one page per subject;
│   └── evaluation/                        evaluation: one page per topic
├── docs/history/AUDIT.md               <- code review record (before the rename)
├── docs/assets/                        <- logo (emblem, icon, lockups, favicon)
├── docs/vgrid_candidates_alaska.yaml   <- vertical-grid candidates for vgrid_eval
├── tutorials/gaea.md, hercules.md      <- copy-paste walkthroughs
├── tests/                              <- unit tests (pytest; synthetic runs, no HPC)
├── .github/workflows/tests.yml         <- template check + tests on every push
├── utils/                              <- compare_runs.py (= coho compare), source.nc
│                                          merge, template and mesh checks, variants
├── templates/                          <- one folder per model, mirroring M{ID}/
│   ├── schism/ schism_2d/ schism_wwm/ schism_mice/ schism_wwm_mice/
│   │   ufs_schism/ ufs_schism_ww3/ ufs_schism_cice/
│   │     config/  project.yaml domain.yaml steps.yaml envs.yaml <model>.yaml
│   │              modelsetup.yaml postprocess.yaml build.yaml
│   │     fix/     starter files (param.nml, run_test, run_comb, ...)
│   └── README.md                       <- origin of every template file
└── coho/
    ├── orchestrator.py  the coho command (also python -m coho)
    ├── build/           recipe, sources, builder, finish, runner, hycom_patches,
    │                    machines/<hpc>.yaml (+ UFS modulefiles), patches/, templates/
    ├── core/            config, steps (which models each step applies to), geo,
    │                    mesh_parser, station_parser, scaffold, partition, plot_style,
    │                    slurm, templating, environment, site, setup_phase, vgrid,
    │                    vgrid_eval, mesh_check, compare (skill)
    ├── io/              schism.py: SCHISM output, new and old I/O
    ├── evaluation/      Phase 5: __init__ (dispatcher), registry, plot_common,
    │   ├── fields/      plot_outputs, plot_transects, river_flow, diag_run
    │   ├── stations/    station_skill, tidal_analysis, download_coops / _ndbc
    │   ├── ocean/       compare_sst, collocate_argo / argo_plots, gliders, cold_pool,
    │   │                geostrophy, download_sst / _argo
    │   ├── waves/       wave_skill_wwm / _ww3, collocate_altimetry_wwm / _ww3,
    │   │                altimetry_plots, plot_outputs_ww3, download_altimetry
    │   ├── ice/         compare_seaice, download_seaice, icesat2
    │   └── templates/slurm/   job templates of the evaluation steps
    ├── compare/         coho compare: cli, common, one module per mode
    ├── downloaders/     hycom.py, era5.py, glofas.py
    ├── diagnostics/     inspect_mesh, plot_hycom, plot_sflux, plot_datm, submit_*
    ├── tidal/           tides.py, tpxo.py (TPXO9, from pyschism), harmonic.py
    └── models/
        ├── base.py                     ModelDriver ABC + make_driver()
        ├── schism/                     driver, preprocess/, run/, templates/
        │                               {slurm, auto_hotstart.py}
        ├── schism_2d/                  driver, preprocess/ (gen_constant_gr3),
        │                               run/setup_run.py (2D run profile)
        ├── schism_wwm/                 driver, preprocess/ (gen_wwmbnd, gen_wwminput),
        │                               run/, templates/
        ├── ufs_schism/                 driver, preprocess/ (DATM, ESMF mesh, UFS
        │                               config files), run/, templates/
        ├── ufs_schism_ww3/             driver, preprocess/ (WW3 mesh, shel/ounp),
        │                               run/, templates/
        ├── schism_mice/                driver, mice_nml.py, preprocess/ (gen_mice_nml,
        │                               gen_ice_hotstart), run/, templates/
        ├── schism_wwm_mice/            driver, run/setup_run.py (WWM + MICE)
        └── ufs_schism_cice/            driver, preprocess/ (gen_cice_grid, gen_ice_in),
                                        run/, templates/
```
(`coho/models/*/postprocess/` hold only forwarding modules to `coho.evaluation`.)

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

## Adding a new model

1. Create `coho/models/<name>/driver.py`. For SCHISM-based couplings
   inherit `SchismDriver` (see `SchismWwmDriver`); for UFS-based ones inherit
   `UfsSchismDriver` (see `UfsSchismWw3Driver`); override only what differs.
   Phase 5 needs nothing: the base driver runs `coho.evaluation`.
2. Register it in `coho/models/base.py::make_driver` and add the name to
   `KNOWN_MODEL_TYPES` in `coho/core/config.py` and `MODEL_TYPES` in
   `coho/core/steps.py`; put the new model in the model sets of
   `coho/core/steps.py` its steps belong to (e.g. `WAVES`, `ICE`).
3. Add `templates/<name>/config/` (project, domain, steps, envs, a
   self-contained `<name>.yaml` since only the active model's yaml is loaded,
   postprocess and build) and `templates/<name>/fix/` (starter files), register
   the model in `coho/core/scaffold.py` (`MODELS`, `TEMPLATE_FILES`,
   `REQUIRED`) and run `python utils/check_config_templates.py` (also part of
   the tests). SLURM templates under `templates/slurm/` are packaged by the
   `"*"` rule of `pyproject.toml`.
4. Drive SLURM templates with a `core.slurm.SlurmSubmitter`.
5. New preprocessing steps: add them to `PREPROCESS_STEPS` (or the setup
   order) in `orchestrator.py`, their sentinels to `_SENTINELS`, and the
   models they apply to in `coho/core/steps.py`.

## Adding an evaluation step

1. Write the step in the topic package (`coho/evaluation/<topic>/`): a
   function `f(cfg)` (downloads) or `f(cfg, config_dir)`; a step that submits
   SLURM jobs has its `submit_<step>.py` and templates in
   `coho/evaluation/templates/slurm/` (`TEMPLATES_DIR =
   Path(__file__).resolve().parents[1] / "templates" / "slurm"`). Read model
   output with `coho.io.schism` (both formats) and put longitudes in the
   needed convention with `coho.core.geo`.
2. Add one `Step(...)` to `STEPS` in `coho/evaluation/registry.py` (in the
   order it should run), and its models in `coho/core/steps.py` if it does
   not apply to all.
3. Add the `steps.yaml` line and the `postprocess.yaml` settings to every
   model template it applies to (the template check and the tests compare
   them with `coho/core/steps.py`).
4. Document it in its topic page under `docs/guide/evaluation/` and
   regenerate the step table: `python -m coho.evaluation.registry` (a test
   checks the table is current).
5. Add a test on a synthetic run (`tests/synthetic.py` builds meshes and
   output in both formats).

## Tests

`pip install -e ".[test]"` then `pytest` (about a minute, no HPC needed):
core functions, the tidal engine (against UTide), the HYCOM day checks, every
evaluation step on small synthetic runs in both output formats, the SLURM
submissions (with a fake `sbatch`), the step registry and dispatcher, the
template check, the `coho compare` modes and the documentation links.
GitHub Actions runs the template check and the tests on every push.
