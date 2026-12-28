<p align="center"><img src="assets/nos-coho-emblem.svg" alt="NOS-COHO emblem" width="160"></p>

# NOS-COHO user guide

Reference for **NOS-COHO** (Coupled Ocean Hindcast Orchestrator): building,
setting up, preprocessing, running and evaluating SCHISM hindcasts,
standalone or coupled to waves (WWM, WW3) and sea ice (MICE, CICE), in or
outside UFS-Coastal, for any domain (developed for the Alaska / Bering Sea,
STOFS-3D-AK). It runs on NOAA RDHPC Hercules and Gaea C6: downloads run on
the transfer node (Hercules) or the login nodes (Gaea), everything else on
login and compute nodes through SLURM.

For a short introduction see the [README](../README.md); for copy-paste
walkthroughs see the [Gaea tutorial](../tutorials/gaea.md) and the
[Hercules tutorial](../tutorials/hercules.md).

**Author:** Felicio Cassalho

---

## Contents

1. [Overview and supported models](guide/overview.md)
2. [Package architecture](guide/architecture.md): drivers, the evaluation
   package and its step registry, repository and project layout,
   conventions, adding a model or a step
3. [Installation and a new project](guide/installation.md)
4. [Building the executables](guide/build.md)
5. [Configuration reference](guide/configuration.md)
6. [Steps by phase](guide/phases.md)
7. [Running the workflow](guide/running.md): Hercules and Gaea, run
   management, variant projects, sentinels and `--refresh`
8. [Evaluation (Phase 5)](guide/evaluation/index.md): the step table, and one
   page per topic: [fields](guide/evaluation/fields.md),
   [stations and tides](guide/evaluation/stations.md),
   [ocean](guide/evaluation/ocean.md), [waves](guide/evaluation/waves.md),
   [sea ice](guide/evaluation/ice.md); comparing runs
9. [Known limitations and troubleshooting](guide/troubleshooting.md)
10. [Utilities](guide/utilities.md)

See also `tutorials/gaea.md` (for new users: a SCHISM year run on Gaea and its
coupled variants), `tutorials/hercules.md` (copy-paste walkthrough of every
step of a Hercules project) and `docs/history/AUDIT.md` (code review record,
written before the rename to NOS-COHO).
