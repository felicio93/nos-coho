"""
models/schism/postprocess/submit_plot_transects.py
==================================================
Two-stage SLURM launcher for plot_transects (see plot_transects.py).

Stage 1 — one MPI job: the tasks (one per output file and transect) are
spread over the ranks (slurm.plot_transects_max_ntasks, default 200;
ranks per node slurm.plot_transects_ranks_per_node, default 10).
Stage 2 — GIF assembly and location maps (serial, afterok).
With .frames_done present only Stage 2 is submitted.
"""

import math
from pathlib import Path

from coho.core.config import model_dir
from coho.core.environment import env_python
from coho.core.slurm import (DEFAULT_ACCOUNT, DEFAULT_MAIL_USER,
                             DEFAULT_PARTITION, SlurmSubmitter)
from coho.models.schism.postprocess.plot_transects import (
    out_dir, task_list, transect_files, transect_name, var_specs)

TEMPLATES_DIR = Path(__file__).resolve().parent.parent / "templates" / "slurm"


def submit_plot_transects(cfg: dict, config_dir: Path) -> str:
    pid = cfg["project_id"]
    mdir = model_dir(cfg)
    logdir = mdir / "logs"
    logdir.mkdir(parents=True, exist_ok=True)
    odir = out_dir(cfg)
    if (odir / "transects.done").exists():
        print("  plot_transects: transects.done exists, already complete "
              "(delete it, and .frames_done / frames/, to redo).")
        return ""
    trs = transect_files(cfg)
    missing = [str(f) for f in trs if not Path(f).exists()]
    if not trs or missing:
        print(f"  plot_transects: no transect file ({missing or 'fix/transect*.bp'}); nothing to do.")
        return ""
    specs = var_specs(cfg)
    if not specs:
        print("  plot_transects: transects_vars is empty; nothing to do.")
        return ""
    odir.mkdir(parents=True, exist_ok=True)
    slurm = cfg.get("slurm", {})
    common = {
        "ACCOUNT": slurm.get("account", DEFAULT_ACCOUNT),
        "PARTITION": slurm.get("plot_transects_partition",
                               slurm.get("partition", DEFAULT_PARTITION)),
        "QOS": slurm.get("plot_transects_qos", slurm.get("plot_outputs_qos", "windfall")),
        "MAILUSER": slurm.get("mail_user", DEFAULT_MAIL_USER),
        "WORKDIR": str(mdir),
        "LOGDIR": str(logdir),
        "PY": env_python(cfg, "plot_transects", default="coho_plot"),
        "SCRIPT": "-m coho.models.schism.postprocess.plot_transects",
        "CONFIG_DIR": str(config_dir),
    }
    sub = SlurmSubmitter(TEMPLATES_DIR)
    dependency = None
    names = ", ".join(transect_name(f) for f in trs)
    if not (odir / ".frames_done").exists():
        files = task_list(cfg)
        if not files:
            print("  plot_transects: no output files found. Has the model run completed?")
            return ""
        ntask = len(files) * len(trs)
        ntasks = min(ntask, int(slurm.get("plot_transects_max_ntasks", 200)))
        per_node = int(slurm.get("plot_transects_ranks_per_node", 10))
        nnodes = math.ceil(ntasks / per_node)
        from coho.core.site import mpi_python
        stage1 = dict(common, MPI_PY_SETUP=mpi_python()["setup"],
                      MPI_PY_SRUN=mpi_python()["srun"],
                      JOBNAME=f"transect_frm_M{pid}", NNODES=str(nnodes),
                      NTASKS=str(ntasks),
                      MEM=slurm.get("plot_transects_mem", "8G"),
                      WALLTIME=slurm.get("plot_transects_walltime", "02:00:00"))
        print(f"  Submitting plot_transects MPI frames: {len(files)} output file(s) x "
              f"{len(trs)} transect(s) ({names}) = {ntask} task(s) on {ntasks} rank(s), "
              f"{nnodes} node(s); variables: {', '.join(v['var_name'] for v in specs)}")
        jid = SlurmSubmitter.parse_jobid(sub.render_and_submit(
            "plot_transects_mpi.sbatch", stage1, logdir / "plot_transects_mpi.sbatch"))
        dependency = f"afterok:{jid}" if jid else None
    else:
        print("  plot_transects: frames already complete (.frames_done exists), GIFs only.")
    stage2 = dict(common, JOBNAME=f"transect_gif_M{pid}",
                  MEM=slurm.get("plot_transects_gif_mem", "32G"),
                  WALLTIME=slurm.get("plot_transects_gif_walltime", "01:00:00"))
    print("  Submitting plot_transects GIF assembly and location maps"
          + (f" ({dependency})" if dependency else ""))
    jid2 = SlurmSubmitter.parse_jobid(sub.render_and_submit(
        "plot_transects_gif.sbatch", stage2, logdir / "plot_transects_gif.sbatch",
        dependency=dependency))
    print(f"  Logs: {logdir}/plot_transects_*.out")
    return jid2
