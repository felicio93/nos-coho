"""
models/schism/postprocess/submit_collocate_gliders.py
==========================================================
Submit collocate_gliders (see gliders.py): a SLURM array with one task per
run group in the comparison window, then the merge, skill and plots
(afterok). Groups already collocated are skipped; with all of them done
only the merge is submitted.
"""

from pathlib import Path

from coho.core.config import model_dir
from coho.core.environment import env_python
from coho.core.slurm import (DEFAULT_ACCOUNT, DEFAULT_MAIL_USER,
                             DEFAULT_PARTITION, SlurmSubmitter)
from coho.models.schism.postprocess.gliders import (
    groups_in_window, merged_file, obs_dir, out_dir, variables)

TEMPLATES_DIR = Path(__file__).resolve().parents[1] / "templates" / "slurm"


def submit_collocate_gliders(cfg: dict, config_dir: Path) -> str:
    """Returns the job id of the last job submitted, '' if none."""
    pid = cfg["project_id"]
    mdir = model_dir(cfg)
    logdir = mdir / "logs"
    logdir.mkdir(parents=True, exist_ok=True)
    odir = out_dir(cfg)
    if (odir / "collocate_gliders.done").exists():
        print("  collocate_gliders: already complete, skipping "
              "(delete collocate_gliders.done to redo).")
        return ""
    if merged_file(cfg) is None:
        print(f"  collocate_gliders: no gliders_*.nc in {obs_dir(cfg)}; "
              f"run download_gliders first.")
        return ""
    groups = groups_in_window(cfg)
    if not groups:
        print("  collocate_gliders: no run group in the window.")
        return ""
    gdir = odir / "groups"
    pending = [g for g in groups
               if not all((gdir / f"collocated_{v}_{g}.nc").exists()
                          or (gdir / f"collocated_{v}_{g}.empty").exists()
                          for v in variables(cfg))]

    slurm = cfg.get("slurm", {})
    common = {
        "ACCOUNT": slurm.get("account", DEFAULT_ACCOUNT),
        "PARTITION": slurm.get("partition", DEFAULT_PARTITION),
        "MAILUSER": slurm.get("mail_user", DEFAULT_MAIL_USER),
        "WORKDIR": str(mdir),
        "LOGDIR": str(logdir),
        "PY": env_python(cfg, "collocate_gliders", default="coho_plot"),
        "SCRIPT": "-m coho.models.schism.postprocess.gliders",
        "CONFIG_DIR": str(config_dir),
    }
    sub = SlurmSubmitter(TEMPLATES_DIR)
    dependency = None
    if pending:
        manifest = logdir / "collocate_gliders_groups.manifest"
        manifest.write_text("\n".join(pending) + "\n")
        stage1 = dict(common, JOBNAME=f"gld_grp_M{pid}",
                      NTASKS=str(len(pending)),
                      ARRAY_THROTTLE=str(slurm.get(
                          "collocate_gliders_array_throttle", 20)),
                      MEM=slurm.get("collocate_gliders_mem", "32G"),
                      WALLTIME=slurm.get("collocate_gliders_walltime",
                                         "02:00:00"),
                      MANIFEST=str(manifest))
        print(f"  Submitting collocate_gliders: {len(pending)} group(s) "
              f"({pending[0]} -> {pending[-1]})")
        jid = SlurmSubmitter.parse_jobid(sub.render_and_submit(
            "collocate_gliders_group.sbatch", stage1,
            logdir / "collocate_gliders_group.sbatch"))
        dependency = f"afterok:{jid}" if jid else None
    else:
        print("  collocate_gliders: all groups collocated, merge only.")

    stage2 = dict(common, JOBNAME=f"gld_merge_M{pid}",
                  MEM=slurm.get("collocate_gliders_merge_mem", "16G"),
                  WALLTIME=slurm.get("collocate_gliders_merge_walltime",
                                     "00:30:00"))
    jid2 = SlurmSubmitter.parse_jobid(sub.render_and_submit(
        "collocate_gliders_merge.sbatch", stage2,
        logdir / "collocate_gliders_merge.sbatch", dependency=dependency))
    print(f"  Logs: {logdir}/gld_*.out")
    return jid2
