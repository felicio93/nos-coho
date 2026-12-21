"""
models/schism_mice/postprocess/submit_collocate_icesat2.py
==========================================================
Submit collocate_icesat2 (see icesat2.py): a SLURM array with one task per
run group in the comparison window, then the merge, skill and plots
(afterok). Groups already collocated are skipped; with all of them done
only the merge is submitted.
"""

from pathlib import Path

from coho.core.config import model_dir
from coho.core.environment import env_python
from coho.core.slurm import (DEFAULT_ACCOUNT, DEFAULT_MAIL_USER,
                             DEFAULT_PARTITION, SlurmSubmitter)
from coho.models.schism_mice.postprocess.icesat2 import (
    groups_in_window, merged_file, obs_dir, out_dir)

TEMPLATES_DIR = Path(__file__).resolve().parents[1] / "templates" / "slurm"


def submit_collocate_icesat2(cfg: dict, config_dir: Path) -> str:
    """Returns the job id of the last job submitted, '' if none."""
    pid = cfg["project_id"]
    mdir = model_dir(cfg)
    logdir = mdir / "logs"
    logdir.mkdir(parents=True, exist_ok=True)
    odir = out_dir(cfg)
    if (odir / "collocate_icesat2.done").exists():
        print("  collocate_icesat2: already complete, skipping "
              "(delete collocate_icesat2.done to redo).")
        return ""
    if merged_file(cfg) is None:
        print(f"  collocate_icesat2: no icesat2_atl10_*.nc in {obs_dir(cfg)}; "
              f"run download_icesat2 first.")
        return ""
    groups = groups_in_window(cfg)
    if not groups:
        print("  collocate_icesat2: no run group in the window.")
        return ""
    gdir = odir / "groups"
    pending = [g for g in groups
               if not (gdir / f"collocated_fb_{g}.nc").exists()
               and not (gdir / f"collocated_fb_{g}.empty").exists()]

    slurm = cfg.get("slurm", {})
    common = {
        "ACCOUNT": slurm.get("account", DEFAULT_ACCOUNT),
        "PARTITION": slurm.get("partition", DEFAULT_PARTITION),
        "MAILUSER": slurm.get("mail_user", DEFAULT_MAIL_USER),
        "WORKDIR": str(mdir),
        "LOGDIR": str(logdir),
        "PY": env_python(cfg, "collocate_icesat2", default="coho_plot"),
        "SCRIPT": "-m coho.models.schism_mice.postprocess.icesat2",
        "CONFIG_DIR": str(config_dir),
    }
    sub = SlurmSubmitter(TEMPLATES_DIR)
    dependency = None
    if pending:
        manifest = logdir / "collocate_icesat2_groups.manifest"
        manifest.write_text("\n".join(pending) + "\n")
        stage1 = dict(common, JOBNAME=f"is2_grp_M{pid}",
                      NTASKS=str(len(pending)),
                      ARRAY_THROTTLE=str(slurm.get(
                          "collocate_icesat2_array_throttle", 20)),
                      MEM=slurm.get("collocate_icesat2_mem", "32G"),
                      WALLTIME=slurm.get("collocate_icesat2_walltime",
                                         "02:00:00"),
                      MANIFEST=str(manifest))
        print(f"  Submitting collocate_icesat2: {len(pending)} group(s) "
              f"({pending[0]} -> {pending[-1]})")
        jid = SlurmSubmitter.parse_jobid(sub.render_and_submit(
            "collocate_icesat2_group.sbatch", stage1,
            logdir / "collocate_icesat2_group.sbatch"))
        dependency = f"afterok:{jid}" if jid else None
    else:
        print("  collocate_icesat2: all groups collocated, merge only.")

    stage2 = dict(common, JOBNAME=f"is2_merge_M{pid}",
                  MEM=slurm.get("collocate_icesat2_merge_mem", "16G"),
                  WALLTIME=slurm.get("collocate_icesat2_merge_walltime",
                                     "00:30:00"))
    jid2 = SlurmSubmitter.parse_jobid(sub.render_and_submit(
        "collocate_icesat2_merge.sbatch", stage2,
        logdir / "collocate_icesat2_merge.sbatch", dependency=dependency))
    print(f"  Logs: {logdir}/is2_*.out")
    return jid2
