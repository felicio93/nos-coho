"""
models/schism/postprocess/submit_cold_pool.py
=============================================
Submit cold_pool (see cold_pool.py): a SLURM array with one task per run
group in the window (bottom temperature on the shelf nodes), then the
analysis (afterok): area series, maps, GIF, comparison with the
observations. Groups already extracted are skipped; with all of them done
only the analysis is submitted.
"""

from pathlib import Path

from coho.core.config import model_dir
from coho.core.environment import env_python
from coho.core.slurm import (DEFAULT_ACCOUNT, DEFAULT_MAIL_USER,
                             DEFAULT_PARTITION, SlurmSubmitter)
from coho.models.schism.postprocess.cold_pool import (
    groups_in_window, out_dir, settings)

TEMPLATES_DIR = Path(__file__).resolve().parents[1] / "templates" / "slurm"


def submit_cold_pool(cfg: dict, config_dir: Path) -> str:
    """Returns the job id of the last job submitted, '' if none."""
    pid = cfg["project_id"]
    mdir = model_dir(cfg)
    logdir = mdir / "logs"
    logdir.mkdir(parents=True, exist_ok=True)
    odir = out_dir(cfg)
    if (odir / "cold_pool.done").exists():
        print("  cold_pool: already complete, skipping (delete cold_pool.done to "
              "redo the analysis, and groups/ to extract again).")
        return ""
    st = settings(cfg)
    groups = groups_in_window(cfg)
    if not groups:
        print("  cold_pool: no run group in the window.")
        return ""
    gdir = odir / "groups"
    pending = [g for g in groups
               if not ((gdir / f"bottom_temperature_{g}.nc").exists()
                       or (gdir / f"bottom_temperature_{g}.empty").exists())]

    slurm = cfg.get("slurm", {})
    common = {
        "ACCOUNT": slurm.get("account", DEFAULT_ACCOUNT),
        "PARTITION": slurm.get("partition", DEFAULT_PARTITION),
        "MAILUSER": slurm.get("mail_user", DEFAULT_MAIL_USER),
        "WORKDIR": str(mdir),
        "LOGDIR": str(logdir),
        "PY": env_python(cfg, "cold_pool", default="coho_plot"),
        "SCRIPT": "-m coho.models.schism.postprocess.cold_pool",
        "CONFIG_DIR": str(config_dir),
    }
    sub = SlurmSubmitter(TEMPLATES_DIR)
    dependency = None
    if pending:
        manifest = logdir / "cold_pool_groups.manifest"
        manifest.write_text("\n".join(pending) + "\n")
        stage1 = dict(common, JOBNAME=f"cpool_grp_M{pid}",
                      NTASKS=str(len(pending)),
                      ARRAY_THROTTLE=str(slurm.get("cold_pool_array_throttle", 20)),
                      MEM=slurm.get("cold_pool_mem", "32G"),
                      WALLTIME=slurm.get("cold_pool_walltime", "02:00:00"),
                      MANIFEST=str(manifest))
        print(f"  Submitting cold_pool bottom temperature: {len(pending)} group(s) "
              f"({pending[0]} -> {pending[-1]}), box lon {st['lon']} lat {st['lat']}, "
              f"depth {st['depth_min']:g}-{st['depth_max']:g} m")
        jid = SlurmSubmitter.parse_jobid(sub.render_and_submit(
            "cold_pool_group.sbatch", stage1, logdir / "cold_pool_group.sbatch"))
        dependency = f"afterok:{jid}" if jid else None
    else:
        print("  cold_pool: bottom temperature of all groups extracted, analysis only.")

    stage2 = dict(common, JOBNAME=f"cpool_ana_M{pid}", CPUS=str(max(1, st["workers"])),
                  MEM=slurm.get("cold_pool_analyze_mem", "64G"),
                  WALLTIME=slurm.get("cold_pool_analyze_walltime", "02:00:00"))
    print("  Submitting cold_pool analysis (area, maps, GIF, observations)"
          + (f" ({dependency})" if dependency else ""))
    jid2 = SlurmSubmitter.parse_jobid(sub.render_and_submit(
        "cold_pool_analyze.sbatch", stage2, logdir / "cold_pool_analyze.sbatch",
        dependency=dependency))
    print(f"  Logs: {logdir}/cpool_*.out")
    return jid2
