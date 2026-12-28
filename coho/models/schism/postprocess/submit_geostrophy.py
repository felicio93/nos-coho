"""
models/schism/postprocess/submit_geostrophy.py
==============================================
Submit compare_geostrophy (see geostrophy.py): a SLURM array with one task
per run group (the model's daily ADT on the altimetry grid), then the
comparison (afterok). Groups already done are skipped; with all of them
done only the comparison is submitted.
"""

from pathlib import Path

from coho.core.config import model_dir
from coho.core.environment import env_python
from coho.core.slurm import (DEFAULT_ACCOUNT, DEFAULT_MAIL_USER,
                             DEFAULT_PARTITION, SlurmSubmitter)
from coho.models.schism.postprocess.geostrophy import (
    groups_in_window, obs_dir, obs_files, out_dir, settings)

TEMPLATES_DIR = Path(__file__).resolve().parents[1] / "templates" / "slurm"


def submit_compare_geostrophy(cfg: dict, config_dir: Path) -> str:
    pid = cfg["project_id"]
    mdir = model_dir(cfg)
    logdir = mdir / "logs"
    logdir.mkdir(parents=True, exist_ok=True)
    odir = out_dir(cfg)
    if (odir / "geostrophy.done").exists():
        print("  compare_geostrophy: geostrophy.done exists, already complete (delete it to "
              "redo the comparison, and groups/ to redo the model fields).")
        return ""
    if not obs_files(cfg):
        print(f"  compare_geostrophy: no adt_*.nc in {obs_dir(cfg)}; run download_adt first.")
        return ""
    st = settings(cfg)
    tides = mdir / f"P{pid}" / f"P{pid}_tides" / "tidal_constants.nc"
    if st["detide"] != "none" and not tides.exists():
        print("  NOTE: no tidal_constants.nc yet: the model fields will be daily means with the "
              "tides not removed (run tidal_analysis first for a cleaner comparison).")
    groups = groups_in_window(cfg)
    gdir = odir / "groups"
    pending = [g for g in groups
               if not ((gdir / f"model_adt_{g}.nc").exists()
                       or (gdir / f"model_adt_{g}.empty").exists())]
    slurm = cfg.get("slurm", {})
    common = {
        "ACCOUNT": slurm.get("account", DEFAULT_ACCOUNT),
        "PARTITION": slurm.get("partition", DEFAULT_PARTITION),
        "MAILUSER": slurm.get("mail_user", DEFAULT_MAIL_USER),
        "WORKDIR": str(mdir),
        "LOGDIR": str(logdir),
        "PY": env_python(cfg, "compare_geostrophy", default="coho_plot"),
        "SCRIPT": "-m coho.models.schism.postprocess.geostrophy",
        "CONFIG_DIR": str(config_dir),
    }
    sub = SlurmSubmitter(TEMPLATES_DIR)
    dependency = None
    if pending:
        manifest = logdir / "geostrophy_groups.manifest"
        manifest.write_text("\n".join(pending) + "\n")
        stage1 = dict(common, JOBNAME=f"geo_grp_M{pid}", NTASKS=str(len(pending)),
                      ARRAY_THROTTLE=str(slurm.get("geostrophy_array_throttle", 20)),
                      MEM=slurm.get("geostrophy_mem", "48G"),
                      WALLTIME=slurm.get("geostrophy_walltime", "02:00:00"),
                      MANIFEST=str(manifest))
        print(f"  Submitting model ADT on the altimetry grid: {len(pending)} group(s) "
              f"({pending[0]} -> {pending[-1]})")
        jid = SlurmSubmitter.parse_jobid(sub.render_and_submit(
            "geostrophy_group.sbatch", stage1, logdir / "geostrophy_group.sbatch"))
        dependency = f"afterok:{jid}" if jid else None
    else:
        print("  compare_geostrophy: model fields of all groups done, comparison only.")
    stage2 = dict(common, JOBNAME=f"geo_ana_M{pid}", CPUS=str(max(1, st["workers"])),
                  MEM=slurm.get("geostrophy_analyze_mem", "64G"),
                  WALLTIME=slurm.get("geostrophy_analyze_walltime", "02:00:00"))
    print("  Submitting geostrophic comparison (maps, skill, sections, GIF)"
          + (f" ({dependency})" if dependency else ""))
    jid2 = SlurmSubmitter.parse_jobid(sub.render_and_submit(
        "geostrophy_analyze.sbatch", stage2, logdir / "geostrophy_analyze.sbatch",
        dependency=dependency))
    print(f"  Logs: {logdir}/geo_*.out")
    return jid2
