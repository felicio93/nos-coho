"""
coho/evaluation/stations/submit_tidal_analysis.py
=================================================
Submit tidal_analysis (see tides.py): with tides_maps, a SLURM array over
blocks of nodes (tides_map_chunks) that fits every node's water level, then
the analysis job (afterok): maps, stations against CO-OPS and NOAA's
constants. Blocks already fitted are skipped; without tides_maps, or with
all blocks done, only the analysis is submitted.
"""

from pathlib import Path

from coho.core.config import model_dir
from coho.core.environment import env_python
from coho.core.slurm import (DEFAULT_ACCOUNT, DEFAULT_MAIL_USER,
                             DEFAULT_PARTITION, SlurmSubmitter)
from coho.evaluation.stations.tidal_analysis import out_dir, settings

TEMPLATES_DIR = Path(__file__).resolve().parents[1] / "templates" / "slurm"


def submit_tidal_analysis(cfg: dict, config_dir: Path) -> str:
    pid = cfg["project_id"]
    mdir = model_dir(cfg)
    logdir = mdir / "logs"
    logdir.mkdir(parents=True, exist_ok=True)
    odir = out_dir(cfg)
    if (odir / "tides.done").exists():
        print("  tidal_analysis: tides.done exists, already complete (delete it to redo the "
              "analysis, and chunks/ to refit the maps).")
        return ""
    st = settings(cfg)
    print(f"  tidal_analysis: {st['start']} -> {st['end']} ({st['hours'] / 24:.0f} days), "
          f"{len(st['names'])} constituents: {', '.join(st['names'])}"
          + (f"; dropped (Rayleigh, window too short): {', '.join(st['dropped'])}"
             if st["dropped"] else ""))
    slurm = cfg.get("slurm", {})
    common = {
        "ACCOUNT": slurm.get("account", DEFAULT_ACCOUNT),
        "PARTITION": slurm.get("partition", DEFAULT_PARTITION),
        "MAILUSER": slurm.get("mail_user", DEFAULT_MAIL_USER),
        "WORKDIR": str(mdir),
        "LOGDIR": str(logdir),
        "PY": env_python(cfg, "tidal_analysis", default="coho_plot"),
        "SCRIPT": "-m coho.evaluation.stations.tidal_analysis",
        "CONFIG_DIR": str(config_dir),
    }
    sub = SlurmSubmitter(TEMPLATES_DIR)
    dependency = None
    if st["maps"]:
        cdir = odir / "chunks"
        pending = [k + 1 for k in range(st["chunks"])
                   if not (cdir / f"tides_chunk_{k:03d}.npz").exists()]
        if pending:
            manifest = logdir / "tides_chunks.manifest"
            manifest.write_text("\n".join(str(k) for k in pending) + "\n")
            stage1 = dict(common, JOBNAME=f"tides_map_M{pid}", NTASKS=str(len(pending)),
                          ARRAY_THROTTLE=str(slurm.get("tides_array_throttle", 30)),
                          MEM=slurm.get("tides_mem", "32G"),
                          WALLTIME=slurm.get("tides_walltime", "02:00:00"),
                          MANIFEST=str(manifest))
            print(f"  Submitting tidal maps: {len(pending)} of {st['chunks']} node block(s)")
            jid = SlurmSubmitter.parse_jobid(sub.render_and_submit(
                "tides_chunk.sbatch", stage1, logdir / "tides_chunk.sbatch"))
            dependency = f"afterok:{jid}" if jid else None
        else:
            print("  tidal maps: all node blocks fitted, analysis only.")
    stage2 = dict(common, JOBNAME=f"tides_ana_M{pid}", CPUS=str(max(1, st["workers"])),
                  MEM=slurm.get("tides_analyze_mem", "64G"),
                  WALLTIME=slurm.get("tides_analyze_walltime", "02:00:00"))
    print("  Submitting tidal analysis (maps, CO-OPS stations, NOAA constants)"
          + (f" ({dependency})" if dependency else ""))
    jid2 = SlurmSubmitter.parse_jobid(sub.render_and_submit(
        "tides_analyze.sbatch", stage2, logdir / "tides_analyze.sbatch", dependency=dependency))
    print(f"  Logs: {logdir}/tides_*.out")
    return jid2
