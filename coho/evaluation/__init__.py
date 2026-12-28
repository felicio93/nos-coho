"""
coho/evaluation
===============
Phase 5: evaluation of a run against observations, for every model type.

    fields/    field GIFs, vertical sections along transects, river sources,
               field snapshots during the run (diag_run)
    stations/  CO-OPS / NDBC station skill, tidal harmonic analysis
    ocean/     satellite SST, Argo, gliders, the cold pool, geostrophic
               currents vs altimetry
    waves/     WWM / WW3 wave skill, altimetry Hs, WW3 field GIFs
    ice/       NSIDC ice concentration, ICESat-2 freeboard

The steps, the models they apply to and what they call are listed once, in
coho.evaluation.registry (model applicability in coho.core.steps).
postprocess_phase runs them in that order. Download steps run on the
transfer / login nodes only; the others either run here or submit SLURM jobs.
"""

from pathlib import Path
from typing import Optional


def _enabled(step, cfg: dict, only: Optional[str], model: str) -> bool:
    if only is not None:
        return step.name == only
    if step.name in cfg:
        return bool(cfg[step.name])
    if step.default:
        print(f"[NOTE] {step.name}: not in steps.yaml, runs by default for "
              f"model_type={model} (add '{step.name}: false' to skip)")
        return True
    if step.note_missing:
        print(f"[NOTE] {step.name}: not in steps.yaml, skipped ({step.note_missing})")
    return False


def postprocess_phase(cfg: dict, config_dir, only: Optional[str] = None):
    """Run the Phase 5 steps that apply to cfg['model_type'] and are on in
    steps.yaml (or the one step of --only)."""
    from coho.core import steps as S
    from coho.core.config import model_dir
    from coho.core.environment import dtn_skip, is_dtn
    from coho.evaluation.registry import RUN_TIME_STEPS, STEPS

    config_dir = Path(config_dir)
    model = str(cfg.get("model_type", "schism")).lower()
    pdir = model_dir(cfg) / f"P{cfg['project_id']}"
    on_dtn = None
    for step in STEPS:
        if not S.applies(step.name, model):
            if only == step.name or (only is None and cfg.get(step.name)):
                why = S.NO_3D if model == "schism_2d" and step.name in S._RULES[S.THREE_D] \
                    else f"not part of model_type={model}"
                print(f"[N/A]  {step.name}  ({why})")
            continue
        if not _enabled(step, cfg, only, model):
            if only is None:
                print(f"[SKIP] {step.name}")
            continue
        if step.dtn:
            on_dtn = is_dtn() if on_dtn is None else on_dtn
            if not on_dtn:
                dtn_skip(step.name)
                continue
        if step.waits_for:
            folder, marker = step.waits_for
            if not (pdir / f"P{cfg['project_id']}_{folder}" / marker).exists():
                print(f"[NOTE] {step.name}: {step.waits_note}")
                continue
        print(f"[STEP] {step.name}")
        fn = step.function(model)
        fn(cfg) if step.args == "cfg" else fn(cfg, config_dir)
    for name in RUN_TIME_STEPS:
        if S.applies(name, model) and (only == name or (only is None and cfg.get(name))):
            print(f"[NOTE] {name} runs DURING the run (Phase 4), dispatched by auto_hotstart.py,")
            print("       not in the postprocess phase. Enable it before setup_run so it is "
                  "baked into the run dirs.")
