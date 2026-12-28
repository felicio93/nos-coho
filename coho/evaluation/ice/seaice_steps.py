"""
coho/evaluation/ice/seaice_steps.py
===================================
The sea-ice postprocessing steps, shared by the ice models
(schism_mice, schism_wwm_mice, ufs_schism_cice):

  download_seaice   : NOAA/NSIDC sea-ice concentration CDR, daily (DTN)
  compare_seaice    : model vs NSIDC on the 25 km cells (SLURM)
  download_icesat2  : ICESat-2 ATL10 along-track freeboard (DTN, needs a
                      NASA Earthdata Login in ~/.netrc)
  collocate_icesat2 : model freeboard vs ICESat-2, skill and plots (SLURM)

The concentration comparison is what these models are run for: a steps.yaml
made before the steps existed (no line for them) runs them; an explicit
false turns them off. The ICESat-2 steps need credentials, so a steps.yaml
without a line for them skips them.
"""

from typing import Optional

ICE_STEPS = ("download_seaice", "compare_seaice",
             "download_icesat2", "collocate_icesat2")
# steps that run only when steps.yaml asks for them
OPT_IN = ("download_icesat2", "collocate_icesat2")


def run_seaice_steps(cfg: dict, config_dir, only: Optional[str] = None):
    """Kept for compatibility: the sea-ice steps (defaults as above) now run
    with every other Phase 5 step in coho.evaluation.postprocess_phase."""
    from coho.evaluation import postprocess_phase
    from coho.evaluation.registry import BY_NAME
    from coho.evaluation import _enabled
    model = cfg.get("model_type", "")
    for name in ICE_STEPS:
        if only in (None, name) and _enabled(BY_NAME[name], cfg, only, model):
            postprocess_phase(cfg, config_dir, only=name)
