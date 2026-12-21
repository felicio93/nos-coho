"""
models/schism_mice/postprocess/seaice_steps.py
==============================================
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
    model = cfg.get("model_type", "")

    def en(step):
        if only is not None:
            return step == only
        if step not in cfg:
            if step in OPT_IN:
                print(f"[NOTE] {step}: not in steps.yaml, skipped (add "
                      f"'{step}: true'; needs a NASA Earthdata Login)")
                return False
            print(f"[NOTE] {step}: not in steps.yaml, runs by default for "
                  f"model_type={model} (add '{step}: false' to skip)")
            return True
        return bool(cfg[step])

    if en("download_seaice"):
        from coho.core.environment import dtn_skip, is_dtn
        if not is_dtn():
            dtn_skip("download_seaice")
        else:
            print("[STEP] download_seaice")
            from coho.models.schism_mice.postprocess.download_seaice \
                import run_download_seaice
            run_download_seaice(cfg)
    else:
        print("[SKIP] download_seaice")

    if en("compare_seaice"):
        print("[STEP] compare_seaice")
        from coho.models.schism_mice.postprocess.submit_compare_seaice \
            import submit_compare_seaice
        submit_compare_seaice(cfg, config_dir)
    else:
        print("[SKIP] compare_seaice")

    if en("download_icesat2"):
        from coho.core.environment import dtn_skip, is_dtn
        if not is_dtn():
            dtn_skip("download_icesat2")
        else:
            print("[STEP] download_icesat2")
            from coho.models.schism_mice.postprocess.icesat2 import \
                run_download_icesat2
            run_download_icesat2(cfg)
    else:
        print("[SKIP] download_icesat2")

    if en("collocate_icesat2"):
        print("[STEP] collocate_icesat2")
        from coho.models.schism_mice.postprocess.submit_collocate_icesat2 \
            import submit_collocate_icesat2
        submit_collocate_icesat2(cfg, config_dir)
    else:
        print("[SKIP] collocate_icesat2")
