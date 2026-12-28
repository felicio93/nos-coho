"""
coho/core/steps.py
==================
Which models every workflow step applies to (all phases). The template
checker, the postprocessing dispatcher and the tests read this table; the
per-model steps.yaml templates list exactly these steps.

Steps not named here apply to every model type.
"""

MODEL_TYPES = ("schism", "schism_2d", "schism_wwm", "schism_mice", "schism_wwm_mice",
               "ufs_schism", "ufs_schism_ww3", "ufs_schism_cice")
ALL = frozenset(MODEL_TYPES)
THREE_D = ALL - {"schism_2d"}
UFS = frozenset({"ufs_schism", "ufs_schism_ww3", "ufs_schism_cice"})
NATIVE = ALL - UFS
WWM = frozenset({"schism_wwm", "schism_wwm_mice"})
WW3 = frozenset({"ufs_schism_ww3"})
WAVES = WWM | WW3
MICE = frozenset({"schism_mice", "schism_wwm_mice"})
CICE = frozenset({"ufs_schism_cice"})
ICE = MICE | CICE

# Why a step does not apply to a model (printed when it is asked for anyway).
NO_3D = "2D barotropic: no vertical structure, temperature or salinity"

_RULES = {
    THREE_D: [
        # setup / preprocess: vertical grid, HYCOM inputs
        "gen_vgrid", "replicate_fix", "gen_nudge_gr3", "download_hycom", "aggregate_hycom",
        "plot_hycom", "gen_estuary", "gen_hotstart", "gen_3Dth", "gen_nudge",
        "plot_hycom_outputs",
        # evaluation that needs 3D fields
        "download_sst", "compare_sst", "download_argo", "collocate_argo", "plot_argo",
        "download_gliders", "collocate_gliders", "download_cold_pool_obs", "cold_pool",
        "plot_transects"],
    NATIVE: ["gen_partition"],
    UFS: ["gen_datm", "plot_datm", "gen_esmf_mesh", "gen_datm_in", "gen_datm_streams",
          "copy_fd_ufs", "copy_noahmptable", "gen_model_configure", "copy_modulefiles",
          "gen_ufs_configure"],
    WWM: ["gen_wwmbnd", "gen_wwminput"],
    WW3: ["gen_ww3_mesh", "gen_ww3_points", "gen_ww3_shel", "gen_ww3_ounp", "plot_outputs_ww3"],
    WAVES: ["wave_skill", "download_altimetry", "collocate_altimetry", "plot_altimetry"],
    MICE: ["download_hycom_ice", "gen_mice_nml", "gen_ice_hotstart"],
    ICE: ["gen_ice_mask", "download_seaice", "compare_seaice", "download_icesat2",
          "collocate_icesat2"],
    CICE: ["gen_cice_grid", "gen_ice_in"],
    frozenset({"schism", "schism_2d", "schism_mice", "schism_wwm_mice"}): ["diag_run_plots"],
}
STEP_MODELS = {step: models for models, steps in _RULES.items() for step in steps}


def applies(step: str, model: str) -> bool:
    """Does `step` apply to `model_type`?"""
    return model in STEP_MODELS.get(step, ALL)


def models_for(step: str) -> frozenset:
    return STEP_MODELS.get(step, ALL)
