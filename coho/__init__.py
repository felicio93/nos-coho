"""
NOS-COHO: Coupled Ocean Hindcast Orchestrator
=============================================
Builds, sets up, runs and evaluates SCHISM hindcasts, standalone or coupled
to waves (WWM, WW3) and sea ice (MICE, CICE), in or outside UFS-Coastal.

Package layout
--------------
    coho.orchestrator   The `coho` command: phases build / setup /
                        preprocess / run / postprocess.
    coho.core           Shared plumbing (config, mesh parsing, SLURM, envs,
                        vertical grid, plotting).
    coho.build          Builds the executables (SCHISM, UFS-Coastal, utilities).
    coho.downloaders    Raw forcing-data fetchers (HYCOM, ERA5, GloFAS).
    coho.diagnostics    Model-agnostic diagnostic plots (mesh, HYCOM, sflux).
    coho.tidal          TPXO9 tidal database reader (vendored from pyschism).
    coho.models         Per-model driver tree. Each model has preprocess/run/
                        postprocess submodules plus a Driver that the
                        orchestrator selects via project.yaml `model_type`.
"""

__version__ = "0.2.0"
