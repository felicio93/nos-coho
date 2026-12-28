"""
models/schism_2d/driver.py
==========================
Schism2dDriver — standalone SCHISM in 2D barotropic mode.

SCHISM has no separate 2D code: a vgrid.in with one layer (SZ, nvrt = 2)
makes the model depth-averaged, and param.nml ibc = 1, ibtp = 0 makes it
barotropic (no T/S transport; SCHISM sets T = 10, S = 0 internally on a cold
start). The run starts from rest (ihot = 0) with the tides ramped in, forced
by tides at the open boundaries (bctides.in), sflux_air (nws = 2) and,
optionally, river volume sources (source.nc).

Inherits the SCHISM steps and adds:
  - gen_constant_gr3 : constant property files in fix/ (manning.gr3,
                       windrot_geo2proj.gr3) from modelsetup.yaml
                       (--phase setup)

Steps that need HYCOM or a 3D baroclinic model are reported as [N/A]:
  no hotstart, boundary T/S/velocity, nudging or estuary files are made,
  and the SST/Argo comparisons do not apply (no temperature is computed).
"""

from typing import Optional

from coho.models.base import ModelDriver
from coho.models.schism.driver import SchismDriver, _na

_NO_HYCOM = "2D barotropic: tides-only boundary, cold start, no HYCOM inputs"


class Schism2dDriver(SchismDriver):
    name = "SCHISM 2D"
    na_steps = {
        "gen_vgrid":          "2D uses the one-layer vgrid.in of the "
                              "template (ivcor=2)",
        "replicate_fix":      "copies 3D property files; 2D uses "
                              "gen_constant_gr3",
        "download_hycom":     _NO_HYCOM,
        "aggregate_hycom":    _NO_HYCOM,
        "plot_hycom":         _NO_HYCOM,
        "gen_estuary":        _NO_HYCOM,
        "gen_nudge_gr3":      _NO_HYCOM,
        "gen_hotstart":       _NO_HYCOM,
        "gen_3Dth":           _NO_HYCOM,
        "gen_nudge":          _NO_HYCOM,
        "plot_hycom_outputs": _NO_HYCOM,
    }

    def run(self, only: Optional[str] = None):
        from coho.models.schism.run.run_manager import run_phase
        from coho.models.schism_2d.run.setup_run import profile
        run_phase(self.cfg, self.config_dir, only=only,
                  profile=profile(self.cfg))
