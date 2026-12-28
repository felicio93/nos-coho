"""Moved to coho.evaluation.stations.submit_tidal_analysis. This name is kept for job scripts, run folders and
imports made before the move: it is the same module."""
import importlib as _il
import sys as _sys

_m = _il.import_module("coho.evaluation.stations.submit_tidal_analysis")
if __name__ == "__main__":
    _sys.exit(_m.main())
_sys.modules[__name__] = _m
