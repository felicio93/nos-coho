"""Moved to coho.evaluation.ocean.submit_collocate_gliders. This name is kept for job scripts, run folders and
imports made before the move: it is the same module."""
import importlib as _il
import sys as _sys

_m = _il.import_module("coho.evaluation.ocean.submit_collocate_gliders")
if __name__ == "__main__":
    _sys.exit(_m.main())
_sys.modules[__name__] = _m
