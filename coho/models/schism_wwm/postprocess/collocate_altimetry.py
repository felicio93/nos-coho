"""Moved to coho.evaluation.waves.collocate_altimetry_wwm. This name is kept for job scripts, run folders and
imports made before the move: it is the same module."""
import importlib as _il
import sys as _sys

if __name__ == "__main__":
    import runpy as _runpy
    _runpy.run_module("coho.evaluation.waves.collocate_altimetry_wwm", run_name="__main__", alter_sys=True)
else:
    _sys.modules[__name__] = _il.import_module("coho.evaluation.waves.collocate_altimetry_wwm")
