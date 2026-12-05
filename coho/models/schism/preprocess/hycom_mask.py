"""
models/schism/preprocess/hycom_mask.py
======================================
One land mask per group for the HYCOM stacks (SSH_1.nc, UV_1.nc, TS_1.nc).

The SCHISM HYCOM utilities (gen_3Dth_from_hycom, gen_nudge_from_hycom) take
the wet points from the first record of a stack; a point that is land
(fill value) at a later record makes them stop with "Impossible (4)". That
happens when a group spans a change of HYCOM product with a different land
mask, e.g. GLBy0.08/expt_93.0 -> ESPC-D-V02 on 2024-09-05.

harmonize_masks(idir) makes the mask constant in time: a horizontal point
that is land (fill, NaN or < -29999) at the surface level of any variable in
any record becomes land in every record and variable of the three stacks.
The utilities fill such points from their wet neighbours. Stacks whose mask
does not change in time are left untouched, so the step costs one read of
the surface level per record.
"""

from pathlib import Path

import numpy as np

STACKS = ("SSH_1.nc", "UV_1.nc", "TS_1.nc")
_SKIP = {"time", "depth", "xlon", "ylat", "lon", "lat"}


def _fields(nc):
    """Data variables with a time and two horizontal dimensions."""
    out = []
    for name, v in nc.variables.items():
        if name in _SKIP or "time" not in v.dimensions or v.ndim < 3:
            continue
        out.append(v)
    return out


def _land(arr, fill):
    a = np.ma.filled(np.ma.masked_invalid(arr), -30000.0)
    land = a < -29999.0
    if fill is not None:
        land |= np.isclose(a, fill)
    return land


def _hdims(v):
    """Names of the (y, x) horizontal dimensions of v, in y-x order."""
    names = [d for d in v.dimensions if d not in ("time", "depth")]
    y = next(d for d in names if d in ("ylat", "lat", "y"))
    x = next(d for d in names if d in ("xlon", "lon", "x"))
    return y, x


def _surface_yx(v, t):
    """Record t at the surface level as an array ordered (y, x)."""
    dims = list(v.dimensions)
    idx = []
    for d in dims:
        idx.append(t if d == "time" else (0 if d == "depth" else slice(None)))
    a = np.asarray(np.ma.filled(np.ma.masked_invalid(v[tuple(idx)]), -30000.0))
    rest = [d for d in dims if d not in ("time", "depth")]
    y, x = _hdims(v)
    return a if rest == [y, x] else a.T


def harmonize_masks(idir: Path, label: str = "") -> int:
    """Make the land mask of the group's HYCOM stacks constant in time.
    Returns the number of horizontal points set to land (0 = unchanged)."""
    import netCDF4
    idir = Path(idir)
    files = [idir / f for f in STACKS if (idir / f).exists()]
    if not files:
        return 0
    land_any, land_first = None, None
    for f in files:
        with netCDF4.Dataset(str(f)) as nc:
            for v in _fields(nc):
                fill = getattr(v, "_FillValue", None)
                for t in range(v.shape[list(v.dimensions).index("time")]):
                    lm = _land(_surface_yx(v, t), fill)
                    land_any = lm if land_any is None else (land_any | lm)
                    if t == 0:
                        land_first = lm if land_first is None else (land_first | lm)
    if land_any is None:
        return 0
    n = int((land_any & ~land_first).sum())
    if n == 0:
        return 0
    for f in files:
        with netCDF4.Dataset(str(f), "r+") as nc:
            for v in _fields(nc):
                fill = getattr(v, "_FillValue", None)
                val = float(fill) if fill is not None else -30000.0
                dims = list(v.dimensions)
                y, x = _hdims(v)
                rest = [d for d in dims if d != "time"]
                # mask broadcast to the record's shape (time removed)
                m = land_any if [d for d in rest if d != "depth"] == [y, x] else land_any.T
                if "depth" in rest:
                    m = np.expand_dims(m, rest.index("depth"))
                ti = dims.index("time")
                for t in range(v.shape[ti]):
                    idx = [slice(None)] * len(dims); idx[ti] = t
                    a = v[tuple(idx)]
                    a = np.ma.filled(a, val) if np.ma.isMaskedArray(a) else np.array(a)
                    a = np.where(np.broadcast_to(m, a.shape), val, a)
                    v[tuple(idx)] = a
    print(f"  {label}HYCOM land mask made constant in time: {n} point(s) "
          f"that turn to land during the group set to land in every record "
          f"({', '.join(f.name for f in files)})")
    return n
