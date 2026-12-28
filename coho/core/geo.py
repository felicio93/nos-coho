"""
coho/core/geo.py
================
Longitude conventions and distances, for any domain.

A domain whose box crosses the dateline is plotted in 0..360
(domain.yaml lon_reference: '360'), others in -180..180. Meshes, model
output and observations may each use either convention; these helpers put
longitudes in the one needed.
"""

import numpy as np

KM_PER_DEG = 111.32          # km per degree of latitude (and of longitude at the equator)


def to_convention(lon, lon360: bool):
    """Longitudes in 0..360 (lon360) or -180..180."""
    lon = np.asarray(lon, dtype=float)
    return lon % 360.0 if lon360 else ((lon + 180.0) % 360.0) - 180.0


def domain_lon(cfg: dict, lon):
    """Longitudes in the domain's convention (domain.yaml lon_reference)."""
    return to_convention(lon, str(cfg.get("lon_reference", "180")) == "360")


def like(lon, xref):
    """Longitudes in the convention of xref (e.g. the mesh's node x):
    0..360 if xref has values above 180, else -180..180."""
    return to_convention(lon, float(np.nanmax(xref)) > 180.0)


def boxes_180(lon_min, lon_max) -> list:
    """The longitude range [lon_min, lon_max] (either convention) as one or
    two boxes in -180..180 (two when it crosses the dateline)."""
    if float(lon_max) - float(lon_min) >= 359.0:
        return [(-180.0, 180.0)]
    lo, hi = (float(v) for v in to_convention([lon_min, lon_max], False))
    return [(lo, hi)] if lo <= hi else [(lo, 180.0), (-180.0, hi)]


def in_box(lon, lat, lon_range, lat_range, xref=None):
    """Points inside a lon/lat box given in either convention; the box is
    put in the convention of xref (default: of lon). A box across the
    dateline in -180..180 data is handled."""
    lon = np.asarray(lon, dtype=float)
    lat = np.asarray(lat, dtype=float)
    lo, hi = (float(v) for v in like(lon_range, lon if xref is None else xref))
    inlon = (lon >= lo) & (lon <= hi) if lo <= hi else (lon >= lo) | (lon <= hi)
    return inlon & (lat >= min(lat_range)) & (lat <= max(lat_range))
