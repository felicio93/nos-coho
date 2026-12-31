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


def mesh_triangles(i34, conn):
    """Triangles (n, 3), 0-based, of a mesh given as hgrid element types and
    1-based connectivity (quads split in two)."""
    conn = np.asarray(conn, dtype=np.int64) - 1
    i34 = np.asarray(i34)
    tri = conn[:, :3]
    quad = conn[i34 == 4]
    return np.vstack([tri, quad[:, [0, 2, 3]]]) if len(quad) else tri


def inside_mesh(lon, lat, x, y, tris, radius_deg: float = 1.0):
    """Points (lon, lat; either convention) that fall inside a triangle of the
    mesh (node x, y; tris 0-based). A box around the mesh is not enough for
    an irregular domain: points over land or outside the coast are left out.
    Only the triangles with a node within radius_deg of a point are
    searched, so memory follows the points, not the mesh."""
    import matplotlib.tri as mtri
    from scipy.spatial import cKDTree
    px = like(lon, x)
    py = np.asarray(lat, dtype=float)
    out = np.zeros(px.size, dtype=bool)
    ok = np.isfinite(px) & np.isfinite(py)
    if not ok.any():
        return out
    pts = np.unique(np.round(np.c_[px[ok], py[ok]], 4), axis=0)
    dn, _ = cKDTree(pts).query(np.c_[x, y], distance_upper_bound=radius_deg)
    near = np.isfinite(dn)
    sel = tris[near[tris].any(axis=1)]
    if not len(sel):
        return out
    used = np.unique(sel)
    pos = np.full(len(x), -1, dtype=np.int64)
    pos[used] = np.arange(used.size)
    tri = mtri.Triangulation(np.asarray(x)[used], np.asarray(y)[used], pos[sel])
    out[ok] = tri.get_trifinder()(px[ok], py[ok]) >= 0
    return out
