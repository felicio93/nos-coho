#!/usr/bin/env python
"""Element geometry around one mesh node, against its neighbours and the
whole mesh: is the mesh odd where a model blew up?

    python utils/mesh_node_report.py --hgrid fix/hgrid.gr3 --node 812345 \
        [--lonlat 198.2 64.5] [--rings 2] [--map out.jpg] [--map-km 15]

--node is the 1-based node number (hgrid.gr3 / mesh.msh numbering, as WW3's
IX of an unstructured grid); --lonlat picks the nearest node instead (either
longitude convention).

Printed:
- the node: position, depth, whether it is on a mesh boundary, how many
  elements share it;
- each element around it (ring 1): area (m2), shortest and longest edge (m),
  smallest and largest angle (deg), the area relative to the median of the
  ring-2 elements, and where its area and smallest angle fall in the whole
  mesh (percentile);
- the depth of the node and its neighbours, and the steepest depth change
  along an edge (m per m);
- in single precision (WW3 keeps node coordinates as REAL): elements whose
  area is zero or negative;
- for the whole mesh: percentiles of area and angles, counts of slivers
  (smallest angle < 10 or < 5 deg, largest > 150 deg) and of neighbour pairs
  whose areas differ by more than 5x.

--map writes a zoom of the elements around the node coloured by their
smallest angle, the node marked. Geometry uses a local metric projection
(equirectangular about each element), fine at element scale.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

R_EARTH = 6371000.0


def _tri_metrics(x, y, tris):
    """Area (m2), edge lengths (n, 3; edge k is opposite node k), angles
    (n, 3; deg, angle k at node k) of lon/lat triangles."""
    lat0 = np.radians(y[tris].mean(axis=1))
    X = np.radians(x[tris]) * R_EARTH * np.cos(lat0)[:, None]
    Y = np.radians(y[tris]) * R_EARTH
    # unwrap longitudes across 0/360 inside an element
    X = X - X[:, :1]
    wrap = np.abs(X) > np.pi * R_EARTH
    X = np.where(wrap, X - np.sign(X) * 2 * np.pi * R_EARTH * np.cos(lat0)[:, None], X)
    Y = Y - Y[:, :1]
    e = np.stack([np.hypot(X[:, 2] - X[:, 1], Y[:, 2] - Y[:, 1]),
                  np.hypot(X[:, 0] - X[:, 2], Y[:, 0] - Y[:, 2]),
                  np.hypot(X[:, 1] - X[:, 0], Y[:, 1] - Y[:, 0])], axis=1)
    area = 0.5 * ((X[:, 1] - X[:, 0]) * (Y[:, 2] - Y[:, 0])
                  - (X[:, 2] - X[:, 0]) * (Y[:, 1] - Y[:, 0]))
    with np.errstate(invalid="ignore", divide="ignore"):
        a, b, c = e[:, 0], e[:, 1], e[:, 2]
        ang = np.degrees(np.stack([
            np.arccos(np.clip((b * b + c * c - a * a) / (2 * b * c), -1, 1)),
            np.arccos(np.clip((a * a + c * c - b * b) / (2 * a * c), -1, 1)),
            np.arccos(np.clip((a * a + b * b - c * c) / (2 * a * b), -1, 1))], axis=1))
    return area, e, ang


def _single_precision_area(x, y, tris):
    """Signed area of each triangle from float32 lon/lat (WW3's REAL)."""
    xs, ys = x.astype(np.float32), y.astype(np.float32)
    x0, y0 = xs[tris[:, 0]], ys[tris[:, 0]]
    return ((xs[tris[:, 1]] - x0) * (ys[tris[:, 2]] - y0)
            - (xs[tris[:, 2]] - x0) * (ys[tris[:, 1]] - y0))


def _boundary_nodes(tris, n):
    e = np.sort(np.vstack([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1)
    key = e[:, 0].astype(np.int64) * n + e[:, 1]
    u, cnt = np.unique(key, return_counts=True)
    b = u[cnt == 1]
    out = np.zeros(n, dtype=bool)
    out[b // n] = True
    out[b % n] = True
    return out


def pct(values, v):
    """Percentile (0-100) of v within values."""
    return 100.0 * np.searchsorted(np.sort(values), v) / max(len(values), 1)


def report(x, y, dp, tris, node, rings=2, out=print):
    """Print the report for 0-based node; returns the ring-1 element indices."""
    from collections import defaultdict
    n = len(x)
    area, edges, ang = _tri_metrics(x, y, tris)
    amin, amax = ang.min(axis=1), ang.max(axis=1)
    node_el = defaultdict(list)
    for k, t in enumerate(tris):
        for v in t:
            node_el[int(v)].append(k)
    r1 = sorted(node_el[node])
    nodes = {node}
    for _ in range(rings):
        new = set()
        for v in nodes:
            for k in node_el[v]:
                new.update(int(w) for w in tris[k])
        nodes |= new
    ring_el = sorted({k for v in nodes for k in node_el[v]})
    bnd = _boundary_nodes(tris, n)
    out(f"node {node + 1}: lon {x[node]:.5f} lat {y[node]:.5f} depth {dp[node]:.2f} m | "
        f"on a mesh boundary: {'yes' if bnd[node] else 'no'} | elements sharing it: {len(r1)}")
    med = float(np.median(area[ring_el]))
    out(f"ring-1 elements (area relative to the median of {len(ring_el)} elements within {rings} rings, "
        f"{med:,.0f} m2):")
    out("   elem      area m2  x median  edge min  edge max  angle min  angle max  "
        "area pct  angle-min pct")
    for k in r1:
        out(f"  {k + 1:8d} {area[k]:12,.0f} {area[k] / med:8.2f} {edges[k].min():9.1f} "
            f"{edges[k].max():9.1f} {amin[k]:10.2f} {amax[k]:10.2f} {pct(area, area[k]):9.2f} "
            f"{pct(amin, amin[k]):13.2f}")
    nb = sorted({int(w) for k in r1 for w in tris[k]} - {node})
    dz = []
    for w in nb:
        lat0 = np.radians(0.5 * (y[node] + y[w]))
        dx = np.radians(((x[w] - x[node] + 180) % 360) - 180) * R_EARTH * np.cos(lat0)
        dy = np.radians(y[w] - y[node]) * R_EARTH
        dz.append(abs(dp[w] - dp[node]) / max(np.hypot(dx, dy), 1e-6))
    out(f"depth: node {dp[node]:.2f} m, neighbours {', '.join(f'{dp[w]:.2f}' for w in nb)} m | "
        f"steepest edge slope {max(dz) if dz else 0:.4f} m/m")
    sp = _single_precision_area(x, y, tris[r1])
    out(f"single precision (WW3 REAL): ring-1 elements with area <= 0: "
        f"{int((sp <= 0).sum())} of {len(r1)} (smallest |area| {np.abs(sp).min():.3e} deg2)")
    return r1, area, amin, amax


def mesh_summary(area, amin, amax, tris, out=print):
    q = [1, 5, 50, 95, 99]
    out("whole mesh: %d elements" % len(area))
    out("  area m2      p1/p5/p50/p95/p99: " + " / ".join(f"{v:,.0f}" for v in np.percentile(area, q)))
    out("  smallest angle deg p1/p5/p50: " + " / ".join(f"{v:.1f}" for v in np.percentile(amin, q[:3])))
    out("  largest angle deg p50/p95/p99: " + " / ".join(f"{v:.1f}" for v in np.percentile(amax, q[2:])))
    out(f"  slivers: smallest angle < 10 deg {int((amin < 10).sum())}, < 5 deg {int((amin < 5).sum())}; "
        f"largest angle > 150 deg {int((amax > 150).sum())}")
    e = np.vstack([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]])
    el = np.repeat(np.arange(len(tris))[None, :], 3, axis=0).ravel()
    e = np.sort(e, axis=1)
    order = np.lexsort((e[:, 1], e[:, 0]))
    es, ks = e[order], el[order]
    same = (es[1:] == es[:-1]).all(axis=1)
    a, b = ks[:-1][same], ks[1:][same]
    ratio = np.maximum(area[a], area[b]) / np.maximum(np.minimum(area[a], area[b]), 1e-9)
    out(f"  neighbour pairs with area ratio > 5: {int((ratio > 5).sum())} of {len(ratio)}")


def plot_map(x, y, tris, amin, node, path, km=15.0):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    dlat = km / 111.32
    dlon = dlat / max(np.cos(np.radians(y[node])), 0.05)
    xc = ((x[tris].mean(axis=1) - x[node] + 180) % 360) - 180
    yc = y[tris].mean(axis=1) - y[node]
    sel = np.flatnonzero((np.abs(xc) < dlon) & (np.abs(yc) < dlat))
    polys = [np.c_[((x[t] - x[node] + 180) % 360) - 180 + x[node], y[t]] for t in tris[sel]]
    fig, ax = plt.subplots(figsize=(8, 8 * dlat / dlon * np.cos(np.radians(y[node])) + 1.0),
                           constrained_layout=True)
    pc = PolyCollection(polys, array=amin[sel], cmap="viridis_r", edgecolors="k",
                        linewidths=0.3, clim=(0, 60))
    ax.add_collection(pc)
    ax.plot(x[node], y[node], "r*", ms=14, zorder=5)
    ax.set_xlim(x[node] - dlon, x[node] + dlon)
    ax.set_ylim(y[node] - dlat, y[node] + dlat)
    ax.set_aspect(1.0 / np.cos(np.radians(y[node])))
    fig.colorbar(pc, ax=ax, label="smallest angle of the element (deg)")
    ax.set_title(f"node {node + 1}: elements within {km:g} km", fontweight="bold")
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--hgrid", required=True, type=Path)
    ap.add_argument("--node", type=int, help="1-based node number")
    ap.add_argument("--lonlat", type=float, nargs=2, metavar=("LON", "LAT"))
    ap.add_argument("--rings", type=int, default=2)
    ap.add_argument("--map", type=Path)
    ap.add_argument("--map-km", type=float, default=15.0)
    ap.add_argument("--no-summary", action="store_true", help="skip the whole-mesh statistics")
    a = ap.parse_args(argv)
    if (a.node is None) == (a.lonlat is None):
        ap.error("give --node or --lonlat")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from coho.core.geo import like, mesh_triangles
    from coho.core.vgrid import read_hgrid
    x, y, dp, i34, conn = read_hgrid(a.hgrid)
    tris = mesh_triangles(i34, conn)
    if a.node is not None:
        node = a.node - 1
    else:
        lon = float(like([a.lonlat[0]], x)[0])
        d2 = (((x - lon + 180) % 360) - 180) ** 2 * np.cos(np.radians(a.lonlat[1])) ** 2 + (y - a.lonlat[1]) ** 2
        node = int(np.argmin(d2))
        print(f"nearest node to {a.lonlat[0]} {a.lonlat[1]}: {node + 1}")
    r1, area, amin, amax = report(x, y, dp, tris, node, a.rings)
    if not a.no_summary:
        mesh_summary(area, amin, amax, tris)
    if a.map:
        plot_map(x, y, tris, amin, node, a.map, a.map_km)
        print(f"map: {a.map}")


if __name__ == "__main__":
    main()
