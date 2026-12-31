#!/usr/bin/env python
"""
utils/ww3_depth_override.py
===========================
Write a ww3_depth_override file (gen_ww3_mesh): new WW3 depths for selected
mesh nodes, SCHISM keeping its own (hgrid.gr3). Made for a minimum-depth floor
in the mesh (e.g. every wet node at least 3 m deep) that WW3 cannot handle
where ocean swell runs onto it: those nodes can be given a deeper depth for
WW3 only.

Selection:
  --at-depth D        nodes whose depth is D (within --tol), e.g. the 3.00 m floor;
  --near-depth H      and (optional) within --within-km of a node deeper than H m
                      (exposure to swell: open water nearby);
  --box lon0 lon1 lat0 lat1   and (optional, repeatable) inside these boxes.
The selected nodes get --new-depth (m, positive down).

Outputs: the CSV (node,depth, 1-based ids as in the hgrid), and with --plot a
map of the whole domain with the changed nodes in red, plus zooms of the
largest groups (--zooms N).

  python utils/ww3_depth_override.py --hgrid M24A/fix/hgrid.ll --at-depth 3 \\
      --near-depth 100 --within-km 10 --new-depth 10 \\
      --out M24A/fix/ww3_depth_override.csv --plot M24A/fix/ww3_depth_override.jpg
"""

import argparse
import sys
from pathlib import Path

import numpy as np

KM_PER_DEG = 111.195


def read_hgrid(path, elements=False):
    """(lon, lat, depth) of the nodes, and the triangles (0-based; quads split
    into two) when elements is True."""
    with open(path) as f:
        f.readline()
        ne, nn = (int(v) for v in f.readline().split()[:2])
        xyz = np.loadtxt(f, max_rows=nn, usecols=(1, 2, 3))
        if not elements:
            return xyz[:, 0], xyz[:, 1], xyz[:, 2], None
        tris = []
        for _ in range(ne):
            p = f.readline().split()
            n = int(p[1])
            v = [int(a) - 1 for a in p[2:2 + n]]
            if n == 3:
                tris.append(v)
            elif n == 4:
                tris += [[v[0], v[1], v[2]], [v[0], v[2], v[3]]]
    return xyz[:, 0], xyz[:, 1], xyz[:, 2], np.asarray(tris, dtype=np.int64)


def select(x, y, d, at_depth, tol=1e-6, near_depth=None, within_km=None, boxes=None):
    """Boolean mask of the selected nodes, and the distance (km) from each node
    to the nearest node deeper than near_depth (NaN without near_depth)."""
    sel = np.abs(d - at_depth) <= tol
    dist = np.full(d.size, np.nan)
    if near_depth is not None:
        from scipy.spatial import cKDTree
        c = np.cos(np.radians(np.nanmean(y)))
        deep = d > near_depth
        if not deep.any():
            sys.exit(f"ERROR: no node deeper than {near_depth} m")
        tree = cKDTree(np.c_[x[deep] * c, y[deep]])
        dd, _ = tree.query(np.c_[x[sel] * c, y[sel]])
        dist[sel] = dd * KM_PER_DEG
        sel &= ~(dist > float(within_km if within_km is not None else np.inf))
    if boxes:
        inb = np.zeros(d.size, bool)
        for lo0, lo1, la0, la1 in boxes:
            inb |= (x >= lo0) & (x <= lo1) & (y >= la0) & (y <= la1)
        sel &= inb
    return sel, dist


def groups(x, y, idx, cell=0.5):
    """[(lon, lat, n, node indices)] of the selected nodes per cell x cell
    degree box, largest first."""
    if not idx.size:
        return []
    k = np.c_[np.floor(x[idx] / cell), np.floor(y[idx] / cell)]
    keys, inv, cnt = np.unique(k, axis=0, return_inverse=True, return_counts=True)
    inv = np.asarray(inv).ravel()
    out = []
    for r in np.argsort(cnt)[::-1]:
        m = idx[inv == r]
        out.append((float(x[m].mean()), float(y[m].mean()), int(m.size), m))
    return out


def plot(path, x, y, d, tri, idx, new_depth, zooms=4, title=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri
    path = Path(path)
    T = mtri.Triangulation(x, y, tri)
    gs = groups(x, y, idx)
    fig, ax = plt.subplots(figsize=(15, 6.5), constrained_layout=True)
    tp = ax.tripcolor(T, np.clip(d, -10, 200), cmap="Blues", vmin=-10, vmax=200,
                      shading="gouraud", rasterized=True)
    ax.scatter(x[idx], y[idx], s=2, c="red", rasterized=True,
               label=f"WW3 depth set to {new_depth:g} m ({idx.size} nodes)")
    for i, (cx, cy, n, _) in enumerate(gs[:zooms]):
        ax.annotate(str(i + 1), (cx, cy), xytext=(4, 4), textcoords="offset points",
                    fontsize=10, fontweight="bold", color="darkorange")
    fig.colorbar(tp, ax=ax, label="hgrid depth (m), clipped to -10..200", fraction=0.03)
    ax.set_aspect("equal")
    ax.legend(loc="lower left", markerscale=5)
    ax.set_title(title or "Nodes whose WW3 depth is changed (red)")
    fig.savefig(path, dpi=130)
    plt.close(fig)
    made = [path]
    for i, (cx, cy, n, _) in enumerate(gs[:zooms]):
        x0, x1, y0, y1 = cx - 1.0, cx + 1.0, cy - 0.5, cy + 0.5
        inb = (x > x0 - 0.2) & (x < x1 + 0.2) & (y > y0 - 0.2) & (y < y1 + 0.2)
        Tz = mtri.Triangulation(x, y, tri[inb[tri].all(axis=1)])
        fig, ax = plt.subplots(figsize=(12, 6.5), constrained_layout=True)
        tp = ax.tripcolor(Tz, np.clip(d, -5, 60), cmap="viridis_r", vmin=-5, vmax=60,
                          shading="flat", rasterized=True)
        ax.triplot(Tz, color="k", lw=0.15, alpha=0.6)
        w = inb[idx]
        ax.scatter(x[idx][w], y[idx][w], s=8, c="red", zorder=5,
                   label=f"WW3 depth set to {new_depth:g} m")
        fig.colorbar(tp, ax=ax, label="hgrid depth (m)", fraction=0.03)
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        ax.set_aspect("equal")
        ax.legend(loc="lower left")
        ax.set_title(f"group {i + 1}: {cx:.2f}E {cy:.2f}N, {n} nodes changed for WW3")
        z = path.with_name(f"{path.stem}_zoom{i + 1}{path.suffix}")
        fig.savefig(z, dpi=130)
        plt.close(fig)
        made.append(z)
    return made


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--hgrid", required=True, help="hgrid.ll or hgrid.gr3")
    ap.add_argument("--at-depth", type=float, required=True, help="select nodes at this depth (m)")
    ap.add_argument("--tol", type=float, default=1e-6, help="tolerance of --at-depth (m)")
    ap.add_argument("--near-depth", type=float, help="only nodes near water deeper than this (m)")
    ap.add_argument("--within-km", type=float, default=10.0, help="distance for --near-depth (km)")
    ap.add_argument("--box", type=float, nargs=4, action="append", metavar=("LON0", "LON1", "LAT0", "LAT1"),
                    help="only nodes inside this box (repeatable), longitudes as in the hgrid")
    ap.add_argument("--new-depth", type=float, required=True, help="WW3 depth of the selected nodes (m)")
    ap.add_argument("--out", required=True, help="CSV to write (node,depth)")
    ap.add_argument("--plot", help="map to write (jpg/png), whole domain + zooms")
    ap.add_argument("--zooms", type=int, default=4)
    a = ap.parse_args(argv)
    x, y, d, tri = read_hgrid(a.hgrid, elements=bool(a.plot))
    sel, dist = select(x, y, d, a.at_depth, a.tol, a.near_depth, a.within_km, a.box)
    idx = np.flatnonzero(sel)
    n_at = int((np.abs(d - a.at_depth) <= a.tol).sum())
    print(f"  {d.size} nodes; {n_at} at {a.at_depth:g} m; selected {idx.size}"
          + (f" (within {a.within_km:g} km of water deeper than {a.near_depth:g} m)"
             if a.near_depth is not None else "") + f" -> WW3 depth {a.new_depth:g} m")
    for i, (cx, cy, n, _) in enumerate(groups(x, y, idx)[:10]):
        print(f"    {i + 1:2d}. {cx:7.2f}E {cy:6.2f}N: {n} nodes")
    out = Path(a.out)
    with open(out, "w") as f:
        f.write("node,depth\n")
        f.writelines(f"{i + 1},{a.new_depth:g}\n" for i in idx)
    print(f"  Written: {out}")
    if a.plot:
        for p in plot(a.plot, x, y, d, tri, idx, a.new_depth, a.zooms,
                      f"{Path(a.hgrid).name}: {idx.size} nodes at {a.at_depth:g} m get "
                      f"{a.new_depth:g} m in WW3's mesh (red)"):
            print(f"  Written: {p}")


if __name__ == "__main__":
    main()
