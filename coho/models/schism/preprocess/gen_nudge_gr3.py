"""
models/schism/preprocess/gen_nudge_gr3.py
=========================================
Step gen_nudge_gr3 (setup phase, once per project): fix/TEM_nudge.gr3 and
fix/SAL_nudge.gr3, the T/S nudging strength [1/s] in a zone along the open
boundaries (read by SCHISM with inu_tr = 2; gen_nudge writes TEM_nu.nc /
SAL_nu.nc for the nodes where it is > 0).

Same formula as STOFS-3D-Atlantic (stofs3d_setup ops/simple_tasks.py,
gen_nudge_coef) and pyschism (hycom2schism.Nudge.gen_nudge): for every node,
d = distance to the nearest node of an open boundary, and

    nudge = clip((1 - d / rlmax) * rnu_max, 0, rnu_max),
    rnu_max = 1 / (rnu_day * 86400)

so the strength is rnu_max on the boundary and falls linearly to 0 at rlmax.
With several boundaries every node keeps the largest value (not the sum).
Settings (modelsetup.yaml):

    nudge_gr3:
      rlmax: 0.3          # zone width [degrees, or km with units: km]
      rnu_day: 0.25       # strongest relaxation time on the boundary [days]
      units: deg          # optional: deg (default) or km
      boundaries: [1]     # optional: open boundaries to use (1-based; all)
      per_boundary:       # optional: own settings per boundary (1-based)
        2: {rlmax: 0.1, rnu_day: 1.0}
        3: {rlmax: 0}     # 0 = no nudging from that boundary

units deg (as STOFS-3D-Atlantic / pyschism): d is the straight-line distance
in lon/lat degrees of hgrid.ll, so a zone is narrower in km across a
north-south boundary at high latitude, and a mesh crossing its longitude
discontinuity (e.g. the date line in -180..180) is cut there.
units km: d is the great-circle distance in km (sphere, R = 6371 km); the
nodes are placed on the sphere (x, y, z from cos/sin of lon and lat), so the
longitude convention (0..360 or -180..180) and the date line do not matter.
Missing per_boundary keys fall back to rlmax / rnu_day.
Both files get the same values. Files already in fix/ are kept.
"""

import sys
from pathlib import Path

import numpy as np

from coho.core.config import model_dir
from coho.models.schism.preprocess.replicate_fix import (
    _write_gr3, read_gr3,
)


def open_boundary_nodes(hgrid: Path) -> list:
    """0-based node indices of each open boundary of hgrid.gr3."""
    with open(hgrid) as f:
        f.readline()
        ne, np_ = (int(v) for v in f.readline().split()[:2])
        for _ in range(np_ + ne):
            f.readline()
        line = f.readline()
        if not line.strip():
            return []
        nope = int(line.split()[0])
        f.readline()
        out = []
        for _ in range(nope):
            n = int(f.readline().split()[0])
            out.append(np.array([int(f.readline().split()[0]) - 1
                                 for _ in range(n)], dtype=np.int64))
    return out


EARTH_RADIUS_KM = 6371.0


def _xyz_km(lon, lat):
    """Points on the sphere [km]; any longitude convention."""
    lo, la = np.radians(lon), np.radians(lat)
    return np.c_[EARTH_RADIUS_KM * np.cos(la) * np.cos(lo),
                 EARTH_RADIUS_KM * np.cos(la) * np.sin(lo),
                 EARTH_RADIUS_KM * np.sin(la)]


def boundary_distance(x, y, ids, units: str = "deg"):
    """Distance of every node to the nearest node of one open boundary:
    lon/lat degrees (units 'deg') or great-circle km (units 'km')."""
    from scipy.spatial import cKDTree
    if units == "km":
        pts = _xyz_km(x, y)
        chord, _ = cKDTree(pts[ids]).query(pts)
        return 2.0 * EARTH_RADIUS_KM * np.arcsin(
            np.clip(chord / (2.0 * EARTH_RADIUS_KM), 0.0, 1.0))
    d, _ = cKDTree(np.c_[x[ids], y[ids]]).query(np.c_[x, y])
    return d


def nudge_coef(x, y, bnd_nodes: list, rlmax, rnu_day, units: str = "deg"):
    """Nudging strength [1/s] at every node. rlmax / rnu_day: one value for
    all boundaries or one per entry of bnd_nodes (rlmax <= 0 skips that
    boundary). Returns (coef, nodes in each boundary's zone)."""
    n = len(bnd_nodes)
    rl = list(rlmax) if np.ndim(rlmax) else [rlmax] * n
    rd = list(rnu_day) if np.ndim(rnu_day) else [rnu_day] * n
    coef = np.zeros(len(x))
    counts = []
    for ids, r, t in zip(bnd_nodes, rl, rd):
        if r <= 0:
            counts.append(0)
            continue
        rnu_max = 1.0 / t / 86400.0
        c = np.clip((1.0 - boundary_distance(x, y, ids, units) / r) * rnu_max,
                    0.0, rnu_max)
        counts.append(int((c > 0).sum()))
        coef = np.maximum(coef, c)
    return coef, counts


def run_gen_nudge_gr3(cfg: dict):
    fix = model_dir(cfg) / "fix"
    outs = [fix / "TEM_nudge.gr3", fix / "SAL_nudge.gr3"]

    print(f"\n{'='*60}")
    print(f"  gen_nudge_gr3 for M{cfg['project_id']}")
    print(f"{'='*60}")
    if all(p.exists() for p in outs):
        print("  fix/TEM_nudge.gr3 and SAL_nudge.gr3 exist: kept.")
        return
    ncfg = cfg.get("nudge_gr3")
    if not isinstance(ncfg, dict):
        sys.exit("ERROR (gen_nudge_gr3): no nudge_gr3: block in "
                 "modelsetup.yaml (rlmax, rnu_day)")
    units = str(ncfg.get("units", "deg")).lower()
    if units not in ("deg", "km"):
        sys.exit(f"ERROR (gen_nudge_gr3): nudge_gr3 units must be deg or km, "
                 f"got {units!r}")
    for name in ("hgrid.gr3", "hgrid.ll"):
        if not (fix / name).exists():
            sys.exit(f"ERROR (gen_nudge_gr3): fix/{name} not found")

    bnds = open_boundary_nodes(fix / "hgrid.gr3")
    if not bnds:
        sys.exit("ERROR (gen_nudge_gr3): hgrid.gr3 has no open boundary")
    nb = len(bnds)
    want = ncfg.get("boundaries") or list(range(1, nb + 1))
    bad = [b for b in want if not (isinstance(b, int) and 1 <= b <= nb)]
    if bad:
        sys.exit(f"ERROR (gen_nudge_gr3): boundaries {bad} not in 1..{nb}")
    per = ncfg.get("per_boundary") or {}
    if not isinstance(per, dict):
        sys.exit("ERROR (gen_nudge_gr3): per_boundary must map boundary "
                 "numbers to {rlmax, rnu_day}")
    per = {int(k): (v or {}) for k, v in per.items()}
    extra = sorted(set(per) - set(want))
    if extra:
        sys.exit(f"ERROR (gen_nudge_gr3): per_boundary {extra} not among the "
                 f"boundaries used {want} (1..{nb})")

    rl, rd = [], []
    for b in want:
        v = per.get(b, {})
        unknown = set(v) - {"rlmax", "rnu_day"}
        if unknown:
            sys.exit(f"ERROR (gen_nudge_gr3): per_boundary {b}: unknown "
                     f"key(s) {sorted(unknown)}")
        r = float(v.get("rlmax", ncfg.get("rlmax", 0)) or 0)
        t = float(v.get("rnu_day", ncfg.get("rnu_day", 0)) or 0)
        if r > 0 and t <= 0:
            sys.exit(f"ERROR (gen_nudge_gr3): boundary {b}: rnu_day must "
                     f"be > 0")
        rl.append(r)
        rd.append(t)
    if not any(r > 0 for r in rl):
        sys.exit("ERROR (gen_nudge_gr3): no boundary has rlmax > 0 "
                 "(nudge_gr3 rlmax / per_boundary)")

    mesh = read_gr3(fix / "hgrid.ll")
    coef, counts = nudge_coef(mesh["x"], mesh["y"], [bnds[b - 1] for b in want],
                              rl, rd, units)
    unit = "km" if units == "km" else "deg"
    print(f"  {nb} open boundary(ies) in hgrid.gr3; distance in {unit}")
    for b, r, t, c in zip(want, rl, rd, counts):
        if r > 0:
            print(f"    boundary {b} ({len(bnds[b - 1])} nodes): rlmax {r:g} "
                  f"{unit}, rnu_day {t:g} (max {1 / t / 86400:.3e} 1/s), "
                  f"{c} nodes in its zone")
        else:
            print(f"    boundary {b}: rlmax 0, not nudged")
    n_on = int((coef > 0).sum())
    print(f"  {n_on} of {mesh['np']} nodes nudged (max {coef.max():.3e} 1/s)")
    if units == "deg" and not per:          # same header as before
        head = f"rlmax={rl[0]} deg, rnu_day={rd[0]}"
    else:
        head = "rlmax/rnu_day [" + unit + "/days] " + ", ".join(
            f"b{b}:{r:g}/{t:g}" for b, r, t in zip(want, rl, rd))
    for out in outs:
        if out.exists():
            print(f"  fix/{out.name} exists: kept.")
            continue
        _write_gr3(out, f"{out.name}: {head}",
                   mesh, coef, fix / "hgrid.ll")
        print(f"  Written: {out}")
