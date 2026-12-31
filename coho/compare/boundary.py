"""compare mode `boundary`: compare_runs mode boundary"""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


def _boundary_rms(root: Path, pid: str, var: str, t_start, t_end, skip_days):
    """Per node: RMS of the surface value and of the largest |value| in the
    column over the wet times in [t_start, t_end) (default: from the first
    output time + skip_days); plus the mesh and distance to the open
    boundary (km)."""
    import warnings
    import numpy as np
    import netCDF4
    import xarray as xr
    from scipy.spatial import cKDTree
    from coho.core.plot_style import read_mesh_boundaries

    stacks = [nc for r in _run_dirs(root, pid)
              for nc in pc.list_output_stacks(r / "outputs", var)]
    if not stacks:
        sys.exit(f"ERROR: no {var}_*.nc in the outputs of M{pid}")
    first2d = stacks[0].with_name(f"out2d_{pc.stack_number(stacks[0])}.nc")
    x, y, _, triang, _ = pc.load_mesh(first2d)
    hgrid = next((f for f in (_mdir(root, pid) / "fix" / n
                              for n in ("hgrid.ll", "hgrid.gr3"))
                  if f.exists()), None)
    if hgrid is None:
        sys.exit(f"ERROR: no fix/hgrid.ll or hgrid.gr3 in M{pid}")
    opn = read_mesh_boundaries(hgrid)["open"]
    if not opn:
        sys.exit(f"ERROR: {hgrid} has no open boundary")
    blon = np.concatenate([np.asarray(lo, float) for lo, _ in opn])
    blat = np.concatenate([np.asarray(la, float) for _, la in opn])
    dist = cKDTree(_unit_xyz(blon, blat)).query(_unit_xyz(x, y))[0] * 6371.0

    s2s = np.zeros(len(x))
    s2m = np.zeros(len(x))
    cnt = np.zeros(len(x))
    used, t_first = 0, None
    for nc in stacks:
        o2 = nc.with_name(f"out2d_{pc.stack_number(nc)}.nc")
        with xr.open_dataset(str(o2), drop_variables=pc.SAFE_DROP) as ds:
            times = ds["time"].values.astype("datetime64[s]")
        if t_first is None:
            t_first = times[0]
            if t_start is None:
                t_start = t_first + np.timedelta64(int(skip_days * 86400), "s")
        with netCDF4.Dataset(str(nc)) as dw, netCDF4.Dataset(str(o2)) as d2:
            vw, dry = dw.variables[var], d2.variables.get("dryFlagNode")
            for i, t in enumerate(times):
                if t < t_start or (t_end is not None and t >= t_end):
                    continue
                w = np.ma.filled(vw[i], np.nan).astype("f8")
                if w.ndim == 1:
                    w = w[:, None]
                surf = w[:, -1]
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    colmax = np.nanmax(np.abs(w), axis=1)
                ok = np.isfinite(surf) & np.isfinite(colmax)
                if dry is not None:
                    ok &= np.ma.filled(dry[i], 1) == 0
                s2s[ok] += surf[ok] ** 2
                s2m[ok] += colmax[ok] ** 2
                cnt[ok] += 1
                used += 1
    if not used:
        sys.exit(f"ERROR: M{pid}: no output time in the window")
    with np.errstate(invalid="ignore", divide="ignore"):
        rms_s = np.sqrt(s2s / cnt)
        rms_m = np.sqrt(s2m / cnt)
    rms_s[cnt == 0] = np.nan
    rms_m[cnt == 0] = np.nan
    return {"x": x, "y": y, "triang": triang, "dist": dist, "rms_s": rms_s,
            "rms_m": rms_m, "times": used, "t_start": t_start, "open": opn}


def run_boundary(a):
    import csv
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    root, out = Path(a.root), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    labels = a.labels or [f"M{p}" for p in a.runs]
    t_start = np.datetime64(a.start, "s") if a.start else None
    t_end = (np.datetime64(a.end, "s") + np.timedelta64(1, "D")
             if a.end else None)
    edges = np.arange(0.0, a.max_km + a.bin_km / 2, a.bin_km)
    mid = (edges[:-1] + edges[1:]) / 2
    res = []
    for pid, lab in zip(a.runs, labels):
        print(f"  M{pid} ({lab}): reading {a.var} ...", flush=True)
        r = _boundary_rms(root, pid, a.var, t_start, t_end, a.skip_days)
        r["label"] = lab
        res.append(r)
        print(f"    {r['times']} output times from {r['t_start']}, "
              f"{np.isfinite(r['rms_s']).sum()} wet nodes", flush=True)

    rows = [["run", "bin_km_lo", "bin_km_hi", "nodes", "surf_rms_median",
             "surf_rms_p90", "colmax_rms_median", "colmax_rms_p90"]]
    prof = []
    for r in res:
        p = {k: [] for k in ("sm", "s90", "mm", "m90")}
        for lo, hi in zip(edges[:-1], edges[1:]):
            sel = (r["dist"] >= lo) & (r["dist"] < hi) & np.isfinite(r["rms_s"])
            if sel.sum() < 5:
                vals = [np.nan] * 4
            else:
                vals = [np.median(r["rms_s"][sel]),
                        np.percentile(r["rms_s"][sel], 90),
                        np.median(r["rms_m"][sel]),
                        np.percentile(r["rms_m"][sel], 90)]
            for k, v in zip(("sm", "s90", "mm", "m90"), vals):
                p[k].append(v)
            rows.append([r["label"], f"{lo:g}", f"{hi:g}", int(sel.sum())]
                        + [f"{v:.3e}" for v in vals])
        prof.append(p)
    with open(out / "boundary_w.csv", "w", newline="") as fh:
        csv.writer(fh).writerows(rows)

    def band(r, lo, hi, key):
        sel = (r["dist"] >= lo) & (r["dist"] < hi) & np.isfinite(r[key])
        return np.median(r[key][sel]) if sel.sum() >= 5 else np.nan
    near, far = (0.0, a.near_km), (a.far_km[0], a.far_km[1])
    print(f"\n  {'run':<14}{'surface w RMS (m/s), median':>30}"
          f"{'column max |w| RMS, median':>30}")
    print(f"  {'':<14}{'<' + str(a.near_km) + ' km':>10}"
          f"{f'{far[0]:g}-{far[1]:g} km':>10}{'ratio':>10}"
          f"{'<' + str(a.near_km) + ' km':>10}"
          f"{f'{far[0]:g}-{far[1]:g} km':>10}{'ratio':>10}")
    for r in res:
        ns, fs = band(r, *near, "rms_s"), band(r, *far, "rms_s")
        nm, fm = band(r, *near, "rms_m"), band(r, *far, "rms_m")
        print(f"  {r['label']:<14}{ns:10.2e}{fs:10.2e}{ns / fs:10.1f}"
              f"{nm:10.2e}{fm:10.2e}{nm / fm:10.1f}")

    fig, ax = plt.subplots(2, 1, figsize=(10, 9), sharex=True)
    for r, p in zip(res, prof):
        for A, km, k90, ttl in ((ax[0], "sm", "s90", "surface w"),
                                (ax[1], "mm", "m90", "largest |w| in column")):
            line, = A.semilogy(mid, p[km], "-o", ms=3, label=f"{r['label']} median")
            A.semilogy(mid, p[k90], "--", color=line.get_color(),
                       label=f"{r['label']} 90th pct.")
            A.set_title(f"RMS of {ttl} over time, by distance from the "
                        f"open boundary", fontsize=10)
    for A in ax:
        A.set_xlabel("distance from the open boundary (km)")
        A.set_ylabel("RMS (m/s)")
        A.grid(alpha=0.3, which="both")
        A.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "boundary_w_profile.jpg", dpi=a.dpi)
    plt.close(fig)

    # maps of the surface RMS within max_km of the open boundary
    n = len(res)
    fig, ax = plt.subplots(1, n, figsize=(5.5 * n, 5.5), squeeze=False)
    sel_all = np.concatenate([r["rms_s"][(r["dist"] < a.max_km)
                                          & np.isfinite(r["rms_s"])]
                              for r in res])
    vmax = np.percentile(sel_all, 99) if len(sel_all) else 1.0
    for A, r in zip(ax[0], res):
        tr = r["triang"]
        near_nodes = r["dist"] < a.max_km
        keep = near_nodes[tr.triangles].all(axis=1)
        vals = np.where(np.isfinite(r["rms_s"]), r["rms_s"], 0.0)
        import matplotlib.tri as mtri
        sub = mtri.Triangulation(r["x"], r["y"], tr.triangles[keep])
        pcm = A.tripcolor(sub, vals, shading="gouraud", cmap="magma_r",
                          vmin=0, vmax=vmax)
        for lo, la in r["open"]:
            A.plot(lo, la, color="tab:blue", lw=1.2)
        A.set_title(r["label"], fontsize=11)
        A.set_aspect(1 / np.cos(np.radians(np.nanmean(r["y"]))))
        A.set_xlabel("lon")
        A.set_ylabel("lat")
    fig.colorbar(pcm, ax=ax, shrink=0.8,
                 label="RMS of surface w over time (m/s)")
    fig.savefig(out / "boundary_w_maps.jpg", dpi=a.dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"\n  wrote {out}/boundary_w_profile.jpg, boundary_w_maps.jpg, "
          f"boundary_w.csv")
