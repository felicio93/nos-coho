"""compare mode `sst`: Model surface temperature against LEO L3S satellite SST for every
day the runs and the satellite share: daily frames (satellite, each run,
each run minus satellite), the time-mean difference per run, daily skill
(bias, RMSE, r over the satellite pixels inside the mesh)."""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


def _sst_file(root: Path, pids, day):
    """LEO L3S daily SST file of the first run whose obs/sst_leo has it."""
    for pid in pids:
        f = _mdir(root, pid) / "obs" / "sst_leo" / f"leosst_{day:%Y%m%d}.nc"
        if f.exists() and f.stat().st_size > 0:
            return f
    return None


def _sst_grid(f, mesh_x):
    """(lon, lat, order) of a satellite file in the mesh's longitude
    convention, lon sorted ascending (order: column permutation)."""
    import numpy as np
    import netCDF4
    with netCDF4.Dataset(str(f)) as ds:
        lon = np.asarray(ds["lon"][:], "f8")
        lat = np.asarray(ds["lat"][:], "f8")
    lon = lon % 360 if np.nanmax(mesh_x) > 180 else (lon + 180) % 360 - 180
    order = np.argsort(lon)
    return lon[order], lat, order


def _sst_read(f, order):
    import numpy as np
    import netCDF4
    with netCDF4.Dataset(str(f)) as ds:
        sst = np.ma.filled(ds["sst"][:], np.nan).astype("f4")
    if sst.ndim == 3:
        sst = sst[0]
    sst = sst[:, order]
    if np.nanmax(np.abs(sst)) > 100:          # Kelvin
        sst = sst - 273.15
    return sst


def _surface_read(f, order):
    """The file's surface field (0 water, 1 ice, 2 land), or None."""
    import numpy as np
    import netCDF4
    with netCDF4.Dataset(str(f)) as ds:
        if "surface" not in ds.variables:
            return None
        s = np.asarray(ds["surface"][:])
    if s.ndim == 3:
        s = s[0]
    return s[:, order]


def _sst_pixel_map(x, y, lon, lat, max_km):
    """Flat satellite pixel indices inside the mesh (nearest node closer
    than max_km) and that node."""
    import numpy as np
    from scipy.spatial import cKDTree
    jx = np.flatnonzero((lon >= x.min()) & (lon <= x.max()))
    iy = np.flatnonzero((lat >= y.min()) & (lat <= y.max()))
    JX, IY = np.meshgrid(jx, iy)
    pix = (IY * len(lon) + JX).ravel()
    d, node = cKDTree(_unit_xyz(x, y)).query(
        _unit_xyz(lon[JX.ravel()], lat[IY.ravel()]), workers=-1)
    ok = d * 6371.0 <= max_km
    return pix[ok], node[ok]


def _sst_model_day(locs, match):
    """Surface temperature at the nodes for one day of one run: the mean of
    the wet values of all output times of the day, or the time nearest
    12:00 UTC (match='noon')."""
    import numpy as np
    if match == "noon":
        locs = [min(locs, key=lambda c: abs(
            (c[2] - c[2].astype("datetime64[D]")) - np.timedelta64(12, "h")))]
    tot = cnt = None
    for path, idx, _ in locs:
        v = _read(_var_path(path, "temperature"), "temperature", idx, -1)
        if v is None:
            continue
        dry = _read(path, "dryFlagNode", idx)
        if dry is not None:
            v[dry > 0.5] = np.nan
        ok = np.isfinite(v)
        if tot is None:
            tot, cnt = np.zeros(v.size), np.zeros(v.size)
        tot[ok] += v[ok]
        cnt[ok] += 1
    if tot is None:
        return None
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(cnt > 0, tot / cnt, np.nan)


def _sst_day(task, labels, a):
    """Skill (and the frame) of one day: returns (day, rows, diffs)."""
    import numpy as np
    day, locs_runs, sat_f, frame = task
    S = _W["sst"]
    sat = _sst_read(sat_f, S["order"])
    flat = sat.ravel()
    rows, diffs, models = [], [], []
    for r, locs in enumerate(locs_runs):
        pix, node = S["map"][r]
        mod = _sst_model_day(locs, a.sst_match)
        models.append(mod)
        if mod is None:
            diffs.append(None)
            rows.append({"date": str(day), "run": S["pids"][r],
                         "label": labels[r], "n": 0, "bias": np.nan,
                         "rmse": np.nan, "r": np.nan})
            continue
        dif = (mod[node] - flat[pix]).astype("f4")
        k = np.isfinite(dif)
        n = int(k.sum())
        r_ = (float(np.corrcoef(mod[node][k], flat[pix][k])[0, 1])
              if n > 2 else np.nan)
        rows.append({"date": str(day), "run": S["pids"][r], "label": labels[r],
                     "n": n,
                     "bias": float(dif[k].mean()) if n else np.nan,
                     "rmse": float(np.sqrt((dif[k] ** 2).mean())) if n else np.nan,
                     "r": r_})
        diffs.append(dif)
    if frame and not Path(frame).exists():
        _sst_frame(day, sat, models, diffs, rows, labels, a, frame,
                   surf=_surface_read(sat_f, S["order"]))
    return day, rows, diffs


def _sst_frame(day, sat, models, diffs, rows, labels, a, out_jpg, surf=None):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from coho.core.plot_style import _draw_boundaries
    S = _W["sst"]
    x0, x1, y0, y1 = S["extent"]
    n = len(models)
    pw = 5.0
    ph = float(np.clip(pw * (y1 - y0) / max(x1 - x0, 1e-6), 1.8, 7.0))
    fig, axes = plt.subplots(2, n + 1, figsize=(pw * (n + 1) + 1.0, ph * 2 + 1.0),
                             constrained_layout=True, squeeze=False)
    lon, lat = S["lon"], S["lat"]
    jx, iy = S["crop"]
    if surf is not None:              # cloud gray, ice white, land beige (as compare_sst)
        from coho.evaluation.ocean.compare_sst import draw_surface
        draw_surface(axes[0, 0], lon[jx], lat[iy], sat[np.ix_(iy, jx)], surf[np.ix_(iy, jx)],
                     S.get("cfg", {}))
    pc_sst = axes[0, 0].pcolormesh(lon[jx], lat[iy], sat[np.ix_(iy, jx)],
                                   cmap=a.cmap, vmin=a.vmin, vmax=a.vmax,
                                   shading="auto", rasterized=True)
    axes[0, 0].set_title("Satellite (LEO L3S)", fontsize=11, fontweight="bold")
    pc_dif = None
    for r in range(n):
        m = S["meshes"][r]
        ax = axes[0, r + 1]
        if models[r] is not None:
            tri = m["tri"]
            tri.set_mask(~np.isfinite(models[r])[m["tris"]].all(axis=1))
            ax.tripcolor(tri, models[r], shading="flat", cmap=a.cmap,
                         vmin=a.vmin, vmax=a.vmax, rasterized=True)
        ax.set_title(labels[r], fontsize=11, fontweight="bold")
        _draw_boundaries(ax, m["boundaries"])
        ax2 = axes[1, r + 1]
        if diffs[r] is not None:
            full = np.full(sat.size, np.nan, "f4")
            full[S["map"][r][0]] = diffs[r]
            full = full.reshape(sat.shape)[np.ix_(iy, jx)]
            pc_dif = ax2.pcolormesh(lon[jx], lat[iy], full, cmap="RdBu_r",
                                    vmin=-a.diff_lim, vmax=a.diff_lim,
                                    shading="auto", rasterized=True)
        st = rows[r]
        ax2.set_title(f"{labels[r]} - satellite: bias {st['bias']:+.2f}, "
                      f"RMSE {st['rmse']:.2f} °C", fontsize=10)
        _draw_boundaries(ax2, m["boundaries"])
    axes[1, 0].axis("off")
    for ax in list(axes[0]) + list(axes[1, 1:]):
        ax.set_facecolor("0.85")
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        ax.set_aspect("equal")
        ax.tick_params(labelsize=8)
    fig.colorbar(pc_sst, ax=list(axes[0]), location="right", shrink=0.85,
                 extend="both").set_label("SST (°C)")
    if pc_dif is not None:
        fig.colorbar(pc_dif, ax=list(axes[1, 1:]), location="right",
                     shrink=0.85, extend="both").set_label("Model - satellite (°C)")
    what = "daily mean" if a.sst_match == "daily_mean" else "nearest 12:00 UTC"
    fig.suptitle(f"Sea surface temperature - {day}  (model: {what})",
                 fontsize=12, fontweight="bold")
    fig.savefig(out_jpg, dpi=a.dpi, format="jpeg", pil_kwargs={"quality": 90})
    plt.close(fig)


def _sst_init_worker():
    _W["files"] = {}


def run_sst(a):
    """Model surface temperature against LEO L3S satellite SST for every
    day the runs and the satellite share: daily frames (satellite, each run,
    each run minus satellite), the time-mean difference per run, daily skill
    (bias, RMSE, r over the satellite pixels inside the mesh)."""
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from multiprocessing import get_context
    from coho.core.plot_style import _draw_boundaries

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    pp = _postprocess_yaml(root, pids[0])
    a.vmin = a.vmin if a.vmin is not None else float(pp.get("compare_sst_vmin", -2))
    a.vmax = a.vmax if a.vmax is not None else float(pp.get("compare_sst_vmax", 12))
    a.cmap = pp.get("compare_sst_cmap", "jet")
    a.sst_match = a.sst_match or str(pp.get("sst_match", "daily_mean")).lower()
    pad = pp.get("plot_padding_deg", [0.1, 0.1])
    pad = (float(pad), float(pad)) if isinstance(pad, (int, float)) \
        else (float(pad[0]), float(pad[1]))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    print(f"Indexing output stacks of {', '.join('M' + p for p in pids)}...")
    index = [_stack_times(root, p) for p in pids]
    days_runs = []
    for p, ix in zip(pids, index):
        if not ix:
            sys.exit(f"ERROR: no out2d_*.nc or schout_*.nc under "
                     f"{_mdir(root, p)}/R{p}")
        byday = {}
        for t, (path, i) in ix.items():
            byday.setdefault(t.astype("datetime64[D]").item(), []).append(
                (path, i, t))
        days_runs.append(byday)
    days = sorted(set.intersection(*(set(d) for d in days_runs)))
    if a.start:
        days = [d for d in days if str(d) >= a.start]
    if a.end:
        days = [d for d in days if str(d) <= a.end]
    sat_files = {d: _sst_file(root, pids, d) for d in days}
    days = [d for d in days if sat_files[d] is not None]
    if not days:
        sys.exit("ERROR: no day with output of every run and a satellite file "
                 "(obs/sst_leo/leosst_YYYYMMDD.nc)")
    print(f"  {len(days)} days with every run and satellite SST: "
          f"{days[0]} .. {days[-1]}  (model: {a.sst_match})")

    meshes = []
    for p, ix in zip(pids, index):
        first = next(iter(ix.values()))[0]
        m = _load_run_mesh(root, p, first)
        import matplotlib.tri as mtri
        m["tri"] = mtri.Triangulation(m["x"], m["y"], m["tris"])
        meshes.append(m)
    lon, lat, order = _sst_grid(sat_files[days[0]], meshes[0]["x"])
    res_km = abs(float(lat[1] - lat[0])) * 111.0
    max_km = max(3.0, 1.5 * res_km)
    maps = []
    for p, m in zip(pids, meshes):
        pix, node = _sst_pixel_map(m["x"], m["y"], lon, lat, max_km)
        maps.append((pix, node))
        print(f"  M{p}: {len(pix)} satellite pixels inside the mesh "
              f"(nearest node within {max_km:.1f} km)")
    x0 = min(float(m["x"].min()) for m in meshes) - pad[0]
    x1 = max(float(m["x"].max()) for m in meshes) + pad[0]
    y0 = min(float(m["y"].min()) for m in meshes) - pad[1]
    y1 = max(float(m["y"].max()) for m in meshes) + pad[1]
    crop = (np.flatnonzero((lon >= x0) & (lon <= x1)),
            np.flatnonzero((lat >= y0) & (lat <= y1)))
    _W["sst"] = {"pids": pids, "meshes": meshes, "map": maps, "lon": lon,
                 "lat": lat, "order": order, "extent": (x0, x1, y0, y1),
                 "crop": crop}

    a.min_days = min(a.min_days, max(1, len(days) // 3))
    fdir = out / "sst_frames"
    fdir.mkdir(exist_ok=True)
    tasks = []
    for k, d in enumerate(days):
        frame = (str(fdir / f"sst_{d:%Y%m%d}.jpg")
                 if a.frame_every_days and k % a.frame_every_days == 0 else None)
        tasks.append((d, [dr[d] for dr in days_runs], sat_files[d], frame))
    nfr = sum(1 for tk in tasks if tk[3])
    a.workers = _cap_workers(a.workers, [len(m["tris"]) for m in meshes],
                             extra_gb=len(lat) * len(lon) * 16 / 1024 ** 3)
    print(f"Comparing {len(tasks)} days ({nfr} frames) on {a.workers} worker(s)...")
    rows = []
    acc = [(np.zeros(len(mp[0])), np.zeros(len(mp[0]))) for mp in maps]
    work = partial(_sst_day, labels=labels, a=a)
    with get_context("fork").Pool(a.workers, initializer=_sst_init_worker) as pool:
        for k, (d, rr, diffs) in enumerate(
                pool.imap_unordered(work, tasks, chunksize=1), 1):
            rows.extend(rr)
            for r, dif in enumerate(diffs):
                if dif is not None:
                    ok = np.isfinite(dif)
                    acc[r][0][ok] += dif[ok]
                    acc[r][1][ok] += 1
            if k % 20 == 0 or k == len(tasks):
                print(f"  {k}/{len(tasks)} days", flush=True)

    df = pd.DataFrame(rows).sort_values(["date", "run"])
    df.to_csv(out / "sst_skill_daily.csv", index=False, float_format="%.4f")
    print(f"  Written: {out / 'sst_skill_daily.csv'}")

    # Summary: whole period (pooled over pixels) and per month
    df["month"] = df["date"].str[:7]
    w = df[df["n"] > 0].copy()
    w["se"] = w["rmse"] ** 2 * w["n"]
    w["sb"] = w["bias"] * w["n"]
    def pooled(g):
        n = g["n"].sum()
        return pd.Series({"days": len(g), "pixels": int(n),
                          "bias": g["sb"].sum() / n,
                          "rmse": float(np.sqrt(g["se"].sum() / n)),
                          "r_median": g["r"].median()})
    tot = w.groupby("label", sort=False).apply(pooled)
    mon = w.groupby(["month", "label"], sort=False).apply(pooled)
    tot.to_csv(out / "sst_skill_summary.csv", float_format="%.4f")
    mon.to_csv(out / "sst_skill_monthly.csv", float_format="%.4f")
    print("\nSST skill, whole period (model - satellite, pooled over pixels):")
    print(tot.round(3).to_string())
    print("\nPer month (bias / RMSE, °C):")
    print(mon[["bias", "rmse"]].unstack("label").round(2).to_string())

    # Daily skill timeseries
    fig, axs = plt.subplots(2, 1, figsize=(11, 6), sharex=True,
                            constrained_layout=True)
    cols = plt.get_cmap("tab10").colors
    for r, lab in enumerate(labels):
        g = df[df["label"] == lab]
        tt = pd.to_datetime(g["date"])
        axs[0].plot(tt, g["bias"], color=cols[r], lw=1.2, label=lab)
        axs[1].plot(tt, g["rmse"], color=cols[r], lw=1.2, label=lab)
    axs[0].axhline(0, color="k", lw=0.6)
    axs[0].set_ylabel("Bias (°C)")
    axs[1].set_ylabel("RMSE (°C)")
    axs[0].legend(loc="best")
    for ax in axs:
        ax.grid(alpha=0.3)
    fig.suptitle("Daily SST skill against LEO L3S satellite (pixels inside the mesh)",
                 fontweight="bold")
    fig.savefig(out / "sst_skill_timeseries.jpg", dpi=a.dpi)
    plt.close(fig)
    print(f"  Written: {out / 'sst_skill_timeseries.jpg'}")

    # Time-mean model - satellite per run
    n = len(pids)
    pw = 6.0
    ph = float(np.clip(pw * (y1 - y0) / max(x1 - x0, 1e-6), 2.0, 7.0))
    fig, axes = plt.subplots(1, n, figsize=(pw * n + 1.0, ph + 1.0),
                             constrained_layout=True, squeeze=False)
    jx, iy = crop
    pcm = None
    for r in range(n):
        s, c = acc[r]
        full = np.full(len(lat) * len(lon), np.nan)
        with np.errstate(invalid="ignore", divide="ignore"):
            full[maps[r][0]] = np.where(c >= a.min_days, s / c, np.nan)
        full = full.reshape(len(lat), len(lon))[np.ix_(iy, jx)]
        ax = axes[0, r]
        pcm = ax.pcolormesh(lon[jx], lat[iy], full, cmap="RdBu_r",
                            vmin=-a.diff_lim, vmax=a.diff_lim, shading="auto",
                            rasterized=True)
        _draw_boundaries(ax, meshes[r]["boundaries"])
        ax.set_facecolor("0.85")
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        ax.set_aspect("equal")
        st = tot.loc[labels[r]] if labels[r] in tot.index else None
        ax.set_title(f"{labels[r]}" + (f": bias {st['bias']:+.2f}, RMSE "
                                       f"{st['rmse']:.2f} °C" if st is not None else ""),
                     fontsize=11, fontweight="bold")
    fig.colorbar(pcm, ax=list(axes[0]), location="right", shrink=0.85,
                 extend="both").set_label("Mean model - satellite (°C)")
    fig.suptitle(f"Time-mean SST difference, {days[0]} .. {days[-1]} "
                 f"(pixels with >= {a.min_days} days)", fontweight="bold")
    fig.savefig(out / "sst_mean_difference.jpg", dpi=a.dpi)
    plt.close(fig)
    print(f"  Written: {out / 'sst_mean_difference.jpg'}")

    frames = sorted(fdir.glob("sst_*.jpg"))
    if frames:
        _assemble_limited(frames, out / "sst_comparison.gif", a.fps, a.max_mb)
