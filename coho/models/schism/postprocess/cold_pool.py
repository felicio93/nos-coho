"""
models/schism/postprocess/cold_pool.py
======================================
Bottom temperature on a shelf and the area colder than given thresholds
(the "cold pool" of the Bering Sea shelf, or any shelf), against bottom
temperature observations at stations (e.g. a bottom-trawl survey).
3D model output needed: new I/O temperature_*.nc stacks or old I/O schout.

  download_cold_pool_obs  (DTN)
      Downloads the CSV file(s) of cold_pool_obs_url to cold_pool_obs_dir
      (default M{ID}/obs/bottom_temperature). One row per station: time,
      longitude, latitude, bottom temperature, and optionally depth, a
      station id and a group (e.g. the survey); the column names are set in
      cold_pool_obs_columns.

  cold_pool  (SLURM: one task per run group, then the analysis)
      Stage 1, per group: the model's bottom temperature (deepest wet level)
      on the nodes inside the box (cold_pool_lon / cold_pool_lat, default
      the domain box) between cold_pool_depth_min and cold_pool_depth_max,
      every cold_pool_every_hours (snapshot) or as daily means
      (cold_pool_match). -> groups/bottom_temperature_<group>.nc
      Stage 2: merge, then in P{ID}/P{ID}_cold_pool/:
        cold_pool_area.csv / .jpg    area colder than each threshold
                                     (cold_pool_thresholds) over time, on
                                     the shelf nodes (or inside
                                     cold_pool_area_polygon)
        cold_pool_bottom_temperature.gif
                                     daily maps: discrete bands
                                     (cold_pool_levels), the main isotherm
                                     thick and black, the second dashed,
                                     water deeper than the shelf grey
        cold_pool_summer_mean.jpg    mean over cold_pool_summer_months,
                                     with the observations on top
        cold_pool_survey.csv         every observation with the model at
                                     its time and place (nearest shelf node,
                                     linear in time)
        cold_pool_survey_skill.csv   bias / RMSE / r, overall and per group,
                                     and the share of stations below each
                                     threshold (observed and model)
        cold_pool_survey_scatter.jpg, cold_pool_survey_difference.jpg
        cold_pool.done

Longitudes of the box, the polygon and the observations may be in either
convention; they are converted to the mesh's.
"""

import argparse
import sys
from datetime import date
from pathlib import Path

from coho.core.compare import skill
from coho.core.config import group_date_range, list_groups, load_config, model_dir
from coho.models.schism.postprocess import plot_common as pc

KM_PER_DEG = 111.32
DEFAULT_OBS_COLUMNS = {"time": "time", "lon": "lon", "lat": "lat",
                       "temperature": "temperature", "depth": None,
                       "station": None, "group": None}


# =============================================================================
# Paths and settings
# =============================================================================

def out_dir(cfg: dict) -> Path:
    pid = cfg["project_id"]
    return model_dir(cfg) / f"P{pid}" / f"P{pid}_cold_pool"


def obs_dir(cfg: dict) -> Path:
    d = cfg.get("cold_pool_obs_dir")
    if not d:
        return model_dir(cfg) / "obs" / "bottom_temperature"
    d = Path(str(d))
    return d if d.is_absolute() else Path(cfg["project_dir"]) / d


def window(cfg: dict) -> tuple:
    s = date.fromisoformat(str(cfg.get("cold_pool_start") or cfg["start_date"])[:10])
    e = date.fromisoformat(str(cfg.get("cold_pool_end") or cfg["end_date"])[:10])
    return s, e


def groups_in_window(cfg: dict) -> list:
    s, e = window(cfg)
    return [g for g in list_groups(cfg)
            if group_date_range(cfg, g)[0] <= e and group_date_range(cfg, g)[1] >= s]


def settings(cfg: dict) -> dict:
    lon = cfg.get("cold_pool_lon") or [cfg["lon_min"], cfg["lon_max"]]
    lat = cfg.get("cold_pool_lat") or [cfg["lat_min"], cfg["lat_max"]]
    cols = dict(DEFAULT_OBS_COLUMNS)
    cols.update(cfg.get("cold_pool_obs_columns") or {})
    st = {
        "lon": [float(v) for v in lon], "lat": sorted(float(v) for v in lat),
        "depth_min": float(cfg.get("cold_pool_depth_min", 0.0)),
        "depth_max": float(cfg.get("cold_pool_depth_max", 200.0)),
        "thresholds": [float(v) for v in cfg.get("cold_pool_thresholds", [2, 1, 0, -1])],
        "isotherm": float(cfg.get("cold_pool_isotherm", 2.0)),
        "isotherm2": cfg.get("cold_pool_isotherm2", 0.0),
        "levels": sorted(float(v) for v in cfg.get(
            "cold_pool_levels", [-2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10])),
        "cmap_cold": str(cfg.get("cold_pool_cmap_cold", "Blues_r")),
        "cmap_warm": str(cfg.get("cold_pool_cmap_warm", "YlOrRd")),
        "match": str(cfg.get("cold_pool_match", "snapshot")).lower(),
        "every_hours": int(cfg.get("cold_pool_every_hours", 24)),
        "summer_months": [int(m) for m in cfg.get("cold_pool_summer_months", [6, 7, 8])],
        "frame_every_days": int(cfg.get("cold_pool_frame_every_days", 1)),
        "isobaths": [float(v) for v in cfg.get("cold_pool_isobaths", [50, 100, 200]) or []],
        "polygon": cfg.get("cold_pool_area_polygon"),
        "obs_columns": cols,
        "obs_max_km": float(cfg.get("cold_pool_obs_max_km", 10.0)),
        "obs_max_gap_hours": float(cfg.get("cold_pool_obs_max_gap_hours", 48.0)),
        "workers": int(cfg.get("cold_pool_workers", 8)),
        "dpi": int(cfg.get("cold_pool_dpi", 150)),
        "fps": int(cfg.get("cold_pool_fps", 4)),
    }
    if st["match"] not in ("snapshot", "daily_mean"):
        raise SystemExit(f"ERROR: cold_pool_match '{st['match']}': use snapshot or daily_mean")
    if st["isotherm2"] is not None:
        st["isotherm2"] = float(st["isotherm2"])
    return st


def mesh_lon(lon, xref):
    """Longitudes in the mesh's convention (0..360 if the mesh has x > 180)."""
    import numpy as np
    lon = np.asarray(lon, dtype=float)
    if float(np.nanmax(xref)) > 180.0:
        return lon % 360.0
    return ((lon + 180.0) % 360.0) - 180.0


def box_mask(st, x, y):
    import numpy as np
    lo, hi = (float(v) for v in mesh_lon(st["lon"], x))
    inlon = (x >= lo) & (x <= hi) if lo <= hi else (x >= lo) | (x <= hi)
    return inlon & (y >= st["lat"][0]) & (y <= st["lat"][1])


def extent(st, x):
    lo, hi = (float(v) for v in mesh_lon(st["lon"], x))
    return [lo, hi, st["lat"][0], st["lat"][1]]


def shelf_nodes(st, x, y, depth):
    """Sorted indices of the nodes inside the box and the depth range."""
    import numpy as np
    sel = box_mask(st, x, y) & (depth >= st["depth_min"]) & (depth <= st["depth_max"])
    return np.flatnonzero(sel)


def _mesh_file(outputs: Path):
    stacks = pc.list_output_stacks(outputs, "out2d") or pc.list_oldio_stacks(outputs)
    return stacks[0] if stacks else None


def _any_mesh_file(cfg):
    pid = cfg["project_id"]
    for g in groups_in_window(cfg) or list_groups(cfg):
        f = _mesh_file(model_dir(cfg) / f"R{pid}" / f"R{pid}_{g}" / "outputs")
        if f is not None:
            return f
    return None


# =============================================================================
# download_cold_pool_obs
# =============================================================================

def run_download_cold_pool_obs(cfg: dict) -> bool:
    import urllib.request
    urls = cfg.get("cold_pool_obs_url")
    if not urls:
        print("  download_cold_pool_obs: cold_pool_obs_url not set, nothing to download.")
        return False
    urls = [urls] if isinstance(urls, str) else list(urls)
    d = obs_dir(cfg)
    d.mkdir(parents=True, exist_ok=True)
    ok = True
    for url in urls:
        f = d / url.rstrip("/").split("/")[-1].split("?")[0]
        if f.exists() and f.stat().st_size > 0:
            print(f"  {f.name}: already downloaded ({f.stat().st_size:,} bytes), skipping.")
            continue
        print(f"  Downloading {url}\n    -> {f}")
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "coho"})
            with urllib.request.urlopen(req, timeout=300) as r:
                data = r.read()
            tmp = f.with_suffix(f.suffix + ".part")
            tmp.write_bytes(data)
            tmp.replace(f)
            print(f"    {len(data):,} bytes")
        except Exception as exc:                       # network, server
            print(f"  ERROR: download of {url} failed: {exc}")
            ok = False
    return ok


def obs_files(cfg: dict) -> list:
    name = cfg.get("cold_pool_obs_file")
    d = obs_dir(cfg)
    if name:
        f = Path(str(name))
        f = f if f.is_absolute() else d / f
        return [f] if f.exists() else []
    return sorted(p for p in d.glob("*.csv") if p.stat().st_size > 0) if d.is_dir() else []


def read_obs(cfg: dict, st: dict, xref):
    """Observations in the window and box: DataFrame with time, lon (mesh
    convention), lat, temperature, depth, station, group; None if none."""
    import numpy as np
    import pandas as pd
    files = obs_files(cfg)
    if not files:
        return None
    c = st["obs_columns"]
    frames = []
    for f in files:
        df = pd.read_csv(f)
        miss = [c[k] for k in ("time", "lon", "lat", "temperature") if c[k] not in df]
        if miss:
            print(f"  {f.name}: columns {miss} not found (cold_pool_obs_columns); skipped. "
                  f"Columns: {list(df.columns)}")
            continue
        out = pd.DataFrame({
            "time": pd.to_datetime(df[c["time"]], errors="coerce"),
            "lon": pd.to_numeric(df[c["lon"]], errors="coerce"),
            "lat": pd.to_numeric(df[c["lat"]], errors="coerce"),
            "temperature": pd.to_numeric(df[c["temperature"]], errors="coerce")})
        out["depth"] = (pd.to_numeric(df[c["depth"]], errors="coerce")
                        if c.get("depth") and c["depth"] in df else np.nan)
        out["station"] = (df[c["station"]].astype(str)
                          if c.get("station") and c["station"] in df else "")
        out["group"] = (df[c["group"]].astype(str)
                        if c.get("group") and c["group"] in df else "all")
        frames.append(out)
    if not frames:
        return None
    df = pd.concat(frames, ignore_index=True).dropna(subset=["time", "lon", "lat", "temperature"])
    df["lon"] = mesh_lon(df["lon"].values, xref)
    s, e = window(cfg)
    df = df[(df["time"] >= pd.Timestamp(s)) & (df["time"] < pd.Timestamp(e) + pd.Timedelta(days=1))]
    df = df[box_mask(st, df["lon"].values, df["lat"].values)]
    return df.sort_values("time").reset_index(drop=True) if len(df) else None


# =============================================================================
# Stage 1: bottom temperature of one group
# =============================================================================

def _blocks(idx, gap=20000):
    import numpy as np
    return np.split(idx, np.flatnonzero(np.diff(idx) > gap) + 1)


def _bottom(da_t, idx, blocks, node_dim):
    """Deepest wet level of a (node, level) slice at the nodes idx."""
    import numpy as np
    parts = []
    for b in blocks:
        arr = np.asarray(da_t.isel({node_dim: slice(int(b[0]), int(b[-1]) + 1)}).values)
        parts.append(arr[b - b[0]])
    a = np.concatenate(parts, axis=0).astype("f8")
    if a.ndim == 1:
        return a
    nlev = a.shape[1]
    valid = np.isfinite(a) & (a > -9990.0) & (a < 1.0e30)
    first = np.where(valid, np.arange(nlev)[None, :], nlev).min(axis=1)
    out = np.full(a.shape[0], np.nan)
    ok = first < nlev
    out[ok] = a[np.flatnonzero(ok), first[ok]]
    return out


def extract_group(cfg: dict, gid: str):
    import numpy as np
    import xarray as xr
    st = settings(cfg)
    pid = cfg["project_id"]
    outputs = model_dir(cfg) / f"R{pid}" / f"R{pid}_{gid}" / "outputs"
    gdir = out_dir(cfg) / "groups"
    gdir.mkdir(parents=True, exist_ok=True)
    target = gdir / f"bottom_temperature_{gid}.nc"
    fmt = pc.detect_output_format(outputs)
    if fmt == "none":
        print(f"  {gid}: no model output in {outputs}")
        (gdir / f"bottom_temperature_{gid}.empty").touch()
        return
    x, y, depth, _, _ = pc.load_mesh(_mesh_file(outputs))
    idx = shelf_nodes(st, x, y, depth)
    if not idx.size:
        raise SystemExit("ERROR: no mesh node in the cold_pool box and depth range")
    blocks = _blocks(idx)
    files = (pc.list_output_stacks(outputs, "temperature") if fmt == "new"
             else pc.list_oldio_stacks(outputs))
    var = "temperature" if fmt == "new" else "temp"
    g0, g1 = group_date_range(cfg, gid)
    s, e = window(cfg)
    t0 = np.datetime64(max(g0, s).isoformat())
    t1 = np.datetime64(min(g1, e).isoformat()) + np.timedelta64(1, "D")
    print(f"  {gid}: {len(files)} {fmt} I/O file(s), {idx.size:,} shelf nodes, "
          f"{st['match']}" + (f" every {st['every_hours']} h" if st["match"] == "snapshot" else ""))
    values = {}          # time (snapshot) or day (daily mean) -> list of arrays
    for nc in files:
        drop = pc.safe_drop([var]) if fmt == "new" else ["zcor"]
        with xr.open_dataset(str(nc), drop_variables=drop) as ds:
            if var not in ds:
                continue
            da = ds[var]
            node_dim = next(d for d in da.dims if "node" in d.lower())
            times = ds["time"].values
            for i, t in enumerate(times):
                if not (t0 <= t < t1):
                    continue
                if st["match"] == "snapshot":
                    hours = (t - t.astype("datetime64[D]")) / np.timedelta64(1, "h")
                    if st["every_hours"] > 0 and round(float(hours)) % st["every_hours"]:
                        continue
                    key = t.astype("datetime64[s]")
                    if key in values:
                        continue
                else:
                    key = t.astype("datetime64[D]")
                values.setdefault(key, []).append(
                    _bottom(da.isel(time=i), idx, blocks, node_dim))
        print(f"    {nc.name}: {len(values)} time(s) so far")
        sys.stdout.flush()
    if not values:
        print(f"  {gid}: no model time in the window")
        (gdir / f"bottom_temperature_{gid}.empty").touch()
        return
    keys = sorted(values)
    if st["match"] == "daily_mean":
        data = np.stack([np.nanmean(np.stack(values[k]), axis=0) for k in keys])
        tt = np.array([k.astype("datetime64[s]") + np.timedelta64(12, "h") for k in keys])
    else:
        data = np.stack([values[k][0] for k in keys])
        tt = np.array(keys)
    ds = xr.Dataset({"bottom_temperature": (("time", "node"), data.astype("f4"))},
                    coords={"time": tt.astype("datetime64[ns]"), "node": idx.astype("i8")})
    ds["bottom_temperature"].attrs = {"units": "degC", "long_name": "bottom temperature "
                                      "(deepest wet level)", "match": st["match"]}
    tmp = target.with_suffix(".nc.part")
    ds.to_netcdf(tmp)
    tmp.replace(target)
    print(f"  {gid}: {len(tt)} time(s) -> {target}")


# =============================================================================
# Stage 2: analysis
# =============================================================================

def _merged(cfg):
    import numpy as np
    import xarray as xr
    gdir = out_dir(cfg) / "groups"
    files = [gdir / f"bottom_temperature_{g}.nc" for g in groups_in_window(cfg)]
    files = [f for f in files if f.exists()]
    if not files:
        return None, None, None
    idx, tts, vals = None, [], []
    for f in files:
        with xr.open_dataset(f) as ds:
            n = ds["node"].values
            if idx is None:
                idx = n
            elif n.shape != idx.shape or (n != idx).any():
                raise SystemExit(f"ERROR: {f.name} has other nodes than the first group "
                                 f"(settings changed?): delete groups/ and redo")
            tts.append(ds["time"].values)
            vals.append(ds["bottom_temperature"].values.astype("f8"))
    tt = np.concatenate(tts)
    data = np.concatenate(vals, axis=0)
    tt, first = np.unique(tt, return_index=True)
    return idx, tt, data[first]


def _node_area_km2(x, y, tris):
    """Area per node (km2): a third of each adjacent triangle."""
    import numpy as np
    xa, ya = x[tris], y[tris]
    dx = xa[:, 1:] - xa[:, :1]
    dx = (dx + 180.0) % 360.0 - 180.0
    dy = ya[:, 1:] - ya[:, :1]
    a = 0.5 * np.abs(dx[:, 0] * dy[:, 1] - dx[:, 1] * dy[:, 0])
    a *= KM_PER_DEG ** 2 * np.cos(np.radians(ya.mean(axis=1)))
    out = np.zeros(x.size)
    for k in range(3):
        np.add.at(out, tris[:, k], a / 3.0)
    return out


def _cmap_norm(st):
    import numpy as np
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap
    lev, iso = st["levels"], st["isotherm"]
    nb = len(lev) - 1
    ncold = sum(1 for i in range(nb) if lev[i + 1] <= iso)
    cold, warm = plt.get_cmap(st["cmap_cold"]), plt.get_cmap(st["cmap_warm"])
    colors = list(cold(np.linspace(0.05, 0.85, ncold))) if ncold else []
    colors += list(warm(np.linspace(0.15, 0.95, nb - ncold))) if nb - ncold else []
    cmap = ListedColormap(colors)
    cmap.set_under(cold(0.0))
    cmap.set_over(warm(1.0))
    cmap.set_bad("0.95")
    return cmap, BoundaryNorm(lev, cmap.N)


def _sub_triangulation(x, y, tris, nodes):
    """Triangulation of the triangles whose three nodes are in `nodes`,
    numbered as positions in `nodes`."""
    import numpy as np
    import matplotlib.tri as mtri
    pos = np.full(x.size, -1, dtype=np.int64)
    pos[nodes] = np.arange(nodes.size)
    keep = (pos[tris] >= 0).all(axis=1)
    return mtri.Triangulation(x[nodes], y[nodes], pos[tris[keep]])


_G = {}


def _frame_overlay(vals, survey=None, text=None):
    """overlay(ax) of a map: deep water grey, isobaths, isotherms, text, points."""
    import numpy as np
    import matplotlib.tri as mtri

    def draw(ax):
        g = _G
        ax.tripcolor(g["box_tri"], facecolors=np.zeros(g["box_tri"].triangles.shape[0]),
                     cmap=g["grey"], vmin=0, vmax=1, zorder=0.5, rasterized=True)
        if g["isobaths"]:
            try:
                ax.tricontour(g["box_tri"], g["box_depth"], levels=g["isobaths"],
                              colors="k", linewidths=0.4, alpha=0.6, zorder=4)
            except Exception:
                pass
        bad = ~np.isfinite(vals)[g["sub_tri"].triangles].all(axis=1)
        tri = mtri.Triangulation(g["sub_tri"].x, g["sub_tri"].y, g["sub_tri"].triangles,
                                 mask=bad)
        v = np.where(np.isfinite(vals), vals, 0.0)
        for lev, lw, ls in ((g["iso"], 2.0, "-"), (g["iso2"], 1.0, "--")):
            if lev is None:
                continue
            try:
                ax.tricontour(tri, v, levels=[lev], colors="k", linewidths=lw,
                              linestyles=ls, zorder=5)
            except Exception:
                pass
        if survey is not None and len(survey):
            ax.scatter(survey["lon"], survey["lat"], c=survey["temperature"],
                       cmap=g["cmap"], norm=g["norm"], s=16, edgecolors="k",
                       linewidths=0.4, zorder=6)
        if text:
            ax.text(0.02, 0.03, text, transform=ax.transAxes, fontsize=8, zorder=7,
                    bbox=dict(fc="white", ec="0.5", alpha=0.9))
    return draw


def _legend_text(iso, iso2):
    s = f"thick line: {iso:g} °C"
    return s + (f", dashed: {iso2:g} °C" if iso2 is not None else "")


def _render(vals, title, out_path, survey=None, text=None):
    from coho.core.plot_style import make_frame_tripcolor
    g = _G
    return make_frame_tripcolor(
        g["sub_tri"], vals, title=title, out_path=Path(out_path),
        cbar_label="Bottom temperature (°C)", cmap=g["cmap"], norm=g["norm"],
        cbar_ticks=g["levels"], dpi=g["dpi"], boundaries=g["boundaries"],
        extent=g["extent"], overlay=_frame_overlay(vals, survey, text))


def _frame_task(task):
    import numpy as np
    i, out_path = task
    g = _G
    t = g["tt"][i]
    vals = g["data"][i]
    a = g["area_iso"][i]
    text = f"area < {g['iso']:g} °C: {a:,.0f} km²\n{_legend_text(g['iso'], g['iso2'])}"
    _render(vals, f"Bottom temperature — {np.datetime_as_string(t, unit='D')}",
            out_path, text=text)
    return out_path


def _plot_area(df, st, out_jpg, label):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(10, 4.5), constrained_layout=True)
    colors = plt.get_cmap("viridis")(
        [i / max(len(st["thresholds"]) - 1, 1) for i in range(len(st["thresholds"]))])
    for thr, col in zip(sorted(st["thresholds"], reverse=True), colors):
        ax.plot(df["time"], df[f"area_lt_{thr:g}"] / 1e3, "-", color=col,
                label=f"< {thr:g} °C")
    import matplotlib.dates as mdates
    loc = mdates.AutoDateLocator()
    ax.xaxis.set_major_locator(loc)
    ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))
    ax.set_ylabel("area (10³ km²)")
    ax.set_title(f"{label}: area of bottom water colder than each threshold "
                 f"(shelf {st['depth_min']:g}-{st['depth_max']:g} m)", fontweight="bold")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9)
    fig.savefig(out_jpg, dpi=st["dpi"])
    plt.close(fig)


def _collocate(obs, x_sub, y_sub, depth_sub, tt, data, st):
    """Model bottom temperature at every observation: nearest shelf node
    (within cold_pool_obs_max_km), linear in time between the model times
    around it (no more than cold_pool_obs_max_gap_hours apart)."""
    import numpy as np
    from scipy.spatial import cKDTree
    lat0 = np.radians(np.mean(st["lat"]))
    tree = cKDTree(np.c_[x_sub * np.cos(lat0), y_sub])
    dist, k = tree.query(np.c_[obs["lon"].values * np.cos(lat0), obs["lat"].values])
    dist_km = dist * KM_PER_DEG
    to = obs["time"].values.astype("datetime64[ns]")
    tt = tt.astype("datetime64[ns]")
    j = np.searchsorted(tt, to)
    mod = np.full(len(obs), np.nan)
    for n in range(len(obs)):
        if dist_km[n] > st["obs_max_km"]:
            continue
        jj = j[n]
        if jj < len(tt) and tt[jj] == to[n]:
            mod[n] = data[jj, k[n]]
            continue
        if jj == 0 or jj >= len(tt):
            continue
        gap = (tt[jj] - tt[jj - 1]) / np.timedelta64(1, "h")
        if gap > st["obs_max_gap_hours"]:
            continue
        w = (to[n] - tt[jj - 1]) / (tt[jj] - tt[jj - 1])
        mod[n] = (1 - w) * data[jj - 1, k[n]] + w * data[jj, k[n]]
    out = obs.copy()
    out["model_temperature"] = mod
    out["model_depth"] = depth_sub[k]
    out["distance_km"] = dist_km
    out["difference"] = out["model_temperature"] - out["temperature"]
    return out


def _survey_plots(col, st, odir, label):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ok = col[np.isfinite(col["model_temperature"])]
    lo = float(np.floor(min(ok["temperature"].min(), ok["model_temperature"].min())))
    hi = float(np.ceil(max(ok["temperature"].max(), ok["model_temperature"].max())))
    fig, ax = plt.subplots(figsize=(5.8, 5.4), constrained_layout=True)
    groups = sorted(ok["group"].unique())
    for i, grp in enumerate(groups):
        d = ok[ok["group"] == grp]
        ax.scatter(d["temperature"], d["model_temperature"], s=12, alpha=0.7,
                   color=plt.get_cmap("tab10")(i % 10),
                   label=grp if len(groups) > 1 else None)
    ax.plot([lo, hi], [lo, hi], "k--", lw=1)
    for v in (st["isotherm"],):
        ax.axvline(v, color="0.5", lw=0.6)
        ax.axhline(v, color="0.5", lw=0.6)
    s = skill(ok["temperature"].values, ok["model_temperature"].values)
    ax.text(0.03, 0.97, f"n {s['n']}\nbias {s['bias']:+.2f} °C\nRMSE {s['rmse']:.2f} °C\n"
            f"r {s['r']:.2f}", transform=ax.transAxes, va="top", fontsize=9,
            bbox=dict(fc="white", ec="0.5", alpha=0.9))
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel("observed bottom temperature (°C)")
    ax.set_ylabel(f"{label} bottom temperature (°C)")
    if len(groups) > 1:
        ax.legend(fontsize=8, title="group", title_fontsize=8, loc="lower right")
    ax.grid(alpha=0.3)
    fig.savefig(odir / "cold_pool_survey_scatter.jpg", dpi=st["dpi"])
    plt.close(fig)

    g = _G
    from coho.core.plot_style import _draw_boundaries
    lim = max(1.0, float(np.nanpercentile(np.abs(ok["difference"]), 95)))
    from matplotlib.colors import ListedColormap
    ext = g["extent"]
    ratio = (ext[3] - ext[2]) / max(ext[1] - ext[0], 1e-6)
    fig, ax = plt.subplots(figsize=(10, float(np.clip(8.5 * ratio, 3.0, 9.0)) + 0.6),
                           constrained_layout=True)
    _frame_overlay(np.full(g["sub_tri"].x.size, np.nan))(ax)
    ax.tripcolor(g["sub_tri"], facecolors=np.zeros(g["sub_tri"].triangles.shape[0]),
                 cmap=ListedColormap(["white"]), vmin=0, vmax=1, zorder=0.6,
                 rasterized=True)
    _draw_boundaries(ax, g["boundaries"])
    sc = ax.scatter(ok["lon"], ok["lat"], c=ok["difference"], cmap="RdBu_r",
                    vmin=-lim, vmax=lim, s=22, edgecolors="k", linewidths=0.3, zorder=6)
    fig.colorbar(sc, ax=ax, shrink=0.85).set_label("model - observed (°C)", fontsize=9)
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3])
    ax.set_aspect("equal")
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title(f"{label}: bottom temperature, model - observed (n {len(ok)}, "
                 f"bias {s['bias']:+.2f} °C)", fontweight="bold")
    fig.savefig(odir / "cold_pool_survey_difference.jpg", dpi=st["dpi"])
    plt.close(fig)


def _survey_skill(col, st, label):
    import numpy as np
    import pandas as pd
    rows = []
    ok = col[np.isfinite(col["model_temperature"])]
    for grp in ["all"] + sorted(g for g in ok["group"].unique() if g != "all"):
        d = ok if grp == "all" else ok[ok["group"] == grp]
        row = {"label": label, "group": grp,
               "start": str(d["time"].min())[:10] if len(d) else "",
               "end": str(d["time"].max())[:10] if len(d) else "",
               **skill(d["temperature"].values, d["model_temperature"].values)}
        for thr in st["thresholds"]:
            row[f"obs_share_lt_{thr:g}"] = float((d["temperature"] < thr).mean()) if len(d) else np.nan
            row[f"model_share_lt_{thr:g}"] = (float((d["model_temperature"] < thr).mean())
                                              if len(d) else np.nan)
        rows.append(row)
    return pd.DataFrame(rows)


def analyze(cfg: dict):
    import multiprocessing as mp
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib.colors import ListedColormap
    from matplotlib.path import Path as MPath
    from coho.core.plot_style import read_mesh_boundaries

    st = settings(cfg)
    pid = cfg["project_id"]
    label = str(cfg.get("cold_pool_label") or f"M{pid}")
    odir = out_dir(cfg)
    odir.mkdir(parents=True, exist_ok=True)
    idx, tt, data = _merged(cfg)
    if idx is None:
        raise SystemExit("ERROR: no groups/bottom_temperature_*.nc: run the group stage first")
    mf = _any_mesh_file(cfg)
    x, y, depth, triang, _ = pc.load_mesh(mf)
    tris = triang.triangles
    print(f"  {len(tt)} time(s) {str(tt[0])[:10]} -> {str(tt[-1])[:10]}, {idx.size:,} shelf nodes")

    # Areas, optionally inside a polygon
    area = _node_area_km2(x, y, tris)[idx]
    inarea = np.ones(idx.size, dtype=bool)
    if st["polygon"]:
        poly = np.asarray(st["polygon"], dtype=float)
        poly[:, 0] = mesh_lon(poly[:, 0], x)
        inarea = MPath(poly).contains_points(np.c_[x[idx], y[idx]])
        print(f"  cold_pool_area_polygon: {inarea.sum():,} of {idx.size:,} shelf nodes inside")
    wet = np.isfinite(data)
    rows = {"time": pd.to_datetime(tt),
            "area_km2": (np.where(wet, 1.0, 0.0) * (area * inarea)).sum(axis=1)}
    for thr in st["thresholds"]:
        rows[f"area_lt_{thr:g}"] = (np.where(wet & (data < thr), 1.0, 0.0)
                                    * (area * inarea)).sum(axis=1)
    adf = pd.DataFrame(rows)
    adf.to_csv(odir / "cold_pool_area.csv", index=False, float_format="%.1f")
    _plot_area(adf, st, odir / "cold_pool_area.jpg", label)
    thr0 = st["thresholds"][0]
    key0 = f"area_lt_{thr0:g}"
    big = adf.loc[adf[key0].idxmax()]
    print(f"  largest area < {thr0:g} °C: {big[key0]:,.0f} km² on "
          f"{str(big['time'])[:10]} -> cold_pool_area.csv / .jpg")

    # Shared plotting state (forked into the frame workers)
    boundaries = None
    mdir = model_dir(cfg)
    for hp in (mdir / "fix" / "hgrid.ll", mdir / "fix" / "hgrid.gr3"):
        if hp.exists():
            try:
                boundaries = read_mesh_boundaries(hp)
            except Exception:
                boundaries = None
            break
    box_nodes = np.flatnonzero(box_mask(st, x, y))
    cmap, norm = _cmap_norm(st)
    thr_iso = st["isotherm"]
    area_iso = (np.where(wet & (data < thr_iso), 1.0, 0.0) * (area * inarea)).sum(axis=1)
    _G.update(tt=tt, data=data, sub_tri=_sub_triangulation(x, y, tris, idx),
              box_tri=_sub_triangulation(x, y, tris, box_nodes), box_depth=depth[box_nodes],
              isobaths=st["isobaths"], iso=thr_iso, iso2=st["isotherm2"], cmap=cmap,
              norm=norm, levels=st["levels"], grey=ListedColormap(["0.85"]),
              boundaries=boundaries, extent=extent(st, x), dpi=st["dpi"], area_iso=area_iso)

    # Observations
    obs = read_obs(cfg, st, x)
    if obs is not None:
        col = _collocate(obs, x[idx], y[idx], depth[idx], tt, data, st)
        col.to_csv(odir / "cold_pool_survey.csv", index=False, float_format="%.4f")
        n_ok = int(np.isfinite(col["model_temperature"]).sum())
        print(f"  observations: {len(col)} in the window and box, {n_ok} with a model value "
              f"-> cold_pool_survey.csv")
        if n_ok:
            sk = _survey_skill(col, st, label)
            sk.to_csv(odir / "cold_pool_survey_skill.csv", index=False, float_format="%.4f")
            print(sk.round(3).to_string(index=False))
            _survey_plots(col, st, odir, label)
    else:
        col = None
        print(f"  no bottom temperature observations in {obs_dir(cfg)} "
              f"(download_cold_pool_obs / cold_pool_obs_file): model only")

    # Summer mean, with the observations of those months on top
    months = pd.to_datetime(tt).month
    sel = np.isin(months, st["summer_months"])
    if sel.any():
        mean = np.nanmean(data[sel], axis=0)
        pts = None
        if col is not None:
            pts = col[col["time"].dt.month.isin(st["summer_months"])]
        names = "-".join(pd.Timestamp(2000, m, 1).strftime("%b") for m in
                         (st["summer_months"][0], st["summer_months"][-1]))
        a = float(((np.isfinite(mean) & (mean < thr_iso)) * area * inarea).sum())
        text = (f"mean area < {thr_iso:g} °C: {a:,.0f} km²\n{_legend_text(thr_iso, st['isotherm2'])}"
                + ("\ndots: observations" if pts is not None and len(pts) else ""))
        _render(mean, f"{label}: bottom temperature, mean {names} "
                f"({int(sel.sum())} times)", odir / "cold_pool_summer_mean.jpg",
                survey=pts, text=text)
        print("  cold_pool_summer_mean.jpg")

    # Frames and GIF
    fdir = odir / "frames"
    fdir.mkdir(exist_ok=True)
    days = pd.to_datetime(tt).normalize()
    every = max(1, st["frame_every_days"])
    tasks, last = [], None
    for i, d in enumerate(days):
        if last is not None and (d - last).days < every:
            continue
        last = d
        tasks.append((i, str(fdir / f"bottom_temperature_{d:%Y%m%d}.jpg")))
    workers = max(1, min(st["workers"], len(tasks)))
    print(f"  {len(tasks)} frame(s) with {workers} worker(s) ...")
    sys.stdout.flush()
    with mp.get_context("fork").Pool(workers) as pool:
        frames = list(pool.imap(_frame_task, tasks, chunksize=4))
    pc.assemble_gif(frames, odir / "cold_pool_bottom_temperature.gif", fps=st["fps"],
                    keep_frames=bool(cfg.get("keep_frames", True)))
    (odir / "cold_pool.done").touch()
    print(f"  cold_pool complete: {odir}")


def main():
    ap = argparse.ArgumentParser(description="Bottom temperature and cold pool area")
    ap.add_argument("--config", required=True)
    sub = ap.add_subparsers(dest="stage", required=True)
    sub.add_parser("download")
    g = sub.add_parser("group")
    g.add_argument("--group", required=True)
    sub.add_parser("analyze")
    a = ap.parse_args()
    cfg = load_config(Path(a.config))
    if a.stage == "download":
        sys.exit(0 if run_download_cold_pool_obs(cfg) else 1)
    elif a.stage == "group":
        extract_group(cfg, a.group)
    else:
        analyze(cfg)


if __name__ == "__main__":
    main()
