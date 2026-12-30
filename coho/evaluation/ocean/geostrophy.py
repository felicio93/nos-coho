"""
coho/evaluation/ocean/geostrophy.py
===================================
Surface geostrophic currents of the model against satellite altimetry
(Copernicus Marine / DUACS gridded absolute dynamic topography, ADT).

  download_adt  (DTN; Copernicus Marine account: run `copernicusmarine
  login` once)
      Daily ADT (and the product's ugos / vgos, sla, flag_ice) of
      geostrophy_dataset over the domain box (either longitude convention;
      a box across the dateline is fetched in two parts and joined) ->
      <geostrophy_obs_dir>/adt_<YYYYMM>.nc

  compare_geostrophy  (SLURM)
      Stage 1, one task per run group: for every day, the mean model water
      level of the day at every node with
        - the tide removed (tidal_constants.nc of tidal_analysis, when
          present: geostrophy_detide auto / tidal_constants / none), and
        - the inverse barometer added ((P - mean P) / (rho g), from the
          model's air pressure; geostrophy_ib), as altimetry has the
          dynamic atmospheric correction removed,
      averaged into the altimetry grid cells (nearest node for cells
      without one), optionally smoothed (geostrophy_smooth_km) towards the
      effective resolution of the gridded product
        -> groups/model_adt_<group>.nc
      Stage 2, one job: the geostrophic current of model and altimetry ADT
      with the same centred differences on the same grid (u = -g/f dh/dy,
      v = g/f dh/dx), each day's domain-mean ADT removed (datum), cells left
      out where altimetry flags ice, within geostrophy_coast_km of the
      coast, or within geostrophy_min_lat of the equator. In
      P{ID}/P{ID}_geostrophy/:
        geostrophy_mean.jpg        mean current (common days per cell),
                                   altimetry and model side by side;
                                   geostrophy_mean_difference.jpg: model - altimetry
        geostrophy_eke.jpg         eddy kinetic energy side by side;
                                   geostrophy_eke_ratio.jpg: log10 model / altimetry
        geostrophy_season_<S>.jpg  seasonal means side by side, one per season
        geostrophy_skill_maps.jpg  vector correlation and veering per cell over
                                   time; geostrophy_skill_rmsd.jpg: RMS difference
        geostrophy_daily.csv/.jpg  per day: spatial vector correlation, RMS
                                   vector difference, ADT anomaly correlation
        geostrophy_summary.csv     per depth band (geostrophy_depth_bands)
        geostrophy_sections.csv/.jpg  current across each geostrophy_sections
                                   line (+ to the left of A -> B), daily
        geostrophy_daily.gif       altimetry and model side by side
        geostrophy.done
"""

import argparse
import sys
from datetime import date, timedelta
from pathlib import Path

import numpy as np

from coho.core.config import group_date_range, list_groups, load_config, model_dir
from coho.core.geo import KM_PER_DEG, boxes_180, domain_lon, to_convention
from coho.evaluation import plot_common as pc

G0 = 9.81
OMEGA = 7.2921e-5
R_EARTH = 6371000.0
DEFAULT_DATASET = "cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D"


# =============================================================================
# Paths and settings
# =============================================================================

def out_dir(cfg) -> Path:
    pid = cfg["project_id"]
    return model_dir(cfg) / f"P{pid}" / f"P{pid}_geostrophy"


def obs_dir(cfg) -> Path:
    d = cfg.get("geostrophy_obs_dir")
    if not d:
        return model_dir(cfg) / "obs" / "adt"
    d = Path(str(d))
    return d if d.is_absolute() else Path(cfg["project_dir"]) / d


def window(cfg):
    s = date.fromisoformat(str(cfg.get("geostrophy_start") or cfg["start_date"])[:10])
    e = date.fromisoformat(str(cfg.get("geostrophy_end") or cfg["end_date"])[:10])
    return s, e


def groups_in_window(cfg):
    s, e = window(cfg)
    return [g for g in list_groups(cfg)
            if group_date_range(cfg, g)[0] <= e and group_date_range(cfg, g)[1] >= s]


def settings(cfg) -> dict:
    return {
        "dataset": str(cfg.get("geostrophy_dataset") or DEFAULT_DATASET),
        "detide": str(cfg.get("geostrophy_detide", "auto")).lower(),
        "ib": bool(cfg.get("geostrophy_ib", True)),
        "rho": float(cfg.get("geostrophy_rho", 1025.0)),
        "smooth_km": float(cfg.get("geostrophy_smooth_km", 0.0) or 0.0),
        "min_nodes": int(cfg.get("geostrophy_min_nodes", 4)),
        "coast_km": float(cfg.get("geostrophy_coast_km", 25.0)),
        "min_lat": float(cfg.get("geostrophy_min_lat", 5.0)),
        "min_days": int(cfg.get("geostrophy_min_days", 30)),
        "depth_bands": [float(v) for v in cfg.get("geostrophy_depth_bands", [0, 200, 1000, 12000])],
        "sections": cfg.get("geostrophy_sections") or [],
        "frame_every_days": int(cfg.get("geostrophy_frame_every_days", 2)),
        "vector_step": int(cfg.get("geostrophy_vector_step", 4)),
        "speed_max": cfg.get("geostrophy_speed_max"),
        "diff_range": cfg.get("geostrophy_diff_range"),     # m/s, mean speed difference
        "eke_max": cfg.get("geostrophy_eke_max"),           # m2/s2
        "eke_ratio_range": cfg.get("geostrophy_eke_ratio_range"),   # log10, default [-1, 1]
        "rmsd_max": cfg.get("geostrophy_rmsd_max"),         # m/s
        "workers": int(cfg.get("geostrophy_workers", 8)),
        "dpi": int(cfg.get("geostrophy_dpi", 130)),
        "fps": int(cfg.get("geostrophy_fps", 4)),
        "lon360": str(cfg.get("lon_reference", "180")) == "360",
    }


# =============================================================================
# download_adt
# =============================================================================

def run_download_adt(cfg) -> bool:
    try:
        import copernicusmarine as cm
    except ImportError as exc:
        print(f"  ERROR: download_adt needs the Copernicus Marine toolbox "
              f"(pip install copernicusmarine): {exc}")
        return False
    import xarray as xr
    st = settings(cfg)
    s, e = window(cfg)
    d = obs_dir(cfg)
    d.mkdir(parents=True, exist_ok=True)
    boxes = boxes_180(cfg["lon_min"], cfg["lon_max"])
    lat0, lat1 = float(cfg["lat_min"]), float(cfg["lat_max"])
    print(f"\n{'=' * 60}\n  ADT {s} -> {e} from Copernicus Marine {st['dataset']}\n"
          f"  lon boxes {boxes} lat [{lat0}, {lat1}]\n  -> {d}\n{'=' * 60}")
    month = date(s.year, s.month, 1)
    ok = True
    while month <= e:
        nxt = date(month.year + month.month // 12, month.month % 12 + 1, 1)
        m0, m1 = max(month, s), min(nxt - timedelta(days=1), e)
        f = d / f"adt_{month:%Y%m}.nc"
        if f.exists() and f.stat().st_size > 0:
            print(f"  {f.name}: already downloaded, skipping.")
            month = nxt
            continue
        parts = []
        try:
            for k, (lo, hi) in enumerate(boxes):
                part = d / f".adt_{month:%Y%m}_part{k}.nc"
                cm.subset(dataset_id=st["dataset"],
                          variables=["adt", "sla", "ugos", "vgos", "flag_ice"],
                          minimum_longitude=lo, maximum_longitude=hi,
                          minimum_latitude=lat0, maximum_latitude=lat1,
                          start_datetime=f"{m0}T00:00:00", end_datetime=f"{m1}T00:00:00",
                          output_directory=str(d), output_filename=part.name,
                          overwrite=True, disable_progress_bar=True)
                parts.append(part)
            dss = [xr.open_dataset(p) for p in parts]
            for ds in dss:
                ds.coords["longitude"] = to_convention(ds["longitude"].values, st["lon360"])
            ds = xr.concat(dss, dim="longitude") if len(dss) > 1 else dss[0]
            ds = ds.sortby("longitude")
            tmp = f.with_suffix(".nc.part")
            ds.load().to_netcdf(tmp)
            for x in dss:
                x.close()
            tmp.replace(f)
            print(f"  {f.name}: {ds.sizes.get('time', 0)} day(s), "
                  f"{ds.sizes['latitude']} x {ds.sizes['longitude']} cells")
        except Exception as exc:                        # login, network, server
            ok = False
            print(f"  ERROR: {month:%Y-%m}: {exc}\n  (first time: run `copernicusmarine login` "
                  f"with your Copernicus Marine account)")
        finally:
            for p in parts:
                p.unlink(missing_ok=True)
        month = nxt
    return ok


def obs_files(cfg):
    s, e = window(cfg)
    d = obs_dir(cfg)
    out, month = [], date(s.year, s.month, 1)
    while month <= e:
        f = d / f"adt_{month:%Y%m}.nc"
        if f.exists():
            out.append(f)
        month = date(month.year + month.month // 12, month.month % 12 + 1, 1)
    return out


def obs_grid(cfg):
    """(lon, lat) of the altimetry grid in the domain's convention."""
    import xarray as xr
    files = obs_files(cfg)
    if not files:
        raise SystemExit(f"ERROR: no adt_*.nc in {obs_dir(cfg)}: run download_adt first")
    with xr.open_dataset(files[0]) as ds:
        lon = domain_lon(cfg, ds["longitude"].values)
        lat = ds["latitude"].values.astype(float)
    order = np.argsort(lon)
    return lon[order], lat


# =============================================================================
# Shared numerics
# =============================================================================

def geostrophic(h, lon, lat, min_lat=5.0):
    """(u, v) from ADT h (..., nlat, nlon) on a regular lon/lat grid:
    centred differences (one-sided at the edges), u = -g/f dh/dy,
    v = g/f dh/dx; NaN within min_lat of the equator."""
    lat_r = np.radians(lat)
    f = 2.0 * OMEGA * np.sin(lat_r)
    dy = np.gradient(lat_r)[:, None] * R_EARTH
    dx = (np.gradient(np.radians(lon))[None, :] * R_EARTH * np.cos(lat_r)[:, None])
    dhdy = np.gradient(h, axis=-2) / dy
    dhdx = np.gradient(h, axis=-1) / dx
    with np.errstate(divide="ignore", invalid="ignore"):
        u = -G0 / f[:, None] * dhdy
        v = G0 / f[:, None] * dhdx
    bad = (np.abs(lat) < min_lat)[:, None]
    u = np.where(bad, np.nan, u)
    v = np.where(bad, np.nan, v)
    return u, v


def _cell_index(x, y, lon, lat):
    """Cell (row-major) of every node on the grid of centres lon / lat, -1
    outside."""
    dlon = np.median(np.diff(lon))
    dlat = np.median(np.diff(lat))
    i = np.floor((y - (lat[0] - dlat / 2)) / dlat).astype(int)
    j = np.floor((x - (lon[0] - dlon / 2)) / dlon).astype(int)
    ok = (i >= 0) & (i < lat.size) & (j >= 0) & (j < lon.size)
    return np.where(ok, i * lon.size + j, -1)


def _barycentric(x, y, tris, px, py, radius):
    """Containing triangle and barycentric weights of the points (px, py):
    (nodes (n, 3), weights (n, 3), inside (n,)). Only the triangles with a
    node within `radius` of a point are searched, so memory stays bounded by
    the mesh size however far from the mesh the points are (land cells)."""
    import matplotlib.tri as mtri
    from scipy.spatial import cKDTree
    n = px.size
    nodes = np.zeros((n, 3), dtype=np.int64)
    w = np.zeros((n, 3))
    inside = np.zeros(n, dtype=bool)
    if n == 0:
        return nodes, w, inside
    # nodes within `radius` of a point, and their triangles
    dn, _ = cKDTree(np.c_[px, py]).query(np.c_[x, y], distance_upper_bound=radius)
    keep = np.isfinite(dn)
    sel = tris[keep[tris].any(axis=1)]
    if not sel.size:
        return nodes, w, inside
    used = np.unique(sel)
    pos = np.full(x.size, -1, dtype=np.int64)
    pos[used] = np.arange(used.size)
    tri = mtri.Triangulation(x[used], y[used], pos[sel])
    k = tri.get_trifinder()(px, py)
    inside = k >= 0
    t3 = sel[np.where(inside, k, 0)]
    x1, x2, x3 = x[t3[:, 0]], x[t3[:, 1]], x[t3[:, 2]]
    y1, y2, y3 = y[t3[:, 0]], y[t3[:, 1]], y[t3[:, 2]]
    det = (y2 - y3) * (x1 - x3) + (x3 - x2) * (y1 - y3)
    with np.errstate(invalid="ignore", divide="ignore"):
        w1 = ((y2 - y3) * (px - x3) + (x3 - x2) * (py - y3)) / det
        w2 = ((y3 - y1) * (px - x3) + (x1 - x3) * (py - y3)) / det
    w = np.c_[w1, w2, 1 - w1 - w2]
    inside &= np.isfinite(w).all(axis=1)
    return t3, np.where(inside[:, None], w, 0.0), inside


def _smooth(field, lon, lat, km):
    """Gaussian smoothing of a gridded field with NaN (normalised)."""
    from scipy.ndimage import gaussian_filter
    if km <= 0:
        return field
    dlat = np.median(np.diff(lat)) * KM_PER_DEG
    dlon = np.median(np.diff(lon)) * KM_PER_DEG * np.cos(np.radians(np.mean(lat)))
    sig = (km / dlat, km / dlon)
    w = np.isfinite(field).astype(float)
    num = gaussian_filter(np.where(w > 0, field, 0.0), sig, mode="nearest")
    den = gaussian_filter(w, sig, mode="nearest")
    with np.errstate(invalid="ignore", divide="ignore"):
        out = num / den
    return np.where(w > 0, out, np.nan)


# =============================================================================
# Stage 1: model daily ADT on the altimetry grid
# =============================================================================

def _tide_model(cfg, st):
    """(HarmonicFit design object, coefficients (p, nnode)) or None."""
    if st["detide"] == "none":
        return None
    import xarray as xr
    pid = cfg["project_id"]
    f = model_dir(cfg) / f"P{pid}" / f"P{pid}_tides" / "tidal_constants.nc"
    if not f.exists():
        if st["detide"] == "tidal_constants":
            raise SystemExit(f"ERROR: geostrophy_detide tidal_constants but no {f}: run tidal_analysis")
        print(f"  no {f.name}: tides not removed (daily means only; run tidal_analysis "
              f"first to remove them)")
        return None
    from coho.tidal import harmonic as td
    with xr.open_dataset(f) as ds:
        names = [str(n) for n in ds["constituent"].values]
        A = ds["amplitude"].values.astype("f8")
        g = np.radians(ds["phase"].values.astype("f8"))
    lat = float(cfg.get("tides_latitude") or
                0.5 * (float(cfg.get("lat_min", 45)) + float(cfg.get("lat_max", 45))))
    fit = td.HarmonicFit(names, lat, 1)
    coef = np.zeros((fit.p, A.shape[1]))
    coef[1::2] = np.nan_to_num(A * np.cos(g))
    coef[2::2] = np.nan_to_num(A * np.sin(g))
    print(f"  tides removed with {f.name} ({len(names)} constituents)")
    return fit, coef


def _daily_mean_fields(cfg, st, files, fmt, days, tide):
    """{day: (eta_mean (n,), ib (n,) or None)} over the days of these files."""
    import xarray as xr
    from coho.tidal import harmonic as td
    acc = {}
    names = tuple(pc.var_name(n, fmt) for n in ("elevation", "dryFlagNode", "airPressure"))
    for f in files:
        drop = ["zcor"] if fmt == "old" else None
        with xr.open_dataset(str(f), drop_variables=drop) as ds:
            t = ds["time"].values
            dd = t.astype("datetime64[D]")
            for day in np.unique(dd):
                if day not in days:
                    continue
                ii = np.flatnonzero(dd == day)
                eta = ds[names[0]].isel(time=ii).values.astype("f8")
                eta[~np.isfinite(eta) | (np.abs(eta) > 1e3)] = np.nan
                if names[1] in ds:
                    eta[ds[names[1]].isel(time=ii).values > 0.5] = np.nan
                if tide is not None:
                    fit, coef = tide
                    eta = eta - fit.design(td.datenum(t[ii])) @ coef + coef[0]
                pa = None
                if st["ib"] and names[2] in ds:
                    pa = ds[names[2]].isel(time=ii).values.astype("f8")
                    pa[~np.isfinite(pa) | (pa < 5e4) | (pa > 1.2e5)] = np.nan
                a = acc.setdefault(day, [0.0, 0, 0.0, 0])
                a[0] = a[0] + np.nansum(eta, axis=0)
                a[1] = a[1] + np.isfinite(eta).sum(axis=0)
                if pa is not None:
                    a[2] = a[2] + np.nansum(pa, axis=0)
                    a[3] = a[3] + np.isfinite(pa).sum(axis=0)
    out = {}
    for day, (s_eta, n_eta, s_pa, n_pa) in acc.items():
        with np.errstate(invalid="ignore", divide="ignore"):
            eta = np.where(n_eta > 0, s_eta / np.maximum(n_eta, 1), np.nan)
            ib = None
            if not np.isscalar(s_pa):
                pa = np.where(n_pa > 0, s_pa / np.maximum(n_pa, 1), np.nan)
                ib = (pa - np.nanmean(pa)) / (st["rho"] * G0)
        out[day] = (eta, ib)
    return out


def extract_group(cfg, gid):
    import xarray as xr
    st = settings(cfg)
    pid = cfg["project_id"]
    outputs = model_dir(cfg) / f"R{pid}" / f"R{pid}_{gid}" / "outputs"
    gdir = out_dir(cfg) / "groups"
    gdir.mkdir(parents=True, exist_ok=True)
    fmt = pc.detect_output_format(outputs)
    if fmt == "none":
        print(f"  {gid}: no model output")
        (gdir / f"model_adt_{gid}.empty").touch()
        return
    files = (pc.list_output_stacks(outputs, "out2d") if fmt == "new"
             else pc.list_oldio_stacks(outputs))
    g0, g1 = group_date_range(cfg, gid)
    s, e = window(cfg)
    d0, d1 = max(g0, s), min(g1, e)
    days = set(np.arange(np.datetime64(d0), np.datetime64(d1) + 1, dtype="datetime64[D]"))
    with xr.open_dataset(str(files[0]), drop_variables=pc.SAFE_DROP) as ds:
        x = domain_lon(cfg, ds["SCHISM_hgrid_node_x"].values)
        y = ds["SCHISM_hgrid_node_y"].values.astype(float)
        fn = np.nan_to_num(ds["SCHISM_hgrid_face_nodes"].values, nan=0).astype(np.int64) - 1
    tris, _ = pc.split_quads(fn)
    lon, lat = obs_grid(cfg)
    cell = _cell_index(x, y, lon, lat)
    ncell = lon.size * lat.size
    inside = cell >= 0
    cnt = np.bincount(cell[inside], minlength=ncell)
    # Cells with enough nodes: their mean. Others: linear interpolation to
    # the cell centre in the mesh triangle that contains it (exact for a
    # sloping surface; a mean of 1-3 nodes off the centre is biased).
    dense = cnt >= max(1, st["min_nodes"])
    LON, LAT = np.meshgrid(lon, lat)
    sparse = np.flatnonzero(~dense)
    cellsize = float(np.hypot(np.median(np.diff(lon)), np.median(np.diff(lat))))
    bnodes, bw, bin_ = _barycentric(x, y, tris, LON.ravel()[sparse], LAT.ravel()[sparse],
                                    2.5 * cellsize)
    sparse, bnodes, bw = sparse[bin_], bnodes[bin_], bw[bin_]
    tide = _tide_model(cfg, st)
    print(f"  {gid}: {len(files)} {fmt} I/O file(s), {len(days)} day(s), grid {lat.size} x "
          f"{lon.size}: {int(dense.sum())} cells averaged (>= {st['min_nodes']} nodes), "
          f"{sparse.size} interpolated at the centre")
    fields = _daily_mean_fields(cfg, st, files, fmt, days, tide)
    if not fields:
        (gdir / f"model_adt_{gid}.empty").touch()
        return
    keys = sorted(fields)
    out = np.full((len(keys), lat.size, lon.size), np.nan, "f4")
    has_ib = False
    for k, day in enumerate(keys):
        eta, ib = fields[day]
        if ib is not None:
            eta = eta + np.where(np.isfinite(ib), ib, 0.0)
            has_ib = True
        ok = inside & np.isfinite(eta)
        s_ = np.bincount(cell[ok], weights=eta[ok], minlength=ncell)
        n_ = np.bincount(cell[ok], minlength=ncell)
        with np.errstate(invalid="ignore", divide="ignore"):
            h = np.where(dense & (n_ > 0), s_ / np.maximum(n_, 1), np.nan)
            e3 = eta[bnodes]
            h[sparse] = np.where(np.isfinite(e3).all(axis=1), (bw * np.nan_to_num(e3)).sum(axis=1),
                                 np.nan)
        out[k] = _smooth(h.reshape(lat.size, lon.size), lon, lat, st["smooth_km"])
    ds = xr.Dataset({"adt": (("time", "latitude", "longitude"), out)},
                    coords={"time": np.array(keys, dtype="datetime64[ns]"),
                            "latitude": lat, "longitude": lon})
    ds["adt"].attrs = {"units": "m", "long_name": "model daily mean water level"
                       + (", tides removed" if tide is not None else "")
                       + (", inverse barometer added" if has_ib else ""),
                       "smooth_km": st["smooth_km"]}
    tmp = gdir / f"model_adt_{gid}.nc.part"
    ds.to_netcdf(tmp)
    tmp.replace(gdir / f"model_adt_{gid}.nc")
    print(f"  {gid}: {len(keys)} day(s) -> model_adt_{gid}.nc"
          + ("" if has_ib or not st["ib"] else " (no air pressure in the output: no IB)"))


# =============================================================================
# Stage 2: comparison
# =============================================================================

def _load(cfg, st):
    import xarray as xr
    gdir = out_dir(cfg) / "groups"
    mfiles = [gdir / f"model_adt_{g}.nc" for g in groups_in_window(cfg)]
    mfiles = [f for f in mfiles if f.exists()]
    if not mfiles:
        raise SystemExit("ERROR: no groups/model_adt_*.nc: run the group stage first")
    mod = xr.concat([xr.open_dataset(f) for f in mfiles], dim="time")["adt"].load()
    obs = []
    for f in obs_files(cfg):
        with xr.open_dataset(f) as ds:
            ds = ds.assign_coords(longitude=domain_lon(cfg, ds["longitude"].values)).sortby("longitude")
            keep = [v for v in ("adt", "flag_ice") if v in ds]
            obs.append(ds[keep].load())
    obs = xr.concat(obs, dim="time")
    obs["time"] = obs["time"].values.astype("datetime64[D]").astype("datetime64[ns]")
    mod["time"] = mod["time"].values.astype("datetime64[D]").astype("datetime64[ns]")
    days = np.intersect1d(mod["time"].values, obs["time"].values)
    s, e = window(cfg)
    days = days[(days >= np.datetime64(s)) & (days <= np.datetime64(e))]
    lon, lat = mod["longitude"].values, mod["latitude"].values
    ho = obs["adt"].sel(time=days).interp(longitude=lon, latitude=lat, method="nearest").values
    if "flag_ice" in obs:
        ice = obs["flag_ice"].sel(time=days).interp(longitude=lon, latitude=lat,
                                                    method="nearest").values
        ho = np.where(np.nan_to_num(ice) > 0, np.nan, ho)
    hm = mod.sel(time=days).values.astype("f8")
    return days, lon, lat, ho.astype("f8"), hm


def _static_masks(cfg, st, lon, lat):
    """(coast-band mask, depth per cell) on the grid."""
    import xarray as xr
    from scipy.spatial import cKDTree
    from coho.core.plot_style import read_mesh_boundaries
    mdir = model_dir(cfg)
    LON, LAT = np.meshgrid(lon, lat)
    near_coast = np.zeros(LON.shape, dtype=bool)
    boundaries = None
    for hp in (mdir / "fix" / "hgrid.ll", mdir / "fix" / "hgrid.gr3"):
        if hp.exists():
            try:
                boundaries = read_mesh_boundaries(hp)
            except Exception:
                boundaries = None
            break
    if boundaries and st["coast_km"] > 0:
        pts = [np.c_[domain_lon(cfg, lo), la] for key in ("land", "island")
               for lo, la in boundaries.get(key, [])]
        if pts:
            P = np.vstack(pts)
            cos0 = np.cos(np.radians(np.mean(lat)))
            d, _ = cKDTree(np.c_[P[:, 0] * cos0, P[:, 1]]).query(np.c_[LON.ravel() * cos0, LAT.ravel()])
            near_coast = (d * KM_PER_DEG < st["coast_km"]).reshape(LON.shape)
    depth = np.full(LON.shape, np.nan)
    mf = pc.mesh_file(cfg, groups_in_window(cfg))
    for s in ([mf] if mf is not None else []):
        if s:
            with xr.open_dataset(str(s), drop_variables=pc.SAFE_DROP) as ds:
                x = domain_lon(cfg, ds["SCHISM_hgrid_node_x"].values)
                y = ds["SCHISM_hgrid_node_y"].values
                dep = ds["depth"].values.astype(float)
            cell = _cell_index(x, y, lon, lat)
            ok = cell >= 0
            n = np.bincount(cell[ok], minlength=LON.size)
            sm = np.bincount(cell[ok], weights=dep[ok], minlength=LON.size)
            with np.errstate(invalid="ignore", divide="ignore"):
                depth = np.where(n > 0, sm / np.maximum(n, 1), np.nan).reshape(LON.shape)
            break
    return near_coast, depth, boundaries


def _vec_corr(uo, vo, um, vm, axis=0):
    """Complex correlation of the anomalies of w = u + iv along axis:
    (magnitude, angle in degrees, model relative to observed)."""
    wo = uo + 1j * vo
    wm = um + 1j * vm
    ok = np.isfinite(wo) & np.isfinite(wm)
    n = ok.sum(axis=axis)
    with np.errstate(invalid="ignore", divide="ignore"):
        mo = np.nansum(np.where(ok, wo, 0), axis=axis) / n
        mm = np.nansum(np.where(ok, wm, 0), axis=axis) / n
        ao = np.where(ok, wo - np.expand_dims(mo, axis), 0)
        am = np.where(ok, wm - np.expand_dims(mm, axis), 0)
        c = np.sum(np.conj(ao) * am, axis=axis) / np.sqrt(
            np.sum(np.abs(ao) ** 2, axis=axis) * np.sum(np.abs(am) ** 2, axis=axis))
    return np.abs(c), np.degrees(np.angle(c)), n


_G = {}


def _map_panel(ax, lon, lat, u, v, smax, title, step, boundaries, cmap="viridis", field=None,
               vlim=None, label="speed (m/s)", letter=None):
    from coho.core.plot_style import _draw_boundaries
    sp = np.hypot(u, v) if field is None else field
    if vlim is None:
        vlim = (0, smax)
    pcm = ax.pcolormesh(lon, lat, sp, cmap=cmap, vmin=vlim[0], vmax=vlim[1], shading="nearest",
                        rasterized=True)
    if u is not None:
        sl = (slice(None, None, step), slice(None, None, step))
        ax.quiver(lon[::step], lat[::step], u[sl], v[sl], color="k", scale=smax * 25, width=0.0015,
                  zorder=5)
    from coho.core.plot_style import map_colorbar, map_title
    _draw_boundaries(ax, boundaries)
    ax.set_xlim(lon[0], lon[-1])
    ax.set_ylim(lat[0], lat[-1])
    map_title(ax, title, letter)
    map_colorbar(ax.figure, pcm, ax, label)


def _maps(lon, lat, n):
    """n map panels, one above the other (the layout of the SST and sea-ice
    figures)."""
    from coho.core.plot_style import map_panels
    return map_panels([lon[0], lon[-1], lat[0], lat[-1]], n, stacked=n > 1)


def _save(fig, path, dpi, title=None):
    from coho.core.plot_style import save_map
    save_map(fig, path, dpi, title)


def _frame_task(k):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    g = _G
    fig, axs = _maps(g["lon"], g["lat"], 2)
    day = str(g["days"][k])[:10]
    for ax, u, v, name, let in ((axs[0], g["uo"][k], g["vo"][k], "altimetry", "a"),
                                (axs[1], g["um"][k], g["vm"][k], g["label"], "b")):
        _map_panel(ax, g["lon"], g["lat"], u, v, g["smax"], name, g["step"],
                   g["boundaries"], letter=let)
    out = g["fdir"] / f"geostrophy_{day.replace('-', '')}.jpg"
    _save(fig, out, g["dpi"], f"Surface geostrophic current — {day}")
    return str(out)


def _section_series(sec, lon, lat, u, v, npts=60):
    """Mean current across a section (+ to the left of A -> B), per day."""
    P = np.asarray(sec["points"], dtype=float)
    seg = np.r_[0, np.cumsum(np.hypot(np.diff(P[:, 0]) * np.cos(np.radians(P[:-1, 1])),
                                      np.diff(P[:, 1])))]
    s = np.linspace(0, seg[-1], npts)
    px, py = np.interp(s, seg, P[:, 0]), np.interp(s, seg, P[:, 1])
    tx = np.gradient(px) * np.cos(np.radians(py))
    ty = np.gradient(py)
    nrm = np.hypot(tx, ty)
    nrm[nrm == 0] = 1
    tx, ty = tx / nrm, ty / nrm
    j = np.clip(np.searchsorted(lon, px), 0, lon.size - 1)
    i = np.clip(np.searchsorted(lat, py), 0, lat.size - 1)
    un, vn = u[:, i, j], v[:, i, j]
    across = -un * ty + vn * tx
    return np.nanmean(across, axis=1), np.isfinite(across).mean(axis=1)


def analyze(cfg):
    import multiprocessing as mp
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from coho.core.compare import skill
    st = settings(cfg)
    odir = out_dir(cfg)
    odir.mkdir(parents=True, exist_ok=True)
    label = str(cfg.get("geostrophy_label") or f"M{cfg['project_id']}")
    days, lon, lat, ho, hm = _load(cfg, st)
    print(f"  {len(days)} common day(s) {str(days[0])[:10]} -> {str(days[-1])[:10]}, grid "
          f"{lat.size} x {lon.size}")
    near_coast, depth, boundaries = _static_masks(cfg, st, lon, lat)
    valid = np.isfinite(ho) & np.isfinite(hm) & ~near_coast[None]
    ho = np.where(valid, ho, np.nan)
    hm = np.where(valid, hm, np.nan)
    # datum: each day's domain mean over the common cells
    ho = ho - np.nanmean(ho, axis=(1, 2), keepdims=True)
    hm = hm - np.nanmean(hm, axis=(1, 2), keepdims=True)
    uo, vo = geostrophic(ho, lon, lat, st["min_lat"])
    um, vm = geostrophic(hm, lon, lat, st["min_lat"])
    both = np.isfinite(uo) & np.isfinite(vo) & np.isfinite(um) & np.isfinite(vm)
    for a in (uo, vo, um, vm):
        a[~both] = np.nan
    ndays = both.sum(axis=0)
    enough = ndays >= st["min_days"]

    def tmean(a):
        with np.errstate(invalid="ignore"):
            m = np.nanmean(a, axis=0)
        return np.where(enough, m, np.nan)

    muo, mvo, mum, mvm = tmean(uo), tmean(vo), tmean(um), tmean(vm)
    smax = st["speed_max"] or float(np.nanpercentile(np.hypot(muo, mvo), 99)) or 0.2
    vs = st["vector_step"]
    # Mean maps: altimetry and model side by side, and their difference
    fig, axs = _maps(lon, lat, 2)
    _map_panel(axs[0], lon, lat, muo, mvo, smax, "altimetry", vs, boundaries, letter="a")
    _map_panel(axs[1], lon, lat, mum, mvm, smax, label, vs, boundaries, letter="b")
    _save(fig, odir / "geostrophy_mean.jpg", st["dpi"],
          f"Mean surface geostrophic current ({len(days)} days; cells with >= {st['min_days']} "
          f"common days)")
    dsp = np.hypot(mum, mvm) - np.hypot(muo, mvo)
    lim = float(np.nanpercentile(np.abs(dsp), 98)) or 0.05
    dlo, dhi = pc.plot_range({"r": st["diff_range"]}, "r", (-lim, lim))
    fig, axs = _maps(lon, lat, 1)
    _map_panel(axs[0], lon, lat, mum - muo, mvm - mvo, smax, f"{label} - altimetry", vs,
               boundaries, cmap="RdBu_r", field=dsp, vlim=(dlo, dhi),
               label="speed difference (m/s)")
    _save(fig, odir / "geostrophy_mean_difference.jpg", st["dpi"],
          "Mean geostrophic current: speed difference (colour), vector difference (arrows)")
    # EKE: side by side, and the ratio
    with np.errstate(invalid="ignore", divide="ignore"):
        eko = 0.5 * tmean((uo - muo) ** 2 + (vo - mvo) ** 2)
        ekm = 0.5 * tmean((um - mum) ** 2 + (vm - mvm) ** 2)
        ratio = np.log10(ekm / eko)
    emax = st["eke_max"] or float(np.nanpercentile(eko, 99)) or 0.01
    fig, axs = _maps(lon, lat, 2)
    _map_panel(axs[0], lon, lat, None, None, emax, "altimetry", 1, boundaries, cmap="magma",
               field=eko, label="EKE (m²/s²)", letter="a")
    _map_panel(axs[1], lon, lat, None, None, emax, label, 1, boundaries, cmap="magma",
               field=ekm, label="EKE (m²/s²)", letter="b")
    _save(fig, odir / "geostrophy_eke.jpg", st["dpi"], "Eddy kinetic energy of the geostrophic current")
    fig, axs = _maps(lon, lat, 1)
    _map_panel(axs[0], lon, lat, None, None, 1, f"log10({label} EKE / altimetry EKE)", 1,
               boundaries, cmap="RdBu_r", field=ratio,
               vlim=pc.plot_range({"r": st["eke_ratio_range"]}, "r", (-1.0, 1.0)), label="log10 ratio")
    _save(fig, odir / "geostrophy_eke_ratio.jpg", st["dpi"], "Eddy kinetic energy: model / altimetry")
    # Seasons: one side-by-side figure per season
    months = pd.DatetimeIndex(days).month
    seasons = [("DJF", (12, 1, 2)), ("MAM", (3, 4, 5)), ("JJA", (6, 7, 8)), ("SON", (9, 10, 11))]
    for n, m in seasons:
        sel = np.isin(months, m)
        if not sel.any():
            continue
        with np.errstate(invalid="ignore"):
            so = [np.nanmean(a[sel], axis=0) for a in (uo, vo, um, vm)]
        fig, axs = _maps(lon, lat, 2)
        _map_panel(axs[0], lon, lat, so[0], so[1], smax, "altimetry", vs, boundaries, letter="a")
        _map_panel(axs[1], lon, lat, so[2], so[3], smax, label, vs, boundaries, letter="b")
        _save(fig, odir / f"geostrophy_season_{n}.jpg", st["dpi"],
              f"{n} mean surface geostrophic current ({int(sel.sum())} days)")
    # Skill per cell over time: correlation and veering, and the RMS difference
    corr, ang, _ = _vec_corr(uo, vo, um, vm, axis=0)
    with np.errstate(invalid="ignore"):
        rmsd = np.sqrt(np.nanmean((uo - um) ** 2 + (vo - vm) ** 2, axis=0))
    corr, ang, rmsd = (np.where(enough, a, np.nan) for a in (corr, ang, rmsd))
    fig, axs = _maps(lon, lat, 2)
    _map_panel(axs[0], lon, lat, None, None, 1, "vector correlation (daily anomalies)", 1,
               boundaries, cmap="viridis", field=corr, vlim=(0, 1), label="|complex correlation|",
               letter="a")
    _map_panel(axs[1], lon, lat, None, None, 1, "veering, model relative to altimetry", 1,
               boundaries, cmap="twilight_shifted", field=ang, vlim=(-180, 180), label="angle (°)",
               letter="b")
    _save(fig, odir / "geostrophy_skill_maps.jpg", st["dpi"], f"{label} vs altimetry: daily skill")
    fig, axs = _maps(lon, lat, 1)
    _map_panel(axs[0], lon, lat, None, None, 1, "RMS vector difference", 1, boundaries,
               cmap="magma", field=rmsd,
               vlim=(0, st["rmsd_max"] or float(np.nanpercentile(rmsd, 98)) or 0.1),
               label="m/s")
    _save(fig, odir / "geostrophy_skill_rmsd.jpg", st["dpi"], f"{label} vs altimetry: daily RMS difference")
    # Daily skill
    rows = []
    for k, day in enumerate(days):
        c, a, n = _vec_corr(uo[k].ravel(), vo[k].ravel(), um[k].ravel(), vm[k].ravel())
        sk = skill(ho[k].ravel(), hm[k].ravel())
        with np.errstate(invalid="ignore"):
            rd = float(np.sqrt(np.nanmean((uo[k] - um[k]) ** 2 + (vo[k] - vm[k]) ** 2)))
        rows.append({"date": str(day)[:10], "cells": int(n), "vector_corr": float(c),
                     "veering_deg": float(a), "rms_vector_diff": rd,
                     "mean_speed_obs": float(np.nanmean(np.hypot(uo[k], vo[k]))),
                     "mean_speed_model": float(np.nanmean(np.hypot(um[k], vm[k]))),
                     "adt_corr": sk["r"], "adt_rmse": sk["rmse"]})
    daily = pd.DataFrame(rows)
    daily.to_csv(odir / "geostrophy_daily.csv", index=False, float_format="%.4f")
    fig, axs = plt.subplots(3, 1, figsize=(11, 8.5), sharex=True, constrained_layout=True)
    t = pd.to_datetime(daily["date"])
    axs[0].plot(t, daily["vector_corr"], label="geostrophic current (vector)")
    axs[0].plot(t, daily["adt_corr"], label="ADT anomaly")
    axs[0].set_ylabel("spatial correlation")
    axs[0].legend(fontsize=8)
    axs[1].plot(t, daily["rms_vector_diff"], color="tab:red")
    axs[1].set_ylabel("RMS vector diff (m/s)")
    axs[2].plot(t, daily["mean_speed_obs"], "k", label="altimetry")
    axs[2].plot(t, daily["mean_speed_model"], color="tab:blue", label=label)
    axs[2].set_ylabel("mean speed (m/s)")
    axs[2].legend(fontsize=8)
    for ax in axs:
        ax.grid(alpha=0.3)
    axs[0].set_title(f"{label}: daily agreement with altimetry", fontweight="bold")
    fig.savefig(odir / "geostrophy_daily.jpg", dpi=st["dpi"])
    plt.close(fig)
    # Summary per depth band
    srows = []
    bands = list(zip(st["depth_bands"][:-1], st["depth_bands"][1:]))
    for name, sel in [("all", np.ones_like(enough))] + [
            (f"{lo:g}-{hi:g} m", (depth >= lo) & (depth < hi)) for lo, hi in bands]:
        m = enough & sel
        if not m.any():
            continue
        srows.append({"label": label, "depth": name, "cells": int(m.sum()),
                      "mean_speed_obs": float(np.nanmean(np.hypot(muo, mvo)[m])),
                      "mean_speed_model": float(np.nanmean(np.hypot(mum, mvm)[m])),
                      "rms_mean_vector_diff": float(np.sqrt(np.nanmean(((mum - muo) ** 2 + (mvm - mvo) ** 2)[m]))),
                      "eke_obs": float(np.nanmean(eko[m])), "eke_model": float(np.nanmean(ekm[m])),
                      "median_vector_corr": float(np.nanmedian(corr[m])),
                      "median_rms_vector_diff": float(np.nanmedian(rmsd[m]))})
    summ = pd.DataFrame(srows)
    summ.to_csv(odir / "geostrophy_summary.csv", index=False, float_format="%.4f")
    print(summ.round(4).to_string(index=False))
    # Sections
    if st["sections"]:
        rows, n = {}, len(st["sections"])
        fig, axs = plt.subplots(n, 1, figsize=(11, 3.2 * n), sharex=True, constrained_layout=True,
                                squeeze=False)
        for ax, sec in zip(axs[:, 0], st["sections"]):
            sec = dict(sec)
            sec["points"] = [[float(domain_lon(cfg, p[0])), float(p[1])] for p in sec["points"]]
            so, fo = _section_series(sec, lon, lat, uo, vo)
            sm, fm = _section_series(sec, lon, lat, um, vm)
            rows[f"{sec['name']}_obs"] = so
            rows[f"{sec['name']}_model"] = sm
            ok = np.isfinite(so) & np.isfinite(sm)
            sk = skill(so[ok], sm[ok])
            ax.plot(t, so, "k", lw=1, label="altimetry")
            ax.plot(t, sm, color="tab:blue", lw=1, label=label)
            ax.axhline(0, color="0.5", lw=0.6)
            ax.set_ylabel("across (m/s)")
            ax.set_title(f"{sec['name']}: mean current across the section (+ left of A->B)  "
                         f"r {sk['r']:.2f}, bias {sk['bias']:+.3f} m/s", fontsize=10,
                         fontweight="bold")
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8)
        fig.savefig(odir / "geostrophy_sections.jpg", dpi=st["dpi"])
        plt.close(fig)
        pd.DataFrame({"date": daily["date"], **rows}).to_csv(
            odir / "geostrophy_sections.csv", index=False, float_format="%.4f")
    # Daily GIF
    fdir = odir / "frames"
    fdir.mkdir(exist_ok=True)
    every = max(1, st["frame_every_days"])
    _G.update(days=days, lon=lon, lat=lat, uo=uo, vo=vo, um=um, vm=vm, smax=smax,
              step=st["vector_step"], boundaries=boundaries, label=label, fdir=fdir, dpi=st["dpi"])
    tasks = list(range(0, len(days), every))
    w = max(1, min(st["workers"], len(tasks)))
    print(f"  {len(tasks)} frame(s) with {w} worker(s) ...")
    sys.stdout.flush()
    with mp.get_context("fork").Pool(w) as pool:
        frames = list(pool.imap(_frame_task, tasks, chunksize=4))
    pc.assemble_gif(frames, odir / "geostrophy_daily.gif", fps=st["fps"],
                    keep_frames=bool(cfg.get("keep_frames", True)))
    (odir / "geostrophy.done").touch()
    print(f"  compare_geostrophy complete: {odir}")


def main():
    ap = argparse.ArgumentParser(description="Model vs altimetry surface geostrophic currents")
    ap.add_argument("--config", required=True)
    sub = ap.add_subparsers(dest="stage", required=True)
    sub.add_parser("download")
    g = sub.add_parser("group")
    g.add_argument("--group", required=True)
    sub.add_parser("analyze")
    a = ap.parse_args()
    cfg = load_config(Path(a.config))
    if a.stage == "download":
        sys.exit(0 if run_download_adt(cfg) else 1)
    elif a.stage == "group":
        extract_group(cfg, a.group)
    else:
        analyze(cfg)


if __name__ == "__main__":
    main()
