"""
coho/evaluation/stations/tidal_analysis.py
==========================================
Tidal harmonic analysis of the model water level: maps of every constituent
over the mesh, and the constituents at the CO-OPS stations against the
observations and NOAA's published harmonic constants.

Method (coho.tidal.harmonic): least squares with nodal corrections and
astronomical arguments from UTide at every time; amplitudes in m, Greenwich
phase lags in degrees (UTC), as NOAA's phase_GMT. Constituents that the
window cannot separate (Rayleigh criterion, tides_rayleigh) are dropped
with a message.

  download_coops_harcon  (DTN)
      NOAA's harmonic constants (amplitude, phase_GMT) of every CO-OPS
      station with water level in fix/station.in -> obs/coops_harcon/<id>.json

  tidal_analysis  (SLURM)
      Stage 1 (tides_maps: true), array over node blocks (tides_map_chunks):
        the elevation of every output file in the window (out2d / schout),
        times on the hour (tides_map_every_hours), dry times left out
        (dryFlagNode / wetdry_node) -> chunks/tides_chunk_<k>.npz
      Stage 2, one job:
        tidal_constants.nc        amplitude, phase, mean, valid fraction per
                                  node and constituent
        map_<C>.jpg (+ zooms)     amplitude with cotidal lines every
                                  tides_phase_interval degrees
        tides_stations.csv        per station and constituent: observed
                                  (CO-OPS, same hours as the model), model,
                                  NOAA; differences and complex error
        tides_summary.csv         per constituent over the stations
        tides_amplitude.jpg, tides_phase.jpg, tides_error_map_<C>.jpg
        tides.done
"""

import argparse
import json
import sys
from datetime import date
from pathlib import Path

import numpy as np

from coho.tidal import harmonic as td
from coho.core.config import group_date_range, list_groups, load_config, model_dir
from coho.evaluation import plot_common as pc

HARCON_API = "https://api.tidesandcurrents.noaa.gov/mdapi/prod/webapi/stations/{sid}/harcon.json?units=metric"


# =============================================================================
# Paths and settings
# =============================================================================

def out_dir(cfg) -> Path:
    pid = cfg["project_id"]
    return model_dir(cfg) / f"P{pid}" / f"P{pid}_tides"


def harcon_dir(cfg) -> Path:
    d = cfg.get("tides_harcon_dir")
    if not d:
        return model_dir(cfg) / "obs" / "coops_harcon"
    d = Path(str(d))
    return d if d.is_absolute() else Path(cfg["project_dir"]) / d


def window(cfg) -> tuple:
    s = str(cfg.get("tides_start") or cfg["start_date"])[:10]
    e = str(cfg.get("tides_end") or cfg["end_date"])[:10]
    return s, e


def settings(cfg) -> dict:
    s, e = window(cfg)
    hours = (np.datetime64(e) + np.timedelta64(1, "D") - np.datetime64(s)) / np.timedelta64(1, "h")
    names = list(cfg.get("tides_constituents") or td.DEFAULT_CONSTITUENTS)
    kept, dropped = td.resolvable(names, float(hours), float(cfg.get("tides_rayleigh", 1.0)))
    lat = cfg.get("tides_latitude")
    if lat is None:
        lat = 0.5 * (float(cfg.get("lat_min", 45)) + float(cfg.get("lat_max", 45)))
    maps = cfg.get("tides_map_constituents") or ["M2", "S2", "N2", "K1", "O1"]
    return {
        "start": s, "end": e, "hours": float(hours), "names": kept, "dropped": dropped,
        "lat": float(lat), "min_fraction": float(cfg.get("tides_min_fraction", 0.8)),
        "maps": bool(cfg.get("tides_maps", True)),
        "chunks": max(1, int(cfg.get("tides_map_chunks", 24))),
        "every_hours": int(cfg.get("tides_map_every_hours", 1)),
        "map_names": [n for n in maps if n in kept],
        "phase_interval": float(cfg.get("tides_phase_interval", 30)),
        "cmap": str(cfg.get("tides_map_cmap", "turbo")),
        "resample": str(cfg.get("tides_station_step", "1h")),
        "tolerance": str(cfg.get("tides_station_tolerance", "10min")),
        "min_amp": float(cfg.get("tides_min_amplitude", 0.01)),
        "workers": int(cfg.get("tides_workers", 8)),
        "dpi": int(cfg.get("tides_dpi", 150)),
        # plot limits ([lo, hi], null = automatic)
        "err_amp_range": cfg.get("tides_error_amp_range"),      # m, error maps
        "err_phase_range": cfg.get("tides_error_phase_range"),  # degrees, error maps
        "scatter_amp_max": cfg.get("tides_scatter_amp_max"),    # m, scatter axes
    }


def wl_stations(cfg) -> list:
    """CO-OPS stations of fix/station.in with water level (z = 0 entry)."""
    from coho.core.station_parser import parse_station_in
    f = model_dir(cfg) / "fix" / "station.in"
    if not f.exists():
        return []
    seen, out = set(), []
    for s in parse_station_in(f):
        toks = {str(v).strip().upper() for v in s.get("vars", [])}
        if (s["source"] == "CO-OPS" and toks & {"WL", "ELEV"} and s["depth"] == 0.0
                and s["station_id"] not in seen):
            seen.add(s["station_id"])
            out.append(s)
    return out


# =============================================================================
# download_coops_harcon
# =============================================================================

def run_download_coops_harcon(cfg) -> bool:
    import urllib.request
    sts = wl_stations(cfg)
    if not sts:
        print("  download_coops_harcon: no CO-OPS water-level station in fix/station.in.")
        return False
    d = harcon_dir(cfg)
    d.mkdir(parents=True, exist_ok=True)
    got = 0
    for s in sts:
        f = d / f"{s['station_id']}.json"
        if f.exists() and f.stat().st_size > 0:
            got += 1
            continue
        try:
            req = urllib.request.Request(HARCON_API.format(sid=s["station_id"]),
                                         headers={"User-Agent": "coho"})
            with urllib.request.urlopen(req, timeout=60) as r:
                data = json.loads(r.read().decode())
            if not data.get("HarmonicConstituents"):
                print(f"  {s['station_id']} {s['name']}: no published harmonic constants")
                continue
            f.write_text(json.dumps(data))
            got += 1
        except Exception as exc:                       # network, server
            print(f"  {s['station_id']}: download failed: {exc}")
    print(f"  download_coops_harcon: {got} of {len(sts)} station(s) -> {d}")
    return got > 0


def read_harcon(cfg, sid) -> dict:
    f = harcon_dir(cfg) / f"{sid}.json"
    if not f.exists():
        return {}
    data = json.loads(f.read_text())
    out = {}
    for c in data.get("HarmonicConstituents", []):
        try:
            out[str(c["name"]).strip()] = (float(c["amplitude"]), float(c["phase_GMT"]))
        except (KeyError, TypeError, ValueError):
            continue
    return out


# =============================================================================
# Stage 1: maps, one block of nodes
# =============================================================================

def _output_files(cfg):
    """(fmt, file) of every output stack whose group overlaps the window."""
    s, e = window(cfg)
    s, e = date.fromisoformat(s), date.fromisoformat(e)
    pid = cfg["project_id"]
    out = []
    for g in list_groups(cfg):
        g0, g1 = group_date_range(cfg, g)
        if g1 < s or g0 > e:
            continue
        o = model_dir(cfg) / f"R{pid}" / f"R{pid}_{g}" / "outputs"
        fmt = pc.detect_output_format(o)
        if fmt == "new":
            out += [("new", f) for f in pc.list_output_stacks(o, "out2d")]
        elif fmt == "old":
            out += [("old", f) for f in pc.list_oldio_stacks(o)]
    return out


def _node_count(f) -> int:
    import xarray as xr
    with xr.open_dataset(str(f), drop_variables=pc.SAFE_DROP) as ds:
        return int(ds["SCHISM_hgrid_node_x"].size)


def chunk_bounds(n, k, chunks):
    edges = np.linspace(0, n, chunks + 1).astype(int)
    return int(edges[k]), int(edges[k + 1])


def output_step_hours(cfg, st) -> float:
    """Sampling interval (hours) of the node fit: the output's time step on
    the full hours (tides_map_every_hours apart)."""
    import xarray as xr
    files = _output_files(cfg)
    dts = []
    for fmt, f in files[:3]:
        with xr.open_dataset(str(f), drop_variables=["zcor"] if fmt == "old" else None) as ds:
            t = ds["time"].values
        hrs = (t - t.astype("datetime64[h]")) / np.timedelta64(1, "s")
        t = t[np.abs(hrs) < 1.0]
        if t.size > 1:
            dts.append(np.diff(t) / np.timedelta64(1, "h"))
    dt = float(np.median(np.concatenate(dts))) if dts else 1.0
    return max(dt, float(st["every_hours"]))


def aliased_constituents(cfg, st, names) -> tuple:
    """(names the node output's sampling cannot determine, interval h). S2
    sits exactly at the Nyquist frequency of 6-hourly output: half of it is
    never sampled and its fitted amplitude is noise. They stay in the fit
    (which keeps the others clean) and are blanked in tidal_constants.nc."""
    dt = output_step_hours(cfg, st)
    _, alias = td.resolvable(list(names), st["hours"], float(cfg.get("tides_rayleigh", 1.0)),
                             dt_hours=dt)
    return [n for n in alias if n in names], dt


def map_chunk(cfg, k: int):
    import xarray as xr
    st = settings(cfg)
    files = _output_files(cfg)
    if not files:
        raise SystemExit("ERROR: no model output in the tides window")
    n = _node_count(files[0][1])
    i0, i1 = chunk_bounds(n, k, st["chunks"])
    t0 = np.datetime64(st["start"])
    t1 = np.datetime64(st["end"]) + np.timedelta64(1, "D")

    def selected(t):
        hrs = (t - t.astype("datetime64[h]")) / np.timedelta64(1, "s")
        sel = (t >= t0) & (t < t1) & (np.abs(hrs) < 1.0)
        if st["every_hours"] > 1:
            hh = ((t - t.astype("datetime64[D]")) / np.timedelta64(1, "h")).round()
            sel &= (hh % st["every_hours"]) == 0
        return sel

    names = st["names"]
    print(f"  chunk {k + 1}/{st['chunks']}: nodes {i0}-{i1 - 1} | {len(files)} file(s) | "
          f"{len(names)} constituents ({', '.join(names)})")
    fit = td.HarmonicFit(names, st["lat"], i1 - i0)
    for m, (fmt, f) in enumerate(files):
        elev, dry = pc.var_name("elevation", fmt), pc.var_name("dryFlagNode", fmt)
        with xr.open_dataset(str(f), drop_variables=["zcor"] if fmt == "old" else None) as ds:
            t = ds["time"].values
            sel = selected(t)
            if not sel.any():
                continue
            ii = np.flatnonzero(sel)
            node_dim = next(d for d in ds[elev].dims if "node" in d.lower())
            y = ds[elev].isel(time=ii, **{node_dim: slice(i0, i1)}).values.astype("f8")
            valid = np.isfinite(y) & (np.abs(y) < 1.0e3)
            if dry in ds:
                dd = ds[dry].isel(time=ii, **{node_dim: slice(i0, i1)}).values
                valid &= ~(np.asarray(dd) > 0.5)
            fit.add(t[ii], y, valid)
        if (m + 1) % 50 == 0:
            print(f"    {m + 1}/{len(files)} files")
            sys.stdout.flush()
    r = fit.solve(st["min_fraction"])
    cdir = out_dir(cfg) / "chunks"
    cdir.mkdir(parents=True, exist_ok=True)
    tmp = cdir / f"tides_chunk_{k:03d}.part.npz"
    np.savez(tmp, i0=i0, i1=i1, names=np.array(r["names"]), amplitude=r["amplitude"].astype("f4"),
             phase=r["phase"].astype("f4"), mean=r["mean"].astype("f4"),
             fraction=r["fraction"].astype("f4"), start=r["start"], end=r["end"], total=fit.total)
    tmp.replace(cdir / f"tides_chunk_{k:03d}.npz")
    print(f"  chunk {k + 1}: {fit.total} times, {np.isfinite(r['mean']).sum()} of {i1 - i0} nodes fitted")


# =============================================================================
# Stage 2: merge, maps, stations
# =============================================================================

def _merge_maps(cfg, st):
    import xarray as xr
    cdir = out_dir(cfg) / "chunks"
    files = sorted(cdir.glob("tides_chunk_*.npz")) if cdir.is_dir() else []
    files = [f for f in files if ".part" not in f.name]
    if len(files) != st["chunks"]:
        print(f"  maps: {len(files)} of {st['chunks']} chunks found; maps skipped")
        return None
    parts = [np.load(f) for f in files]
    names = [str(n) for n in parts[0]["names"]]
    n = int(max(p["i1"] for p in parts))
    amp = np.full((len(names), n), np.nan, "f4")
    pha, mean, frac = amp.copy(), np.full(n, np.nan, "f4"), np.full(n, np.nan, "f4")
    for p in parts:
        sl = slice(int(p["i0"]), int(p["i1"]))
        amp[:, sl], pha[:, sl] = p["amplitude"], p["phase"]
        mean[sl], frac[sl] = p["mean"], p["fraction"]
    alias, dt = aliased_constituents(cfg, st, names)
    if alias:
        for n in alias:
            amp[names.index(n)] = np.nan
            pha[names.index(n)] = np.nan
        print(f"  NOTE: node output every {dt:g} h cannot determine {', '.join(alias)} (aliased onto "
              f"the mean, the Nyquist frequency or another constituent): blank in "
              f"tidal_constants.nc and no map. The CO-OPS stations, from the station output, keep "
              f"them. Hourly out2d output (nspool) resolves them.")
    ds = xr.Dataset({"amplitude": (("constituent", "node"), amp),
                     "phase": (("constituent", "node"), pha),
                     "mean": (("node",), mean), "valid_fraction": (("node",), frac)},
                    coords={"constituent": names})
    ds["amplitude"].attrs = {"units": "m"}
    ds["phase"].attrs = {"units": "degrees", "long_name": "Greenwich phase lag (UTC)"}
    ds.attrs = {"start": st["start"], "end": st["end"], "times": int(parts[0]["total"]),
                "method": "least squares, UTide nodal corrections (coho.tidal.harmonic)"}
    ds.to_netcdf(out_dir(cfg) / "tidal_constants.nc")
    print(f"  tidal_constants.nc: {len(names)} constituents x {n} nodes, "
          f"{int(parts[0]['total'])} times")
    return ds


_G = {}


def max_amplitude(cfg) -> float:
    """Largest believable constituent amplitude (m); larger fits are failed
    fits (no tidal constituent anywhere exceeds about 10 m)."""
    return float(cfg.get("tides_max_amplitude") or 10.0)


def map_vmax(cfg, amp) -> float:
    """One colour scale for every amplitude map: 0 to the largest amplitude of
    any constituent, rounded up to 0.5 m (tides_map_vmax overrides it). The
    largest amplitude is each constituent's 99.9th percentile over the nodes,
    leaving out failed fits above tides_max_amplitude, so a few bad nodes
    cannot set the scale."""
    if cfg.get("tides_map_vmax"):
        return float(cfg["tides_map_vmax"])
    a2 = np.atleast_2d(np.asarray(amp, dtype=float))
    ok = np.where(a2 <= max_amplitude(cfg), a2, np.nan)
    tops = [float(np.nanpercentile(a, 99.9)) for a in ok if np.isfinite(a).any()]
    top = max(tops) if tops else 1.0
    return max(0.5, float(np.ceil(top / 0.5) * 0.5))


def _map_task(task):
    import matplotlib.tri as mtri
    from coho.core.plot_style import make_frame_tripcolor
    name, zname, ext = task
    g = _G
    i = g["names"].index(name)
    amp, pha = g["amp"][i], g["pha"][i]
    vmax = g["vmax"][name]
    tri = g["triang"]
    step = g["interval"]
    pt = pha[tri.triangles]
    wrap = (pt.max(axis=1) - pt.min(axis=1)) > 180.0
    bad = ~np.isfinite(pt).all(axis=1)
    ctri = mtri.Triangulation(tri.x, tri.y, tri.triangles, mask=wrap | bad)
    levels = np.arange(step, 360.0, step)

    def overlay(ax):
        try:
            cs = ax.tricontour(ctri, np.nan_to_num(pha), levels=levels, colors="k",
                               linewidths=0.5, zorder=6)
            ax.clabel(cs, fmt="%d°", fontsize=6)
        except Exception:
            pass

    title = f"{g['label']}: {name} amplitude, cotidal lines every {step:g}° (UTC)"
    out = g["odir"] / (f"map_{name}.jpg" if zname is None else f"map_{name}_{zname}.jpg")
    make_frame_tripcolor(tri, amp, title=title + (f" ({zname})" if zname else ""),
                         out_path=out, cbar_label=f"{name} amplitude (m)", cmap=g["cmap"],
                         vmin=0, vmax=vmax, dpi=g["dpi"], boundaries=g["boundaries"],
                         depth=g["depth"], isobaths=g["isobaths"],
                         padding_lon=g["padding"][0], padding_lat=g["padding"][1],
                         extent=ext, overlay=overlay)
    return str(out)


def _draw_maps(cfg, st, ds, label):
    import multiprocessing as mp
    from coho.core.plot_style import read_mesh_boundaries
    files = _output_files(cfg)
    x, y, depth, triang, _ = pc.load_mesh(files[0][1])
    boundaries = None
    for hp in (model_dir(cfg) / "fix" / "hgrid.ll", model_dir(cfg) / "fix" / "hgrid.gr3"):
        if hp.exists():
            try:
                boundaries = read_mesh_boundaries(hp)
            except Exception:
                pass
            break
    names = [str(n) for n in ds["constituent"].values]
    amp, pha = ds["amplitude"].values.astype("f8"), ds["phase"].values.astype("f8")
    bad = amp > max_amplitude(cfg)
    if bad.any():
        nodes = np.flatnonzero(bad.any(axis=0))
        print(f"  NOTE: {nodes.size} node(s) with a constituent amplitude above "
              f"{max_amplitude(cfg):g} m (tides_max_amplitude; largest {np.nanmax(amp):.1f} m): "
              f"failed fits, left blank on the maps. First nodes (1-based): "
              f"{', '.join(str(k + 1) for k in nodes[:10])}")
        amp = np.where(bad.any(axis=0)[None, :], np.nan, amp)
        pha = np.where(bad.any(axis=0)[None, :], np.nan, pha)
    keep = [n for n in st["map_names"] if n in names and np.isfinite(amp[names.index(n)]).any()]
    gone = [n for n in st["map_names"] if n not in keep]
    if gone:
        print(f"  maps: no map of {', '.join(gone)} (blank in tidal_constants.nc)")
    st = dict(st, map_names=keep)
    vmax = dict.fromkeys(st["map_names"], map_vmax(cfg, amp))
    _G.update(names=names, amp=amp, pha=pha, vmax=vmax, triang=triang, interval=st["phase_interval"],
              cmap=st["cmap"], dpi=st["dpi"], boundaries=boundaries, depth=depth,
              isobaths=[float(v) for v in cfg.get("isobaths", [200, 2000]) or []],
              padding=pc.plot_padding(cfg), label=label, odir=out_dir(cfg))
    tasks = [(n, None, None) for n in st["map_names"]]
    tasks += [(n, zn, ze) for n in st["map_names"] for zn, ze in pc.plot_zooms(cfg, "tides")]
    w = max(1, min(st["workers"], len(tasks)))
    with mp.get_context("fork").Pool(w) as pool:
        for f in pool.imap_unordered(_map_task, tasks):
            print(f"    {Path(f).name}")
    return x, y, triang


def _stations(cfg, st, label):
    """Fit observed and model water level at every CO-OPS station over the
    hours both have; NOAA's constants alongside."""
    import pandas as pd
    from coho.core.station_parser import parse_station_in
    from coho.evaluation.stations.station_skill import (_load_model_staout,
                                                              _load_obs_series)
    sts = wl_stations(cfg)
    if not sts:
        print("  stations: no CO-OPS water-level station in fix/station.in")
        return None
    s, e = st["start"], st["end"]
    e_str = str(np.datetime64(e) + np.timedelta64(1, "D") - np.timedelta64(1, "s"))
    allst = parse_station_in(model_dir(cfg) / "fix" / "station.in")
    model = _load_model_staout(cfg, 1, allst, s, e_str)
    if model is None or not len(model):
        print("  stations: no model station water level (staout_1 / staout.nc)")
        return None
    rows = []
    for stn in sts:
        sid = stn["station_id"]
        col = stn["line_index"]
        if col not in model.columns:
            continue
        obs = _load_obs_series(cfg, sid, "water_level", s, e_str)
        if obs is None or "v" not in obs:
            print(f"    {sid} {stn['name']}: no CO-OPS water level")
            continue
        # Instantaneous values at every full step (nearest sample within the
        # tolerance): a bin mean labelled at the bin start would shift the
        # series by half a bin (13° of M2 for hourly means).
        grid = pd.date_range(pd.Timestamp(s), pd.Timestamp(e_str), freq=st["resample"])
        tol = pd.Timedelta(st["tolerance"])

        def at_grid(series):
            v = pd.to_numeric(series, errors="coerce").dropna()
            v = v[~v.index.duplicated()].sort_index()
            return v.reindex(grid, method="nearest", tolerance=tol) if len(v) else pd.Series(index=grid, dtype=float)

        o = at_grid(obs["v"])
        m = at_grid(model[col])
        both = pd.concat({"o": o, "m": m}, axis=1).dropna()
        need = st["min_fraction"] * st["hours"] / (pd.Timedelta(st["resample"]) / pd.Timedelta("1h"))
        if len(both) < max(need, 24 * 15):
            print(f"    {sid} {stn['name']}: {len(both)} common hours, too few; skipped")
            continue
        fit = td.HarmonicFit(st["names"], stn["lat"], 2)
        fit.add(both.index.values, both[["o", "m"]].values)
        r = fit.solve(0.0)
        noaa = read_harcon(cfg, sid)
        for i, c in enumerate(st["names"]):
            ao, go = r["amplitude"][i, 0], r["phase"][i, 0]
            am, gm = r["amplitude"][i, 1], r["phase"][i, 1]
            an, gn = noaa.get(c, (np.nan, np.nan))
            rows.append({"label": label, "station_id": sid, "name": stn["name"], "lon": stn["lon"],
                         "lat": stn["lat"], "constituent": c, "hours": len(both),
                         "obs_amp": ao, "obs_phase": go, "model_amp": am, "model_phase": gm,
                         "noaa_amp": an, "noaa_phase": gn,
                         "amp_diff": am - ao, "phase_diff": td.phase_difference(gm, go),
                         "complex_error": td.complex_difference(am, gm, ao, go),
                         "amp_diff_noaa": am - an, "phase_diff_noaa": td.phase_difference(gm, gn),
                         "complex_error_noaa": td.complex_difference(am, gm, an, gn)})
        print(f"    {sid} {stn['name']}: {len(both)} hours | M2 obs "
              f"{r['amplitude'][st['names'].index('M2'), 0]:.3f} m, model "
              f"{r['amplitude'][st['names'].index('M2'), 1]:.3f} m" if "M2" in st["names"] else "")
    return pd.DataFrame(rows) if rows else None


def summary(df, min_amp=0.01):
    """Per constituent over the stations. Phase statistics only over the
    stations where the observed amplitude is at least min_amp (m): the
    phase of a constituent that is barely there is noise."""
    import pandas as pd
    out = []
    for c, d0 in df.groupby("constituent", sort=False):
        d = d0.copy()
        weak = d["obs_amp"] < min_amp
        d.loc[weak, "phase_diff"] = np.nan
        weak_n = d["noaa_amp"] < min_amp
        d.loc[weak_n, "phase_diff_noaa"] = np.nan
        row = {"constituent": c, "stations": int(d["obs_amp"].notna().sum()),
               "mean_obs_amp": d["obs_amp"].mean(), "mean_model_amp": d["model_amp"].mean(),
               "mean_amp_diff": d["amp_diff"].mean(), "mean_abs_amp_diff": d["amp_diff"].abs().mean(),
               "rms_amp_diff": np.sqrt((d["amp_diff"] ** 2).mean()),
               "stations_phase": int(d["phase_diff"].notna().sum()),
               "mean_phase_diff": d["phase_diff"].mean(),
               "rms_phase_diff": np.sqrt((d["phase_diff"] ** 2).mean()),
               "rms_complex_error": np.sqrt((d["complex_error"] ** 2).mean())}
        dn = d[d["noaa_amp"].notna()]
        row.update({"stations_noaa": len(dn),
                    "rms_amp_diff_noaa": np.sqrt((dn["amp_diff_noaa"] ** 2).mean()) if len(dn) else np.nan,
                    "rms_phase_diff_noaa": np.sqrt((dn["phase_diff_noaa"] ** 2).mean()) if len(dn) else np.nan,
                    "rms_complex_error_noaa": np.sqrt((dn["complex_error_noaa"] ** 2).mean()) if len(dn) else np.nan})
        out.append(row)
    return pd.DataFrame(out)


def _main_constituents(df, n=6):
    return list(df.groupby("constituent", sort=False)["obs_amp"].mean()
                .sort_values(ascending=False).index[:n])


def _station_plots(df, st, odir, label, boundaries, extent):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from coho.core.plot_style import _draw_boundaries
    main = _main_constituents(df)
    ncol = 3
    nrow = -(-len(main) // ncol)
    # one amplitude range for every panel (observed and model, both fits)
    dm = df[df["constituent"].isin(main)]
    hi = float(np.nanmax(np.r_[dm["obs_amp"], dm["model_amp"], dm["noaa_amp"].dropna()])) * 1.08 \
        if len(dm) else 1.0
    if st.get("scatter_amp_max"):
        hi = float(st["scatter_amp_max"])
    for kind in ("amp", "phase"):
        fig, axs = plt.subplots(nrow, ncol, figsize=(4.4 * ncol, 4.2 * nrow),
                                constrained_layout=True, squeeze=False)
        for ax, c in zip(axs.flat, main):
            d = df[df["constituent"] == c]
            if kind == "amp":
                xo, ym = d["obs_amp"], d["model_amp"]
                ax.plot([0, hi], [0, hi], "k--", lw=1)
                ax.scatter(xo, ym, s=18, color="tab:blue", label="vs this run's CO-OPS fit")
                if d["noaa_amp"].notna().any():
                    ax.scatter(d["noaa_amp"], ym, s=12, marker="x", color="tab:red",
                               label="vs NOAA constants")
                ax.set_xlim(0, hi)
                ax.set_ylim(0, hi)
                ax.set_xlabel("observed amplitude (m)")
                ax.set_ylabel(f"{label} amplitude (m)")
                txt = (f"RMS diff {np.sqrt((d['amp_diff'] ** 2).mean()):.3f} m\n"
                       f"mean diff {d['amp_diff'].mean():+.3f} m")
            else:
                d = d[d["obs_amp"] >= st["min_amp"]]
                ax.axhline(0, color="k", lw=0.8)
                ax.scatter(d["obs_amp"], d["phase_diff"], s=18, color="tab:blue",
                           label="vs this run's CO-OPS fit")
                if d["noaa_amp"].notna().any():
                    ax.scatter(d["noaa_amp"], d["phase_diff_noaa"], s=12, marker="x",
                               color="tab:red", label="vs NOAA constants")
                ax.set_xlim(0, hi)
                ax.set_ylim(-180, 180)
                ax.set_yticks(range(-180, 181, 60))
                ax.set_xlabel("observed amplitude (m)")
                ax.set_ylabel("phase, model - observed (°)")
                txt = (f"RMS diff {np.sqrt((d['phase_diff'] ** 2).mean()):.1f}°\n"
                       f"mean diff {d['phase_diff'].mean():+.1f}°")
            ax.text(0.03, 0.97, f"n {len(d)}\n" + txt, transform=ax.transAxes, va="top",
                    fontsize=8, bbox=dict(fc="white", ec="0.5", alpha=0.9))
            ax.set_title(c, fontweight="bold")
            ax.grid(alpha=0.3)
        for ax in list(axs.flat)[len(main):]:
            ax.set_visible(False)
        axs.flat[0].legend(fontsize=7, loc="lower right")
        fig.suptitle(f"{label}: tidal {'amplitudes' if kind == 'amp' else 'phases'} at CO-OPS "
                     f"stations ({st['start']} to {st['end']})", fontweight="bold")
        fig.savefig(odir / f"tides_{'amplitude' if kind == 'amp' else 'phase'}.jpg", dpi=st["dpi"])
        plt.close(fig)

    from coho.core.plot_style import map_colorbar, map_panels, map_title, save_map
    if not extent:
        lo, la = df["lon"].to_numpy(float), df["lat"].to_numpy(float)
        extent = [lo.min() - 1, lo.max() + 1, la.min() - 1, la.max() + 1]
    for c in main[:4]:
        d = df[df["constituent"] == c]
        lim_a = max(0.02, float(np.nanpercentile(np.abs(d["amp_diff"]), 95)))
        ra = pc.plot_range({"r": st.get("err_amp_range")}, "r", (-lim_a, lim_a))
        rp = pc.plot_range({"r": st.get("err_phase_range")}, "r", (-60.0, 60.0))
        fig, axs = map_panels(extent, 2)
        for ax, col, cm, lim, lab, ttl, let in (
                (axs[0], "amp_diff", "RdBu_r", ra, "model - obs (m)", f"{c} amplitude error", "a"),
                (axs[1], "phase_diff", "PuOr_r", rp, "model - obs (°)", f"{c} phase error", "b")):
            _draw_boundaries(ax, boundaries)
            sc = ax.scatter(d["lon"] % 360 if extent[1] > 180 else d["lon"], d["lat"],
                            c=d[col], cmap=cm, vmin=lim[0], vmax=lim[1], s=40, edgecolors="k",
                            linewidths=0.4, zorder=6)
            map_colorbar(fig, sc, ax, lab)
            map_title(ax, ttl, let)
        save_map(fig, odir / f"tides_error_map_{c}.jpg", st["dpi"],
                 f"{label}: {c} error at CO-OPS stations ({st['start']} to {st['end']})")


def analyze(cfg):
    import matplotlib
    matplotlib.use("Agg")
    st = settings(cfg)
    odir = out_dir(cfg)
    odir.mkdir(parents=True, exist_ok=True)
    label = str(cfg.get("tides_label") or f"M{cfg['project_id']}")
    print(f"  window {st['start']} -> {st['end']} ({st['hours'] / 24:.0f} days); constituents "
          f"{', '.join(st['names'])}" + (f"; dropped (Rayleigh): {', '.join(st['dropped'])}"
                                         if st["dropped"] else ""))
    boundaries, extent = None, None
    from coho.core.plot_style import read_mesh_boundaries
    for hp in (model_dir(cfg) / "fix" / "hgrid.ll", model_dir(cfg) / "fix" / "hgrid.gr3"):
        if hp.exists():
            try:
                boundaries = read_mesh_boundaries(hp)
                ext = boundaries.get("mesh_extent")
                pad = pc.plot_padding(cfg)
                extent = [ext[0] - pad[0], ext[1] + pad[0], ext[2] - pad[1], ext[3] + pad[1]]
            except Exception:
                pass
            break
    if st["maps"]:
        ds = _merge_maps(cfg, st)
        if ds is not None and st["map_names"]:
            _draw_maps(cfg, st, ds, label)
    df = _stations(cfg, st, label)
    if df is not None and len(df):
        df.to_csv(odir / "tides_stations.csv", index=False, float_format="%.4f")
        sm = summary(df, st["min_amp"])
        sm.to_csv(odir / "tides_summary.csv", index=False, float_format="%.4f")
        print(sm[["constituent", "stations", "mean_obs_amp", "mean_model_amp", "rms_amp_diff",
                  "stations_phase", "rms_phase_diff", "rms_complex_error"]].round(3).to_string(index=False))
        _station_plots(df, st, odir, label, boundaries, extent)
    (odir / "tides.done").touch()
    print(f"  tidal_analysis complete: {odir}")


def main():
    ap = argparse.ArgumentParser(description="Tidal harmonic analysis of the model water level")
    ap.add_argument("--config", required=True)
    sub = ap.add_subparsers(dest="stage", required=True)
    sub.add_parser("download")
    c = sub.add_parser("chunk")
    c.add_argument("--chunk", type=int, required=True, help="1-based block of nodes")
    sub.add_parser("analyze")
    a = ap.parse_args()
    cfg = load_config(Path(a.config))
    if a.stage == "download":
        sys.exit(0 if run_download_coops_harcon(cfg) else 1)
    elif a.stage == "chunk":
        map_chunk(cfg, a.chunk - 1)
    else:
        analyze(cfg)


if __name__ == "__main__":
    main()
