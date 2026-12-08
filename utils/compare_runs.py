#!/usr/bin/env python3
"""
utils/compare_runs.py
=====================
Side-by-side summary of several finished SCHISM runs (new I/O, out2d) on
the same area, e.g. the 2D Norton Sound runs M31-M34.

    maps        one GIF per variable with one panel per run (2 x 2 for four
                runs), for the whole mesh and for each plot_zooms box of the
                first run's postprocess.yaml. Dry elements (dryFlagElement)
                are blank. Default variables: water level and depth-averaged
                U and V; --vars takes any plot_outputs_vars entry of the first
                run's postprocess.yaml (3D ones at their layer, e.g. surface
                temperature), with its colour range unless --range is given.
                --max-mb thins the frames of a GIF evenly until it fits.
    timeseries  water level (CO-OPS) and water temperature (CO-OPS and NDBC,
                at the station's sensor depth as in station_skill) at every
                station of the first run's station.in: the observation and
                one line per run, bias / RMSE / R^2 in the legend, one y range
                per variable over all stations, plus a skill CSV per variable.
    fixmaps     the start-up diagnostic maps (D{id}/D{id}_fix/*.jpg of
                inspect_mesh) tiled one panel per run.
    boundary    vertical velocity against distance from the open boundary:
                per node, the RMS over time of the surface w and of the
                largest |w| in the water column (dry nodes left out, the
                first --skip-days left out as spin-up); one line per run of
                the median and 90th percentile per distance bin, maps of the
                surface RMS near the open boundary, and boundary_w.csv.
    argo        the Argo profile matrix and skill histograms of plot_argo with
                one colour per run, on the profiles all runs collocated
                (P{id}/P{id}_collocate_argo/collocated_{var}[_clean].nc).

    python utils/compare_runs.py maps --root $R --runs 31 32 33 34 --out DIR
    python utils/compare_runs.py maps --root $R --runs 70 71 72 74 --out DIR \
        --vars temperature salinity verticalVelocity --every-hours 24 --max-mb 10
    python utils/compare_runs.py timeseries --root $R --runs 31 32 33 34 --out DIR
    python utils/compare_runs.py fixmaps --root $R --runs 70 71 72 74 --out DIR
    python utils/compare_runs.py argo --root $R --runs 70 71 72 74 --out DIR
    python utils/compare_runs.py boundary --root $R --runs 37 38 39 --out DIR

Run directories are found as $R/M{id}/R{id}/R{id}_*/outputs; observations
in $R/M{id}/obs/coops of the first run that has them. The project configs
are not loaded (only postprocess.yaml is read, for the zoom boxes, padding
and cadence), so this works for projects made before modelsetup.yaml.
The frames are drawn in parallel (--workers); run "maps" on a compute node.
"""

import argparse
import sys
from functools import partial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from coho.models.schism.postprocess import plot_common as pc  # noqa: E402

MAP_VARS = {
    "elevation":        ("Water level (m)", "elev"),
    "depthAverageVelX": ("Depth-avg velocity X (m/s)", "vel"),
    "depthAverageVelY": ("Depth-avg velocity Y (m/s)", "vel"),
}


def _var_specs(names, pp, a) -> dict:
    """{var: {label, cmap, vmin, vmax, prefix, layer}}: the default out2d
    variables (ranges from --elev-lim / --vel-lim), anything else from the
    first run's plot_outputs_vars; --range NAME=LO,HI overrides."""
    entries = {e.get("var_name"): e for e in (pp.get("plot_outputs_vars") or [])
               if isinstance(e, dict)}
    ranges = {}
    for r in a.range or []:
        try:
            k, v = r.split("=", 1)
            lo, hi = (float(x) for x in v.split(","))
        except ValueError:
            sys.exit(f"ERROR: --range {r}: use NAME=LO,HI")
        ranges[k] = (lo, hi)
    lims = {"elev": (-a.elev_lim, a.elev_lim), "vel": (-a.vel_lim, a.vel_lim)}
    specs = {}
    for n in names:
        if n in entries:
            e = entries[n]
            layer = e.get("layer", "surface") if e.get("is_3d") else None
            if layer == "surface":
                layer = -1
            elif layer is not None and not isinstance(layer, int):
                sys.exit(f"ERROR: {n}: layer {layer!r} not supported here "
                         f"(surface or an integer level index)")
            specs[n] = {"label": e.get("label", n), "cmap": e.get("cmap", "jet"),
                        "vmin": e.get("vmin"), "vmax": e.get("vmax"),
                        "prefix": e.get("file_prefix") or "out2d",
                        "layer": layer}
        elif n in MAP_VARS:
            label, kind = MAP_VARS[n]
            specs[n] = {"label": label, "cmap": "RdBu_r",
                        "vmin": lims[kind][0], "vmax": lims[kind][1],
                        "prefix": "out2d", "layer": None}
        else:
            sys.exit(f"ERROR: {n} is not in the first run's plot_outputs_vars "
                     f"(postprocess.yaml) nor one of {sorted(MAP_VARS)}")
        if n in ranges:
            specs[n]["vmin"], specs[n]["vmax"] = ranges[n]
        if specs[n]["vmin"] is None or specs[n]["vmax"] is None:
            sys.exit(f"ERROR: {n} has no vmin/vmax in postprocess.yaml; "
                     f"give --range {n}=LO,HI")
    return specs


def _var_path(out2d_path: str, prefix: str) -> str:
    """The <prefix>_N.nc next to out2d_N.nc (same stack number)."""
    if prefix == "out2d":
        return out2d_path
    p = Path(out2d_path)
    return str(p.with_name(f"{prefix}_{pc.stack_number(p)}.nc"))


# =============================================================================
# Runs
# =============================================================================

def _mdir(root: Path, pid: str) -> Path:
    return root / f"M{pid}"


def _run_dirs(root: Path, pid: str) -> list:
    return sorted(p for p in (_mdir(root, pid) / f"R{pid}").glob(f"R{pid}_*")
                  if (p / "outputs").is_dir())


def _postprocess_yaml(root: Path, pid: str) -> dict:
    import yaml
    f = _mdir(root, pid) / "config" / "postprocess.yaml"
    return (yaml.safe_load(f.read_text()) or {}) if f.exists() else {}


def _stack_times(root: Path, pid: str) -> dict:
    """{datetime64[s]: (out2d path, time index)} over all run groups; the
    first group wins where groups overlap."""
    import numpy as np
    import xarray as xr
    index = {}
    for rdir in _run_dirs(root, pid):
        for nc in pc.list_output_stacks(rdir / "outputs", "out2d"):
            with xr.open_dataset(str(nc), drop_variables=pc.SAFE_DROP) as ds:
                times = ds["time"].values.astype("datetime64[s]")
            for i, t in enumerate(times):
                index.setdefault(np.datetime64(t, "s"), (str(nc), i))
    return index


# =============================================================================
# maps
# =============================================================================

_W = {}   # per-worker state (meshes, open files), filled by _init_worker


def _extents(runs_mesh, zooms, pad):
    """[(name, [lon0, lon1, lat0, lat1])]: the mesh (+ padding) and zooms."""
    x0 = min(float(m["x"].min()) for m in runs_mesh)
    x1 = max(float(m["x"].max()) for m in runs_mesh)
    y0 = min(float(m["y"].min()) for m in runs_mesh)
    y1 = max(float(m["y"].max()) for m in runs_mesh)
    out = [("domain", [x0 - pad[0], x1 + pad[0], y0 - pad[1], y1 + pad[1]])]
    for z in zooms or []:
        lon, lat = z["lon"], z["lat"]
        out.append((str(z["name"]), [float(min(lon)), float(max(lon)),
                                     float(min(lat)), float(max(lat))]))
    return out


def _load_run_mesh(root, pid, first_nc):
    from coho.core.plot_style import read_mesh_boundaries
    x, y, _, tri, is_tri = pc.load_mesh(Path(first_nc))
    bnd = None
    for name in ("hgrid.ll", "hgrid.gr3"):
        f = _mdir(root, pid) / "fix" / name
        if f.exists():
            try:
                bnd = read_mesh_boundaries(f)
            except Exception:
                bnd = None
            break
    return {"x": x, "y": y, "tris": tri.triangles, "is_tri": is_tri,
            "boundaries": bnd}


def _init_worker(root, pids, first_ncs, extents):
    import numpy as np
    import matplotlib.tri as mtri
    _W["meshes"] = [_load_run_mesh(root, p, f)
                    for p, f in zip(pids, first_ncs)]
    _W["files"] = {}
    # Per run and extent: the triangles drawn (those with a node inside the
    # box) and their Triangulation.
    _W["sub"] = {}
    for r, m in enumerate(_W["meshes"]):
        for name, (x0, x1, y0, y1) in extents:
            inside = ((m["x"] >= x0) & (m["x"] <= x1)
                      & (m["y"] >= y0) & (m["y"] <= y1))
            sel = np.nonzero(inside[m["tris"]].any(axis=1))[0]
            _W["sub"][(r, name)] = (sel, mtri.Triangulation(
                m["x"], m["y"], m["tris"][sel]))


def _read(path, var, idx, layer=None):
    import numpy as np
    import netCDF4
    ds = _W["files"].get(path)
    if ds is None:
        if not Path(path).exists():
            return None
        ds = _W["files"][path] = netCDF4.Dataset(path)
    if var not in ds.variables:
        return None
    v = ds.variables[var]
    data = v[idx, :, layer] if (layer is not None and v.ndim == 3) else v[idx]
    return np.ma.filled(data, np.nan).astype("f8")


def _draw_frame(task, labels, extents, specs, dpi):
    """One JPEG: the panels of all runs for one variable, extent, time."""
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from coho.core.plot_style import _draw_boundaries

    var, ext_name, t, locs, out_jpg = task
    if Path(out_jpg).exists():
        return out_jpg
    x0, x1, y0, y1 = dict(extents)[ext_name]
    n = len(locs)
    ncol = 2 if n > 1 else 1
    nrow = (n + ncol - 1) // ncol
    pw = 5.0
    ph = float(np.clip(pw * (y1 - y0) / max(x1 - x0, 1e-6), 1.8, 7.0))
    fig, axes = plt.subplots(nrow, ncol, figsize=(pw * ncol + 1.2, ph * nrow + 0.8),
                             constrained_layout=True, squeeze=False)
    sp = specs[var]
    label, vmin, vmax = sp["label"], sp["vmin"], sp["vmax"]
    pcm = None
    for r, (path, idx) in enumerate(locs):
        ax = axes.flat[r]
        m = _W["meshes"][r]
        sel, tri = _W["sub"][(r, ext_name)]
        vals = _read(_var_path(path, sp["prefix"]), var, idx, sp["layer"])
        if vals is not None and len(sel):
            dry = _read(path, "dryFlagElement", idx)
            mask = (pc.expand_elem_values(dry, m["is_tri"])[sel] > 0.5
                    if dry is not None else np.zeros(len(sel), bool))
            tri.set_mask(mask)
            pcm = ax.tripcolor(tri, vals[:len(m["x"])], shading="flat",
                               cmap=sp["cmap"], vmin=vmin, vmax=vmax,
                               rasterized=True)
        else:
            ax.text(0.5, 0.5, f"{var} not in output", ha="center",
                    transform=ax.transAxes)
        _draw_boundaries(ax, m["boundaries"])
        ax.set_facecolor("0.85")
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        ax.set_aspect("equal")
        ax.set_title(labels[r], fontsize=11, fontweight="bold")
        ax.tick_params(labelsize=8)
    for ax in list(axes.flat)[n:]:
        ax.set_visible(False)
    if pcm is not None:
        cb = fig.colorbar(pcm, ax=axes, location="right", shrink=0.85,
                          extend="both")
        cb.set_label(label, fontsize=10)
    stamp = np.datetime_as_string(np.datetime64(t, "m")).replace("T", " ")
    fig.suptitle(f"{label} - {stamp} UTC  (grey: dry or outside mesh)",
                 fontsize=12, fontweight="bold")
    fig.savefig(out_jpg, dpi=dpi, format="jpeg",
                pil_kwargs={"quality": 90})
    plt.close(fig)
    return out_jpg


def run_maps(a):
    import numpy as np
    from multiprocessing import get_context

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    pp = _postprocess_yaml(root, pids[0])
    every = a.every_hours or int(pp.get("plot_outputs_every_hours", 6) or 0)
    pad = pp.get("plot_padding_deg", [0.1, 0.1])
    pad = (float(pad), float(pad)) if isinstance(pad, (int, float)) \
        else (float(pad[0]), float(pad[1]))
    zooms = [] if a.no_zoom else pp.get("plot_zooms") or []

    print(f"Indexing out2d stacks of {', '.join('M' + p for p in pids)}...")
    index = [_stack_times(root, p) for p in pids]
    for p, ix in zip(pids, index):
        if not ix:
            sys.exit(f"ERROR: no out2d_*.nc under {_mdir(root, p)}/R{p}")
        print(f"  M{p}: {len(ix)} output times, "
              f"{min(ix)} .. {max(ix)}")
    times = sorted(set.intersection(*(set(ix) for ix in index)))
    if a.start:
        times = [t for t in times if t >= np.datetime64(a.start)]
    if a.end:
        times = [t for t in times
                 if t < np.datetime64(a.end) + np.timedelta64(1, "D")]
    if every > 0:
        times = [t for t in times
                 if (t - t.astype("datetime64[D]")) % np.timedelta64(every, "h")
                 == np.timedelta64(0, "s")]
    if not times:
        sys.exit("ERROR: the runs have no common output time in the window")
    print(f"  {len(times)} common times every {every} h: {times[0]} .. {times[-1]}")

    first_ncs = [index[r][times[0]][0] for r in range(len(pids))]
    meshes = [pc.load_mesh(Path(f)) for f in first_ncs]
    extents = _extents([{"x": m[0], "y": m[1]} for m in meshes], zooms, pad)
    specs = _var_specs(a.vars or list(MAP_VARS), pp, a)
    for v, sp in specs.items():
        lay = "" if sp["layer"] is None else (
            "  surface layer" if sp["layer"] == -1 else f"  level {sp['layer']}")
        print(f"  {v}: {sp['prefix']}_N.nc{lay}, {sp['cmap']} "
              f"{sp['vmin']:g} .. {sp['vmax']:g}")

    out = Path(a.out)
    tasks = []
    for var in specs:
        for ext_name, _ in extents:
            fdir = out / "frames" / f"{var}_{ext_name}"
            fdir.mkdir(parents=True, exist_ok=True)
            for t in times:
                stamp = str(t).replace("-", "").replace(":", "").replace("T", "_")
                tasks.append((var, ext_name, t,
                              [ix[t] for ix in index],
                              str(fdir / f"{stamp}.jpg")))
    print(f"Drawing {len(tasks)} frames on {a.workers} worker(s) "
          f"({len(specs)} variables x {len(extents)} extents: "
          f"{', '.join(e for e, _ in extents)})...")
    draw = partial(_draw_frame, labels=labels, extents=extents, specs=specs,
                   dpi=a.dpi)
    with get_context("fork").Pool(
            a.workers, initializer=_init_worker,
            initargs=(root, pids, first_ncs, extents)) as pool:
        for k, _ in enumerate(pool.imap_unordered(draw, tasks, chunksize=4), 1):
            if k % 100 == 0 or k == len(tasks):
                print(f"  {k}/{len(tasks)} frames", flush=True)

    for var in specs:
        for ext_name, _ in extents:
            fdir = out / "frames" / f"{var}_{ext_name}"
            frames = sorted(fdir.glob("*.jpg"))
            if a.max_mb:
                _assemble_limited(frames, out / f"{var}_{ext_name}.gif",
                                  a.fps, a.max_mb)
            else:
                pc.assemble_gif(frames, out / f"{var}_{ext_name}.gif",
                                fps=a.fps)


def _assemble_limited(frames, gif: Path, fps: int, max_mb: float):
    """GIF of evenly spaced frames, as many as fit in max_mb (first and
    last frame always kept)."""
    import numpy as np
    from PIL import Image
    frames = [str(f) for f in frames]
    if not frames:
        print(f"  No frames for {gif.name}; skipping GIF.")
        return
    cache = {}

    def img(f):
        if f not in cache:
            cache[f] = Image.open(f).convert("RGB").quantize(
                colors=256, method=Image.Quantize.MEDIANCUT,
                dither=Image.Dither.NONE)
        return cache[f]

    n = len(frames)
    keep = n
    while True:
        idx = np.unique(np.round(np.linspace(0, n - 1, keep)).astype(int))
        sel = [img(frames[i]) for i in idx]
        sel[0].save(gif, save_all=True, append_images=sel[1:],
                    duration=int(1000 / max(fps, 1)), loop=0, optimize=True)
        mb = gif.stat().st_size / 1e6
        if mb <= max_mb or len(idx) <= 2:
            break
        keep = max(2, int(len(idx) * max_mb / mb * 0.95))
    print(f"  GIF: {gif}  ({len(idx)} of {n} frames, {mb:.1f} MB)")


# =============================================================================
# timeseries
# =============================================================================

def _param_start(param_nml: Path):
    import re
    import pandas as pd
    txt = param_nml.read_text()
    get = {}
    for k in ("start_year", "start_month", "start_day", "start_hour"):
        m = re.search(rf"(?mi)^\s*{k}\s*=\s*([-\d.]+)", txt)
        get[k] = float(m.group(1)) if m else 0.0
    return (pd.Timestamp(int(get["start_year"]), int(get["start_month"]),
                         int(get["start_day"]))
            + pd.to_timedelta(get["start_hour"], unit="h"))


def _model_sta(root: Path, pid: str, column: int, staout: int):
    """Station output staout_<staout> of station.in line `column`, all
    groups joined (first group wins where they overlap)."""
    import numpy as np
    import pandas as pd
    from coho.models.schism.postprocess.station_skill import _read_staout
    parts = []
    for rdir in _run_dirs(root, pid):
        got = _read_staout(rdir / "outputs", staout)
        pn = rdir / "param.nml"
        if not pn.exists():
            gid = rdir.name.split("_", 1)[1]
            pn = _mdir(root, pid) / f"I{pid}" / f"I{pid}_{gid}" / "param.nml"
        if got is None or not pn.exists():
            continue
        secs, vals = got
        if column > vals.shape[1]:
            continue
        ok = ~np.isnan(secs)
        base = _param_start(pn)
        parts.append(pd.Series(vals[ok, column - 1],
                               index=base + pd.to_timedelta(secs[ok], unit="s")))
    if not parts:
        return None
    s = pd.concat(parts).sort_index()
    s = s[~s.index.duplicated(keep="first")]
    return s.where(s > -9000)                  # SCHISM fill for dry/absent


# token used by station_skill, staout file, label, unit, file stem
TS_VARS = {
    "wl":   ("WL",   1, "Water level",       "m",  "wl"),
    "temp": ("TEMP", 5, "Water temperature", "°C", "temp"),
}


def _ts_entry(sta_lookup, sid, tok):
    from coho.models.schism.postprocess.station_skill import (
        _station_for_var)
    return _station_for_var(tok, sid, sta_lookup)


def run_timeseries(a):
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates
    from coho.core.station_parser import parse_station_in
    from coho.models.schism.postprocess.station_skill import (
        _metrics, _build_station_lookup, _obs_for_variable, _depth_label,
        _shared_ylims)

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    stas = {p: parse_station_in(_mdir(root, p) / "fix" / "station.in")
            for p in pids}
    lookups = {p: _build_station_lookup(stas[p]) for p in pids}
    colors = plt.get_cmap("tab10").colors

    for var in a.ts_vars:
        tok, staout, vlabel, unit, stem = TS_VARS[var]
        want = {"WL", "ELEV"} if var == "wl" else {"T", "TEMP"}
        sources = ("CO-OPS",) if var == "wl" else ("CO-OPS", "NDBC")
        sids = []
        for s in stas[pids[0]]:
            if (s["source"] in sources and s["station_id"] not in sids
                    and want & {v.upper() for v in s["vars"]}):
                sids.append(s["station_id"])
        print(f"\n{vlabel}: {len(sids)} station(s) in M{pids[0]}'s station.in")
        plots, rows = [], []
        for sid in sids:
            e0 = _ts_entry(lookups[pids[0]], sid, tok)
            if e0 is None:
                continue
            mods = []
            for p in pids:
                e = _ts_entry(lookups[p], sid, tok)
                mods.append(None if e is None else
                            _model_sta(root, p, e["line_index"], staout))
            have = [m for m in mods if m is not None and m.notna().any()]
            if not have:
                print(f"  {sid} {e0['name']}: no model output, skipped")
                continue
            t0 = pd.Timestamp(a.start) if a.start else min(m.index[0] for m in have)
            t1 = (pd.Timestamp(a.end) + pd.Timedelta(days=1)) if a.end else \
                max(m.index[-1] for m in have)
            obs, obs_pid = None, None
            for p in pids:
                try:
                    got = _obs_for_variable(
                        e0["source"], tok, {"project_dir": str(root),
                                            "project_id": p},
                        sid, str(t0.date()), str(t1.date()))
                except Exception:
                    got = None
                if got and got[0] == "single" and len(got[1]):
                    obs, obs_pid = got[1].sort_index(), p
                    obs = obs[~obs.index.duplicated(keep="first")]
                    break
            plots.append((var, {"sid": sid, "entry": e0, "obs": obs,
                                "obs_pid": obs_pid, "mods": mods,
                                "t0": t0, "t1": t1,
                                "obs_vals": ([] if obs is None
                                             else obs.loc[t0:t1].values),
                                "mod_vals": np.concatenate(
                                    [m.loc[t0:t1].dropna().values
                                     for m in have])}))
        lims = _shared_ylims(plots) if a.ylim == "global" else {}
        for r in a.yrange or []:
            k, _, v = r.partition("=")
            if k == var:
                try:
                    lims[var] = tuple(float(x) for x in v.split(","))
                except ValueError:
                    sys.exit(f"ERROR: --yrange {r}: use VAR=LO,HI")
        for _, kw in plots:
            sid, e0, obs, t0, t1 = (kw["sid"], kw["entry"], kw["obs"],
                                    kw["t0"], kw["t1"])
            fig, ax = plt.subplots(figsize=(15, 4.5), constrained_layout=True)
            if obs is not None:
                o = obs.loc[t0:t1]
                ax.plot(o.index, o.values, color="k", lw=1.2, label="Observed")
            for k, (p, lab, m) in enumerate(zip(pids, labels, kw["mods"])):
                if m is None:
                    continue
                m = m.loc[t0:t1]
                txt = lab
                if obs is not None:
                    got = _metrics(obs.loc[t0:t1], m.dropna(), a.resample)
                    if got:
                        n, _, bias, rmse, r2 = got
                        txt += (f"  (bias {bias:+.3f}, RMSE {rmse:.3f} {unit}, "
                                f"R$^2$ {r2:.2f})")
                        rows.append({"station_id": sid, "name": e0["name"],
                                     "source": e0["source"],
                                     "depth_m": e0["depth"], "run": f"M{p}",
                                     "label": lab, "n": n, "bias": bias,
                                     "rmse": rmse, "r2": r2})
                ax.plot(m.index, m.values, color=colors[k % 10], lw=0.9,
                        alpha=0.9, label=txt)
            ax.set_xlim(t0, t1)
            if var in lims:
                ax.set_ylim(*lims[var])
            ax.set_ylabel(f"{vlabel} ({unit})")
            where = "" if var == "wl" else f", {_depth_label(e0['depth'])}"
            ax.set_title(f"{e0['name']} ({sid}, {e0['source']}{where}): "
                         f"{vlabel.lower()}, observed vs models"
                         + (f"  [obs from M{kw['obs_pid']}]" if kw["obs_pid"]
                            else "  [no observations]"),
                         fontsize=11, fontweight="bold")
            ax.grid(True, ls="--", color="gray", lw=0.5)
            ax.legend(loc=a.legend_loc.get(var, "upper left"), fontsize=9,
                      ncol=1)
            loc = mdates.AutoDateLocator()
            ax.xaxis.set_major_locator(loc)
            ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))
            f = out / f"{stem}_{sid}.jpg"
            fig.savefig(f, dpi=150)
            plt.close(fig)
            print(f"  Written: {f}" + ("" if obs is not None
                                       else "  (no observations)"))
        if var in lims:
            print(f"  shared y-axis for {vlabel.lower()}: "
                  f"{lims[var][0]:.2f} .. {lims[var][1]:.2f} {unit}")
        if rows:
            f = out / f"{stem}_skill.csv"
            pd.DataFrame(rows).to_csv(f, index=False, float_format="%.4f")
            print(f"  Written: {f}")


# =============================================================================
# fixmaps
# =============================================================================

def run_fixmaps(a):
    """D{id}/D{id}_fix/<name>.jpg of every run, one panel per run."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.image as mpimg

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    dirs = [_mdir(root, p) / f"D{p}" / f"D{p}_fix" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    names = sorted(f.name for f in dirs[0].glob("*.jpg"))
    if not names:
        sys.exit(f"ERROR: no .jpg in {dirs[0]} (run inspect_mesh first)")
    n = len(pids)
    ncol = 2 if n > 1 else 1
    nrow = (n + ncol - 1) // ncol
    for name in names:
        files = [d / name for d in dirs]
        imgs = [mpimg.imread(str(f)) if f.exists() else None for f in files]
        ref = next(i for i in imgs if i is not None)
        h, w = ref.shape[:2]
        pw = a.panel_width
        fig, axes = plt.subplots(nrow, ncol, squeeze=False,
                                 figsize=(pw * ncol, pw * h / w * nrow + 0.4 * nrow),
                                 constrained_layout=True)
        for k, ax in enumerate(axes.flat):
            ax.axis("off")
            if k >= n:
                continue
            if imgs[k] is None:
                ax.text(0.5, 0.5, f"{name}\nnot found", ha="center",
                        va="center", transform=ax.transAxes)
            else:
                ax.imshow(imgs[k])
            ax.set_title(labels[k], fontsize=12, fontweight="bold")
        f = out / f"fix_{Path(name).stem}.jpg"
        fig.savefig(f, dpi=a.dpi, format="jpeg", pil_kwargs={"quality": 88})
        plt.close(fig)
        miss = [labels[k] for k, i in enumerate(imgs) if i is None]
        print(f"  Written: {f}" + (f"  (missing in {', '.join(miss)})"
                                   if miss else ""))


# =============================================================================
# argo
# =============================================================================

def _argo_ds(root: Path, pid: str, var: str):
    import xarray as xr
    d = _mdir(root, pid) / f"P{pid}" / f"P{pid}_collocate_argo"
    for name in (f"collocated_{var}_clean.nc", f"collocated_{var}.nc"):
        f = d / name
        if f.exists() and f.stat().st_size > 0:
            return xr.open_dataset(str(f)), f
    return None, None


def _argo_keys(ds):
    """One key per profile: time to the minute and position to 1e-4 deg."""
    import numpy as np
    t = ds["time"].values.astype("datetime64[m]").astype("int64")
    lo = np.round(ds["lon"].values.astype("f8") % 360, 4)
    la = np.round(ds["lat"].values.astype("f8"), 4)
    return [(int(a), float(b), float(c)) for a, b, c in zip(t, lo, la)]


def run_argo(a):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from coho.models.schism.postprocess.argo_plots import (
        VAR_META, _interp_profile, _compute_profile_metrics, _depth_pos)

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    colors = plt.get_cmap("tab10").colors
    max_depth = a.max_depth
    for var in a.argo_vars:
        meta = VAR_META[var]
        got = [_argo_ds(root, p, var) for p in pids]
        if any(ds is None for ds, _ in got):
            miss = [f"M{p}" for p, (ds, _) in zip(pids, got) if ds is None]
            print(f"  {var}: no collocated file for {', '.join(miss)}; skipped")
            continue
        keys = [_argo_keys(ds) for ds, _ in got]
        common = set(keys[0]).intersection(*map(set, keys[1:]))
        if not common:
            print(f"  {var}: no profile common to all runs; skipped")
            continue
        order = sorted(common)
        sel = []
        for k in keys:
            pos = {}
            for i, key in enumerate(k):
                pos.setdefault(key, i)
            sel.append([pos[key] for key in order])
        print(f"  {var}: " + ", ".join(
            f"M{p} {len(k)}" for p, k in zip(pids, keys))
            + f" profiles; {len(order)} common to all runs used")

        ds0 = got[0][0]
        obs = ds0[meta["obs_var"]].values[sel[0]]
        dep = _depth_pos(ds0["depth"].values[sel[0]])
        mods, deps = [], []
        for (ds, _), s_ in zip(got, sel):
            mods.append(ds[meta["mod_var"]].values[s_])
            deps.append(_depth_pos(ds["depth"].values[s_]))

        step = 5.0
        zc = np.arange(0, max_depth + step, step)
        obs_i = np.array([_interp_profile(dep[i], obs[i], zc)
                          for i in range(len(order))])
        stats = []
        for m, d in zip(mods, deps):
            mod_i = np.array([_interp_profile(d[i], m[i], zc)
                              for i in range(len(order))])
            err = mod_i - obs_i
            stats.append({"mod_i": mod_i,
                          "bias": np.nanmean(err, axis=0),
                          "std": np.nanstd(err, axis=0),
                          "rmse": np.sqrt(np.nanmean(err ** 2, axis=0)),
                          "n": np.sum(~np.isnan(err), axis=0)})

        # ---- profile matrix --------------------------------------------------
        ok = obs[(~np.isnan(obs)) & (dep <= max_depth)]
        xlo, xhi = (np.percentile(ok, 1), np.percentile(ok, 99)) if ok.size \
            else (None, None)
        fig, axs = plt.subplots(2, 2, figsize=(12, 10), sharey=True,
                                constrained_layout=True)
        ax_o, ax_m, ax_b, ax_r = axs.flat
        lines = []
        for i in range(len(order)):
            mk = ~np.isnan(obs[i]) & (dep[i] <= max_depth)
            if mk.sum() >= 2:
                lines.append(np.column_stack((obs[i][mk], dep[i][mk])))
        ax_o.add_collection(LineCollection(lines, colors="gray", alpha=0.15,
                                           linewidths=0.8))
        obs_mean = np.nanmean(obs_i, axis=0)
        ax_o.plot(obs_mean, zc, color="k", lw=2, label="Argo mean")
        ax_o.set_title(f"Argo Observations (n = {len(lines)})",
                       fontweight="bold")
        ax_m.plot(obs_mean, zc, color="k", lw=2, ls="--", label="Argo mean")
        for k, st in enumerate(stats):
            c = colors[k % 10]
            ax_m.plot(np.nanmean(st["mod_i"], axis=0), zc, color=c, lw=2,
                      label=labels[k])
            has = st["n"] > 0
            ax_b.plot(st["bias"][has], zc[has], color=c, lw=2, label=labels[k])
            ax_b.fill_betweenx(zc[has], (st["bias"] - st["std"])[has],
                               (st["bias"] + st["std"])[has], color=c,
                               alpha=0.08)
            ax_r.plot(st["rmse"][has], zc[has], color=c, lw=2, label=labels[k])
        ax_m.set_title("Mean profile: models vs Argo", fontweight="bold")
        ax_b.axvline(0, color="k", lw=1.2)
        ax_b.set_title("Mean Bias (Model - Obs), shading +-1 std",
                       fontweight="bold")
        ax_r.set_title("RMSE", fontweight="bold")
        unit = meta["unit"]
        for ax, xl in ((ax_o, f"{meta['label']} ({unit})"),
                       (ax_m, f"{meta['label']} ({unit})"),
                       (ax_b, f"Bias ({unit})"), (ax_r, f"RMSE ({unit})")):
            ax.set_xlabel(xl)
            ax.grid(True, ls="--", alpha=0.4)
            ax.legend(loc="lower right", fontsize=9)
        if xlo is not None:
            ax_o.set_xlim(xlo, xhi)
            ax_m.set_xlim(xlo, xhi)
        ax_r.set_xlim(left=0)
        for ax in (ax_o, ax_b):
            ax.set_ylabel("Depth (m)")
        ax_o.set_ylim(max_depth, 0)
        for ax, letter in zip(axs.flat, "abcd"):
            ax.text(0.04, 0.97, f"{letter})", transform=ax.transAxes,
                    va="top", fontweight="bold", fontsize=13,
                    bbox=dict(facecolor="white", alpha=0.85, edgecolor="none"))
        fig.suptitle(f"SCHISM vs Argo - {meta['label']}  |  Depth <= "
                     f"{max_depth:.0f} m  |  {len(order)} common profiles",
                     fontweight="bold")
        f = out / f"argo_profiles_{var}.jpg"
        fig.savefig(f, dpi=a.dpi, format="jpeg", pil_kwargs={"quality": 90})
        plt.close(fig)
        print(f"  Written: {f}")

        # ---- skill histograms -------------------------------------------------
        per = []
        for m, d in zip(mods, deps):
            r2, bias, rmse, _ = _compute_profile_metrics(obs, m, d, max_depth)
            per.append((np.array(r2, float), np.array(bias, float),
                        np.array(rmse, float)))
        allb = np.concatenate([p_[1] for p_ in per])
        allr = np.concatenate([p_[2] for p_ in per])
        bl = float(np.ceil(np.nanpercentile(np.abs(allb), 99) / 0.5) * 0.5) \
            if allb.size else 1.0
        rl = float(np.ceil(np.nanpercentile(allr, 99) / 0.5) * 0.5) \
            if allr.size else 1.0
        fig, axs = plt.subplots(1, 3, figsize=(16, 5), constrained_layout=True)
        for j, (title, rng) in enumerate((("R$^2$ (Pearson)", (0, 1)),
                                          (f"Mean Bias ({unit})",
                                           (-max(bl, 0.1), max(bl, 0.1))),
                                          (f"RMSE ({unit})",
                                           (0, max(rl, 0.1))))):
            ax = axs[j]
            for k, p_ in enumerate(per):
                v = p_[j][np.isfinite(p_[j])]
                if not v.size:
                    continue
                c = colors[k % 10]
                ax.hist(v, bins=40, range=rng, histtype="step", lw=1.8,
                        color=c, label=f"{labels[k]}  median {np.median(v):.2f}")
                ax.axvline(np.median(v), color=c, ls="--", lw=1.4)
            ax.set_xlim(rng)
            ax.set_xlabel(title, fontweight="bold")
            ax.set_ylabel("Number of profiles")
            ax.grid(True, ls="--", alpha=0.5)
            ax.legend(fontsize=9)
            ax.text(0.04, 0.97, f"{'abc'[j]})", transform=ax.transAxes,
                    va="top", fontweight="bold", fontsize=13)
        fig.suptitle(f"{meta['label']} profile skill  |  Depth <= "
                     f"{max_depth:.0f} m  |  {len(order)} common profiles",
                     fontweight="bold")
        f = out / f"argo_skill_histograms_{var}.jpg"
        fig.savefig(f, dpi=a.dpi, format="jpeg", pil_kwargs={"quality": 90})
        plt.close(fig)
        print(f"  Written: {f}")
        for ds, _ in got:
            ds.close()


# =============================================================================
# CLI
# =============================================================================

# =============================================================================
# boundary
# =============================================================================

def _unit_xyz(lon, lat):
    import numpy as np
    lo, la = np.radians(lon), np.radians(lat)
    return np.column_stack((np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo),
                            np.sin(la)))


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

    fig, ax = plt.subplots(1, 2, figsize=(14, 5), sharex=True)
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
    fig.savefig(out / "boundary_w_profile.png", dpi=a.dpi)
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
    fig.savefig(out / "boundary_w_maps.png", dpi=a.dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"\n  wrote {out}/boundary_w_profile.png, boundary_w_maps.png, "
          f"boundary_w.csv")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("maps", "timeseries", "fixmaps", "argo", "boundary"):
        p = sub.add_parser(name)
        p.add_argument("--root", required=True,
                       help="folder holding the M{id} projects")
        p.add_argument("--runs", nargs="+", required=True,
                       help="project ids, panel order (row by row)")
        p.add_argument("--labels", nargs="+",
                       help="one label per run (default M{id})")
        p.add_argument("--out", required=True, help="output folder")
        if name in ("maps", "timeseries", "boundary"):
            p.add_argument("--start", help="YYYY-MM-DD (default: whole run)")
            p.add_argument("--end", help="YYYY-MM-DD, inclusive")
    m = sub.choices["maps"]
    m.add_argument("--vars", nargs="+",
                   help="variables (default: elevation, depthAverageVelX/Y); "
                        "others from the first run's plot_outputs_vars")
    m.add_argument("--range", nargs="+",
                   help="colour range overrides, NAME=LO,HI")
    m.add_argument("--max-mb", type=float, default=None,
                   help="largest GIF size: frames are thinned evenly to fit")
    m.add_argument("--every-hours", type=int, default=None,
                   help="frame cadence (default plot_outputs_every_hours)")
    m.add_argument("--elev-lim", type=float, default=1.5,
                   help="water level colour range +- (m)")
    m.add_argument("--vel-lim", type=float, default=0.5,
                   help="velocity colour range +- (m/s)")
    m.add_argument("--no-zoom", action="store_true",
                   help="only the whole mesh, not the plot_zooms boxes")
    m.add_argument("--workers", type=int, default=8)
    m.add_argument("--dpi", type=int, default=110)
    m.add_argument("--fps", type=int, default=4)
    t = sub.choices["timeseries"]
    t.add_argument("--resample", default="1h",
                   help="interval for the skill metrics")
    t.add_argument("--ts-vars", nargs="+", default=["wl", "temp"],
                   choices=sorted(TS_VARS), help="variables (default both)")
    t.add_argument("--ylim", default="global", choices=["global", "auto"],
                   help="global: one y range per variable over all stations "
                        "(as station_skill); auto: per figure")
    t.add_argument("--legend", nargs="+", default=["temp=lower left"],
                   help="legend position per variable, e.g. 'temp=lower left' "
                        "'wl=upper right' (default: temp lower left, wl upper "
                        "left)")
    t.add_argument("--yrange", nargs="+",
                   help="fixed y range per variable, e.g. temp=0,20 wl=-3,3 "
                        "(overrides --ylim for that variable)")
    f = sub.choices["fixmaps"]
    f.add_argument("--panel-width", type=float, default=7.0,
                   help="width of one panel (inches)")
    f.add_argument("--dpi", type=int, default=130)
    g = sub.choices["argo"]
    g.add_argument("--argo-vars", nargs="+", default=["temperature", "salinity"],
                   choices=["temperature", "salinity"])
    g.add_argument("--max-depth", type=float, default=300.0,
                   help="deepest level in the plots and skill (m)")
    g.add_argument("--dpi", type=int, default=150)
    b = sub.choices["boundary"]
    b.add_argument("--var", default="verticalVelocity",
                   help="3D output variable (file prefix = variable name)")
    b.add_argument("--skip-days", type=float, default=1.0,
                   help="spin-up left out when --start is not given")
    b.add_argument("--max-km", type=float, default=30.0,
                   help="farthest distance from the open boundary")
    b.add_argument("--bin-km", type=float, default=1.0)
    b.add_argument("--near-km", type=float, default=2.0,
                   help="'near the boundary' band for the summary table")
    b.add_argument("--far-km", type=float, nargs=2, default=(15.0, 30.0),
                   help="reference band for the summary table")
    b.add_argument("--dpi", type=int, default=130)
    a = ap.parse_args(argv)
    if a.labels and len(a.labels) != len(a.runs):
        ap.error("--labels needs one label per run")
    if a.cmd == "timeseries":
        a.legend_loc = {}
        for r in a.legend:
            k, _, v = r.partition("=")
            if k not in TS_VARS or not v:
                ap.error(f"--legend {r}: use VAR=POSITION, e.g. 'temp=lower left'")
            a.legend_loc[k] = v
    {"maps": run_maps, "timeseries": run_timeseries,
     "fixmaps": run_fixmaps, "argo": run_argo,
     "boundary": run_boundary}[a.cmd](a)


if __name__ == "__main__":
    main()
