"""compare mode `maps`: compare_runs mode maps"""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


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
    if list(names) == ["all"]:
        names = list(entries)
        if not names:
            sys.exit("ERROR: --vars all: the first run's postprocess.yaml has "
                     "no plot_outputs_vars")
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
        elif n in WAVE_MAP_DEFAULTS:
            lab, cm, lo, hi = WAVE_MAP_DEFAULTS[n]
            specs[n] = {"label": lab, "cmap": cm, "vmin": lo, "vmax": hi,
                        "prefix": "out2d", "layer": None}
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


# Wave fields of a UFS SCHISM+WW3 run are in WW3's own gridded output
# (R{id}_<group>/YYYYMMDD.HHMMSS.out_grd.ww3.nc, one time per file, WW3 node
# order = hgrid node order): new I/O (WWM) name -> (WW3 name, transform).
WW3_FIELD = {
    "sigWaveHeight":       ("HS",  None),
    "meanWavePeriod":      ("T01", None),
    "zeroDowncrossPeriod": ("T02", None),
    "meanWaveDirection":   ("THM", "deg"),
    "peakPeriod":          ("FP0", "inv"),
}


# Values above which nodes are marked (magenta) in maps, to make unrealistic
# values visible beyond the colour range (--highlight VAR=THRESHOLD, or none).
# Cell-mean sea-ice thickness above 10 m is not real ice (M15 "ice factory").
HIGHLIGHT_DEFAULTS = {"iceTracer_1": 10.0}


# Colour ranges used when the first run's postprocess.yaml has no entry for
# a wave field (e.g. a WW3 run listed first).
WAVE_MAP_DEFAULTS = {
    "sigWaveHeight":     ("Significant wave height (m)", "jet", 0.0, 6.0),
    "meanWavePeriod":    ("Mean wave period TM01 (s)", "viridis", 0.0, 14.0),
    "meanWaveDirection": ("Mean wave direction (deg, from)", "twilight", 0.0, 360.0),
    "peakPeriod":        ("Peak period (s)", "viridis", 0.0, 20.0),
}


def _ww3_index(root: Path, pid: str) -> dict:
    """{datetime64[s]: path} of the WW3 gridded output files of a run (empty
    for runs without WW3)."""
    import numpy as np
    out = {}
    for rdir in sorted((_mdir(root, pid) / f"R{pid}").glob(f"R{pid}_*")):
        for f in sorted(rdir.glob("*.out_grd.ww3.nc")):
            d, h = f.name.split(".")[:2]
            try:
                tt = np.datetime64(f"{d[:4]}-{d[4:6]}-{d[6:8]}T"
                                   f"{h[:2]}:{h[2:4]}:{h[4:6]}", "s")
            except ValueError:
                continue
            out.setdefault(tt, str(f))
    return out


def _read_ww3(path, var):
    """One WW3 gridded field at all nodes, as the WWM-named variable."""
    import numpy as np
    import netCDF4
    name, how = WW3_FIELD.get(var, (None, None))
    if name is None or path is None:
        return None
    files = _W.setdefault("files", {})
    ds = files.get(path)
    if ds is None:
        if not Path(path).exists():
            return None
        ds = files[path] = netCDF4.Dataset(path)
    if name not in ds.variables:
        return None
    v = np.ma.filled(ds.variables[name][:], np.nan).astype("f8").ravel()
    v[v < -900] = np.nan
    if how == "deg":
        v = np.degrees(v) % 360.0 if np.nanmax(np.abs(v)) <= 6.5 else v % 360.0
    elif how == "inv":
        with np.errstate(divide="ignore", invalid="ignore"):
            v = np.where(v > 0, 1.0 / v, np.nan)
    return v


# Ice fields of a UFS SCHISM+CICE run are in CICE's daily history
# (R{id}_<group>/history/iceh.YYYY-MM-DD.nc) on the regular lon/lat grid of
# gen_cice_grid (fix/cice/grid_cice.nc); every SCHISM node takes the value of
# the CICE cell that contains it (as compare_seaice). MICE name -> CICE names
# (first one present is used).
CICE_FIELD = {
    "iceTracer_2":  ("aice",),            # concentration
    "iceTracer_1":  ("hi", "vice"),       # cell-mean ice thickness (m)
    "iceTracer_3":  ("hs", "vsno"),       # cell-mean snow thickness (m)
    "iceVelocityX": ("uvel",),
    "iceVelocityY": ("vvel",),
}


def _cice_setup(root: Path, pid: str, x, y):
    """{'files': {date: path}, 'idx': CICE cell of every node (-1 outside)}
    for a CICE run, or {} for other runs."""
    import numpy as np
    import netCDF4
    import datetime as dt
    files = {}
    for rdir in sorted((_mdir(root, pid) / f"R{pid}").glob(f"R{pid}_*")):
        for f in sorted((rdir / "history").glob("iceh.*.nc")):
            try:
                d = dt.date.fromisoformat(f.name.split(".")[1][:10])
            except ValueError:
                continue
            files.setdefault(d, []).append(str(f))
    g = _mdir(root, pid) / "fix" / "cice" / "grid_cice.nc"
    if not files or not g.exists():
        return {}
    with netCDF4.Dataset(str(g)) as nc:
        tlon = np.rad2deg(np.asarray(nc["tlon"][:], "f8"))
        tlat = np.rad2deg(np.asarray(nc["tlat"][:], "f8"))
    ny, nx = tlon.shape
    dlon, dlat = tlon[0, 1] - tlon[0, 0], tlat[1, 0] - tlat[0, 0]
    lon0, lat0 = tlon[0, 0] - dlon / 2, tlat[0, 0] - dlat / 2
    i = np.floor(((np.asarray(x) - lon0) % 360.0) / dlon).astype(np.int64)
    j = np.floor((np.asarray(y) - lat0) / dlat).astype(np.int64)
    inside = (i >= 0) & (i < nx) & (j >= 0) & (j < ny)
    return {"files": files, "idx": np.where(inside, j * nx + i, -1)}


def _read_cice(cice, var, t):
    """Daily-mean CICE field at the SCHISM nodes for the day before time t
    (the day that ends at a 00 UTC frame)."""
    import numpy as np
    import netCDF4
    names = CICE_FIELD.get(var)
    if not names or not cice:
        return None
    day = (np.datetime64(t, "s") - np.timedelta64(12, "h")).astype("datetime64[D]").item()
    fl = cice["files"].get(day)
    if not fl:
        return None
    tot, n = None, 0
    for f in fl:
        with netCDF4.Dataset(f) as nc:
            name = next((v for v in names if v in nc.variables), None)
            if name is None:
                return None
            a = np.ma.filled(nc[name][:].astype("f8"), np.nan)
        a = a.reshape(-1, a.shape[-2], a.shape[-1])
        for k in range(a.shape[0]):
            tot = a[k] if tot is None else tot + a[k]
            n += 1
    field = (tot / n).ravel()
    field[np.abs(field) > 1e20] = np.nan
    if var == "iceTracer_2":
        field[(field < 0) | (field > 1.0001)] = np.nan
    idx = cice["idx"]
    return np.where(idx >= 0, field[np.clip(idx, 0, None)], np.nan)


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
        ww3 = (_W.get("ww3") or [{}] * n)[r]
        cice = (_W.get("cice") or [{}] * n)[r]
        if ww3 and var in WW3_FIELD:
            vals = _read_ww3(ww3.get(np.datetime64(t, "s")), var)
        elif cice and var in CICE_FIELD:
            vals = _read_cice(cice, var, t)
        else:
            vals = _read(_var_path(path, sp["prefix"]), var, idx, sp["layer"])
        if vals is not None and len(sel):
            dry = _read(path, "dryFlagElement", idx)
            mask = (pc.expand_elem_values(dry, m["is_tri"])[sel] > 0.5
                    if dry is not None else np.zeros(len(sel), bool))
            tri.set_mask(mask)
            pcm = ax.tripcolor(tri, vals[:len(m["x"])], shading="flat",
                               cmap=sp["cmap"], vmin=vmin, vmax=vmax,
                               rasterized=True)
            thr = sp.get("highlight")
            if thr is not None:
                v = vals[:len(m["x"])]
                inb = ((m["x"] >= x0) & (m["x"] <= x1)
                       & (m["y"] >= y0) & (m["y"] <= y1))
                hit = np.flatnonzero(inb & (v > thr))
                if hit.size:
                    ax.scatter(m["x"][hit], m["y"][hit], s=16, c="magenta",
                               edgecolors="k", linewidths=0.3, zorder=6)
                vmx = np.nanmax(np.where(inb, v, np.nan)) if inb.any() else np.nan
                ax.text(0.01, 0.01, f"{hit.size} nodes > {thr:g} (magenta), "
                        f"max {vmx:.1f}", transform=ax.transAxes, fontsize=8,
                        va="bottom", zorder=7,
                        bbox=dict(fc="white", ec="0.4", alpha=0.85, pad=2))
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

    print(f"Indexing output stacks of {', '.join('M' + p for p in pids)}...")
    index = [_stack_times(root, p) for p in pids]
    for p, ix in zip(pids, index):
        if not ix:
            sys.exit(f"ERROR: no out2d_*.nc or schout_*.nc under "
                     f"{_mdir(root, p)}/R{p}")
        io = "old I/O" if _is_oldio(next(iter(ix.values()))[0]) else "new I/O"
        print(f"  M{p}: {len(ix)} output times ({io}), "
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
    a.workers = _cap_workers(a.workers, [len(m[3].triangles) for m in meshes])
    extents = _extents([{"x": m[0], "y": m[1]} for m in meshes], zooms, pad)
    specs = _var_specs(a.vars or list(MAP_VARS), pp, a)
    _W["ww3"] = [_ww3_index(root, p) for p in pids]
    hl = dict(HIGHLIGHT_DEFAULTS)
    for h in a.highlight or []:
        if h.lower() == "none":
            hl = {}
            continue
        k, _, v = h.partition("=")
        try:
            hl[k] = float(v)
        except ValueError:
            sys.exit(f"ERROR: --highlight {h}: use VAR=THRESHOLD or none")
    for v, thr in hl.items():
        if v in specs:
            specs[v]["highlight"] = thr
            print(f"  {v}: nodes above {thr:g} marked in magenta")
    _W["cice"] = [_cice_setup(root, p, m[0], m[1]) for p, m in zip(pids, meshes)]
    for p, c in zip(pids, _W["cice"]):
        if c:
            print(f"  M{p}: CICE run, ice fields from {len(c['files'])} days of "
                  f"history/iceh.*.nc (node -> CICE cell, "
                  f"{int((c['idx'] >= 0).sum())} nodes inside the CICE grid)")
    for p, w in zip(pids, _W["ww3"]):
        if w:
            print(f"  M{p}: WW3 run, wave fields from {len(w)} "
                  f"*.out_grd.ww3.nc files")
    if any(_W["ww3"]) and a.vars == ["all"]:
        for v, (lab, cm, lo, hi) in WAVE_MAP_DEFAULTS.items():
            if v not in specs:
                specs[v] = {"label": lab, "cmap": cm, "vmin": lo, "vmax": hi,
                            "prefix": "out2d", "layer": None}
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
