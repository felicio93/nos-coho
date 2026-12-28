#!/usr/bin/env python3
"""
utils/compare_runs.py
=====================
Side-by-side summary of several finished SCHISM runs (new I/O out2d, or
old I/O schout of UFS runs) on the same area, e.g. the 2D Norton Sound runs M31-M34.

    maps        one GIF per variable with one panel per run (2 x 2 for four
                runs), for the whole mesh and for each plot_zooms box of the
                first run's postprocess.yaml. Dry elements (dryFlagElement)
                are blank. Default variables: water level and depth-averaged
                U and V; --vars takes any plot_outputs_vars entry of the first
                run's postprocess.yaml (3D ones at their layer, e.g. surface
                temperature), with its colour range unless --range is given.
                --vars all: every plot_outputs_vars entry (as plot_outputs).
                --highlight VAR=THRESHOLD marks nodes above the value in
                magenta with their count and maximum (default: ice thickness
                iceTracer_1 above 10 m).
                Wave fields (sigWaveHeight, meanWavePeriod, meanWaveDirection,
                peakPeriod) of a UFS SCHISM+WW3 run are read from WW3's
                *.out_grd.ww3.nc (same node order as the hgrid); with --vars
                all they are added when a run has WW3 output. Ice fields of a
                UFS SCHISM+CICE run (iceTracer_1/2/3, iceVelocityX/Y, the MICE
                names) come from CICE's daily history, each node taking its
                CICE cell (as compare_seaice); list the MICE run first so its
                plot_outputs_vars give the ice entries.
                --max-mb thins the frames of a GIF evenly until it fits.
    timeseries  water level (CO-OPS) and water temperature (CO-OPS and NDBC,
                at the station's sensor depth as in station_skill) at every
                station of the first run's station.in: the observation and
                one line per run, bias / RMSE / R^2 in the legend, one y range
                per variable over all stations, plus a skill CSV per variable.
    sst         model surface temperature against the LEO L3S satellite SST
                (obs/sst_leo of the first run that has it) for every day all
                runs and the satellite share: daily frames (satellite, each
                run, each run minus satellite) as a GIF, the time-mean
                difference map per run, daily / monthly / whole-period skill
                (bias, RMSE, r over the satellite pixels inside the mesh) as
                CSV, and a daily skill timeseries.
    waves       NDBC wave height, mean period and direction at the wave
                stations of the first run's station.in: observation plus one
                line per run (SCHISM+WWM wwm_sta_*.nc, UFS SCHISM+WW3
                ww3.*_tab.nc), bias / RMSE / R^2 in the legend (direction:
                wrapped differences, circular R^2), wave_skill.csv.
    altimetry   satellite Hs against every run on the collocations all runs
                share (P{id}_collocate_altimetry, each run's plot filters):
                scatter per run, skill table (common and own points), monthly
                skill, bias by observed Hs, mean-difference maps.
    seaice      sea-ice concentration of every run against NOAA/NSIDC on the
                days all runs share, from each run's compare_seaice
                (MICE or CICE): extent, IIEE, bias, RMSE timeseries, summary
                and monthly tables, side-by-side GIFs of the daily maps and of
                model - NSIDC.
    icesat2     sea-ice total freeboard against ICESat-2 ATL10 along-track bins
                on the bins all runs share (each run's collocate_icesat2):
                skill table (common bins and each run's own), scatter per
                run, error by observed freeboard, monthly skill, and maps of
                the mean difference (longitudes as the first run's
                domain.yaml lon_reference).
    gliders     glider temperature and salinity (depth bins as 3D points) against
                every run on the points all runs share (each run's
                collocate_gliders): skill per variable and depth band,
                scatter per run, error by depth.
    coldpool    bottom temperature on the shelf (each run's cold_pool): the area
                colder than each threshold over time, one line per run, with
                its maximum and date; skill against the bottom temperature
                observations on the stations all runs share (per group, and
                the share of stations below each threshold); a scatter per
                run; the summer-mean maps side by side.
    tides       tidal constituents of the runs (each run's tidal_analysis) at the
                CO-OPS stations all runs share: summary per run and constituent
                (amplitude, phase and complex error against the observations
                and NOAA's constants), error bar charts, per-station amplitude
                and phase of --constituents, the runs' maps side by side.
    geostrophy  surface geostrophic currents of the runs against altimetry (each
                run's compare_geostrophy): summaries side by side, daily skill
                and the current across each section with one line per run, the
                mean, EKE and skill maps stacked.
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
    python utils/compare_runs.py sst --root $R --runs 10 13 --out DIR --workers 16
    python utils/compare_runs.py fixmaps --root $R --runs 70 71 72 74 --out DIR
    python utils/compare_runs.py argo --root $R --runs 70 71 72 74 --out DIR
    python utils/compare_runs.py boundary --root $R --runs 37 38 39 --out DIR

Run directories are found as $R/M{id}/R{id}/R{id}_*/outputs; observations
in $R/M{id}/obs/coops of the first run that has them. The project configs
are not loaded (only postprocess.yaml is read, for the zoom boxes, padding
and cadence), so this works for projects made before modelsetup.yaml.
The frames are drawn in parallel (--workers); run "maps" and "sst" on a
compute node. Each worker holds every run's mesh and draws all of its
triangles (~1.7 KB per triangle and run: ~12 GB for two runs of a 3.6 M
element mesh), so --workers is lowered automatically to what fits in the
job's memory (SLURM allocation, else the node's available memory).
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


def _is_oldio(path) -> bool:
    return Path(path).name.startswith("schout_")


def _var_path(out2d_path: str, prefix: str) -> str:
    """The <prefix>_N.nc next to out2d_N.nc (same stack number); old I/O
    keeps every variable in schout_N.nc."""
    if prefix == "out2d" or _is_oldio(out2d_path):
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
    """{datetime64[s]: (out2d or schout path, time index)} over all run
    groups; the first group wins where groups overlap. Old I/O runs (UFS,
    combined schout_N.nc) are indexed by their schout stacks."""
    import numpy as np
    import xarray as xr
    index = {}
    for rdir in _run_dirs(root, pid):
        stacks = (pc.list_output_stacks(rdir / "outputs", "out2d")
                  or pc.list_oldio_stacks(rdir / "outputs"))
        for nc in stacks:
            with xr.open_dataset(str(nc), drop_variables=pc.SAFE_DROP) as ds:
                times = ds["time"].values.astype("datetime64[s]")
            for i, t in enumerate(times):
                index.setdefault(np.datetime64(t, "s"), (str(nc), i))
    return index


# =============================================================================
# Memory: how many workers fit
# =============================================================================

# Bytes per triangle drawn by one worker (matplotlib tripcolor + the meshes it
# keeps), measured on Gaea C6: 32 workers x 2 runs x 3.6 M triangles used
# 376 GB (~1.6 KB per triangle and run); rounded up.
_BYTES_PER_TRI = 1700


def _available_bytes():
    """Memory this job may use: the SLURM allocation if one is set, else what
    the node has available."""
    import os
    lim = []
    for k in ("SLURM_MEM_PER_NODE",):
        v = os.environ.get(k, "")
        if v.isdigit() and int(v) > 0:
            lim.append(int(v) * 1024 ** 2)
    v = os.environ.get("SLURM_MEM_PER_CPU", "")
    n = os.environ.get("SLURM_CPUS_ON_NODE", "")
    if v.isdigit() and n.isdigit() and int(v) > 0:
        lim.append(int(v) * int(n) * 1024 ** 2)
    try:
        for line in open("/proc/meminfo"):
            if line.startswith("MemAvailable:"):
                lim.append(int(line.split()[1]) * 1024)
                break
    except OSError:
        pass
    return min(lim) if lim else None


def _cap_workers(requested, ntris, extra_gb=0.0):
    """requested, lowered so that the workers fit in this job's memory
    (85 %, after the parent process): each worker holds every run's mesh and
    draws all of its triangles."""
    avail = _available_bytes()
    if not avail or requested <= 1:
        return requested
    per = _BYTES_PER_TRI * sum(ntris) + extra_gb * 1024 ** 3
    parent = 0.5 * per
    fit = max(1, int((0.85 * avail - parent) // per))
    gb = 1024 ** 3
    if fit < requested:
        print(f"  NOTE: using {fit} worker(s) instead of {requested}: "
              f"~{per / gb:.1f} GB each, {avail / gb:.0f} GB available")
        return fit
    print(f"  memory: {requested} worker(s) x ~{per / gb:.1f} GB "
          f"of {avail / gb:.0f} GB available")
    return requested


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


# New I/O names of the dry flags -> old I/O (schout) names; same convention
# (1 = dry).
_OLDIO_EXTRA = {"dryFlagElement": "wetdry_elem", "dryFlagNode": "wetdry_node"}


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


def _read(path, var, idx, layer=None):
    """One time of a variable at all nodes (or elements): the given level of
    a 3D variable (layer, default surface), and for old I/O the new I/O name
    is mapped to the schout one (vector components from the 'two' axis)."""
    import numpy as np
    import netCDF4
    files = _W.setdefault("files", {})
    ds = files.get(path)
    if ds is None:
        if not Path(path).exists():
            return None
        ds = files[path] = netCDF4.Dataset(path)
    comp = None
    if _is_oldio(path):
        comp = pc.VECTOR_COMPONENT.get(var)
        var = _OLDIO_EXTRA.get(var) or pc.NEW_TO_OLD_IO_VAR.get(var, var)
    if var not in ds.variables:
        return None
    v = ds.variables[var]
    sl = [idx]
    for dim in v.dimensions[1:]:
        if "vgrid" in dim.lower() or "layer" in dim.lower():
            sl.append(-1 if layer is None else layer)
        elif dim == "two":
            sl.append(0 if comp is None else comp)
        else:
            sl.append(slice(None))
    return np.ma.filled(v[tuple(sl)], np.nan).astype("f8")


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
# sst
# =============================================================================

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
        _sst_frame(day, sat, models, diffs, rows, labels, a, frame)
    return day, rows, diffs


def _sst_frame(day, sat, models, diffs, rows, labels, a, out_jpg):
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
# waves: NDBC wave stations
# =============================================================================

# token, NDBC column, label, unit, circular
WAVE_TS = {
    "hs":   ("HS",   "WVHT", "Significant wave height", "m",   False),
    "tm01": ("TM01", "APD",  "Mean wave period (TM01 / APD)", "s", False),
    "dm":   ("DM",   "MWD",  "Mean wave direction (from)", "deg", True),
}
_WWM_STA_VAR = {"HS": "HS", "TM01": "TM01", "DM": "DM"}
_WW3_STA_VAR = {"HS": "hs", "TM01": "tr", "DM": "th1m"}


def _wave_kind(root: Path, pid: str):
    """'wwm' (wwm_sta_*.nc), 'ww3' (ww3.*_tab.nc) or None."""
    for rdir in sorted((_mdir(root, pid) / f"R{pid}").glob(f"R{pid}_*")):
        if next(rdir.glob("wwm_sta_*.nc"), None):
            return "wwm"
        if next(rdir.glob("ww3.*_tab.nc"), None):
            return "ww3"
    return None


def _wave_sta(root: Path, pid: str, kind: str, sid: str, tok: str):
    """Model wave series at station sid over all run groups (pd.Series)."""
    import numpy as np
    import pandas as pd
    import netCDF4
    rdirs = sorted((_mdir(root, pid) / f"R{pid}").glob(f"R{pid}_*"))
    parts = []
    if kind == "wwm":
        from coho.models.schism_wwm.postprocess.wave_skill import (
            _parse_nouts, _mjd_to_datetime64)
        col = None
        for rdir in rdirs:
            f = rdir / "wwminput.nml"
            if f.exists():
                names = _parse_nouts(f)
                if names:
                    col = {n: i for i, n in enumerate(names)}.get(sid)
                    break
        if col is None:
            return None
        var = _WWM_STA_VAR[tok]
        for rdir in rdirs:
            for f in sorted(rdir.glob("wwm_sta_*.nc"),
                            key=lambda q: int(q.stem.split("_")[-1])):
                with netCDF4.Dataset(str(f)) as ds:
                    if var not in ds.variables:
                        continue
                    tt = _mjd_to_datetime64(np.asarray(ds["ocean_time"][:], "f8"))
                    vv = np.ma.filled(ds[var][:, col], np.nan).astype("f8")
                vv[vv < -900] = np.nan
                parts.append(pd.Series(vv, index=pd.to_datetime(tt)))
    elif kind == "ww3":
        var = _WW3_STA_VAR[tok]
        for rdir in rdirs:
            for f in sorted(rdir.glob("ww3.*_tab.nc")):
                with netCDF4.Dataset(str(f)) as ds:
                    if var not in ds.variables:
                        continue
                    names = [str(s).strip() for s in
                             netCDF4.chartostring(ds["station_name"][:])]
                    if sid not in names:
                        continue
                    k = names.index(sid)
                    tv = ds["time"]
                    tt = netCDF4.num2date(tv[:], tv.units,
                                          only_use_cftime_datetimes=False,
                                          only_use_python_datetimes=True)
                    vv = np.ma.filled(ds[var][:, k], np.nan).astype("f8")
                vv[np.abs(vv) > 1e30] = np.nan
                parts.append(pd.Series(vv, index=pd.to_datetime(tt)))
    if not parts:
        return None
    s = pd.concat(parts).sort_index()
    return s[~s.index.duplicated(keep="first")]


def run_waves(a):
    """NDBC wave height, period and direction at the wave stations of the
    first run's station.in: observation plus one line per run (SCHISM+WWM
    wwm_sta_*.nc or UFS SCHISM+WW3 ww3.*_tab.nc), bias / RMSE / R^2 in the
    legend (direction: wrapped differences, circular correlation)."""
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates
    from coho.core.station_parser import parse_station_in
    from coho.models.schism_wwm.postprocess.wave_skill import (
        _load_ndbc_wave_var, _metrics)

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    kinds = [_wave_kind(root, p) for p in pids]
    for p, k in zip(pids, kinds):
        print(f"  M{p}: wave stations from "
              f"{ {'wwm': 'wwm_sta_*.nc (WWM)', 'ww3': 'ww3.*_tab.nc (WW3)'}.get(k, 'NONE (no wave station output)') }")
    stas = parse_station_in(_mdir(root, pids[0]) / "fix" / "station.in")
    colors = plt.get_cmap("tab10").colors
    rows = []
    for var in a.wave_vars:
        tok, col, vlabel, unit, circ = WAVE_TS[var]
        toks = {tok, "TM02"} if tok == "TM01" else {tok}
        sids, names = [], {}
        for s in stas:
            if (s["source"] == "NDBC" and s["station_id"] not in sids
                    and toks & {v.upper() for v in s["vars"]}):
                sids.append(s["station_id"])
                names[s["station_id"]] = s.get("name", s["station_id"])
        print(f"\n{vlabel}: {len(sids)} NDBC station(s) in M{pids[0]}'s station.in")
        series = []
        for sid in sids:
            mods = [None if k is None else _wave_sta(root, p, k, sid, tok)
                    for p, k in zip(pids, kinds)]
            have = [m for m in mods if m is not None and m.notna().any()]
            if not have:
                print(f"  {sid}: no model output, skipped")
                continue
            t0 = pd.Timestamp(a.start) if a.start else min(m.index[0] for m in have)
            t1 = (pd.Timestamp(a.end) + pd.Timedelta(days=1)) if a.end else \
                max(m.index[-1] for m in have)
            obs = None
            for p in pids:
                o = _load_ndbc_wave_var({"project_dir": str(root), "project_id": p},
                                        sid, col, str(t0.date()), str(t1.date()))
                if len(o):
                    obs = o.loc[t0:t1]
                    break
            series.append((sid, obs, mods, t0, t1))
        if circ:
            ylim = (0, 360)
        else:
            vals = [s[1].values for s in series if s[1] is not None] + \
                [m.loc[s[3]:s[4]].dropna().values for s in series for m in s[2]
                 if m is not None]
            vals = np.concatenate(vals) if vals else np.array([1.0])
            ylim = (0, float(np.nanpercentile(vals, 99.8)) * 1.08)
        for sid, obs, mods, t0, t1 in series:
            fig, ax = plt.subplots(figsize=(15, 4.5), constrained_layout=True)
            if obs is not None:
                if circ:
                    ax.plot(obs.index, obs.values, "k.", ms=2, label="Observed")
                else:
                    ax.plot(obs.index, obs.values, color="k", lw=1.1, label="Observed")
            for k, (p, lab, m) in enumerate(zip(pids, labels, mods)):
                if m is None:
                    continue
                m = m.loc[t0:t1]
                txt = lab
                if obs is not None and len(obs):
                    got = _metrics(obs, m.dropna(), a.resample, circular=circ)
                    if got:
                        n, mobs, bias, rmse, r2 = got
                        txt += (f"  (bias {bias:+.2f}, RMSE {rmse:.2f} {unit}, "
                                f"R$^2$ {r2:.2f})")
                        rows.append({"variable": var, "station_id": sid,
                                     "name": names[sid], "run": f"M{p}",
                                     "label": lab, "n": n, "mean_obs": mobs,
                                     "bias": bias, "rmse": rmse, "r2": r2})
                if circ:
                    ax.plot(m.index, m.values, ".", ms=1.5, color=colors[k % 10],
                            label=txt)
                else:
                    ax.plot(m.index, m.values, lw=0.8, alpha=0.9,
                            color=colors[k % 10], label=txt)
            ax.set_xlim(t0, t1)
            ax.set_ylim(*ylim)
            ax.set_ylabel(f"{vlabel} ({unit})")
            ax.set_title(f"{names[sid]} ({sid}, NDBC): {vlabel.lower()}, "
                         f"observed vs models"
                         + ("" if obs is not None else "  [no observations]"),
                         fontsize=11, fontweight="bold")
            ax.grid(True, ls="--", color="gray", lw=0.5)
            ax.legend(loc="upper left", fontsize=9, markerscale=4)
            loc = mdates.AutoDateLocator()
            ax.xaxis.set_major_locator(loc)
            ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))
            f = out / f"wave_{var}_{sid}.jpg"
            fig.savefig(f, dpi=150)
            plt.close(fig)
            print(f"  Written: {f}" + ("" if obs is not None else "  (no observations)"))
    if rows:
        df = pd.DataFrame(rows)
        f = out / "wave_skill.csv"
        df.to_csv(f, index=False, float_format="%.4f")
        print(f"\n  Written: {f}")
        print("\nWave skill, median over stations (model - obs):")
        med = df.groupby(["variable", "label"], sort=False)[
            ["n", "bias", "rmse", "r2"]].median()
        med["stations"] = df.groupby(["variable", "label"], sort=False).size()
        print(med.round(3).to_string())


# =============================================================================
# altimetry: satellite Hs
# =============================================================================

def run_altimetry(a):
    """Satellite altimeter Hs against every run, on the collocated points all
    runs share (P{id}/P{id}_collocate_altimetry of each run, with the plot
    filters of each run's postprocess.yaml): scatter per run, skill table
    (common points and each run's own), monthly skill, bias by observed Hs
    and maps of the mean difference."""
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from coho.models.schism_wwm.postprocess.altimetry_plots import (
        _load_collocated, _apply_filters, _compute_skill, _model_hs_varname)

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    frames = []
    for p, lab in zip(pids, labels):
        d = _mdir(root, p) / f"P{p}" / f"P{p}_collocate_altimetry"
        ds = _load_collocated(d) if d.exists() else None
        if ds is None:
            sys.exit(f"ERROR: no collocated altimetry for M{p} in {d} "
                     f"(run its collocate_altimetry step first)")
        print(f"M{p} ({lab}):")
        mask = _apply_filters(ds, _postprocess_yaml(root, p))
        tm = pd.to_datetime(np.asarray(ds["time_obs"].values)[mask])
        df = pd.DataFrame({
            "time": tm.round("s"),
            "lon": np.round(np.asarray(ds["lon_obs"].values, "f8")[mask] % 360, 4),
            "lat": np.round(np.asarray(ds["lat_obs"].values, "f8")[mask], 4),
            "source": np.asarray(ds["source_obs"].values)[mask].astype(str),
            "obs": np.asarray(ds["obs_swh_adjusted"].values, "f8")[mask],
            "mod": np.asarray(ds[_model_hs_varname(ds)].values, "f8")[mask]})
        df = df.drop_duplicates(["time", "lon", "lat", "source"])
        if a.start:
            df = df[df["time"] >= pd.Timestamp(a.start)]
        if a.end:
            df = df[df["time"] < pd.Timestamp(a.end) + pd.Timedelta(days=1)]
        frames.append(df)
        ds.close()
    key = ["time", "lon", "lat", "source"]
    common = frames[0][key + ["obs"]]
    for r, df in enumerate(frames):
        common = common.merge(df[key + ["mod"]].rename(columns={"mod": f"mod{r}"}),
                              on=key, how="inner")
    print(f"\n{len(common)} collocated points common to all runs "
          + ", ".join(f"(M{p}: {len(f)})" for p, f in zip(pids, frames)))
    if not len(common):
        sys.exit("ERROR: no collocated point common to all runs")

    rows = []
    for r, (p, lab) in enumerate(zip(pids, labels)):
        for name, o, m in (("common", common["obs"].values, common[f"mod{r}"].values),
                           ("own", frames[r]["obs"].values, frames[r]["mod"].values)):
            sk = _compute_skill(o, m)
            rows.append({"label": lab, "run": f"M{p}", "points": name, "n": sk["n"],
                         "mean_obs": float(np.mean(o)), "bias": sk["bias"],
                         "rmse": sk["rmse"], "si": sk["rmse"] / float(np.mean(o)),
                         "r2": sk["r2"], "slope": sk["a"], "intercept": sk["b"]})
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "altimetry_skill.csv", index=False, float_format="%.4f")
    print("\nAltimetry Hs skill (model - satellite; si = RMSE / mean obs):")
    print(tab.round(3).to_string(index=False))

    common["month"] = common["time"].dt.strftime("%Y-%m")
    mrows = []
    for mo, g in common.groupby("month"):
        for r, lab in enumerate(labels):
            d = g[f"mod{r}"] - g["obs"]
            mrows.append({"month": mo, "label": lab, "n": len(g),
                          "bias": d.mean(), "rmse": float(np.sqrt((d ** 2).mean()))})
    mon = pd.DataFrame(mrows)
    mon.to_csv(out / "altimetry_skill_monthly.csv", index=False, float_format="%.4f")
    print("\nPer month (bias / RMSE, m):")
    print(mon.pivot(index="month", columns="label", values=["bias", "rmse"])
          .round(3).to_string())

    n = len(pids)
    vmax = float(np.nanpercentile(common[["obs"] + [f"mod{r}" for r in range(n)]]
                                  .values, 99.9))
    fig, axes = plt.subplots(1, n, figsize=(5.6 * n + 0.8, 5.4),
                             constrained_layout=True, squeeze=False)
    bins = np.linspace(0, vmax, 120)
    for r, lab in enumerate(labels):
        ax = axes[0, r]
        h = ax.hist2d(common["obs"], common[f"mod{r}"], bins=[bins, bins],
                      cmap="viridis", norm=LogNorm(), cmin=1)
        ax.plot([0, vmax], [0, vmax], "k--", lw=1)
        st = tab[(tab["label"] == lab) & (tab["points"] == "common")].iloc[0]
        ax.plot([0, vmax], [st["intercept"], st["intercept"] + st["slope"] * vmax],
                color="r", lw=1.2)
        ax.text(0.03, 0.97, f"n {int(st['n']):,}\nbias {st['bias']:+.3f} m\n"
                f"RMSE {st['rmse']:.3f} m\nSI {st['si']:.3f}\nR$^2$ {st['r2']:.3f}\n"
                f"fit {st['slope']:.2f}x{st['intercept']:+.2f}",
                transform=ax.transAxes, va="top", fontsize=9,
                bbox=dict(fc="white", ec="0.5", alpha=0.9))
        ax.set_xlim(0, vmax)
        ax.set_ylim(0, vmax)
        ax.set_aspect("equal")
        ax.set_xlabel("Satellite Hs (m)")
        ax.set_ylabel(f"{lab} Hs (m)")
        ax.set_title(lab, fontweight="bold")
    fig.colorbar(h[3], ax=list(axes[0]), shrink=0.85).set_label("points per bin")
    fig.suptitle(f"Altimeter Hs vs models: {len(common):,} common collocations",
                 fontweight="bold")
    fig.savefig(out / "altimetry_scatter.jpg", dpi=a.dpi)
    plt.close(fig)

    colors = plt.get_cmap("tab10").colors
    edges = np.arange(0, np.ceil(vmax) + 0.5, 0.5)
    mid = 0.5 * (edges[1:] + edges[:-1])
    cat = pd.cut(common["obs"], edges)
    fig, axs = plt.subplots(1, 2, figsize=(14, 4.6), constrained_layout=True)
    for r, lab in enumerate(labels):
        d = (common[f"mod{r}"] - common["obs"]).groupby(cat, observed=False)
        cnt = d.count().values
        b = np.where(cnt >= 30, d.mean().values, np.nan)
        e = np.where(cnt >= 30, np.sqrt((d.apply(lambda x: (x ** 2).mean())).values), np.nan)
        axs[0].plot(mid, b, "o-", color=colors[r], label=lab)
        axs[1].plot(mid, e, "o-", color=colors[r], label=lab)
    axs[0].axhline(0, color="k", lw=0.6)
    axs[0].set_ylabel("Bias (m)")
    axs[1].set_ylabel("RMSE (m)")
    for ax in axs:
        ax.set_xlabel("Satellite Hs bin (m), bins with >= 30 points")
        ax.grid(alpha=0.3)
        ax.legend()
    fig.suptitle("Hs error by observed wave height", fontweight="bold")
    fig.savefig(out / "altimetry_by_hs.jpg", dpi=a.dpi)
    plt.close(fig)

    fig, axs = plt.subplots(2, 1, figsize=(11, 6), sharex=True,
                            constrained_layout=True)
    for r, lab in enumerate(labels):
        g = mon[mon["label"] == lab]
        axs[0].plot(pd.to_datetime(g["month"]), g["bias"], "o-", color=colors[r], label=lab)
        axs[1].plot(pd.to_datetime(g["month"]), g["rmse"], "o-", color=colors[r], label=lab)
    axs[0].axhline(0, color="k", lw=0.6)
    axs[0].set_ylabel("Bias (m)")
    axs[1].set_ylabel("RMSE (m)")
    axs[0].legend()
    for ax in axs:
        ax.grid(alpha=0.3)
    fig.suptitle("Monthly altimeter Hs skill (common points)", fontweight="bold")
    fig.savefig(out / "altimetry_monthly.jpg", dpi=a.dpi)
    plt.close(fig)

    bd = a.bin_deg
    ix = np.floor(common["lon"] / bd).astype(int)
    iy = np.floor(common["lat"] / bd).astype(int)
    gx = np.arange(ix.min(), ix.max() + 2) * bd
    gy = np.arange(iy.min(), iy.max() + 2) * bd
    x0, x1, y0, y1 = gx[0], gx[-1], gy[0], gy[-1]
    ph = float(np.clip(6.0 * (y1 - y0) / max(x1 - x0, 1e-6), 2.5, 7.0))
    fig, axes = plt.subplots(1, n, figsize=(6.0 * n + 1.0, ph + 1.0),
                             constrained_layout=True, squeeze=False)
    for r, lab in enumerate(labels):
        d = (common[f"mod{r}"] - common["obs"]).values
        s = np.zeros((len(gy) - 1, len(gx) - 1))
        c = np.zeros_like(s)
        np.add.at(s, (iy - iy.min(), ix - ix.min()), d)
        np.add.at(c, (iy - iy.min(), ix - ix.min()), 1)
        with np.errstate(invalid="ignore", divide="ignore"):
            grid = np.where(c >= a.min_points, s / c, np.nan)
        ax = axes[0, r]
        sc = ax.pcolormesh(gx, gy, grid, cmap="RdBu_r", vmin=-0.8, vmax=0.8)
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        ax.set_aspect("equal")
        ax.set_facecolor("0.9")
        ax.set_title(lab, fontweight="bold")
    fig.colorbar(sc, ax=list(axes[0]), shrink=0.85, extend="both").set_label(
        "Mean model - satellite Hs (m)")
    fig.suptitle(f"Mean Hs difference per {bd:g} deg box (>= {a.min_points} points)",
                 fontweight="bold")
    fig.savefig(out / "altimetry_bias_map.jpg", dpi=a.dpi)
    plt.close(fig)
    for f in ("altimetry_skill.csv", "altimetry_skill_monthly.csv",
              "altimetry_scatter.jpg", "altimetry_by_hs.jpg",
              "altimetry_monthly.jpg", "altimetry_bias_map.jpg"):
        print(f"  Written: {out / f}")


# =============================================================================
# gliders: glider temperature / salinity of the runs, as 3D points
# =============================================================================

def run_gliders(a):
    """Glider depth bins against every run, on the points all runs share
    (P{id}/P{id}_collocate_gliders/collocated_<var>.nc of each run): skill
    table per variable (common points and each run's own, overall and per
    depth band), scatter per run and error by depth."""
    import numpy as np
    import pandas as pd
    import xarray as xr
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from coho.core.compare import skill

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    colors = plt.get_cmap("tab10").colors
    key = ["time", "lon", "lat", "depth", "deployment"]
    bands = list(zip(a.depth_bands[:-1], a.depth_bands[1:]))
    for var in a.vars:
        frames = []
        for p, lab in zip(pids, labels):
            f = (_mdir(root, p) / f"P{p}" / f"P{p}_collocate_gliders"
                 / f"collocated_{var}.nc")
            if not f.exists():
                sys.exit(f"ERROR: no {f} (run collocate_gliders for M{p} first)")
            with xr.open_dataset(f) as ds:
                df = pd.DataFrame({
                    "time": pd.to_datetime(ds["time"].values).round("s"),
                    "lon": np.round(np.asarray(ds["lon"].values, "f8") % 360, 4),
                    "lat": np.round(np.asarray(ds["lat"].values, "f8"), 4),
                    "depth": np.round(np.asarray(ds["depth"].values, "f8"), 2),
                    "deployment": (np.asarray(ds["obs_deployment"].values).astype(str)
                                   if "obs_deployment" in ds else "glider"),
                    "obs": np.asarray(ds[f"obs_{var}"].values, "f8"),
                    "mod": np.asarray(ds[f"model_{var}"].values, "f8")})
            df = df[np.isfinite(df["obs"]) & np.isfinite(df["mod"])].drop_duplicates(key)
            if a.start:
                df = df[df["time"] >= pd.Timestamp(a.start)]
            if a.end:
                df = df[df["time"] < pd.Timestamp(a.end) + pd.Timedelta(days=1)]
            print(f"M{p} ({lab}) {var}: {len(df)} points")
            frames.append(df)
        common = frames[0][key + ["obs"]]
        for r, df in enumerate(frames):
            common = common.merge(df[key + ["mod"]].rename(columns={"mod": f"mod{r}"}),
                                  on=key, how="inner")
        print(f"{var}: {len(common)} points common to all runs")
        if not len(common):
            print(f"  no common {var} point, skipped")
            continue
        rows = []
        for r, (p, lab) in enumerate(zip(pids, labels)):
            for name, d, m in (("common", common, common[f"mod{r}"]),
                               ("own", frames[r], frames[r]["mod"])):
                rows.append({"label": lab, "run": f"M{p}", "points": name,
                             "depth": "all", **skill(d["obs"].values, m.values)})
                for lo, hi in bands:
                    sel = (d["depth"] >= lo) & (d["depth"] < hi)
                    rows.append({"label": lab, "run": f"M{p}", "points": name,
                                 "depth": f"{lo:g}-{hi:g}",
                                 **skill(d["obs"][sel].values, m[sel].values)})
        tab = pd.DataFrame(rows)
        tab.to_csv(out / f"gliders_skill_{var}.csv", index=False, float_format="%.4f")
        print(tab[tab["points"] == "common"].round(3).to_string(index=False))

        n = len(pids)
        lo, hi = np.nanpercentile(common[["obs"] + [f"mod{r}" for r in range(n)]]
                                  .values, [0.5, 99.5])
        bins = np.linspace(lo, hi, 100)
        fig, axes = plt.subplots(1, n, figsize=(5.6 * n + 0.8, 5.4),
                                 constrained_layout=True, squeeze=False)
        for r, lab in enumerate(labels):
            ax = axes[0, r]
            h = ax.hist2d(common["obs"], common[f"mod{r}"], bins=[bins, bins],
                          cmap="viridis", norm=LogNorm(), cmin=1)
            ax.plot([lo, hi], [lo, hi], "k--", lw=1)
            st = tab[(tab["label"] == lab) & (tab["points"] == "common")
                     & (tab["depth"] == "all")].iloc[0]
            ax.text(0.03, 0.97, f"n {int(st['n']):,}\nbias {st['bias']:+.3f}\n"
                    f"RMSE {st['rmse']:.3f}\nr {st['r']:.2f}",
                    transform=ax.transAxes, va="top", fontsize=9,
                    bbox=dict(fc="white", ec="0.5", alpha=0.9))
            ax.set_aspect("equal")
            ax.set_xlabel(f"glider {var}")
            ax.set_ylabel(f"{lab} {var}")
            ax.set_title(lab, fontweight="bold")
        fig.colorbar(h[3], ax=list(axes[0]), shrink=0.85).set_label("points")
        fig.suptitle(f"Glider {var}: {len(common):,} common points", fontweight="bold")
        fig.savefig(out / f"gliders_scatter_{var}.jpg", dpi=a.dpi)
        plt.close(fig)

        dz = a.profile_dz
        zb = (np.floor(common["depth"] / dz) + 0.5) * dz
        fig, axs = plt.subplots(1, 2, figsize=(10, 6), sharey=True,
                                constrained_layout=True)
        for r, lab in enumerate(labels):
            e = (common[f"mod{r}"] - common["obs"]).groupby(zb)
            cnt = e.count()
            keep = cnt.index[cnt >= a.min_points]
            axs[0].plot(e.mean()[keep], keep, "-", color=colors[r % 10], label=lab)
            axs[1].plot(np.sqrt(e.apply(lambda x: (x ** 2).mean())[keep]), keep,
                        "-", color=colors[r % 10], label=lab)
        axs[0].axvline(0, color="k", lw=0.6)
        axs[0].set_xlabel(f"bias, model - glider ({var})")
        axs[1].set_xlabel(f"RMSE ({var})")
        axs[0].set_ylabel("depth (m)")
        axs[0].invert_yaxis()
        for ax in axs:
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8)
        fig.suptitle(f"Glider {var} error by depth (common points, {dz:g} m bins)",
                     fontweight="bold")
        fig.savefig(out / f"gliders_by_depth_{var}.jpg", dpi=a.dpi)
        plt.close(fig)
        for f in (f"gliders_skill_{var}.csv", f"gliders_scatter_{var}.jpg",
                  f"gliders_by_depth_{var}.jpg"):
            print(f"  Written: {out / f}")


# =============================================================================
# icesat2: sea-ice freeboard of the runs against ICESat-2 ATL10
# =============================================================================

def _domain_yaml(root: Path, pid: str) -> dict:
    import yaml
    f = _mdir(root, pid) / "config" / "domain.yaml"
    return (yaml.safe_load(f.read_text()) or {}) if f.exists() else {}


def run_icesat2(a):
    """Model total freeboard against ICESat-2 ATL10 bins, on the bins all
    runs share (P{id}/P{id}_collocate_icesat2/collocated_fb.nc of each run):
    skill table (common bins and each run's own), scatter per run, monthly
    skill, error by observed freeboard and maps of the mean difference.
    Longitudes of the maps follow the first run's domain.yaml lon_reference."""
    import numpy as np
    import pandas as pd
    import xarray as xr
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from coho.core.compare import plot_lon, skill

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    key = ["time", "lon", "lat", "beam"]
    frames = []
    for p, lab in zip(pids, labels):
        f = _mdir(root, p) / f"P{p}" / f"P{p}_collocate_icesat2" / "collocated_fb.nc"
        if not f.exists():
            sys.exit(f"ERROR: no {f} (run collocate_icesat2 for M{p} first)")
        with xr.open_dataset(f) as ds:
            df = pd.DataFrame({
                "time": pd.to_datetime(ds["time_obs"].values).round("s"),
                # rounded keys to match the same bin across runs
                "lon": np.round(np.asarray(ds["lon_obs"].values, "f8") % 360, 4),
                "lat": np.round(np.asarray(ds["lat_obs"].values, "f8"), 4),
                "beam": (np.asarray(ds["obs_beam"].values) if "obs_beam" in ds
                         else np.zeros(ds.sizes["time"], int)),
                "obs": np.asarray(ds["obs_freeboard"].values, "f8"),
                "mod": np.asarray(ds["model_freeboard_weighted"].values, "f8")})
        df = df[np.isfinite(df["obs"]) & np.isfinite(df["mod"])].drop_duplicates(key)
        if a.start:
            df = df[df["time"] >= pd.Timestamp(a.start)]
        if a.end:
            df = df[df["time"] < pd.Timestamp(a.end) + pd.Timedelta(days=1)]
        print(f"M{p} ({lab}): {len(df)} collocated bins")
        frames.append(df)
    common = frames[0][key + ["obs"]]
    for r, df in enumerate(frames):
        common = common.merge(df[key + ["mod"]].rename(columns={"mod": f"mod{r}"}),
                              on=key, how="inner")
    print(f"\n{len(common)} bins common to all runs")
    if not len(common):
        sys.exit("ERROR: no ICESat-2 bin common to all runs")

    rows = []
    for r, (p, lab) in enumerate(zip(pids, labels)):
        for name, o, m in (("common", common["obs"].values, common[f"mod{r}"].values),
                           ("own", frames[r]["obs"].values, frames[r]["mod"].values)):
            rows.append({"label": lab, "run": f"M{p}", "points": name, **skill(o, m)})
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "icesat2_skill.csv", index=False, float_format="%.4f")
    print("\nICESat-2 total freeboard skill (model - ICESat-2, m):")
    print(tab.round(3).to_string(index=False))

    common["month"] = common["time"].dt.strftime("%Y-%m")
    mon = pd.DataFrame([{"month": mo, "label": lab, **skill(g["obs"].values,
                                                           g[f"mod{r}"].values)}
                        for mo, g in common.groupby("month")
                        for r, lab in enumerate(labels)])
    mon.to_csv(out / "icesat2_skill_monthly.csv", index=False, float_format="%.4f")

    n = len(pids)
    colors = plt.get_cmap("tab10").colors
    vmax = float(np.nanpercentile(common[["obs"] + [f"mod{r}" for r in range(n)]]
                                  .values, 99.5))
    bins = np.linspace(0, vmax, 100)
    fig, axes = plt.subplots(1, n, figsize=(5.6 * n + 0.8, 5.4),
                             constrained_layout=True, squeeze=False)
    for r, lab in enumerate(labels):
        ax = axes[0, r]
        h = ax.hist2d(common["obs"], common[f"mod{r}"], bins=[bins, bins],
                      cmap="viridis", norm=LogNorm(), cmin=1)
        ax.plot([0, vmax], [0, vmax], "k--", lw=1)
        st = tab[(tab["label"] == lab) & (tab["points"] == "common")].iloc[0]
        ax.text(0.03, 0.97, f"n {int(st['n']):,}\nbias {st['bias']:+.3f} m\n"
                f"RMSE {st['rmse']:.3f} m\nr {st['r']:.2f}\n"
                f"fit {st['slope']:.2f}x{st['intercept']:+.3f}",
                transform=ax.transAxes, va="top", fontsize=9,
                bbox=dict(fc="white", ec="0.5", alpha=0.9))
        ax.set_xlim(0, vmax)
        ax.set_ylim(0, vmax)
        ax.set_aspect("equal")
        ax.set_xlabel("ICESat-2 total freeboard (m)")
        ax.set_ylabel(f"{lab} total freeboard (m)")
        ax.set_title(lab, fontweight="bold")
    fig.colorbar(h[3], ax=list(axes[0]), shrink=0.85).set_label("bins")
    fig.suptitle(f"Sea-ice freeboard vs ICESat-2: {len(common):,} common bins",
                 fontweight="bold")
    fig.savefig(out / "icesat2_scatter.jpg", dpi=a.dpi)
    plt.close(fig)

    edges = np.arange(0, vmax + a.fb_step, a.fb_step)
    mid = 0.5 * (edges[1:] + edges[:-1])
    cat = pd.cut(common["obs"], edges)
    fig, axs = plt.subplots(1, 2, figsize=(14, 4.6), constrained_layout=True)
    for r, lab in enumerate(labels):
        d = (common[f"mod{r}"] - common["obs"]).groupby(cat, observed=False)
        cnt = d.count().values
        axs[0].plot(mid, np.where(cnt >= a.min_points, d.mean().values, np.nan),
                    "o-", color=colors[r], label=lab)
        axs[1].plot(mid, np.where(cnt >= a.min_points, np.sqrt(
            d.apply(lambda x: (x ** 2).mean()).values), np.nan),
            "o-", color=colors[r], label=lab)
    axs[0].axhline(0, color="k", lw=0.6)
    axs[0].set_ylabel("Bias (m)")
    axs[1].set_ylabel("RMSE (m)")
    for ax in axs:
        ax.set_xlabel(f"ICESat-2 freeboard bin (m), >= {a.min_points} bins each")
        ax.grid(alpha=0.3)
        ax.legend()
    fig.suptitle("Freeboard error by observed freeboard", fontweight="bold")
    fig.savefig(out / "icesat2_by_freeboard.jpg", dpi=a.dpi)
    plt.close(fig)

    fig, axs = plt.subplots(2, 1, figsize=(11, 6), sharex=True,
                            constrained_layout=True)
    for r, lab in enumerate(labels):
        g = mon[mon["label"] == lab]
        x = pd.to_datetime(g["month"])
        axs[0].plot(x, g["mean_model"], "o-", color=colors[r], label=lab)
        axs[1].plot(x, g["bias"], "o-", color=colors[r], label=lab)
    g0 = mon[mon["label"] == labels[0]]
    axs[0].plot(pd.to_datetime(g0["month"]), g0["mean_obs"], "ks--", label="ICESat-2")
    axs[0].set_ylabel("Mean freeboard (m)")
    axs[1].axhline(0, color="k", lw=0.6)
    axs[1].set_ylabel("Bias (m)")
    axs[0].legend()
    for ax in axs:
        ax.grid(alpha=0.3)
    fig.suptitle("Monthly sea-ice freeboard (common bins)", fontweight="bold")
    fig.savefig(out / "icesat2_monthly.jpg", dpi=a.dpi)
    plt.close(fig)

    dom = _domain_yaml(root, pids[0])
    lon = plot_lon(dom, common["lon"].values)
    bd = a.bin_deg
    ix = np.floor(lon / bd).astype(int)
    iy = np.floor(common["lat"].values / bd).astype(int)
    gx = np.arange(ix.min(), ix.max() + 2) * bd
    gy = np.arange(iy.min(), iy.max() + 2) * bd
    x0, x1, y0, y1 = gx[0], gx[-1], gy[0], gy[-1]
    ph = float(np.clip(6.0 * (y1 - y0) / max(x1 - x0, 1e-6), 2.5, 7.0))
    lim = a.diff_lim
    fig, axes = plt.subplots(1, n, figsize=(6.0 * n + 1.0, ph + 1.0),
                             constrained_layout=True, squeeze=False)
    for r, lab in enumerate(labels):
        d = (common[f"mod{r}"] - common["obs"]).values
        s = np.zeros((len(gy) - 1, len(gx) - 1))
        c = np.zeros_like(s)
        np.add.at(s, (iy - iy.min(), ix - ix.min()), d)
        np.add.at(c, (iy - iy.min(), ix - ix.min()), 1)
        with np.errstate(invalid="ignore", divide="ignore"):
            grid = np.where(c >= a.min_points, s / c, np.nan)
        ax = axes[0, r]
        sc = ax.pcolormesh(gx, gy, grid, cmap="RdBu_r", vmin=-lim, vmax=lim)
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        ax.set_aspect("equal")
        ax.set_facecolor("0.9")
        ax.set_title(lab, fontweight="bold")
    fig.colorbar(sc, ax=list(axes[0]), shrink=0.85, extend="both").set_label(
        "Mean model - ICESat-2 freeboard (m)")
    fig.suptitle(f"Mean freeboard difference per {bd:g} deg box "
                 f"(>= {a.min_points} bins)", fontweight="bold")
    fig.savefig(out / "icesat2_bias_map.jpg", dpi=a.dpi)
    plt.close(fig)
    for f in ("icesat2_skill.csv", "icesat2_skill_monthly.csv",
              "icesat2_scatter.jpg", "icesat2_by_freeboard.jpg",
              "icesat2_monthly.jpg", "icesat2_bias_map.jpg"):
        print(f"  Written: {out / f}")


# =============================================================================
# seaice: runs against NSIDC, from each run's compare_seaice
# =============================================================================

def _tile_frames(paths, labels, out_jpg, height):
    """The frames side by side (each scaled to `height` px) with a title
    band per panel."""
    from PIL import Image, ImageDraw, ImageFont
    ims = []
    for f in paths:
        im = Image.open(f).convert("RGB")
        w = int(im.width * height / im.height)
        ims.append(im.resize((w, height), Image.LANCZOS))
    band = 40
    W = sum(i.width for i in ims)
    canvas = Image.new("RGB", (W, height + band), "white")
    draw = ImageDraw.Draw(canvas)
    try:
        font = ImageFont.truetype("DejaVuSans-Bold.ttf", 24)
    except OSError:
        font = ImageFont.load_default()
    x = 0
    for im, lab in zip(ims, labels):
        canvas.paste(im, (x, band))
        draw.text((x + im.width // 2, band // 2), lab, fill="black",
                  font=font, anchor="mm")
        x += im.width
    canvas.save(out_jpg, quality=88)


# =============================================================================
# coldpool: bottom temperature on the shelf (cold_pool of each run)
# =============================================================================

def run_coldpool(a):
    """Cold pool of every run (P{id}/P{id}_cold_pool): the area colder than
    each threshold over time, one line per run; skill against the bottom
    temperature observations on the stations all runs share (and each run's
    own), per group, with the share of stations below each threshold; a
    scatter per run; the summer-mean maps side by side."""
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from coho.core.compare import skill

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    colors = plt.get_cmap("tab10").colors
    dirs = [_mdir(root, p) / f"P{p}" / f"P{p}_cold_pool" for p in pids]
    for p, d in zip(pids, dirs):
        if not (d / "cold_pool_area.csv").exists():
            sys.exit(f"ERROR: no {d / 'cold_pool_area.csv'} (run cold_pool for M{p} first)")

    # Area over time
    areas = []
    for d in dirs:
        df = pd.read_csv(d / "cold_pool_area.csv", parse_dates=["time"])
        if a.start:
            df = df[df["time"] >= pd.Timestamp(a.start)]
        if a.end:
            df = df[df["time"] < pd.Timestamp(a.end) + pd.Timedelta(days=1)]
        areas.append(df)
    thr = [c for c in areas[0].columns if c.startswith("area_lt_")]
    thr = [c for c in thr if all(c in df for df in areas)]
    ncol = 2 if len(thr) > 1 else 1
    nrow = -(-len(thr) // ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.5 * ncol, 3.6 * nrow),
                             sharex=True, constrained_layout=True, squeeze=False)
    rows = []
    for k, c in enumerate(thr):
        ax = axes.flat[k]
        for r, (df, lab) in enumerate(zip(areas, labels)):
            ax.plot(df["time"], df[c] / 1e3, "-", color=colors[r % 10], label=lab)
            if len(df):
                i = df[c].idxmax()
                rows.append({"label": lab, "run": f"M{pids[r]}",
                             "threshold": c.replace("area_lt_", "< ") + " °C",
                             "max_area_km2": float(df[c].max()),
                             "date_of_max": str(df.loc[i, "time"])[:10],
                             "mean_area_km2": float(df[c].mean()),
                             "days_above_zero": int((df[c] > 0).sum())})
        import matplotlib.dates as mdates
        loc = mdates.AutoDateLocator()
        ax.xaxis.set_major_locator(loc)
        ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))
        ax.set_title(f"bottom water {c.replace('area_lt_', '< ')} °C", fontweight="bold")
        ax.set_ylabel("area (10³ km²)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    for ax in list(axes.flat)[len(thr):]:
        ax.set_visible(False)
    fig.savefig(out / "cold_pool_area.jpg", dpi=a.dpi)
    plt.close(fig)
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "cold_pool_area_summary.csv", index=False, float_format="%.1f")
    print(tab.to_string(index=False))
    print(f"  Written: {out / 'cold_pool_area.jpg'}, {out / 'cold_pool_area_summary.csv'}")

    # Observations
    key = ["station", "time", "lat", "lon"]
    survey = []
    for p, d in zip(pids, dirs):
        f = d / "cold_pool_survey.csv"
        if not f.exists():
            survey = None
            print(f"  M{p}: no cold_pool_survey.csv, observations skipped")
            break
        df = pd.read_csv(f, parse_dates=["time"], dtype={"station": str, "group": str})
        df["station"] = df["station"].fillna("")
        df["lat"], df["lon"] = df["lat"].round(4), (df["lon"] % 360).round(4)
        if a.start:
            df = df[df["time"] >= pd.Timestamp(a.start)]
        if a.end:
            df = df[df["time"] < pd.Timestamp(a.end) + pd.Timedelta(days=1)]
        survey.append(df[np.isfinite(df["model_temperature"])].drop_duplicates(key))
    if survey:
        common = survey[0][key + ["group", "temperature"]]
        for r, df in enumerate(survey):
            common = common.merge(df[key + ["model_temperature"]]
                                  .rename(columns={"model_temperature": f"mod{r}"}),
                                  on=key, how="inner")
        print(f"  {len(common)} observations common to all runs")
        thresholds = [float(c.replace("area_lt_", "")) for c in thr]
        rows = []
        for r, (p, lab) in enumerate(zip(pids, labels)):
            for name, d, m in (("common", common, f"mod{r}"),
                               ("own", survey[r], "model_temperature")):
                for grp in ["all"] + sorted(set(d["group"].astype(str)) - {"all"}):
                    dd = d if grp == "all" else d[d["group"].astype(str) == grp]
                    row = {"label": lab, "run": f"M{p}", "points": name, "group": grp,
                           **skill(dd["temperature"].values, dd[m].values)}
                    for v in thresholds:
                        row[f"obs_share_lt_{v:g}"] = float((dd["temperature"] < v).mean()) if len(dd) else np.nan
                        row[f"model_share_lt_{v:g}"] = float((dd[m] < v).mean()) if len(dd) else np.nan
                    rows.append(row)
        sk = pd.DataFrame(rows)
        sk.to_csv(out / "cold_pool_survey_skill.csv", index=False, float_format="%.4f")
        print(sk[sk["points"] == "common"].round(3).to_string(index=False))
        if len(common):
            n = len(pids)
            lo = float(np.floor(np.nanmin(common[["temperature"] + [f"mod{r}" for r in range(n)]].values)))
            hi = float(np.ceil(np.nanmax(common[["temperature"] + [f"mod{r}" for r in range(n)]].values)))
            fig, axs = plt.subplots(1, n, figsize=(5.2 * n, 5.2), constrained_layout=True,
                                    squeeze=False)
            for r, lab in enumerate(labels):
                ax = axs[0, r]
                ax.scatter(common["temperature"], common[f"mod{r}"], s=10, alpha=0.6,
                           color=colors[r % 10])
                ax.plot([lo, hi], [lo, hi], "k--", lw=1)
                s = skill(common["temperature"].values, common[f"mod{r}"].values)
                ax.text(0.03, 0.97, f"n {s['n']}\nbias {s['bias']:+.2f} °C\n"
                        f"RMSE {s['rmse']:.2f} °C\nr {s['r']:.2f}", transform=ax.transAxes,
                        va="top", fontsize=9, bbox=dict(fc="white", ec="0.5", alpha=0.9))
                ax.set_xlim(lo, hi)
                ax.set_ylim(lo, hi)
                ax.set_aspect("equal")
                ax.set_xlabel("observed bottom temperature (°C)")
                ax.set_ylabel(f"{lab} (°C)")
                ax.set_title(lab, fontweight="bold")
                ax.grid(alpha=0.3)
            fig.savefig(out / "cold_pool_survey_scatter.jpg", dpi=a.dpi)
            plt.close(fig)
            print(f"  Written: {out / 'cold_pool_survey_skill.csv'}, "
                  f"{out / 'cold_pool_survey_scatter.jpg'}")

    # Summer means side by side
    maps = [d / "cold_pool_summer_mean.jpg" for d in dirs]
    if all(m.exists() for m in maps):
        _tile_frames(maps, labels, out / "cold_pool_summer_mean.jpg", a.frame_height)
        print(f"  Written: {out / 'cold_pool_summer_mean.jpg'}")


# =============================================================================
# tides: tidal constituents of the runs at the CO-OPS stations
# =============================================================================

def run_tides(a):
    """Tidal constituents of every run (P{id}/P{id}_tides/tides_stations.csv
    of tidal_analysis) on the stations and constituents all runs share:
    summary per run and constituent (amplitude, phase and complex error
    against the observations, and against NOAA's constants), bar charts of
    the errors, per-station amplitude and phase for --constituents, and the
    runs' maps side by side."""
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    colors = plt.get_cmap("tab10").colors
    dirs = [_mdir(root, p) / f"P{p}" / f"P{p}_tides" for p in pids]
    frames = []
    for p, d in zip(pids, dirs):
        f = d / "tides_stations.csv"
        if not f.exists():
            sys.exit(f"ERROR: no {f} (run tidal_analysis for M{p} first)")
        frames.append(pd.read_csv(f, dtype={"station_id": str}))
    key = ["station_id", "constituent"]
    common = frames[0][key]
    for df in frames[1:]:
        common = common.merge(df[key], on=key)
    print(f"  {common['station_id'].nunique()} stations, {common['constituent'].nunique()} "
          f"constituents common to all runs")
    frames = [df.merge(common, on=key) for df in frames]
    order = list(frames[0].groupby("constituent", sort=False)["obs_amp"].mean()
                 .sort_values(ascending=False).index)
    rows = []
    for df, p, lab in zip(frames, pids, labels):
        for c in order:
            d = df[df["constituent"] == c]
            ph = d[d["obs_amp"] >= a.min_amp]
            dn = d[d["noaa_amp"].notna()]
            phn = dn[dn["noaa_amp"] >= a.min_amp]
            rows.append({"label": lab, "run": f"M{p}", "constituent": c, "stations": len(d),
                         "mean_obs_amp": d["obs_amp"].mean(), "mean_model_amp": d["model_amp"].mean(),
                         "mean_amp_diff": d["amp_diff"].mean(),
                         "rms_amp_diff": np.sqrt((d["amp_diff"] ** 2).mean()),
                         "stations_phase": len(ph), "mean_phase_diff": ph["phase_diff"].mean(),
                         "rms_phase_diff": np.sqrt((ph["phase_diff"] ** 2).mean()),
                         "rms_complex_error": np.sqrt((d["complex_error"] ** 2).mean()),
                         "stations_noaa": len(dn),
                         "rms_amp_diff_noaa": np.sqrt((dn["amp_diff_noaa"] ** 2).mean()) if len(dn) else np.nan,
                         "rms_phase_diff_noaa": np.sqrt((phn["phase_diff_noaa"] ** 2).mean()) if len(phn) else np.nan,
                         "rms_complex_error_noaa": np.sqrt((dn["complex_error_noaa"] ** 2).mean()) if len(dn) else np.nan})
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "tides_summary.csv", index=False, float_format="%.4f")
    show = tab[tab["constituent"].isin(order[:8])]
    print(show[["label", "constituent", "stations", "mean_obs_amp", "mean_model_amp",
                "rms_amp_diff", "rms_phase_diff", "rms_complex_error"]].round(3).to_string(index=False))

    main = order[:a.nbars]
    fig, axs = plt.subplots(3, 1, figsize=(max(8, 1.1 * len(main) * len(pids) / 2 + 4), 10),
                            constrained_layout=True)
    w = 0.8 / len(pids)
    xx = np.arange(len(main))
    for ax, col, ylab in ((axs[0], "rms_complex_error", "RMS complex error (m)"),
                          (axs[1], "rms_amp_diff", "RMS amplitude difference (m)"),
                          (axs[2], "rms_phase_diff", "RMS phase difference (°)")):
        for r, lab in enumerate(labels):
            v = tab[tab["label"] == lab].set_index("constituent").reindex(main)[col]
            ax.bar(xx + (r - (len(pids) - 1) / 2) * w, v, w, color=colors[r % 10], label=lab)
        ax.set_xticks(xx)
        ax.set_xticklabels(main)
        ax.set_xlim(-0.6, len(main) - 0.4)
        ax.set_ylabel(ylab)
        ax.grid(alpha=0.3, axis="y")
    axs[0].legend(fontsize=8)
    axs[0].set_title(f"Tides against CO-OPS observations ({common['station_id'].nunique()} stations; "
                     f"phase where the observed amplitude >= {a.min_amp:g} m)", fontweight="bold")
    fig.savefig(out / "tides_errors.jpg", dpi=a.dpi)
    plt.close(fig)

    for c in a.constituents:
        if c not in order:
            print(f"  {c}: not in all runs, skipped")
            continue
        base = frames[0][frames[0]["constituent"] == c].sort_values("lon")
        sids = list(base["station_id"])
        names = [f"{n[:14]}" for n in base["name"].astype(str)]
        fig, axs = plt.subplots(2, 1, figsize=(max(9, 0.45 * len(sids) + 3), 8.5),
                                sharex=True, constrained_layout=True)
        xi = np.arange(len(sids))
        axs[0].plot(xi, base["obs_amp"].values, "ko-", lw=1.2, label="observed (CO-OPS)")
        if base["noaa_amp"].notna().any():
            axs[0].plot(xi, base["noaa_amp"].values, "k^", ms=5, mfc="none", label="NOAA constants")
        for r, (df, lab) in enumerate(zip(frames, labels)):
            d = df[df["constituent"] == c].set_index("station_id").reindex(sids)
            axs[0].plot(xi, d["model_amp"].values, "o-", ms=4, lw=1, color=colors[r % 10], label=lab)
            axs[1].plot(xi, np.where(d["obs_amp"] >= a.min_amp, d["phase_diff"], np.nan), "o-",
                        ms=4, lw=1, color=colors[r % 10], label=lab)
        axs[1].axhline(0, color="k", lw=0.8)
        axs[0].set_ylabel(f"{c} amplitude (m)")
        axs[1].set_ylabel(f"{c} phase, model - observed (°)")
        axs[1].set_xticks(xi)
        axs[1].set_xticklabels(names, rotation=70, fontsize=7)
        for ax in axs:
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8)
        axs[0].set_title(f"{c} at the CO-OPS stations (west to east)", fontweight="bold")
        fig.savefig(out / f"tides_stations_{c}.jpg", dpi=a.dpi)
        plt.close(fig)
        maps = [d / f"map_{c}.jpg" for d in dirs]
        if all(m.exists() for m in maps):
            _tile_frames(maps, labels, out / f"tides_map_{c}.jpg", a.frame_height)
    print(f"  Written: {out / 'tides_summary.csv'}, {out / 'tides_errors.jpg'}, "
          f"tides_stations_<C>.jpg, tides_map_<C>.jpg")


# =============================================================================
# geostrophy: surface geostrophic currents of the runs against altimetry
# =============================================================================

def run_geostrophy(a):
    """compare_geostrophy of every run (P{id}/P{id}_geostrophy): the
    summaries side by side, daily skill and the current across each section
    with one line per run (the altimetry in black), the mean maps stacked."""
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image, ImageDraw, ImageFont

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    colors = plt.get_cmap("tab10").colors
    dirs = [_mdir(root, p) / f"P{p}" / f"P{p}_geostrophy" for p in pids]
    for p, d in zip(pids, dirs):
        if not (d / "geostrophy_daily.csv").exists():
            sys.exit(f"ERROR: no {d / 'geostrophy_daily.csv'} (run compare_geostrophy for M{p} first)")
    summ = []
    for d, lab in zip(dirs, labels):
        s = pd.read_csv(d / "geostrophy_summary.csv")
        s["label"] = lab
        summ.append(s)
    summ = pd.concat(summ, ignore_index=True)
    summ.to_csv(out / "geostrophy_summary.csv", index=False, float_format="%.4f")
    print(summ.round(4).to_string(index=False))

    daily = [pd.read_csv(d / "geostrophy_daily.csv", parse_dates=["date"]) for d in dirs]
    if a.start:
        daily = [x[x["date"] >= pd.Timestamp(a.start)] for x in daily]
    if a.end:
        daily = [x[x["date"] <= pd.Timestamp(a.end)] for x in daily]
    fig, axs = plt.subplots(3, 1, figsize=(11, 8.5), sharex=True, constrained_layout=True)
    for r, (x, lab) in enumerate(zip(daily, labels)):
        axs[0].plot(x["date"], x["vector_corr"], color=colors[r % 10], lw=1, label=lab)
        axs[1].plot(x["date"], x["rms_vector_diff"], color=colors[r % 10], lw=1, label=lab)
        axs[2].plot(x["date"], x["mean_speed_model"], color=colors[r % 10], lw=1, label=lab)
    axs[2].plot(daily[0]["date"], daily[0]["mean_speed_obs"], "k", lw=1.2, label="altimetry")
    for ax, yl in zip(axs, ("spatial vector correlation", "RMS vector diff (m/s)", "mean speed (m/s)")):
        ax.set_ylabel(yl)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    axs[0].set_title("Surface geostrophic current against altimetry, daily", fontweight="bold")
    fig.savefig(out / "geostrophy_daily.jpg", dpi=a.dpi)
    plt.close(fig)

    secs = [d / "geostrophy_sections.csv" for d in dirs]
    if all(f.exists() for f in secs):
        tabs = [pd.read_csv(f, parse_dates=["date"]) for f in secs]
        names = [c[:-4] for c in tabs[0].columns if c.endswith("_obs")]
        fig, axs = plt.subplots(len(names), 1, figsize=(11, 3.2 * len(names)), sharex=True,
                                constrained_layout=True, squeeze=False)
        for ax, n in zip(axs[:, 0], names):
            ax.plot(tabs[0]["date"], tabs[0][f"{n}_obs"], "k", lw=1.2, label="altimetry")
            for r, (x, lab) in enumerate(zip(tabs, labels)):
                if f"{n}_model" in x:
                    ax.plot(x["date"], x[f"{n}_model"], color=colors[r % 10], lw=1, label=lab)
            ax.axhline(0, color="0.5", lw=0.6)
            ax.set_ylabel("across (m/s)")
            ax.set_title(f"{n}: current across the section (+ left of A->B)", fontweight="bold")
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8)
        fig.savefig(out / "geostrophy_sections.jpg", dpi=a.dpi)
        plt.close(fig)

    for name in ("geostrophy_mean.jpg", "geostrophy_eke.jpg", "geostrophy_skill_maps.jpg"):
        files = [d / name for d in dirs]
        if not all(f.exists() for f in files):
            continue
        ims = [Image.open(f).convert("RGB") for f in files]
        W = max(i.width for i in ims)
        band = 44
        canvas = Image.new("RGB", (W, sum(i.height + band for i in ims)), "white")
        draw = ImageDraw.Draw(canvas)
        try:
            font = ImageFont.truetype("DejaVuSans-Bold.ttf", 26)
        except OSError:
            font = ImageFont.load_default()
        yy = 0
        for im, lab in zip(ims, labels):
            draw.text((W // 2, yy + band // 2), lab, fill="black", font=font, anchor="mm")
            canvas.paste(im, (0, yy + band))
            yy += im.height + band
        canvas.save(out / name, quality=88)
    print(f"  Written: {out}/geostrophy_summary.csv, geostrophy_daily.jpg, geostrophy_sections.jpg, "
          f"geostrophy_mean.jpg / _eke / _skill_maps (runs stacked)")


def run_seaice(a):
    """Sea-ice concentration of every run against NOAA/NSIDC on the days all
    runs share, from each run's compare_seaice step (P{id}_compare_seaice:
    stats/*.json, frames/, frames_diff/): extent, ice area, integrated
    ice-edge error, bias and RMSE per run in one timeseries figure, summary
    and monthly tables, and side-by-side GIFs of the daily maps and of the
    model - NSIDC maps. Works for any mix of MICE and CICE runs."""
    import json
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    dirs = [_mdir(root, p) / f"P{p}" / f"P{p}_compare_seaice" for p in pids]
    tabs = []
    for p, d in zip(pids, dirs):
        st = sorted((d / "stats").glob("seaice__*.json"))
        if not st:
            sys.exit(f"ERROR: no {d}/stats/seaice__*.json (run compare_seaice "
                     f"for M{p} first)")
        df = pd.DataFrame([json.loads(f.read_text()) for f in st])
        df["date"] = pd.to_datetime(df["date"])
        tabs.append(df.set_index("date").sort_index())
        print(f"  M{p}: {len(df)} days, {df['date'].min().date()} .. "
              f"{df['date'].max().date()}")
    days = sorted(set.intersection(*(set(t_.index) for t_ in tabs)))
    if a.start:
        days = [d for d in days if d >= pd.Timestamp(a.start)]
    if a.end:
        days = [d for d in days if d <= pd.Timestamp(a.end)]
    if not days:
        sys.exit("ERROR: no day common to all runs")
    print(f"  {len(days)} common days: {days[0].date()} .. {days[-1].date()}")
    tabs = [t_.loc[days] for t_ in tabs]

    rows, mrows = [], []
    for p, lab, t_ in zip(pids, labels, tabs):
        rows.append({"label": lab, "run": f"M{p}", "days": len(t_),
                     "extent_model_1e3km2": t_["extent_model_km2"].mean() / 1e3,
                     "extent_nsidc_1e3km2": t_["extent_obs_km2"].mean() / 1e3,
                     "extent_err_1e3km2": (t_["extent_model_km2"] - t_["extent_obs_km2"]).mean() / 1e3,
                     "iiee_1e3km2": t_["iiee_km2"].mean() / 1e3,
                     "over_1e3km2": t_["over_km2"].mean() / 1e3,
                     "under_1e3km2": t_["under_km2"].mean() / 1e3,
                     "bias": t_["bias"].mean(), "rmse": t_["rmse"].mean()})
        for mo, g in t_.groupby(t_.index.strftime("%Y-%m")):
            mrows.append({"month": mo, "label": lab,
                          "extent_err_1e3km2": (g["extent_model_km2"] - g["extent_obs_km2"]).mean() / 1e3,
                          "iiee_1e3km2": g["iiee_km2"].mean() / 1e3,
                          "bias": g["bias"].mean(), "rmse": g["rmse"].mean()})
    tab, mon = pd.DataFrame(rows), pd.DataFrame(mrows)
    tab.to_csv(out / "seaice_skill_summary.csv", index=False, float_format="%.4f")
    mon.to_csv(out / "seaice_skill_monthly.csv", index=False, float_format="%.4f")
    print("\nSea ice against NSIDC, mean over the common days "
          "(areas in 1000 km2; bias/RMSE of concentration in the ice zone):")
    print(tab.round(3).to_string(index=False))
    print("\nPer month:")
    print(mon.pivot(index="month", columns="label",
                    values=["extent_err_1e3km2", "iiee_1e3km2", "bias", "rmse"])
          .round(3).to_string())

    colors = plt.get_cmap("tab10").colors
    fig, axs = plt.subplots(4, 1, figsize=(12, 11), sharex=True,
                            constrained_layout=True)
    axs[0].plot(days, tabs[0]["extent_obs_km2"] / 1e3, "k--", lw=1.6,
                label="NSIDC")
    for r, (lab, t_) in enumerate(zip(labels, tabs)):
        c = colors[r % 10]
        axs[0].plot(days, t_["extent_model_km2"] / 1e3, color=c, label=lab)
        axs[1].plot(days, t_["iiee_km2"] / 1e3, color=c, label=lab)
        axs[2].plot(days, t_["bias"], color=c, label=lab)
        axs[3].plot(days, t_["rmse"], color=c, label=lab)
    axs[2].axhline(0, color="k", lw=0.6)
    for ax, yl in zip(axs, ("Ice extent (1000 km²)", "Ice-edge error IIEE (1000 km²)",
                            "Concentration bias", "Concentration RMSE")):
        ax.set_ylabel(yl)
        ax.grid(alpha=0.3)
        ax.legend(loc="upper left", fontsize=9)
    fig.suptitle("Sea ice against NOAA/NSIDC (25 km), cells covered by the mesh",
                 fontweight="bold")
    fig.savefig(out / "seaice_timeseries.jpg", dpi=a.dpi)
    plt.close(fig)
    print(f"\n  Written: {out / 'seaice_timeseries.jpg'}")

    for sub, stem, name in (("frames", "seaice__", "seaice_comparison"),
                            ("frames_diff", "seaice_diff__", "seaice_diff_comparison")):
        fdir = out / f"{name}_frames"
        fdir.mkdir(exist_ok=True)
        made = []
        for d in days[::max(1, a.frame_every_days)]:
            src = [dd / sub / f"{stem}{d:%Y%m%d}.jpg" for dd in dirs]
            if not all(s.exists() for s in src):
                continue
            f = fdir / f"{d:%Y%m%d}.jpg"
            if not f.exists():
                _tile_frames(src, labels, f, a.frame_height)
            made.append(f)
        if made:
            _assemble_limited(made, out / f"{name}.gif", a.fps, a.max_mb)
        else:
            print(f"  no {sub}/ frames common to all runs; {name}.gif skipped")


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
    for name in ("maps", "timeseries", "sst", "waves", "altimetry", "seaice",
                 "icesat2", "gliders", "coldpool", "tides", "geostrophy", "fixmaps", "argo",
                 "boundary"):
        p = sub.add_parser(name)
        p.add_argument("--root", required=True,
                       help="folder holding the M{id} projects")
        p.add_argument("--runs", nargs="+", required=True,
                       help="project ids, panel order (row by row)")
        p.add_argument("--labels", nargs="+",
                       help="one label per run (default M{id})")
        p.add_argument("--out", required=True, help="output folder")
        if name in ("maps", "timeseries", "sst", "waves", "altimetry", "seaice",
                    "icesat2", "gliders", "coldpool", "geostrophy", "boundary"):
            p.add_argument("--start", help="YYYY-MM-DD (default: whole run)")
            p.add_argument("--end", help="YYYY-MM-DD, inclusive")
    m = sub.choices["maps"]
    m.add_argument("--vars", nargs="+",
                   help="variables (default: elevation, depthAverageVelX/Y); "
                        "others from the first run's plot_outputs_vars; 'all' "
                        "for every plot_outputs_vars entry")
    m.add_argument("--range", nargs="+",
                   help="colour range overrides, NAME=LO,HI")
    m.add_argument("--max-mb", type=float, default=None,
                   help="largest GIF size: frames are thinned evenly to fit")
    m.add_argument("--highlight", nargs="+",
                   help="mark nodes above a value in magenta, VAR=THRESHOLD "
                        "(default iceTracer_1=10, ice thicker than 10 m); "
                        "'none' turns the default off")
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
    s = sub.choices["sst"]
    s.add_argument("--sst-match", choices=["daily_mean", "noon"], default=None,
                   help="model value per day: mean of the day's outputs or the "
                        "one nearest 12:00 UTC (default sst_match of "
                        "postprocess.yaml, else daily_mean)")
    s.add_argument("--vmin", type=float, default=None,
                   help="SST colour range (default compare_sst_vmin)")
    s.add_argument("--vmax", type=float, default=None,
                   help="(default compare_sst_vmax)")
    s.add_argument("--diff-lim", type=float, default=3.0,
                   help="model - satellite colour range +- (°C)")
    s.add_argument("--frame-every-days", type=int, default=1,
                   help="one map frame every N days (0: skill only, no frames)")
    s.add_argument("--min-days", type=int, default=10,
                   help="pixels need this many days for the time-mean map")
    s.add_argument("--max-mb", type=float, default=25.0,
                   help="largest GIF size: frames are thinned evenly to fit")
    s.add_argument("--workers", type=int, default=8)
    s.add_argument("--dpi", type=int, default=110)
    s.add_argument("--fps", type=int, default=4)
    w = sub.choices["waves"]
    w.add_argument("--wave-vars", nargs="+", default=["hs", "tm01", "dm"],
                   choices=sorted(WAVE_TS), help="variables (default all three)")
    w.add_argument("--resample", default="1h",
                   help="interval for the skill metrics")
    al = sub.choices["altimetry"]
    al.add_argument("--bin-deg", type=float, default=0.5,
                    help="box size of the mean-difference maps (deg)")
    al.add_argument("--min-points", type=int, default=20,
                    help="points a box needs in the mean-difference maps")
    al.add_argument("--dpi", type=int, default=150)
    i2 = sub.choices["icesat2"]
    i2.add_argument("--bin-deg", type=float, default=0.5,
                    help="box size of the mean-difference maps (deg)")
    i2.add_argument("--min-points", type=int, default=10,
                    help="bins a map box or freeboard class needs")
    i2.add_argument("--fb-step", type=float, default=0.05,
                    help="width of the observed-freeboard classes (m)")
    i2.add_argument("--diff-lim", type=float, default=0.3,
                    help="colour limit of the difference maps (m)")
    i2.add_argument("--dpi", type=int, default=150)
    gl = sub.choices["gliders"]
    gl.add_argument("--vars", nargs="+", default=["temperature", "salinity"],
                    choices=["temperature", "salinity"])
    gl.add_argument("--depth-bands", nargs="+", type=float,
                    default=[0, 50, 200, 6000], help="edges of the depth bands (m)")
    gl.add_argument("--profile-dz", type=float, default=10.0,
                    help="depth bins of the error-by-depth plot (m)")
    gl.add_argument("--min-points", type=int, default=10,
                    help="points a depth bin needs in the error-by-depth plot")
    gl.add_argument("--dpi", type=int, default=150)
    sub.choices["geostrophy"].add_argument("--dpi", type=int, default=150)
    tdc = sub.choices["tides"]
    tdc.add_argument("--constituents", nargs="+", default=["M2", "K1"],
                     help="per-station figures and side-by-side maps of these")
    tdc.add_argument("--min-amp", type=float, default=0.01,
                     help="phase statistics only where the observed amplitude reaches this (m)")
    tdc.add_argument("--nbars", type=int, default=10,
                     help="constituents in the error bar charts (largest first)")
    tdc.add_argument("--frame-height", type=int, default=700)
    tdc.add_argument("--dpi", type=int, default=150)
    cpo = sub.choices["coldpool"]
    cpo.add_argument("--frame-height", type=int, default=700,
                     help="height of each run's summer-mean panel (px)")
    cpo.add_argument("--dpi", type=int, default=150)
    si = sub.choices["seaice"]
    si.add_argument("--frame-every-days", type=int, default=1,
                    help="one tiled frame every N days")
    si.add_argument("--frame-height", type=int, default=700,
                    help="height of each run's panel in the tiled frames (px)")
    si.add_argument("--max-mb", type=float, default=25.0,
                    help="largest GIF size: frames are thinned evenly to fit")
    si.add_argument("--fps", type=int, default=4)
    si.add_argument("--dpi", type=int, default=140)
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
    {"maps": run_maps, "timeseries": run_timeseries, "sst": run_sst,
     "waves": run_waves, "altimetry": run_altimetry, "seaice": run_seaice,
     "icesat2": run_icesat2, "gliders": run_gliders, "coldpool": run_coldpool,
     "tides": run_tides, "geostrophy": run_geostrophy,
     "fixmaps": run_fixmaps, "argo": run_argo,
     "boundary": run_boundary}[a.cmd](a)


if __name__ == "__main__":
    main()
