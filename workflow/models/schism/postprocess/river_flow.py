"""
models/schism/postprocess/river_flow.py
=======================================
Phase 5 step "plot_river_flow" (interactive): maps of the river sources over
the whole run, one figure per quantity, in P{ID}/P{ID}_river_flow/.

  river_max_flow.jpg     largest daily discharge (log colour scale)
  river_max_day.jpg      date of the largest discharge
  river_min_flow.jpg     smallest daily discharge (log colour scale)
  river_min_day.jpg      date of the smallest discharge
  river_mean_flow.jpg    mean discharge (log colour scale)
  river_dry_percent.jpg  % of the output records in which the source element
                         was dry (dryFlagElement of the out2d outputs)
  zoom_<name>/...        the same for every plot_zooms box
  river_sources.csv      one row per source element with all the numbers

The discharges are the PRESCRIBED ones of each group's source.nc (vsource,
daily records; only the group's own days, not the read-ahead buffer), joined
over all groups. Water put on a dry element is partly lost by SCHISM, so the
dry map is the companion of the flow maps. The background is the mesh
elevation (-depth of hgrid.ll) in grey, with the boundaries and isobaths of
the field plots.

postprocess.yaml keys (all optional):
  river_flow_cmap            RdYlBu_r   colour map of every map (blue -> red)
  river_flow_background_lim  [-200, 50] elevation range of the grey background (m)
  river_flow_marker_size     28
  river_flow_dpi             200
  plus the shared isobaths, plot_padding_deg and plot_zooms.

Skipped when param.nml has if_source = 0 or there is no source.nc.
"""

import argparse
import csv
from pathlib import Path

import numpy as np

from workflow.core.config import (load_config, model_dir, list_groups,
                                  group_date_range, get_group_ndays)

PLOTS = [
    # key, file stem, title, colour-bar label, kind
    ("max",  "river_max_flow",    "Maximum river discharge",   "Discharge (m$^3$/s)", "flow"),
    ("tmax", "river_max_day",     "Day of maximum discharge",  "Date",                "date"),
    ("min",  "river_min_flow",    "Minimum river discharge",   "Discharge (m$^3$/s)", "flow"),
    ("tmin", "river_min_day",     "Day of minimum discharge",  "Date",                "date"),
    ("mean", "river_mean_flow",   "Mean river discharge",      "Discharge (m$^3$/s)", "flow"),
    ("dry",  "river_dry_percent", "Source element dry",        "Time dry (%)",        "pct"),
]


def _out_dir(cfg) -> Path:
    pid = cfg["project_id"]
    return model_dir(cfg) / f"P{pid}" / f"P{pid}_river_flow"


# =============================================================================
# Data
# =============================================================================

def _discharge(cfg):
    """(elements 1-based, dates, Q (ndays, nsrc)) over all groups; a source
    absent from a group gets NaN there."""
    import netCDF4
    pid, mdir = cfg["project_id"], model_dir(cfg)
    parts = []
    for gid in list_groups(cfg):
        f = mdir / f"I{pid}" / f"I{pid}_{gid}" / "source.nc"
        if not f.exists():
            print(f"  {gid}: no source.nc, group left out")
            continue
        start, _ = group_date_range(cfg, gid)
        nd = get_group_ndays(cfg, gid)
        with netCDF4.Dataset(str(f)) as nc:
            se = np.asarray(nc["source_elem"][:], dtype=np.int64).ravel()
            q = np.ma.filled(nc["vsource"][:], np.nan).astype("f8")
            dt = float(np.ravel(nc["time_step_vsource"][:])[0])
        if abs(dt - 86400.0) > 1:
            print(f"  {gid}: time_step_vsource {dt:g} s (not daily); "
                  f"records are taken as {dt:g} s apart")
        nrec = min(q.shape[0], int(round(nd * 86400.0 / dt)))
        dates = [np.datetime64(start) + np.timedelta64(int(k * dt), "s")
                 for k in range(nrec)]
        parts.append((se, dates, q[:nrec]))
    if not parts:
        return None
    elems = sorted(set(int(e) for se, _, _ in parts for e in se))
    col = {e: i for i, e in enumerate(elems)}
    dates = [d for _, ds, _ in parts for d in ds]
    Q = np.full((len(dates), len(elems)), np.nan)
    r = 0
    for se, ds, q in parts:
        for j, e in enumerate(se):
            Q[r:r + len(ds), col[int(e)]] = q[:, j]
        r += len(ds)
    return np.asarray(elems), np.asarray(dates, dtype="datetime64[s]"), Q


def _dry_percent(cfg, elems):
    """% of output records with the element dry, over all groups (new I/O
    out2d dryFlagElement; old I/O schout wetdry_elem). None without outputs."""
    import netCDF4
    from workflow.models.schism.postprocess import plot_common as pc
    pid, mdir = cfg["project_id"], model_dir(cfg)
    idx = np.asarray(elems) - 1
    order = np.argsort(idx)
    dry = np.zeros(idx.size)
    n = 0
    for gid in list_groups(cfg):
        out = mdir / f"R{pid}" / f"R{pid}_{gid}" / "outputs"
        files = pc.list_output_stacks(out, "out2d")
        var = "dryFlagElement"
        if not files:
            files, var = pc.list_oldio_stacks(out), "wetdry_elem"
        for f in files:
            try:
                with netCDF4.Dataset(str(f)) as nc:
                    if var not in nc.variables:
                        continue
                    d = np.ma.filled(nc[var][:, idx[order]], 0)
            except (OSError, RuntimeError) as ex:
                print(f"  {f.name}: unreadable ({ex}), left out")
                continue
            dry[order] += (np.asarray(d) > 0.5).sum(axis=0)
            n += d.shape[0]
    if n == 0:
        return None, 0
    return 100.0 * dry / n, n


def _mesh(cfg):
    """lon, lat, depth, triangles (quads split), element node table 0-based
    (-1 for the 4th node of a triangle)."""
    from workflow.core.vgrid import read_hgrid
    fix = model_dir(cfg) / "fix"
    f = fix / "hgrid.ll" if (fix / "hgrid.ll").exists() else fix / "hgrid.gr3"
    x, y, dp, i34, conn = read_hgrid(f)
    el = np.asarray(conn, dtype=np.int64) - 1
    quad = el[:, 3] >= 0
    tris = np.vstack([el[:, :3], el[quad][:, [0, 2, 3]]])
    return np.asarray(x), np.asarray(y), np.asarray(dp), tris, el


# =============================================================================
# Plot
# =============================================================================

def _figure(cfg, tri, depth, extent, title, values, xs, ys, kind,
            cbar_label, out_path, dates_range=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates
    from matplotlib.colors import LogNorm, Normalize
    from workflow.core.plot_style import (_draw_boundaries, _aspect_figsize,
                                          TITLE_FS, LABEL_FS, TICK_FS, CBAR_FS)
    x0, x1, y0, y1 = extent
    lon_span, lat_span = max(x1 - x0, 1e-6), max(y1 - y0, 1e-6)
    if lon_span >= lat_span:
        fw, fh = _aspect_figsize(x0, x1, y0, y1)
        if lon_span > 2 * lat_span:
            fw, fh = 9.0 + 1.0, float(np.clip(8.0 * lat_span / lon_span, 2.5, 5.0))
    else:
        fw, fh = _aspect_figsize(x0, x1, y0, y1)
    fig, ax = plt.subplots(figsize=(fw, fh), constrained_layout=True)

    lo, hi = cfg.get("river_flow_background_lim", [-200, 50])
    ax.tripcolor(tri, -np.asarray(depth), shading="gouraud", cmap="Greys_r",
                 vmin=float(lo), vmax=float(hi), rasterized=True, zorder=1)
    _draw_boundaries(ax, cfg["_rf_boundaries"])
    iso = cfg.get("isobaths", [200, 2000])
    if iso:
        try:
            ax.tricontour(tri, np.asarray(depth), levels=[float(v) for v in iso],
                          colors="k", linewidths=0.4, alpha=0.6, zorder=4)
        except Exception:
            pass

    cmap = cfg.get("river_flow_cmap", "RdYlBu_r")
    s = float(cfg.get("river_flow_marker_size", 28))
    v = np.asarray(values, dtype="f8")
    ok = np.isfinite(v)
    if kind == "flow":
        pos = v[ok & (v > 0)]
        vmin = float(np.min(pos)) if pos.size else 1e-3
        vmax = float(np.max(pos)) if pos.size else 1.0
        if vmax <= vmin:
            vmax = vmin * 10
        norm = LogNorm(vmin=vmin, vmax=vmax)
        v = np.where(ok, np.maximum(v, vmin), v)    # zero flow at the low end
    elif kind == "date":
        norm = Normalize(*dates_range)
    else:
        norm = Normalize(0, 100)
    # plotted low to high so the largest values sit on top
    order = np.argsort(np.where(ok, v, -np.inf))
    order = order[ok[order]]
    # white halo under each marker so it shows on black and white ground
    ax.scatter(xs[order], ys[order], s=s * 2.0, c="white", linewidths=0,
               zorder=5)
    sc = ax.scatter(xs[order], ys[order], c=v[order], cmap=cmap, norm=norm,
                    s=s, edgecolor="k", linewidth=0.4, zorder=6)
    cbar = fig.colorbar(sc, ax=ax, location="right", pad=0.02,
                        fraction=0.046, shrink=0.9)
    cbar.set_label(cbar_label, fontsize=CBAR_FS)
    cbar.ax.tick_params(labelsize=TICK_FS)
    if kind == "date":
        loc = mdates.AutoDateLocator()
        cbar.ax.yaxis.set_major_locator(loc)
        cbar.ax.yaxis.set_major_formatter(mdates.DateFormatter("%Y-%m-%d"))

    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_xlabel("Longitude (°E)", fontsize=LABEL_FS)
    ax.set_ylabel("Latitude (°N)", fontsize=LABEL_FS)
    ax.tick_params(labelsize=TICK_FS)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=TITLE_FS, fontweight="bold", pad=10)
    fig.savefig(out_path, dpi=int(cfg.get("river_flow_dpi", 200)),
                format="jpeg", bbox_inches="tight", pil_kwargs={"quality": 90})
    plt.close(fig)


def run_plot_river_flow(cfg: dict, config_dir=None):
    import matplotlib.tri as mtri
    import matplotlib.dates as mdates
    from workflow.core.plot_style import read_mesh_boundaries
    from workflow.models.schism.postprocess import plot_common as pc
    from workflow.models.schism.run.setup_run import _read_nml_int

    pid, mdir = cfg["project_id"], model_dir(cfg)
    out = _out_dir(cfg)
    print(f"\n{'='*60}\n  plot_river_flow for M{pid}\n{'='*60}")
    pn = mdir / "fix" / "param.nml"
    if pn.exists() and not _read_nml_int(pn, "if_source"):
        print("  if_source = 0 in fix/param.nml: no river sources, skipped.")
        return
    got = _discharge(cfg)
    if got is None:
        print("  no source.nc in any group: skipped.")
        return
    elems, dates, Q = got
    out.mkdir(parents=True, exist_ok=True)
    print(f"  {elems.size} source elements, {dates.size} daily records "
          f"({str(dates[0])[:10]} .. {str(dates[-1])[:10]})")

    x, y, dp, tris, el = _mesh(cfg)
    nodes = el[elems - 1]
    valid = nodes >= 0
    xs = np.where(valid, x[np.maximum(nodes, 0)], 0).sum(1) / valid.sum(1)
    ys = np.where(valid, y[np.maximum(nodes, 0)], 0).sum(1) / valid.sum(1)

    allnan = np.all(np.isnan(Q), axis=0)
    Qf = np.where(np.isnan(Q), -np.inf, Q)
    imax = np.argmax(Qf, axis=0)
    Qn = np.where(np.isnan(Q), np.inf, Q)
    imin = np.argmin(Qn, axis=0)
    stats = {
        "max": np.where(allnan, np.nan, np.nanmax(np.where(allnan, 0, Q), axis=0)),
        "min": np.where(allnan, np.nan, np.nanmin(np.where(allnan, 0, Q), axis=0)),
        "mean": np.where(allnan, np.nan, np.nanmean(np.where(allnan, 0, Q), axis=0)),
    }
    tnum = mdates.date2num(dates.astype("datetime64[ms]").astype(object))
    stats["tmax"] = np.where(allnan, np.nan, tnum[imax])
    stats["tmin"] = np.where(allnan, np.nan, tnum[imin])
    dry, nrec = _dry_percent(cfg, elems)
    if dry is None:
        print("  no out2d/schout outputs with dryFlagElement: dry map skipped.")
    else:
        stats["dry"] = dry
        print(f"  dry fraction from {nrec} output records")

    with open(out / "river_sources.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["element", "lon", "lat", "max_m3s", "max_date", "min_m3s",
                    "min_date", "mean_m3s", "dry_percent"])
        for k in np.argsort(-np.nan_to_num(stats["mean"], nan=-1)):
            w.writerow([int(elems[k]), f"{xs[k]:.5f}", f"{ys[k]:.5f}",
                        f"{stats['max'][k]:.4g}", str(dates[imax[k]])[:10],
                        f"{stats['min'][k]:.4g}", str(dates[imin[k]])[:10],
                        f"{stats['mean'][k]:.4g}",
                        "" if dry is None else f"{dry[k]:.1f}"])
    print(f"  Written: {out / 'river_sources.csv'}")

    tri = mtri.Triangulation(x, y, tris)
    f = mdir / "fix" / "hgrid.gr3"
    cfg = dict(cfg)
    try:
        cfg["_rf_boundaries"] = read_mesh_boundaries(f)
    except Exception:
        cfg["_rf_boundaries"] = None
    pad = pc.plot_padding(cfg)
    views = [("", [float(x.min()) - pad[0], float(x.max()) + pad[0],
                   float(y.min()) - pad[1], float(y.max()) + pad[1]])]
    views += [(f"zoom_{n}", e) for n, e in pc.plot_zooms(cfg, "river_flow")]
    span = f"{str(dates[0])[:10]} to {str(dates[-1])[:10]}"
    for sub, ext in views:
        odir = out / sub if sub else out
        odir.mkdir(parents=True, exist_ok=True)
        inside = ((xs >= ext[0]) & (xs <= ext[1])
                  & (ys >= ext[2]) & (ys <= ext[3]))
        for key, stem, title, clabel, kind in PLOTS:
            if key not in stats:
                continue
            vals = np.where(inside, stats[key], np.nan)
            if not np.isfinite(vals).any():
                continue
            note = ("prescribed (source.nc)" if kind in ("flow", "date")
                    else "dryFlagElement")
            _figure(cfg, tri, dp, ext,
                    f"{title}  |  {span}\n{int(inside.sum())} sources, {note}",
                    vals, xs, ys, kind, clabel, odir / f"{stem}.jpg",
                    dates_range=(tnum[0], tnum[-1]))
            print(f"  Written: {odir / (stem + '.jpg')}")
    (out / "plot_river_flow.done").touch()
    print(f"  plot_river_flow complete: {out}")


def main():
    ap = argparse.ArgumentParser(description="River source maps over the run")
    ap.add_argument("--config", required=True)
    a = ap.parse_args()
    run_plot_river_flow(load_config(Path(a.config)), a.config)


if __name__ == "__main__":
    main()
