"""
coho/evaluation/ocean/gliders.py
================================
Ocean glider temperature and salinity against the model (3D SCHISM output,
new I/O temperature_/salinity_/zCoordinates_ stacks or old I/O schout).

  download_gliders  (DTN, no login)
      OCSTrack get_gliders: the deployments of an ERDDAP glider server
      (gliders_server, default the U.S. IOOS Glider DAC) overlapping the
      domain box (domain.yaml, either longitude convention) and the period;
      the delayed-mode dataset of a deployment when it exists
      (gliders_prefer_delayed); quality flags applied; each dive or climb
      averaged in depth bins of gliders_bin_m that keep their own time,
      position and depth. Output: <gliders_obs_dir>/binned/... and the
      merged gliders_<start>_<end>.nc (gliders_obs_dir defaults to
      M{ID}/obs/gliders; point several runs at one folder to download once).

  collocate_gliders (SLURM: one task per run group, then a merge)
      Every bin collocated as a 3D point (OCSTrack): its k nearest nodes
      (gliders_n_nearest), each node's model column interpolated to the
      bin's depth at the nearest model time, inverse-distance weighted.
      Output in P{ID}/P{ID}_collocate_gliders/:
        groups/collocated_<var>_<group>.nc, collocated_<var>.nc,
        gliders_skill.csv (per variable, deployment and depth band),
        gliders_map.jpg (all tracks), tracks/<deployment>.jpg (one map per
        glider, coloured by time), gliders_scatter_<var>.jpg,
        gliders_by_depth_<var>.jpg, sections/<deployment>_<YYYY-MM>_<var>.jpg
        (map of the month's track, then depth-time sections along it:
        glider, model, model - glider), collocate_gliders.done.
      Points outside the mesh (inside its lon/lat box but over land or beyond
      the coast) are left out at the merge.
"""

import argparse
import sys
from datetime import date, timedelta
from pathlib import Path

from coho.core.compare import plot_lon, skill
from coho.core.config import group_date_range, list_groups, load_config, model_dir
from coho.evaluation import plot_common as pc

VARIABLES = ("temperature", "salinity")
OLD_IO_NAMES = {"temperature": "temp", "salinity": "salt"}
UNITS = {"temperature": "°C", "salinity": "psu"}


# =============================================================================
# Paths and settings
# =============================================================================

def obs_dir(cfg: dict) -> Path:
    d = cfg.get("gliders_obs_dir")
    if not d:
        return model_dir(cfg) / "obs" / "gliders"
    d = Path(str(d))
    return d if d.is_absolute() else Path(cfg["project_dir"]) / d


def out_dir(cfg: dict) -> Path:
    pid = cfg["project_id"]
    return model_dir(cfg) / f"P{pid}" / f"P{pid}_collocate_gliders"


def window(cfg: dict) -> tuple:
    s = date.fromisoformat(str(cfg.get("gliders_start") or cfg["start_date"])[:10])
    e = date.fromisoformat(str(cfg.get("gliders_end") or cfg["end_date"])[:10])
    return s, e


def variables(cfg: dict) -> list:
    v = cfg.get("gliders_vars") or list(VARIABLES)
    bad = [x for x in v if x not in VARIABLES]
    if bad:
        raise SystemExit(f"ERROR: gliders_vars {bad}: use {list(VARIABLES)}")
    return list(v)


def merged_file(cfg: dict):
    s, e = window(cfg)
    d = obs_dir(cfg)
    exact = d / f"gliders_{s}_{e}.nc"
    if exact.exists() and exact.stat().st_size > 0:
        return exact
    hits = [p for p in d.glob("gliders_*.nc") if p.stat().st_size > 0]
    return max(hits, key=lambda p: p.stat().st_mtime) if hits else None


# =============================================================================
# download_gliders
# =============================================================================

def run_download_gliders(cfg: dict) -> bool:
    try:
        from ocstrack.Observation.get_gliders import IOOS_GLIDER_ERDDAP, get_gliders
    except ImportError as exc:
        print(f"  ERROR: download_gliders needs OCSTrack >= 1.3: {exc}")
        return False
    s, e = window(cfg)
    d = obs_dir(cfg)
    d.mkdir(parents=True, exist_ok=True)
    server = str(cfg.get("gliders_server") or IOOS_GLIDER_ERDDAP)
    print(f"\n{'=' * 60}\n  Gliders {s} -> {e} from {server}\n"
          f"  box lon [{cfg['lon_min']}, {cfg['lon_max']}] "
          f"lat [{cfg['lat_min']}, {cfg['lat_max']}]\n  -> {d}\n{'=' * 60}")
    try:
        path = get_gliders(
            str(s), str(e), str(d),
            float(cfg["lon_min"]), float(cfg["lon_max"]),
            float(cfg["lat_min"]), float(cfg["lat_max"]),
            bin_m=float(cfg.get("gliders_bin_m", 2.0)),
            prefer_delayed=bool(cfg.get("gliders_prefer_delayed", True)),
            qc_good=tuple(cfg.get("gliders_qc_good", (1, 2))),
            qartod_good=tuple(cfg.get("gliders_qartod_good", (1, 2))),
            server=server)
    except Exception as exc:                       # network, server
        print(f"  ERROR: download_gliders failed: {exc}\n  Re-run: finished "
              f"deployment-months are skipped.")
        return False
    if path is None:
        print("  download_gliders: no glider data in the box for this period.")
        return False
    print(f"  download_gliders complete: {path}")
    return True


# =============================================================================
# collocate_gliders: one group
# =============================================================================

def groups_in_window(cfg: dict) -> list:
    s, e = window(cfg)
    return [g for g in list_groups(cfg)
            if group_date_range(cfg, g)[0] <= e and group_date_range(cfg, g)[1] >= s]


def _model(cfg: dict, gid: str, var: str, t0, t1):
    import numpy as np
    from coho.evaluation.plot_common import detect_output_format
    pid = cfg["project_id"]
    rundir = model_dir(cfg) / f"R{pid}" / f"R{pid}_{gid}"
    fmt = detect_output_format(rundir / "outputs")
    if fmt == "new":
        from ocstrack.Model.model import SCHISM
        return SCHISM(rundir=str(rundir),
                      model_dict={"var": var, "startswith": f"{var}_",
                                  "var_type": "3D_Profile",
                                  "zcor_var": "zCoordinates",
                                  "zcor_startswith": "zCoordinates_"},
                      start_date=np.datetime64(t0), end_date=np.datetime64(t1))
    if fmt == "old":
        from ocstrack.Model.model import UFS_SCHISM
        return UFS_SCHISM(rundir=str(rundir),
                          model_dict={"var": OLD_IO_NAMES[var],
                                      "var_type": "3D_Profile"},
                          start_date=np.datetime64(t0), end_date=np.datetime64(t1))
    return None


def collocate_group(cfg: dict, gid: str):
    """Collocate the glider bins of group gid's dates, per variable."""
    import numpy as np
    from ocstrack.Collocation.collocate import Collocate
    from ocstrack.Observation.glider import GliderData

    gdir = out_dir(cfg) / "groups"
    gdir.mkdir(parents=True, exist_ok=True)
    obs_file = merged_file(cfg)
    if obs_file is None:
        raise SystemExit(f"ERROR: no gliders_*.nc in {obs_dir(cfg)}; run "
                         f"download_gliders first.")
    s, e = window(cfg)
    gs, ge = group_date_range(cfg, gid)
    t0, t1 = max(s, gs), min(e, ge) + timedelta(days=1)
    for var in variables(cfg):
        out_nc = gdir / f"collocated_{var}_{gid}.nc"
        empty = gdir / f"collocated_{var}_{gid}.empty"
        if out_nc.exists() or empty.exists():
            print(f"  [{gid} {var}] already done, skipping.")
            continue
        obs = GliderData(str(obs_file))
        obs.filter_by_time(str(t0), str(np.datetime64(str(t1)) - np.timedelta64(1, "s")))
        if cfg.get("gliders_max_depth") is not None:
            obs.filter_by_depth(max_depth=float(cfg["gliders_max_depth"]))
        if var not in obs.ds or obs.ds.sizes.get("time", 0) == 0 \
                or not np.isfinite(obs.ds[var].values).any():
            print(f"  [{gid} {var}] no glider {var} between {t0} and {t1}.")
            empty.touch()
            continue
        model = _model(cfg, gid, var, t0, t1)
        if model is None or not model.files:
            print(f"  [{gid} {var}] no 3D model output for {t0} -> {t1}, "
                  f"skipping (nothing written).")
            continue
        print(f"  [{gid} {var}] {obs.ds.sizes['time']} glider bins x "
              f"{len(model.files)} model file(s)")
        ds = Collocate(model_run=model, observation=obs,
                       n_nearest=int(cfg.get("gliders_n_nearest", 3))).run()
        if ds.sizes.get("time", 0) == 0:
            empty.touch()
            continue
        tmp = out_nc.with_suffix(".nc.tmp")
        ds.to_netcdf(tmp)
        tmp.replace(out_nc)
        print(f"  [{gid} {var}] {ds.sizes['time']} points -> {out_nc.name}")


# =============================================================================
# collocate_gliders: merge, skill, plots
# =============================================================================

def _depth_bands(cfg: dict) -> list:
    edges = list(cfg.get("gliders_depth_bands") or [0, 50, 200, 6000])
    return list(zip(edges[:-1], edges[1:]))


def _frame(ds, var: str):
    import numpy as np
    import pandas as pd
    return pd.DataFrame({
        "time": pd.to_datetime(ds["time"].values),
        "lon": np.asarray(ds["lon"].values, float),
        "lat": np.asarray(ds["lat"].values, float),
        "depth": np.asarray(ds["depth"].values, float),
        "obs": np.asarray(ds[f"obs_{var}"].values, float),
        "mod": np.asarray(ds[f"model_{var}"].values, float),
        "deployment": (np.asarray(ds["obs_deployment"].values).astype(str)
                       if "obs_deployment" in ds else "glider"),
    })


def skill_table(cfg: dict, frames: dict):
    import pandas as pd
    rows = []
    for var, df in frames.items():
        groups = [("all", df)] + list(df.groupby("deployment"))
        for dep, g in groups:
            rows.append({"variable": var, "deployment": dep, "depth": "all",
                         **skill(g["obs"].values, g["mod"].values)})
            for lo, hi in _depth_bands(cfg):
                b = g[(g["depth"] >= lo) & (g["depth"] < hi)]
                rows.append({"variable": var, "deployment": dep,
                             "depth": f"{lo:g}-{hi:g}",
                             **skill(b["obs"].values, b["mod"].values)})
    return pd.DataFrame(rows)


def _boundaries(cfg: dict):
    from coho.core.plot_style import read_mesh_boundaries
    for name in ("hgrid.gr3", "hgrid.ll"):
        p = model_dir(cfg) / "fix" / name
        if p.exists():
            try:
                return read_mesh_boundaries(p)
            except Exception as exc:
                print(f"  [gliders] could not read {p.name}: {exc}")
    return None


def make_plots(cfg: dict, frames: dict, odir: Path, label: str):
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from coho.core.plot_style import (PADDING_LAT, PADDING_LON, _aspect_figsize,
                                      _draw_boundaries)

    dpi = int(cfg.get("gliders_dpi", 150))
    any_df = next(iter(frames.values()))
    deps = sorted(set().union(*[set(f["deployment"]) for f in frames.values()]))
    colors = plt.get_cmap("tab10").colors

    # -- map of the tracks --------------------------------------------------
    bnd = _boundaries(cfg)
    t0, t1 = window(cfg)
    if bnd is not None and "mesh_extent" in bnd:
        x0, x1, y0, y1 = bnd["mesh_extent"]
        fw, fh = _aspect_figsize(x0 - PADDING_LON, x1 + PADDING_LON,
                                 y0 - PADDING_LAT, y1 + PADDING_LAT)
    else:
        fw, fh = 10.0, 6.0
    # all tracks, one colour per deployment, no legend (names are in the
    # per-glider maps and sections)
    fig, ax = plt.subplots(figsize=(fw, fh), constrained_layout=True)
    _draw_boundaries(ax, bnd)
    for i, dep in enumerate(deps):
        d = any_df[any_df["deployment"] == dep]
        ax.plot(plot_lon(cfg, d["lon"].values), d["lat"].values, ".", ms=1.5,
                color=colors[i % 10])
    if bnd is not None and "mesh_extent" in bnd:
        ax.set_xlim(x0 - PADDING_LON, x1 + PADDING_LON)
        ax.set_ylim(y0 - PADDING_LAT, y1 + PADDING_LAT)
    ax.set_aspect("equal")
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title(f"Glider tracks ({len(deps)} deployments)", fontweight="bold")
    fig.savefig(odir / "gliders_map.jpg", dpi=dpi)
    plt.close(fig)

    # one map per glider, coloured by time
    tdir = odir / "tracks"
    tdir.mkdir(exist_ok=True)
    for dep in deps:
        d = any_df[any_df["deployment"] == dep]
        fig, ax = plt.subplots(figsize=(fw + 1.2, fh), constrained_layout=True)
        sc = pc.track_map(ax, cfg, bnd, d["lon"].values, d["lat"].values,
                          d["time"].values, t0, t1, s=4,
                          title=f"{dep}: {d['time'].min():%Y-%m-%d} to "
                                f"{d['time'].max():%Y-%m-%d}")
        pc.time_colorbar(fig, sc, ax)
        fig.savefig(tdir / f"{dep}.jpg", dpi=dpi)
        plt.close(fig)

    for var, df in frames.items():
        ok = np.isfinite(df["obs"]) & np.isfinite(df["mod"])
        d = df[ok]
        if d.empty:
            continue
        unit = UNITS[var]
        # -- scatter --------------------------------------------------------
        sk = skill(d["obs"].values, d["mod"].values)
        lim = (cfg.get("gliders_limits") or {}).get(var) or {}

        def auto_range():
            a, b = np.nanpercentile(np.r_[d["obs"], d["mod"]], [0.5, 99.5])
            return a - 0.05 * (b - a), b + 0.05 * (b - a)

        lo, hi = pc.plot_range({"r": lim.get("value")}, "r", auto_range)
        fig, ax = plt.subplots(figsize=(5.5, 5), constrained_layout=True)
        h = ax.hist2d(d["obs"], d["mod"], bins=100, range=[[lo, hi], [lo, hi]],
                      norm=LogNorm(), cmap="viridis", cmin=1)
        fig.colorbar(h[3], ax=ax, label="points")
        ax.plot([lo, hi], [lo, hi], "k--", lw=0.8)
        ax.set_xlabel(f"glider {var} ({unit})")
        ax.set_ylabel(f"{label} {var} ({unit})")
        ax.set_title(f"Glider {var}", fontweight="bold")
        ax.text(0.03, 0.97, f"n = {sk['n']:,}\nbias = {sk['bias']:+.3f}\n"
                f"RMSE = {sk['rmse']:.3f}\nr = {sk['r']:.2f}",
                transform=ax.transAxes, va="top", fontsize=9,
                bbox=dict(facecolor="white", alpha=0.85, edgecolor="0.7"))
        fig.savefig(odir / f"gliders_scatter_{var}.jpg", dpi=dpi)
        plt.close(fig)

        # -- bias and RMSE by depth, per deployment ---------------------------
        dz = float(cfg.get("gliders_profile_dz", 10.0))
        fig, axs = plt.subplots(2, 1, figsize=(7, 11), constrained_layout=True)
        for i, dep in enumerate(deps):
            g = d[d["deployment"] == dep]
            if g.empty:
                continue
            zb = (np.floor(g["depth"] / dz) + 0.5) * dz
            e = (g["mod"] - g["obs"]).groupby(zb)
            cnt = e.count()
            keep = cnt.index[cnt >= 10]
            axs[0].plot(e.mean()[keep], keep, "-", color=colors[i % 10], label=dep)
            axs[1].plot(np.sqrt((e.apply(lambda x: (x ** 2).mean()))[keep]), keep,
                        "-", color=colors[i % 10], label=dep)
        axs[0].axvline(0, color="k", lw=0.6)
        axs[0].set_xlabel(f"bias, model - glider ({unit})")
        axs[1].set_xlabel(f"RMSE ({unit})")
        for ax in axs:
            ax.set_ylabel("depth (m)")
            ax.invert_yaxis()
        for ax in axs:
            ax.grid(alpha=0.3)
        axs[1].legend(fontsize=7)
        fig.suptitle(f"{var} error by depth ({dz:g} m bins, >= 10 points)",
                     fontweight="bold")
        fig.savefig(odir / f"gliders_by_depth_{var}.jpg", dpi=dpi)
        plt.close(fig)

        # -- depth-time sections along each track, per month -------------------
        sdir = odir / "sections"
        sdir.mkdir(exist_ok=True)
        vlo, vhi = pc.plot_range({"r": lim.get("value")}, "r",
                                 lambda: tuple(np.nanpercentile(d["obs"], [1, 99])))
        dlim = float(np.nanpercentile(np.abs(d["mod"] - d["obs"]), 95))
        dlo, dhi = pc.plot_range({"r": lim.get("diff")}, "r", (-dlim, dlim))
        for dep in deps:
            g = d[d["deployment"] == dep]
            for month, gm in g.groupby(g["time"].dt.strftime("%Y-%m")):
                if len(gm) < 20:
                    continue
                fig, axm, axs = pc.section_figure(bnd)
                sc = pc.track_map(axm, cfg, bnd, gm["lon"].values, gm["lat"].values,
                                  gm["time"].values, gm["time"].min(),
                                  gm["time"].max(), s=4, title=f"{dep} track, {month}")
                pc.time_colorbar(fig, sc, axm, fmt="%m-%d")
                for ax, v, title, cmap, a, b in (
                        (axs[0], gm["obs"], "glider", "viridis", vlo, vhi),
                        (axs[1], gm["mod"], label, "viridis", vlo, vhi),
                        (axs[2], gm["mod"] - gm["obs"], f"{label} - glider",
                         "RdBu_r", dlo, dhi)):
                    sc = ax.scatter(gm["time"], gm["depth"], c=v, s=2, cmap=cmap,
                                    vmin=a, vmax=b, rasterized=True)
                    fig.colorbar(sc, ax=ax, label=unit, pad=0.01)
                    ax.set_ylabel("depth (m)")
                    ax.invert_yaxis()
                    ax.set_title(title, fontweight="bold", loc="left")
                sk = skill(gm["obs"].values, gm["mod"].values)
                fig.suptitle(f"{dep}  {month}  {var}: n {sk['n']:,}, bias "
                             f"{sk['bias']:+.3f}, RMSE {sk['rmse']:.3f} {unit}",
                             fontweight="bold")
                fig.savefig(sdir / f"{dep}_{month}_{var}.jpg", dpi=dpi)
                plt.close(fig)
    print(f"  [gliders] plots -> {odir}")


def run_merge(cfg: dict):
    import numpy as np
    import xarray as xr
    odir = out_dir(cfg)
    gdir = odir / "groups"
    frames = {}
    for var in variables(cfg):
        files = sorted(gdir.glob(f"collocated_{var}_*.nc")) if gdir.exists() else []
        if not files:
            print(f"  [gliders] no collocated {var} group file in {gdir}.")
            continue
        parts = []
        for f in files:
            with xr.open_dataset(f) as ds:
                parts.append(ds.load())
        ds = xr.concat(parts, dim="time", combine_attrs="drop_conflicts").sortby("time")
        # the domain box holds points over land or beyond the coast of an
        # irregular mesh: keep only the points inside a mesh triangle
        inside = pc.inside_domain(cfg, ds["lon"].values, ds["lat"].values)
        if (~inside).any():
            out = ds.isel(time=~inside)
            deps_out = (sorted(set(np.asarray(out["obs_deployment"].values).astype(str)))
                        if "obs_deployment" in out else [])
            print(f"  [gliders] {int((~inside).sum())} {var} point(s) outside the "
                  f"mesh left out" + (f" (deployments: {', '.join(deps_out)})"
                                      if deps_out else ""))
            ds = ds.isel(time=inside)
        ds.to_netcdf(odir / f"collocated_{var}.nc")
        frames[var] = _frame(ds, var)
        print(f"  merged {len(files)} group file(s): {ds.sizes['time']} {var} "
              f"points -> collocated_{var}.nc")
    if not frames:
        raise SystemExit("ERROR: nothing collocated.")
    tab = skill_table(cfg, frames)
    tab.to_csv(odir / "gliders_skill.csv", index=False, float_format="%.4f")
    print(tab[tab["deployment"] == "all"].round(3).to_string(index=False))
    make_plots(cfg, frames, odir, label=f"M{cfg['project_id']}")
    (odir / "collocate_gliders.done").touch()


# =============================================================================
# CLI (SLURM tasks)
# =============================================================================

def main():
    ap = argparse.ArgumentParser(description="glider collocation tasks")
    ap.add_argument("--config", required=True)
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("group")
    g.add_argument("--group", required=True)
    sub.add_parser("merge")
    sub.add_parser("download")
    a = ap.parse_args()
    cfg = load_config(Path(a.config))
    if a.cmd == "group":
        collocate_group(cfg, a.group)
    elif a.cmd == "merge":
        run_merge(cfg)
    else:
        sys.exit(0 if run_download_gliders(cfg) else 1)


if __name__ == "__main__":
    main()
