"""
models/schism_mice/postprocess/icesat2.py
=========================================
Sea-ice freeboard against ICESat-2 ATL10 (along track), for the ice models
(schism_mice, schism_wwm_mice: SCHISM's ice module; ufs_schism_cice: CICE).

  download_icesat2  (DTN, NASA Earthdata Login in ~/.netrc)
      OCSTrack get_icesat2: ATL10 v007 granules over the domain box
      (domain.yaml lon_min/lon_max/lat_min/lat_max, either longitude
      convention), streamed and averaged in along-track bins (icesat2_bin_m,
      default 5 km per beam). Output: <icesat2_obs_dir>/binned/<granule>.nc
      and the merged icesat2_atl10_<start>_<end>.nc. icesat2_obs_dir
      defaults to M{ID}/obs/icesat2; point several runs at one folder to
      download once.

  collocate_icesat2 (SLURM: one task per run group, then a merge)
      Model total freeboard of the ice floes, from the cell-mean ice and snow
      volumes divided by the concentration (OCSTrack Model.seaice):
        schism_mice / schism_wwm_mice: SCHISM out2d iceTracer_1..3
        ufs_schism_cice:               CICE history hi, hs, aice
      collocated with the bins (OCSTrack Collocate, icesat2_n_nearest
      neighbours, inverse-distance weighted, nearest model time).
      Output in P{ID}/P{ID}_collocate_icesat2/:
        groups/collocated_fb_<group>.nc, collocated_fb.nc,
        icesat2_skill.csv, icesat2_monthly_skill.csv, plots (*.jpg),
        collocate_icesat2.done

ATL10 only covers ice above 50 % concentration and at least 25 km from the
coast, so this tests the pack ice, not the marginal or coastal ice.
"""

import argparse
import sys
from datetime import date, timedelta
from pathlib import Path

from coho.core.config import group_date_range, list_groups, load_config, model_dir

SCHISM_ICE_MODELS = ("schism_mice", "schism_wwm_mice")
CICE_MODELS = ("ufs_schism_cice",)


# =============================================================================
# Paths and settings
# =============================================================================

def obs_dir(cfg: dict) -> Path:
    """Folder of the ICESat-2 download (icesat2_obs_dir, default
    M{ID}/obs/icesat2). A relative path is taken from the project folder."""
    d = cfg.get("icesat2_obs_dir")
    if not d:
        return model_dir(cfg) / "obs" / "icesat2"
    d = Path(str(d))
    return d if d.is_absolute() else Path(cfg["project_dir"]) / d


def out_dir(cfg: dict) -> Path:
    pid = cfg["project_id"]
    return model_dir(cfg) / f"P{pid}" / f"P{pid}_collocate_icesat2"


def window(cfg: dict) -> tuple:
    """(start, end) dates of the comparison (icesat2_start / icesat2_end,
    default start_date / end_date); end inclusive."""
    s = date.fromisoformat(str(cfg.get("icesat2_start") or cfg["start_date"])[:10])
    e = date.fromisoformat(str(cfg.get("icesat2_end") or cfg["end_date"])[:10])
    return s, e


def merged_file(cfg: dict):
    """The merged ATL10 file covering the window, or None. Prefers the file
    named for exactly this window, else the newest icesat2_atl10_*.nc."""
    s, e = window(cfg)
    d = obs_dir(cfg)
    exact = d / f"icesat2_atl10_{s}_{e}.nc"
    if exact.exists() and exact.stat().st_size > 0:
        return exact
    hits = [p for p in d.glob("icesat2_atl10_*.nc") if p.stat().st_size > 0]
    return max(hits, key=lambda p: p.stat().st_mtime) if hits else None


def _model_kind(cfg: dict) -> str:
    m = str(cfg.get("model_type", "")).lower()
    if m in SCHISM_ICE_MODELS:
        return "schism"
    if m in CICE_MODELS:
        return "cice"
    raise SystemExit(f"ERROR: ICESat-2 freeboard needs an ice model "
                     f"({', '.join(SCHISM_ICE_MODELS + CICE_MODELS)}); "
                     f"model_type is '{m}'.")


# =============================================================================
# download_icesat2
# =============================================================================

def run_download_icesat2(cfg: dict) -> bool:
    """Download and bin ATL10 over the domain box; False on failure (the
    workflow goes on, the collocation step reports the missing file)."""
    try:
        from ocstrack.Observation.get_icesat2 import get_icesat2
    except ImportError as exc:
        print(f"  ERROR: download_icesat2 needs OCSTrack >= 1.3 and earthaccess "
              f"(pip install --upgrade \"ocstrack[icesat2]>=1.3\"): {exc}")
        return False
    s, e = window(cfg)
    d = obs_dir(cfg)
    d.mkdir(parents=True, exist_ok=True)
    print(f"\n{'=' * 60}\n  ICESat-2 ATL10 freeboard {s} -> {e}\n"
          f"  box lon [{cfg['lon_min']}, {cfg['lon_max']}] "
          f"lat [{cfg['lat_min']}, {cfg['lat_max']}]\n  -> {d}\n{'=' * 60}")
    try:
        path = get_icesat2(
            str(s), str(e), str(d),
            float(cfg["lon_min"]), float(cfg["lon_max"]),
            float(cfg["lat_min"]), float(cfg["lat_max"]),
            bin_m=float(cfg.get("icesat2_bin_m", 5000.0)),
            max_quality=int(cfg.get("icesat2_max_quality", 3)),
            strong_only=bool(cfg.get("icesat2_strong_only", False)),
            min_segments=int(cfg.get("icesat2_min_segments", 5)))
    except Exception as exc:                     # login, network, ...
        print(f"  ERROR: download_icesat2 failed: {exc}\n"
              f"  Needs a NASA Earthdata Login in ~/.netrc "
              f"(machine urs.earthdata.nasa.gov). Re-run: finished granules "
              f"are skipped.")
        return False
    if path is None:
        print("  download_icesat2: no ATL10 freeboard in the box for this "
              "period (ATL10 needs > 50 % ice concentration, >= 25 km "
              "from the coast).")
        return False
    print(f"  download_icesat2 complete: {path}")
    return True


# =============================================================================
# collocate_icesat2: one group
# =============================================================================

def groups_in_window(cfg: dict) -> list:
    s, e = window(cfg)
    out = []
    for g in list_groups(cfg):
        gs, ge = group_date_range(cfg, g)
        if gs <= e and ge >= s:
            out.append(g)
    return out


def _model(cfg: dict, gid: str, t0, t1):
    import numpy as np
    pid = cfg["project_id"]
    rundir = model_dir(cfg) / f"R{pid}" / f"R{pid}_{gid}"
    md = {"var": "freeboard", "var_type": "2D"}
    if cfg.get("icesat2_ice_vars"):
        md["ice_vars"] = dict(cfg["icesat2_ice_vars"])
    for k in ("rho_ice", "rho_snow", "rho_water"):
        if cfg.get(f"icesat2_{k}") is not None:
            md[k] = float(cfg[f"icesat2_{k}"])
    if _model_kind(cfg) == "schism":
        from ocstrack.Model.model import SCHISM
        md["startswith"] = "out2d_"
        return SCHISM(rundir=str(rundir), model_dict=md,
                      start_date=np.datetime64(t0), end_date=np.datetime64(t1))
    from ocstrack.Model.model import CICE
    grid = model_dir(cfg) / "fix" / "cice" / "grid_cice.nc"
    return CICE(str(rundir), md, np.datetime64(t0), np.datetime64(t1),
                grid_file=str(grid) if grid.exists() else None)


def collocate_group(cfg: dict, gid: str) -> Path:
    """Collocate the bins of group gid's dates; writes
    groups/collocated_fb_<gid>.nc (or .empty when there is nothing)."""
    import numpy as np
    from ocstrack.Collocation.collocate import Collocate
    from ocstrack.Observation.icesat2 import IceSat2Data

    gdir = out_dir(cfg) / "groups"
    gdir.mkdir(parents=True, exist_ok=True)
    out_nc = gdir / f"collocated_fb_{gid}.nc"
    empty = gdir / f"collocated_fb_{gid}.empty"
    if out_nc.exists() or empty.exists():
        print(f"  [{gid}] already done, skipping.")
        return out_nc

    obs_file = merged_file(cfg)
    if obs_file is None:
        raise SystemExit(f"ERROR: no icesat2_atl10_*.nc in {obs_dir(cfg)}; "
                         f"run download_icesat2 first.")
    s, e = window(cfg)
    gs, ge = group_date_range(cfg, gid)
    t0, t1 = max(s, gs), min(e, ge) + timedelta(days=1)   # [t0, t1)

    obs = IceSat2Data(str(obs_file))
    obs.filter_by_time(str(t0), str(np.datetime64(str(t1)) - np.timedelta64(1, "s")))
    if bool(cfg.get("icesat2_strong_only", False)):
        obs.filter_strong_beams()
    n_obs = obs.ds.sizes.get("time", 0)
    if n_obs == 0:
        print(f"  [{gid}] no ICESat-2 bins between {t0} and {t1}.")
        empty.touch()
        return out_nc

    model = _model(cfg, gid, t0, t1)
    if not model.files:
        print(f"  [{gid}] no model output for {t0} -> {t1}, skipping "
              f"(nothing written; re-run once the output exists).")
        return out_nc

    print(f"  [{gid}] {n_obs} bins x {len(model.files)} model file(s)")
    ds = Collocate(model_run=model, observation=obs,
                   n_nearest=int(cfg.get("icesat2_n_nearest", 3))).run()
    if ds.sizes.get("time", 0) == 0:
        print(f"  [{gid}] no collocated bin.")
        empty.touch()
        return out_nc
    tmp = out_nc.with_suffix(".nc.tmp")
    ds.to_netcdf(tmp)
    tmp.replace(out_nc)
    print(f"  [{gid}] {ds.sizes['time']} collocated bins -> {out_nc.name}")
    return out_nc


# =============================================================================
# collocate_icesat2: merge, skill, plots
# =============================================================================

def skill(obs, mod) -> dict:
    """Bias, RMSE, correlation, least-squares slope/intercept, n."""
    import numpy as np
    ok = np.isfinite(obs) & np.isfinite(mod)
    o, m = obs[ok], mod[ok]
    out = {"n": int(ok.sum()), "mean_obs": np.nan, "mean_model": np.nan,
           "bias": np.nan, "rmse": np.nan, "r": np.nan,
           "slope": np.nan, "intercept": np.nan}
    if o.size == 0:
        return out
    out.update(mean_obs=float(o.mean()), mean_model=float(m.mean()),
               bias=float((m - o).mean()),
               rmse=float(np.sqrt(((m - o) ** 2).mean())))
    if o.size > 2 and np.std(o) > 0 and np.std(m) > 0:
        out["r"] = float(np.corrcoef(o, m)[0, 1])
        out["slope"], out["intercept"] = (float(v) for v in np.polyfit(o, m, 1))
    return out


def plot_lon(cfg: dict, lon):
    """Longitudes in the domain's convention (domain.yaml lon_reference:
    '360' -> 0..360, else -180..180), so a domain across the dateline (or
    the Greenwich meridian) plots in one piece."""
    import numpy as np
    lon = np.asarray(lon, dtype=float)
    if str(cfg.get("lon_reference", "180")) == "360":
        return lon % 360.0
    return ((lon + 180.0) % 360.0) - 180.0


def _boundaries(cfg: dict):
    from coho.core.plot_style import read_mesh_boundaries
    for name in ("hgrid.gr3", "hgrid.ll"):
        p = model_dir(cfg) / "fix" / name
        if p.exists():
            try:
                return read_mesh_boundaries(p)
            except Exception as exc:
                print(f"  [icesat2] could not read {p.name}: {exc}")
    return None


def make_plots(cfg: dict, ds, odir: Path, label: str = "model"):
    """Scatter, monthly skill and maps of the collocated bins."""
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from coho.core.plot_style import PADDING_LAT, PADDING_LON, _draw_boundaries

    dpi = int(cfg.get("icesat2_dpi", 150))
    obs = np.asarray(ds["obs_freeboard"].values, dtype=float)
    mod = np.asarray(ds["model_freeboard_weighted"].values, dtype=float)
    ok = np.isfinite(obs) & np.isfinite(mod)
    if ok.sum() == 0:
        print("  [icesat2] no finite collocated pair, no plots.")
        return
    t = pd.to_datetime(np.asarray(ds["time_obs"].values))
    lon = plot_lon(cfg, ds["lon_obs"].values)
    lat = np.asarray(ds["lat_obs"].values, dtype=float)

    # -- scatter ------------------------------------------------------------
    sk = skill(obs, mod)
    hi = float(np.nanpercentile(np.r_[obs[ok], mod[ok]], 99.5)) * 1.05
    fig, ax = plt.subplots(figsize=(5.5, 5), constrained_layout=True)
    h = ax.hist2d(obs[ok], mod[ok], bins=80, range=[[0, hi], [0, hi]],
                  norm=LogNorm(), cmap="viridis")
    fig.colorbar(h[3], ax=ax, label="bins")
    ax.plot([0, hi], [0, hi], "k--", lw=0.8)
    ax.set_xlabel("ICESat-2 ATL10 total freeboard (m)")
    ax.set_ylabel(f"{label} total freeboard (m)")
    ax.set_title("Sea-ice freeboard, ICESat-2 vs model", fontweight="bold")
    ax.text(0.03, 0.97, f"n = {sk['n']}\nbias = {sk['bias']:+.3f} m\n"
            f"RMSE = {sk['rmse']:.3f} m\nr = {sk['r']:.2f}\n"
            f"y = {sk['slope']:.2f}x {sk['intercept']:+.3f}",
            transform=ax.transAxes, va="top", ha="left", fontsize=9,
            bbox=dict(facecolor="white", alpha=0.85, edgecolor="0.7"))
    fig.savefig(odir / "icesat2_scatter.jpg", dpi=dpi)
    plt.close(fig)

    # -- monthly skill ------------------------------------------------------
    df = pd.DataFrame({"month": t.to_period("M"), "obs": obs, "mod": mod})[ok]
    rows = [{"month": str(m), **skill(g["obs"].values, g["mod"].values)}
            for m, g in df.groupby("month")]
    monthly = pd.DataFrame(rows)
    monthly.to_csv(odir / "icesat2_monthly_skill.csv", index=False)
    if len(monthly):
        fig, ax = plt.subplots(2, 1, figsize=(7, 5.5), sharex=True,
                               constrained_layout=True)
        x = np.arange(len(monthly))
        ax[0].plot(x, monthly["mean_obs"], "ko-", label="ICESat-2")
        ax[0].plot(x, monthly["mean_model"], "s-", color="tab:blue", label=label)
        ax[0].set_ylabel("mean freeboard (m)")
        ax[0].legend(fontsize=8)
        ax[1].bar(x - 0.2, monthly["bias"], 0.4, label="bias", color="tab:red")
        ax[1].bar(x + 0.2, monthly["rmse"], 0.4, label="RMSE", color="tab:gray")
        ax[1].axhline(0, color="k", lw=0.6)
        ax[1].set_ylabel("m")
        ax[1].legend(fontsize=8)
        ax[1].set_xticks(x)
        ax[1].set_xticklabels([f"{m}\n(n={n})" for m, n in
                               zip(monthly["month"], monthly["n"])], fontsize=7)
        fig.suptitle("Sea-ice freeboard by month", fontweight="bold")
        fig.savefig(odir / "icesat2_monthly.jpg", dpi=dpi)
        plt.close(fig)

    # -- maps: observed, model, model - observed ------------------------------
    bnd = _boundaries(cfg)
    if bnd is not None and "mesh_extent" in bnd:
        x0, x1, y0, y1 = bnd["mesh_extent"]
        x0, x1 = x0 - PADDING_LON, x1 + PADDING_LON
        y0, y1 = y0 - PADDING_LAT, y1 + PADDING_LAT
    else:
        x0, x1 = float(lon[ok].min()) - 1, float(lon[ok].max()) + 1
        y0, y1 = float(lat[ok].min()) - 0.5, float(lat[ok].max()) + 0.5
    vmax = float(np.nanpercentile(obs[ok], 98))
    dlim = float(np.nanpercentile(np.abs(mod[ok] - obs[ok]), 95))
    panels = ((obs, "ICESat-2", "viridis", 0, vmax),
              (mod, label, "viridis", 0, vmax),
              (mod - obs, f"{label} - ICESat-2", "RdBu_r", -dlim, dlim))
    fig, axs = plt.subplots(1, 3, figsize=(16, 5), constrained_layout=True)
    # largest differences drawn last, so they are not hidden under others
    order = np.argsort(np.abs(mod - obs))
    k = order[ok[order]]
    for ax, (v, title, cmap, lo, hi_) in zip(axs, panels):
        sc = ax.scatter(lon[k], lat[k], c=v[k], s=3, cmap=cmap, vmin=lo,
                        vmax=hi_, rasterized=True)
        fig.colorbar(sc, ax=ax, label="m", shrink=0.85)
        _draw_boundaries(ax, bnd)
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        ax.set_title(title, fontweight="bold")
        ax.set_xlabel("Longitude")
    axs[0].set_ylabel("Latitude")
    fig.suptitle("Total freeboard along the ICESat-2 tracks "
                 f"({t[ok].min():%Y-%m-%d} to {t[ok].max():%Y-%m-%d})",
                 fontweight="bold")
    fig.savefig(odir / "icesat2_maps.jpg", dpi=dpi)
    plt.close(fig)
    print(f"  [icesat2] plots -> {odir}")


def run_merge(cfg: dict) -> Path:
    import pandas as pd
    import xarray as xr

    odir = out_dir(cfg)
    gdir = odir / "groups"
    files = sorted(gdir.glob("collocated_fb_*.nc")) if gdir.exists() else []
    if not files:
        raise SystemExit(f"ERROR: no collocated group file in {gdir}.")
    parts = []
    for f in files:
        with xr.open_dataset(f) as ds:
            parts.append(ds.load())
    ds = xr.concat(parts, dim="time", combine_attrs="drop_conflicts").sortby("time")
    out_nc = odir / "collocated_fb.nc"
    ds.to_netcdf(out_nc)
    print(f"  merged {len(files)} group file(s): {ds.sizes['time']} bins "
          f"-> {out_nc}")
    sk = skill(ds["obs_freeboard"].values, ds["model_freeboard_weighted"].values)
    pd.DataFrame([{"run": f"M{cfg['project_id']}",
                   "model_type": cfg.get("model_type"), **sk}]).to_csv(
        odir / "icesat2_skill.csv", index=False)
    print(f"  skill: n {sk['n']} | bias {sk['bias']:+.3f} m | "
          f"RMSE {sk['rmse']:.3f} m | r {sk['r']:.2f}")
    make_plots(cfg, ds, odir, label=f"M{cfg['project_id']}")
    (odir / "collocate_icesat2.done").touch()
    return out_nc


# =============================================================================
# CLI (SLURM tasks)
# =============================================================================

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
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
        sys.exit(0 if run_download_icesat2(cfg) else 1)


if __name__ == "__main__":
    main()
