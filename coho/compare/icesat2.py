"""compare mode `icesat2`: Model total freeboard against ICESat-2 ATL10 bins, on the bins all
runs share (P{id}/P{id}_collocate_icesat2/collocated_fb.nc of each run):
skill table (common bins and each run's own), scatter per run, monthly
skill, error by observed freeboard and maps of the mean difference.
Longitudes of the maps follow the first run's domain.yaml lon_reference."""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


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
