"""compare mode `altimetry`: Satellite altimeter Hs against every run, on the collocated points all
runs share (P{id}/P{id}_collocate_altimetry of each run, with the plot
filters of each run's postprocess.yaml): scatter per run, skill table
(common points and each run's own), monthly skill, bias by observed Hs
and maps of the mean difference."""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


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
    from coho.evaluation.waves.altimetry_plots import (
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
    fig, axs = plt.subplots(2, 1, figsize=(10, 8), sharex=True, constrained_layout=True)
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
