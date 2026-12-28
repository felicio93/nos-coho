"""compare mode `gliders`: Glider depth bins against every run, on the points all runs share
(P{id}/P{id}_collocate_gliders/collocated_<var>.nc of each run): skill
table per variable (common points and each run's own, overall and per
depth band), scatter per run and error by depth."""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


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
