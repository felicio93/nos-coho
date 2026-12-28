"""compare mode `coldpool`: Cold pool of every run (P{id}/P{id}_cold_pool): the area colder than
each threshold over time, one line per run; skill against the bottom
temperature observations on the stations all runs share (and each run's
own), per group, with the share of stations below each threshold; a
scatter per run; the summer-mean maps side by side."""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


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
