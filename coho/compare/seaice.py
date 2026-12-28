"""compare mode `seaice`: Sea-ice concentration of every run against NOAA/NSIDC on the days all
runs share, from each run's compare_seaice step (P{id}_compare_seaice:
stats/*.json, frames/, frames_diff/): extent, ice area, integrated
ice-edge error, bias and RMSE per run in one timeseries figure, summary
and monthly tables, and side-by-side GIFs of the daily maps and of the
model - NSIDC maps. Works for any mix of MICE and CICE runs."""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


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
