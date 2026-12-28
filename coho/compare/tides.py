"""compare mode `tides`: Tidal constituents of every run (P{id}/P{id}_tides/tides_stations.csv
of tidal_analysis) on the stations and constituents all runs share:
summary per run and constituent (amplitude, phase and complex error
against the observations, and against NOAA's constants), bar charts of
the errors, per-station amplitude and phase for --constituents, and the
runs' maps side by side."""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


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
