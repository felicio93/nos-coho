"""compare mode `stationskill`: the station skill of every run side by side,
from each run's station_skill (skill_metrics.csv) and wave_skill
(wave_skill_metrics.csv): one figure per variable (water level, water
temperature, salinity, air pressure, wind, wave height / period / direction,
...) with R², RMSE and bias against the station ids, one marker and colour
per run; the combined table and a per-run summary (median of each metric).
The y ranges are the first run's station_skill_map_limits (postprocess.yaml)
where it sets them."""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403

MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*", "h", ">"]
TABLES = ("skill_metrics.csv", "wave_skill_metrics.csv")


def load_skill(root, pids, labels):
    """Every run's metric rows (both tables), one row per station and
    variable (the shallowest depth entry), with run and label columns."""
    import pandas as pd
    frames = []
    for p, lab in zip(pids, labels):
        d = _mdir(root, p) / f"P{p}" / f"P{p}_station_skill"
        got = [pd.read_csv(d / t, dtype={"station_id": str}) for t in TABLES if (d / t).exists()]
        if not got:
            sys.exit(f"ERROR: no skill table in {d} (run station_skill / wave_skill for M{p} first)")
        df = pd.concat(got, ignore_index=True)
        if "depth_m" in df.columns:
            df = df.assign(_d=df["depth_m"].abs().fillna(0)).sort_values("_d").drop(columns="_d")
        df = df.drop_duplicates(["station_id", "variable"])
        frames.append(df.assign(run=f"M{p}", label=lab))
    return pd.concat(frames, ignore_index=True)


def run_stationskill(a):
    """The station skill of every run side by side (see the module text)."""
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from coho.evaluation.stations.skill_maps import LABELS, UNITS

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    colors = plt.get_cmap("tab10").colors
    df = load_skill(root, pids, labels)
    lims = _postprocess_yaml(root, pids[0]).get("station_skill_map_limits") or {}
    df.to_csv(out / "station_skill_all.csv", index=False, float_format="%.4f")
    summ = (df.groupby(["variable", "label", "run"], sort=False)[["r2", "rmse", "bias"]]
            .median().reset_index())
    summ["stations"] = df.groupby(["variable", "label", "run"], sort=False).size().values
    summ.to_csv(out / "station_skill_summary.csv", index=False, float_format="%.4f")
    print(summ.round(3).to_string(index=False))
    made = []
    for var in dict.fromkeys(df["variable"]):
        d = df[df["variable"] == var]
        src = d.drop_duplicates("station_id").set_index("station_id")["source"]
        sids = sorted(src.index, key=lambda s: (str(src[s]), s))
        x = {s: i for i, s in enumerate(sids)}
        unit = UNITS.get(var, "")
        n = len(labels)
        off = (np.arange(n) - (n - 1) / 2) * min(0.6 / max(n, 1), 0.15)
        fig, axs = plt.subplots(3, 1, figsize=(max(8.0, 0.32 * len(sids) + 3), 9.5), sharex=True,
                                constrained_layout=True)
        for ax, metric, name in ((axs[0], "r2", "R²"),
                                 (axs[1], "rmse", f"RMSE ({unit})" if unit else "RMSE"),
                                 (axs[2], "bias", f"Bias, model - obs ({unit})" if unit else "Bias")):
            for r, lab in enumerate(labels):
                dr = d[d["label"] == lab]
                if not len(dr):
                    continue
                ax.scatter([x[s] + off[r] for s in dr["station_id"]], dr[metric],
                           marker=MARKERS[r % len(MARKERS)], color=colors[r % 10], s=36,
                           edgecolors="k", linewidths=0.4, zorder=5,
                           label=f"{lab} (median {dr[metric].median():.2f})")
            if metric == "bias":
                ax.axhline(0, color="k", lw=0.8)
            spec = (lims.get(var) or {}).get(metric)
            if spec:                                # station_skill_map_limits of the first run
                ax.set_ylim(float(spec[0]), float(spec[1]))
            elif metric == "r2":
                lo = float(np.nanmin(d["r2"])) if len(d) else 0.0
                ax.set_ylim(min(0.0, lo - 0.05), 1.02)
            ax.set_ylabel(name)
            ax.grid(alpha=0.3)
            ax.legend(fontsize=7, loc="best", ncol=min(n, 4))
        axs[2].set_xticks(range(len(sids)))
        axs[2].set_xticklabels([f"{s}\n{src[s]}" for s in sids], rotation=90, fontsize=7)
        axs[2].set_xlim(-0.6, len(sids) - 0.4)
        fig.suptitle(f"{LABELS.get(var, var)}: station skill per run ({len(sids)} stations)",
                     fontweight="bold")
        f = out / f"station_skill_{var}.jpg"
        fig.savefig(f, dpi=a.dpi)
        plt.close(fig)
        made.append(f.name)
    for f in ("station_skill_all.csv", "station_skill_summary.csv", *made):
        print(f"  Written: {out / f}")
