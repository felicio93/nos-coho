"""compare mode `geostrophy`: compare_geostrophy of every run (P{id}/P{id}_geostrophy): the
summaries side by side, daily skill and the current across each section
with one line per run (the altimetry in black), the mean maps stacked."""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


def run_geostrophy(a):
    """compare_geostrophy of every run (P{id}/P{id}_geostrophy): the
    summaries side by side, daily skill and the current across each section
    with one line per run (the altimetry in black), the mean maps stacked."""
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image, ImageDraw, ImageFont

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    colors = plt.get_cmap("tab10").colors
    dirs = [_mdir(root, p) / f"P{p}" / f"P{p}_geostrophy" for p in pids]
    for p, d in zip(pids, dirs):
        if not (d / "geostrophy_daily.csv").exists():
            sys.exit(f"ERROR: no {d / 'geostrophy_daily.csv'} (run compare_geostrophy for M{p} first)")
    summ = []
    for d, lab in zip(dirs, labels):
        s = pd.read_csv(d / "geostrophy_summary.csv")
        s["label"] = lab
        summ.append(s)
    summ = pd.concat(summ, ignore_index=True)
    summ.to_csv(out / "geostrophy_summary.csv", index=False, float_format="%.4f")
    print(summ.round(4).to_string(index=False))

    daily = [pd.read_csv(d / "geostrophy_daily.csv", parse_dates=["date"]) for d in dirs]
    if a.start:
        daily = [x[x["date"] >= pd.Timestamp(a.start)] for x in daily]
    if a.end:
        daily = [x[x["date"] <= pd.Timestamp(a.end)] for x in daily]
    fig, axs = plt.subplots(3, 1, figsize=(11, 8.5), sharex=True, constrained_layout=True)
    for r, (x, lab) in enumerate(zip(daily, labels)):
        axs[0].plot(x["date"], x["vector_corr"], color=colors[r % 10], lw=1, label=lab)
        axs[1].plot(x["date"], x["rms_vector_diff"], color=colors[r % 10], lw=1, label=lab)
        axs[2].plot(x["date"], x["mean_speed_model"], color=colors[r % 10], lw=1, label=lab)
    axs[2].plot(daily[0]["date"], daily[0]["mean_speed_obs"], "k", lw=1.2, label="altimetry")
    for ax, yl in zip(axs, ("spatial vector correlation", "RMS vector diff (m/s)", "mean speed (m/s)")):
        ax.set_ylabel(yl)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    axs[0].set_title("Surface geostrophic current against altimetry, daily", fontweight="bold")
    fig.savefig(out / "geostrophy_daily.jpg", dpi=a.dpi)
    plt.close(fig)

    secs = [d / "geostrophy_sections.csv" for d in dirs]
    if all(f.exists() for f in secs):
        tabs = [pd.read_csv(f, parse_dates=["date"]) for f in secs]
        names = [c[:-4] for c in tabs[0].columns if c.endswith("_obs")]
        fig, axs = plt.subplots(len(names), 1, figsize=(11, 3.2 * len(names)), sharex=True,
                                constrained_layout=True, squeeze=False)
        for ax, n in zip(axs[:, 0], names):
            ax.plot(tabs[0]["date"], tabs[0][f"{n}_obs"], "k", lw=1.2, label="altimetry")
            for r, (x, lab) in enumerate(zip(tabs, labels)):
                if f"{n}_model" in x:
                    ax.plot(x["date"], x[f"{n}_model"], color=colors[r % 10], lw=1, label=lab)
            ax.axhline(0, color="0.5", lw=0.6)
            ax.set_ylabel("across (m/s)")
            ax.set_title(f"{n}: current across the section (+ left of A->B)", fontweight="bold")
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8)
        fig.savefig(out / "geostrophy_sections.jpg", dpi=a.dpi)
        plt.close(fig)

    for name in ("geostrophy_mean.jpg", "geostrophy_mean_difference.jpg", "geostrophy_eke.jpg",
                 "geostrophy_eke_ratio.jpg", "geostrophy_skill_maps.jpg", "geostrophy_skill_rmsd.jpg",
                 "geostrophy_season_DJF.jpg", "geostrophy_season_MAM.jpg",
                 "geostrophy_season_JJA.jpg", "geostrophy_season_SON.jpg"):
        files = [d / name for d in dirs]
        if not all(f.exists() for f in files):
            continue
        ims = [Image.open(f).convert("RGB") for f in files]
        W = max(i.width for i in ims)
        band = 44
        canvas = Image.new("RGB", (W, sum(i.height + band for i in ims)), "white")
        draw = ImageDraw.Draw(canvas)
        try:
            font = ImageFont.truetype("DejaVuSans-Bold.ttf", 26)
        except OSError:
            font = ImageFont.load_default()
        yy = 0
        for im, lab in zip(ims, labels):
            draw.text((W // 2, yy + band // 2), lab, fill="black", font=font, anchor="mm")
            canvas.paste(im, (0, yy + band))
            yy += im.height + band
        canvas.save(out / name, quality=88)
    print(f"  Written: {out}/geostrophy_summary.csv, geostrophy_daily.jpg, geostrophy_sections.jpg, "
          f"the per-run map figures stacked (geostrophy_mean, _mean_difference, _eke, _eke_ratio, "
          f"_skill_maps, _skill_rmsd, _season_<S>)")
