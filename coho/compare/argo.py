"""compare mode `argo`: compare_runs mode argo"""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


def _argo_ds(root: Path, pid: str, var: str):
    import xarray as xr
    d = _mdir(root, pid) / f"P{pid}" / f"P{pid}_collocate_argo"
    for name in (f"collocated_{var}_clean.nc", f"collocated_{var}.nc"):
        f = d / name
        if f.exists() and f.stat().st_size > 0:
            return xr.open_dataset(str(f)), f
    return None, None


def _argo_keys(ds):
    """One key per profile: time to the minute and position to 1e-4 deg."""
    import numpy as np
    t = ds["time"].values.astype("datetime64[m]").astype("int64")
    lo = np.round(ds["lon"].values.astype("f8") % 360, 4)
    la = np.round(ds["lat"].values.astype("f8"), 4)
    return [(int(a), float(b), float(c)) for a, b, c in zip(t, lo, la)]


def run_argo(a):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from coho.evaluation.ocean.argo_plots import (
        VAR_META, _interp_profile, _compute_profile_metrics, _depth_pos)

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    colors = plt.get_cmap("tab10").colors
    max_depth = a.max_depth
    for var in a.argo_vars:
        meta = VAR_META[var]
        got = [_argo_ds(root, p, var) for p in pids]
        if any(ds is None for ds, _ in got):
            miss = [f"M{p}" for p, (ds, _) in zip(pids, got) if ds is None]
            print(f"  {var}: no collocated file for {', '.join(miss)}; skipped")
            continue
        keys = [_argo_keys(ds) for ds, _ in got]
        common = set(keys[0]).intersection(*map(set, keys[1:]))
        if not common:
            print(f"  {var}: no profile common to all runs; skipped")
            continue
        order = sorted(common)
        sel = []
        for k in keys:
            pos = {}
            for i, key in enumerate(k):
                pos.setdefault(key, i)
            sel.append([pos[key] for key in order])
        print(f"  {var}: " + ", ".join(
            f"M{p} {len(k)}" for p, k in zip(pids, keys))
            + f" profiles; {len(order)} common to all runs used")

        ds0 = got[0][0]
        obs = ds0[meta["obs_var"]].values[sel[0]]
        dep = _depth_pos(ds0["depth"].values[sel[0]])
        mods, deps = [], []
        for (ds, _), s_ in zip(got, sel):
            mods.append(ds[meta["mod_var"]].values[s_])
            deps.append(_depth_pos(ds["depth"].values[s_]))

        step = 5.0
        zc = np.arange(0, max_depth + step, step)
        obs_i = np.array([_interp_profile(dep[i], obs[i], zc)
                          for i in range(len(order))])
        stats = []
        for m, d in zip(mods, deps):
            mod_i = np.array([_interp_profile(d[i], m[i], zc)
                              for i in range(len(order))])
            err = mod_i - obs_i
            stats.append({"mod_i": mod_i,
                          "bias": np.nanmean(err, axis=0),
                          "std": np.nanstd(err, axis=0),
                          "rmse": np.sqrt(np.nanmean(err ** 2, axis=0)),
                          "n": np.sum(~np.isnan(err), axis=0)})

        # ---- profile matrix --------------------------------------------------
        ok = obs[(~np.isnan(obs)) & (dep <= max_depth)]
        xlo, xhi = (np.percentile(ok, 1), np.percentile(ok, 99)) if ok.size \
            else (None, None)
        fig, axs = plt.subplots(2, 2, figsize=(12, 10), sharey=True,
                                constrained_layout=True)
        ax_o, ax_m, ax_b, ax_r = axs.flat
        lines = []
        for i in range(len(order)):
            mk = ~np.isnan(obs[i]) & (dep[i] <= max_depth)
            if mk.sum() >= 2:
                lines.append(np.column_stack((obs[i][mk], dep[i][mk])))
        ax_o.add_collection(LineCollection(lines, colors="gray", alpha=0.15,
                                           linewidths=0.8))
        obs_mean = np.nanmean(obs_i, axis=0)
        ax_o.plot(obs_mean, zc, color="k", lw=2, label="Argo mean")
        ax_o.set_title(f"Argo Observations (n = {len(lines)})",
                       fontweight="bold")
        ax_m.plot(obs_mean, zc, color="k", lw=2, ls="--", label="Argo mean")
        for k, st in enumerate(stats):
            c = colors[k % 10]
            ax_m.plot(np.nanmean(st["mod_i"], axis=0), zc, color=c, lw=2,
                      label=labels[k])
            has = st["n"] > 0
            ax_b.plot(st["bias"][has], zc[has], color=c, lw=2, label=labels[k])
            ax_b.fill_betweenx(zc[has], (st["bias"] - st["std"])[has],
                               (st["bias"] + st["std"])[has], color=c,
                               alpha=0.08)
            ax_r.plot(st["rmse"][has], zc[has], color=c, lw=2, label=labels[k])
        ax_m.set_title("Mean profile: models vs Argo", fontweight="bold")
        ax_b.axvline(0, color="k", lw=1.2)
        ax_b.set_title("Mean Bias (Model - Obs), shading +-1 std",
                       fontweight="bold")
        ax_r.set_title("RMSE", fontweight="bold")
        unit = meta["unit"]
        for ax, xl in ((ax_o, f"{meta['label']} ({unit})"),
                       (ax_m, f"{meta['label']} ({unit})"),
                       (ax_b, f"Bias ({unit})"), (ax_r, f"RMSE ({unit})")):
            ax.set_xlabel(xl)
            ax.grid(True, ls="--", alpha=0.4)
            ax.legend(loc="lower right", fontsize=9)
        if xlo is not None:
            ax_o.set_xlim(xlo, xhi)
            ax_m.set_xlim(xlo, xhi)
        ax_r.set_xlim(left=0)
        for ax in (ax_o, ax_b):
            ax.set_ylabel("Depth (m)")
        ax_o.set_ylim(max_depth, 0)
        for ax, letter in zip(axs.flat, "abcd"):
            ax.text(0.04, 0.97, f"{letter})", transform=ax.transAxes,
                    va="top", fontweight="bold", fontsize=13,
                    bbox=dict(facecolor="white", alpha=0.85, edgecolor="none"))
        fig.suptitle(f"SCHISM vs Argo - {meta['label']}  |  Depth <= "
                     f"{max_depth:.0f} m  |  {len(order)} common profiles",
                     fontweight="bold")
        f = out / f"argo_profiles_{var}.jpg"
        fig.savefig(f, dpi=a.dpi, format="jpeg", pil_kwargs={"quality": 90})
        plt.close(fig)
        print(f"  Written: {f}")

        # ---- skill histograms -------------------------------------------------
        per = []
        for m, d in zip(mods, deps):
            r2, bias, rmse, _ = _compute_profile_metrics(obs, m, d, max_depth)
            per.append((np.array(r2, float), np.array(bias, float),
                        np.array(rmse, float)))
        allb = np.concatenate([p_[1] for p_ in per])
        allr = np.concatenate([p_[2] for p_ in per])
        bl = float(np.ceil(np.nanpercentile(np.abs(allb), 99) / 0.5) * 0.5) \
            if allb.size else 1.0
        rl = float(np.ceil(np.nanpercentile(allr, 99) / 0.5) * 0.5) \
            if allr.size else 1.0
        # the per-run Argo plot limits of the first run's postprocess.yaml
        pp = _postprocess_yaml(root, pids[0])
        r_b = tuple(pp.get(meta["bias_xlim_key"]) or (-max(bl, 0.1), max(bl, 0.1)))
        r_r = tuple(pp.get(meta["rmse_xlim_key"]) or (0, max(rl, 0.1)))
        r_2 = tuple(pp.get("collocate_argo_plot_r2_xlim") or (0, 1))
        ymax = pp.get(meta.get("hist_ymax_key", ""))
        fig, axs = plt.subplots(1, 3, figsize=(16, 5), constrained_layout=True)
        for j, (title, rng) in enumerate((("R$^2$ (Pearson)", r_2),
                                          (f"Mean Bias ({unit})", r_b),
                                          (f"RMSE ({unit})", r_r))):
            ax = axs[j]
            for k, p_ in enumerate(per):
                v = p_[j][np.isfinite(p_[j])]
                if not v.size:
                    continue
                c = colors[k % 10]
                ax.hist(v, bins=40, range=rng, histtype="step", lw=1.8,
                        color=c, label=f"{labels[k]}  median {np.median(v):.2f}")
                ax.axvline(np.median(v), color=c, ls="--", lw=1.4)
            ax.set_xlim(rng)
            if ymax:
                ax.set_ylim(0, float(ymax))
            ax.set_xlabel(title, fontweight="bold")
            ax.set_ylabel("Number of profiles")
            ax.grid(True, ls="--", alpha=0.5)
            ax.legend(fontsize=9)
            ax.text(0.04, 0.97, f"{'abc'[j]})", transform=ax.transAxes,
                    va="top", fontweight="bold", fontsize=13)
        fig.suptitle(f"{meta['label']} profile skill  |  Depth <= "
                     f"{max_depth:.0f} m  |  {len(order)} common profiles",
                     fontweight="bold")
        f = out / f"argo_skill_histograms_{var}.jpg"
        fig.savefig(f, dpi=a.dpi, format="jpeg", pil_kwargs={"quality": 90})
        plt.close(fig)
        print(f"  Written: {f}")
        for ds, _ in got:
            ds.close()
