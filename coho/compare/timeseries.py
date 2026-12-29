"""compare mode `timeseries`: compare_runs mode timeseries"""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403
from coho.core.compare import break_gaps


def _param_start(param_nml: Path):
    import re
    import pandas as pd
    txt = param_nml.read_text()
    get = {}
    for k in ("start_year", "start_month", "start_day", "start_hour"):
        m = re.search(rf"(?mi)^\s*{k}\s*=\s*([-\d.]+)", txt)
        get[k] = float(m.group(1)) if m else 0.0
    return (pd.Timestamp(int(get["start_year"]), int(get["start_month"]),
                         int(get["start_day"]))
            + pd.to_timedelta(get["start_hour"], unit="h"))


def _model_sta(root: Path, pid: str, column: int, staout: int):
    """Station output staout_<staout> of station.in line `column`, all
    groups joined (first group wins where they overlap)."""
    import numpy as np
    import pandas as pd
    from coho.evaluation.stations.station_skill import _read_staout
    parts = []
    for rdir in _run_dirs(root, pid):
        got = _read_staout(rdir / "outputs", staout)
        pn = rdir / "param.nml"
        if not pn.exists():
            gid = rdir.name.split("_", 1)[1]
            pn = _mdir(root, pid) / f"I{pid}" / f"I{pid}_{gid}" / "param.nml"
        if got is None or not pn.exists():
            continue
        secs, vals = got
        if column > vals.shape[1]:
            continue
        ok = ~np.isnan(secs)
        base = _param_start(pn)
        parts.append(pd.Series(vals[ok, column - 1],
                               index=base + pd.to_timedelta(secs[ok], unit="s")))
    if not parts:
        return None
    s = pd.concat(parts).sort_index()
    s = s[~s.index.duplicated(keep="first")]
    return s.where(s > -9000)                  # SCHISM fill for dry/absent


def _ts_entry(sta_lookup, sid, tok):
    from coho.evaluation.stations.station_skill import (
        _station_for_var)
    return _station_for_var(tok, sid, sta_lookup)


def run_timeseries(a):
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates
    from coho.core.station_parser import parse_station_in
    from coho.evaluation.stations.station_skill import (
        _metrics, _build_station_lookup, _obs_for_variable, _depth_label,
        _shared_ylims)

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    stas = {p: parse_station_in(_mdir(root, p) / "fix" / "station.in")
            for p in pids}
    lookups = {p: _build_station_lookup(stas[p]) for p in pids}
    colors = plt.get_cmap("tab10").colors

    for var in a.ts_vars:
        tok, staout, vlabel, unit, stem = TS_VARS[var]
        want = {"WL", "ELEV"} if var == "wl" else {"T", "TEMP"}
        sources = ("CO-OPS",) if var == "wl" else ("CO-OPS", "NDBC")
        sids = []
        for s in stas[pids[0]]:
            if (s["source"] in sources and s["station_id"] not in sids
                    and want & {v.upper() for v in s["vars"]}):
                sids.append(s["station_id"])
        print(f"\n{vlabel}: {len(sids)} station(s) in M{pids[0]}'s station.in")
        plots, rows = [], []
        for sid in sids:
            e0 = _ts_entry(lookups[pids[0]], sid, tok)
            if e0 is None:
                continue
            mods = []
            for p in pids:
                e = _ts_entry(lookups[p], sid, tok)
                mods.append(None if e is None else
                            _model_sta(root, p, e["line_index"], staout))
            have = [m for m in mods if m is not None and m.notna().any()]
            if not have:
                print(f"  {sid} {e0['name']}: no model output, skipped")
                continue
            t0 = pd.Timestamp(a.start) if a.start else min(m.index[0] for m in have)
            t1 = (pd.Timestamp(a.end) + pd.Timedelta(days=1)) if a.end else \
                max(m.index[-1] for m in have)
            obs, obs_pid = None, None
            for p in pids:
                try:
                    got = _obs_for_variable(
                        e0["source"], tok, {"project_dir": str(root),
                                            "project_id": p},
                        sid, str(t0.date()), str(t1.date()))
                except Exception:
                    got = None
                if got and got[0] == "single" and len(got[1]):
                    obs, obs_pid = got[1].sort_index(), p
                    obs = obs[~obs.index.duplicated(keep="first")]
                    break
            plots.append((var, {"sid": sid, "entry": e0, "obs": obs,
                                "obs_pid": obs_pid, "mods": mods,
                                "t0": t0, "t1": t1,
                                "obs_vals": ([] if obs is None
                                             else obs.loc[t0:t1].values),
                                "mod_vals": np.concatenate(
                                    [m.loc[t0:t1].dropna().values
                                     for m in have])}))
        lims = _shared_ylims(plots) if a.ylim == "global" else {}
        for r in a.yrange or []:
            k, _, v = r.partition("=")
            if k == var:
                try:
                    lims[var] = tuple(float(x) for x in v.split(","))
                except ValueError:
                    sys.exit(f"ERROR: --yrange {r}: use VAR=LO,HI")
        for _, kw in plots:
            sid, e0, obs, t0, t1 = (kw["sid"], kw["entry"], kw["obs"],
                                    kw["t0"], kw["t1"])
            fig, ax = plt.subplots(figsize=(15, 4.5), constrained_layout=True)
            if obs is not None:
                o = obs.loc[t0:t1]
                ax.plot(*break_gaps(o.index, o.values), color="k", lw=1.2, label="Observed")
            for k, (p, lab, m) in enumerate(zip(pids, labels, kw["mods"])):
                if m is None:
                    continue
                m = m.loc[t0:t1]
                txt = lab
                if obs is not None:
                    got = _metrics(obs.loc[t0:t1], m.dropna(), a.resample)
                    if got:
                        n, _, bias, rmse, r2 = got
                        txt += (f"  (bias {bias:+.3f}, RMSE {rmse:.3f} {unit}, "
                                f"R$^2$ {r2:.2f})")
                        rows.append({"station_id": sid, "name": e0["name"],
                                     "source": e0["source"],
                                     "depth_m": e0["depth"], "run": f"M{p}",
                                     "label": lab, "n": n, "bias": bias,
                                     "rmse": rmse, "r2": r2})
                ax.plot(*break_gaps(m.index, m.values), color=colors[k % 10], lw=0.9,
                        alpha=0.9, label=txt)
            ax.set_xlim(t0, t1)
            if var in lims:
                ax.set_ylim(*lims[var])
            ax.set_ylabel(f"{vlabel} ({unit})")
            where = "" if var == "wl" else f", {_depth_label(e0['depth'])}"
            ax.set_title(f"{e0['name']} ({sid}, {e0['source']}{where}): "
                         f"{vlabel.lower()}, observed vs models"
                         + (f"  [obs from M{kw['obs_pid']}]" if kw["obs_pid"]
                            else "  [no observations]"),
                         fontsize=11, fontweight="bold")
            ax.grid(True, ls="--", color="gray", lw=0.5)
            ax.legend(loc=a.legend_loc.get(var, "upper left"), fontsize=9,
                      ncol=1)
            loc = mdates.AutoDateLocator()
            ax.xaxis.set_major_locator(loc)
            ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))
            f = out / f"{stem}_{sid}.jpg"
            fig.savefig(f, dpi=150)
            plt.close(fig)
            print(f"  Written: {f}" + ("" if obs is not None
                                       else "  (no observations)"))
        if var in lims:
            print(f"  shared y-axis for {vlabel.lower()}: "
                  f"{lims[var][0]:.2f} .. {lims[var][1]:.2f} {unit}")
        if rows:
            f = out / f"{stem}_skill.csv"
            pd.DataFrame(rows).to_csv(f, index=False, float_format="%.4f")
            print(f"  Written: {f}")
