"""compare mode `waves`: NDBC wave height, period and direction at the wave stations of the
first run's station.in: observation plus one line per run (SCHISM+WWM
wwm_sta_*.nc or UFS SCHISM+WW3 ww3.*_tab.nc), bias / RMSE / R^2 in the
legend (direction: wrapped differences, circular correlation)."""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


_WWM_STA_VAR = {"HS": "HS", "TM01": "TM01", "DM": "DM"}


_WW3_STA_VAR = {"HS": "hs", "TM01": "tr", "DM": "th1m"}


def _wave_kind(root: Path, pid: str):
    """'wwm' (wwm_sta_*.nc), 'ww3' (ww3.*_tab.nc) or None."""
    for rdir in sorted((_mdir(root, pid) / f"R{pid}").glob(f"R{pid}_*")):
        if next(rdir.glob("wwm_sta_*.nc"), None):
            return "wwm"
        if next(rdir.glob("ww3.*_tab.nc"), None):
            return "ww3"
    return None


def _wave_sta(root: Path, pid: str, kind: str, sid: str, tok: str):
    """Model wave series at station sid over all run groups (pd.Series)."""
    import numpy as np
    import pandas as pd
    import netCDF4
    rdirs = sorted((_mdir(root, pid) / f"R{pid}").glob(f"R{pid}_*"))
    parts = []
    if kind == "wwm":
        from coho.evaluation.waves.wave_skill_wwm import (
            _parse_nouts, _mjd_to_datetime64)
        col = None
        for rdir in rdirs:
            f = rdir / "wwminput.nml"
            if f.exists():
                names = _parse_nouts(f)
                if names:
                    col = {n: i for i, n in enumerate(names)}.get(sid)
                    break
        if col is None:
            return None
        var = _WWM_STA_VAR[tok]
        for rdir in rdirs:
            for f in sorted(rdir.glob("wwm_sta_*.nc"),
                            key=lambda q: int(q.stem.split("_")[-1])):
                with netCDF4.Dataset(str(f)) as ds:
                    if var not in ds.variables:
                        continue
                    tt = _mjd_to_datetime64(np.asarray(ds["ocean_time"][:], "f8"))
                    vv = np.ma.filled(ds[var][:, col], np.nan).astype("f8")
                vv[vv < -900] = np.nan
                parts.append(pd.Series(vv, index=pd.to_datetime(tt)))
    elif kind == "ww3":
        var = _WW3_STA_VAR[tok]
        for rdir in rdirs:
            for f in sorted(rdir.glob("ww3.*_tab.nc")):
                with netCDF4.Dataset(str(f)) as ds:
                    if var not in ds.variables:
                        continue
                    names = [str(s).strip() for s in
                             netCDF4.chartostring(ds["station_name"][:])]
                    if sid not in names:
                        continue
                    k = names.index(sid)
                    tv = ds["time"]
                    tt = netCDF4.num2date(tv[:], tv.units,
                                          only_use_cftime_datetimes=False,
                                          only_use_python_datetimes=True)
                    vv = np.ma.filled(ds[var][:, k], np.nan).astype("f8")
                vv[np.abs(vv) > 1e30] = np.nan
                parts.append(pd.Series(vv, index=pd.to_datetime(tt)))
    if not parts:
        return None
    s = pd.concat(parts).sort_index()
    return s[~s.index.duplicated(keep="first")]


def run_waves(a):
    """NDBC wave height, period and direction at the wave stations of the
    first run's station.in: observation plus one line per run (SCHISM+WWM
    wwm_sta_*.nc or UFS SCHISM+WW3 ww3.*_tab.nc), bias / RMSE / R^2 in the
    legend (direction: wrapped differences, circular correlation)."""
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates
    from coho.core.station_parser import parse_station_in
    from coho.evaluation.waves.wave_skill_wwm import (
        _load_ndbc_wave_var, _metrics)

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    kinds = [_wave_kind(root, p) for p in pids]
    for p, k in zip(pids, kinds):
        print(f"  M{p}: wave stations from "
              f"{ {'wwm': 'wwm_sta_*.nc (WWM)', 'ww3': 'ww3.*_tab.nc (WW3)'}.get(k, 'NONE (no wave station output)') }")
    stas = parse_station_in(_mdir(root, pids[0]) / "fix" / "station.in")
    colors = plt.get_cmap("tab10").colors
    rows = []
    for var in a.wave_vars:
        tok, col, vlabel, unit, circ = WAVE_TS[var]
        toks = {tok, "TM02"} if tok == "TM01" else {tok}
        sids, names = [], {}
        for s in stas:
            if (s["source"] == "NDBC" and s["station_id"] not in sids
                    and toks & {v.upper() for v in s["vars"]}):
                sids.append(s["station_id"])
                names[s["station_id"]] = s.get("name", s["station_id"])
        print(f"\n{vlabel}: {len(sids)} NDBC station(s) in M{pids[0]}'s station.in")
        series = []
        for sid in sids:
            mods = [None if k is None else _wave_sta(root, p, k, sid, tok)
                    for p, k in zip(pids, kinds)]
            have = [m for m in mods if m is not None and m.notna().any()]
            if not have:
                print(f"  {sid}: no model output, skipped")
                continue
            t0 = pd.Timestamp(a.start) if a.start else min(m.index[0] for m in have)
            t1 = (pd.Timestamp(a.end) + pd.Timedelta(days=1)) if a.end else \
                max(m.index[-1] for m in have)
            obs = None
            for p in pids:
                o = _load_ndbc_wave_var({"project_dir": str(root), "project_id": p},
                                        sid, col, str(t0.date()), str(t1.date()))
                if len(o):
                    obs = o.loc[t0:t1]
                    break
            series.append((sid, obs, mods, t0, t1))
        if circ:
            ylim = (0, 360)
        else:
            vals = [s[1].values for s in series if s[1] is not None] + \
                [m.loc[s[3]:s[4]].dropna().values for s in series for m in s[2]
                 if m is not None]
            vals = np.concatenate(vals) if vals else np.array([1.0])
            ylim = (0, float(np.nanpercentile(vals, 99.8)) * 1.08)
        for sid, obs, mods, t0, t1 in series:
            fig, ax = plt.subplots(figsize=(15, 4.5), constrained_layout=True)
            if obs is not None:
                if circ:
                    ax.plot(obs.index, obs.values, "k.", ms=2, label="Observed")
                else:
                    ax.plot(obs.index, obs.values, color="k", lw=1.1, label="Observed")
            for k, (p, lab, m) in enumerate(zip(pids, labels, mods)):
                if m is None:
                    continue
                m = m.loc[t0:t1]
                txt = lab
                if obs is not None and len(obs):
                    got = _metrics(obs, m.dropna(), a.resample, circular=circ)
                    if got:
                        n, mobs, bias, rmse, r2 = got
                        txt += (f"  (bias {bias:+.2f}, RMSE {rmse:.2f} {unit}, "
                                f"R$^2$ {r2:.2f})")
                        rows.append({"variable": var, "station_id": sid,
                                     "name": names[sid], "run": f"M{p}",
                                     "label": lab, "n": n, "mean_obs": mobs,
                                     "bias": bias, "rmse": rmse, "r2": r2})
                if circ:
                    ax.plot(m.index, m.values, ".", ms=1.5, color=colors[k % 10],
                            label=txt)
                else:
                    ax.plot(m.index, m.values, lw=0.8, alpha=0.9,
                            color=colors[k % 10], label=txt)
            ax.set_xlim(t0, t1)
            ax.set_ylim(*ylim)
            ax.set_ylabel(f"{vlabel} ({unit})")
            ax.set_title(f"{names[sid]} ({sid}, NDBC): {vlabel.lower()}, "
                         f"observed vs models"
                         + ("" if obs is not None else "  [no observations]"),
                         fontsize=11, fontweight="bold")
            ax.grid(True, ls="--", color="gray", lw=0.5)
            ax.legend(loc="upper left", fontsize=9, markerscale=4)
            loc = mdates.AutoDateLocator()
            ax.xaxis.set_major_locator(loc)
            ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))
            f = out / f"wave_{var}_{sid}.jpg"
            fig.savefig(f, dpi=150)
            plt.close(fig)
            print(f"  Written: {f}" + ("" if obs is not None else "  (no observations)"))
    if rows:
        df = pd.DataFrame(rows)
        f = out / "wave_skill.csv"
        df.to_csv(f, index=False, float_format="%.4f")
        print(f"\n  Written: {f}")
        print("\nWave skill, median over stations (model - obs):")
        med = df.groupby(["variable", "label"], sort=False)[
            ["n", "bias", "rmse", "r2"]].median()
        med["stations"] = df.groupby(["variable", "label"], sort=False).size()
        print(med.round(3).to_string())
