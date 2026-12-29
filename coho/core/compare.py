"""
core/compare.py
===============
Small helpers shared by the model-vs-observation steps (ICESat-2, gliders,
compare_runs): skill statistics and longitudes in the domain's convention.
"""

import numpy as np


def skill(obs, mod) -> dict:
    """Bias (model - obs), RMSE, correlation, least-squares slope and
    intercept, means and n over the pairs where both are finite."""
    obs = np.asarray(obs, dtype=float)
    mod = np.asarray(mod, dtype=float)
    ok = np.isfinite(obs) & np.isfinite(mod)
    o, m = obs[ok], mod[ok]
    out = {"n": int(ok.sum()), "mean_obs": np.nan, "mean_model": np.nan,
           "bias": np.nan, "rmse": np.nan, "r": np.nan,
           "slope": np.nan, "intercept": np.nan}
    if o.size == 0:
        return out
    out.update(mean_obs=float(o.mean()), mean_model=float(m.mean()),
               bias=float((m - o).mean()),
               rmse=float(np.sqrt(((m - o) ** 2).mean())))
    if o.size > 2 and np.std(o) > 0 and np.std(m) > 0:
        out["r"] = float(np.corrcoef(o, m)[0, 1])
        out["slope"], out["intercept"] = (float(v) for v in np.polyfit(o, m, 1))
    return out


def plot_lon(cfg: dict, lon):
    """Longitudes in the domain's convention (coho.core.geo.domain_lon)."""
    from coho.core.geo import domain_lon
    return domain_lon(cfg, lon)


def break_gaps(t, v, factor: float = 3.0):
    """(t, v) with a NaN inserted in every gap longer than `factor` times the
    series' median time step, so a plotted line stops at missing data
    instead of bridging it with a straight segment. t may be datetimes or
    numbers; the points themselves are not changed."""
    t = np.asarray(t)
    v = np.asarray(v, dtype=float)
    if t.size < 3:
        return t, v
    is_time = np.issubdtype(t.dtype, np.datetime64)
    tn = t.astype("datetime64[ns]").astype("int64") if is_time else t.astype(float)
    dt = np.diff(tn)
    pos = dt[dt > 0]
    if not pos.size:
        return t, v
    cut = np.flatnonzero(dt > factor * np.median(pos))
    if not cut.size:
        return t, v
    mid = t[cut] + (t[cut + 1] - t[cut]) / 2
    return np.insert(t, cut + 1, mid), np.insert(v, cut + 1, np.nan)
