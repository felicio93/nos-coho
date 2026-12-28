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
