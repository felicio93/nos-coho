"""
coho/evaluation/stations/skill_maps.py
======================================
Maps of the station skill: one figure per variable (water level, water
temperature, salinity, air pressure, wind, wave height / period / direction,
...), three panels side by side (R², RMSE, bias), each station a coloured
marker at its station.in position, labelled with its id. Drawn at the end of
station_skill (skill_map_<variable>.jpg) and wave_skill
(wave_skill_map_<variable>.jpg) from their metric tables.

Colour limits per variable from postprocess.yaml:

    station_skill_map_limits:
      water_level:       {r2: [0, 1], rmse: [0, 0.5], bias: [-0.3, 0.3]}
      HS:                {rmse: [0, 1], bias: [-0.5, 0.5]}

A variable or metric not listed gets R² 0..1, RMSE 0..98th percentile and a
bias range symmetric about 0 (98th percentile of |bias|).
"""

from pathlib import Path

LABELS = {
    "water_level": "Water level", "water_temperature": "Water temperature",
    "salinity": "Salinity", "air_pressure": "Air pressure", "HS": "Significant wave height",
    "TM01": "Mean wave period (TM01)", "DM": "Mean wave direction",
    "windx": "Wind, eastward", "windy": "Wind, northward",
}
UNITS = {
    "water_level": "m", "water_temperature": "°C", "salinity": "psu", "air_pressure": "hPa",
    "HS": "m", "TM01": "s", "DM": "°", "windx": "m/s", "windy": "m/s",
}


def positions(cfg) -> dict:
    """station id -> (lon, lat), from fix/station.in (first line of each id)."""
    from coho.core.config import model_dir
    from coho.evaluation.stations.station_maps import read_station_lines
    f = model_dir(cfg) / "fix" / "station.in"
    out = {}
    if f.exists():
        for s in read_station_lines(f):
            if s["id"] and s["id"] not in out:
                out[s["id"]] = (s["lon"], s["lat"])
    return out


def _limits(cfg, var, metric, vals):
    import numpy as np
    spec = ((cfg.get("station_skill_map_limits") or {}).get(var) or {}).get(metric)
    if spec:
        return float(spec[0]), float(spec[1])
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v)]
    if metric == "r2":
        return 0.0, 1.0
    if not v.size:
        return (0.0, 1.0) if metric == "rmse" else (-1.0, 1.0)
    if metric == "rmse":
        return 0.0, float(np.percentile(v, 98)) or 1.0
    m = float(np.percentile(np.abs(v), 98)) or 1.0
    return -m, m


def draw_skill_maps(cfg, df, out_dir, prefix="skill_map", title_label=None) -> list:
    """One 1 x 3 figure (R², RMSE, bias) per variable of the metric table df
    (columns station_id, variable, r2, rmse, bias). Returns the files."""
    import numpy as np
    from coho.core.compare import plot_lon
    from coho.core.plot_style import (_draw_boundaries, map_colorbar, map_panels, map_title,
                                      save_map)
    from coho.evaluation.stations.station_maps import _boundaries, _extent
    if df is None or not len(df):
        return []
    pos = positions(cfg)
    df = df.copy()
    df["station_id"] = df["station_id"].astype(str)
    df = df[df["station_id"].isin(pos)]
    if not len(df):
        print("  skill maps: no station of the metric table is in station.in, no map.")
        return []
    if "depth_m" in df.columns:          # one row per station: the shallowest entry
        df = df.assign(_d=df["depth_m"].abs()).sort_values("_d")
    df = df.drop_duplicates(["station_id", "variable"])
    boundaries = _boundaries(cfg)
    lons_all = plot_lon(cfg, np.array([p[0] for p in pos.values()], dtype=float))
    extent = _extent(cfg, list(lons_all), [p[1] for p in pos.values()], boundaries)
    dpi = int(cfg.get("station_skill_map_dpi", 150))
    labels_on = bool(cfg.get("station_skill_map_labels", True))
    label = title_label or f"M{cfg['project_id']}"
    span = ""
    if "start" in df.columns and "end" in df.columns and len(df):
        span = f" ({str(df['start'].iloc[0])[:10]} to {str(df['end'].iloc[0])[:10]})"
    made = []
    for var, d in df.groupby("variable", sort=False):
        x = plot_lon(cfg, np.array([pos[s][0] for s in d["station_id"]], dtype=float))
        y = np.array([pos[s][1] for s in d["station_id"]], dtype=float)
        unit = UNITS.get(var, "")
        fig, axs = map_panels(extent, 3)
        for ax, metric, cmap, name, let in (
                (axs[0], "r2", "viridis", "R²", "a"),
                (axs[1], "rmse", "magma_r", f"RMSE ({unit})" if unit else "RMSE", "b"),
                (axs[2], "bias", "RdBu_r", f"Bias, model - obs ({unit})" if unit else "Bias", "c")):
            v = d[metric].to_numpy(dtype=float)
            lo, hi = _limits(cfg, var, metric, v)
            _draw_boundaries(ax, boundaries)
            order = np.argsort(np.abs(v - (0 if metric == "bias" else np.nanmean(v))))
            sc = ax.scatter(x[order], y[order], c=v[order], cmap=cmap, vmin=lo, vmax=hi, s=60,
                            edgecolors="k", linewidths=0.5, zorder=7)
            if labels_on:
                for xi, yi, sid in zip(x, y, d["station_id"]):
                    ax.annotate(sid, (xi, yi), xytext=(3, 3), textcoords="offset points",
                                fontsize=5, zorder=8)
            map_colorbar(fig, sc, ax, name, extend="both")
            map_title(ax, name, let)
        out = Path(out_dir) / f"{prefix}_{var}.jpg"
        save_map(fig, out, dpi, f"{label}: {LABELS.get(var, var)} skill at {len(d)} station(s){span}")
        made.append(out.name)
    print(f"  skill maps: {', '.join(made)}")
    return made
