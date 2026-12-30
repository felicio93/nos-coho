"""
coho/evaluation/stations/station_maps.py
========================================
Phase 5 step "plot_stations" (interactive, seconds): maps of the stations in
fix/station.in, one figure per kind of data, so the output points can be
checked before (or after) a run.

Every station line "<idx> <lon> <lat> <depth> ![VARS],<id>,<SOURCE>,<name>"
with an observation network id (CO-OPS, NDBC, USGS) goes on the map of each
variable in [VARS] (water level, water temperature, salinity, air pressure,
wind, wave height, wave period, wave direction, currents, ...), labelled with
its id. The marker and colour of each kind are fixed; the colours are the
ones of the station_skill / wave_skill time series. Station lines without an
id (a comment that is not [VARS],<id>,<SOURCE>,<name>, or another source) go
on a separate map, labelled with their name or line number.

Outputs in P{ID}/P{ID}_stations/:
    stations_<kind>.jpg     e.g. stations_water_level.jpg, stations_wave_height.jpg
    stations_no_id.jpg      station lines without an observation network id
    stations.csv            every station line: index, lon, lat, depth, kinds, id, source, name
    stations.done
"""

import argparse
import re
from pathlib import Path

from coho.core.config import load_config, model_dir

NETWORKS = {"CO-OPS", "NDBC", "USGS"}

# kind: (station.in tokens, label, colour, marker). Colours follow the
# station_skill (VAR_PLAN, wind) and wave_skill (WAVE_VAR_PLAN) time series.
KINDS = {
    "water_level": (("WL", "ELEV"), "Water level", "blue", "o"),
    "water_temperature": (("T", "TEMP"), "Water temperature", "red", "^"),
    "salinity": (("S", "SAL", "SALINITY"), "Salinity", "teal", "s"),
    "air_pressure": (("AIR_PRESSURE", "AIRPRESSURE", "PATM", "PRESSURE"), "Air pressure", "green", "D"),
    "wind": (("WIND", "WINDX", "WINDY"), "Wind", "purple", "v"),
    "wave_height": (("HS",), "Significant wave height", "steelblue", "p"),
    "wave_period": (("TM01", "TM02"), "Wave period", "darkorange", "h"),
    "wave_direction": (("DM",), "Wave direction", "seagreen", ">"),
    "currents": (("CU",), "Currents", "saddlebrown", "*"),
}
OTHER = ("Other", "dimgray", "X")


def kind_of(token: str):
    t = token.strip().upper()
    for k, (tokens, *_rest) in KINDS.items():
        if t in tokens:
            return k
    return None


def out_dir(cfg) -> Path:
    pid = cfg["project_id"]
    return model_dir(cfg) / f"P{pid}" / f"P{pid}_stations"


def read_station_lines(path: Path) -> list:
    """Every station line of station.in (also the ones without an id):
    dicts with index, lon, lat, depth, tokens, id, source, name, has_id."""
    from coho.core.station_parser import normalize_source
    lines = Path(path).read_text(errors="ignore").splitlines()
    out = []
    for raw in lines[2:]:
        s = raw.strip()
        if not s:
            continue
        data, _, comment = s.partition("!")
        nums = data.split()
        if len(nums) < 3:
            continue
        try:
            idx, lon, lat = int(float(nums[0])), float(nums[1]), float(nums[2])
            depth = float(nums[3]) if len(nums) > 3 else 0.0
        except ValueError:
            continue
        comment = comment.strip()
        tokens, fields = [], []
        m = re.match(r"^\[(.*?)\]\s*,?(.*)$", comment)
        if m:
            tokens = [t.strip() for t in m.group(1).split(",") if t.strip()]
            fields = [f.strip() for f in m.group(2).split(",")] if m.group(2).strip() else []
        sid = src = name = ""
        if len(fields) == 3:
            sid, src, name = fields[0], normalize_source(fields[1]), fields[2]
        elif fields:
            name = fields[-1]
        has_id = bool(sid) and src in NETWORKS
        if not name:
            name = comment if comment and not m else ""
        out.append({"index": idx, "lon": lon, "lat": lat, "depth": depth, "tokens": tokens,
                    "id": sid, "source": src, "name": name, "has_id": has_id})
    return out


def _extent(cfg, lon, lat, boundaries):
    from coho.evaluation import plot_common as pc
    pad = pc.plot_padding(cfg)
    if boundaries and "mesh_extent" in boundaries:
        e = boundaries["mesh_extent"]
        return [e[0] - pad[0], e[1] + pad[0], e[2] - pad[1], e[3] + pad[1]]
    return [min(lon) - 1, max(lon) + 1, min(lat) - 1, max(lat) + 1]


def _boundaries(cfg):
    from coho.core.plot_style import read_mesh_boundaries
    for name in ("hgrid.ll", "hgrid.gr3"):
        p = model_dir(cfg) / "fix" / name
        if p.exists():
            try:
                return read_mesh_boundaries(p)
            except Exception as exc:
                print(f"  [plot_stations] could not read {p.name}: {exc}")
    return None


def _map(cfg, stations, extent, boundaries, title, out_path, label_key, style_of, dpi):
    """One map: the stations with their marker / colour, labelled."""
    import numpy as np
    from coho.core.plot_style import _draw_boundaries, map_panels, map_title, save_map
    from coho.core.compare import plot_lon
    fig, axs = map_panels(extent, 1)
    ax = axs[0]
    _draw_boundaries(ax, boundaries)
    seen = {}
    for s in stations:
        lab, color, marker = style_of(s)
        x = float(plot_lon(cfg, np.array([s["lon"]]))[0])
        h = ax.scatter(x, s["lat"], marker=marker, s=46, color=color, edgecolors="k",
                       linewidths=0.5, zorder=7)
        seen.setdefault(lab, h)
        ax.annotate(label_key(s), (x, s["lat"]), xytext=(3, 3), textcoords="offset points",
                    fontsize=6, zorder=8,
                    bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.7))
    if len(seen) > 1:
        ax.legend(list(seen.values()), list(seen), fontsize=7, loc="best", framealpha=0.85)
    map_title(ax, title)
    save_map(fig, out_path, dpi)


def run_station_maps(cfg) -> bool:
    import pandas as pd
    st_in = model_dir(cfg) / "fix" / "station.in"
    if not st_in.exists():
        print(f"  plot_stations: no {st_in}, nothing to map.")
        return False
    stations = read_station_lines(st_in)
    if not stations:
        print(f"  plot_stations: no station lines in {st_in}.")
        return False
    odir = out_dir(cfg)
    odir.mkdir(parents=True, exist_ok=True)
    dpi = int(cfg.get("plot_stations_dpi", 150))
    boundaries = _boundaries(cfg)
    import numpy as np
    from coho.core.compare import plot_lon
    lons = plot_lon(cfg, np.array([s["lon"] for s in stations], dtype=float))
    extent = _extent(cfg, list(lons), [s["lat"] for s in stations], boundaries)

    def kinds(s):
        ks = [kind_of(t) for t in s["tokens"]]
        return [k for k in dict.fromkeys(ks) if k] + [f"other:{t}" for t, k in zip(s["tokens"], ks) if not k]

    with_id = [s for s in stations if s["has_id"]]
    no_id = [s for s in stations if not s["has_id"]]
    made = []
    by_kind = {}
    for s in with_id:
        for k in kinds(s):
            ss = by_kind.setdefault(k, [])
            # one marker per station: station.in often has a line per depth
            if not any(o["id"] == s["id"] and abs((o["lon"] - s["lon"] + 180) % 360 - 180) < 1e-4
                       and abs(o["lat"] - s["lat"]) < 1e-4 for o in ss):
                ss.append(s)
    for k, ss in by_kind.items():
        if k.startswith("other:"):
            tok = k.split(":", 1)[1]
            lab, color, marker = f"{OTHER[0]} ({tok})", OTHER[1], OTHER[2]
            fname = "stations_other_" + re.sub(r"[^A-Za-z0-9]+", "_", tok).lower()
        else:
            _, lab, color, marker = KINDS[k]
            fname = f"stations_{k}"
        srcs = ", ".join(f"{n} {src}" for src, n in pd.Series([s["source"] for s in ss])
                         .value_counts().items())
        _map(cfg, ss, extent, boundaries, f"{lab} stations ({len(ss)}: {srcs})",
             odir / f"{fname}.jpg", lambda s: s["id"],
             lambda s, lab=lab, color=color, marker=marker: (lab, color, marker), dpi)
        made.append(f"{fname}.jpg")

    def style_no_id(s):
        ks = [k for k in kinds(s) if not k.startswith("other:")]
        if ks:
            _, lab, color, marker = KINDS[ks[0]]
            return lab, color, marker
        return "no variable" if not s["tokens"] else OTHER[0], OTHER[1], OTHER[2]

    if no_id:
        _map(cfg, no_id, extent, boundaries,
             f"Station lines without an observation network id ({len(no_id)})",
             odir / "stations_no_id.jpg", lambda s: s["name"][:18] or f"#{s['index']}",
             style_no_id, dpi)
        made.append("stations_no_id.jpg")
    pd.DataFrame([{"index": s["index"], "lon": s["lon"], "lat": s["lat"], "depth": s["depth"],
                   "kinds": ";".join(kinds(s)), "id": s["id"], "source": s["source"],
                   "name": s["name"], "has_id": s["has_id"]} for s in stations]
                 ).to_csv(odir / "stations.csv", index=False)
    (odir / "stations.done").touch()
    print(f"  plot_stations: {len(stations)} station lines ({len(with_id)} with an id, "
          f"{len(no_id)} without) -> {', '.join(made)} in {odir}")
    return True


def main():
    ap = argparse.ArgumentParser(description="Maps of the fix/station.in stations, one per kind")
    ap.add_argument("--config", required=True)
    a = ap.parse_args()
    run_station_maps(load_config(Path(a.config)))


if __name__ == "__main__":
    main()
