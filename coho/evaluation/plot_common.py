"""
coho/evaluation/plot_common.py
==============================
Shared plotting helpers of the evaluation steps (frames, zooms, colour
limits, GIFs, plot_outputs_vars entries). The SCHISM output readers live in
coho.io.schism and are re-exported here, so `pc.load_mesh`,
`pc.extract_layer`, ... keep working.
"""

from pathlib import Path

from coho.io.schism import *  # noqa: F401,F403
from coho.io.schism import (  # noqa: F401
    NEW_TO_OLD_IO_VAR, OLD_IO_VAR_MAP, SAFE_DROP, VECTOR_COMPONENT, _has_vertical_dim,
    detect_output_format, expand_elem_values, extract_layer, extract_oldio_var,
    list_oldio_stacks, list_output_stacks, load_mesh, mesh_file, node_blocks, old_name,
    read_nodes, run_outputs, safe_drop, split_quads, stack_number, var_name)


# =============================================================================
# Frame rendering
# =============================================================================

def plot_padding(cfg: dict):
    """(lon, lat) map margin in degrees around the mesh for field frames:
    postprocess.yaml plot_padding_deg, default the shared 5.0 / 2.0."""
    from coho.core.plot_style import PADDING_LON, PADDING_LAT
    pad = cfg.get("plot_padding_deg")
    if pad is None:
        return (PADDING_LON, PADDING_LAT)
    if isinstance(pad, (int, float)):
        return (float(pad), float(pad))
    return (float(pad[0]), float(pad[1]))


def plot_range(cfg: dict, key: str, auto=None):
    """(lo, hi) of a colour bar or axis from postprocess.yaml: key: [lo, hi]
    (either end null = automatic), or one number v for a range symmetric
    about 0 (-v, v). Missing or null: auto, a (lo, hi) pair or a function
    returning one (called only when needed)."""
    v = cfg.get(key)
    if v is None:
        return auto() if callable(auto) else auto
    if isinstance(v, (int, float)):
        return (-abs(float(v)), abs(float(v)))
    lo, hi = (list(v) + [None, None])[:2]
    if lo is None or hi is None:
        a = auto() if callable(auto) else auto
        a = a or (None, None)
        lo = a[0] if lo is None else lo
        hi = a[1] if hi is None else hi
    return (None if lo is None else float(lo), None if hi is None else float(hi))


def render_frame(triang, values, title, out_path, cbar_label,
                 cmap="jet", vmin=None, vmax=None,
                 depth=None, isobaths=(200, 2000),
                 dpi=150, quality=90, boundaries=None, is_elem=False,
                 padding=None, extent=None, overlay=None):
    """Render one JPEG frame using the shared workflow style plus isobaths.
    padding: (lon, lat) margin in degrees (None = shared default).
    extent:  [lon_min, lon_max, lat_min, lat_max] zoom (None = whole mesh).
    overlay: optional callable(ax) for extra lines (None = none)."""
    import numpy as np
    from coho.core.plot_style import (
        make_frame_tripcolor, PADDING_LON, PADDING_LAT,
    )

    pad_lon, pad_lat = padding or (PADDING_LON, PADDING_LAT)
    return make_frame_tripcolor(
        triang, np.asarray(values), title=title, out_path=Path(out_path),
        cbar_label=cbar_label, cmap=cmap, vmin=vmin, vmax=vmax,
        dpi=dpi, quality=quality, boundaries=boundaries,
        depth=depth, isobaths=isobaths, is_elem=is_elem,
        padding_lon=pad_lon, padding_lat=pad_lat, extent=extent,
        overlay=overlay,
    )


def plot_zooms(cfg: dict, var_name: str) -> list:
    """postprocess.yaml plot_zooms entries that apply to var_name, as
    (name, [lon_min, lon_max, lat_min, lat_max]). An entry without 'vars'
    applies to every plot_outputs variable."""
    zooms = []
    for z in cfg.get("plot_zooms") or []:
        names = z.get("vars")
        if names and var_name not in names:
            continue
        lon, lat = z["lon"], z["lat"]
        zooms.append((str(z["name"]),
                      [float(min(lon)), float(max(lon)),
                       float(min(lat)), float(max(lat))]))
    return zooms


def robust_limits(values, vmin, vmax):
    """Fill None color limits from the 2nd/98th percentiles of finite data."""
    import numpy as np
    arr    = np.asarray(values)
    finite = arr[np.isfinite(arr)]
    if finite.size == 0:
        return (0.0, 1.0)
    lo = float(np.percentile(finite, 2))  if vmin is None else vmin
    hi = float(np.percentile(finite, 98)) if vmax is None else vmax
    if lo == hi:
        hi = lo + 1e-6
    return (lo, hi)

# =============================================================================
# GIF assembly
# =============================================================================

def assemble_gif(frame_paths, gif_path: Path, fps: int = 4,
                 keep_frames: bool = True):
    """Assemble sorted frame JPEGs into a GIF."""
    import imageio.v2 as imageio
    frame_paths = sorted(str(p) for p in frame_paths)
    if not frame_paths:
        print(f"  No frames for {gif_path.name}; skipping GIF.")
        return
    images = [imageio.imread(f) for f in frame_paths]
    imageio.mimsave(str(gif_path), images, duration=1.0 / max(fps, 1), loop=0)
    print(f"  GIF: {gif_path}  ({len(images)} frames)")
    if not keep_frames:
        for f in frame_paths:
            Path(f).unlink(missing_ok=True)
        print(f"  Removed {len(frame_paths)} individual frames.")

# =============================================================================
# Variable-spec + output-file helpers
# =============================================================================

def var_spec(entry: dict) -> dict:
    """Normalise a postprocess.yaml variable entry with defaults."""
    return {
        "file_prefix": entry.get("file_prefix", ""),
        "var_name":    entry.get("var_name", ""),
        "label":       entry.get("label", entry.get("var_name", "")),
        "cmap":        entry.get("cmap", "jet"),
        "vmin":        entry.get("vmin", None),
        "vmax":        entry.get("vmax", None),
        "is_3d":       bool(entry.get("is_3d", False)),
        "layer":       entry.get("layer", "surface"),
        "loc":         str(entry.get("loc", "node")).lower(),
    }


def mesh_geometry(cfg: dict):
    """(x, y, triangles) of the run's fix/hgrid.gr3 (or hgrid.ll), cached per
    file; None if there is no mesh file."""
    from coho.core.config import model_dir
    from coho.core.geo import mesh_triangles
    from coho.core.vgrid import read_hgrid
    for name in ("hgrid.gr3", "hgrid.ll"):
        p = model_dir(cfg) / "fix" / name
        if p.exists():
            key = str(p.resolve())
            if key not in _MESH_CACHE:
                x, y, _, i34, conn = read_hgrid(p)
                _MESH_CACHE[key] = (x, y, mesh_triangles(i34, conn))
            return _MESH_CACHE[key]
    return None


_MESH_CACHE: dict = {}


def inside_domain(cfg: dict, lon, lat):
    """Points inside the run's mesh (not only its lon/lat box); all True if
    the mesh file is missing."""
    import numpy as np
    from coho.core.geo import inside_mesh
    g = mesh_geometry(cfg)
    if g is None:
        return np.ones(np.size(lon), dtype=bool)
    return inside_mesh(lon, lat, *g)


def track_map(ax, cfg: dict, boundaries, lon, lat, times, tmin, tmax,
              cmap="turbo", s=6, title=None):
    """Whole-domain map with mesh boundaries and a track (glider, Argo float)
    coloured by time; returns the scatter (for a colorbar with
    time_colorbar)."""
    import matplotlib.dates as mdates
    import numpy as np
    from coho.core.compare import plot_lon
    from coho.core.plot_style import PADDING_LAT, PADDING_LON, _draw_boundaries
    _draw_boundaries(ax, boundaries)
    tn = mdates.date2num(np.asarray(times, dtype="datetime64[ms]").astype(object))
    t0, t1 = (mdates.date2num(np.datetime64(str(v), "ms").astype(object)) for v in (tmin, tmax))
    sc = ax.scatter(plot_lon(cfg, lon), lat, c=tn, cmap=cmap, vmin=t0, vmax=t1,
                    s=s, edgecolor="none", zorder=6, rasterized=True)
    if boundaries is not None and "mesh_extent" in boundaries:
        x0, x1, y0, y1 = boundaries["mesh_extent"]
        ax.set_xlim(x0 - PADDING_LON, x1 + PADDING_LON)
        ax.set_ylim(y0 - PADDING_LAT, y1 + PADDING_LAT)
    ax.set_aspect("equal")
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.grid(True, linestyle="--", alpha=0.3, zorder=0)
    if title:
        ax.set_title(title, fontweight="bold")
    return sc


def time_colorbar(fig, sc, ax, label="date", fmt="%Y-%m"):
    import matplotlib.dates as mdates
    cb = fig.colorbar(sc, ax=ax, pad=0.01)
    cb.set_label(label)
    cb.ax.yaxis.set_major_formatter(mdates.DateFormatter(fmt))
    return cb


def section_figure(boundaries, width=12.0, section_h=3.2):
    """Figure for a track's sections: a whole-domain map on top (its height
    from the domain's shape, so the map fills the width), then three
    depth-time panels sharing the time axis. Returns (fig, map_ax, [3 axes])."""
    import matplotlib.pyplot as plt
    from coho.core.plot_style import PADDING_LAT, PADDING_LON
    map_h = 4.0
    if boundaries is not None and "mesh_extent" in boundaries:
        x0, x1, y0, y1 = boundaries["mesh_extent"]
        dx, dy = (x1 - x0) + 2 * PADDING_LON, (y1 - y0) + 2 * PADDING_LAT
        map_h = min(7.0, max(2.5, (width - 1.6) * dy / max(dx, 1e-6)))
    fig = plt.figure(figsize=(width, map_h + 3 * section_h + 0.8), constrained_layout=True)
    gs = fig.add_gridspec(4, 1, height_ratios=[map_h, section_h, section_h, section_h])
    axm = fig.add_subplot(gs[0])
    axs = [fig.add_subplot(gs[1])]
    axs += [fig.add_subplot(gs[k], sharex=axs[0]) for k in (2, 3)]
    return fig, axm, axs
