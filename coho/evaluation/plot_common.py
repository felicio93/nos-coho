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
