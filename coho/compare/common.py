"""Helpers shared by several compare modes (run folders, frame workers,
GIF assembly, tiling)."""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401

__all__ = ['_is_oldio', '_var_path', '_mdir', '_run_dirs', '_postprocess_yaml', '_stack_times', '_BYTES_PER_TRI', '_available_bytes', '_cap_workers', '_W', '_load_run_mesh', '_OLDIO_EXTRA', '_read', '_assemble_limited', 'TS_VARS', 'WAVE_TS', '_tile_frames', '_unit_xyz']


def _is_oldio(path) -> bool:
    return Path(path).name.startswith("schout_")


def _var_path(out2d_path: str, prefix: str) -> str:
    """The <prefix>_N.nc next to out2d_N.nc (same stack number); old I/O
    keeps every variable in schout_N.nc."""
    if prefix == "out2d" or _is_oldio(out2d_path):
        return out2d_path
    p = Path(out2d_path)
    return str(p.with_name(f"{prefix}_{pc.stack_number(p)}.nc"))


def _mdir(root: Path, pid: str) -> Path:
    return root / f"M{pid}"


def _run_dirs(root: Path, pid: str) -> list:
    return sorted(p for p in (_mdir(root, pid) / f"R{pid}").glob(f"R{pid}_*")
                  if (p / "outputs").is_dir())


def _postprocess_yaml(root: Path, pid: str) -> dict:
    import yaml
    f = _mdir(root, pid) / "config" / "postprocess.yaml"
    return (yaml.safe_load(f.read_text()) or {}) if f.exists() else {}


def _stack_times(root: Path, pid: str) -> dict:
    """{datetime64[s]: (out2d or schout path, time index)} over all run
    groups; the first group wins where groups overlap. Old I/O runs (UFS,
    combined schout_N.nc) are indexed by their schout stacks."""
    import numpy as np
    import xarray as xr
    index = {}
    for rdir in _run_dirs(root, pid):
        stacks = (pc.list_output_stacks(rdir / "outputs", "out2d")
                  or pc.list_oldio_stacks(rdir / "outputs"))
        for nc in stacks:
            with xr.open_dataset(str(nc), drop_variables=pc.SAFE_DROP) as ds:
                times = ds["time"].values.astype("datetime64[s]")
            for i, t in enumerate(times):
                index.setdefault(np.datetime64(t, "s"), (str(nc), i))
    return index


# Bytes per triangle drawn by one worker (matplotlib tripcolor + the meshes it
# keeps), measured on Gaea C6: 32 workers x 2 runs x 3.6 M triangles used
# 376 GB (~1.6 KB per triangle and run); rounded up.
_BYTES_PER_TRI = 1700


def _available_bytes():
    """Memory this job may use: the SLURM allocation if one is set, else what
    the node has available."""
    import os
    lim = []
    for k in ("SLURM_MEM_PER_NODE",):
        v = os.environ.get(k, "")
        if v.isdigit() and int(v) > 0:
            lim.append(int(v) * 1024 ** 2)
    v = os.environ.get("SLURM_MEM_PER_CPU", "")
    n = os.environ.get("SLURM_CPUS_ON_NODE", "")
    if v.isdigit() and n.isdigit() and int(v) > 0:
        lim.append(int(v) * int(n) * 1024 ** 2)
    try:
        for line in open("/proc/meminfo"):
            if line.startswith("MemAvailable:"):
                lim.append(int(line.split()[1]) * 1024)
                break
    except OSError:
        pass
    return min(lim) if lim else None


def _cap_workers(requested, ntris, extra_gb=0.0):
    """requested, lowered so that the workers fit in this job's memory
    (85 %, after the parent process): each worker holds every run's mesh and
    draws all of its triangles."""
    avail = _available_bytes()
    if not avail or requested <= 1:
        return requested
    per = _BYTES_PER_TRI * sum(ntris) + extra_gb * 1024 ** 3
    parent = 0.5 * per
    fit = max(1, int((0.85 * avail - parent) // per))
    gb = 1024 ** 3
    if fit < requested:
        print(f"  NOTE: using {fit} worker(s) instead of {requested}: "
              f"~{per / gb:.1f} GB each, {avail / gb:.0f} GB available")
        return fit
    print(f"  memory: {requested} worker(s) x ~{per / gb:.1f} GB "
          f"of {avail / gb:.0f} GB available")
    return requested


_W = {}   # per-worker state (meshes, open files), filled by _init_worker


def _load_run_mesh(root, pid, first_nc):
    from coho.core.plot_style import read_mesh_boundaries
    x, y, _, tri, is_tri = pc.load_mesh(Path(first_nc))
    bnd = None
    for name in ("hgrid.ll", "hgrid.gr3"):
        f = _mdir(root, pid) / "fix" / name
        if f.exists():
            try:
                bnd = read_mesh_boundaries(f)
            except Exception:
                bnd = None
            break
    return {"x": x, "y": y, "tris": tri.triangles, "is_tri": is_tri,
            "boundaries": bnd}


# New I/O names of the dry flags -> old I/O (schout) names; same convention
# (1 = dry).
_OLDIO_EXTRA = {"dryFlagElement": "wetdry_elem", "dryFlagNode": "wetdry_node"}


def _read(path, var, idx, layer=None):
    """One time of a variable at all nodes (or elements): the given level of
    a 3D variable (layer, default surface), and for old I/O the new I/O name
    is mapped to the schout one (vector components from the 'two' axis)."""
    import numpy as np
    import netCDF4
    files = _W.setdefault("files", {})
    ds = files.get(path)
    if ds is None:
        if not Path(path).exists():
            return None
        ds = files[path] = netCDF4.Dataset(path)
    comp = None
    if _is_oldio(path):
        comp = pc.VECTOR_COMPONENT.get(var)
        var = _OLDIO_EXTRA.get(var) or pc.NEW_TO_OLD_IO_VAR.get(var, var)
    if var not in ds.variables:
        return None
    v = ds.variables[var]
    sl = [idx]
    for dim in v.dimensions[1:]:
        if "vgrid" in dim.lower() or "layer" in dim.lower():
            sl.append(-1 if layer is None else layer)
        elif dim == "two":
            sl.append(0 if comp is None else comp)
        else:
            sl.append(slice(None))
    return np.ma.filled(v[tuple(sl)], np.nan).astype("f8")


def _assemble_limited(frames, gif: Path, fps: int, max_mb: float):
    """GIF of evenly spaced frames, as many as fit in max_mb (first and
    last frame always kept)."""
    import numpy as np
    from PIL import Image
    frames = [str(f) for f in frames]
    if not frames:
        print(f"  No frames for {gif.name}; skipping GIF.")
        return
    cache = {}

    def img(f):
        if f not in cache:
            cache[f] = Image.open(f).convert("RGB").quantize(
                colors=256, method=Image.Quantize.MEDIANCUT,
                dither=Image.Dither.NONE)
        return cache[f]

    n = len(frames)
    keep = n
    while True:
        idx = np.unique(np.round(np.linspace(0, n - 1, keep)).astype(int))
        sel = [img(frames[i]) for i in idx]
        sel[0].save(gif, save_all=True, append_images=sel[1:],
                    duration=int(1000 / max(fps, 1)), loop=0, optimize=True)
        mb = gif.stat().st_size / 1e6
        if mb <= max_mb or len(idx) <= 2:
            break
        keep = max(2, int(len(idx) * max_mb / mb * 0.95))
    print(f"  GIF: {gif}  ({len(idx)} of {n} frames, {mb:.1f} MB)")


# token used by station_skill, staout file, label, unit, file stem
TS_VARS = {
    "wl":   ("WL",   1, "Water level",       "m",  "wl"),
    "temp": ("TEMP", 5, "Water temperature", "°C", "temp"),
}


# token, NDBC column, label, unit, circular
WAVE_TS = {
    "hs":   ("HS",   "WVHT", "Significant wave height", "m",   False),
    "tm01": ("TM01", "APD",  "Mean wave period (TM01 / APD)", "s", False),
    "dm":   ("DM",   "MWD",  "Mean wave direction (from)", "deg", True),
}


def _tile_frames(paths, labels, out_jpg, height):
    """The frames side by side (each scaled to `height` px) with a title
    band per panel."""
    from PIL import Image, ImageDraw, ImageFont
    ims = []
    for f in paths:
        im = Image.open(f).convert("RGB")
        w = int(im.width * height / im.height)
        ims.append(im.resize((w, height), Image.LANCZOS))
    band = 40
    W = sum(i.width for i in ims)
    canvas = Image.new("RGB", (W, height + band), "white")
    draw = ImageDraw.Draw(canvas)
    try:
        font = ImageFont.truetype("DejaVuSans-Bold.ttf", 24)
    except OSError:
        font = ImageFont.load_default()
    x = 0
    for im, lab in zip(ims, labels):
        canvas.paste(im, (x, band))
        draw.text((x + im.width // 2, band // 2), lab, fill="black",
                  font=font, anchor="mm")
        x += im.width
    canvas.save(out_jpg, quality=88)


def _unit_xyz(lon, lat):
    import numpy as np
    lo, la = np.radians(lon), np.radians(lat)
    return np.column_stack((np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo),
                            np.sin(la)))
