"""
coho/evaluation/fields/plot_transects.py
========================================
Phase 5 step "plot_transects" — vertical sections of 3D SCHISM output along
transects, as frames and GIFs (like plot_outputs, for the water column).

Transects: SCHISM build-point files (.bp) — a first line with the number of
points, then one line per point "id lon lat value" — every fix/transect*.bp
(or the list transects_files). Each is named after its file (fix/
transect_bering_strait.bp -> bering_strait). Longitudes in either
convention.

Each transect point takes the k nearest mesh nodes (transects_n_nearest),
inverse-distance weighted, level by level over the nodes that have that
level. The depths of the levels come from the output itself
(zCoordinates_*.nc for new I/O, zcor in schout for old I/O), at every time,
so any vertical grid (LSC2, SZ, pure sigma) and the free surface are drawn
as the model has them. Points farther than transects_max_km from every node
(off the mesh) are left blank.

Variables (transects_vars, entries like plot_outputs_vars): any 3D node
variable (temperature, salinity, horizontalVelX / Y, verticalVelocity,
waterDensity, ...), plus two derived from the horizontal velocity:
  alongTransectVelocity   component along the transect, + from A (first
                          point) towards B (last point)
  crossTransectVelocity   component across it, + to the left of A -> B
                          (the flow through the section)
Optional per entry: vmin / vmax, levels (discrete colour bands), contours
(solid black labelled lines at these values, e.g. [0, 2, 4, 6, 8] °C).

Stage 1 (MPI): one task per output file and transect, distributed over the
ranks; frames in P{ID}/P{ID}_transects/frames/<transect>/.
Stage 2 (serial): one GIF per transect and variable, the time mean over all
frames (<transect>_<var>_mean.jpg: each level's mean value at its mean depth;
a point and level needs a value in half the frames), and a location map per
transect (map_<transect>.jpg) -> P{ID}/P{ID}_transects/, transects.done.
"""

import argparse
import gc
import sys
from pathlib import Path

from coho.core.config import list_months, load_config, model_dir
from coho.core.geo import KM_PER_DEG
from coho.core.geo import like as mesh_lon
from coho.evaluation import plot_common as pc

DERIVED = ("alongTransectVelocity", "crossTransectVelocity")
Z_NEW, Z_OLD = "zCoordinates", "zcor"


# =============================================================================
# Paths and settings
# =============================================================================

def out_dir(cfg) -> Path:
    pid = cfg["project_id"]
    return model_dir(cfg) / f"P{pid}" / f"P{pid}_transects"


def frames_dir(cfg) -> Path:
    return out_dir(cfg) / "frames"


def transect_files(cfg) -> list:
    files = cfg.get("transects_files")
    fix = model_dir(cfg) / "fix"
    if files:
        out = []
        for f in ([files] if isinstance(files, str) else files):
            p = Path(str(f))
            out.append(p if p.is_absolute() else fix / p)
        return out
    return sorted(fix.glob("transect*.bp"))


def _stem_parts(path: Path):
    """(name, max depth or None) of a transect file: transect_<name>.bp, or
    transect_<name>__<N>m.bp to draw it down to N m only."""
    import re
    stem = Path(path).stem
    for pre in ("transect_", "transect-", "transect"):
        if stem.startswith(pre) and len(stem) > len(pre):
            stem = stem[len(pre):]
            break
    m = re.match(r"^(.*)__(\d+(?:\.\d+)?)m$", stem)
    if m and m.group(1):
        return m.group(1), float(m.group(2))
    return stem, None


def transect_name(path: Path) -> str:
    return _stem_parts(path)[0]


def var_specs(cfg) -> list:
    out = []
    for e in cfg.get("transects_vars") or []:
        name = e.get("var_name", "")
        out.append({
            "var_name": name,
            "file_prefix": e.get("file_prefix") or name,
            "label": e.get("label", name),
            "cmap": e.get("cmap", "turbo"),
            "vmin": e.get("vmin"),
            "vmax": e.get("vmax"),
            "levels": e.get("levels"),
            "contours": e.get("contours") or [],
        })
    return out


def settings(cfg) -> dict:
    return {
        "every_hours": int(cfg.get("transects_every_hours",
                                   cfg.get("plot_outputs_every_hours", 24))),
        "start": cfg.get("transects_start"),
        "end": cfg.get("transects_end"),
        "k": max(1, int(cfg.get("transects_n_nearest", 3))),
        "max_km": cfg.get("transects_max_km"),
        "off_factor": float(cfg.get("transects_off_mesh_factor", 2.0)),
        "max_depth": cfg.get("transects_max_depth"),
        "shading": str(cfg.get("transects_shading", "gouraud")),
        "dpi": int(cfg.get("transects_dpi", 150)),
        "fps": int(cfg.get("transects_fps", 4)),
        "map_pad_deg": float(cfg.get("transects_map_pad_deg", 2.0)),
    }


def read_bp(path: Path):
    """(lon, lat) of a SCHISM build-point file."""
    import numpy as np
    lines = Path(path).read_text().split("\n")
    n = int(lines[0].split()[0])
    pts = np.array([[float(v) for v in ln.split()[1:3]]
                    for ln in lines[1:1 + n] if ln.split()])
    if pts.shape[0] < 2:
        raise SystemExit(f"ERROR: {path}: a transect needs at least 2 points")
    return pts[:, 0], pts[:, 1]


# =============================================================================
# Transect geometry (shared by every rank)
# =============================================================================

def _mesh_xy(nc_path):
    import numpy as np
    import xarray as xr
    with xr.open_dataset(str(nc_path), drop_variables=pc.SAFE_DROP) as ds:
        x = np.asarray(ds["SCHISM_hgrid_node_x"].values, dtype=float)
        y = np.asarray(ds["SCHISM_hgrid_node_y"].values, dtype=float)
        d = np.asarray(ds["depth"].values, dtype=float)
    return x, y, d


def geometry(cfg, x, y):
    """Per transect: name, points, distance (km), neighbour nodes and
    weights, unit direction (east, north) at each point."""
    import numpy as np
    from scipy.spatial import cKDTree
    st = settings(cfg)
    lat0 = np.radians(np.nanmean(y))
    tree = cKDTree(np.c_[x * np.cos(lat0), y])
    out = []
    for f in transect_files(cfg):
        if not Path(f).exists():
            raise SystemExit(f"ERROR: transect file {f} not found")
        lon, lat = read_bp(f)
        lon = mesh_lon(lon, x)
        cosl = np.cos(np.radians(lat))
        dx = np.diff(lon) * KM_PER_DEG * cosl[:-1]
        dy = np.diff(lat) * KM_PER_DEG
        dist = np.r_[0.0, np.cumsum(np.hypot(dx, dy))]
        gx = np.gradient(lon) * KM_PER_DEG * cosl
        gy = np.gradient(lat) * KM_PER_DEG
        norm = np.hypot(gx, gy)
        norm[norm == 0] = 1.0
        dist_deg, nodes = tree.query(np.c_[lon * np.cos(lat0), lat], k=st["k"])
        dist_deg = dist_deg.reshape(lon.size, -1)
        nodes = nodes.reshape(lon.size, -1)
        w = 1.0 / np.maximum(dist_deg, 1e-9)
        w /= w.sum(axis=1, keepdims=True)
        # Off the mesh: much farther from the nearest node than that node is
        # from its own nearest neighbour (local resolution), or beyond
        # transects_max_km when set.
        n0 = nodes[:, 0]
        spacing, _ = tree.query(np.c_[x[n0] * np.cos(lat0), y[n0]], k=2)
        off = dist_deg[:, 0] > st["off_factor"] * spacing[:, 1]
        if st["max_km"] is not None:
            off |= dist_deg[:, 0] * KM_PER_DEG > float(st["max_km"])
        name, zmax = _stem_parts(f)
        out.append({"name": name, "max_depth": zmax, "file": str(f), "lon": lon, "lat": lat,
                    "dist": dist, "nodes": nodes, "w": w, "off": off,
                    "tx": gx / norm, "ty": gy / norm})
    names = [tr["name"] for tr in out]
    dup = sorted({n for n in names if names.count(n) > 1})
    if dup:
        files = [Path(tr["file"]).name for tr in out if tr["name"] in dup]
        raise SystemExit(f"ERROR: transect files with the same name ({', '.join(dup)}): "
                         f"{', '.join(files)}. The __<N>m suffix only sets the depth: give a "
                         f"depth-limited copy its own name, e.g. transect_<name>_1000m__1000m.bp")
    return out


# =============================================================================
# Reading one output file (only the nodes a transect needs)
# =============================================================================

def _valid(a):
    import numpy as np
    return np.isfinite(a) & (a > -9990.0) & (a < 1.0e30)


def _interp(vals, valid, inv, w):
    """IDW of node values (nnode, nlev) onto the transect points over the
    valid nodes of each level -> (npts, nlev)."""
    import numpy as np
    v = np.where(valid, vals, 0.0)[inv]          # (npts, k, nlev)
    m = valid[inv].astype(float)
    ww = w[:, :, None] * m
    den = ww.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = (v * ww).sum(axis=1) / den
    out[den <= 0] = np.nan
    return out


class _Source:
    """Variables of one output stack N: new I/O <prefix>_N.nc files or the
    old I/O schout_N.nc, with velocity components and the level depths."""

    def __init__(self, fmt, outputs: Path, stack: int):
        import xarray as xr
        self.fmt, self.outputs, self.stack = fmt, Path(outputs), int(stack)
        self.ds = {}
        if fmt == "old":
            self.ds["schout"] = xr.open_dataset(str(outputs / f"schout_{stack}.nc"))
            self.times = self.ds["schout"]["time"].values
        else:
            z = self._open(Z_NEW)
            self.times = z["time"].values if z is not None else None

    def _open(self, prefix):
        import xarray as xr
        if prefix not in self.ds:
            f = self.outputs / f"{prefix}_{self.stack}.nc"
            self.ds[prefix] = xr.open_dataset(str(f)) if f.exists() else None
        return self.ds[prefix]

    def array(self, name, prefix=None):
        """DataArray of a new I/O name (old I/O names mapped), and the vector
        component index (None for scalars)."""
        if self.fmt == "old":
            ds = self.ds["schout"]
            old = pc.NEW_TO_OLD_IO_VAR.get(name, name)
            if name == Z_NEW:
                old = Z_OLD
            if old not in ds:
                return None, None
            return ds[old], pc.VECTOR_COMPONENT.get(name)
        ds = self._open(prefix or name)
        if ds is None or name not in ds:
            return None, None
        return ds[name], None

    def close(self):
        for ds in self.ds.values():
            if ds is not None:
                ds.close()


def _column_values(src, name, prefix, t, idx, blocks):
    """(nnode, nlev) of a variable at time index t, or None."""
    import numpy as np
    da, comp = src.array(name, prefix)
    if da is None:
        return None
    node_dim = next(d for d in da.dims if "node" in d.lower())
    a = pc.read_nodes(da.isel(time=t), idx, blocks, node_dim).astype("f8")
    if comp is not None:
        two = [i for i, s in enumerate(a.shape) if s == 2 and i > 0]
        a = np.take(a, comp, axis=two[-1])
    if a.ndim == 1:
        a = a[:, None]
    return a


# =============================================================================
# Frames
# =============================================================================

def _in_window(st, t) -> bool:
    import numpy as np
    if st["start"] and np.datetime64(t) < np.datetime64(str(st["start"])):
        return False
    if st["end"] and np.datetime64(t) >= np.datetime64(str(st["end"])) + np.timedelta64(1, "D"):
        return False
    return True


def _on_cadence(t, every) -> bool:
    import numpy as np
    if every <= 0:
        return True
    h = (np.datetime64(t) - np.datetime64(t, "D")) / np.timedelta64(1, "h")
    return round(float(h)) % every == 0


def _norm(vs):
    from matplotlib.colors import BoundaryNorm
    import matplotlib.pyplot as plt
    if vs["levels"]:
        lev = sorted(float(v) for v in vs["levels"])
        cmap = plt.get_cmap(vs["cmap"], len(lev) - 1)
        return cmap, BoundaryNorm(lev, cmap.N, extend="neither"), lev
    return plt.get_cmap(vs["cmap"]), None, None


def render_section(tr, depth_pts, values, vs, title, out_path, st, vlim):
    """One section frame: distance (km) x depth (m), values (npts, nlev)."""
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from coho.core.plot_style import TITLE_FS, LABEL_FS, TICK_FS, CBAR_FS

    z = depth_pts.copy()                         # depth below datum, + down
    ok = np.isfinite(z) & np.isfinite(values)
    col_ok = ok.any(axis=1)
    zz = np.where(ok, z, np.nan)
    bottom = np.full(z.shape[0], np.nan)
    top = np.full(z.shape[0], np.nan)
    bottom[col_ok] = np.nanmax(zz[col_ok], axis=1)
    top[col_ok] = np.nanmin(zz[col_ok], axis=1)
    # Collapse missing levels onto the column's bottom (for pcolormesh).
    zf = np.where(ok, z, bottom[:, None])
    zf[~col_ok] = 0.0
    X = np.broadcast_to(tr["dist"][:, None], zf.shape)
    V = np.ma.masked_invalid(np.where(ok, values, np.nan))

    cmap, norm, lev = _norm(vs)
    fig, ax = plt.subplots(figsize=(10, 4.8), constrained_layout=True)
    kw = {"cmap": cmap, "rasterized": True}
    if norm is not None:
        kw["norm"] = norm
    else:
        kw["vmin"], kw["vmax"] = vlim
    shading = st["shading"] if st["shading"] in ("gouraud", "nearest", "auto") else "gouraud"
    if lev:                                      # discrete bands: filled contours
        pcm = ax.contourf(X, zf, V, levels=lev, cmap=cmap, norm=norm, extend="both")
    else:
        pcm = ax.pcolormesh(X, zf, V, shading=shading, **kw)
    # solid black lines at the contour values (negative ones too: matplotlib
    # would dash them), labelled
    lines = sorted({float(c) for c in vs["contours"]})
    if lines:
        try:
            cs = ax.contour(X, zf, V, levels=lines, colors="k", linewidths=0.8,
                            linestyles="solid")
            ax.clabel(cs, fmt="%g", fontsize=7)
        except Exception:
            pass
    dmax = tr.get("max_depth") or st["max_depth"]
    dmax = float(dmax) if dmax else float(np.nanmax(bottom)) * 1.05 if np.isfinite(bottom).any() else 10.0
    b = np.where(np.isfinite(bottom), bottom, dmax)
    ax.fill_between(tr["dist"], b, dmax * 1.5 + 1, color="0.55", zorder=3, lw=0)
    ax.plot(tr["dist"], top, color="k", lw=0.6, zorder=4)
    ax.set_xlim(tr["dist"][0], tr["dist"][-1])
    ax.set_ylim(dmax, min(0.0, float(np.nanmin(top))) - 0.02 * dmax
                if np.isfinite(top).any() else 0.0)
    cbar = fig.colorbar(pcm, ax=ax, pad=0.02, fraction=0.046, shrink=0.95,
                        ticks=lev if lev and len(lev) <= 15 else None)
    cbar.set_label(vs["label"], fontsize=CBAR_FS)
    cbar.ax.tick_params(labelsize=TICK_FS)
    a, bb = (tr["lon"][0], tr["lat"][0]), (tr["lon"][-1], tr["lat"][-1])
    ax.set_xlabel(f"Distance from A (km)    A = {a[0]:.2f}°E {a[1]:.2f}°N,  "
                  f"B = {bb[0]:.2f}°E {bb[1]:.2f}°N", fontsize=LABEL_FS)
    ax.set_ylabel("Depth (m)", fontsize=LABEL_FS)
    ax.tick_params(labelsize=TICK_FS)
    ax.text(0.0, 1.01, "A", transform=ax.transAxes, fontweight="bold", ha="left", va="bottom")
    ax.text(1.0, 1.01, "B", transform=ax.transAxes, fontweight="bold", ha="right", va="bottom")
    ax.set_title(title, fontsize=TITLE_FS, fontweight="bold", pad=14)
    fig.savefig(out_path, dpi=st["dpi"], format="jpeg", pil_kwargs={"quality": 90})
    plt.close(fig)


def _limits(vs, arrays):
    import numpy as np
    lo, hi = vs["vmin"], vs["vmax"]
    if lo is not None and hi is not None:
        return float(lo), float(hi)
    vals = np.concatenate([a[np.isfinite(a)].ravel() for a in arrays]) if arrays else np.array([])
    if not vals.size:
        return (0.0, 1.0)
    if vs["var_name"] in DERIVED or vs["var_name"].startswith(("horizontalVel", "verticalVel")):
        m = float(np.percentile(np.abs(vals), 98)) or 1e-6
        return (-m if lo is None else float(lo), m if hi is None else float(hi))
    return (float(np.percentile(vals, 2)) if lo is None else float(lo),
            float(np.percentile(vals, 98)) if hi is None else float(hi))


def frames_for_task(cfg, ym, fmt, outputs, stack, tr, specs, st):
    """All frames of one output stack for one transect."""
    import numpy as np
    src = _Source(fmt, Path(outputs), stack)
    try:
        if src.times is None:
            print(f"  [{ym} #{stack}] no {Z_NEW}_{stack}.nc (level depths): "
                  f"enable zCoordinates output; skipped.")
            return 0
        idx = np.unique(tr["nodes"])
        blocks = pc.node_blocks(idx)
        inv = np.searchsorted(idx, tr["nodes"])
        fdir = frames_dir(cfg) / tr["name"]
        fdir.mkdir(parents=True, exist_ok=True)
        steps = [i for i, t in enumerate(src.times)
                 if _in_window(st, t) and _on_cadence(t, st["every_hours"])]
        if not steps:
            return 0
        sections = {vs["var_name"]: [] for vs in specs}
        depths = []
        for t in steps:
            zc = _column_values(src, Z_NEW, Z_NEW, t, idx, blocks)
            if zc is None:
                print(f"  [{ym} #{stack}] no level depths in the output; skipped.")
                return 0
            zv = _valid(zc)
            dep = -_interp(zc, zv, inv, tr["w"])
            dep[tr["off"]] = np.nan
            depths.append(dep)
            cache = {}

            def get(name, prefix=None):
                if name not in cache:
                    cache[name] = _column_values(src, name, prefix or name, t, idx, blocks)
                return cache[name]

            for vs in specs:
                name = vs["var_name"]
                if name in DERIVED:
                    u, v = get("horizontalVelX"), get("horizontalVelY")
                    if u is None or v is None:
                        sections[name].append(None)
                        continue
                    tx, ty = tr["tx"][:, None], tr["ty"][:, None]
                    uu = _interp(u, _valid(u) & zv, inv, tr["w"])
                    vv = _interp(v, _valid(v) & zv, inv, tr["w"])
                    val = uu * tx + vv * ty if name == "alongTransectVelocity" else -uu * ty + vv * tx
                else:
                    a = get(name, vs["file_prefix"])
                    if a is None:
                        sections[name].append(None)
                        continue
                    if a.shape[1] != zc.shape[1]:          # 2D variable: surface only
                        a = np.repeat(a[:, :1], zc.shape[1], axis=1)
                    val = _interp(a, _valid(a) & zv, inv, tr["w"])
                val[tr["off"]] = np.nan
                sections[name].append(val)
        n = 0
        for vs in specs:
            name = vs["var_name"]
            arrs = [a for a in sections[name] if a is not None]
            if not arrs:
                print(f"  [{ym} #{stack}] {tr['name']}: '{name}' not in the output, skipped.")
                continue
            _write_mean_part(fdir, name, ym, stack, [src.times[t] for t in steps], depths,
                             sections[name])
            vlim = _limits(vs, arrs)
            for t, dep, val in zip(steps, depths, sections[name]):
                if val is None:
                    continue
                tt = src.times[t]
                ts = np.datetime_as_string(tt, unit="h").replace(":", "").replace("-", "")
                render_section(tr, dep, val, vs,
                               f"{vs['label']} — {tr['name']} — "
                               f"{np.datetime_as_string(tt, unit='h')}",
                               fdir / f"{name}__{ts}.jpg", st, vlim)
                n += 1
            gc.collect()
        return n
    finally:
        src.close()


def _write_mean_part(fdir, name, ym, stack, times, depths, values):
    """Partial sums of one output file for the time-mean section: per
    (point, level) the sum of the values, of the level depths, and the count
    of frames with a value (levels move with the free surface: the mean is
    drawn at each level's mean depth)."""
    import numpy as np
    s = z = n = None
    used = []
    for tt, dep, val in zip(times, depths, values):
        if val is None:
            continue
        if s is None:
            s, z, n = np.zeros(val.shape), np.zeros(val.shape), np.zeros(val.shape, dtype=np.int32)
        ok = np.isfinite(val) & np.isfinite(dep)
        s[ok] += val[ok]
        z[ok] += dep[ok]
        n[ok] += 1
        used.append(tt)
    if s is None:
        return
    np.savez(fdir / f"_mean_{name}__{ym}_{int(stack):05d}.npz", s=s, z=z, n=n,
             frames=len(used), t0=str(np.min(used))[:13], t1=str(np.max(used))[:13])


def mean_section(fdir, name, min_share=0.5):
    """(mean depth, mean value, frames, first, last) over every output file's
    partial sums, or None. A (point, level) needs a value in at least
    min_share of the frames (drying levels near the surface are left out)."""
    import numpy as np
    parts = sorted(Path(fdir).glob(f"_mean_{name}__*.npz"))
    if not parts:
        return None
    s = z = n = None
    frames, t0, t1 = 0, [], []
    for f in parts:
        with np.load(f) as p:
            if s is None:
                s, z, n = np.zeros(p["s"].shape), np.zeros(p["s"].shape), np.zeros(p["s"].shape)
            if p["s"].shape != s.shape:
                continue
            s += p["s"]
            z += p["z"]
            n += p["n"]
            frames += int(p["frames"])
            t0.append(str(p["t0"]))
            t1.append(str(p["t1"]))
    keep = n >= max(1, min_share * frames)
    with np.errstate(invalid="ignore", divide="ignore"):
        val = np.where(keep, s / n, np.nan)
        dep = np.where(keep, z / n, np.nan)
    return dep, val, frames, min(t0), max(t1)


# =============================================================================
# Stage 1: MPI
# =============================================================================

def task_list(cfg) -> list:
    """(ym, fmt, outputs, stack) for every output stack in the run."""
    pid = cfg["project_id"]
    mdir = model_dir(cfg)
    out = []
    for ym in list_months(cfg):
        outputs = mdir / f"R{pid}" / f"R{pid}_{ym}" / "outputs"
        if not outputs.is_dir():
            continue
        fmt = pc.detect_output_format(outputs)
        if fmt == "new":
            stacks = pc.list_output_stacks(outputs, Z_NEW)
        elif fmt == "old":
            stacks = pc.list_oldio_stacks(outputs)
        else:
            continue
        out += [(ym, fmt, str(outputs), pc.stack_number(s)) for s in stacks]
    return out


def mpi_frames(cfg):
    from mpi4py import MPI
    comm = MPI.COMM_WORLD
    rank, size = comm.Get_rank(), comm.Get_size()
    st = settings(cfg)
    specs = var_specs(cfg)
    files = task_list(cfg) if rank == 0 else None
    files = comm.bcast(files, root=0)
    mf = pc.mesh_file(cfg)
    if not files or mf is None or not specs:
        if rank == 0:
            print("  plot_transects: no output files, mesh or transects_vars; nothing to do.")
        comm.Barrier()
        return
    x, y, _ = _mesh_xy(mf)
    trs = geometry(cfg, x, y)
    del x, y
    tasks = [(f, k) for f in files for k in range(len(trs))]
    if rank == 0:
        print(f"  [rank 0] {len(files)} output file(s) x {len(trs)} transect(s) "
              f"({', '.join(t['name'] for t in trs)}) = {len(tasks)} task(s) "
              f"on {size} rank(s); variables: {', '.join(v['var_name'] for v in specs)}")
        sys.stdout.flush()
    for (ym, fmt, outputs, stack), k in tasks[rank::size]:
        n = frames_for_task(cfg, ym, fmt, outputs, stack, trs[k], specs, st)
        print(f"  [{ym} #{stack}] {trs[k]['name']}: {n} frame(s)")
        sys.stdout.flush()
    comm.Barrier()
    if rank == 0:
        (out_dir(cfg) / ".frames_done").touch()
        print("  plot_transects MPI frames complete.")


def serial_frames(cfg):
    """Stage 1 without MPI (tests, small runs)."""
    st = settings(cfg)
    specs = var_specs(cfg)
    x, y, _ = _mesh_xy(pc.mesh_file(cfg))
    trs = geometry(cfg, x, y)
    for ym, fmt, outputs, stack in task_list(cfg):
        for tr in trs:
            n = frames_for_task(cfg, ym, fmt, outputs, stack, tr, specs, st)
            print(f"  [{ym} #{stack}] {tr['name']}: {n} frame(s)")
    (out_dir(cfg) / ".frames_done").touch()


# =============================================================================
# Stage 2: GIFs and location maps
# =============================================================================

def location_map(cfg, tr, out_path, st):
    import numpy as np
    from coho.core.plot_style import make_frame_tripcolor, read_mesh_boundaries
    mf = pc.mesh_file(cfg)
    x, y, depth, triang, _ = pc.load_mesh(mf)
    boundaries = None
    for hp in (model_dir(cfg) / "fix" / "hgrid.ll", model_dir(cfg) / "fix" / "hgrid.gr3"):
        if hp.exists():
            try:
                boundaries = read_mesh_boundaries(hp)
            except Exception:
                pass
            break
    p = st["map_pad_deg"]
    ext = [float(tr["lon"].min()) - p, float(tr["lon"].max()) + p,
           float(tr["lat"].min()) - p / 2, float(tr["lat"].max()) + p / 2]
    d = np.where(depth > 0, depth, np.nan)
    inbox = (x >= ext[0]) & (x <= ext[1]) & (y >= ext[2]) & (y <= ext[3])
    vmax = float(np.nanpercentile(d[inbox], 98)) if np.isfinite(d[inbox]).any() else None

    def overlay(ax):
        ax.plot(tr["lon"], tr["lat"], "-", color="magenta", lw=2, zorder=6)
        ax.plot(tr["lon"][0], tr["lat"][0], "o", color="magenta", ms=6, zorder=7)
        ax.text(tr["lon"][0], tr["lat"][0], " A", fontweight="bold", zorder=7)
        ax.text(tr["lon"][-1], tr["lat"][-1], " B", fontweight="bold", zorder=7)

    make_frame_tripcolor(triang, d, title=f"Transect {tr['name']} "
                         f"({tr['dist'][-1]:.0f} km, {tr['lon'].size} points)",
                         out_path=Path(out_path), cbar_label="Depth (m)", cmap="Blues",
                         vmin=0, vmax=vmax, dpi=st["dpi"], boundaries=boundaries,
                         depth=depth, isobaths=[float(v) for v in cfg.get("isobaths", [200, 2000]) or []],
                         extent=ext, overlay=overlay)


def assemble(cfg):
    st = settings(cfg)
    odir = out_dir(cfg)
    odir.mkdir(parents=True, exist_ok=True)
    keep = bool(cfg.get("keep_frames", True))
    mf = pc.mesh_file(cfg)
    x, y, _ = _mesh_xy(mf)
    trs = geometry(cfg, x, y)
    made = 0
    for tr in trs:
        try:
            location_map(cfg, tr, odir / f"map_{tr['name']}.jpg", st)
        except Exception as exc:
            print(f"  {tr['name']}: location map failed: {exc}")
        for vs in var_specs(cfg):
            frames = sorted((frames_dir(cfg) / tr["name"]).glob(f"{vs['var_name']}__*.jpg"))
            if not frames:
                print(f"  {tr['name']} {vs['var_name']}: no frames, no GIF.")
                continue
            pc.assemble_gif(frames, odir / f"{tr['name']}_{vs['var_name']}.gif",
                            fps=st["fps"], keep_frames=keep)
            made += 1
        for vs in var_specs(cfg):
            m = mean_section(frames_dir(cfg) / tr["name"], vs["var_name"])
            if m is None:
                print(f"  {tr['name']} {vs['var_name']}: no mean partial sums (frames made "
                      f"before the time mean existed: redo the frames), no mean section.")
                continue
            dep, val, nfr, t0, t1 = m
            render_section(tr, dep, val, vs,
                           f"{vs['label']} — {tr['name']} — mean of {nfr} frames, "
                           f"{t0[:10]} to {t1[:10]}",
                           odir / f"{tr['name']}_{vs['var_name']}_mean.jpg", st,
                           _limits(vs, [val]))
    (odir / "transects.done").touch()
    print(f"  plot_transects complete: {made} GIF(s) in {odir}")


def main():
    ap = argparse.ArgumentParser(description="SCHISM vertical sections along transects")
    sub = ap.add_subparsers(dest="stage", required=True)
    sub.add_parser("mpi-frames")
    sub.add_parser("frames")
    sub.add_parser("assemble")
    ap.add_argument("--config", required=True)
    a = ap.parse_args()
    cfg = load_config(Path(a.config))
    {"mpi-frames": mpi_frames, "frames": serial_frames, "assemble": assemble}[a.stage](cfg)


if __name__ == "__main__":
    main()
