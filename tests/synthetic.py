"""
Synthetic projects for the tests: a small regular triangular mesh, SCHISM
output in new I/O (out2d_*, <var>_*.nc) or old I/O (schout_*.nc, UFS),
station files and observations, written to a temporary project directory
(M<id>/R<id>/R<id>_<group>/outputs, fix/, obs/).
"""

from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


class Mesh:
    """Regular lon/lat mesh split into triangles (0-based)."""

    def __init__(self, lon0=175.0, lon1=210.0, lat0=50.0, lat1=66.0, dlon=0.5, dlat=0.5,
                 depth=None):
        lon = np.arange(lon0, lon1 + 1e-9, dlon)
        lat = np.arange(lat0, lat1 + 1e-9, dlat)
        X, Y = np.meshgrid(lon, lat)
        self.x, self.y = X.ravel(), Y.ravel()
        nx = lon.size
        tris = []
        for j in range(lat.size - 1):
            for i in range(nx - 1):
                a = j * nx + i
                tris += [[a, a + 1, a + nx + 1], [a, a + nx + 1, a + nx]]
        self.tris = np.array(tris)
        self.depth = depth(self.x, self.y) if callable(depth) else \
            np.full(self.x.size, 100.0 if depth is None else depth)

    def vars(self):
        n = ("nSCHISM_hgrid_node",)
        return {"SCHISM_hgrid_node_x": (n, self.x), "SCHISM_hgrid_node_y": (n, self.y),
                "SCHISM_hgrid_face_nodes": (("nSCHISM_hgrid_face", "nMaxSCHISM_hgrid_face_nodes"),
                                            self.tris + 1),
                "depth": (n, self.depth)}


def cfg(root, pid="99", start="2025-06-01", end="2025-07-31", **kw):
    c = {"project_dir": str(root), "project_id": pid, "start_date": start, "end_date": end,
         "grouping": "monthly", "lon_min": 170, "lon_max": 215, "lat_min": 48, "lat_max": 68,
         "lon_reference": "360", "isobaths": [200, 2000], "keep_frames": True}
    c.update(kw)
    return c


def outputs_dir(c, group) -> Path:
    pid = c["project_id"]
    d = Path(c["project_dir"]) / f"M{pid}" / f"R{pid}" / f"R{pid}_{group}" / "outputs"
    d.mkdir(parents=True, exist_ok=True)
    return d


def day_times(day, step_hours=6):
    return np.datetime64(day) + np.arange(0, 24, step_hours).astype("timedelta64[h]")


def write_stack(out, n, fmt, mesh, times, fields2d=None, fields3d=None):
    """One output stack. fields2d / fields3d: {new I/O name: array (nt, n) /
    (nt, n, nlev)}; old I/O names are taken from the plot_common table, vector
    components (horizontalVelX/Y) become hvel."""
    import xarray as xr
    from coho.evaluation import plot_common as pc
    fields2d, fields3d = fields2d or {}, fields3d or {}
    d2 = ("time", "nSCHISM_hgrid_node")
    d3 = d2 + ("nSCHISM_vgrid_layers",)
    if fmt == "old":
        data = dict(mesh.vars())
        for k, v in fields2d.items():
            data[pc.NEW_TO_OLD_IO_VAR.get(k, {"dryFlagNode": "wetdry_node"}.get(k, k))] = (d2, v)
        vel = [fields3d.pop(k, None) for k in ("horizontalVelX", "horizontalVelY")]
        for k, v in fields3d.items():
            data[{"zCoordinates": "zcor"}.get(k, pc.NEW_TO_OLD_IO_VAR.get(k, k))] = (d3, v)
        if vel[0] is not None:
            data["hvel"] = (d3 + ("two",), np.stack(vel, axis=-1))
        xr.Dataset(data, coords={"time": times}).to_netcdf(out / f"schout_{n}.nc")
        return
    xr.Dataset({**mesh.vars(), **{k: (d2, v) for k, v in fields2d.items()}},
               coords={"time": times}).to_netcdf(out / f"out2d_{n}.nc")
    for k, v in fields3d.items():
        xr.Dataset({k: (d3, v)}, coords={"time": times}).to_netcdf(out / f"{k}_{n}.nc")


def write_gr3(path, mesh, open_nodes=None, land_nodes=None):
    """hgrid.gr3 with one open and one land boundary (1-based in the file)."""
    lines = ["synthetic", f"{mesh.tris.shape[0]} {mesh.x.size}"]
    lines += [f"{i + 1} {mesh.x[i]:.6f} {mesh.y[i]:.6f} {mesh.depth[i]:.3f}" for i in range(mesh.x.size)]
    lines += [f"{k + 1} 3 {t[0] + 1} {t[1] + 1} {t[2] + 1}" for k, t in enumerate(mesh.tris)]
    ob = list(open_nodes or [])
    lb = list(land_nodes or [])
    lines += [f"{1 if ob else 0} = Number of open boundaries", f"{len(ob)} = Total open nodes"]
    if ob:
        lines += [f"{len(ob)} = Number of nodes for open boundary 1"] + [str(i + 1) for i in ob]
    lines += [f"{1 if lb else 0} = number of land boundaries", f"{len(lb)} = Total land nodes"]
    if lb:
        lines += [f"{len(lb)} 0 = Number of nodes for land boundary 1"] + [str(i + 1) for i in lb]
    Path(path).write_text("\n".join(lines) + "\n")
