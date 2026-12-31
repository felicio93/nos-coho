"""
models/schism_mice/preprocess/gen_ice_mask.py
=============================================
Setup step gen_ice_mask: fix/ice_mask.gr3, the mesh nodes where sea ice may
exist (1) or not (0), for the ice models (schism_mice, schism_wwm_mice: read
by the patched MICE; ufs_schism_cice: used by gen_cice_grid for the CICE
land mask).

A node may carry ice only if it stays under water at low tide:

    depth > sum of the TPXO amplitudes of the tidal constituents + margin

depth is the hgrid depth below MSL (positive down) and the constituents are
those forced at the open boundaries (tidal_constituents). The sum of the
amplitudes bounds the lowest astronomical tide, so the mask removes land
above MSL and intertidal flats everywhere (about 5 m and more in Cook Inlet,
about 1 m in Norton Sound) and keeps the shallow shelves where the tide is
small.

Why: a mesh that is not clipped to a minimum depth includes land and
intertidal nodes. SCHISM keeps them wet or dry, but their surface salinity
is the initial estuary value (0 psu) or a stale one and their temperature
follows the ground; ice made from them is fresh, which the mushy
thermodynamics cannot represent (Icepack aborts with zTin > Tmax or an
energy conservation error). See docs/user_guide.md, "Ice mask".

Settings (modelsetup.yaml, ice_mask:):
  margin_m      0.5    added to the tidal amplitude sum (m)
  min_depth_m   0.0    nodes shallower than this never carry ice (m)
  constituents  null   default: the model's tidal_constituents

Outputs: fix/ice_mask.gr3 (1/0 per node), fix/ice_mask_tide.gr3 (the
amplitude sum, m, for plots) and fix/ice_mask.jpg. Made once; move the files
aside to remake them.
"""

from pathlib import Path

from coho.core.config import model_dir

DEFAULTS = {"margin_m": 0.5, "min_depth_m": 0.0, "constituents": None}
MASK_FILE = "ice_mask.gr3"
TIDE_FILE = "ice_mask_tide.gr3"
PLOT_FILE = "ice_mask.jpg"


def settings(cfg: dict) -> dict:
    s = dict(DEFAULTS)
    s.update(cfg.get("ice_mask") or {})
    return s


def constituents(cfg: dict, s: dict) -> list:
    from coho.models.schism.preprocess.gen_bctides import (
        resolve_constituents,
    )
    if s.get("constituents"):
        return list(s["constituents"])
    return resolve_constituents(cfg)


def tidal_amplitude_sum(lon, lat, names, h_file=None):
    """Sum of the TPXO9 elevation amplitudes (m) of `names` at the points
    (lon, lat), bilinear on the TPXO grid; TPXO land cells take the value of
    the nearest TPXO ocean cell first, so coastal nodes get the coastal
    amplitude."""
    import numpy as np
    from scipy.interpolate import RegularGridInterpolator
    from scipy.ndimage import distance_transform_edt
    from coho.tidal.tpxo import TPXO

    tp = TPXO(h_file=h_file)
    h = tp.h
    known = [c.lower() for c in tp.constituents]
    bad = [c for c in names if c.lower() not in known]
    if bad:
        raise ValueError(f"constituents not in TPXO: {bad}")

    x = np.asarray(h["lon_z"][:, 0], dtype="f8")        # 0..360
    y = np.asarray(h["lat_z"][0, :], dtype="f8")
    lo = np.asarray(lon, dtype="f8") % 360.0
    la = np.asarray(lat, dtype="f8")
    dx, dy = float(np.mean(np.diff(x))), float(np.mean(np.diff(y)))
    i0 = max(int(np.searchsorted(x, lo.min() - 3 * dx)) - 1, 0)
    i1 = min(int(np.searchsorted(x, lo.max() + 3 * dx)) + 1, x.size)
    j0 = max(int(np.searchsorted(y, la.min() - 3 * dy)) - 1, 0)
    j1 = min(int(np.searchsorted(y, la.max() + 3 * dy)) + 1, y.size)

    total = np.zeros((i1 - i0, j1 - j0))
    ocean = np.zeros_like(total, dtype=bool)
    for c in names:
        a = np.ma.filled(h["ha"][known.index(c.lower()), i0:i1, j0:j1],
                         0.0).astype("f8")
        total += a
        ocean |= a != 0.0
    if not ocean.any():
        raise ValueError("no TPXO ocean cell over the mesh")
    idx = distance_transform_edt(~ocean, return_distances=False,
                                 return_indices=True)
    total = total[idx[0], idx[1]]
    f = RegularGridInterpolator((x[i0:i1], y[j0:j1]), total,
                                bounds_error=False, fill_value=None)
    return f(np.column_stack([lo, la]))


def compute_mask(depth, amp, s: dict):
    import numpy as np
    depth = np.asarray(depth, dtype="f8")
    limit = np.maximum(np.asarray(amp) + float(s["margin_m"]),
                       float(s["min_depth_m"]))
    return (depth > limit).astype("f8")


def plot_mask(path: Path, lon, lat, depth, amp, mask):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    lo = np.asarray(lon) % 360.0 if np.ptp(lon) > 180 else np.asarray(lon)
    fig, ax = plt.subplots(2, 1, figsize=(10, 12), constrained_layout=True)
    sc = ax[0].scatter(lo, lat, c=amp, s=0.2, cmap="viridis",
                       rasterized=True)
    fig.colorbar(sc, ax=ax[0], label="sum of TPXO amplitudes (m)")
    ax[0].set_title("Tidal amplitude sum")
    off = mask < 0.5
    ax[1].scatter(lo[~off], np.asarray(lat)[~off], s=0.2, c="#9ecae1",
                  rasterized=True, label="ice allowed")
    ax[1].scatter(lo[off], np.asarray(lat)[off], s=0.4, c="#d6604d",
                  rasterized=True, label="no ice (land / intertidal)")
    ax[1].set_title(f"ice_mask: {int(off.sum())} of {mask.size} nodes "
                    f"without ice ({100 * off.mean():.1f}%)")
    ax[1].legend(markerscale=20, loc="lower left")
    for a in ax:
        a.set_xlabel("lon")
        a.set_ylabel("lat")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def run_gen_ice_mask(cfg: dict, h_file=None) -> bool:
    import numpy as np
    from coho.core.vgrid import read_hgrid, write_node_gr3

    fix = model_dir(cfg) / "fix"
    out = fix / MASK_FILE
    if out.exists():
        print(f"  gen_ice_mask: {out} exists; kept (move it aside to "
              f"remake it).")
        return True
    src = fix / "hgrid.ll"
    if not src.exists():
        print(f"ERROR: {src} not found.")
        return False
    s = settings(cfg)
    names = constituents(cfg, s)
    print(f"--- gen_ice_mask: {src} -> {out} ---")
    print(f"  settings: margin_m {s['margin_m']}, min_depth_m "
          f"{s['min_depth_m']}, constituents {names}")
    lon, lat, dep, i34, conn = read_hgrid(src)
    amp = tidal_amplitude_sum(lon, lat, names, h_file=h_file)
    mask = compute_mask(dep, amp, s)
    off = mask < 0.5
    print(f"  tidal amplitude sum: {amp.min():.2f} .. {amp.max():.2f} m")
    print(f"  nodes without ice: {int(off.sum())} of {mask.size} "
          f"({100 * off.mean():.1f}%); of them above MSL: "
          f"{int((off & (dep <= 0)).sum())}")
    tmp = out.with_name(out.name + ".tmp")
    write_node_gr3(tmp, f"ice_mask: 1 = ice allowed (depth > tide amplitude "
                   f"sum + {s['margin_m']} m), 0 = no ice",
                   lon, lat, mask, i34, conn)
    write_node_gr3(fix / TIDE_FILE, "sum of TPXO elevation amplitudes (m): "
                   + " ".join(names), lon, lat, amp, i34, conn)
    try:
        plot_mask(fix / PLOT_FILE, lon, lat, dep, amp, mask)
    except Exception as exc:                          # plot is optional
        print(f"  WARNING: {PLOT_FILE} not made ({exc})")
    tmp.replace(out)
    print(f"  Written: {out}, {fix / TIDE_FILE}, {fix / PLOT_FILE}")
    return True


def read_ice_mask(cfg: dict):
    """The node mask of fix/ice_mask.gr3 (np,), or None if there is none."""
    import numpy as np
    p = model_dir(cfg) / "fix" / MASK_FILE
    if not p.exists():
        return None
    with open(p) as f:
        f.readline()
        _ne, np_ = (int(v) for v in f.readline().split()[:2])
        vals = np.loadtxt(f, max_rows=np_, usecols=(3,))
    return vals
