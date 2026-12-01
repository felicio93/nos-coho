"""
models/schism/run/prewet_sources.py
===================================
Start the river source elements wet (first group only).

Why: SCHISM adds a source's volume to its element even when the element is
dry, but a dry element has no outflow, and at the end of every step the
water level at a dry node is capped at the ground (misc_subs.F90 levels1,
"Limit elevation at dry nodes": eta2 = min(eta2, -dp)). An element becomes
wet only when the depth exceeds h0 at all its nodes. A river placed on a dry
element (land above the initial water level, e.g. a floodplain or a coast
clipped at MSL) therefore first fills its nodes up to the ground and then
loses every step whose inflow raises the depth by less than h0 (a river of
tens of m3/s on a 750 m element). Once an element is wet, the water spreads
downhill through the normal wetting algorithm, which sets a newly wet node
just above its ground.

What: in the first group's HYCOM hotstart (made by gen_hotstart), the water
level at every node of every source element (source.nc) is raised to at
least prewet_sources metres above that node's ground (project.yaml,
default 0.05; 0 switches it off). Deeper nodes are left alone, so meshes
clipped below MSL are unchanged. Applied once per hotstart: the original
eta2 is saved to hotstart_eta2_original.npy and prewet_sources.done records
the edited file's size and time; a hotstart made again by gen_hotstart is
treated again, a different prewet_sources value is applied from the saved
original. Chained hotstarts (later groups) and user hotstarts are never
touched.

Check after a run (how often each source element was dry):
    python -m workflow.models.schism.run.prewet_sources --config <cfg>
"""

import argparse
import sys
from pathlib import Path

import numpy as np

DEFAULT_PREWET = 0.05
SENTINEL = "prewet_sources.done"
BACKUP = "hotstart_eta2_original.npy"


def _setting(cfg: dict) -> float:
    v = cfg.get("prewet_sources", DEFAULT_PREWET)
    try:
        v = float(v)
    except (TypeError, ValueError):
        sys.exit(f"ERROR: prewet_sources must be a number of metres, got {v!r}")
    if v < 0:
        sys.exit(f"ERROR: prewet_sources must be >= 0, got {v}")
    return v


def _source_nodes(hgrid: Path, source_nc: Path):
    """(dp, element node table (ne, 3/4) 0-based or -1, source elements
    0-based, unique source nodes 0-based)."""
    import netCDF4
    from workflow.core.vgrid import read_hgrid
    _, _, dp, i34, conn = read_hgrid(hgrid)
    el = conn - 1                               # -1 marks the 4th of a triangle
    with netCDF4.Dataset(str(source_nc)) as nc:
        se = np.asarray(nc["source_elem"][:], dtype=np.int64) - 1
    nodes = el[se]
    nodes = np.unique(nodes[nodes >= 0])
    return dp, el, se, nodes


def _stamp(p: Path) -> str:
    st = p.stat()
    return f"{st.st_size} {int(st.st_mtime)}"


def apply_prewet(cfg: dict, mdir: Path, idir: Path, group_id: str) -> bool:
    """Prewet the source elements in idir/hotstart.nc (first group). Returns
    False only on an error that should stop setup_run."""
    from workflow.models.schism.run.setup_run import _read_nml_int
    value = _setting(cfg)
    hot, src = idir / "hotstart.nc", idir / "source.nc"
    if value == 0:
        return True
    pn = idir / "param.nml"
    if not pn.exists() or not _read_nml_int(pn, "if_source"):
        return True                             # no river sources
    if not src.exists() or not hot.exists():
        return True                             # reported by the caller
    if not (idir / "gen_hotstart.done").exists():
        print(f"  prewet_sources {group_id}: hotstart not made by "
              f"gen_hotstart; left as it is.")
        return True

    sentinel, backup = idir / SENTINEL, idir / BACKUP
    hot_real = hot.resolve()
    restore = False
    if sentinel.exists():
        old = sentinel.read_text().split()
        if len(old) >= 3 and " ".join(old[:2]) == _stamp(hot_real):
            if float(old[2]) == value:
                print(f"  prewet_sources {group_id}: already applied "
                      f"({value:g} m).")
                return True
            restore = backup.exists()           # new value: start from original

    import netCDF4
    hgrid = mdir / "fix" / "hgrid.gr3"
    dp, el, se, nodes = _source_nodes(hgrid, src)
    with netCDF4.Dataset(str(hot_real), "r+") as nc:
        if "eta2" not in nc.variables:
            print(f"  ERROR {group_id}: {hot} has no eta2.")
            return False
        eta = np.asarray(nc["eta2"][:], dtype="f8")
        if eta.size != dp.size:
            print(f"  ERROR {group_id}: hotstart eta2 has {eta.size} nodes, "
                  f"hgrid.gr3 {dp.size}: wrong hotstart for this mesh.")
            return False
        if restore:
            eta = np.load(backup)
        else:
            np.save(backup, eta)
        new = eta.copy()
        new[nodes] = np.maximum(eta[nodes], -dp[nodes] + value)
        nc["eta2"][:] = new
    sentinel.write_text(f"{_stamp(hot_real)} {value}\n")

    h0 = 0.01
    elem_nodes = el[se]
    valid = elem_nodes >= 0
    depth = np.where(valid, eta[np.maximum(elem_nodes, 0)]
                     + dp[np.maximum(elem_nodes, 0)], np.inf)
    dry = int(np.sum(depth.min(axis=1) <= h0))
    raised = new - eta
    print(f"  prewet_sources {group_id}: {len(se)} source elements "
          f"({dry} dry at the start); {int(np.sum(raised > 0))} of "
          f"{nodes.size} nodes raised to {value:g} m above ground "
          f"(largest raise {raised.max():.2f} m); original eta2 in "
          f"{backup.name}")
    return True


# ---------------------------------------------------------------------------
# After-run check
# ---------------------------------------------------------------------------

def check_sources(cfg: dict, top: int = 20):
    """Fraction of output records in which each source element was dry
    (out2d_*.nc dryFlagElement), per group."""
    import netCDF4
    from workflow.core.config import list_groups, model_dir
    pid, mdir = cfg["project_id"], model_dir(cfg)
    for gid in list_groups(cfg):
        idir = mdir / f"I{pid}" / f"I{pid}_{gid}"
        out = mdir / f"R{pid}" / f"R{pid}_{gid}" / "outputs"
        stacks = sorted(out.glob("out2d_?.nc")) + sorted(out.glob("out2d_??.nc")) \
            + sorted(out.glob("out2d_???.nc"))
        if not (idir / "source.nc").exists() or not stacks:
            print(f"{gid}: no source.nc or no out2d stacks, skipped.")
            continue
        with netCDF4.Dataset(str(idir / "source.nc")) as nc:
            se = np.asarray(nc["source_elem"][:], dtype=np.int64) - 1
            q = np.asarray(nc["vsource"][:]).mean(axis=0)
        order = np.argsort(se)                  # netCDF index lists ascending
        dry, n = np.zeros(se.size), 0
        for f in stacks:
            with netCDF4.Dataset(str(f)) as nc:
                if "dryFlagElement" not in nc.variables:
                    print(f"{gid}: {f.name} has no dryFlagElement; "
                          f"check skipped.")
                    break
                d = np.asarray(nc["dryFlagElement"][:, se[order]])
            dry[order] += d.sum(axis=0)
            n += d.shape[0]
        if n == 0:
            continue
        frac = dry / n
        bad = frac > 0
        print(f"{gid}: {se.size} sources, {int(bad.sum())} dry at some "
              f"point; their mean flow {q[bad].sum():.1f} of "
              f"{q.sum():.1f} m3/s ({n} output records)")
        for i in np.argsort(-frac)[:top]:
            if frac[i] == 0:
                break
            print(f"   elem {se[i] + 1:8d}  dry {100 * frac[i]:5.1f} % of "
                  f"the time   mean flow {q[i]:8.2f} m3/s")


def main(argv=None):
    from workflow.core.config import load_config
    ap = argparse.ArgumentParser(description="How often each river source "
                                             "element was dry in a run")
    ap.add_argument("--config", required=True)
    ap.add_argument("--top", type=int, default=20)
    a = ap.parse_args(argv)
    check_sources(load_config(Path(a.config)), a.top)


if __name__ == "__main__":
    main()
