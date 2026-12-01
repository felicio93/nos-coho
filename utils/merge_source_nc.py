"""
utils/merge_source_nc.py
========================
Merge two or more SCHISM source.nc files (the layout of gen_source.py) into
one, e.g. the GloFAS rivers of gen_source plus a river from a USGS gauge:

    python utils/merge_source_nc.py \
        --out I35_20240701/source.nc  source_glofas.nc source_usgs.nc

A standalone tool, not a workflow step: run it by hand after gen_source and
before setup_run (gen_source leaves an existing source.nc alone).

All inputs must have the same number of records and the same time step
(time_step_vsource / time_step_msource). Sources are concatenated in input
order; a source element that appears in more than one input becomes one
source whose discharge is the sum (msource is the discharge-weighted mean of
the tracers, keeping -9999 = ambient when any input has it). The sink part is
the first input's. The output is written to a temporary file first, so an
input may be the output (the original is replaced only on success).
"""

import argparse
import sys
from pathlib import Path

import numpy as np


def _read(path: Path) -> dict:
    import netCDF4
    with netCDF4.Dataset(str(path)) as nc:
        d = {k: np.asarray(nc[k][:]) for k in nc.variables}
    for k in ("source_elem", "vsource", "msource", "time_step_vsource",
              "time_step_msource"):
        if k not in d:
            sys.exit(f"ERROR: {path} has no {k} (not a gen_source-style "
                     f"source.nc)")
    return d


def merge(paths, out: Path):
    data = [_read(Path(p)) for p in paths]
    nt = {d["vsource"].shape[0] for d in data}
    if len(nt) != 1:
        sys.exit("ERROR: the inputs have different numbers of records: "
                 + ", ".join(f"{p}: {d['vsource'].shape[0]}"
                             for p, d in zip(paths, data)))
    for k in ("time_step_vsource", "time_step_msource"):
        steps = {float(np.ravel(d[k])[0]) for d in data}
        if len(steps) != 1:
            sys.exit(f"ERROR: the inputs have different {k}: {sorted(steps)}")
    ntr = {d["msource"].shape[1] for d in data}
    if len(ntr) != 1:
        sys.exit(f"ERROR: the inputs have different tracer counts: {sorted(ntr)}")
    nt, ntr = nt.pop(), ntr.pop()

    elems, vs, ms, origin = [], [], [], []
    for p, d in zip(paths, data):
        for j, e in enumerate(np.ravel(d["source_elem"])):
            elems.append(int(e))
            vs.append(d["vsource"][:, j])
            ms.append(d["msource"][:, :, j])
            origin.append(Path(p).name)
    uniq = list(dict.fromkeys(elems))           # first-seen order
    V = np.zeros((nt, len(uniq)))
    M = np.zeros((nt, ntr, len(uniq)))
    merged = []
    for k, e in enumerate(uniq):
        idx = [i for i, x in enumerate(elems) if x == e]
        q = np.stack([vs[i] for i in idx])      # (n, nt)
        m = np.stack([ms[i] for i in idx])      # (n, nt, ntr)
        V[:, k] = q.sum(axis=0)
        w = np.where(q.sum(axis=0) > 0, q / np.maximum(q.sum(axis=0), 1e-30),
                     1.0 / len(idx))            # (n, nt)
        amb = (m <= -9998).any(axis=0)          # (nt, ntr)
        M[:, :, k] = np.where(amb, -9999.0,
                              (w[:, :, None] * m).sum(axis=0))
        if len(idx) > 1:
            merged.append((e, [origin[i] for i in idx]))

    first = data[0]
    import netCDF4
    dt = float(np.ravel(first["time_step_vsource"])[0])
    dtm = float(np.ravel(first["time_step_msource"])[0])
    sink_e = np.asarray(first.get("sink_elem", np.ones(1)), dtype=np.int64).ravel()
    vsink = np.asarray(first.get("vsink", np.zeros((nt, sink_e.size))))
    dts = float(np.ravel(first.get("time_step_vsink", [dt]))[0])
    out = Path(out)
    tmp = out.with_name(f".{out.name}.merge.tmp")
    with netCDF4.Dataset(str(tmp), "w", format="NETCDF4") as nc:
        nc.createDimension("nsources", len(uniq))
        nc.createDimension("nsinks", sink_e.size)
        nc.createDimension("time_vsource", nt)
        nc.createDimension("time_msource", nt)
        nc.createDimension("time_vsink", vsink.shape[0])
        nc.createDimension("ntracers", ntr)
        nc.createDimension("one", 1)
        nc.createVariable("source_elem", "i8", ("nsources",))[:] = uniq
        nc.createVariable("vsource", "f8", ("time_vsource", "nsources"))[:] = V
        nc.createVariable("msource", "f8",
                          ("time_msource", "ntracers", "nsources"))[:] = M
        nc.createVariable("sink_elem", "i8", ("nsinks",))[:] = sink_e
        nc.createVariable("vsink", "f8", ("time_vsink", "nsinks"))[:] = vsink
        nc.createVariable("time_step_vsource", "f8", ("one",))[:] = [dt]
        nc.createVariable("time_step_msource", "f8", ("one",))[:] = [dtm]
        nc.createVariable("time_step_vsink", "f8", ("one",))[:] = [dts]
    tmp.replace(out)

    print(f"wrote {out}: {len(uniq)} sources, {nt} records of {dt:g} s")
    for p, d in zip(paths, data):
        q = d["vsource"]
        print(f"  {Path(p).name}: {q.shape[1]} source(s), mean total "
              f"{q.sum(axis=1).mean():.2f} m3/s")
    print(f"  merged: mean total {V.sum(axis=1).mean():.2f} m3/s")
    for e, srcs in merged:
        print(f"  element {e} is in {', '.join(srcs)}: discharges added")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("inputs", nargs="+")
    a = ap.parse_args(argv)
    if len(a.inputs) < 2:
        sys.exit("give at least two source.nc files to merge")
    merge(a.inputs, a.out)


if __name__ == "__main__":
    main()
