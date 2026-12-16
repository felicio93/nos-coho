#!/usr/bin/env python
"""Give a variant project its own HYCOM-derived inputs.

A same-model variant (utils/make_variant.py) links raw/ and every group input
of its base. To rebuild the variant with other HYCOM data (e.g. the detided
ESPC-D-V02 daily means, hycom_espc_source: daily_mean) without touching the
base, run this right after make_variant:

    python utils/renew_hycom_inputs.py --root $R --new 20
        raw/ becomes a real folder: raw/hycom/ is new and empty (download_hycom
        fills it), every other raw entry (era5, glofas, hycom/ice, ...) links
        to the base's. In every I20_<group>/ the HYCOM-derived links are
        removed (stacks SSH/UV/TS_*.nc, hotstart.nc, *.th.nc of the open
        boundary, TEM/SAL_nu.nc, the .in files and work_gen_* folders of the
        HYCOM tools, and their .done sentinels), so that --phase preprocess
        makes them again from raw/hycom (aggregate_hycom, gen_hotstart,
        gen_3Dth, gen_nudge; gen_ice_hotstart for MICE).

    python utils/renew_hycom_inputs.py --root $R --new 21 --from 20
        Same, but instead of regenerating, the variant takes the new inputs
        of project 20 (which must have finished its HYCOM steps): raw/hycom
        links to M20's, the HYCOM-derived group files link to I20's, and the
        first group's hotstart.nc is a real copy (prewet_sources and
        gen_ice_hotstart edit it in place: with M20's prewet sentinel copied
        along, prewet is not applied twice; gen_ice_hotstart.done is not
        taken, so an ice model adds its ice fields to its own copy).

Links are only ever removed or replaced, never written through, so the base
project and project 20 are not changed. Run it before any coho step of the
new project. `--dry-run` lists what would change.
"""
import argparse
import os
import shutil
import sys
from pathlib import Path

# HYCOM-derived files in I<id>_<group>/ (glob patterns) and folders
HYCOM_FILES = [
    "SSH_*.nc", "UV_*.nc", "TS_*.nc",
    "hotstart.nc", "elev2D.th.nc", "uv3D.th.nc", "TEM_3D.th.nc",
    "SAL_3D.th.nc", "TEM_nu.nc", "SAL_nu.nc",
    "gen_3Dth_from_nc.in", "gen_nudge_from_nc.in",
    "gen_hotstart.done", "gen_3Dth.done", "gen_nudge.done",
    "prewet_sources.done", "hotstart_eta2_original.npy",
    "gen_ice_hotstart.done",
]
HYCOM_DIRS = ["work_gen_hotstart", "work_gen_3Dth", "work_gen_nudge"]
# never taken from --from: each project makes its own
OWN_ONLY = {"gen_ice_hotstart.done"}
# real copies from --from (edited in place by later steps)
COPY = {"hotstart.nc", "prewet_sources.done", "hotstart_eta2_original.npy"}


def mdir(root: Path, pid: str) -> Path:
    return root / f"M{pid}"


def groups(root: Path, pid: str) -> list:
    return sorted(p for p in (mdir(root, pid) / f"I{pid}").glob(f"I{pid}_*")
                  if p.is_dir())


def act(dry: bool, msg: str, fn=None):
    print(("  [dry] " if dry else "  ") + msg)
    if not dry and fn:
        fn()


def renew_raw(root: Path, new: str, src: str, dry: bool):
    raw = mdir(root, new) / "raw"
    if not raw.is_symlink():
        if (raw / "hycom").is_symlink() or (raw / "hycom" / "ESPC_SOURCE").exists():
            print(f"  raw/ already renewed ({raw}), kept")
            return
        sys.exit(f"ERROR: {raw} is not the link make_variant makes; "
                 f"refusing to change it")
    base_raw = raw.resolve()
    print(f"  raw/ linked to {base_raw}: making it a real folder")
    if dry:
        return
    raw.unlink()
    raw.mkdir()
    for e in sorted(base_raw.iterdir()):
        if e.name == "hycom":
            continue
        os.symlink(e, raw / e.name)
    hy = raw / "hycom"
    hy.mkdir()
    base_hy = base_raw / "hycom"
    if (base_hy / "ice").exists():                 # HYCOM ice (MICE initial)
        os.symlink(base_hy / "ice", hy / "ice")
    if src:
        src_hy = (mdir(root, src) / "raw" / "hycom").resolve()
        for e in sorted(src_hy.iterdir()):
            if e.name in ("tmp", "ice"):
                continue
            os.symlink(e, hy / e.name)
        print(f"  raw/hycom: links to {src_hy} (+ ice from the base)")
    else:
        print(f"  raw/hycom: new and empty (download_hycom fills it); "
              f"other raw entries link to {base_raw}")


def renew_group(gdir: Path, src_gdir: Path, dry: bool) -> int:
    n = 0
    for pat in HYCOM_FILES:
        for f in sorted(gdir.glob(pat)):
            if f.is_symlink() or f.is_file():
                act(dry, f"remove {f.relative_to(gdir.parent.parent)}", f.unlink)
                n += 1
    for d in HYCOM_DIRS:
        p = gdir / d
        if p.exists() or p.is_symlink():
            act(dry, f"remove {p.relative_to(gdir.parent.parent)}/",
                (lambda q=p: q.unlink() if q.is_symlink() else shutil.rmtree(q)))
            n += 1
    if src_gdir is None:
        return n
    for pat in HYCOM_FILES:
        for s in sorted(src_gdir.glob(pat)):
            if s.name in OWN_ONLY or s.is_dir():
                continue
            dst = gdir / s.name
            real = s.resolve()
            if s.name in COPY:
                act(dry, f"copy {dst.name} <- {real}",
                    lambda a=real, b=dst: shutil.copy2(a, b))
            else:
                act(dry, f"link {dst.name} -> {real}",
                    lambda a=real, b=dst: os.symlink(a, b))
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", required=True, help="folder holding the M<id>")
    ap.add_argument("--new", required=True, help="the variant's project id")
    ap.add_argument("--from", dest="src",
                    help="take the renewed HYCOM inputs of this project "
                         "(it must have finished gen_hotstart, gen_3Dth and "
                         "gen_nudge for every group)")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    root, new = Path(a.root), str(a.new)
    if not mdir(root, new).is_dir():
        sys.exit(f"ERROR: {mdir(root, new)} not found (make_variant first)")
    gs = groups(root, new)
    if not gs:
        sys.exit(f"ERROR: no I{new}_* group folders (make_variant first)")
    if a.src:
        src = str(a.src)
        missing = []
        for g in gs:
            sg = mdir(root, src) / f"I{src}" / g.name.replace(f"I{new}_", f"I{src}_")
            need = ["gen_3Dth.done", "gen_nudge.done"] + (
                ["gen_hotstart.done"] if g == gs[0] else [])
            missing += [str(sg / n) for n in need if not (sg / n).exists()]
        if missing:
            sys.exit("ERROR: project %s has not finished its HYCOM steps:\n  %s"
                     % (src, "\n  ".join(missing[:8])))
    print(f"=== M{new}: renew HYCOM inputs"
          + (f" from M{a.src}" if a.src else " (regenerate)"))
    renew_raw(root, new, a.src, a.dry_run)
    total = 0
    for g in gs:
        sg = None
        if a.src:
            sg = (mdir(root, a.src) / f"I{a.src}"
                  / g.name.replace(f"I{new}_", f"I{a.src}_"))
        total += renew_group(g, sg, a.dry_run)
    print(f"=== done: {total} HYCOM-derived entries removed in {len(gs)} "
          f"group(s)" + (" and replaced from M" + a.src if a.src else
                         "; run --phase all (download_hycom + preprocess "
                         "regenerate them)"))


if __name__ == "__main__":
    main()
