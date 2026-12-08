#!/usr/bin/env python
"""Make a 3D project from a 3D template project and the mesh of another
project (e.g. M37 = M74's 3D setup on M36's Unalakleet mesh).

    python utils/make_3d_project.py --root /work2/.../STOFS_3D_AK \
        --template 74 --mesh-from 36 --new 37 \
        --start 2024-07-01 --end 2024-07-07 [--flags 5,5,4,4] \
        [--nodes 15 --tasks 1200] [--dt 60]

From the template (3D) project: config/*.yaml, bin/ (executables) with the
build/*.done markers (so the build phase rebuilds only the targets whose
recipe changed since, e.g. after a HYCOM utility patch), fix/param.nml,
fix/run_test, fix/run_comb.
From the mesh project: fix/hgrid.gr3, hgrid.ll, station.in, source CSVs and
config/domain.yaml.
Then:
  project.yaml   project_id, dates, one group (grouping ndays)
  schism.yaml    open_boundary_flags / tobc / sobc / open_boundaries for the
                 mesh's open boundaries (all get --flags); vobc dropped
  modelsetup     replicate_from = template, nudge_gr3 for this mesh
  steps.yaml     build_executables (out-of-date targets only); setup: gen_vgrid, gen_partition, gen_nudge_gr3,
                 replicate_fix, inspect_mesh; downloads; preprocessing; run;
                 plot_outputs. No observations/skill.
  param.nml      dt, verticalVelocity output on, nhot_write = run length
  run_test       nodes / tasks
Run the setup steps in the order printed at the end: gen_nudge_gr3 must
come before replicate_fix (replicate_fix would copy the template's nudging
zone, and gen_nudge_gr3 keeps existing files).
Refuses an existing M<new> that holds any file.
"""
import argparse
import re
import shutil
import subprocess
import sys
from datetime import date
from pathlib import Path


def fail(msg):
    print(f"ERROR: {msg}")
    sys.exit(1)


def sub_line(text, key, value, path, count=1):
    """Replace the value of a 'key: value' YAML line (comment kept)."""
    pat = re.compile(r"^(\s*" + re.escape(key) + r":\s*)([^#\n]*?)(\s*(#.*)?)$",
                     re.M)
    if not pat.search(text):
        fail(f"{path.name}: no '{key}:' line")
    return pat.sub(lambda m: m.group(1) + value + m.group(3), text,
                   count=count)


def set_nml(text, key, value, path):
    pat = re.compile(r"^(\s*" + re.escape(key) + r"\s*=\s*)([^!\n]*?)(\s*(!.*)?)$",
                     re.M)
    if not pat.search(text):
        fail(f"{path.name}: no '{key} =' line")
    return pat.sub(lambda m: m.group(1) + value + m.group(3), text, count=1)


def n_open_boundaries(hgrid: Path) -> int:
    with open(hgrid) as f:
        f.readline()
        ne, npn = (int(v) for v in f.readline().split()[:2])
        for _ in range(ne + npn):
            f.readline()
        line = f.readline()
    if "open" not in line.lower():
        fail(f"{hgrid}: no open-boundary block after the elements: {line!r}")
    return int(line.split()[0])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--root", required=True, type=Path)
    ap.add_argument("--template", required=True)
    ap.add_argument("--mesh-from", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--start", required=True)
    ap.add_argument("--end", required=True,
                    help="last day, included (2024-07-07 for one week)")
    ap.add_argument("--flags", default="5,5,4,4")
    ap.add_argument("--nodes", type=int, default=15)
    ap.add_argument("--tasks", type=int, default=1200)
    ap.add_argument("--dt", type=float, default=60.0)
    ap.add_argument("--nudge-km", type=float, default=10.0)
    ap.add_argument("--nudge-days", type=float, default=0.25)
    a = ap.parse_args()

    tpl = a.root / f"M{a.template}"
    msh = a.root / f"M{a.mesh_from}"
    new = a.root / f"M{a.new}"
    for p in [tpl / "config", tpl / "bin", tpl / "fix" / "param.nml",
              tpl / "fix" / "run_test", tpl / "fix" / "run_comb",
              msh / "fix" / "hgrid.gr3", msh / "fix" / "hgrid.ll",
              msh / "config" / "domain.yaml"]:
        if not p.exists():
            fail(f"{p} not found")
    if new.exists():
        if any(p.is_file() or p.is_symlink() for p in new.rglob("*")):
            fail(f"{new} exists and holds files; remove it first")
        shutil.rmtree(new)
    d0, d1 = date.fromisoformat(a.start), date.fromisoformat(a.end)
    ndays = (d1 - d0).days + 1          # end_date is included (one group)
    if ndays < 1:
        fail("--end must not be before --start")
    flags = [int(v) for v in a.flags.split(",")]
    if len(flags) != 4 or flags[1] in (-4, -5):
        fail("--flags: 4 integers; use make_variant.py for ifltype -4/-5")
    nob = n_open_boundaries(msh / "fix" / "hgrid.gr3")
    print(f"M{a.new}: 3D setup of M{a.template} on the mesh of M{a.mesh_from}"
          f" ({nob} open boundary(ies)), {a.start} .. {a.end} ({ndays} days)")

    # ---- folders and files ------------------------------------------------
    (new / "fix").mkdir(parents=True)
    shutil.copytree(tpl / "config", new / "config", symlinks=False)
    shutil.copytree(tpl / "bin", new / "bin", symlinks=True)
    if (tpl / "build").is_dir():
        (new / "build").mkdir()
        for f in (tpl / "build").glob("*.done"):
            shutil.copy2(f, new / "build" / f.name)
    for f in ("param.nml", "run_test", "run_comb"):
        shutil.copy2(tpl / "fix" / f, new / "fix" / f)
    for f in ("hgrid.gr3", "hgrid.ll", "station.in", "source_glofas.csv",
              "source_schism.csv"):
        src = msh / "fix" / f
        if src.exists():
            shutil.copy2(src.resolve(), new / "fix" / f)
        else:
            print(f"  note: M{a.mesh_from}/fix/{f} missing, not copied")
    shutil.copy2(msh / "config" / "domain.yaml", new / "config" / "domain.yaml")

    cfg = new / "config"
    # ---- project.yaml -----------------------------------------------------
    p = cfg / "project.yaml"
    s = p.read_text()
    s = sub_line(s, "project_id", f'"{a.new}"', p)
    s = sub_line(s, "start_date", f'"{a.start}"', p)
    s = sub_line(s, "end_date", f'"{a.end}"', p)
    s = sub_line(s, "grouping", "ndays", p)
    s = sub_line(s, "group_ndays", str(ndays), p)
    p.write_text(s)

    # ---- schism.yaml ------------------------------------------------------
    p = cfg / "schism.yaml"
    s = p.read_text()
    fl = "[" + ", ".join(map(str, flags)) + "]"
    s = sub_line(s, "open_boundary_flags", "[" + ", ".join([fl] * nob) + "]", p)
    s = sub_line(s, "tobc", "[" + ", ".join(["0.01"] * nob) + "]", p)
    s = sub_line(s, "sobc", "[" + ", ".join(["0.01"] * nob) + "]", p)
    if re.search(r"^open_boundaries:", s, re.M):
        s = sub_line(s, "open_boundaries",
                     "[" + ", ".join(str(i + 1) for i in range(nob)) + "]", p)
    s = re.sub(r"^vobc:.*\n", "", s, flags=re.M)
    p.write_text(s)

    # ---- modelsetup.yaml --------------------------------------------------
    p = cfg / "modelsetup.yaml"
    s = p.read_text()
    s = sub_line(s, "replicate_from", str(tpl), p)
    s = re.sub(r"^nudge_gr3:\n(?:[ \t]+.*\n)*", "", s, flags=re.M)
    s = s.rstrip("\n") + (f"\nnudge_gr3:\n  rlmax: {a.nudge_km:g}\n"
                          f"  rnu_day: {a.nudge_days:g}\n  units: km\n")
    p.write_text(s)

    # ---- steps.yaml -------------------------------------------------------
    p = cfg / "steps.yaml"
    s = p.read_text()
    on = {"build_executables", "gen_vgrid", "gen_partition", "gen_nudge_gr3", "replicate_fix",
          "inspect_mesh", "download_hycom", "download_era5",
          "download_glofas", "aggregate_hycom", "gen_bctides", "gen_source",
          "gen_param", "gen_sflux", "gen_hotstart", "gen_3Dth", "gen_nudge",
          "plot_hycom_outputs", "setup_run", "submit_run", "plot_outputs"}
    keys = re.findall(r"^([A-Za-z0-9_]+):\s*(?:true|false)\b", s, re.M)
    for k in keys:
        s = re.sub(r"^(" + k + r":\s*)(?:true|false)\b",
                   r"\g<1>" + ("true" if k in on else "false"), s, flags=re.M)
    missing = sorted(on - set(keys))
    if missing:
        print(f"  note: steps.yaml has no line for {missing}")
    p.write_text(s)

    # ---- param.nml --------------------------------------------------------
    p = new / "fix" / "param.nml"
    s = p.read_text()
    ihfskip = int(round(86400 / a.dt))           # daily stacks
    nspool = int(round(3600 / a.dt))             # hourly output
    s = set_nml(s, "dt", f"{a.dt:g}", p)
    s = set_nml(s, "nspool", str(nspool), p)
    s = set_nml(s, "ihfskip", str(ihfskip), p)
    s = set_nml(s, "nhot_write", str(ihfskip * ndays), p)
    s = set_nml(s, "iof_hydro(17)", "1", p)
    m = re.search(r"^\s*nspool_sta\s*=\s*(\d+)", s, re.M)
    if m and (ihfskip * ndays) % int(m.group(1)):
        fail(f"nhot_write {ihfskip * ndays} is not a multiple of nspool_sta "
             f"{m.group(1)}")
    p.write_text(s)

    # ---- run_test ---------------------------------------------------------
    p = new / "fix" / "run_test"
    s = p.read_text()
    s, n1 = re.subn(r"^(#SBATCH\s+-N\s+)\d+", rf"\g<1>{a.nodes}", s, flags=re.M)
    s, n2 = re.subn(r"^(#SBATCH\s+-n\s+)\d+", rf"\g<1>{a.tasks}", s, flags=re.M)
    if not (n1 and n2):
        fail("run_test: no '#SBATCH -N' / '#SBATCH -n' lines")
    p.write_text(s)

    subprocess.run(["coho", "--init", "--config", str(cfg)], check=True)
    print("  config: project/schism/modelsetup/steps edited; domain.yaml from "
          f"M{a.mesh_from}")
    print(f"  param.nml: dt {a.dt:g}, nspool {nspool}, ihfskip {ihfskip}, "
          f"nhot_write {ihfskip * ndays}, iof_hydro(17) = 1")
    print(f"  run_test: -N {a.nodes} -n {a.tasks}")
    c = cfg
    print("Next (each on its own line):")
    print(f"  coho --run --phase build --config {c}")
    for step in ("gen_vgrid", "gen_nudge_gr3", "replicate_fix",
                 "gen_partition", "inspect_mesh"):
        print(f"  coho --run --phase setup --only {step} --config {c}")
    print(f"  coho --check-fix --config {c}")


if __name__ == "__main__":
    main()
