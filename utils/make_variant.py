#!/usr/bin/env python
"""Make a variant project from a base project (user guide, "Variant projects
(sharing inputs)"), optionally with other open-boundary flags.

    python utils/make_variant.py --root /work2/.../STOFS_3D_AK --base 36 --new 37 \
        [--flags 3,3,4,4] [--vobc 0.5,0.02]

- copies config/, fix/ and bin/ of M<base> to M<new>, sets project_id;
- links raw/ (downloads) to the base project's;
- with --flags: every open boundary gets these flags (open_boundary_flags in
  the config YAML that has it); --vobc writes vobc for ifltype -4/-5;
- runs `coho --init` for the new project;
- links every base group input I<base>_<g>/ into I<new>_<g>/ file by file,
  with param.nml as a real copy; with --flags, bctides.in and bctides.done
  are left out so that gen_bctides makes them anew.

Refuses to touch an existing M<new> that holds any file.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path


def fail(msg):
    print(f"ERROR: {msg}")
    sys.exit(1)


def has_files(path: Path) -> bool:
    return any(p.is_file() or p.is_symlink() for p in path.rglob("*"))


def set_project_id(project_yaml: Path, base: str, new: str):
    s = project_yaml.read_text()
    pat = re.compile(r'^project_id:\s*"?' + re.escape(base) + r'"?[ \t]*$', re.M)
    if not pat.search(s):
        fail(f'{project_yaml}: no line project_id: "{base}"')
    project_yaml.write_text(pat.sub(f'project_id: "{new}"', s, count=1))


def set_flags(config: Path, flags: list, vobc):
    files = [p for p in sorted(config.glob("*.yaml"))
             if re.search(r"^open_boundary_flags:", p.read_text(), re.M)]
    if len(files) != 1:
        fail(f"open_boundary_flags found in {len(files)} files of {config}: "
             f"{[p.name for p in files]}")
    path = files[0]
    s = path.read_text()
    line = re.search(r"^open_boundary_flags:.*$", s, re.M).group(0)
    value = line.split(":", 1)[1].split("#")[0].strip()
    n = len(re.findall(r"\[[^\[\]]*\]", value))
    if n == 0:
        fail(f"{path}: cannot read the flags in: {line}")
    new_line = ("open_boundary_flags: ["
                + ", ".join(["[" + ", ".join(map(str, flags)) + "]"] * n) + "]")
    s = s.replace(line, new_line, 1)
    s = re.sub(r"^vobc:.*\n", "", s, flags=re.M)
    if vobc is not None:
        pair = "[" + ", ".join(map(str, vobc)) + "]"
        s = s.replace(new_line, new_line + "\nvobc: ["
                      + ", ".join([pair] * n) + "]", 1)
    path.write_text(s)
    print(f"  {path.name}: was  {line}")
    for ln in s.splitlines():
        if ln.startswith(("open_boundary_flags:", "vobc:")):
            print(f"  {path.name}: now  {ln}", flush=True)


def link_group(src: Path, dst: Path, skip: set):
    """cp -rs src/. dst/ with param.nml copied and ``skip`` left out."""
    n_link = 0
    for dirpath, dirnames, filenames in os.walk(src):
        rel = Path(dirpath).relative_to(src)
        (dst / rel).mkdir(parents=True, exist_ok=True)
        for f in filenames:
            if rel == Path(".") and f in skip:
                continue
            s, d = Path(dirpath) / f, dst / rel / f
            if d.exists() or d.is_symlink():
                d.unlink()
            if rel == Path(".") and f == "param.nml":
                shutil.copy2(s, d)
            else:
                os.symlink(s.resolve() if s.is_symlink() else s, d)
                n_link += 1
    return n_link


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--root", required=True, type=Path)
    ap.add_argument("--base", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--flags", help="iettype,ifltype,itetype,isatype")
    ap.add_argument("--vobc", help="inflow,outflow (for ifltype -4/-5)")
    a = ap.parse_args()

    base, new = a.root / f"M{a.base}", a.root / f"M{a.new}"
    for sub in ("config", "fix", "bin", "raw", f"I{a.base}"):
        if not (base / sub).exists():
            fail(f"{base / sub} not found")
    if new.exists():
        if has_files(new):
            fail(f"{new} exists and holds files; remove it first")
        shutil.rmtree(new)            # only empty folders (e.g. a failed init)
    flags = [int(v) for v in a.flags.split(",")] if a.flags else None
    vobc = [float(v) for v in a.vobc.split(",")] if a.vobc else None
    if flags and len(flags) != 4:
        fail("--flags needs 4 integers")
    if flags and flags[1] in (-4, -5) and vobc is None:
        fail("ifltype -4/-5 needs --vobc inflow,outflow")

    print(f"M{a.base} -> M{a.new} in {a.root}", flush=True)
    new.mkdir()
    for sub in ("config", "fix", "bin"):
        shutil.copytree(base / sub, new / sub, symlinks=True)
    set_project_id(new / "config" / "project.yaml", a.base, a.new)
    os.symlink((base / "raw").resolve(), new / "raw")
    if flags:
        set_flags(new / "config", flags, vobc)

    subprocess.run(["coho", "--init", "--config", str(new / "config")],
                   check=True)

    skip = {"bctides.in", "bctides.done"} if flags else set()
    groups = sorted((base / f"I{a.base}").glob(f"I{a.base}_*"))
    if not groups:
        fail(f"no groups in {base / f'I{a.base}'}")
    for g in groups:
        gid = g.name[len(f"I{a.base}_"):]
        dst = new / f"I{a.new}" / f"I{a.new}_{gid}"
        if not dst.is_dir():
            fail(f"{dst} was not made by coho --init (different groups?)")
        n = link_group(g, dst, skip)
        print(f"  {dst.name}: {n} links, param.nml copied"
              + (", bctides.in left for gen_bctides" if skip else ""))
    print("Done. Next: gen_bctides (if --flags), setup_run, submit_run.")


if __name__ == "__main__":
    main()
