#!/usr/bin/env python
"""Make a variant project from a base project (user guide, "Variant projects
(sharing inputs)"), optionally with other open-boundary flags, or as another
model on the same mesh and inputs (--model).

    python utils/make_variant.py --root /work2/.../STOFS_3D_AK --base 36 --new 37 \
        [--flags 3,3,4,4] [--vobc 0.5,0.02] [--model schism_wwm]

Same model (no --model, or the base's model_type):
- copies config/, fix/ and bin/ of M<base> to M<new>, sets project_id;
- links raw/ (downloads) to the base project's;
- with --flags: every open boundary gets these flags (open_boundary_flags in
  the config YAML that has it); --vobc writes vobc for ifltype -4/-5;
- runs `coho --init` for the new project;
- links every base group input I<base>_<g>/ into I<new>_<g>/ file by file,
  with param.nml as a real copy; with --flags, bctides.in and bctides.done
  are left out so that gen_bctides makes them anew.

Another model (--model, e.g. M11 = M10 as schism_wwm, M12 as schism_mice):
- `coho --new-project --model <model>` on the base project's machine
  (build.machine of its build.yaml): config, template fix files (param.nml,
  run_test, wwminput.nml, mice.nml, ...) and executables names of the model;
- carries over from the base config: project.yaml top-level and slurm:
  values (not project_id / model_type / executables), domain.yaml as is,
  and the top-level blocks of modelsetup.yaml, postprocess.yaml and the
  model yaml (schism.yaml -> <model>.yaml; blocks the new file lacks are
  appended) -- only what the base changed from its own template, so the
  new model keeps its own settings (wave GIFs, ice memory, ...);
  steps.yaml, build.yaml and envs.yaml stay the new template's;
- param.nml: the base's changes to its own template (template of its
  model_type) applied to the new model's template, key by key;
- run_test: the base's #SBATCH -N / -n / -t and srun scribe count
  (schism-family models; a UFS run_test is left for you to size);
- links every other base fix/ file (mesh, vgrid.in, partition.prop,
  property files, nudging, station.in, river CSVs) and raw/;
- runs `coho --init`, then links the base group inputs file by file
  without param.nml (gen_param makes it for the new model); for ice models
  (mice / cice) hotstart.nc is a real copy, because gen_ice_hotstart adds
  the ice fields to it in place, and from a base without ice sflux/ is
  left for gen_sflux (its sflux_prc needs the snowfall rate). raw/ stays
  shared: ERA5 downloads include the snowfall rate since 2026-12-10 (an
  older base file without it is reported by download_era5);
- bin/ is not copied: the build phase installs the new model's executables
  (cached builds are reused).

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


def link_group(src: Path, dst: Path, skip: set, copy: set = frozenset(
        {"param.nml"})):
    """cp -rs src/. dst/ with the top-level files in ``copy`` copied and
    the top-level files or folders in ``skip`` left out."""
    n_link = 0
    for dirpath, dirnames, filenames in os.walk(src):
        rel = Path(dirpath).relative_to(src)
        if rel == Path("."):
            dirnames[:] = [d for d in dirnames if d not in skip]
        (dst / rel).mkdir(parents=True, exist_ok=True)
        for f in filenames:
            if rel == Path(".") and f in skip:
                continue
            s, d = Path(dirpath) / f, dst / rel / f
            if d.exists() or d.is_symlink():
                d.unlink()
            if rel == Path(".") and f in copy:
                shutil.copy2(s, d)
            else:
                os.symlink(s.resolve() if s.is_symlink() else s, d)
                n_link += 1
    return n_link


# ----------------------------------------------------------------- --model

def yaml_value(text: str, key: str):
    m = re.search(rf"^{key}:\s*(.*?)\s*(#.*)?$", text, re.M)
    return m.group(1).strip().strip('"\'') if m else None


def build_machine(config: Path) -> str:
    b = (config / "build.yaml").read_text() if (config / "build.yaml").exists() else ""
    m = re.search(r"^\s+machine:\s*(\S+)", b, re.M)
    return m.group(1).strip('"\'') if m else "hercules"


def top_blocks(text: str) -> dict:
    """{key: block text} of the top-level keys of a YAML file (key line plus
    its indented / blank continuation lines)."""
    out, key, buf = {}, None, []
    for ln in text.splitlines(keepends=True):
        m = re.match(r"^([A-Za-z_][\w.]*):", ln)
        if m or (ln.strip() and not ln[0].isspace()):
            if key:
                out[key] = "".join(buf).rstrip("\n") + "\n"
            key, buf = (m.group(1), [ln]) if m else (None, [])
        elif key:
            buf.append(ln)
    if key:
        out[key] = "".join(buf).rstrip("\n") + "\n"
    return out


def _norm(block: str) -> str:
    """A block without comments and blank lines, for comparisons."""
    out = []
    for ln in block.splitlines():
        ln = ln.split("#")[0].rstrip()
        if ln.strip():
            out.append(ln)
    return "\n".join(out)


def merge_blocks(base: Path, new: Path, tmpl: Path = None, skip=()):
    """Top-level blocks the base changed from its template (tmpl) replace
    those of new; ones new lacks are appended. Returns (changed, added)."""
    b, n = top_blocks(base.read_text()), new.read_text()
    t = top_blocks(tmpl.read_text()) if tmpl and tmpl.exists() else {}
    nb = top_blocks(n)
    changed, added = [], []
    for k, blk in b.items():
        if k in skip or (k in t and _norm(t[k]) == _norm(blk)):
            continue
        if k in nb:
            if _norm(nb[k]) != _norm(blk):
                n = n.replace(nb[k], blk, 1)
                changed.append(k)
        else:
            n = n.rstrip("\n") + "\n\n" + blk
            added.append(k)
    new.write_text(n)
    return changed, added


def merge_project_yaml(base: Path, new: Path, tmpl: Path = None):
    """Top-level scalar values and slurm: entries the base changed from its
    template (tmpl) into new."""
    keep = {"project_id", "model_type"}
    bl, nl = base.read_text().splitlines(), new.read_text().splitlines()
    tl = tmpl.read_text().splitlines() if tmpl and tmpl.exists() else []
    def entries(lines):
        out, parent = {}, None
        for i, ln in enumerate(lines):
            m = re.match(r"^(\s*)([A-Za-z_]\w*):(.*)$", ln)
            if not m or ln.lstrip().startswith("#"):
                continue
            ind, k, rest = m.groups()
            if not ind:
                parent = k
                if rest.split("#")[0].strip():
                    out[(None, k)] = i
            elif parent == "slurm" and len(ind) == 2:
                out[("slurm", k)] = i
        return out
    be, ne, te = entries(bl), entries(nl), entries(tl)
    val = lambda ln: ln.split("#")[0].split(":", 1)[1].strip()
    taken = []
    for key, i in be.items():
        if key[1] in keep or key not in ne:
            continue
        if key in te and val(tl[te[key]]) == val(bl[i]):
            continue                       # unchanged from the template
        j = ne[key]
        if nl[j].split("#")[0].strip() != bl[i].split("#")[0].strip():
            nl[j] = bl[i]
            taken.append(key[1])
    new.write_text("\n".join(nl) + "\n")
    return taken


_ASSIGN = re.compile(r"^\s*([A-Za-z_]\w*(?:\(\d+\))?)\s*=\s*([^!]*?)\s*(!.*)?$")


def nml_lines(text: str) -> dict:
    out = {}
    for i, ln in enumerate(text.splitlines()):
        m = _ASSIGN.match(ln)
        if m and m.group(1).lower() not in out:
            out[m.group(1).lower()] = (i, m.group(2))
    return out


def merge_param(base_param: Path, base_tmpl: Path, new_param: Path):
    """The base's changes to its template, applied to new_param."""
    b = base_param.read_text().splitlines()
    bv, tv = nml_lines("\n".join(b)), nml_lines(base_tmpl.read_text())
    n = new_param.read_text().splitlines()
    nv = nml_lines("\n".join(n))
    done, missing = [], []
    for k, (i, v) in bv.items():
        if k in tv and tv[k][1] == v:
            continue                       # unchanged from the template
        if k in nv:
            if nv[k][1] != v:
                n[nv[k][0]] = b[i]
                done.append(f"{k}={v}")
        else:
            missing.append(k)
    new_param.write_text("\n".join(n) + "\n")
    return done, missing


def merge_run_test(base: Path, new: Path):
    b, n = base.read_text(), new.read_text()
    for opt in ("-N", "-n", "-t"):
        m = re.search(rf"^#SBATCH {opt} .*$", b, re.M)
        if m:
            n = re.sub(rf"^#SBATCH {opt} .*$", m.group(0), n, count=1, flags=re.M)
    sb = re.search(r"^(\s*srun\s.*\S)\s+(\d+)\s*$", b, re.M)
    if sb:
        n = re.sub(r"^(\s*srun\s.*\S)\s+\d+\s*$",
                   lambda m: f"{m.group(1)} {sb.group(2)}", n, count=1, flags=re.M)
    new.write_text(n)


def make_model_variant(a, base: Path, new: Path, flags, vobc):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from coho.core.scaffold import template_file, TEMPLATES_DIR
    bcfg = base / "config"
    base_model = yaml_value((bcfg / "project.yaml").read_text(), "model_type")
    machine = build_machine(bcfg)
    model = a.model
    print(f"M{a.base} ({base_model}) -> M{a.new} ({model}) in {a.root}, "
          f"machine {machine}", flush=True)
    subprocess.run(["coho", "--new-project", "--model", model, "--id", a.new,
                    "--machine", machine, "--dir", str(a.root)], check=True)
    ncfg, nfix, bfix = new / "config", new / "fix", base / "fix"

    tcfg = TEMPLATES_DIR / base_model / "config"
    taken = merge_project_yaml(bcfg / "project.yaml", ncfg / "project.yaml",
                               tcfg / "project.yaml")
    print(f"  project.yaml: from M{a.base}: {', '.join(taken) or '-'}")
    shutil.copy2(bcfg / "domain.yaml", ncfg / "domain.yaml")
    print("  domain.yaml: copied")
    pairs = [("modelsetup.yaml", "modelsetup.yaml"),
             ("postprocess.yaml", "postprocess.yaml"),
             (f"{base_model}.yaml", f"{model}.yaml")]
    for bf, nf in pairs:
        if (bcfg / bf).exists() and (ncfg / nf).exists():
            ch, ad = merge_blocks(bcfg / bf, ncfg / nf, tcfg / bf)
            print(f"  {nf}: from M{a.base}/{bf}: changed {', '.join(ch) or '-'}"
                  + (f"; added {', '.join(ad)}" if ad else ""))

    tmpl = template_file(base_model, "param.nml")
    if (bfix / "param.nml").exists() and tmpl and (nfix / "param.nml").exists():
        done, miss = merge_param(bfix / "param.nml", tmpl, nfix / "param.nml")
        print(f"  param.nml: M{a.base}'s changes to its template applied: "
              f"{', '.join(done) or '-'}"
              + (f"; not in {model}'s param.nml: {', '.join(miss)}" if miss else ""))
    if model.startswith("ufs"):
        print("  run_test: UFS template kept; size it (nodes, PETs) yourself")
    elif (bfix / "run_test").exists() and (nfix / "run_test").exists():
        merge_run_test(bfix / "run_test", nfix / "run_test")
        print(f"  run_test: #SBATCH -N/-n/-t and scribes from M{a.base}")

    n_fix = 0
    for f in sorted(bfix.iterdir()):
        d = nfix / f.name
        if f.name.startswith(".") or d.exists() or d.is_symlink():
            continue
        os.symlink(f.absolute(), d)
        n_fix += 1
    print(f"  fix/: {n_fix} files linked to M{a.base}/fix")
    os.symlink((base / "raw").resolve(), new / "raw")
    if flags:
        set_flags(ncfg, flags, vobc)

    subprocess.run(["coho", "--init", "--config", str(ncfg)], check=True)

    ice = "mice" in model or "cice" in model
    base_ice = "mice" in base_model or "cice" in base_model
    skip = {"param.nml"} | ({"bctides.in", "bctides.done"} if flags else set())
    if ice and not base_ice:
        skip |= {"sflux"}          # the base's sflux_prc has no srate
    copy = {"hotstart.nc"} if ice else set()
    groups = sorted((base / f"I{a.base}").glob(f"I{a.base}_*"))
    for g in groups:
        gid = g.name[len(f"I{a.base}_"):]
        dst = new / f"I{a.new}" / f"I{a.new}_{gid}"
        if not dst.is_dir():
            fail(f"{dst} was not made by coho --init (different groups?)")
        n = link_group(g, dst, skip, copy)
        print(f"  {dst.name}: {n} links, param.nml left for gen_param"
              + (", hotstart.nc copied (ice)" if ice and (g / "hotstart.nc").exists() else "")
              + (", sflux left for gen_sflux (snowfall)" if "sflux" in skip else "")
              + (", bctides.in left for gen_bctides" if flags else ""))
    print(f"Done. Next for M{a.new}: --phase build, --phase setup (keeps the "
          f"linked fix files, adds the {model} ones), --phase preprocess "
          f"(downloads and existing inputs are skipped), --phase run.")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--root", required=True, type=Path)
    ap.add_argument("--base", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--flags", help="iettype,ifltype,itetype,isatype")
    ap.add_argument("--vobc", help="inflow,outflow (for ifltype -4/-5)")
    ap.add_argument("--model", help="model_type of the new project when it "
                    "differs from the base's (schism_wwm, schism_mice, ...)")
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

    base_model = yaml_value((base / "config" / "project.yaml").read_text(),
                            "model_type")
    if a.model and a.model != base_model:
        return make_model_variant(a, base, new, flags, vobc)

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
