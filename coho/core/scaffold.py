"""
core/scaffold.py
================
Project scaffolding and the fix/ check.

  new_project   coho --new-project --model <type> --id NN --dir <dir>
                creates <dir>/M{NN}/config (from templates/<model>/config) and
                <dir>/M{NN}/fix (the starter files of templates/<model>/fix)

  check_fix     coho --check-fix --config <dir>/M{NN}/config
                reports which fix/ files the model needs are present and
                checks the mesh element orientation (core/mesh_check.py)

The file lists come from the model's setup_run.py (FIX_LINKS, ww3 files) and
from the steps that read fix/ (see FIX_SPEC), so there is one source of truth.
The templates live in the repository (templates/), outside the python
package: an editable install (pip install -e) is needed.
"""

import re
import shutil
import sys
from pathlib import Path

TEMPLATES_DIR = Path(__file__).resolve().parents[2] / "templates"
MODELS = ("schism", "schism_2d", "schism_wwm", "schism_mice", "schism_wwm_mice", "ufs_schism",
          "ufs_schism_ww3", "ufs_schism_cice")

# Files made by a step (absence before that step is not an error).
GENERATED = {
    "estuary.gr3": "gen_estuary",
    "wwmbnd.gr3":  "gen_wwmbnd",
    "hgrid_WWM.gr3": "gen_wwmbnd",
    "ww3_points.list": "gen_ww3_points",
    "mesh.msh":        "gen_ww3_mesh",
    "mod_def.ww3":     "gen_ww3_mesh",
    "ST4TABUHF2.bin":  "gen_ww3_mesh",
    "ww3_ESMFmesh.nc": "gen_ww3_mesh",
}
# Files made by a step of one model only (in addition to GENERATED).
GENERATED_BY_MODEL = {
    "schism_2d": {"manning.gr3":          "gen_constant_gr3",
                  "windrot_geo2proj.gr3": "gen_constant_gr3"},
}
# Required files a setup step makes when it is enabled in steps.yaml (they
# are then listed as "made by a step" instead of required).
MADE_WHEN_ENABLED = {"vgrid.in": "gen_vgrid", "partition.prop": "gen_partition"}

# Starter copies shipped in templates/<model>/fix/ (they encode choices, so
# they must be reviewed for every project).
_JOB_CARDS = ["param.nml", "run_test", "run_comb"]
TEMPLATE_FILES = {
    "schism":     _JOB_CARDS,
    "schism_2d":  _JOB_CARDS + ["vgrid.in"],
    "schism_wwm": _JOB_CARDS + ["wwminput.nml"],
    "schism_mice": _JOB_CARDS + ["mice.nml", "namelist.icepack"],
    "schism_wwm_mice": _JOB_CARDS + ["wwminput.nml", "mice.nml",
                                     "namelist.icepack"],
    "ufs_schism": _JOB_CARDS + ["datm_in", "datm.streams", "fd_ufs.yaml",
                                "noahmptable.tbl", "model_configure"],
    "ufs_schism_ww3": _JOB_CARDS + [
        "datm_in", "datm.streams", "fd_ufs.yaml", "noahmptable.tbl",
        "model_configure", "ww3_shel.nml", "ww3_ounp.inp", "namelists.nml",
        "ww3_grid.nml"],
    "ufs_schism_cice": _JOB_CARDS + ["datm_in", "datm.streams", "fd_ufs.yaml",
                                     "noahmptable.tbl", "model_configure",
                                     "ice_in"],
}

# Files whose absence stops a step or the setup (everything else in the
# model's list is "expected": setup_run skips a missing one with a NOTE, and
# param.nml decides whether it is really needed).
_REQUIRED_BASE = ["hgrid.gr3", "hgrid.ll", "vgrid.in", "partition.prop",
                  "param.nml", "run_test", "run_comb"]
REQUIRED = {
    "schism":     _REQUIRED_BASE,
    "schism_2d":  _REQUIRED_BASE,
    "schism_wwm": _REQUIRED_BASE + ["wwminput.nml", "station.in"],
    "schism_mice": _REQUIRED_BASE + ["mice.nml", "namelist.icepack"],
    "schism_wwm_mice": _REQUIRED_BASE + ["wwminput.nml", "station.in",
                                         "mice.nml", "namelist.icepack"],
    "ufs_schism": _REQUIRED_BASE + ["datm_in", "datm.streams", "fd_ufs.yaml",
                                    "noahmptable.tbl", "model_configure"],
    "ufs_schism_ww3": _REQUIRED_BASE + [
        "datm_in", "datm.streams", "fd_ufs.yaml", "noahmptable.tbl",
        "model_configure", "ww3_shel.nml", "ww3_ounp.inp"],
    "ufs_schism_cice": _REQUIRED_BASE + [
        "datm_in", "datm.streams", "fd_ufs.yaml", "noahmptable.tbl",
        "model_configure", "ice_in"],
}
# Read by gen_source (step gen_source) in every model.
_SOURCE_CSV = ["source_glofas.csv", "source_schism.csv"]
_WW3_DEFAULT_FILES = ["mod_def.ww3", "namelists.nml", "ww3_points.list",
                      "ST4TABUHF2.bin", "ww3_ESMFmesh.nc", "mesh.msh"]


# fix/ starter files are looked up in these template folders, first match wins:
# ufs_schism_ww3 only stores what differs from ufs_schism.
TEMPLATE_CHAIN = {"ufs_schism_ww3": ("ufs_schism_ww3", "ufs_schism"),
                  "ufs_schism_cice": ("ufs_schism_cice", "ufs_schism"),
                  "schism_mice":    ("schism_mice", "schism"),
                  "schism_wwm_mice": ("schism_wwm_mice", "schism_mice",
                                      "schism_wwm", "schism")}
_MODULES_RE = re.compile(r"@@MODULES:([a-z_]+)@@")


def template_file(model: str, name: str):
    """Path of a model's fix/ starter file, or None."""
    for m in TEMPLATE_CHAIN.get(model, (model,)):
        p = TEMPLATES_DIR / m / "fix" / name
        if p.is_file():
            return p
    return None


def render_template(text: str, build: dict = None) -> str:
    """Resolve @@MODULES:<kind>@@ with the `module load` lines of the
    toolchain of the first build target of that kind (machine profile)."""
    def repl(m):
        if not build:
            return m.group(0)
        from coho.build.recipe import load_machine
        machine = load_machine(str(build["machine"]))
        for t in (build.get("targets") or {}).values():
            if t.get("kind") == m.group(1):
                from coho.build.recipe import module_lines
                text = module_lines(machine["toolchains"][t["toolchain"]])
                if text:
                    return text
        return m.group(0)
    return _MODULES_RE.sub(repl, text)


def _linked_files(model: str, cfg: dict = None) -> list:
    """Static files setup_run links from fix/ (the model's own list)."""
    if model == "schism":
        from coho.models.schism.run.setup_run import FIX_LINKS as f
    elif model == "schism_2d":
        from coho.models.schism_2d.run.setup_run import FIX_LINKS as f
    elif model == "schism_wwm":
        from coho.models.schism_wwm.run.setup_run import FIX_LINKS as f
    elif model == "schism_mice":
        from coho.models.schism_mice.run.setup_run import FIX_LINKS as f
    elif model == "schism_wwm_mice":
        from coho.models.schism_wwm_mice.run.setup_run import (
            FIX_LINKS as f)
    elif model in ("ufs_schism", "ufs_schism_cice"):
        from coho.models.ufs_schism.run.setup_run import FIX_LINKS as f
    else:
        from coho.models.ufs_schism_ww3.run.setup_run import (
            FIX_LINKS_BASE as f)
    files = list(f)
    if model == "ufs_schism_ww3":
        files += list((cfg or {}).get("ww3_fix_files", _WW3_DEFAULT_FILES))
    return files


def fix_spec(model: str, cfg: dict = None) -> dict:
    """{'required': [...], 'expected': [...], 'template': [...],
    'generated': {name: step}} for a model, in display order."""
    from coho.models.base import make_driver
    templ    = TEMPLATE_FILES[model]
    made     = {**GENERATED, **GENERATED_BY_MODEL.get(model, {})}
    steps_of = set()
    if cfg is not None:
        drv = make_driver({**cfg, "model_type": model}, Path("."))
        na = getattr(drv, "na_steps", {}) or {}
        steps_of = {s for s in drv.setup_steps if s not in na}
    for name, step in MADE_WHEN_ENABLED.items():
        if step in steps_of and (cfg or {}).get(step):
            made[name] = step
    required = [n for n in REQUIRED[model] if n not in made]
    seen     = set(required) | set(made)
    expected = []
    for name in _linked_files(model, cfg) + _SOURCE_CSV + [
            n for n in templ]:
        if name not in seen and name not in expected:
            expected.append(name)
    return {"required": required, "expected": expected,
            "template": list(templ),
            "generated": {k: v for k, v in made.items()
                          if k in _linked_files(model, cfg)
                          and k not in required}}


def _norm(text: str) -> str:
    """Compare files ignoring trailing whitespace and trailing blank lines."""
    return "\n".join(l.rstrip() for l in text.split("\n")).rstrip("\n")


def _consistency(model: str, cfg: dict, fix: Path) -> list:
    """Cross-checks between fix/ files and the config (warnings only)."""
    warns = []
    if not (fix / "station.in").exists() and model not in (
            "schism_wwm", "schism_wwm_mice"):
        warns.append("no station.in: the runs will have no station output "
                     "(setup_run sets iout_sta = 0) and the station "
                     "downloads and station_skill are skipped")
    exes = cfg.get("executables") or {}
    rt = fix / "run_test"
    if rt.exists():
        text = rt.read_text()
        m = re.search(r"(?m)^\s*srun\b[^\n]*?\./(\S+)", text)
        want = exes.get(model)
        if m and want and m.group(1) != want and model not in (
                "ufs_schism_ww3", "ufs_schism_cice"):
            # (ufs_schism_ww3/_cice: the workflow rewrites this line itself)
            warns.append(f"run_test runs {m.group(1)} but executables.{model} "
                         f"is {want}")
        if model.startswith("ufs"):
            from coho.core.templating import ufs_module_name
            mm = re.search(r"(?m)^\s*module load (modules\.fv3_\S+)", text)
            try:
                want_mod = ufs_module_name(cfg)
            except KeyError:
                want_mod = None
            if mm and want_mod and mm.group(1) != want_mod:
                warns.append(f"run_test loads {mm.group(1)} but the "
                             f"executable goes with {want_mod}")
    if rt.exists() and not model.startswith("ufs"):
        # (UFS: the SCHISM cores are ocn_petlist_bounds, not run_test -n)
        from coho.core.partition import check_partition, compute_cores
        cores = compute_cores(rt)
        warns += check_partition(fix, cores[2] if cores else None)
    pn = fix / "param.nml"
    if pn.exists():
        m = re.search(r"(?m)^\s*nws\s*=\s*(-?\d+)", pn.read_text())
        if m:
            nws = int(m.group(1))
            if model.startswith("ufs") and nws != 4:
                warns.append(f"param.nml nws={nws}: UFS builds (USE_ATMOS) "
                             f"require nws=4")
            if not model.startswith("ufs") and nws == 4:
                warns.append("param.nml nws=4 needs an ATM-coupled (UFS) "
                             "build; standalone SCHISM reads sflux with nws=2")
    warns += _domain_covers_mesh(cfg, fix)
    if model == "schism_2d":
        warns += _consistency_2d(cfg, fix)
    if model in ("schism_mice", "schism_wwm_mice"):
        warns += _consistency_mice(cfg, fix)
    return warns


def _consistency_mice(cfg: dict, fix: Path) -> list:
    """SCHISM+MICE: mice.nml complete, and the param.nml settings the ice
    module checks at start-up (mice_init.F90, mice_step.F90)."""
    from coho.models.schism_mice import mice_nml
    warns = []
    mn = fix / "mice.nml"
    if mn.exists():
        warns += mice_nml.check(mn)
    pn = fix / "param.nml"
    if pn.exists():
        text = pn.read_text()
        for key, want in (("nws", 2), ("ihconsv", 1)):
            v = _nml_int(text, key)
            if v is not None and v != want:
                warns.append(f"param.nml {key}={v}: the ice thermodynamics "
                             f"need {key}={want}")
        v = _nml_int(text, "nstep_ice")
        if v is None or v <= 0:
            warns.append("param.nml needs nstep_ice > 0 (ice step every "
                         "nstep_ice SCHISM steps)")
        if not re.search(r"(?m)^\s*iof_mice\(\s*7\s*\)\s*=\s*1", text):
            warns.append("param.nml iof_mice(7) is not 1: no ice "
                         "concentration output (iceTracer_2)")
    hg = fix / "hgrid.gr3"
    if hg.exists():
        from coho.core.mesh_parser import has_quads
        if has_quads(hg):
            warns.append("hgrid.gr3 has quadrilaterals: the ice module "
                         "needs a triangle-only mesh")
    return warns


def _domain_covers_mesh(cfg: dict, fix: Path) -> list:
    """The download box of domain.yaml (ERA5/sflux, GloFAS, HYCOM) must
    contain hgrid.ll in the same longitude convention, or the forcing does
    not cover the mesh."""
    ll = fix / "hgrid.ll"
    try:
        box = [float(cfg[k]) for k in ("lon_min", "lon_max",
                                       "lat_min", "lat_max")]
    except (KeyError, TypeError, ValueError):
        return []
    if not ll.exists():
        return []
    import pandas as pd
    with open(ll) as f:
        f.readline()
        np_ = int(f.readline().split()[1])
    xy = pd.read_csv(ll, sep=r"\s+", skiprows=2, nrows=np_, header=None,
                     usecols=[1, 2], engine="c").to_numpy(dtype="f8")
    x0, x1 = xy[:, 0].min(), xy[:, 0].max()
    y0, y1 = xy[:, 1].min(), xy[:, 1].max()
    if x0 >= box[0] and x1 <= box[1] and y0 >= box[2] and y1 <= box[3]:
        return []
    return [f"hgrid.ll spans lon [{x0:.3f}, {x1:.3f}] lat [{y0:.3f}, "
            f"{y1:.3f}], not inside the domain.yaml box lon [{box[0]}, "
            f"{box[1]}] lat [{box[2]}, {box[3]}] (same longitude convention "
            f"as hgrid.ll: -180..180 or 0..360)"]


def _nml_int(text: str, name: str):
    m = re.search(rf"(?mi)^\s*{re.escape(name)}\s*=\s*(-?\d+)", text)
    return int(m.group(1)) if m else None


def _min_scribes(text: str) -> int:
    """Lower bound of the scribes SCHISM needs for the iof_hydro outputs of
    param.nml: one per 3D variable (vectors count 2) + 1 shared by all 2D
    outputs (schism_init.F90 noutvars). SCHISM defaults: iof_hydro(1),
    (25) and (26) on. Module outputs (WWM, GEN, ...) are not counted."""
    iof = {1: 1, 25: 1, 26: 1}
    for m in re.finditer(r"(?mi)^\s*iof_hydro\((\d+)\)\s*=\s*(\d+)", text):
        iof[int(m.group(1))] = int(m.group(2))
    on = lambda i: iof.get(i, 0) != 0
    n3d = (sum(on(i) for i in range(17, 26)) + 2 * on(26) + 2 * on(27)
           + sum(on(i) for i in range(28, 31)))
    return n3d + 1


def _consistency_2d(cfg: dict, fix: Path) -> list:
    """2D barotropic checks: one-layer vgrid.in, barotropic param.nml, an
    executable built without PREC_EVAP (it forces the evaporation model,
    which aborts with ihconsv = 0)."""
    from coho.core.partition import compute_cores
    warns = []
    vg = fix / "vgrid.in"
    if vg.exists():
        with open(vg) as f:
            ivcor = f.readline().split()[0]
            nvrt = f.readline().split()[0]
        if nvrt != "2":
            warns.append(f"vgrid.in has nvrt={nvrt} (ivcor={ivcor}); a 2D "
                         f"model has one layer (nvrt=2)")
    pn = fix / "param.nml"
    if pn.exists():
        text = pn.read_text()
        want = {"ibc": 1, "ibtp": 0, "ihconsv": 0, "ihot": 0}
        for name, v in want.items():
            have = _nml_int(text, name)
            if have is not None and have != v:
                warns.append(f"param.nml {name}={have}; the 2D barotropic "
                             f"cold start expects {name}={v}")
        friction = {-1: "manning.gr3", 0: "drag.gr3", 1: "rough.gr3"}
        nchi = _nml_int(text, "nchi")
        need = friction.get(nchi)
        made = (cfg.get("constant_gr3") or {})
        if need and not (fix / need).exists() and need not in made:
            warns.append(f"param.nml nchi={nchi} reads {need}: not in fix/ "
                         f"and not in constant_gr3 (gen_constant_gr3)")
        need = _min_scribes(text)
        cores = compute_cores(fix / "run_test") if (fix / "run_test").exists() else None
        if cores and cores[1] < need:
            warns.append(f"run_test has {cores[1]} scribe(s) but param.nml "
                         f"writes {need - 1} 3D output variable(s): SCHISM "
                         f"needs at least {need} (zCoordinates, iof_hydro(25), "
                         f"is on unless set to 0)")
    exe = (cfg.get("executables") or {}).get("schism_2d", "")
    if "PREC_EVAP" in exe:
        warns.append(f"executables.schism_2d {exe} is a PREC_EVAP build: "
                     f"with ihconsv=0 SCHISM aborts ('Evap/precip model "
                     f"must be used with heat exchange model')")
    return warns


def check_fix(cfg: dict) -> bool:
    """Print the fix/ status of a project; return False if a required file
    is missing."""
    model = str(cfg.get("model_type", "schism")).lower()
    if model not in MODELS:
        print(f"ERROR: no fix/ specification for model_type {model!r}")
        return False
    from coho.core.config import model_dir
    fix   = model_dir(cfg) / "fix"
    spec  = fix_spec(model, cfg)
    build = cfg.get("build")
    ok    = True

    def status(name):
        p = fix / name
        if not p.exists():
            return "MISSING"
        tp = template_file(model, name)
        if name in spec["template"] and tp is not None:
            same = (_norm(p.read_text())
                    == _norm(render_template(tp.read_text(), build)))
            return "ok (same as template)" if same else "ok (edited)"
        return "ok"

    print(f"\nfix/ check: M{cfg['project_id']} ({model})  {fix}")
    print("\n  Required (a step or the run setup stops without them):")
    for n in spec["required"]:
        s = status(n)
        print(f"    {s:22s} {n}")
        ok &= s != "MISSING"
    print("\n  Expected (setup_run skips a missing one with a NOTE; "
          "param.nml decides if it is needed):")
    for n in spec["expected"]:
        print(f"    {status(n):22s} {n}")
    print("\n  Made by a step (absent until the step has run):")
    for n, step in spec["generated"].items():
        s = "present" if (fix / n).exists() else "not yet"
        print(f"    {s:22s} {n}   ({step})")
    if any(template_file(model, n) for n in spec["template"]):
        print("\n  Template files (starting points from "
              f"templates/{model}/fix/) must be reviewed for every project.")
    warns = _consistency(model, cfg, fix)
    if warns:
        print("\n  Consistency warnings:")
        for w in warns:
            print(f"    - {w}")
    print("\n  Mesh element orientation:")
    from coho.core.mesh_check import check_mesh, print_mesh_errors
    errors = check_mesh(fix)
    if errors:
        print_mesh_errors(errors)
    print(f"\n  {'OK: all required files present.' if ok else 'MISSING required files.'}")
    print(f"  {'Mesh: INVALID.' if errors else 'Mesh: ok.'}\n")
    return ok and not errors


TEMPLATE_MACHINE = "hercules"      # the machine the templates are written for


def _machine_adapter(machine: str):
    """A function text -> text that turns a template written for Hercules
    into one for `machine` (partition, cluster / QOS lines, cores per node,
    executable names, conda base, build machine and toolchains). None when
    machine is the template machine."""
    if not machine or machine == TEMPLATE_MACHINE:
        return None
    import math
    from coho.build.recipe import load_machine
    from coho.core.site import load_site
    src = load_site({"machine": TEMPLATE_MACHINE})
    dst = load_site({"machine": machine})
    prof = load_machine(machine)
    tmap = prof.get("template_toolchains") or {}
    cpn = int(dst["cores_per_node"])
    part0, part = src["slurm"]["partition"], dst["slurm"]["partition"]
    tag0 = str(src.get("exe_tag") or "HERCULES")
    tag = str(dst.get("exe_tag") or machine.upper())
    extra = []
    if dst["slurm"].get("clusters"):
        extra.append(f"#SBATCH --clusters={dst['slurm']['clusters']}")
    if dst["slurm"].get("qos"):
        extra.append(f"#SBATCH --qos={dst['slurm']['qos']}")

    def adapt(text: str, name: str) -> str:
        text = text.replace(f"pschism_{tag0}", f"pschism_{tag}")
        if name == "build.yaml":
            text = re.sub(r"(?m)^(  machine:\s*)\S+", rf"\g<1>{machine}", text)
            for a, b in tmap.items():
                text = re.sub(rf"(?m)^(\s*toolchain:\s*){re.escape(a)}\b",
                              rf"\g<1>{b}", text)
        if name == "project.yaml":
            text = re.sub(rf"(?m)^(  partition:\s*){re.escape(part0)}\b",
                          rf"\g<1>{part}", text)
            # windfall (lowest priority) suits Hercules plot jobs, not a busy
            # Gaea: use the site's QOS
            if dst["slurm"].get("qos"):
                text = re.sub(r"(?m)^(\s*\w+_qos:\s*)windfall\b",
                              rf"\g<1>{dst['slurm']['qos']}", text)
        if name == "envs.yaml" and dst.get("conda_base"):
            text = re.sub(r"(?m)^conda_base:.*$",
                          f"conda_base: {dst['conda_base']}", text)
        if name.startswith("run_"):
            text = re.sub(rf"(?m)^(#SBATCH (?:--partition=|-p ))"
                          rf"{re.escape(part0)}\b", rf"\g<1>{part}", text)
            m = re.search(r"(?m)^#SBATCH -n (\d+)", text)
            if m:
                n_nodes = math.ceil(int(m.group(1)) / cpn)
                text = re.sub(r"(?m)^#SBATCH -N \d+", f"#SBATCH -N {n_nodes}",
                              text)
            text = re.sub(r"\d+ cores per Hercules node",
                          f"{cpn} cores per {dst['name']} node", text)
            env = [str(x) for x in (dst.get("job_env") or [])]
            if env and not any(e in text for e in env):
                text = re.sub(r"(?m)^(ulimit -s unlimited.*)$",
                              lambda mm: mm.group(1) + "\n" + "\n".join(env),
                              text, count=1)
            if extra:
                # the site's cluster / QOS replace the template's (e.g. a
                # Hercules --qos=windfall would keep a Gaea run at the lowest
                # priority)
                text = re.sub(r"(?m)^#SBATCH (?:--qos[= ]|-q |--clusters[= ]|-M ).*\n?",
                              "", text)
                text = re.sub(rf"(?m)^(#SBATCH (?:--partition=|-p ){re.escape(part)}.*)$",
                              lambda mm: mm.group(1) + "\n" + "\n".join(extra),
                              text, count=1)
        return text
    return adapt


def new_project(model: str, pid: str, root: Path,
                machine: str = None) -> Path:
    """Create <root>/M{pid}/config and /fix from the model's templates,
    adapted to `machine` (machine profile name; default the templates'
    Hercules)."""
    adapt = _machine_adapter(machine)
    if model not in MODELS:
        print(f"ERROR: --model must be one of {', '.join(MODELS)}")
        sys.exit(1)
    from coho.orchestrator import PROJECT_ID_RE
    if not re.fullmatch(PROJECT_ID_RE, str(pid)):
        print(f"ERROR: --id must be two digits plus an optional variant suffix "
              f"(e.g. 24A), got {pid!r}")
        sys.exit(1)
    src_cfg = TEMPLATES_DIR / model / "config"
    if not src_cfg.is_dir():
        print(f"ERROR: templates not found: {src_cfg}\n"
              "  --new-project needs the repository checkout "
              "(pip install -e).")
        sys.exit(1)
    root  = Path(root).resolve()
    mdir  = root / f"M{pid}"
    cfgd  = mdir / "config"
    if cfgd.exists() and any(cfgd.iterdir()):
        print(f"ERROR: {cfgd} already exists and is not empty.")
        sys.exit(1)
    cfgd.mkdir(parents=True, exist_ok=True)

    for f in sorted(src_cfg.glob("*.yaml")):
        text = f.read_text()
        if f.name == "project.yaml":
            text = re.sub(r'(?m)^project_id:.*$', f'project_id: "{pid}"', text)
            text = re.sub(r'(?m)^project_dir:.*$', f"project_dir: {root}", text)
        if f.name == "build.yaml":
            text = re.sub(r'(?m)^  source_root:.*$',
                          f"  source_root: {root / 'src'}", text)
        if adapt:
            text = adapt(text, f.name)
        (cfgd / f.name).write_text(text)
        print(f"  Wrote {cfgd / f.name}")

    fixd = mdir / "fix"
    fixd.mkdir(parents=True, exist_ok=True)
    build = None
    if (cfgd / "build.yaml").exists():
        import yaml
        build = (yaml.safe_load((cfgd / "build.yaml").read_text()) or {}).get(
            "build")
    for name in TEMPLATE_FILES[model]:
        src = template_file(model, name)
        if src is None or (fixd / name).exists():
            continue
        text = render_template(src.read_text(), build)
        if adapt:
            text = adapt(text, name)
        (fixd / name).write_text(text)
        print(f"  Copied template {fixd / name}")

    print(f"""
  Project M{pid} ({model}, machine {machine or TEMPLATE_MACHINE}) created under {root}

  Next steps
    1. Edit {cfgd}/project.yaml, domain.yaml, modelsetup.yaml and
       steps.yaml (dates, grouping, domain box, SLURM account, vertical
       grid, steps to enable).
    2. Put your mesh in {fixd}  (hgrid.gr3, hgrid.ll; vgrid.in and
       partition.prop too unless gen_vgrid / gen_partition make them) and
       review the template files copied there.
    3. coho --check-fix --config {cfgd}
    4. coho --init --config {cfgd}
    5. coho --run --phase all --config {cfgd}   (builds the executables first)
""")
    return mdir
