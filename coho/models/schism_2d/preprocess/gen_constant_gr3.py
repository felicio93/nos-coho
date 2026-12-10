"""
models/schism_2d/preprocess/gen_constant_gr3.py
===============================================
Phase 0 (interactive) — write spatially constant property files into fix/.

The files and values come from `constant_gr3` in schism_2d.yaml, e.g.

    constant_gr3:
      manning.gr3: 0.025          # Manning's n (param.nml nchi = -1)
      windrot_geo2proj.gr3: 0.0   # wind rotation angle (read when nws = 2)
      tvd.prop: 1                 # element file (one value per element), e.g.
                                  # 1 = higher-order transport everywhere

Each file is fix/hgrid.gr3 with the node values replaced by the constant
(elements and boundaries copied). Files already in fix/ are never
overwritten: one with a different value is reported, so a hand-made
(spatially varying) file can take the place of the constant.

Afterwards the step checks fix/param.nml: every property file SCHISM will
read with those settings (shapiro.gr3 for ishapiro = -1 or 2, the friction
file of nchi, tvd.prop for itr_met >= 3, ...) must be in fix/ by now, or the
step stops and names the constant_gr3 entries to add. The nudging files are
left to gen_nudge_gr3.
"""

import re
import sys

from coho.core.config import model_dir


def _gr3_constant(path):
    """The single node value of a gr3 file, or None if values vary."""
    from coho.core.mesh_parser import read_nodes
    vals = read_nodes(path)[3]
    return float(vals[0]) if (vals == vals[0]).all() else None


def write_constant_gr3(hgrid, out, value: float):
    """Copy hgrid.gr3 to `out` with every node value set to `value`."""
    with open(hgrid) as src, open(out, "w") as dst:
        src.readline()
        header = src.readline()
        np_nodes = int(header.split()[1])
        dst.write(f"{out.name} constant {value}\n")
        dst.write(header)
        for _ in range(np_nodes):
            nid, x, y = src.readline().split()[:3]
            dst.write(f"{nid} {x} {y} {value}\n")
        for line in src:
            dst.write(line)


def _prop_constant(path):
    """The single value of a .prop file (element, value), or None."""
    import numpy as np
    v = np.loadtxt(path, usecols=1, ndmin=1)
    return float(v[0]) if v.size and (v == v[0]).all() else None


def write_constant_prop(hgrid, out, value: float):
    """An element property file (.prop): one 'element value' line per
    element of hgrid.gr3."""
    with open(hgrid) as src:
        src.readline()
        ne = int(src.readline().split()[0])
    v = int(value) if float(value).is_integer() else value
    with open(out, "w") as dst:
        dst.writelines(f"{i} {v}\n" for i in range(1, ne + 1))


# (file, condition on the param.nml values, why) as in SCHISM's schism_init.F90
_NEEDS = [
    ("shapiro.gr3",  lambda v: v.get("ishapiro") in (-1, 2),
     "ishapiro = -1 or 2 (strength for -1, max 0.5; coefficient in "
     "0.5*tanh(dt*grad*coef) for 2, STOFS-3D-Atlantic 100..1000)"),
    ("manning.gr3",  lambda v: v.get("nchi") == -1, "nchi = -1 (Manning's n)"),
    ("drag.gr3",     lambda v: v.get("nchi") == 0,  "nchi = 0 (drag coefficient)"),
    ("rough.gr3",    lambda v: v.get("nchi") == 1,  "nchi = 1 (bottom roughness, m)"),
    ("albedo.gr3",   lambda v: v.get("ihconsv", 0) != 0, "ihconsv /= 0 (heat budget)"),
    ("watertype.gr3", lambda v: v.get("ihconsv", 0) != 0, "ihconsv /= 0 (heat budget)"),
    ("diffmin.gr3",  lambda v: v.get("itur") in (3, 4, 5), "itur = 3, 4 or 5"),
    ("diffmax.gr3",  lambda v: v.get("itur") in (3, 4, 5), "itur = 3, 4 or 5"),
    ("windrot_geo2proj.gr3", lambda v: v.get("nws") == 2, "nws = 2 (sflux)"),
    ("tvd.prop",     lambda v: v.get("itr_met", 0) >= 3
                     and (v.get("ibc") == 0 or v.get("ibtp") == 1),
     "itr_met >= 3 (TVD/WENO) with tracers"),
    ("hdif.gr3",     lambda v: v.get("ihdif", 0) != 0, "ihdif /= 0"),
    ("windfactor.gr3", lambda v: v.get("iwindoff", 0) != 0, "iwindoff /= 0"),
]


def param_values(param):
    """Integer settings of a param.nml (name -> int; comments ignored)."""
    out = {}
    for line in open(param):
        m = re.match(r"\s*([A-Za-z_]\w*)\s*=\s*([-+]?\d+)\.?\s*(!|,|$)", line)
        if m:
            out[m.group(1).lower()] = int(m.group(2))
    return out


def required_files(param):
    """[(file, why)] that SCHISM reads with this param.nml."""
    v = param_values(param)
    return [(f, why) for f, cond, why in _NEEDS if cond(v)]


def check_required(fix) -> bool:
    """True when every property file param.nml asks for is in fix/."""
    param = fix / "param.nml"
    if not param.exists():
        return True
    missing = [(f, why) for f, why in required_files(param)
               if not (fix / f).exists()]
    if not missing:
        return True
    print("  ERROR: fix/param.nml needs these files, not in fix/ and not in "
          "constant_gr3:")
    for f, why in missing:
        print(f"    {f:22s} {why}")
    print("  Add them to constant_gr3 in modelsetup.yaml (or copy them into "
          "fix/) and run the step again.")
    return False


def run_gen_constant_gr3(cfg: dict):
    fix   = model_dir(cfg) / "fix"
    hgrid = fix / "hgrid.gr3"
    files = cfg.get("constant_gr3") or {}

    print(f"\n{'='*60}")
    print(f"  gen_constant_gr3 for M{cfg['project_id']}")
    print(f"{'='*60}")
    if not files:
        print("  constant_gr3 is empty in modelsetup.yaml; nothing to write.")
        if not check_required(fix):
            sys.exit(1)
        return
    if not hgrid.exists():
        print(f"ERROR: {hgrid} not found.")
        sys.exit(1)

    for name, value in files.items():
        value = float(value)
        out = fix / name
        prop = name.endswith(".prop")
        if out.exists():
            have = _prop_constant(out) if prop else _gr3_constant(out)
            if have is None:
                print(f"  fix/{name} exists with varying values, kept "
                      f"(constant_gr3 asks for {value}).")
            elif have != value:
                print(f"  WARNING: fix/{name} exists with value {have}, but "
                      f"constant_gr3 asks for {value}. Kept; move it away "
                      f"to regenerate.")
            else:
                print(f"  fix/{name} already has value {value}, kept.")
            continue
        (write_constant_prop if prop else write_constant_gr3)(hgrid, out, value)
        print(f"  Written: {out}  (value {value})")
    if not check_required(fix):
        sys.exit(1)
