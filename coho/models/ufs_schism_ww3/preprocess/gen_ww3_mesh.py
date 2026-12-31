"""
models/ufs_schism_ww3/preprocess/gen_ww3_mesh.py
================================================
Make the mesh-dependent WW3 files from the SCHISM mesh (once per project).

  fix/hgrid.ll -> fix/mesh.msh          gmsh 2.0, same node numbering as
                                        the hgrid; triangles in hgrid order,
                                        each quad split into two triangles
  mesh.msh + ww3_grid.nml -> ww3_grid   fix/mod_def.ww3, fix/ST4TABUHF2.bin and
                                        scrip.nc (node-centred cells)
  scrip.nc -> ESMF_Scrip2Unstruct       fix/ww3_ESMFmesh.nc

Why the numbering matters: WW3 reads mesh.msh and numbers its nodes in file
order, and the UFS WW3 cap takes element i of ww3_ESMFmesh.nc to be WW3 node
i.  The SCHISM cap numbers its nodes as in hgrid.gr3.  The three files must
therefore keep the hgrid order.  WW3 silently drops nodes that no triangle
uses and renumbers the rest, so a mesh with such nodes is refused.

Quads: WW3 reads triangles only. The coupling is node-based (elements never
enter it), so each SCHISM quad becomes two triangles in mesh.msh, split along
its shorter diagonal (lengths in metres-like units: dlon * cos(lat), dlat), both
counter-clockwise like the quad; SCHISM keeps its quads. The triangles of
mesh.msh are also checked in single precision, as WW3 stores the node
coordinates: a triangle whose area is not positive in 4-byte reals makes
ww3_grid abort ("AREA SMALLER ZERO IN PDLIB").

Files already in fix/ are kept (and checked), never overwritten: a project may
bring its own mesh.msh or the whole set.  Missing ones are made:

  mesh.msh missing, the others present  -> error (cannot be matched)
  mesh.msh present, others missing      -> ww3_grid + ESMF step only
  nothing present                       -> all of it

The ww3_grid and ESMF_Scrip2Unstruct steps run in one SLURM job in
M{ID}/ww3_mesh/ with the model's own build (ww3_grid is installed from the
UFS build, so its switches match the model's: mod_def.ww3 must be made by a
ww3_grid built with the same switches).

Sentinel: M{ID}/ww3_mesh/gen_ww3_mesh.done (hash of the inputs).
"""

import hashlib
import os
import sys
from pathlib import Path

from coho.core.config import model_dir

PRODUCTS = ["mod_def.ww3", "ST4TABUHF2.bin", "ww3_ESMFmesh.nc"]
TOL = 1e-6          # degrees / metres: hgrid text vs the 10-decimal msh


# =============================================================================
# hgrid -> mesh.msh
# =============================================================================

def _read_header(f, path):
    f.readline()                                    # title
    try:
        ne, np_ = (int(v) for v in f.readline().split()[:2])
    except ValueError:
        sys.exit(f"ERROR: {path}: line 2 is not 'ne np'")
    return ne, np_


def split_quad(q, lon, lat):
    """The two counter-clockwise triangles of quad q = (n1, n2, n3, n4)
    (1-based node ids, counter-clockwise), split along the shorter diagonal.
    lon/lat are indexable by node id."""
    import math
    n1, n2, n3, n4 = q

    def dist2(a, b):
        dx = (lon[a] - lon[b] + 180.0) % 360.0 - 180.0
        dx *= math.cos(math.radians(0.5 * (lat[a] + lat[b])))
        dy = lat[a] - lat[b]
        return dx * dx + dy * dy

    if dist2(n1, n3) <= dist2(n2, n4):
        return [(n1, n2, n3), (n1, n3, n4)]
    return [(n1, n2, n4), (n2, n3, n4)]


def _element_triangles(p, hgrid, i, lon, lat):
    """The triangle(s) of hgrid element line p (element i)."""
    if int(p[0]) != i:
        sys.exit(f"ERROR: {hgrid}: element {i} has id {p[0]}")
    n = int(p[1])
    if n == 3:
        return [tuple(int(v) for v in p[2:5])]
    if n == 4:
        return split_quad(tuple(int(v) for v in p[2:6]), lon, lat)
    sys.exit(f"ERROR: {hgrid}: element {i} has {n} nodes")


def read_depth_override(path) -> dict:
    """{node id (1-based): depth (m, positive down)} of a ww3_depth_override
    CSV with columns node,depth (a header line is allowed)."""
    out = {}
    if not path:
        return out
    for k, line in enumerate(Path(path).read_text().splitlines(), start=1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        a = [v.strip() for v in s.split(",")]
        try:
            out[int(a[0])] = float(a[1])
        except (ValueError, IndexError):
            if k == 1:                   # header
                continue
            sys.exit(f"ERROR: {path} line {k}: expected 'node,depth', got {s!r}")
    return out


def depth_override_path(cfg: dict, fix: Path):
    """The ww3_depth_override file of the project, or None. A relative path is
    taken from fix/."""
    v = cfg.get("ww3_depth_override")
    if not v:
        return None
    p = Path(str(v))
    p = p if p.is_absolute() else fix / p
    if not p.exists():
        sys.exit(f"ERROR: ww3_depth_override {p} not found")
    return p


def hgrid_to_msh(hgrid: Path, msh: Path, override: dict = None):
    """Write the gmsh 2.0 version of an hgrid, triangles only.

    Same layout as the file used for the validated M14 run: nodes
    `id  lon  lat  depth`, elements `id  2  3  0  id  0  n1  n2  n3`, no
    boundary elements, no newline after $EndElements.  Depth stays positive
    down (ww3_grid.nml has UNST%SF = -1).  Quads are split in two triangles
    (split_quad).  override {node: depth} replaces the hgrid depth of those
    nodes in WW3's mesh only (ww3_depth_override; SCHISM keeps the hgrid).
    Returns (np, triangles written, quads split).
    """
    override = override or {}
    with open(hgrid) as f:
        ne, np_ = _read_header(f, hgrid)
        lon, lat = [0.0] * (np_ + 1), [0.0] * (np_ + 1)
        node_lines = []
        for i in range(1, np_ + 1):
            p = f.readline().split()
            if int(p[0]) != i:
                sys.exit(f"ERROR: {hgrid}: node {i} has id {p[0]} "
                         f"(ids must be 1..np in order)")
            lon[i], lat[i] = float(p[1]), float(p[2])
            dep = override.get(i, float(p[3]))
            node_lines.append(f"{i}  {lon[i]:.10f}  {lat[i]:.10f}  "
                              f"{dep:.10f}\n")
        tris, nquad = [], 0
        for i in range(1, ne + 1):
            t = _element_triangles(f.readline().split(), hgrid, i, lon, lat)
            nquad += len(t) == 2
            tris.extend(t)
    with open(msh, "w") as out:
        out.write(f"$MeshFormat\n2 0 8\n$EndMeshFormat\n$Nodes\n{np_}\n")
        out.writelines(node_lines)
        out.write(f"$EndNodes\n$Elements\n{len(tris)}\n")
        out.writelines(f"{k}  2  3  0  {k}  0  {a}  {b}  {c}\n"
                       for k, (a, b, c) in enumerate(tris, start=1))
        out.write("$EndElements")
    return np_, len(tris), nquad


def _area32(tris, x, y):
    """Twice the signed areas of triangles (n, 3) of 1-based node ids in
    4-byte reals (as WW3 holds the node coordinates); > 0 counter-clockwise."""
    a, b, c = tris[:, 0], tris[:, 1], tris[:, 2]
    return (x[b] - x[a]) * (y[c] - y[a]) - (y[b] - y[a]) * (x[c] - x[a])


def check_msh(hgrid: Path, msh: Path, override: dict = None) -> list:
    """Compare mesh.msh with the hgrid (and the ww3_depth_override depths);
    returns a list of problems."""
    errs = []
    override = override or {}
    with open(hgrid) as g, open(msh) as m:
        ne, np_ = _read_header(g, hgrid)
        if [m.readline().strip() for _ in range(5)][:4] != [
                "$MeshFormat", "2 0 8", "$EndMeshFormat", "$Nodes"]:
            return [f"{msh}: not a gmsh 2.0 ASCII file"]
        m.seek(0)
        for _ in range(4):
            m.readline()
        n_msh = int(m.readline())
        if n_msh != np_:
            return [f"{msh} has {n_msh} nodes, the hgrid {np_}"]
        import numpy as np
        lon, lat = [0.0] * (np_ + 1), [0.0] * (np_ + 1)
        bad = 0
        for i in range(1, np_ + 1):
            a, b = g.readline().split(), m.readline().split()
            lon[i], lat[i] = float(a[1]), float(a[2])
            want = (float(a[1]), float(a[2]), override.get(i, float(a[3])))
            if (int(a[0]) != i or int(b[0]) != i
                    or any(abs(w - float(b[k])) > TOL
                           for w, k in zip(want, (1, 2, 3)))):
                bad += 1
                if bad <= 3:
                    errs.append(f"node {i}: hgrid {a[1:4]} vs msh {b[1:4]}")
        if bad:
            errs.append(f"{bad} node(s) differ between {hgrid.name} and "
                        f"{msh.name}")
        lon32 = np.asarray(lon, dtype=np.float32)
        lat32 = np.asarray(lat, dtype=np.float32)
        if m.readline().strip() != "$EndNodes" or \
                m.readline().strip() != "$Elements":
            return errs + [f"{msh}: bad $EndNodes/$Elements"]
        n_tri = int(m.readline())
        used = bytearray(np_ + 1)
        bad = k = 0
        tris, src = [], []
        for i in range(1, ne + 1):
            a = g.readline().split()
            for tri in _element_triangles(a, hgrid, i, lon, lat):
                k += 1
                if k > n_tri:
                    return errs + [f"{msh} has {n_tri} triangles, fewer than "
                                   f"the hgrid's triangles and split quads"]
                b = m.readline().split()
                if (len(b) != 9 or int(b[1]) != 2
                        or tuple(int(v) for v in b[6:9]) != tri):
                    bad += 1
                    if bad <= 3:
                        errs.append(f"element {i}: hgrid {a} -> {tri} vs "
                                    f"msh {b}")
                tris.append(tri)
                src.append(i)
                for v in tri:
                    used[v] = 1
        if k != n_tri:
            errs.append(f"{msh} has {n_tri} triangles, the hgrid gives {k}")
        if bad:
            errs.append(f"{bad} triangle(s) differ from the hgrid (quads are "
                        f"split along the shorter diagonal)")
        area = _area32(np.asarray(tris, dtype=np.int64), lon32, lat32)
        bad_t = np.flatnonzero(area <= 0.0)
        degen = int(bad_t.size)
        for t in bad_t[:3]:
            errs.append(f"msh triangle {t + 1} {tris[t]} (hgrid element "
                        f"{src[t]}) has no positive area in single precision")
        if degen:
            errs.append(f"{degen} triangle(s) collapse in single precision: "
                        f"ww3_grid would abort with AREA SMALLER ZERO IN "
                        f"PDLIB; move the nodes apart in the mesh")
        orphans = np_ - sum(used[1:])
        if orphans:
            errs.append(f"{orphans} node(s) are in no triangle: WW3 would "
                        f"drop and renumber them, breaking the match with "
                        f"SCHISM node numbers")
    return errs


def check_esmf_mesh(path: Path, msh: Path) -> list:
    """The ESMF mesh must have one element per mesh.msh node, centred on it."""
    import netCDF4 as nc4
    import numpy as np
    with open(msh) as m:
        for _ in range(4):
            m.readline()
        n = int(m.readline())
        xy = np.empty((n, 2))
        for i in range(n):
            p = m.readline().split()
            xy[i] = (float(p[1]), float(p[2]))
    with nc4.Dataset(str(path)) as ds:
        ne = len(ds.dimensions["elementCount"])
        if ne != n:
            return [f"{path.name}: {ne} elements, mesh.msh has {n} nodes"]
        c = np.asarray(ds.variables["centerCoords"][:])
    dx = np.abs((c[:, 0] - xy[:, 0] + 180.0) % 360.0 - 180.0)
    dy = np.abs(c[:, 1] - xy[:, 1])
    worst = float(max(dx.max(), dy.max()))
    if worst > 1e-4:
        k = int(np.argmax(np.maximum(dx, dy)))
        return [f"{path.name}: element {k + 1} is centred {worst:.3g} deg "
                f"from mesh.msh node {k + 1} (the order differs)"]
    return []


# =============================================================================
# the step
# =============================================================================

def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def input_hash(fix: Path, exe: Path, override=None) -> str:
    files = [fix / "hgrid.ll", fix / "ww3_grid.nml", fix / "namelists.nml", exe]
    if override:
        files.append(Path(override))
    return hashlib.sha256("|".join(_sha(p) for p in files).encode()).hexdigest()


def esmf_prefix_snippet() -> str:
    """Shell lines that set ESMF_S2U (the ESMF of the loaded UFS modulefile)."""
    return (
        'ESMF_S2U=$(command -v ESMF_Scrip2Unstruct || true)\n'
        'if [ -z "$ESMF_S2U" ] && [ -n "$ESMFMKFILE" ]; then\n'
        '  ESMF_S2U="$(dirname "$(dirname "$ESMFMKFILE")")/bin/'
        'ESMF_Scrip2Unstruct"\n'
        'fi\n'
        '[ -x "$ESMF_S2U" ] || { echo "ERROR: ESMF_Scrip2Unstruct not found '
        '(ESMFMKFILE=$ESMFMKFILE)"; exit 1; }\n'
        'echo "ESMF_Scrip2Unstruct: $ESMF_S2U"')


def run_gen_ww3_mesh(cfg: dict, config_dir: Path):
    from coho.core.slurm import (DEFAULT_ACCOUNT, DEFAULT_MAIL_USER,
                                     DEFAULT_PARTITION, SlurmSubmitter,
                                     wait_for_slurm_jobs)
    from coho.core.templating import ufs_module_name

    mdir, pid = model_dir(cfg), cfg["project_id"]
    fix, work = mdir / "fix", mdir / "ww3_mesh"
    sentinel  = work / "gen_ww3_mesh.done"
    msh       = fix / "mesh.msh"
    print("  gen_ww3_mesh: the WW3 mesh files from fix/hgrid.ll")

    for name in ("hgrid.ll", "ww3_grid.nml", "namelists.nml"):
        if not (fix / name).exists():
            sys.exit(f"ERROR: fix/{name} is missing (hgrid.ll is the mesh; "
                     f"the other two are in templates/ufs_schism_ww3/fix/).")

    ovr_path = depth_override_path(cfg, fix)
    override = read_depth_override(ovr_path)
    if override:
        bad = [n for n in override if n < 1]
        if bad:
            sys.exit(f"ERROR: {ovr_path}: node ids must be >= 1 ({bad[:5]})")
        dv = list(override.values())
        print(f"  ww3_depth_override {ovr_path.name}: {len(override)} node(s) get their own WW3 "
              f"depth ({min(dv):g} .. {max(dv):g} m); SCHISM keeps hgrid.gr3")
    present = {n: (fix / n).exists() for n in PRODUCTS}
    if not msh.exists():
        if any(present.values()):
            sys.exit("ERROR: fix/ has " + ", ".join(
                n for n in PRODUCTS if present[n]) + " but no mesh.msh: "
                "they cannot be checked against the mesh. Add the mesh.msh "
                "they were made from, or remove them to make all again.")
        print("  fix/mesh.msh not found: converting hgrid.ll ...")
        np_, ntri, nquad = hgrid_to_msh(fix / "hgrid.ll", msh, override)
        print(f"  Wrote {msh}  (nodes={np_}, triangles={ntri}"
              + (f", of which {2 * nquad} from {nquad} split quads)"
                 if nquad else ")"))
    else:
        print("  fix/mesh.msh exists: kept.")
    errs = check_msh(fix / "hgrid.ll", msh, override)
    if errs:
        print("  ERROR: mesh.msh does not match hgrid.ll" + (" and ww3_depth_override" if override else "")
              + (": if ww3_depth_override changed, move fix/mesh.msh and the WW3 files "
                 "(mod_def.ww3, ST4TABUHF2.bin, ww3_ESMFmesh.nc) aside to make them again"
                 if override else ":"))
        for e in errs:
            print(f"    - {e}")
        sys.exit(1)
    print("  mesh.msh matches hgrid.ll (same node numbering, triangles with "
          "quads split, every node used, no triangle collapses in single "
          "precision).")

    if all(present.values()):
        errs = check_esmf_mesh(fix / "ww3_ESMFmesh.nc", msh)
        if errs:
            sys.exit("ERROR: " + "; ".join(errs))
        print("  mod_def.ww3, ST4TABUHF2.bin and ww3_ESMFmesh.nc exist: kept "
              "(ESMF mesh matches mesh.msh).")
        return

    exe = mdir / "bin" / (cfg.get("executables") or {}).get("ww3_grid",
                                                            "ww3_grid")
    if not exe.exists():
        sys.exit(f"ERROR: {exe} not found. It is installed by the UFS build "
                 f"(build.yaml install_tools: [ww3_ounp, ww3_grid]); run "
                 f"--phase build.")
    new_hash = input_hash(fix, exe, ovr_path)
    if sentinel.exists() and sentinel.read_text().strip() == new_hash \
            and all((fix / n).exists() for n in PRODUCTS):
        print("  gen_ww3_mesh: complete for these inputs. Skipping.")
        return

    work.mkdir(parents=True, exist_ok=True)
    for stale in PRODUCTS + ["scrip.nc"]:
        (work / stale).unlink(missing_ok=True)
    sentinel.unlink(missing_ok=True)
    for name in ("mesh.msh", "namelists.nml"):      # inputs of ww3_grid
        link = work / name
        link.unlink(missing_ok=True)
        link.symlink_to(fix / name)
    (work / "ww3_grid.nml").write_text((fix / "ww3_grid.nml").read_text())

    logdir = mdir / "logs"
    logdir.mkdir(parents=True, exist_ok=True)
    slurm = cfg.get("slurm", {})
    subs = {
        "ACCOUNT":    slurm.get("account", DEFAULT_ACCOUNT),
        "PARTITION":  slurm.get("partition", DEFAULT_PARTITION),
        "MAILUSER":   slurm.get("mail_user", DEFAULT_MAIL_USER),
        "WORKDIR":    str(work),
        "JOBNAME":    f"ww3mesh_M{pid}",
        "MEM":        slurm.get("gen_ww3_mesh_mem", "64G"),
        "WALLTIME":   slurm.get("gen_ww3_mesh_walltime", "01:00:00"),
        "LOGDIR":     str(logdir),
        "BIN_DIR":    str(mdir / "bin"),
        "UFS_MODULE": ufs_module_name(cfg),
        "GRID_EXE":   str(exe),
        "ESMF_LINES": esmf_prefix_snippet(),
    }
    submitter = SlurmSubmitter(Path(__file__).resolve().parent.parent
                               / "templates" / "slurm")
    out = submitter.render_and_submit("gen_ww3_mesh.sbatch", subs,
                                      logdir / "gen_ww3_mesh.sbatch")
    jobid = SlurmSubmitter.parse_jobid(out)
    print(f"  Log: {logdir}/gen_ww3_mesh.out")
    wait_for_slurm_jobs([jobid], label="gen_ww3_mesh job",
                        tag="[gen_ww3_mesh]", next_step="the checks")

    for n in PRODUCTS + ["scrip.nc"]:
        if not (work / n).exists() or (work / n).stat().st_size == 0:
            sys.exit(f"ERROR: the job did not make {work / n}; see "
                     f"{logdir}/gen_ww3_mesh.out and {work}/ww3_grid.out")
    errs = check_esmf_mesh(work / "ww3_ESMFmesh.nc", msh)
    if errs:
        sys.exit("ERROR: " + "; ".join(errs))
    for n in PRODUCTS:
        os.replace(work / n, fix / n)
    sentinel.write_text(new_hash + "\n")
    print("  gen_ww3_mesh complete: " + ", ".join(
        f"fix/{n}" for n in PRODUCTS) + "  (scrip.nc stays in ww3_mesh/)")
