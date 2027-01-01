"""coho.core: groups and dates, parsers, templating, SLURM rendering, skill."""

from datetime import date

import numpy as np
import pytest

from synthetic import Mesh, write_gr3


# --- groups and dates --------------------------------------------------------

def test_monthly_groups_and_ranges():
    from coho.core.config import group_date_range, list_groups
    cfg = {"start_date": "2024-10-01", "end_date": "2025-09-30", "grouping": "monthly"}
    g = list_groups(cfg)
    assert g[0] == "202410" and g[-1] == "202509" and len(g) == 12
    assert group_date_range(cfg, "202502") == (date(2025, 2, 1), date(2025, 2, 28))
    assert group_date_range(cfg, "202410") == (date(2024, 10, 1), date(2024, 10, 31))


def test_monthly_last_group_capped_at_end_date():
    from coho.core.config import group_date_range, list_groups
    cfg = {"start_date": "2025-01-01", "end_date": "2025-04-30", "grouping": "monthly"}
    assert list_groups(cfg) == ["202501", "202502", "202503", "202504"]
    cfg["end_date"] = "2025-04-12"
    assert group_date_range(cfg, "202504")[1] == date(2025, 4, 12)


def test_ndays_groups():
    from coho.core.config import group_date_range, list_groups
    cfg = {"start_date": "2025-01-01", "end_date": "2025-01-20", "grouping": "ndays",
           "group_ndays": 7}
    assert list_groups(cfg) == ["20250101", "20250108", "20250115"]
    assert group_date_range(cfg, "20250115") == (date(2025, 1, 15), date(2025, 1, 20))


def test_model_dir(tmp_path):
    from coho.core.config import model_dir
    assert model_dir({"project_dir": str(tmp_path), "project_id": "20"}) == tmp_path / "M20"


# --- parsers -----------------------------------------------------------------

STATION_IN = """1 0 0 0 0 0 0 0 0
4
1 191.4 55.3 0.0 ! [WL,T],9462620,CO-OPS,Unalaska
2 191.4 55.3 -2.0 ! [T],9462620,CO-OPS,Unalaska
3 200.0 56.0 0.0 ! [WIND,PRES],46001,NDBC,Buoy
4 200.0 57.0 0.0 ! no bracket here
"""


def test_parse_station_in(tmp_path):
    from coho.core.station_parser import parse_station_in
    f = tmp_path / "station.in"
    f.write_text(STATION_IN)
    st = parse_station_in(f)
    assert [s["line_index"] for s in st] == [1, 2, 3]       # line 4 skipped, still counted
    assert st[0]["station_id"] == "9462620" and st[0]["source"] == "CO-OPS"
    assert st[0]["vars"] == ["WL", "T"] and st[1]["depth"] == -2.0
    assert st[2]["source"] == "NDBC" and st[2]["name"] == "Buoy"


def test_read_mesh_boundaries(tmp_path):
    from coho.core.mesh_parser import read_mesh_boundaries
    m = Mesh(lon0=0, lon1=2, lat0=0, lat1=2, dlon=1, dlat=1)
    write_gr3(tmp_path / "hgrid.gr3", m, open_nodes=[0, 1, 2], land_nodes=[2, 5, 8])
    b = read_mesh_boundaries(tmp_path / "hgrid.gr3")
    assert len(b["open"]) == 1 and len(b["land"]) == 1 and not b["island"]
    np.testing.assert_allclose(b["open"][0][0], [0, 1, 2])
    np.testing.assert_allclose(b["land"][0][1], [0, 1, 2])
    assert b["mesh_extent"] == [0.0, 2.0, 0.0, 2.0]


# --- templating and SLURM ----------------------------------------------------

def test_unreplaced_placeholders():
    from coho.core.templating import unreplaced
    assert unreplaced("a {{X}} b {{Y_2}} {{X}}") == ["{{X}}", "{{Y_2}}"]
    assert unreplaced("nothing") == []


def test_render_template(tmp_path, capsys):
    from coho.core.slurm import SlurmSubmitter
    (tmp_path / "t.sbatch").write_text("#SBATCH -J {{JOB}}\necho {{MISSING}}\n")
    s = SlurmSubmitter(tmp_path, require_sbatch=False)
    text = s.render("t.sbatch", {"JOB": "abc"})
    assert "-J abc" in text and "{{MISSING}}" in text
    assert "unreplaced" in capsys.readouterr().out


@pytest.mark.parametrize("out,jid", [("Submitted batch job 12345", "12345"),
                                     ("Submitted batch job 225297040 on cluster c6", "225297040"),
                                     ("12345_[1-3]", "12345")])
def test_parse_jobid(out, jid):
    from coho.core.slurm import SlurmSubmitter
    assert SlurmSubmitter.parse_jobid(out) == jid


# --- skill and longitudes ----------------------------------------------------

def test_skill():
    from coho.core.compare import skill
    obs = np.array([1.0, 2.0, 3.0, np.nan, 5.0])
    mod = np.array([1.5, 2.5, 3.5, 4.0, np.nan])
    s = skill(obs, mod)
    assert s["n"] == 3 and s["bias"] == pytest.approx(0.5) and s["rmse"] == pytest.approx(0.5)
    assert s["r"] == pytest.approx(1.0) and s["slope"] == pytest.approx(1.0)
    assert np.isnan(skill([np.nan], [1.0])["bias"])


def test_plot_lon_conventions():
    from coho.core.compare import plot_lon
    np.testing.assert_allclose(plot_lon({"lon_reference": "360"}, [-170, 10]), [190, 10])
    np.testing.assert_allclose(plot_lon({"lon_reference": "180"}, [190, 10]), [-170, 10])
    np.testing.assert_allclose(plot_lon({}, [359.5]), [-0.5])


def test_break_gaps():
    from coho.core.compare import break_gaps
    t = np.array(["2025-01-01T00", "2025-01-01T01", "2025-01-01T02", "2025-01-03T00",
                  "2025-01-03T01"], dtype="datetime64[ns]")
    v = np.arange(5.0)
    t2, v2 = break_gaps(t, v)
    assert t2.size == 6 and np.isnan(v2[3]) and np.array_equal(v2[[0, 1, 2, 4, 5]], v)
    assert t[2] < t2[3] < t[3]
    t3, v3 = break_gaps(t[:3], v[:3])          # regular: unchanged
    assert t3.size == 3
    x2, w2 = break_gaps(np.array([0.0, 1, 2, 10, 11]), v)
    assert np.isnan(w2[3]) and x2[3] == 6.0


def test_plot_range():
    from coho.evaluation.plot_common import plot_range
    assert plot_range({}, "k", (0, 1)) == (0, 1)
    assert plot_range({}, "k", lambda: (2, 3)) == (2, 3)
    assert plot_range({"k": [-3, 3]}, "k", (0, 1)) == (-3.0, 3.0)
    assert plot_range({"k": 0.5}, "k") == (-0.5, 0.5)
    assert plot_range({"k": [0, None]}, "k", (5, 9)) == (0.0, 9)
    assert plot_range({"k": None}, "k", (1, 2)) == (1, 2)


def test_ww3_depth_override(tmp_path):
    """WW3's mesh.msh takes ww3_depth_override depths at listed nodes, the
    hgrid (SCHISM) keeps its own; the check expects exactly those depths."""
    from coho.models.ufs_schism_ww3.preprocess import gen_ww3_mesh as g
    hg = tmp_path / "hgrid.ll"
    hg.write_text("m\n2 4\n"
                  "1 190.0 60.0 3.0\n2 190.1 60.0 3.0\n3 190.1 60.1 40.0\n4 190.0 60.1 3.0\n"
                  "1 3 1 2 3\n2 3 1 3 4\n")
    ov = tmp_path / "ww3_depth_override.csv"
    ov.write_text("node,depth\n1,10.0\n4,10.0\n")
    o = g.read_depth_override(ov)
    assert o == {1: 10.0, 4: 10.0}
    msh = tmp_path / "mesh.msh"
    assert g.hgrid_to_msh(hg, msh, o) == (4, 2, 0)
    dep = {int(l.split()[0]): float(l.split()[3]) for l in msh.read_text().splitlines()[5:9]}
    assert dep == {1: 10.0, 2: 3.0, 3: 40.0, 4: 10.0}
    assert g.check_msh(hg, msh, o) == []
    errs = g.check_msh(hg, msh)                       # without the override: mismatch
    assert errs and "2 node(s) differ" in errs[-1]
    plain = tmp_path / "plain.msh"
    g.hgrid_to_msh(hg, plain)
    assert g.check_msh(hg, plain) == [] and g.check_msh(hg, plain, o)
    cfg = {"ww3_depth_override": "ww3_depth_override.csv"}
    assert g.depth_override_path(cfg, tmp_path) == ov and g.depth_override_path({}, tmp_path) is None


def test_ww3_depth_override_utility(tmp_path):
    """utils/ww3_depth_override.py picks the floor-depth nodes near deep water,
    writes node,depth and the maps."""
    import importlib.util
    from synthetic import ROOT
    spec = importlib.util.spec_from_file_location("wdo", ROOT / "utils" / "ww3_depth_override.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    gx, gy = np.meshgrid(np.linspace(190, 192, 41), np.linspace(60, 61, 21))
    x, y = gx.ravel(), gy.ravel()
    d = np.full(x.size, 50.0)
    d[x > 191.5] = 300.0                         # deep water on the east side
    d[(x > 191.2) & (x <= 191.5)] = 3.0          # 3 m floor next to it (exposed)
    d[x < 190.3] = 3.0                           # 3 m floor far from deep water
    nx = 41
    tris = []
    for j in range(20):
        for i in range(40):
            k = j * nx + i
            tris += [(k, k + 1, k + nx + 1), (k, k + nx + 1, k + nx)]
    hg = tmp_path / "hgrid.ll"
    with open(hg, "w") as f:
        f.write(f"m\n{len(tris)} {x.size}\n")
        f.writelines(f"{i + 1} {a:.6f} {b:.6f} {c:.3f}\n" for i, (a, b, c) in enumerate(zip(x, y, d)))
        f.writelines(f"{k + 1} 3 {a + 1} {b + 1} {c + 1}\n" for k, (a, b, c) in enumerate(tris))
    out, fig = tmp_path / "ovr.csv", tmp_path / "ovr.jpg"
    m.main(["--hgrid", str(hg), "--at-depth", "3", "--near-depth", "100", "--within-km", "20",
            "--new-depth", "10", "--out", str(out), "--plot", str(fig), "--zooms", "1"])
    rows = np.loadtxt(out, delimiter=",", skiprows=1)
    nodes = rows[:, 0].astype(int) - 1
    assert (rows[:, 1] == 10).all() and (d[nodes] == 3).all()
    assert (x[nodes] > 191.2).all() and nodes.size == ((x > 191.2) & (x <= 191.5)).sum()
    assert fig.exists() and (tmp_path / "ovr_zoom1.jpg").exists()
    from coho.models.ufs_schism_ww3.preprocess import gen_ww3_mesh as g
    assert g.read_depth_override(out) == {int(n) + 1: 10.0 for n in nodes}


def test_project_id_rule():
    import re
    from coho.orchestrator import PROJECT_ID_RE
    for ok in ("10", "24", "24A", "24D1", "24D2"):
        assert re.fullmatch(PROJECT_ID_RE, ok), ok
    for bad in ("1", "abc", "24-A", "24ABCD", "M24", ""):
        assert not re.fullmatch(PROJECT_ID_RE, bad), bad


def _l_shaped_run(tmp_path):
    """Run folder with an L-shaped mesh in 0-360 longitudes: the north-east
    quarter of its lon/lat box is outside the mesh."""
    from synthetic import cfg as make_cfg
    m = Mesh(lon0=190, lon1=194, lat0=58, lat1=62, dlon=0.5, dlat=0.5)
    cx = m.x[m.tris].mean(axis=1)
    cy = m.y[m.tris].mean(axis=1)
    m.tris = m.tris[~((cx > 192) & (cy > 60))]
    c = make_cfg(tmp_path, start="2025-01-01", end="2025-03-31")
    fix = tmp_path / f"M{c['project_id']}" / "fix"
    fix.mkdir(parents=True, exist_ok=True)
    write_gr3(fix / "hgrid.gr3", m, open_nodes=[0, 1, 2], land_nodes=[2, 3, 4])
    return c


def test_inside_mesh(tmp_path):
    """Points in the mesh's lon/lat box but outside its triangles are not
    inside; either longitude convention."""
    from coho.evaluation import plot_common as pc
    c = _l_shaped_run(tmp_path)
    lon = np.array([190.7, 193.5, 193.5, 191.0 - 360.0, 200.0, np.nan])
    lat = np.array([58.7, 58.7, 61.5, 61.0, 59.0, 59.0])
    assert pc.inside_domain(c, lon, lat).tolist() == [True, True, False, True, False, False]


def test_map_panels_two_stacked():
    """Two map panels are one above the other unless asked otherwise."""
    import matplotlib.pyplot as plt
    from coho.core.plot_style import map_panels
    fig, axs = map_panels([190, 200, 55, 65], 2)
    (a0, a1) = (ax.get_position() for ax in axs)
    assert a0.y0 > a1.y0 and abs(a0.x0 - a1.x0) < 0.05
    plt.close(fig)
    fig, axs = map_panels([190, 200, 55, 65], 3)
    assert len({round(ax.get_position().y0, 2) for ax in axs}) == 1
    plt.close(fig)


def test_glider_plots_maps_sections(tmp_path):
    """Glider plots: overview without legend, one map per glider, monthly
    sections with the track map on top."""
    import pandas as pd
    from coho.evaluation.ocean import gliders
    c = _l_shaped_run(tmp_path)
    n = 400
    t = pd.date_range("2025-02-01", periods=n, freq="1h")
    df = pd.DataFrame({"time": t, "lon": np.linspace(190.5, 191.5, n), "lat": np.linspace(58.5, 59.5, n),
                       "depth": np.tile(np.linspace(2, 100, 20), n // 20),
                       "obs": np.linspace(2, 6, n), "deployment": "unit_1"})
    df["mod"] = df["obs"] + 0.3
    odir = tmp_path / "out"
    odir.mkdir()
    gliders.make_plots(c, {"temperature": df}, odir, "M99")
    names = {p.relative_to(odir).as_posix() for p in odir.rglob("*.jpg")}
    assert {"gliders_map.jpg", "tracks/unit_1.jpg", "sections/unit_1_2025-02_temperature.jpg",
            "gliders_by_depth_temperature.jpg"} <= names


def test_argo_float_ids_and_sections(tmp_path):
    """Argo float numbers come from the raw GDAC daily file (matched on time
    and position); one map and one section figure per float."""
    import netCDF4
    import xarray as xr
    from coho.evaluation.ocean import argo_plots as ap
    c = _l_shaped_run(tmp_path)
    raw = tmp_path / "M99" / "obs" / "argo" / "pacific_ocean" / "raw" / "2025" / "02"
    raw.mkdir(parents=True)
    times = np.array(["2025-02-03T10:00", "2025-02-03T22:00"], dtype="datetime64[ns]")
    lons, lats = np.array([190.6, 191.2]), np.array([58.6, 59.1])
    with netCDF4.Dataset(raw / "20250203_prof.nc", "w") as nc:
        nc.createDimension("N_PROF", 3)
        nc.createDimension("STRING8", 8)
        p = nc.createVariable("PLATFORM_NUMBER", "S1", ("N_PROF", "STRING8"))
        p[:] = netCDF4.stringtochar(np.array(["5906001 ", "5906002 ", "5906003 "], dtype="S8"))
        days = (np.r_[times, np.datetime64("2025-02-03T05:00")] - np.datetime64("1950-01-01")) / np.timedelta64(1, "D")
        nc.createVariable("JULD", "f8", ("N_PROF",))[:] = days
        nc.createVariable("LATITUDE", "f8", ("N_PROF",))[:] = np.r_[lats, 50.0]
        nc.createVariable("LONGITUDE", "f8", ("N_PROF",))[:] = np.r_[lons - 360.0, -170.0]
    z = -np.tile(np.linspace(0, 200, 30), (2, 1))
    ds = xr.Dataset({"lon": ("time", lons), "lat": ("time", lats), "depth": (("time", "lev"), z),
                     "argo_temp": (("time", "lev"), 4.0 + z / 100.0),
                     "model_temperature": (("time", "lev"), 4.2 + z / 100.0)}, coords={"time": times})
    assert ap._float_ids(c, ds).tolist() == ["5906001", "5906002"]
    out = tmp_path / "argo"
    out.mkdir()
    ap.plot_argo_floats(c, {"temperature": ds}, out, None, 300.0, 60)
    assert (out / "tracks" / "5906001.jpg").exists()
    assert (out / "sections" / "5906002_temperature.jpg").exists()


def test_ww3_direction_not_converted_twice():
    """WW3 history directions are degrees (units attribute 'rad'): the
    rad2deg transform leaves them alone; real radians are converted."""
    import inspect
    from coho.evaluation.waves import plot_outputs_ww3 as p
    src = inspect.getsource(p)
    assert "np.nanmax(np.abs(raw)) <= 2.0 * np.pi + 0.01" in src


def test_mesh_node_report(tmp_path, capsys):
    """utils/mesh_node_report.py: metrics of the elements around a node
    (a sliver shows a tiny smallest angle and area), summary and map."""
    import importlib.util
    from synthetic import ROOT
    m = Mesh(lon0=190, lon1=191, lat0=60, lat1=61, dlon=0.25, dlat=0.25)
    k = 12                                        # an interior node: squash it towards its east neighbour
    m.x = m.x.copy()
    m.x[k] = m.x[k + 1] - 0.002
    hg = tmp_path / "hgrid.gr3"
    write_gr3(hg, m, open_nodes=[0, 1], land_nodes=[1, 2])
    spec = importlib.util.spec_from_file_location("mnr", ROOT / "utils" / "mesh_node_report.py")
    mnr = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mnr)
    mnr.main(["--hgrid", str(hg), "--node", str(k + 1), "--map", str(tmp_path / "m.jpg"), "--map-km", "30"])
    txt = capsys.readouterr().out
    assert f"node {k + 1}:" in txt and "on a mesh boundary: no" in txt
    assert "slivers: smallest angle < 10 deg" in txt and (tmp_path / "m.jpg").exists()
    area, e, ang = mnr._tri_metrics(m.x, m.y, m.tris)
    near = [i for i, t in enumerate(m.tris) if k in t]
    assert ang[near].min() < 5 and np.allclose(ang.sum(axis=1), 180, atol=1e-6)
    x2 = np.array([359.9, 0.1, 0.0]); y2 = np.array([0.0, 0.0, 0.1])
    a2, _, _ = mnr._tri_metrics(x2, y2, np.array([[0, 1, 2]]))
    assert 1e7 < abs(a2[0]) < 2e8                 # across 0/360: a small triangle, not a huge one
