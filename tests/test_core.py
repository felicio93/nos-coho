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
