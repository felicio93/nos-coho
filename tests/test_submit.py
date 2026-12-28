"""Submission logic with a fake sbatch: what is submitted, with which
manifest and dependency, and what is skipped when work is already done."""

import numpy as np
import pytest

import synthetic as syn


def _cfg(tmp_path, **kw):
    return syn.cfg(tmp_path, conda_base=str(tmp_path / "conda"), **kw)


def _outputs(c, groups=("202506", "202507"), fmt="new"):
    mesh = syn.Mesh(dlon=2.0, dlat=2.0)
    for g in groups:
        out = syn.outputs_dir(c, g)
        tt = syn.day_times(f"{g[:4]}-{g[4:]}-01", 12)
        syn.write_stack(out, 1, fmt, mesh, tt,
                        fields2d={"elevation": np.zeros((tt.size, mesh.x.size), "f4")},
                        fields3d={"zCoordinates": np.zeros((tt.size, mesh.x.size, 2), "f4"),
                                  "temperature": np.zeros((tt.size, mesh.x.size, 2), "f4")})
    return mesh


def _manifest(call):
    import re
    m = re.search(r"sed -n \"\$\{SLURM_ARRAY_TASK_ID\}p\" ([^\s)]+)", call["text"])
    return open(m.group(1)).read().split() if m else None


# --- cold pool ---------------------------------------------------------------

def test_cold_pool_array_then_analysis(tmp_path, fake_slurm):
    from coho.evaluation.ocean.submit_cold_pool import submit_cold_pool
    c = _cfg(tmp_path)
    jid = submit_cold_pool(c, tmp_path / "config")
    assert len(fake_slurm) == 2 and jid == "1002"
    assert _manifest(fake_slurm[0]) == ["202506", "202507"]
    assert "--array=1-2%" in fake_slurm[0]["text"]
    assert fake_slurm[1]["dependency"] == "afterok:1001"
    assert "-c 8" in fake_slurm[1]["text"]                         # cold_pool_workers default


def test_cold_pool_skips_done_groups_and_done_step(tmp_path, fake_slurm):
    from coho.evaluation.ocean.cold_pool import out_dir
    from coho.evaluation.ocean.submit_cold_pool import submit_cold_pool
    c = _cfg(tmp_path)
    g = out_dir(c) / "groups"
    g.mkdir(parents=True)
    (g / "bottom_temperature_202506.nc").touch()
    (g / "bottom_temperature_202507.empty").touch()
    submit_cold_pool(c, tmp_path / "config")
    assert len(fake_slurm) == 1 and fake_slurm[0]["dependency"] is None     # analysis only
    (out_dir(c) / "cold_pool.done").touch()
    assert submit_cold_pool(c, tmp_path / "config") == "" and len(fake_slurm) == 1


# --- tidal analysis ----------------------------------------------------------

def test_tides_chunks_and_stations_only(tmp_path, fake_slurm):
    pytest.importorskip("utide")
    from coho.evaluation.stations.submit_tidal_analysis import submit_tidal_analysis
    from coho.evaluation.stations.tidal_analysis import out_dir
    c = _cfg(tmp_path, tides_map_chunks=5)
    cdir = out_dir(c) / "chunks"
    cdir.mkdir(parents=True)
    (cdir / "tides_chunk_001.npz").touch()                          # block 2 already fitted
    submit_tidal_analysis(c, tmp_path / "config")
    assert _manifest(fake_slurm[0]) == ["1", "3", "4", "5"]
    assert fake_slurm[1]["dependency"] == "afterok:1001"
    fake_slurm.clear()
    c2 = _cfg(tmp_path / "b", tides_maps=False)
    submit_tidal_analysis(c2, tmp_path / "config")
    assert len(fake_slurm) == 1 and "tides_ana" in fake_slurm[0]["text"]


# --- geostrophy --------------------------------------------------------------

def test_geostrophy_needs_altimetry(tmp_path, fake_slurm, capsys):
    from coho.evaluation.ocean.submit_geostrophy import submit_compare_geostrophy
    c = _cfg(tmp_path)
    assert submit_compare_geostrophy(c, tmp_path / "config") == ""
    assert "download_adt first" in capsys.readouterr().out and not fake_slurm


def test_geostrophy_notes_missing_tides(tmp_path, fake_slurm, capsys):
    from coho.evaluation.ocean.geostrophy import obs_dir
    from coho.evaluation.ocean.submit_geostrophy import submit_compare_geostrophy
    c = _cfg(tmp_path)
    obs_dir(c).mkdir(parents=True)
    for ym in ("202506", "202507"):
        (obs_dir(c) / f"adt_{ym}.nc").touch()
    submit_compare_geostrophy(c, tmp_path / "config")
    assert "no tidal_constants.nc" in capsys.readouterr().out
    assert _manifest(fake_slurm[0]) == ["202506", "202507"]
    assert fake_slurm[1]["dependency"] == "afterok:1001"


# --- transects ---------------------------------------------------------------

def test_transects_mpi_sizing(tmp_path, fake_slurm, monkeypatch):
    import coho.core.site as site
    monkeypatch.setattr(site, "mpi_python", lambda: {"setup": "", "srun": "srun"})
    from coho.evaluation.fields.submit_plot_transects import submit_plot_transects
    c = _cfg(tmp_path, transects_vars=[{"var_name": "temperature"}],
             slurm={"plot_transects_ranks_per_node": 100})
    _outputs(c)
    fix = tmp_path / f"M{c['project_id']}" / "fix"
    fix.mkdir(parents=True)
    for n in ("a", "b", "c"):
        (fix / f"transect_{n}.bp").write_text("2\n1 180 55 1\n2 181 56 1\n")
    submit_plot_transects(c, tmp_path / "config")
    t = fake_slurm[0]["text"]
    assert "-n 6" in t and "-N 1" in t                              # 2 files x 3 transects
    assert fake_slurm[1]["dependency"] == "afterok:1001"


def test_transects_nothing_to_do(tmp_path, fake_slurm, capsys):
    from coho.evaluation.fields.submit_plot_transects import submit_plot_transects
    c = _cfg(tmp_path, transects_vars=[{"var_name": "temperature"}])
    assert submit_plot_transects(c, tmp_path / "config") == ""
    assert "no transect file" in capsys.readouterr().out and not fake_slurm
