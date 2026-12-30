"""compare_runs modes on two fabricated runs (their P{id} result files)."""

import importlib.util
import json

import numpy as np
import pandas as pd
import pytest

from synthetic import ROOT

pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def cr():
    spec = importlib.util.spec_from_file_location("compare_runs", ROOT / "utils" / "compare_runs.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _pdir(root, pid, name):
    d = root / f"M{pid}" / f"P{pid}" / f"P{pid}_{name}"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _jpg(path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(3, 2))
    ax.plot([0, 1], [0, 1])
    fig.savefig(path)
    plt.close(fig)


def test_tides(cr, tmp_path):
    rows = []
    for k, sid in enumerate(["9461380", "9462620", "9468756"]):
        for c, a in (("M2", 0.5 + 0.2 * k), ("K1", 0.4), ("Q1", 0.003)):
            rows.append({"station_id": sid, "name": f"S{k}", "lon": 180 + k, "lat": 55,
                         "constituent": c, "obs_amp": a, "obs_phase": 100.0, "noaa_amp": a,
                         "noaa_phase": 100.0})
    base = pd.DataFrame(rows)
    for pid, f, dg in (("10", 0.9, 12.0), ("20", 0.98, 3.0)):
        d = base.copy()
        d["model_amp"] = d["obs_amp"] * f
        d["model_phase"] = d["obs_phase"] + dg
        d["amp_diff"] = d["model_amp"] - d["obs_amp"]
        d["phase_diff"] = dg
        d["complex_error"] = np.hypot(d["model_amp"] * np.cos(np.radians(dg)) - d["obs_amp"],
                                      d["model_amp"] * np.sin(np.radians(dg)))
        for k in ("amp_diff", "phase_diff", "complex_error"):
            d[k + "_noaa"] = d[k]
        d.to_csv(_pdir(tmp_path, pid, "tides") / "tides_stations.csv", index=False)
        _jpg(_pdir(tmp_path, pid, "tides") / "map_M2.jpg")
    out = tmp_path / "cmp_tides"
    cr.main(["tides", "--root", str(tmp_path), "--runs", "10", "20", "--labels", "old", "new",
             "--out", str(out)])
    s = pd.read_csv(out / "tides_summary.csv")
    m2 = s[s["constituent"] == "M2"].set_index("label")
    assert m2.loc["old", "rms_phase_diff"] == pytest.approx(12.0)
    assert m2.loc["new", "rms_phase_diff"] == pytest.approx(3.0)
    assert m2.loc["new", "rms_complex_error"] < m2.loc["old", "rms_complex_error"]
    q1 = s[s["constituent"] == "Q1"]
    assert (q1["stations_phase"] == 0).all()                    # below --min-amp
    for f in ("tides_errors.jpg", "tides_stations_M2.jpg", "tides_map_M2.jpg"):
        assert (out / f).exists(), f


def test_coldpool(cr, tmp_path):
    t = pd.date_range("2025-06-01", periods=30, freq="D")
    for pid, peak in (("20", 90e3), ("22", 60e3)):
        d = _pdir(tmp_path, pid, "cold_pool")
        a = peak * np.exp(-((np.arange(30) - 15) / 6) ** 2)
        pd.DataFrame({"time": t, "area_km2": 1e6, "area_lt_2": a, "area_lt_0": a / 3}).to_csv(
            d / "cold_pool_area.csv", index=False)
        pd.DataFrame({"station": ["A", "B", "C", "D"], "time": t[[5, 6, 7, 8]], "lat": 58.0,
                      "lon": [-170.0, -171, -172, -173], "group": "98",
                      "temperature": [1.0, 2.0, 3.0, 4.0],
                      "model_temperature": [1.5, 2.5, 3.5, 4.5] if pid == "20" else [0, 1, 2, 3.0]}
                     ).to_csv(d / "cold_pool_survey.csv", index=False)
        _jpg(d / "cold_pool_summer_mean.jpg")
    out = tmp_path / "cmp_cp"
    cr.main(["coldpool", "--root", str(tmp_path), "--runs", "20", "22", "--out", str(out)])
    summ = pd.read_csv(out / "cold_pool_area_summary.csv")
    row = summ[(summ["run"] == "M20") & (summ["threshold"] == "< 2 °C")].iloc[0]
    assert row["max_area_km2"] == pytest.approx(90e3) and row["date_of_max"] == "2025-06-16"
    sk = pd.read_csv(out / "cold_pool_survey_skill.csv")
    common = sk[(sk["points"] == "common") & (sk["group"] == "all")].set_index("run")
    assert common.loc["M20", "bias"] == pytest.approx(0.5) and common.loc["M22", "bias"] == pytest.approx(-1.0)
    assert (out / "cold_pool_summer_mean.jpg").exists()


def test_geostrophy(cr, tmp_path):
    dates = pd.date_range("2025-06-01", periods=10, freq="D").strftime("%Y-%m-%d")
    for pid, corr in (("20", 0.8), ("23", 0.6)):
        d = _pdir(tmp_path, pid, "geostrophy")
        pd.DataFrame({"date": dates, "vector_corr": corr, "rms_vector_diff": 0.05,
                      "mean_speed_obs": 0.1, "mean_speed_model": 0.09}).to_csv(
            d / "geostrophy_daily.csv", index=False)
        pd.DataFrame({"label": [f"M{pid}"], "depth": ["all"], "cells": [100],
                      "median_vector_corr": [corr]}).to_csv(d / "geostrophy_summary.csv", index=False)
        pd.DataFrame({"date": dates, "line_obs": 0.2, "line_model": corr / 4}).to_csv(
            d / "geostrophy_sections.csv", index=False)
        _jpg(d / "geostrophy_mean.jpg")
    out = tmp_path / "cmp_geo"
    cr.main(["geostrophy", "--root", str(tmp_path), "--runs", "20", "23", "--out", str(out)])
    s = pd.read_csv(out / "geostrophy_summary.csv")
    assert list(s["median_vector_corr"]) == [0.8, 0.6]
    for f in ("geostrophy_daily.jpg", "geostrophy_sections.jpg", "geostrophy_mean.jpg"):
        assert (out / f).exists(), f


def test_missing_results_exit(cr, tmp_path):
    with pytest.raises(SystemExit):
        cr.main(["tides", "--root", str(tmp_path), "--runs", "1", "2", "--out", str(tmp_path / "x")])
    json.dumps({})


def test_new_package_and_coho_command(tmp_path, monkeypatch):
    """coho.compare (and `coho compare`) run the same modes as the old script."""
    import sys
    from coho.compare import cli
    import coho.orchestrator as orch
    for pid in ("20", "23"):
        d = _pdir(tmp_path, pid, "geostrophy")
        pd.DataFrame({"date": ["2025-06-01", "2025-06-02"], "vector_corr": 0.7, "rms_vector_diff": 0.05,
                      "mean_speed_obs": 0.1, "mean_speed_model": 0.09}).to_csv(d / "geostrophy_daily.csv",
                                                                               index=False)
        pd.DataFrame({"label": [f"M{pid}"], "depth": ["all"]}).to_csv(d / "geostrophy_summary.csv", index=False)
    cli.main(["geostrophy", "--root", str(tmp_path), "--runs", "20", "23", "--out", str(tmp_path / "a")])
    assert (tmp_path / "a" / "geostrophy_daily.jpg").exists()
    monkeypatch.setattr(sys, "argv", ["coho", "compare", "geostrophy", "--root", str(tmp_path), "--runs",
                                      "20", "23", "--out", str(tmp_path / "b")])
    orch.main()
    assert (tmp_path / "b" / "geostrophy_summary.csv").exists()


def test_stationskill(cr, tmp_path):
    for pid, f in (("20", 1.0), ("21", 1.5)):
        d = _pdir(tmp_path, pid, "station_skill")
        pd.DataFrame({"station_id": ["9459450", "9459450", "9462620", "9459450"],
                      "name": "x", "source": "CO-OPS",
                      "variable": ["water_level", "water_temperature", "water_level", "water_temperature"],
                      "depth_m": [0.0, 0.0, 0.0, -1.0], "n_points": 100, "mean_obs": 0,
                      "bias": [0.01 * f, -0.4 * f, 0.02 * f, -9.0], "rmse": [0.1 * f, 0.8 * f, 0.1 * f, 9.0],
                      "r2": [0.98 / f, 0.9 / f, 0.95 / f, 0.1], "start": "2024-10-01",
                      "end": "2025-09-30"}).to_csv(d / "skill_metrics.csv", index=False)
    pd.DataFrame({"station_id": ["46035"], "name": "b", "source": "NDBC", "variable": ["HS"],
                  "n_points": 50, "mean_obs": 2, "bias": [0.1], "rmse": [0.4], "r2": [0.9],
                  "start": "", "end": ""}).to_csv(
        _pdir(tmp_path, "21", "station_skill") / "wave_skill_metrics.csv", index=False)
    out = tmp_path / "cmp_ss"
    cr.main(["stationskill", "--root", str(tmp_path), "--runs", "20", "21", "--labels", "a", "b",
             "--out", str(out)])
    for f in ("station_skill_water_level.jpg", "station_skill_water_temperature.jpg",
              "station_skill_HS.jpg", "station_skill_all.csv", "station_skill_summary.csv"):
        assert (out / f).exists(), f
    s = pd.read_csv(out / "station_skill_summary.csv")
    t = s[(s["variable"] == "water_temperature") & (s["label"] == "a")].iloc[0]
    assert t["stations"] == 1 and t["rmse"] == pytest.approx(0.8)      # the shallowest entry
    assert s[s["variable"] == "HS"]["label"].tolist() == ["b"]
