"""HYCOM daily-file checks: holes, constant levels, out-of-range values, land
mask changes, and the gap-fill planner."""

from datetime import date, timedelta

import numpy as np
import pytest

nc4 = pytest.importorskip("netCDF4")
from coho.downloaders import hycom as hy  # noqa: E402


def _ts_file(path, holes=False, constant=False, land_extra=0, bad_value=False):
    rng = np.random.default_rng(1)
    nz, ny, nx = 4, 20, 20
    temp = 5 + rng.normal(0, 1, (1, nz, ny, nx))
    salt = 33 + rng.normal(0, 0.2, (1, nz, ny, nx))
    mask = np.zeros((1, nz, ny, nx), bool)
    mask[:, :, :3, :] = True                          # land rows
    mask[:, 2:, 3:6, :] = True                        # shallow: deep levels missing
    if land_extra:
        mask[:, :, 3:3 + land_extra, :] = True
    if holes:
        mask[:, 0, 10:13, 5:15] = True                # fill above valid water
    if constant:
        temp[:, 1] = 4.0
    if bad_value:
        temp[:, 0, 15:18, 2:8] = 99.0
    with nc4.Dataset(path, "w") as ds:
        for d, n in (("time", 1), ("depth", nz), ("lat", ny), ("lon", nx)):
            ds.createDimension(d, n)
        for name, data in (("water_temp", temp), ("salinity", salt)):
            v = ds.createVariable(name, "f4", ("time", "depth", "lat", "lon"), fill_value=-30000.0)
            v[:] = np.ma.array(data, mask=mask)


def test_good_day_has_no_issues(tmp_path):
    _ts_file(tmp_path / "ts_good.nc")
    issues, counts = hy.day_file_stats(tmp_path / "ts_good.nc", "ts")
    assert issues == []
    assert set(counts) == {"water_temp", "salinity"}


@pytest.mark.parametrize("kw,word", [({"holes": True}, "fill value above valid water"),
                                     ({"constant": True}, "std="),
                                     ({"bad_value": True}, "outside")])
def test_damaged_days(tmp_path, kw, word):
    _ts_file(tmp_path / "ts_bad.nc", **kw)
    issues = hy.check_day_file(tmp_path / "ts_bad.nc", "ts")
    assert any(word in i for i in issues), issues


def test_land_mask_change(tmp_path):
    stats = []
    for k in range(4):
        _ts_file(tmp_path / f"ts_{k}.nc")
        stats.append(("archive", hy.day_file_stats(tmp_path / f"ts_{k}.nc", "ts")[1]))
    ref = hy.mask_reference(stats)
    _ts_file(tmp_path / "ts_mask.nc", land_extra=4)
    counts = hy.day_file_stats(tmp_path / "ts_mask.nc", "ts")[1]
    assert hy.mask_issues(counts, ref, "archive")
    assert not hy.mask_issues(stats[0][1], ref, "archive")
    assert not hy.mask_issues(counts, ref, "daily_mean")         # other epoch: no reference


def test_plan_fill(tmp_path):
    d0 = date(2025, 1, 1)
    days = [d0 + timedelta(days=k) for k in range(12)]
    missing = {days[3], days[7], days[8], days[9], days[10]}
    for d in days:
        if d not in missing:
            _ts_file(tmp_path / f"ts_{d:%Y%m%d}.nc")
    plans, unfilled = hy.plan_fill(tmp_path, "ts", sorted(missing), max_gap=3, search_days=2)
    assert [p[0] for p in plans] == [[days[3]]]
    assert plans[0][1][0] == days[2] and plans[0][2][0] == days[4]
    assert unfilled == [days[7], days[8], days[9], days[10]]        # 4 in a row > max_gap
