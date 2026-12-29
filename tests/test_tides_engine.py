"""Harmonic analysis engine: self-consistency, gaps and dry times, UTide."""

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("utide")
from coho.tidal import harmonic as td  # noqa: E402

TRUE = {"M2": (1.00, 120.0), "S2": (0.30, 150.0), "N2": (0.20, 95.0), "K1": (0.50, 250.0),
        "O1": (0.30, 200.0), "M4": (0.05, 30.0)}
NAMES = list(TRUE)


def _series(times, lat=57.0, mean=0.2):
    f = td.HarmonicFit(NAMES, lat, 1)
    G = f.design(td.datenum(times))
    y = mean + sum(A * (G[:, 1 + 2 * i] * np.cos(np.radians(g)) + G[:, 2 + 2 * i] * np.sin(np.radians(g)))
                   for i, (A, g) in enumerate(TRUE.values()))
    return y, G


@pytest.fixture(scope="module")
def times():
    return pd.date_range("2025-01-01", "2025-06-30 23:00", freq="1h").values


def test_recovers_known_constituents(times):
    y, _ = _series(times)
    f = td.HarmonicFit(NAMES, 57.0, 1)
    for idx in np.array_split(np.arange(len(times)), 20):          # file by file
        f.add(times[idx], y[idx][:, None])
    r = f.solve()
    for i, (A, g) in enumerate(TRUE.values()):
        assert r["amplitude"][i, 0] == pytest.approx(A, abs=1e-9)
        assert abs(td.phase_difference(r["phase"][i, 0], g)) < 1e-6
    assert r["mean"][0] == pytest.approx(0.2)


def test_matches_utide(times):
    import utide
    y, _ = _series(times)
    y = y + np.random.default_rng(0).normal(0, 0.03, y.size)
    f = td.HarmonicFit(NAMES, 57.0, 1)
    f.add(times, y[:, None])
    r = f.solve()
    u = utide.solve(times, y, lat=57.0, constit=NAMES, method="ols", conf_int="none",
                    trend=False, nodal=True, Rayleigh_min=0.5, verbose=False)
    uc = dict(zip(u.name, zip(u.A, u.g)))
    for i, n in enumerate(NAMES):
        assert r["amplitude"][i, 0] == pytest.approx(uc[n][0], abs=2e-4)
        assert abs(td.phase_difference(r["phase"][i, 0], uc[n][1])) < 0.05


def test_partial_and_whole_file_gaps_match_direct_least_squares(times):
    rng = np.random.default_rng(3)
    f0 = td.HarmonicFit(NAMES, 57.0, 1)
    G = f0.design(td.datenum(times))
    n = 400
    coef = rng.normal(0, 0.3, (G.shape[1], n))
    Y = G @ coef + rng.normal(0, 0.02, (len(times), n))
    valid = np.ones_like(Y, bool)
    files = np.array_split(np.arange(len(times)), 60)
    valid[:, :50] = False                                   # never valid
    for k, idx in enumerate(files):
        if k % 3 == 0:
            valid[idx, 50:150] = False                      # whole files missing
    sub = valid[:, 150:250]
    sub[(G @ coef)[:, 150:250] < -0.4] = False              # dry at low water
    f = td.HarmonicFit(NAMES, 57.0, n)
    for idx in files:
        f.add(times[idx], Y[idx], valid[idx])
    r = f.solve(min_fraction=0.3)
    assert np.isnan(r["amplitude"][:, :50]).all()
    for j in (50, 120, 160, 240, 300):
        v = valid[:, j]
        c = np.linalg.lstsq(G[v], Y[v, j], rcond=None)[0]
        np.testing.assert_allclose(np.hypot(c[1::2], c[2::2]), r["amplitude"][:, j], atol=1e-10)


def test_rayleigh_criterion():
    kept, dropped = td.resolvable(td.DEFAULT_CONSTITUENTS, 365 * 24)
    assert dropped == [] and kept == td.DEFAULT_CONSTITUENTS
    kept, dropped = td.resolvable(td.DEFAULT_CONSTITUENTS, 30 * 24)
    assert {"K2", "P1"} <= set(dropped) and {"M2", "S2", "K1", "O1"} <= set(kept)


def test_phase_and_complex_differences():
    assert td.phase_difference(10, 350) == pytest.approx(20)
    assert td.phase_difference(350, 10) == pytest.approx(-20)
    assert td.complex_difference(1.0, 0.0, 1.0, 180.0) == pytest.approx(2.0)


def test_unknown_constituent():
    with pytest.raises(SystemExit):
        td.frequencies(["XX9"])


def test_aliasing_drops_constituents_the_sampling_cannot_see():
    names = td.DEFAULT_CONSTITUENTS
    assert td.resolvable(names, 8760.0, 1.0, dt_hours=6.0)[1] == ["S2"]   # S2 at Nyquist
    assert td.resolvable(names, 8760.0, 1.0, dt_hours=1.0)[1] == []
    assert td.resolvable(names, 8760.0, 1.0)[1] == []
    f = td.frequencies(["S2", "M2", "M4"])       # M2 below Nyquist (1/12 cph); M4 above it folds
    np.testing.assert_allclose(td.aliased(f, 6.0), [1 / 12.0, f[1], 1 / 6.0 - f[2]])


def test_six_hourly_fit_without_s2():
    """6-hourly samples of M2, K1, O1 plus S2: with S2 left out (as the
    alias check does) the others come back; S2 itself is not determined."""
    t = np.datetime64("2025-01-01") + np.arange(0, 365 * 4).astype("timedelta64[h]") * 6
    true = {"M2": (1.0, 40.0), "K1": (0.4, 300.0), "O1": (0.25, 280.0), "S2": (0.3, 120.0)}
    gen = td.HarmonicFit(list(true), 58.0, 1)
    coef = np.zeros((gen.p, 1))
    for i, (A, g) in enumerate(true.values()):
        coef[1 + 2 * i, 0], coef[2 + 2 * i, 0] = A * np.cos(np.radians(g)), A * np.sin(np.radians(g))
    y = gen.design(td.datenum(t)) @ coef
    keep, drop = td.resolvable(list(true), 8760.0, 1.0, dt_hours=6.0)
    assert drop == ["S2"]
    fit = td.HarmonicFit(keep, 58.0, 1)
    fit.add(t, y)
    r = fit.solve(0.5)
    for n in ("M2", "K1", "O1"):
        i = keep.index(n)
        # S2's sampled half leaks into nothing else: only the cosine part of
        # S2 remains, at the Nyquist frequency, orthogonal to these
        assert r["amplitude"][i, 0] == pytest.approx(true[n][0], abs=0.02)
