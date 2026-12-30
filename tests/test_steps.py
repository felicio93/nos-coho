"""Postprocessing steps end to end on small synthetic runs (new and old I/O):
each test checks that a known answer is recovered."""

import json

import numpy as np
import pandas as pd
import pytest

import synthetic as syn

pytestmark = pytest.mark.slow
xr = pytest.importorskip("xarray")


# --- plot_common -------------------------------------------------------------

def test_extract_layer_surface_and_bottom():
    from coho.evaluation import plot_common as pc
    a = np.array([[[np.nan, 1.0, 2.0, 3.0], [-99999.0, -99999.0, 5.0, 6.0]]])   # (time, node, level)
    da = xr.DataArray(a, dims=("time", "nSCHISM_hgrid_node", "nSCHISM_vgrid_layers"))
    np.testing.assert_allclose(pc.extract_layer(da, "surface"), [[3.0, 6.0]])
    np.testing.assert_allclose(pc.extract_layer(da, "bottom"), [[1.0, 5.0]])
    np.testing.assert_allclose(pc.extract_layer(da, 2), [[2.0, 5.0]])


def test_split_quads():
    from coho.evaluation import plot_common as pc
    tris, is_tri = pc.split_quads(np.array([[0, 1, 2, -1], [1, 3, 4, 2]]))
    assert tris.shape == (3, 3) and is_tri.tolist() == [True, False]


# --- cold pool ---------------------------------------------------------------

def _cold_pool_run(tmp_path):
    from coho.evaluation.ocean import cold_pool as cp
    mesh = syn.Mesh(dlon=0.5, dlat=0.5,
                    depth=lambda x, y: 30 + 3000 / (1 + np.exp((y - 54.0 + 0.2 * (x - 190)) / 0.5)))
    nlev = 4

    def bottom(t):
        days = (t - np.datetime64("2025-06-01")) / np.timedelta64(1, "D")
        f = np.clip(1 - abs(days - 30) / 40, 0, 1)
        r2 = ((mesh.x - 185) * 0.5) ** 2 + (mesh.y - 60) ** 2
        return 5.0 - 7.0 * f * np.exp(-r2 / 6.0)

    c = syn.cfg(tmp_path, cold_pool_lon=[-185, -155], cold_pool_lat=[55, 66],
                cold_pool_frame_every_days=10, cold_pool_workers=1, cold_pool_dpi=60,
                cold_pool_obs_columns={"time": "start_time", "lon": "longitude", "lat": "latitude",
                                       "temperature": "gear_temperature", "group": "survey"})
    for grp, fmt, start, nd in (("202506", "old", "2025-06-01", 30), ("202507", "new", "2025-07-01", 31)):
        out = syn.outputs_dir(c, grp)
        for n, d in enumerate(np.arange(np.datetime64(start), np.datetime64(start) + nd), 1):
            tt = syn.day_times(d, 12)
            T = np.stack([np.repeat(bottom(t)[:, None], nlev, axis=1) + np.arange(nlev) for t in tt])
            T[:, mesh.depth < 60, 0] = -99999.0                    # below-bottom fill
            if fmt == "old":
                T[:, mesh.depth < 60, 0] = np.nan
            syn.write_stack(out, n, fmt, mesh, tt, fields3d={"temperature": T.astype("f4")})
    # observations at nodes, at the model's own bottom temperature + 0.5
    od = tmp_path / f"M{c['project_id']}" / "obs" / "bottom_temperature"
    od.mkdir(parents=True)
    pick = np.flatnonzero((mesh.depth < 150) & (mesh.x > 178) & (mesh.x < 200) & (mesh.y > 56))[::7][:40]
    tt = np.datetime64("2025-06-20") + np.arange(pick.size).astype("timedelta64[h]") * 12
    obs = pd.DataFrame({"start_time": pd.to_datetime(tt), "longitude": mesh.x[pick] - 360,
                        "latitude": mesh.y[pick],
                        # the model's bottom value: level 1 where level 0 is fill (< 60 m)
                        "gear_temperature": [bottom(t)[k] + (mesh.depth[k] < 60) + 0.5
                                             for t, k in zip(tt, pick)],
                        "survey": 98})
    obs.to_csv(od / "survey.csv", index=False)
    return cp, c, mesh, bottom


def test_cold_pool(tmp_path):
    cp, c, mesh, bottom = _cold_pool_run(tmp_path)
    for g in cp.groups_in_window(c):
        cp.extract_group(c, g)
    cp.analyze(c)
    o = cp.out_dir(c)
    for f in ("cold_pool.done", "cold_pool_area.csv", "cold_pool_bottom_temperature.gif",
              "cold_pool_summer_mean.jpg", "cold_pool_survey_skill.csv"):
        assert (o / f).exists(), f
    area = pd.read_csv(o / "cold_pool_area.csv", parse_dates=["time"])
    peak = area.loc[area["area_lt_2"].idxmax(), "time"]
    assert abs((peak - pd.Timestamp("2025-07-01")).days) <= 2       # built to peak on 1 July
    assert area["area_lt_2"].iloc[0] == 0
    sk = pd.read_csv(o / "cold_pool_survey_skill.csv")
    allrow = sk[sk["group"] == "all"].iloc[0]
    assert allrow["n"] >= 20 and allrow["bias"] == pytest.approx(-0.5, abs=0.05)


# --- transects ---------------------------------------------------------------

def test_transects(tmp_path):
    from coho.evaluation import plot_common as pc
    from coho.evaluation.fields import plot_transects as pt
    mesh = syn.Mesh(lon0=180, lon1=195, lat0=50, lat1=60, dlon=0.25, dlat=0.25,
                    depth=lambda x, y: 50 + 2000 / (1 + np.exp((y - 54) / 0.5)))
    c = syn.cfg(tmp_path, start="2025-06-30", end="2025-07-01", transects_every_hours=12,
                transects_dpi=50,
                transects_vars=[{"var_name": "temperature", "vmin": 0, "vmax": 10, "contours": [2]},
                                {"var_name": "salinity", "levels": [31, 32, 33, 34]},
                                {"var_name": "crossTransectVelocity", "vmin": -0.5, "vmax": 0.5}])
    nlev = 6
    for d, fmt, grp in ((np.datetime64("2025-06-30"), "old", "202506"),
                        (np.datetime64("2025-07-01"), "new", "202507")):
        tt = syn.day_times(d, 12)
        Z = np.stack([np.linspace(-mesh.depth, 0, nlev).T for _ in tt])
        T = 1 + 9 * np.exp(Z / 50.0)
        S = 31 + 2 * (1 - np.exp(Z / 100.0))
        U = np.full_like(Z, 0.1)                                   # eastward
        V = np.full_like(Z, 0.3)                                   # northward
        syn.write_stack(syn.outputs_dir(c, grp), 1, fmt, mesh, tt,
                        fields2d={"elevation": np.zeros((tt.size, mesh.x.size), "f4")},
                        fields3d={"zCoordinates": Z.astype("f4"), "temperature": T.astype("f4"),
                                  "salinity": S.astype("f4"), "horizontalVelX": U.astype("f4"),
                                  "horizontalVelY": V.astype("f4")})
    fix = tmp_path / f"M{c['project_id']}" / "fix"
    fix.mkdir(parents=True)
    # west -> east line (left of A->B = north) and a south -> north line limited to 300 m
    (fix / "transect_eastward.bp").write_text("30\n" + "".join(
        f"{i + 1} {lo:.4f} 56.0 1\n" for i, lo in enumerate(np.linspace(-178, -170, 30))))
    (fix / "transect_north__300m.bp").write_text("30\n" + "".join(
        f"{i + 1} 187.0 {la:.4f} 1\n" for i, la in enumerate(np.linspace(51, 59, 30))))
    x, y, _ = pt._mesh_xy(pc.mesh_file(c))
    dup = fix / "transect_north.bp"                 # same name as transect_north__300m.bp
    dup.write_text((fix / "transect_north__300m.bp").read_text())
    with pytest.raises(SystemExit, match="same name"):
        pt.geometry(c, x, y)
    dup.unlink()
    trs = {t["name"]: t for t in pt.geometry(c, x, y)}
    assert set(trs) == {"eastward", "north"} and trs["north"]["max_depth"] == 300.0
    assert trs["eastward"]["lon"][0] == pytest.approx(182.0)        # -178 -> mesh convention
    np.testing.assert_allclose(trs["eastward"]["tx"], 1.0, atol=1e-6)
    pt.serial_frames(c)
    pt.assemble(c)
    o = pt.out_dir(c)
    assert (o / "transects.done").exists() and (o / "map_eastward.jpg").exists()
    for name in ("eastward", "north"):
        for v in ("temperature", "salinity", "crossTransectVelocity"):
            assert (o / f"{name}_{v}.gif").exists()
            assert len(list((o / "frames" / name).glob(f"{v}__*.jpg"))) == 4
            assert (o / f"{name}_{v}_mean.jpg").exists()
    # time mean over the 4 frames of both output formats: the steady fields
    dep, val, nfr, t0, t1 = pt.mean_section(o / "frames" / "eastward", "crossTransectVelocity")
    assert nfr == 4 and t0.startswith("2025-06-30") and t1.startswith("2025-07-01")
    assert np.isfinite(val).any()
    np.testing.assert_allclose(val[np.isfinite(val)], 0.3, atol=1e-5)
    dep, val, *_ = pt.mean_section(o / "frames" / "eastward", "temperature")
    ok = np.isfinite(val)
    np.testing.assert_allclose(val[ok], 1 + 9 * np.exp(-dep[ok] / 50.0), rtol=1e-4)
    # derived velocity: across the eastward line = northward 0.3, along = 0.1
    st = pt.settings(c)
    tr = trs["eastward"]
    src = pt._Source("new", syn.outputs_dir(c, "202507"), 1)
    idx = np.unique(tr["nodes"])
    inv = np.searchsorted(idx, tr["nodes"])
    u = pt._column_values(src, "horizontalVelX", "horizontalVelX", 0, idx, pc.node_blocks(idx))
    v = pt._column_values(src, "horizontalVelY", "horizontalVelY", 0, idx, pc.node_blocks(idx))
    src.close()
    uu = pt._interp(u, pt._valid(u), inv, tr["w"])
    vv = pt._interp(v, pt._valid(v), inv, tr["w"])
    across = -uu * tr["ty"][:, None] + vv * tr["tx"][:, None]
    np.testing.assert_allclose(np.nanmean(across), 0.3, atol=1e-6)
    assert st["k"] == 3


# --- tidal analysis ----------------------------------------------------------

def test_tidal_analysis(tmp_path):
    pytest.importorskip("utide")
    from coho.tidal import harmonic as td
    from coho.evaluation.stations import tidal_analysis as tp
    mesh = syn.Mesh(dlon=1.0, dlat=1.0)
    true = {"M2": (0.3 + 0.05 * (mesh.y - 50), 2.0 * (mesh.x - 175)),
            "K1": (0.4 + 0 * mesh.x, (300 + 0.5 * (mesh.y - 50)) % 360),
            "O1": (0.25 + 0 * mesh.x, 280 + 0 * mesh.x), "S2": (0.1 + 0 * mesh.x, 40 + 0 * mesh.x),
            "N2": (0.06 + 0 * mesh.x, 10 + 0 * mesh.x)}
    names = list(true)
    fwd = td.HarmonicFit(names, 58.0, 1)
    coef = np.zeros((1 + 2 * len(names), mesh.x.size))
    for i, n in enumerate(names):
        A, g = true[n]
        coef[1 + 2 * i], coef[2 + 2 * i] = A * np.cos(np.radians(g)), A * np.sin(np.radians(g))

    def elev(tt):
        return fwd.design(td.datenum(tt)) @ coef

    c = syn.cfg(tmp_path, tides_map_chunks=2, tides_workers=1, tides_dpi=50,
                tides_map_constituents=["M2", "K1"])
    stations = [(1, 40), (2, 300), (3, 550)]
    for grp, fmt, start, nd in (("202506", "old", "2025-06-01", 30), ("202507", "new", "2025-07-01", 31)):
        out = syn.outputs_dir(c, grp)
        for n, d in enumerate(np.arange(np.datetime64(start), np.datetime64(start) + nd), 1):
            tt = syn.day_times(d, 1)
            syn.write_stack(out, n, fmt, mesh, tt, fields2d={"elevation": elev(tt).astype("f4")})
        tt = np.datetime64(start) + np.arange(0, nd * 24 * 4).astype("timedelta64[m]") * 15
        np.savetxt(out / "staout_1", np.c_[(tt - np.datetime64(start)) / np.timedelta64(1, "s"),
                                           elev(tt)[:, [k for _, k in stations]]], fmt="%.4f")
    mdir = tmp_path / f"M{c['project_id']}"
    (mdir / "fix").mkdir(parents=True)
    (mdir / "fix" / "station.in").write_text("1 0 0 0 0 0 0 0 0\n3\n" + "".join(
        f"{i} {mesh.x[k]:.4f} {mesh.y[k]:.4f} 0.0 ! [WL],94000{i:02d},CO-OPS,Test{i}\n"
        for i, k in stations))
    cdir = mdir / "obs" / "coops"
    cdir.mkdir(parents=True)
    for i, k in stations:                         # observed: 10 % larger, 20 min later
        for ym, start, nd in (("202506", "2025-06-01", 30), ("202507", "2025-07-01", 31)):
            tt = np.datetime64(start) + np.arange(0, nd * 240).astype("timedelta64[m]") * 6
            v = 1.1 * elev(tt - np.timedelta64(20, "m"))[:, k] + 0.15
            pd.DataFrame({"t": pd.to_datetime(tt).strftime("%Y-%m-%d %H:%M"), "v": v}).to_csv(
                cdir / f"94000{i:02d}_water_level_{ym}.csv", index=False)
    hdir = mdir / "obs" / "coops_harcon"
    hdir.mkdir(parents=True)
    k0 = stations[0][1]
    json.dump({"HarmonicConstituents": [{"name": n, "amplitude": float(true[n][0][k0]),
                                         "phase_GMT": float(true[n][1][k0])} for n in names]},
              open(hdir / "9400001.json", "w"))
    st = tp.settings(c)
    for k in range(st["chunks"]):
        tp.map_chunk(c, k)
    tp.analyze(c)
    o = tp.out_dir(c)
    ds = xr.open_dataset(o / "tidal_constants.nc")
    for n in ("M2", "K1"):
        np.testing.assert_allclose(ds["amplitude"].sel(constituent=n).values, true[n][0], atol=1e-4)
        assert np.abs(td.phase_difference(ds["phase"].sel(constituent=n).values, true[n][1])).max() < 0.05
    ds.close()
    assert (o / "map_M2.jpg").exists() and (o / "tides.done").exists()
    assert (o / "tides_error_map_M2.jpg").exists()
    amp = np.stack([true[n][0] for n in names])
    assert tp.map_vmax(c, amp) == np.ceil(np.percentile(amp, 99.9, axis=1).max() / 0.5) * 0.5
    spiky = amp.copy()
    spiky[0, :3] = 250.0                          # a few badly fitted nodes
    assert tp.map_vmax(c, spiky) == tp.map_vmax(c, amp)
    assert tp.map_vmax(dict(c, tides_max_amplitude=0.35), amp) == 0.5   # only N2, S2, O1, K1 left
    assert tp.map_vmax(dict(c, tides_map_vmax=2.0), amp) == 2.0
    d = pd.read_csv(o / "tides_stations.csv", dtype={"station_id": str})
    m2 = d[d["constituent"] == "M2"]
    np.testing.assert_allclose(m2["model_amp"] / m2["obs_amp"], 1 / 1.1, rtol=1e-3)
    np.testing.assert_allclose(m2["phase_diff"], -360 * 20 / 60 / 12.4206, atol=0.05)
    row = m2[m2["station_id"] == "9400001"].iloc[0]
    assert abs(row["phase_diff_noaa"]) < 0.05 and row["amp_diff_noaa"] == pytest.approx(0, abs=1e-3)
    # 6-hourly node output: S2 (at the Nyquist frequency) is blanked, no map
    assert tp.aliased_constituents(c, st, names)[0] == []          # hourly here
    import coho.evaluation.stations.tidal_analysis as tmod
    orig = tmod.output_step_hours
    tmod.output_step_hours = lambda cfg, st: 6.0
    try:
        ds6 = tp._merge_maps(c, st)
        assert np.isnan(ds6["amplitude"].sel(constituent="S2").values).all()
        np.testing.assert_allclose(ds6["amplitude"].sel(constituent="M2").values, true["M2"][0], atol=1e-4)
        for f in o.glob("map_*.jpg"):
            f.unlink()
        tp._draw_maps(c, dict(st, map_names=["M2", "S2"]), ds6, "M99")
        assert (o / "map_M2.jpg").exists() and not (o / "map_S2.jpg").exists()
    finally:
        tmod.output_step_hours = orig


# --- geostrophy --------------------------------------------------------------

def test_geostrophy(tmp_path):
    pytest.importorskip("utide")
    from coho.tidal import harmonic as td
    from coho.evaluation.ocean import geostrophy as gs
    mesh = syn.Mesh(lon0=175, lon1=200, lat0=50, lat1=62, dlon=0.1, dlat=0.1,
                    depth=lambda x, y: 50 + 3000 * (y < 56))

    def adt(lo, la, t):
        days = (t - np.datetime64("2025-06-01")) / np.timedelta64(1, "D")
        return 0.25 * (la - 56) / 6 + 0.15 * np.exp(
            -(((lo - (180 + 0.3 * days)) * np.cos(np.radians(56))) ** 2 + (la - 54) ** 2) / 1.5)

    def pressure(t):
        days = (t - np.datetime64("2025-06-01")) / np.timedelta64(1, "D")
        return 101325 + 1500 * np.sin(np.radians(mesh.x - 175) * 6 + days / 3)

    fit = td.HarmonicFit(["M2"], 56.0, 1)
    A, g = 0.4 + 0.02 * (mesh.x - 175), np.radians((3 * (mesh.x - 175)) % 360)
    coef = np.zeros((3, mesh.x.size))
    coef[1], coef[2] = A * np.cos(g), A * np.sin(g)
    c = syn.cfg(tmp_path, start="2025-06-16", end="2025-07-15", lon_min=175, lon_max=200,
                lat_min=50, lat_max=62, geostrophy_min_days=10, geostrophy_workers=1,
                geostrophy_dpi=50, geostrophy_frame_every_days=10, geostrophy_coast_km=0,
                geostrophy_sections=[{"name": "line", "points": [[-178, 52], [-178, 56]]}])
    for n, d in enumerate(np.arange(np.datetime64("2025-06-16"), np.datetime64("2025-07-16")), 1):
        grp = str(d)[:7].replace("-", "")
        out = syn.outputs_dir(c, grp)
        tt = syn.day_times(d, 1)
        E = np.stack([adt(mesh.x, mesh.y, t) for t in tt]) + fit.design(td.datenum(tt)) @ coef
        P = np.stack([pressure(t) for t in tt])
        E -= (P - P.mean(axis=1, keepdims=True)) / (1025 * 9.81)
        syn.write_stack(out, n, "old" if grp == "202506" else "new", mesh, tt,
                        fields2d={"elevation": E.astype("f4"), "airPressure": P.astype("f4")})
    mdir = tmp_path / f"M{c['project_id']}"
    tdir = mdir / f"P{c['project_id']}" / f"P{c['project_id']}_tides"
    tdir.mkdir(parents=True)
    xr.Dataset({"amplitude": (("constituent", "node"), A[None].astype("f4")),
                "phase": (("constituent", "node"), np.degrees(g)[None].astype("f4"))},
               coords={"constituent": ["M2"]}).to_netcdf(tdir / "tidal_constants.nc")
    od = mdir / "obs" / "adt"
    od.mkdir(parents=True)
    glon, glat = np.arange(175.0625, 200, 0.125), np.arange(50.0625, 62, 0.125)
    GL, GA = np.meshgrid(glon, glat)
    for ym, start, nd in (("202506", "2025-06-01", 30), ("202507", "2025-07-01", 31)):
        tt = np.datetime64(start) + np.arange(nd).astype("timedelta64[D]")
        H = np.stack([adt(GL, GA, t + np.timedelta64(12, "h")) for t in tt])
        xr.Dataset({"adt": (("time", "latitude", "longitude"), H),
                    "flag_ice": (("time", "latitude", "longitude"), np.zeros_like(H))},
                   coords={"time": tt.astype("datetime64[ns]"), "latitude": glat,
                           "longitude": glon}).to_netcdf(od / f"adt_{ym}.nc")
    for grp in gs.groups_in_window(c):
        gs.extract_group(c, grp)
    gs.analyze(c)
    o = gs.out_dir(c)
    for f in ("geostrophy.done", "geostrophy_mean.jpg", "geostrophy_mean_difference.jpg",
              "geostrophy_eke.jpg", "geostrophy_eke_ratio.jpg", "geostrophy_skill_maps.jpg",
              "geostrophy_skill_rmsd.jpg", "geostrophy_daily.gif",
              "geostrophy_sections.csv", "geostrophy_summary.csv"):
        assert (o / f).exists(), f
    daily = pd.read_csv(o / "geostrophy_daily.csv")
    assert daily["adt_corr"].min() > 0.999
    assert daily["vector_corr"].min() > 0.98
    assert daily["rms_vector_diff"].max() < 0.003
    np.testing.assert_allclose(daily["mean_speed_model"], daily["mean_speed_obs"], rtol=0.03)


def test_geostrophic_stencil():
    from coho.evaluation.ocean.geostrophy import geostrophic
    lon, lat = np.arange(180, 190, 0.125), np.arange(50, 60, 0.125)
    LON, LAT = np.meshgrid(lon, lat)
    h = 0.1 * (LAT - 55)                               # rises northward -> westward flow
    u, v = geostrophic(h[None], lon, lat)
    f = 2 * 7.2921e-5 * np.sin(np.radians(LAT))
    expect = -9.81 / f * 0.1 / (np.radians(1.0) * 6371000.0)
    np.testing.assert_allclose(u[0], expect, rtol=1e-6)
    np.testing.assert_allclose(v[0], 0, atol=1e-12)
    assert np.isnan(geostrophic(np.zeros((1, 3, 3)), np.arange(3.0), np.array([-1.0, 0.0, 1.0]))[0]).all()


def test_barycentric_far_points_bounded():
    """Grid cells far off the mesh (land, other basins) are found outside
    without searching the whole mesh; inside points interpolate a plane exactly."""
    from coho.evaluation.ocean.geostrophy import _barycentric
    gx, gy = np.meshgrid(np.linspace(0, 1, 41), np.linspace(0, 1, 41))
    x, y = gx.ravel(), gy.ravel()
    k = np.arange(40 * 41).reshape(40, 41)[:, :40].ravel()   # lower-left corner of each square
    tris = np.r_[np.c_[k, k + 1, k + 42], np.c_[k, k + 42, k + 41]]
    px = np.r_[0.3337, 0.71, 0.05, 5.0, 40.0, -30.0]
    py = np.r_[0.5113, 0.2, 0.93, 5.0, -20.0, 60.0]
    nodes, w, inside = _barycentric(x, y, tris, px, py, radius=0.1)
    assert inside.tolist() == [True, True, True, False, False, False]
    f = 2.0 * x - 3.0 * y + 1.0
    got = (w * f[nodes]).sum(axis=1)[inside]
    assert np.allclose(got, 2.0 * px[:3] - 3.0 * py[:3] + 1.0)


def test_station_maps(tmp_path):
    from coho.evaluation.stations import station_maps as sm
    c = syn.cfg(tmp_path)
    fix = tmp_path / f"M{c['project_id']}" / "fix"
    fix.mkdir(parents=True)
    rows = ["1 1 1 1 1 1 1 1 1 !flags", "8 !nsta",
            "1 -160.57 55.34 0 ![WL,T],9459450,CO-OPS,Sand Point",
            "2 199.43 55.34 -1 ![T],9459450,CO-OPS,Sand Point",       # same station, sensor depth
            "3 -168.0 57.0 0 ![HS,TM01,DM,AIR_PRESSURE,WIND,T],46035,NDBC,Central Bering",
            "4 -165.4 64.5 0 ![WL],15565447,USGS,Nome River",
            "5 -170.0 60.0 0 ![XX],ABC1,NDBC,odd token",
            "6 187.112 51.988 0 ! modulation1",
            "7 196.639 54.798 -4.572 ![CU],CO-OPS,UNI1901",
            "8 190.0 58.0 0"]
    (fix / "station.in").write_text("\n".join(rows) + "\n")
    lines = sm.read_station_lines(fix / "station.in")
    assert len(lines) == 8
    assert [s["has_id"] for s in lines] == [True, True, True, True, True, False, False, False]
    assert lines[6]["tokens"] == ["CU"] and lines[6]["name"] == "UNI1901"
    assert sm.run_station_maps(c)
    o = sm.out_dir(c)
    for k in ("water_level", "water_temperature", "air_pressure", "wind", "wave_height",
              "wave_period", "wave_direction"):
        assert (o / f"stations_{k}.jpg").exists(), k
    assert (o / "stations_other_xx.jpg").exists() and (o / "stations_no_id.jpg").exists()
    assert not (o / "stations_salinity.jpg").exists() and (o / "stations.done").exists()
    df = pd.read_csv(o / "stations.csv")
    assert df.loc[df["index"] == 2, "kinds"].item() == "water_temperature"
    import matplotlib.pyplot as plt
    calls = []
    orig = sm._map
    sm._map = lambda cfg, ss, extent, bnd, title, *a, **k: calls.append((title, len(ss)))
    try:
        sm.run_station_maps(c)
    finally:
        sm._map = orig
    assert ("Water temperature stations (2: 1 CO-OPS, 1 NDBC)", 2) in calls   # Sand Point once
    # one colour per kind, the time-series colours
    from coho.evaluation.stations.station_skill import VAR_PLAN
    from coho.evaluation.waves.wave_skill_ww3 import WAVE_VAR_PLAN
    assert sm.KINDS["water_level"][2] == VAR_PLAN["WL"]["color"]
    assert sm.KINDS["salinity"][2] == VAR_PLAN["S"]["color"]
    assert sm.KINDS["air_pressure"][2] == VAR_PLAN["AIR_PRESSURE"]["color"]
    assert sm.KINDS["wave_height"][2] == WAVE_VAR_PLAN["HS"][4]
    assert len({v[3] for v in sm.KINDS.values()}) == len(sm.KINDS)       # distinct markers


def test_skill_maps(tmp_path):
    from coho.evaluation.stations import skill_maps as km
    c = syn.cfg(tmp_path, station_skill_map_limits={"water_level": {"rmse": [0, 0.5], "bias": [-0.3, 0.3]}})
    fix = tmp_path / f"M{c['project_id']}" / "fix"
    fix.mkdir(parents=True)
    (fix / "station.in").write_text("1 1 1 1 1 1 1 1 1 !f\n4 !n\n"
        "1 199.43 55.34 0 ![WL,T],9459450,CO-OPS,Sand Point\n"
        "2 199.43 55.34 -1 ![T],9459450,CO-OPS,Sand Point\n"
        "3 193.6 53.9 0 ![WL],9462620,CO-OPS,Unalaska\n"
        "4 192.0 57.0 0 ![HS,TM01,DM],46035,NDBC,Central Bering\n")
    df = pd.DataFrame({"station_id": ["9459450", "9459450", "9462620", "9459450"],
                       "variable": ["water_level", "water_temperature", "water_level", "water_temperature"],
                       "depth_m": [0.0, 0.0, 0.0, -1.0], "r2": [0.98, 0.9, 0.95, 0.7],
                       "rmse": [0.09, 0.8, 0.12, 1.5], "bias": [0.0, -0.4, 0.05, -1.0],
                       "start": "2024-10-01", "end": "2025-09-30"})
    out = tmp_path / "skill"
    out.mkdir()
    made = km.draw_skill_maps(c, df, out, "skill_map")
    assert made == ["skill_map_water_level.jpg", "skill_map_water_temperature.jpg"]
    assert km._limits(c, "water_level", "bias", [1, 2]) == (-0.3, 0.3)
    assert km._limits(c, "salinity", "r2", [0.5]) == (0.0, 1.0)
    lo, hi = km._limits(c, "salinity", "bias", [-2.0, 1.0])
    assert lo == -hi and hi > 1.9
    w = pd.DataFrame({"station_id": ["46035"] * 3, "variable": ["HS", "TM01", "DM"],
                      "r2": [0.9, 0.6, 0.5], "rmse": [0.4, 1.1, 30], "bias": [0.1, -0.5, 10]})
    assert len(km.draw_skill_maps(c, w, out, "wave_skill_map")) == 3
    assert km.draw_skill_maps(c, df.assign(station_id="000"), out) == []      # no position


def test_sst_surface_field(tmp_path):
    """The LEO SST cut keeps water / ice / land from l2p_flags (ice bit 4,
    land bit 2), across the 180 meridian, and compare_sst reads it."""
    import xarray as xr
    from coho.evaluation.ocean.download_sst import _has_surface, _subset_to_domain
    lon = np.arange(-179.5, 180, 1.0)
    lat = np.arange(40.5, 80, 1.0)
    sst = np.full((1, lat.size, lon.size), 275.0, "f4")
    fl = np.zeros((1, lat.size, lon.size), "i2")
    fl[0, lat > 65, :] = 4                       # ice north of 65N
    fl[0, :, (lon > -160) & (lon < -150)] |= 2   # a band of land
    sst[0, lat > 65, :] = np.nan
    sst[0, (lat > 50) & (lat < 52), :] = np.nan  # cloud
    raw = tmp_path / "raw.nc"
    ds = xr.Dataset({"sea_surface_temperature": (("time", "lat", "lon"), sst),
                     "l2p_flags": (("time", "lat", "lon"), fl)},
                    coords={"time": [0], "lat": lat, "lon": lon})
    ds["l2p_flags"].attrs = {"flag_meanings": "microwave land ice invalid_radiance",
                             "flag_masks": np.array([1, 2, 4, 256], "i2")}
    ds.to_netcdf(raw)
    out = tmp_path / "leosst_20250215.nc"
    _subset_to_domain(raw, out, 170.0, 210.0, 45.0, 75.0, "360")
    assert _has_surface(out)
    c = xr.open_dataset(out)
    s, t = c["surface"].values[0], c["sst"].values[0]
    la, lo = c["lat"].values, c["lon"].values
    assert lo.min() >= 170 and lo.max() <= 210                       # across 180
    band = (lo > 200) & (lo < 210)                                     # land band (wins over ice)
    assert (s[la > 65][:, ~band] == 1).all() and (s[:, band] == 2).all()
    water = s == 0
    assert np.isnan(t[water & ((la > 50) & (la < 52))[:, None]]).all()   # cloud: water, no SST
    assert np.isfinite(t[water & (la < 50)[:, None]]).all()
