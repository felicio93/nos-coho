"""
coho compare
============
Side-by-side summary of several finished SCHISM runs (new I/O out2d, or
old I/O schout of UFS runs) on the same area, e.g. the 2D Norton Sound runs M31-M34.

    maps        one GIF per variable with one panel per run (2 x 2 for four
                runs), for the whole mesh and for each plot_zooms box of the
                first run's postprocess.yaml. Dry elements (dryFlagElement)
                are blank. Default variables: water level and depth-averaged
                U and V; --vars takes any plot_outputs_vars entry of the first
                run's postprocess.yaml (3D ones at their layer, e.g. surface
                temperature), with its colour range unless --range is given.
                --vars all: every plot_outputs_vars entry (as plot_outputs).
                --highlight VAR=THRESHOLD marks nodes above the value in
                magenta with their count and maximum (default: ice thickness
                iceTracer_1 above 10 m).
                Wave fields (sigWaveHeight, meanWavePeriod, meanWaveDirection,
                peakPeriod) of a UFS SCHISM+WW3 run are read from WW3's
                *.out_grd.ww3.nc (same node order as the hgrid); with --vars
                all they are added when a run has WW3 output. Ice fields of a
                UFS SCHISM+CICE run (iceTracer_1/2/3, iceVelocityX/Y, the MICE
                names) come from CICE's daily history, each node taking its
                CICE cell (as compare_seaice); list the MICE run first so its
                plot_outputs_vars give the ice entries.
                --max-mb thins the frames of a GIF evenly until it fits.
    timeseries  water level (CO-OPS) and water temperature (CO-OPS and NDBC,
                at the station's sensor depth as in station_skill) at every
                station of the first run's station.in: the observation and
                one line per run, bias / RMSE / R^2 in the legend, one y range
                per variable over all stations, plus a skill CSV per variable.
    sst         model surface temperature against the LEO L3S satellite SST
                (obs/sst_leo of the first run that has it) for every day all
                runs and the satellite share: daily frames (satellite, each
                run, each run minus satellite) as a GIF, the time-mean
                difference map per run, daily / monthly / whole-period skill
                (bias, RMSE, r over the satellite pixels inside the mesh) as
                CSV, and a daily skill timeseries.
    waves       NDBC wave height, mean period and direction at the wave
                stations of the first run's station.in: observation plus one
                line per run (SCHISM+WWM wwm_sta_*.nc, UFS SCHISM+WW3
                ww3.*_tab.nc), bias / RMSE / R^2 in the legend (direction:
                wrapped differences, circular R^2), wave_skill.csv.
    altimetry   satellite Hs against every run on the collocations all runs
                share (P{id}_collocate_altimetry, each run's plot filters):
                scatter per run, skill table (common and own points), monthly
                skill, bias by observed Hs, mean-difference maps.
    seaice      sea-ice concentration of every run against NOAA/NSIDC on the
                days all runs share, from each run's compare_seaice
                (MICE or CICE): extent, IIEE, bias, RMSE timeseries, summary
                and monthly tables, side-by-side GIFs of the daily maps and of
                model - NSIDC.
    icesat2     sea-ice total freeboard against ICESat-2 ATL10 along-track bins
                on the bins all runs share (each run's collocate_icesat2):
                skill table (common bins and each run's own), scatter per
                run, error by observed freeboard, monthly skill, and maps of
                the mean difference (longitudes as the first run's
                domain.yaml lon_reference).
    gliders     glider temperature and salinity (depth bins as 3D points) against
                every run on the points all runs share (each run's
                collocate_gliders): skill per variable and depth band,
                scatter per run, error by depth.
    coldpool    bottom temperature on the shelf (each run's cold_pool): the area
                colder than each threshold over time, one line per run, with
                its maximum and date; skill against the bottom temperature
                observations on the stations all runs share (per group, and
                the share of stations below each threshold); a scatter per
                run; the summer-mean maps side by side.
    tides       tidal constituents of the runs (each run's tidal_analysis) at the
                CO-OPS stations all runs share: summary per run and constituent
                (amplitude, phase and complex error against the observations
                and NOAA's constants), error bar charts, per-station amplitude
                and phase of --constituents, the runs' maps side by side.
    geostrophy  surface geostrophic currents of the runs against altimetry (each
                run's compare_geostrophy): summaries side by side, daily skill
                and the current across each section with one line per run, the
                mean, EKE and skill maps stacked.
    fixmaps     the start-up diagnostic maps (D{id}/D{id}_fix/*.jpg of
                inspect_mesh) tiled one panel per run.
    boundary    vertical velocity against distance from the open boundary:
                per node, the RMS over time of the surface w and of the
                largest |w| in the water column (dry nodes left out, the
                first --skip-days left out as spin-up); one line per run of
                the median and 90th percentile per distance bin, maps of the
                surface RMS near the open boundary, and boundary_w.csv.
    stationskill  the station skill of the runs (each run's station_skill and
                wave_skill tables): one figure per variable with R², RMSE and
                bias against the station ids, one marker and colour per run;
                station_skill_all.csv and a per-run summary.
    argo        the Argo profile matrix and skill histograms of plot_argo with
                one colour per run, on the profiles all runs collocated
                (P{id}/P{id}_collocate_argo/collocated_{var}[_clean].nc).

    coho compare maps --root $R --runs 31 32 33 34 --out DIR
    coho compare maps --root $R --runs 70 71 72 74 --out DIR         --vars temperature salinity verticalVelocity --every-hours 24 --max-mb 10
    coho compare timeseries --root $R --runs 31 32 33 34 --out DIR
    coho compare sst --root $R --runs 10 13 --out DIR --workers 16
    coho compare fixmaps --root $R --runs 70 71 72 74 --out DIR
    coho compare argo --root $R --runs 70 71 72 74 --out DIR
    coho compare boundary --root $R --runs 37 38 39 --out DIR

Run directories are found as $R/M{id}/R{id}/R{id}_*/outputs; observations
in $R/M{id}/obs/coops of the first run that has them. The project configs
are not loaded (only postprocess.yaml is read, for the zoom boxes, padding
and cadence), so this works for projects made before modelsetup.yaml.
The frames are drawn in parallel (--workers); run "maps" and "sst" on a
compute node. Each worker holds every run's mesh and draws all of its
triangles (~1.7 KB per triangle and run: ~12 GB for two runs of a 3.6 M
element mesh), so --workers is lowered automatically to what fits in the
job's memory (SLURM allocation, else the node's available memory).
"""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="coho compare", description=__doc__.split("\n\n")[0].split("\n", 3)[-1],
        epilog="Also: python -m coho.compare ..., or utils/compare_runs.py ... (same options).")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("maps", "timeseries", "sst", "waves", "altimetry", "seaice",
                 "icesat2", "gliders", "coldpool", "tides", "geostrophy", "fixmaps", "argo",
                 "boundary", "stationskill"):
        p = sub.add_parser(name)
        p.add_argument("--root", required=True,
                       help="folder holding the M{id} projects")
        p.add_argument("--runs", nargs="+", required=True,
                       help="project ids, panel order (row by row)")
        p.add_argument("--labels", nargs="+",
                       help="one label per run (default M{id})")
        p.add_argument("--out", required=True, help="output folder")
        if name in ("maps", "timeseries", "sst", "waves", "altimetry", "seaice",
                    "icesat2", "gliders", "coldpool", "geostrophy", "boundary"):
            p.add_argument("--start", help="YYYY-MM-DD (default: whole run)")
            p.add_argument("--end", help="YYYY-MM-DD, inclusive")
    m = sub.choices["maps"]
    m.add_argument("--vars", nargs="+",
                   help="variables (default: elevation, depthAverageVelX/Y); "
                        "others from the first run's plot_outputs_vars; 'all' "
                        "for every plot_outputs_vars entry")
    m.add_argument("--range", nargs="+",
                   help="colour range overrides, NAME=LO,HI")
    m.add_argument("--max-mb", type=float, default=None,
                   help="largest GIF size: frames are thinned evenly to fit")
    m.add_argument("--highlight", nargs="+",
                   help="mark nodes above a value in magenta, VAR=THRESHOLD "
                        "(default iceTracer_1=10, ice thicker than 10 m); "
                        "'none' turns the default off")
    m.add_argument("--every-hours", type=int, default=None,
                   help="frame cadence (default plot_outputs_every_hours)")
    m.add_argument("--elev-lim", type=float, default=1.5,
                   help="water level colour range +- (m)")
    m.add_argument("--vel-lim", type=float, default=0.5,
                   help="velocity colour range +- (m/s)")
    m.add_argument("--no-zoom", action="store_true",
                   help="only the whole mesh, not the plot_zooms boxes")
    m.add_argument("--workers", type=int, default=8)
    m.add_argument("--dpi", type=int, default=110)
    m.add_argument("--fps", type=int, default=4)
    t = sub.choices["timeseries"]
    t.add_argument("--resample", default="1h",
                   help="interval for the skill metrics")
    t.add_argument("--ts-vars", nargs="+", default=["wl", "temp"],
                   choices=sorted(TS_VARS), help="variables (default both)")
    t.add_argument("--ylim", default="global", choices=["global", "auto"],
                   help="global: one y range per variable over all stations "
                        "(as station_skill); auto: per figure")
    t.add_argument("--legend", nargs="+", default=["temp=lower left"],
                   help="legend position per variable, e.g. 'temp=lower left' "
                        "'wl=upper right' (default: temp lower left, wl upper "
                        "left)")
    t.add_argument("--yrange", nargs="+",
                   help="fixed y range per variable, e.g. temp=0,20 wl=-3,3 "
                        "(overrides --ylim for that variable)")
    s = sub.choices["sst"]
    s.add_argument("--sst-match", choices=["daily_mean", "noon"], default=None,
                   help="model value per day: mean of the day's outputs or the "
                        "one nearest 12:00 UTC (default sst_match of "
                        "postprocess.yaml, else daily_mean)")
    s.add_argument("--vmin", type=float, default=None,
                   help="SST colour range (default compare_sst_vmin)")
    s.add_argument("--vmax", type=float, default=None,
                   help="(default compare_sst_vmax)")
    s.add_argument("--diff-lim", type=float, default=3.0,
                   help="model - satellite colour range +- (°C)")
    s.add_argument("--frame-every-days", type=int, default=1,
                   help="one map frame every N days (0: skill only, no frames)")
    s.add_argument("--min-days", type=int, default=10,
                   help="pixels need this many days for the time-mean map")
    s.add_argument("--max-mb", type=float, default=25.0,
                   help="largest GIF size: frames are thinned evenly to fit")
    s.add_argument("--workers", type=int, default=8)
    s.add_argument("--dpi", type=int, default=110)
    s.add_argument("--fps", type=int, default=4)
    w = sub.choices["waves"]
    w.add_argument("--wave-vars", nargs="+", default=["hs", "tm01", "dm"],
                   choices=sorted(WAVE_TS), help="variables (default all three)")
    w.add_argument("--resample", default="1h",
                   help="interval for the skill metrics")
    al = sub.choices["altimetry"]
    al.add_argument("--bin-deg", type=float, default=0.5,
                    help="box size of the mean-difference maps (deg)")
    al.add_argument("--min-points", type=int, default=20,
                    help="points a box needs in the mean-difference maps")
    al.add_argument("--dpi", type=int, default=150)
    i2 = sub.choices["icesat2"]
    i2.add_argument("--bin-deg", type=float, default=0.5,
                    help="box size of the mean-difference maps (deg)")
    i2.add_argument("--min-points", type=int, default=10,
                    help="bins a map box or freeboard class needs")
    i2.add_argument("--fb-step", type=float, default=0.05,
                    help="width of the observed-freeboard classes (m)")
    i2.add_argument("--diff-lim", type=float, default=0.3,
                    help="colour limit of the difference maps (m)")
    i2.add_argument("--dpi", type=int, default=150)
    gl = sub.choices["gliders"]
    gl.add_argument("--vars", nargs="+", default=["temperature", "salinity"],
                    choices=["temperature", "salinity"])
    gl.add_argument("--depth-bands", nargs="+", type=float,
                    default=[0, 50, 200, 6000], help="edges of the depth bands (m)")
    gl.add_argument("--profile-dz", type=float, default=10.0,
                    help="depth bins of the error-by-depth plot (m)")
    gl.add_argument("--min-points", type=int, default=10,
                    help="points a depth bin needs in the error-by-depth plot")
    gl.add_argument("--dpi", type=int, default=150)
    sub.choices["geostrophy"].add_argument("--dpi", type=int, default=150)
    tdc = sub.choices["tides"]
    tdc.add_argument("--constituents", nargs="+", default=["M2", "K1"],
                     help="per-station figures and side-by-side maps of these")
    tdc.add_argument("--min-amp", type=float, default=0.01,
                     help="phase statistics only where the observed amplitude reaches this (m)")
    tdc.add_argument("--nbars", type=int, default=10,
                     help="constituents in the error bar charts (largest first)")
    tdc.add_argument("--frame-height", type=int, default=700)
    tdc.add_argument("--dpi", type=int, default=150)
    ss = sub.choices["stationskill"]
    ss.add_argument("--dpi", type=int, default=150)
    cpo = sub.choices["coldpool"]
    cpo.add_argument("--frame-height", type=int, default=700,
                     help="height of each run's summer-mean panel (px)")
    cpo.add_argument("--dpi", type=int, default=150)
    si = sub.choices["seaice"]
    si.add_argument("--frame-every-days", type=int, default=1,
                    help="one tiled frame every N days")
    si.add_argument("--frame-height", type=int, default=700,
                    help="height of each run's panel in the tiled frames (px)")
    si.add_argument("--max-mb", type=float, default=25.0,
                    help="largest GIF size: frames are thinned evenly to fit")
    si.add_argument("--fps", type=int, default=4)
    si.add_argument("--dpi", type=int, default=140)
    f = sub.choices["fixmaps"]
    f.add_argument("--panel-width", type=float, default=7.0,
                   help="width of one panel (inches)")
    f.add_argument("--dpi", type=int, default=130)
    g = sub.choices["argo"]
    g.add_argument("--argo-vars", nargs="+", default=["temperature", "salinity"],
                   choices=["temperature", "salinity"])
    g.add_argument("--max-depth", type=float, default=300.0,
                   help="deepest level in the plots and skill (m)")
    g.add_argument("--dpi", type=int, default=150)
    b = sub.choices["boundary"]
    b.add_argument("--var", default="verticalVelocity",
                   help="3D output variable (file prefix = variable name)")
    b.add_argument("--skip-days", type=float, default=1.0,
                   help="spin-up left out when --start is not given")
    b.add_argument("--max-km", type=float, default=30.0,
                   help="farthest distance from the open boundary")
    b.add_argument("--bin-km", type=float, default=1.0)
    b.add_argument("--near-km", type=float, default=2.0,
                   help="'near the boundary' band for the summary table")
    b.add_argument("--far-km", type=float, nargs=2, default=(15.0, 30.0),
                   help="reference band for the summary table")
    b.add_argument("--dpi", type=int, default=130)
    a = ap.parse_args(argv)
    if a.labels and len(a.labels) != len(a.runs):
        ap.error("--labels needs one label per run")
    if a.cmd == "timeseries":
        a.legend_loc = {}
        for r in a.legend:
            k, _, v = r.partition("=")
            if k not in TS_VARS or not v:
                ap.error(f"--legend {r}: use VAR=POSITION, e.g. 'temp=lower left'")
            a.legend_loc[k] = v
    _run(a.cmd)(a)


def _run(mode: str):
    """run_<mode> of coho.compare.<mode> (imported only when used)."""
    import importlib
    return getattr(importlib.import_module(f"coho.compare.{mode}"), f"run_{mode}")


if __name__ == "__main__":
    main()
