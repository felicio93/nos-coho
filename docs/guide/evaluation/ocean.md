# Evaluation: ocean state

Code in `coho/evaluation/ocean/`; settings in `postprocess.yaml`, switches in `steps.yaml`. Back to [Evaluation](index.md).

## `download_sst` → `compare_sst`

LEO L3S-DY satellite SST vs model
daily mean (two-stage SLURM: frames then GIF).
`download_sst` also keeps a surface field from the product's `l2p_flags`
(water, ice, land; the ice bit is the CMC sea-ice analysis above 15 %), so the
satellite panel shows sea ice white, cloud (water with no SST) gray and land
beige (`compare_sst_ice_color`, `_cloud_color`, `_land_color`). Files made before
it are downloaded again unless `download_sst_surface: false`.

## `download_argo` → `collocate_argo` → `plot_argo`

OCSTrack 3-D
collocation of T/S profiles. `plot_argo` draws the location map, skill
histograms, profile matrix and skill maps, and per float: `tracks/<float>.jpg`
(its profiles on the whole domain, coloured by time) and
`sections/<float>_<var>.jpg` (that map, then depth-time sections of Argo,
model and model - Argo). The float number comes from the raw GDAC daily files
`download_argo` keeps (`obs/argo/<region>/raw/`); without them the per-float
figures are skipped. Profiles inside the domain box but outside the mesh are
left out.

## `download_gliders` → `collocate_gliders`

(all with 3D output):
glider temperature and salinity from an ERDDAP glider server
(`gliders_server`, default the U.S. IOOS Glider DAC, no login) over the
domain box, the delayed-mode dataset of a deployment when it exists, its
quality flags (`<var>_qc` or QARTOD) applied. A glider samples along a
sawtooth path, so each dive or climb is averaged in depth bins
(`gliders_bin_m`, 2 m) that keep their own time, position and depth, and
every bin is compared with the model at that time, position and depth
(OCSTrack 3D point collocation; new I/O stacks or old I/O schout). One
SLURM task per run group, then the merge: `collocated_<var>.nc`,
`gliders_skill.csv` (per variable, deployment and `gliders_depth_bands`),
track map of all gliders (no legend), one map per glider coloured by time
(`tracks/`), scatter, error by depth and monthly depth-time sections along
each track with the month's track map on top (`sections/`) in
`P{ID}/P{ID}_collocate_gliders/`. Points inside the domain box but outside
the mesh (over land or beyond the coast) are left out at the merge. Data in
`gliders_obs_dir` (default `M{ID}/obs/gliders`; several runs can share
one folder). `utils/compare_runs.py gliders` compares runs on their
common points.

## `download_adt` → `compare_geostrophy`

(all models, off by
default): surface geostrophic currents against satellite altimetry.
`download_adt` gets daily gridded absolute dynamic topography (DUACS,
Copernicus Marine `geostrophy_dataset`, 0.125°, with the ice flag) over
the domain box to `geostrophy_obs_dir`; it needs a free Copernicus
Marine account (`copernicusmarine login` once, in coho_main; this is not
the CDS/ECMWF key of ERA5). `compare_geostrophy` (one SLURM task per run
group, then one job) takes the model's daily mean water level with the
tides removed (`tidal_constants.nc` of `tidal_analysis`, so run that
first; `geostrophy_detide`) and the inverse barometer added from the
model's air pressure (`geostrophy_ib`; altimetry has the dynamic
atmospheric correction removed), puts it on the altimetry grid (cells
with `geostrophy_min_nodes` nodes or more averaged, others linearly
interpolated at the centre; optional `geostrophy_smooth_km`), computes
u = -g/f dh/dy and v = g/f dh/dx for model and altimetry with the same
differences, removes each day's domain mean (datum), and leaves out
ice-flagged days, a coastal band (`geostrophy_coast_km`) and the
equatorial band. Outputs in `P{ID}/P{ID}_geostrophy/`: mean maps over the
days both have per cell, altimetry and model side by side
(`geostrophy_mean.jpg`) and their difference (`geostrophy_mean_difference.jpg`),
eddy kinetic energy (`geostrophy_eke.jpg`, ratio in `geostrophy_eke_ratio.jpg`),
one figure per season (`geostrophy_season_DJF.jpg` ...), skill maps (vector
correlation and veering in `geostrophy_skill_maps.jpg`, RMS vector difference
in `geostrophy_skill_rmsd.jpg`), daily spatial skill (`geostrophy_daily.csv/.jpg`),
a summary per `geostrophy_depth_bands`, the current across
`geostrophy_sections`, and a daily GIF. `utils/compare_runs.py
geostrophy` compares runs.

## `download_cold_pool_obs` → `cold_pool`

(all with 3D output, off by
default): bottom temperature on a shelf and the area colder than given
thresholds, e.g. the Bering Sea cold pool (bottom water below 2 °C).
One SLURM task per run group takes the model's bottom temperature
(deepest wet level) on the nodes inside the box (`cold_pool_lon` /
`cold_pool_lat`, default the domain box; either longitude convention)
between `cold_pool_depth_min` and `cold_pool_depth_max` (200 m), every
`cold_pool_every_hours` or as daily means (`cold_pool_match`). The
analysis job then writes to `P{ID}/P{ID}_cold_pool/`: the area colder
than each of `cold_pool_thresholds` (2, 1, 0, -1 °C) over time
(`cold_pool_area.csv` / `.jpg`; optionally only inside
`cold_pool_area_polygon`); daily maps as a GIF in the field-plot style
(discrete bands `cold_pool_levels`, blue below `cold_pool_isotherm` and
warm above, that isotherm thick and black, `cold_pool_isotherm2` dashed,
water deeper than the shelf grey, `cold_pool_isobaths`, the area below
the isotherm in a box); the mean over `cold_pool_summer_months` with the
observations on top. With station observations (a CSV per
`cold_pool_obs_url`, downloaded by `download_cold_pool_obs`, or
`cold_pool_obs_file`; column names in `cold_pool_obs_columns`), every
station gets the model at its time and place (nearest shelf node within
`cold_pool_obs_max_km`, linear in time): `cold_pool_survey.csv`, skill per
group with the share of stations below each threshold, observed and
model (`cold_pool_survey_skill.csv`), a scatter and a difference map.
The templates show the Bering Sea example with the public NOAA AFSC
bottom-trawl survey stations (eastern and northern Bering Sea, from the
`afsc-gap-products/coldpool` repository). `utils/compare_runs.py
coldpool` compares runs: area per threshold with one line per run, skill
on the stations all runs share, the summer means side by side.

