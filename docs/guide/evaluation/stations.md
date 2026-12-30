# Evaluation: stations and tides

Code in `coho/evaluation/stations/`; settings in `postprocess.yaml`, switches in `steps.yaml`. Back to [Evaluation](index.md).

## `plot_stations`

Maps of the stations in `fix/station.in`, one figure per kind of data, in
`P{ID}/P{ID}_stations/`: every station line with an observation network id
(`[VARS],<id>,<SOURCE>,<name>` with CO-OPS, NDBC or USGS) goes on the map of
each of its variables (`stations_water_level.jpg`, `stations_water_temperature.jpg`,
`stations_salinity.jpg`, `stations_air_pressure.jpg`, `stations_wind.jpg`,
`stations_wave_height.jpg`, ...), labelled with its id. Each kind has its own
marker, and the colours of the `station_skill` / `wave_skill` time series. Station
lines without an id go on `stations_no_id.jpg`, labelled with their name or line
number. `stations.csv` lists every line. Needs only `fix/station.in` (and the mesh
for the coastline), so it can run before the model.

## `download_coops` / `download_ndbc` → `station_skill`

station time
series and `skill_metrics.csv` under `P{ID}/P{ID}_station_skill/`. By
default every figure of a variable has the same y-axis: the min/max of the
observed and model values of all stations in the window (+5 %), so
stations compare directly; the wind components share one range.
`station_skill_ylim: station` gives each figure its own range.
Skill maps: one figure per variable, R², RMSE and bias side by side at the
station positions of `fix/station.in`, labelled with the ids
(`skill_map_<variable>.jpg`; `wave_skill` draws `wave_skill_map_HS.jpg`,
`_TM01`, `_DM`). Colour limits per variable and metric in
`station_skill_map_limits`; anything not listed is automatic. `coho compare
stationskill` puts the runs side by side: per variable, R², RMSE and bias against
the station ids, one marker and colour per run (y ranges from the same setting).

## `download_coops_harcon` → `tidal_analysis`

(all models, off by
default): tidal harmonic analysis of the water level. Least squares with
UTide's nodal corrections and astronomical arguments at every time
(`coho/tidal/harmonic.py`; checked against `utide.solve` and against NOAA's
published constants at Adak): amplitudes in m, Greenwich phase lags in
degrees (UTC), as NOAA's `phase_GMT`. `tides_constituents` (default
M2 S2 N2 K2 K1 O1 P1 Q1 2N2 NU2 MU2 L2 M4 MS4 MN4 M6) is cut to what the
window can separate (Rayleigh criterion, with a message: a year keeps all,
a month drops K2, P1, NU2, MU2, L2); `tides_start` skips a spin-up.
**Maps** (`tides_maps`): a SLURM array over `tides_map_chunks` blocks of
nodes fits every node's water level from out2d / schout (values on the
hour, dry times left out, nodes valid less than `tides_min_fraction` of
the time blank), then one job writes `tidal_constants.nc` (amplitude,
phase per node and constituent) and `map_<C>.jpg` for
`tides_map_constituents` (amplitude, cotidal lines every
`tides_phase_interval` degrees, also for every `plot_zooms` box), all on one
colour scale: 0 to the largest amplitude of any constituent (99.9th
percentile over the nodes, so a few bad nodes cannot set it), rounded up to
0.5 m (`tides_map_vmax` sets it, e.g. to give several runs the same scale). Fitted
amplitudes above `tides_max_amplitude` (10 m) are failed fits: left out of
the scale and blank on the maps, with a count in the log. The node fit samples
the out2d output, so its time step matters: constituents that step cannot
determine (S2 sits exactly at the Nyquist frequency of 6-hourly output) stay in
the fit, which keeps the others clean, but are blank in `tidal_constants.nc` and
get no map, with a note in the log. Hourly out2d output resolves all of them;
the CO-OPS stations use the station output and are not affected.
**Stations**: the CO-OPS water-level stations of `fix/station.in`
(`download_coops` data and the model station output, sampled at the same
full hours) are fitted the same way: `tides_stations.csv` (observed,
model and NOAA amplitude and phase, differences, complex error),
`tides_summary.csv` per constituent (phase statistics only where the
observed amplitude reaches `tides_min_amplitude`), scatter plots
with one axis range for all panels (`tides_amplitude.jpg`, `tides_phase.jpg`) and error maps
(`tides_error_map_<C>.jpg`). `download_coops_harcon` gets NOAA's
constants to `obs/coops_harcon/` (`tides_harcon_dir` to share them).
Needs `utide` in coho_main and coho_plot. `utils/compare_runs.py tides`
compares runs on their common stations: summary, error bars per
constituent, per-station amplitude and phase, maps side by side.

## `station.in` convention

`download_coops`, `download_ndbc` and `station_skill` read the comment of
each `station.in` line. A station is used only when it is exactly
`![VARS],<id>,<SOURCE>,<name>`, e.g.
`1 199.496 55.332 0.0 ![WL,T],9459450,CO-OPS,Sand Point` or
`10 182.532 57.034 0.0 ![T],46035,NDBC,Central Bering Sea`. Lines without a
bracket or without the id/source/name triplet are ignored.

VARS tokens: `WL`/`ELEV` (water level, CO-OPS), `T`/`TEMP` (water
temperature), `S`/`SAL`/`SALINITY` (salinity, CO-OPS), `air_pressure`/`PATM`,
`wind`; wave tokens `HS`, `TM01`/`TM02`, `DM` for `wave_skill`. `SOURCE` is
`CO-OPS` or `NDBC`. The model value comes from the `staout_*` column equal to
the station's line index in `station.in` (SCHISM order: 1 elev, 2 air
pressure, 3 windx, 4 windy, 5 T, 6 S). Surface variables use the `z=0`
entry; T/S use the shallowest non-zero depth entry (fallback `z=0`). NDBC has
no salinity.
