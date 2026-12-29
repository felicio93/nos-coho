# Evaluation: model fields

Code in `coho/evaluation/fields/`; settings in `postprocess.yaml`, switches in `steps.yaml`. Back to [Evaluation](index.md).

## `diag_run_plots`

per-stack frames during the run (standalone
SCHISM only), enable before `setup_run`. SCHISM+WWM and UFS models do not
support in-run diagnostics (the flag is ignored with an `[N/A]` line).

## `plot_outputs`

full-run field GIFs (variable, layer, cadence from
`postprocess.yaml`). `layer` is `surface` (last level), `bottom` (first
wet level) or an integer index.

## `plot_transects`

(all with 3D output, off by default): vertical
sections along transects as frames and GIFs. Put SCHISM build-point
files in `fix/` named `transect_<name>.bp` (first line: number of points,
then `id lon lat value`; either longitude convention; `transect_<name>__<N>m.bp`
draws that one down to N m; give a depth-limited copy its own name, e.g.
`transect_<name>_1000m__1000m.bp`). Each point takes the `transects_n_nearest`
nearest nodes, inverse-distance weighted level by level; the level depths
are read from the output (`zCoordinates_*.nc` for new I/O, `zcor` in
schout), so LSC2 / SZ grids and the free surface are drawn as the model
has them; points off the mesh are left blank. `transects_vars` lists the
variables like `plot_outputs_vars` (any 3D node variable), plus
`crossTransectVelocity` (+ to the left of A -> B, the flow through the
section) and `alongTransectVelocity`; per entry optional `vmin`/`vmax`,
`levels` (discrete bands, drawn as filled contours) and `contours` (black
lines, e.g. `[2]`). One SLURM MPI job, one task per output file and
transect spread over the ranks (`slurm.plot_transects_max_ntasks`,
`plot_transects_ranks_per_node`); then one GIF per transect and variable
(`<name>_<var>.gif`), the time mean over all frames (`<name>_<var>_mean.jpg`: each
level's mean value drawn at its mean depth; a point and level needs a value in
half of the frames) and a location map per transect (`map_<name>.jpg`)
in `P{ID}/P{ID}_transects/`. The x axis is the distance from the first
point (A) in km, the y axis the depth, the bottom grey.

## `plot_river_flow`

maps of the river sources over the whole run in
`P{ID}/P{ID}_river_flow/`, one figure each: maximum, minimum and mean
prescribed discharge (log colour scale), the dates of the maximum and
minimum, and the % of output records in which the source element was dry
(`dryFlagElement`; `wetdry_elem` for old I/O), plus `river_sources.csv`.
Same boundaries, isobaths, padding and `plot_zooms` as the field plots,
over the mesh elevation in grey. Keys `river_flow_cmap`,
`river_flow_background_lim`, `river_flow_marker_size`, `river_flow_dpi`.

