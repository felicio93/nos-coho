# Evaluation: sea ice

Code in `coho/evaluation/ice/`; settings in `postprocess.yaml`, switches in `steps.yaml`. Back to [Evaluation](index.md).

## `download_seaice` → `compare_seaice`

(ice models: `schism_mice`, `schism_wwm_mice`, `ufs_schism_cice`):
NOAA/NSIDC sea-ice concentration CDR (25 km, daily) vs the model's daily
mean concentration (MICE `iceTracer_2` at the nodes; CICE `aice` of
`history/iceh.<date>.nc` taken at every SCHISM node from its CICE cell),
averaged onto the NSIDC cells covered by the mesh: daily maps (model and
NSIDC; model - NSIDC), both 15 % ice edges, extent / area / IIEE / bias /
RMSE (CSV + time series), GIFs, in `P{ID}/P{ID}_compare_seaice/`. Range:
`compare_seaice_start/end`; on by default for the ice models.

## `download_icesat2` → `collocate_icesat2`

(ice models: `schism_mice`, `schism_wwm_mice`, `ufs_schism_cice`):
ICESat-2 ATL10 along-track total freeboard (NASA Earthdata Login) vs the
model's floe freeboard from its ice and snow volumes and concentration;
skill, scatter, monthly skill and maps in `P{ID}/P{ID}_collocate_icesat2/`.
Range: `icesat2_start/end`; runs only when listed in `steps.yaml`.

