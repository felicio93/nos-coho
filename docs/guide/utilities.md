# Utilities


Stand-alone tools in `utils/` (not workflow steps; run them by hand):

| Tool | Purpose |
|------|---------|
| `compare_runs.py timeseries` | water level (CO-OPS) and water temperature (CO-OPS, NDBC; sensor depth) at every station, observation plus one line per run, bias / RMSE / R² in the legend, one y range per variable over all stations (`--yrange temp=0,20` fixes it), skill CSV per variable |
| `compare_runs.py maps` | side-by-side GIFs (2 x 2 for four runs) of 2D fields or 3D fields at a layer (`--vars temperature salinity verticalVelocity`, or `--vars all` for every `plot_outputs_vars` entry; ranges from the first run's `plot_outputs_vars`), whole mesh and `plot_zooms`; `--max-mb 10` thins frames until each GIF fits. Reads new I/O (`out2d`, per-variable files) and old I/O (UFS `schout_*.nc`), in any mix, so standalone and UFS runs compare directly. Wave fields of a UFS SCHISM+WW3 run (`sigWaveHeight`, `meanWavePeriod`, `meanWaveDirection`, `peakPeriod`) come from WW3's `*.out_grd.ww3.nc`, next to a WWM run's `out2d` fields; `--vars all` adds them when a run has WW3 output. Ice fields of a UFS SCHISM+CICE run (`iceTracer_2` concentration, `iceTracer_1` thickness, `iceTracer_3` snow, `iceVelocityX/Y`: the MICE names) come from CICE's daily history, each node taking the value of its CICE cell as in `compare_seaice`; list the MICE run first so its `plot_outputs_vars` supply the ice entries. Frames already drawn are kept, so a rerun only draws the missing ones. Run on a compute node |
| `compare_runs.py sst` | surface temperature of every run against the LEO L3S satellite SST (`obs/sst_leo` of the first run that has it), each day all runs and the satellite share: daily frames (satellite, each run, each run minus satellite) as a GIF, the time-mean difference map per run, daily / monthly / whole-period bias, RMSE and r over the satellite pixels inside the mesh (CSV), and a daily skill timeseries. Model value: daily mean (default, as `compare_sst`) or `--sst-match noon`. Run on a compute node |
| `compare_runs.py waves` | NDBC wave height, mean period (TM01 / APD) and mean direction at the wave stations of the first run's `station.in`: observation plus one line per run, from SCHISM+WWM `wwm_sta_*.nc` or UFS SCHISM+WW3 `ww3.*_tab.nc` (any mix), bias / RMSE / R² in the legend (direction: wrapped differences, circular R²), `wave_skill.csv` and a median-over-stations summary |
| `compare_runs.py altimetry` | satellite altimeter Hs against every run on the collocations all runs share (each run's `P{id}_collocate_altimetry`, filtered with its `altimetry_plot_*` settings): scatter per run with skill and fit, skill table (common and each run's own points; bias, RMSE, scatter index, R², slope), monthly skill, error by observed Hs, maps of the mean difference per box (`--bin-deg`) |
| `compare_runs.py seaice` | sea-ice concentration of every run against NOAA/NSIDC, from each run's `compare_seaice` (MICE or CICE, any mix), on the days all runs share (so a run that stopped early is compared over its own period): extent, integrated ice-edge error, concentration bias and RMSE in one timeseries figure, summary and monthly tables, side-by-side GIFs of the daily maps and of model minus NSIDC |
| `compare_runs.py fixmaps` | the `inspect_mesh` plots of every run tiled one panel per run |
| `compare_runs.py argo` | Argo profile matrix and skill histograms with one colour per run, on the profiles all runs collocated |

`maps` and `sst` draw in parallel (`--workers`). Each worker holds every
run's mesh and draws all of its triangles, about 1.7 KB per triangle and
run: ~12 GB per worker for two runs of the 3.6 M-element Alaska mesh. The
tool lowers `--workers` to what fits in the job's memory (the SLURM
allocation, else the node's available memory) and prints the number it
uses; on Gaea C6 (384 GB) that is about 28 workers for two runs of that
mesh.
| `make_variant.py` | a variant project from a base: same model with other boundary flags, or (`--model`) another model on the same mesh and inputs; see [Variant projects](running.md#variant-projects-sharing-inputs) |
| `renew_hycom_inputs.py --root $R --new NN [--from MM]` | right after `make_variant`: gives the variant its own HYCOM-derived inputs instead of the base's links (own `raw/hycom/`; HYCOM stacks, `hotstart.nc`, open-boundary `*.th.nc`, `*_nu.nc` and their sentinels removed so `--phase all` makes them again), or with `--from MM` takes them from project MM (links; `hotstart.nc` copied). Used to rebuild M10-M15 as M20-M25 with the detided ESPC daily means (`hycom_espc_source`) |
| `refresh_monitors.py <project dir>` | re-render `auto_hotstart.py` in every run folder without `run.done` from the current template, keeping each folder's settings (previous file kept as `auto_hotstart.py.prev`); a running monitor keeps its code, the next group uses the new one |
| `ww3_depth_override.py` | a `ww3_depth_override` file (node,depth) for `gen_ww3_mesh`: the nodes at a given depth (e.g. the mesh's 3 m minimum-depth floor), optionally only those within `--within-km` of water deeper than `--near-depth` (exposed to swell) or inside `--box` areas, get `--new-depth` in WW3's mesh only (SCHISM keeps the hgrid). `--plot` maps the whole domain with the changed nodes in red, plus zooms of the largest groups |
| `mesh_node_report.py --hgrid fix/hgrid.gr3 --node N` (or `--lonlat LON LAT`) | element geometry around one node (where a model blew up): area, shortest and longest edge, smallest and largest angle of each element sharing it, against its neighbours (area relative to the median within `--rings`) and the whole mesh (percentiles), the depth change along its edges, zero or negative areas in single precision (as WW3 stores the nodes), the node on a boundary or not; whole-mesh sliver counts; `--map` zooms the elements coloured by smallest angle |
| `merge_source_nc.py` | merge `source.nc` files (e.g. GloFAS rivers of `gen_source` plus a USGS gauge); run after `gen_source`, before `setup_run` |
| `check_config_templates.py` | consistency checks of `templates/` |
| `check_mesh_orientation.py` | clockwise / zero-area elements of a mesh |
| `glofas2schism_shp2csv.ipynb`, `shape2station.ipynb` | GloFAS shapefile -> `source_glofas.csv` / `source_schism.csv`; shapefile -> `station.in` |

`python -m coho.core.vgrid_eval --hgrid fix/hgrid.gr3 --candidates
docs/vgrid_candidates_alaska.yaml [--maps DIR]` scores candidate vertical
grids (cost, layer jumps, rx1, shelf layers) before a run.
`python -m coho.models.schism.run.prewet_sources --config <cfg>` reports how
often each river source element was dry in a run.
