"""
coho/evaluation/registry.py
===========================
Every postprocessing (Phase 5) step, in the order the dispatcher runs them:
what it calls (per model where they differ), whether it needs the transfer
node, its default when steps.yaml has no line for it, what it waits for, its
output folder and marker files, and a one-line description.

The dispatcher (coho.evaluation.postprocess_phase), the orchestrator's step
list and --refresh, the template checker and the user guide's step table
all come from this list: a new step is added here once.
"""

from dataclasses import dataclass, field
from typing import Optional

from coho.core import steps as S

E = "coho.evaluation"


@dataclass(frozen=True)
class Step:
    name: str
    target: object                 # "module:function", or {model_type: "module:function"}
    args: str = "cfg_dir"          # "cfg": f(cfg); "cfg_dir": f(cfg, config_dir)
    dtn: bool = False              # downloads: transfer node / login node only
    default: Optional[bool] = None  # when steps.yaml has no line: None/False = off
    note_missing: str = ""         # printed when the step is off only for want of a line
    waits_for: Optional[tuple] = None   # (folder, marker): run only once it exists
    waits_note: str = ""
    folder: Optional[str] = None   # results in P{ID}/P{ID}_<folder>
    markers: tuple = field(default_factory=tuple)
    describe: str = ""
    slurm: bool = False            # submits SLURM jobs itself (for the docs table)

    @property
    def models(self):
        return S.models_for(self.name)

    def function(self, model: str):
        import importlib
        t = self.target if isinstance(self.target, str) else self.target[model]
        mod, fn = t.split(":")
        return getattr(importlib.import_module(mod), fn)


def _per_model(models, target):
    return {m: target for m in models}


STEPS = [
    Step("download_sst", f"{E}.ocean.download_sst:run_download_sst", args="cfg", dtn=True,
         describe="LEO L3S daily satellite SST over the domain"),
    Step("download_coops", f"{E}.stations.download_coops:run_download_coops", args="cfg", dtn=True,
         describe="NOAA CO-OPS station observations of fix/station.in"),
    Step("download_ndbc", f"{E}.stations.download_ndbc:run_download_ndbc", args="cfg", dtn=True,
         describe="NOAA NDBC buoy observations of fix/station.in"),
    Step("download_argo", f"{E}.ocean.download_argo:run_download_argo", args="cfg", dtn=True,
         describe="Argo float profiles (IFREMER GDAC via OCSTrack)"),
    Step("plot_outputs", f"{E}.fields.submit_plot_outputs:submit_plot_outputs",
         folder="plot_outputs", markers=("plot_outputs.done", ".frames_done"),
         describe="field GIFs of plot_outputs_vars (MPI frames + GIF)"),
    Step("plot_transects", f"{E}.fields.submit_plot_transects:submit_plot_transects",
         folder="transects", markers=("transects.done", ".frames_done"),
         describe="vertical sections along fix/transect*.bp (MPI frames + GIF)"),
    Step("download_coops_harcon", f"{E}.stations.tidal_analysis:run_download_coops_harcon",
         args="cfg", dtn=True, describe="NOAA harmonic constants of the CO-OPS stations"),
    Step("tidal_analysis", f"{E}.stations.submit_tidal_analysis:submit_tidal_analysis",
         folder="tides", markers=("tides.done",),
         describe="tidal maps and CO-OPS stations vs observations and NOAA constants"),
    Step("download_adt", f"{E}.ocean.geostrophy:run_download_adt", args="cfg", dtn=True,
         describe="Copernicus Marine gridded altimetry ADT (account needed)"),
    Step("compare_geostrophy", f"{E}.ocean.submit_geostrophy:submit_compare_geostrophy",
         folder="geostrophy", markers=("geostrophy.done",),
         describe="surface geostrophic currents vs altimetry"),
    Step("compare_sst", f"{E}.ocean.submit_compare_sst:submit_compare_sst",
         folder="compare_sst", markers=("compare_sst.done", ".frames_done"),
         describe="model vs satellite SST (daily frames + GIF, skill)"),
    Step("plot_stations", f"{E}.stations.station_maps:run_station_maps", args="cfg",
         folder="stations", markers=("stations.done",),
         describe="maps of the fix/station.in stations, one per kind of data, labelled by id"),
    Step("station_skill", f"{E}.stations.station_skill:run_station_skill",
         folder="station_skill", markers=("station_skill.done",),
         describe="CO-OPS / NDBC time series vs the model station output"),
    Step("plot_river_flow", f"{E}.fields.river_flow:run_plot_river_flow",
         folder="river_flow", markers=("plot_river_flow.done",),
         describe="river source maps over the run"),
    Step("collocate_argo", f"{E}.ocean.collocate_argo:run_collocate_argo",
         folder="collocate_argo", markers=("collocate_argo.done", ".daily_done", "plot_argo.done"),
         slurm=True, describe="Argo T/S profiles vs the model (OCSTrack)"),
    Step("plot_argo", f"{E}.ocean.argo_plots:run_plot_argo",
         waits_for=("collocate_argo", "collocate_argo.done"),
         waits_note="SLURM Stage 3 job queued (afterok on merge job) — will run automatically.",
         describe="Argo location map, skill histograms, profile matrix"),
    Step("download_gliders", f"{E}.ocean.gliders:run_download_gliders", args="cfg", dtn=True,
         describe="glider T/S from an ERDDAP glider server (IOOS Glider DAC)"),
    Step("collocate_gliders", f"{E}.ocean.submit_collocate_gliders:submit_collocate_gliders",
         folder="collocate_gliders", markers=("collocate_gliders.done",),
         describe="glider depth bins vs the model at their time, place and depth"),
    Step("download_cold_pool_obs", f"{E}.ocean.cold_pool:run_download_cold_pool_obs", args="cfg",
         dtn=True, describe="station bottom temperatures (e.g. a bottom-trawl survey)"),
    Step("cold_pool", f"{E}.ocean.submit_cold_pool:submit_cold_pool",
         folder="cold_pool", markers=("cold_pool.done",),
         describe="bottom temperature on the shelf, cold pool area, vs observations"),
    Step("plot_outputs_ww3", f"{E}.waves.submit_plot_outputs_ww3:submit_plot_outputs_ww3",
         folder="plot_outputs_ww3", markers=("plot_outputs_ww3.done", ".ww3_frames_done"),
         describe="WW3 field GIFs from *.out_grd.ww3.nc"),
    Step("wave_skill", {**_per_model(S.WWM, f"{E}.waves.wave_skill_wwm:run_wave_skill"),
                        **_per_model(S.WW3, f"{E}.waves.wave_skill_ww3:run_wave_skill")},
         folder="station_skill", markers=("wave_skill.done",),
         describe="NDBC wave height, period, direction vs the wave model"),
    Step("download_altimetry", f"{E}.waves.download_altimetry:run_download_altimetry", args="cfg",
         dtn=True, describe="ESA CCI along-track altimetry (significant wave height)"),
    Step("collocate_altimetry",
         {**_per_model(S.WWM, f"{E}.waves.collocate_altimetry_wwm:run_collocate_altimetry"),
          **_per_model(S.WW3, f"{E}.waves.collocate_altimetry_ww3:run_collocate_altimetry")},
         folder="collocate_altimetry",
         markers=("collocate_altimetry.done", ".daily_done", "plot_altimetry.done"),
         slurm=True, describe="altimetry Hs vs the wave model (OCSTrack)"),
    Step("plot_altimetry", f"{E}.waves.altimetry_plots:run_plot_altimetry",
         waits_for=("collocate_altimetry", "collocate_altimetry.done"),
         waits_note=("collocate_altimetry.done not found. Run collocate_altimetry first, then:\n"
                     "         coho --run --phase postprocess --only plot_altimetry --config <cfg>"),
         describe="altimetry scatter, skill, maps"),
    Step("download_seaice", f"{E}.ice.download_seaice:run_download_seaice", args="cfg", dtn=True,
         default=True, describe="NOAA/NSIDC sea-ice concentration CDR, daily"),
    Step("compare_seaice", f"{E}.ice.submit_compare_seaice:submit_compare_seaice", default=True,
         folder="compare_seaice", markers=("compare_seaice.done",),
         describe="model vs NSIDC ice concentration (maps, extent, IIEE, skill)"),
    Step("download_icesat2", f"{E}.ice.icesat2:run_download_icesat2", args="cfg", dtn=True,
         note_missing="add 'download_icesat2: true'; needs a NASA Earthdata Login",
         describe="ICESat-2 ATL10 along-track freeboard (Earthdata Login)"),
    Step("collocate_icesat2", f"{E}.ice.submit_collocate_icesat2:submit_collocate_icesat2",
         note_missing="add 'collocate_icesat2: true'; needs a NASA Earthdata Login",
         folder="collocate_icesat2", markers=("collocate_icesat2.done",),
         describe="model freeboard vs ICESat-2"),
]
BY_NAME = {s.name: s for s in STEPS}
# Steps that run during Phase 4 (auto_hotstart.py), listed with Phase 5.
RUN_TIME_STEPS = {"diag_run_plots": "field snapshots of diag_run_vars while the run goes on"}
NAMES = set(BY_NAME) | set(RUN_TIME_STEPS)


def sentinels():
    """[(folder, markers)] of the steps with results, for --refresh."""
    out = {}
    for s in STEPS:
        if s.folder:
            out.setdefault(s.folder, [])
            out[s.folder] += [m for m in s.markers if m not in out[s.folder]]
    return list(out.items())


def _models_label(models) -> str:
    labels = {S.ALL: "all", S.THREE_D: "all 3D (not `schism_2d`)", S.WAVES: "wave models (WWM, WW3)",
              S.WW3: "`ufs_schism_ww3`", S.ICE: "ice models (MICE, CICE)", S.MICE: "MICE models",
              S.CICE: "`ufs_schism_cice`", S.UFS: "UFS models", S.NATIVE: "non-UFS models"}
    return labels.get(frozenset(models), ", ".join(f"`{m}`" for m in sorted(models)))


def markdown_table() -> str:
    """The Phase 5 step table of the user guide (docs/guide/evaluation.md):
    `python -m coho.evaluation.registry` prints it."""
    rows = ["| Step | Runs | Models | What |", "|---|---|---|---|"]
    for s in STEPS:
        t = s.target if isinstance(s.target, str) else next(iter(s.target.values()))
        runs = "transfer / login node" if s.dtn else (
            "SLURM jobs" if s.slurm or t.split(":")[0].rsplit(".", 1)[-1].startswith("submit_")
            else "interactive")
        if s.default:
            runs += ", on unless switched off"
        rows.append(f"| `{s.name}` | {runs} | {_models_label(s.models)} | {s.describe} |")
    for name, what in RUN_TIME_STEPS.items():
        rows.append(f"| `{name}` | during the run (enable before `setup_run`) | "
                    f"{_models_label(S.models_for(name))} | {what} |")
    return "\n".join(rows)


if __name__ == "__main__":
    print(markdown_table())
