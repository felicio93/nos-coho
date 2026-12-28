"""Step registry, model applicability, the Phase 5 dispatcher, the template
checker, and the forwarding modules left at the old paths."""

import importlib
import importlib.util

import pytest
import yaml

from synthetic import ROOT


@pytest.fixture
def recorder(monkeypatch):
    """Replace every registry step function with a recorder; transfer node on."""
    from coho.evaluation import registry
    import coho.core.environment as env
    calls = []

    def function(self, model):
        def run(*args):
            calls.append((self.name, model, len(args)))
        return run

    monkeypatch.setattr(registry.Step, "function", function)
    monkeypatch.setattr(env, "is_dtn", lambda: True)
    return calls


def _cfg(tmp_path, model, **steps):
    return {"project_dir": str(tmp_path), "project_id": "99", "model_type": model, **steps}


def test_every_registry_target_exists():
    from coho.core import steps as S
    from coho.evaluation.registry import STEPS
    for step in STEPS:
        for model in S.models_for(step.name):
            t = step.target if isinstance(step.target, str) else step.target[model]
            mod, fn = t.split(":")
            assert callable(getattr(importlib.import_module(mod), fn)), t


def test_templates_list_exactly_the_applicable_steps():
    import coho.orchestrator as orch
    from coho.core import steps as S
    every = (orch.BUILD_STEPS | orch.SETUP_STEPS | orch.PREPROCESS_STEPS
             | orch.RUN_PHASE_STEPS | orch.POSTPROCESS_STEPS)
    for model in S.MODEL_TYPES:
        listed = set(yaml.safe_load((ROOT / "templates" / model / "config" / "steps.yaml").read_text()))
        assert listed == {s for s in every if S.applies(s, model)}, model


def test_template_checker_passes():
    spec = importlib.util.spec_from_file_location("cct", ROOT / "utils" / "check_config_templates.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.main() == 0


def test_dispatch_order_and_per_model_functions(tmp_path, recorder):
    from coho.evaluation import postprocess_phase
    cfg = _cfg(tmp_path, "ufs_schism_ww3", plot_outputs=True, wave_skill=True,
               collocate_altimetry=True, download_altimetry=True)
    postprocess_phase(cfg, tmp_path)
    assert [c[0] for c in recorder] == ["plot_outputs", "wave_skill", "download_altimetry",
                                        "collocate_altimetry"]
    assert recorder[1] == ("wave_skill", "ufs_schism_ww3", 2)       # (cfg, config_dir)
    assert recorder[2] == ("download_altimetry", "ufs_schism_ww3", 1)  # (cfg)


def test_ice_defaults(tmp_path, recorder, capsys):
    from coho.evaluation import postprocess_phase
    postprocess_phase(_cfg(tmp_path, "schism_mice"), tmp_path)
    assert [c[0] for c in recorder] == ["download_seaice", "compare_seaice"]
    out = capsys.readouterr().out
    assert "runs by default" in out and "needs a NASA Earthdata Login" in out
    recorder.clear()
    postprocess_phase(_cfg(tmp_path, "schism_mice", compare_seaice=False, download_seaice=False,
                           collocate_icesat2=True), tmp_path)
    assert [c[0] for c in recorder] == ["collocate_icesat2"]
    recorder.clear()
    postprocess_phase(_cfg(tmp_path, "schism"), tmp_path)                 # not an ice model
    assert recorder == []


def test_not_applicable_and_only(tmp_path, recorder, capsys):
    from coho.evaluation import postprocess_phase
    postprocess_phase(_cfg(tmp_path, "schism_2d", compare_sst=True, wave_skill=True,
                           station_skill=True), tmp_path)
    out = capsys.readouterr().out
    assert "[N/A]  compare_sst  (2D barotropic" in out
    assert "[N/A]  wave_skill  (not part of model_type=schism_2d)" in out
    assert [c[0] for c in recorder] == ["station_skill"]
    recorder.clear()
    postprocess_phase(_cfg(tmp_path, "schism", station_skill=True), tmp_path, only="compare_sst")
    assert [c[0] for c in recorder] == ["compare_sst"]


def test_waits_for_and_transfer_node(tmp_path, recorder, capsys, monkeypatch):
    import coho.core.environment as env
    from coho.evaluation import postprocess_phase
    postprocess_phase(_cfg(tmp_path, "schism", plot_argo=True), tmp_path)
    assert recorder == [] and "will run automatically" in capsys.readouterr().out
    d = tmp_path / "M99" / "P99" / "P99_collocate_argo"
    d.mkdir(parents=True)
    (d / "collocate_argo.done").touch()
    postprocess_phase(_cfg(tmp_path, "schism", plot_argo=True), tmp_path)
    assert [c[0] for c in recorder] == ["plot_argo"]
    recorder.clear()
    monkeypatch.setattr(env, "is_dtn", lambda: False)
    postprocess_phase(_cfg(tmp_path, "schism", download_coops=True), tmp_path)
    assert recorder == []


def test_refresh_markers_cover_every_step_folder():
    from coho.evaluation.registry import STEPS, sentinels
    folders = dict(sentinels())
    for s in STEPS:
        if s.folder:
            assert set(s.markers) <= set(folders[s.folder])


@pytest.mark.parametrize("old,new", [
    ("coho.models.schism.postprocess.cold_pool", "coho.evaluation.ocean.cold_pool"),
    ("coho.models.schism.postprocess.tides", "coho.evaluation.stations.tidal_analysis"),
    ("coho.models.schism.postprocess.plot_common", "coho.evaluation.plot_common"),
    ("coho.models.schism.postprocess.downloaders.coops", "coho.evaluation.stations.download_coops"),
    ("coho.models.schism_mice.postprocess.icesat2", "coho.evaluation.ice.icesat2"),
    ("coho.models.ufs_schism_ww3.postprocess.wave_skill", "coho.evaluation.waves.wave_skill_ww3"),
    ("coho.core.tides", "coho.tidal.harmonic"),
])
def test_old_module_names_still_work(old, new):
    o, n = importlib.import_module(old), importlib.import_module(new)
    assert o is n or getattr(o, "HarmonicFit", None) is getattr(n, "HarmonicFit", 0)


def test_old_dispatcher_names():
    from coho.evaluation import postprocess_phase
    for old in ("coho.models.schism.postprocess", "coho.models.schism_wwm.postprocess",
                "coho.models.ufs_schism_ww3.postprocess"):
        assert importlib.import_module(old).postprocess_phase is postprocess_phase


def _forwarders_with_cli():
    """(old module, new module) for every forwarder whose target has a command line."""
    import re
    out = []
    for p in sorted((ROOT / "coho").rglob("*.py")):
        m = re.search(r'run_module\("([\w.]+)"', p.read_text())
        if not m:
            continue
        tgt = ROOT / (m.group(1).replace(".", "/") + ".py")
        if 'if __name__ == "__main__":' in tgt.read_text():
            old = ".".join(p.relative_to(ROOT).with_suffix("").parts)
            out.append((old, m.group(1)))
    return out


@pytest.mark.parametrize("old,new", _forwarders_with_cli())
def test_old_module_names_run_as_scripts(old, new):
    """Job scripts written before the move run `python -m <old name>`: it must
    reach the moved module's command line (whether or not it has a main())."""
    import subprocess
    import sys
    r = subprocess.run([sys.executable, "-m", old, "--help"], cwd=ROOT,
                       capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stderr[-2000:]
    assert "usage" in r.stdout.lower()


def test_every_forwarder_uses_runpy():
    import re
    for p in (ROOT / "coho").rglob("*.py"):
        t = p.read_text()
        if "_il.import_module(" in t:
            assert re.search(r'run_module\("[\w.]+", run_name="__main__"', t), p
