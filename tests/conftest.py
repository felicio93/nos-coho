import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
os.environ.setdefault("MPLBACKEND", "Agg")


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: end-to-end steps on synthetic runs (seconds each)")


@pytest.fixture
def fake_slurm(monkeypatch):
    """SlurmSubmitter without sbatch: scripts are rendered and written as
    usual, submissions are recorded and get job ids 1001, 1002, ..."""
    import coho.core.slurm as slurm
    calls = []
    monkeypatch.setattr(slurm.shutil, "which", lambda name: "/usr/bin/" + name)

    def submit(self, script_path, dependency=None):
        jid = 1001 + len(calls)
        calls.append({"script": Path(script_path), "dependency": dependency, "jobid": str(jid),
                      "text": Path(script_path).read_text()})
        return f"Submitted batch job {jid}"

    monkeypatch.setattr(slurm.SlurmSubmitter, "submit", submit)
    return calls
