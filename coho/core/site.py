"""
coho/core/site.py
=================
HPC site settings that are not about compiling: the `site:` block of the
machine profile named by build.yaml (`build.machine`, default hercules).

    site:
      cores_per_node: 192          # for job cards made by --new-project
      slurm:
        partition: batch           # default partition of the job cards
        qos: normal                # default QOS ("" = none)
        clusters: c6               # adds -M <clusters> to sbatch / squeue /
                                   # sacct / scancel ("" = local cluster)
        memory: false              # false: drop #SBATCH --mem lines (whole-node
                                   # scheduling without memory requests, Gaea)
      downloads: login             # login: downloads run anywhere;
                                   # dtn: only on hosts whose name has dtn_hint
      dtn_hint: dtn
      dtn_host: hercules-dtn.hpc.msstate.edu   # named in the error message

`configure(cfg)` is called once by the coho command after the config is
loaded; the SLURM helpers then read the cluster option from here.
"""

import re
from pathlib import Path

DEFAULT_MACHINE = "hercules"

_DEFAULTS = {
    "cores_per_node": 80,
    "slurm": {"partition": "hercules-2", "qos": "", "clusters": "",
              "memory": True},
    "downloads": "dtn",
    "mpi_python": {"setup": ["module load intel-oneapi-compilers/2022.2.1",
                             "module load intel-oneapi-mpi/2021.7.1"],
                   "srun": "srun --mpi=pmi2"},
    "dtn_hint": "dtn",
    "dtn_host": "",
}

_SITE = None          # set by configure()


def machine_name(cfg: dict) -> str:
    b = cfg.get("build") if isinstance(cfg, dict) else None
    if isinstance(b, dict) and b.get("machine"):
        return str(b["machine"])
    return str((cfg or {}).get("machine") or DEFAULT_MACHINE)


def load_site(cfg: dict) -> dict:
    """The machine profile's site block merged over the defaults."""
    from coho.build.recipe import load_machine
    name = machine_name(cfg)
    try:
        prof = load_machine(name)
    except FileNotFoundError:
        prof = {}
    s = prof.get("site") or {}
    out = {k: (dict(v) if isinstance(v, dict) else v)
           for k, v in _DEFAULTS.items()}
    for k, v in s.items():
        if k == "slurm" and isinstance(v, dict):
            out["slurm"].update({kk: ("" if vv is None else vv)
                                 for kk, vv in v.items()})
        else:
            out[k] = v
    out["name"] = prof.get("name", name)
    return out


def configure(cfg: dict) -> dict:
    global _SITE
    _SITE = load_site(cfg)
    return _SITE


def site() -> dict:
    return _SITE if _SITE is not None else load_site({})


def mpi_python() -> dict:
    """{'setup': shell lines, 'srun': launcher} for MPI Python jobs
    (mpi4py of the plot env)."""
    m = site().get("mpi_python") or {}
    d = _DEFAULTS["mpi_python"]
    return {"setup": "\n".join(m.get("setup", d["setup"]) or []),
            "srun": m.get("srun") or d["srun"]}


def cluster_args() -> list:
    """['-M', '<clusters>'] when the site needs it, else []."""
    c = str(site()["slurm"].get("clusters") or "")
    return ["-M", c] if c else []


_MEM_LINE = re.compile(r"(?m)^#SBATCH[ \t]+--mem(-per-cpu)?[= ].*\n?")


def adapt_job_script(text: str) -> str:
    """A rendered job script made fit for the site: without its
    #SBATCH --mem / --mem-per-cpu lines where memory may not be requested
    (site.slurm.memory: false)."""
    mem = site()["slurm"].get("memory", True)
    if str(mem).lower() in ("false", "0", "no"):
        text = _MEM_LINE.sub("", text)
    return text


def cluster_opt() -> str:
    """The same as a string for shell commands ('' or '-M c6 ')."""
    a = cluster_args()
    return (" ".join(a) + " ") if a else ""
