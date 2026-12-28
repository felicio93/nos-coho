"""
core/environment.py
===================
Shared environment plumbing for the workflow.

coho_main provides everything needed for --phase all from a single
conda environment without switching:
  - NCO/CDO:     data processing tools
  - cdsapi:      ERA5/GloFAS downloads
  - netcdf4/xarray/scipy: scientific computing
  - ocstrack:    Argo float collocation (DTN + interactive)
  - matplotlib/pandas: station skill plots + data manipulation

coho_plot adds:
  - cartopy:     geographic map projections (SLURM plot jobs)
  - imageio:     GIF assembly (SLURM plot jobs)
  - mpi4py:      MPI parallel frame generation (SLURM plot jobs)
  - gsw/dask:    Argo profile analysis (SLURM collocate jobs)

check_dtn() raises DtnRequiredError instead of sys.exit(1) so that
drivers can catch it and skip gracefully when running --phase all
on a login node with all steps.yaml flags set to true.
"""

import os
import shutil
import socket
import subprocess
import sys
from pathlib import Path


DTN_HOSTNAME_HINT = "dtn"


# =============================================================================
# Custom exception for DTN-only steps
# =============================================================================

class DtnRequiredError(RuntimeError):
    """Raised when a DTN-only step is attempted on a non-DTN node."""
    pass


# =============================================================================
# Runtime environment guards
# =============================================================================

def _downloads_here() -> bool:
    """True on a host where downloads may run: any host when the machine
    profile says downloads: login (e.g. Gaea, whose login nodes reach the
    internet), else only hosts whose name contains site dtn_hint."""
    from coho.core.site import site
    s = site()
    if str(s.get("downloads", "dtn")).lower() == "login":
        return True
    hint = str(s.get("dtn_hint") or DTN_HOSTNAME_HINT).lower()
    return hint in socket.gethostname().lower()


def check_dtn(what: str = "This step"):
    """Raise DtnRequiredError where downloads may not run, unless
    ALLOW_NON_DTN=1."""
    from coho.core.site import site
    hostname = socket.gethostname()
    if _downloads_here():
        print(f"  Host check: '{hostname}' may download. OK.")
        return
    if os.environ.get("ALLOW_NON_DTN") == "1":
        print("  Host check: not a DTN but ALLOW_NON_DTN=1 "
              "set. Proceeding.")
        return
    host = site().get("dtn_host") or "the data transfer node"
    raise DtnRequiredError(
        f"'{hostname}' is not a DTN. {what} needs internet.\n"
        f"  Run on the DTN: ssh {host} && conda activate coho_main\n"
        f"  Or bypass with: export ALLOW_NON_DTN=1"
    )


def is_dtn() -> bool:
    """Return True if the current host is a DTN or ALLOW_NON_DTN=1.

    Non-raising counterpart of check_dtn(), used by postprocess steps that
    print an [N/A] line and skip instead of failing.
    """
    return _downloads_here() or os.environ.get("ALLOW_NON_DTN") == "1"


def dtn_skip(step: str):
    """Print the standard [N/A] message for a DTN-only postprocess step."""
    print(
        f"[N/A]  {step}  "
        f"(DTN required — run separately on the DTN with:\n"
        f"         coho --run --phase postprocess "
        f"--only {step} --config <cfg>)"
    )


def check_cdsapi(
        api_url: str = "https://cds.climate.copernicus.eu/api"):
    """Verify cdsapi is importable and ~/.cdsapirc exists."""
    try:
        import cdsapi  # noqa: F401
    except ImportError:
        print("ERROR: cdsapi not installed. "
              "Run: conda install -c conda-forge cdsapi")
        sys.exit(1)
    cdsapirc = Path.home() / ".cdsapirc"
    if not cdsapirc.exists():
        print(f"ERROR: {cdsapirc} not found.")
        print("  Create it with your Copernicus credentials:")
        print(f"  url: {api_url}")
        print("  key: <your-api-key>")
        sys.exit(1)
    print("  CDS/EWDS API check: ~/.cdsapirc found. OK.")


def check_active_env(cfg: dict, step: str):
    """Soft-warn if the active conda env doesn't match envs.yaml."""
    expected = cfg.get("conda_envs", {}).get(step)
    if not expected:
        return
    active = os.environ.get("CONDA_DEFAULT_ENV", "")
    if active == expected:
        print(f"  Env check: '{active}' matches config. OK.")
        return
    print(f"  {'='*56}")
    print(f"  WARNING: wrong conda environment for {step}.")
    print(f"     active:   '{active or '(none)'}'")
    print(f"     expected: '{expected}'")
    print(f"  Activate:  conda activate {expected}")
    print(f"  {'='*56}")


def check_required_tools(tools, provider: str = "NCO/CDO"):
    """Ensure a list of CLI tools is on PATH."""
    missing = [t for t in tools if shutil.which(t) is None]
    if missing:
        print("ERROR: required command-line tools not found "
              "on PATH:")
        for t in missing:
            print(f"    - {t}")
        print(f"These are provided by {provider}. "
              f"Activate coho_main or 'module load nco cdo'.")
        sys.exit(1)


def env_python(cfg: dict, step: str,
               default: str = "coho_main") -> str:
    """Full path to the Python interpreter for a step's conda env."""
    conda_base = Path(cfg["conda_base"])
    env = cfg.get("conda_envs", {}).get(step, default)
    if env == "base":
        return str(conda_base / "bin" / "python")
    return str(conda_base / "envs" / env / "bin" / "python")


# =============================================================================
# Conda environment setup (coho --setup-envs)
# =============================================================================

ENV_SPECS = {
    "coho_main": {
        # Core scientific stack + everything needed for interactive
        # postprocess steps (station_skill, collocate_argo, etc.)
        # so --phase all works from a single environment.
        "conda_packages": [
            "python=3.11", "pyyaml", "python-dateutil",
            "nco", "cdo",
            "cdsapi", "netcdf4", "xarray", "scipy",
            "matplotlib", "pandas",
        ],
        # ocstrack: Argo float collocation (download_argo,
        # collocate_argo) and the ICESat-2 steps. pip-only, no conda-forge
        # package. >=1.3: get_icesat2 that does not hang on HPC firewalls
        # (1.2.0 does), the CICE model class, sea-ice freeboard, gliders;
        # 1.3.1: contiguous node-block reads (glider collocation ~7x faster).
        # earthaccess + h5py: download_icesat2 (NASA Earthdata search and
        # download, ATL10 HDF5).
        # utide: tidal harmonic analysis (tidal_analysis).
        # copernicusmarine: download_adt (Copernicus Marine altimetry).
        "pip_packages": ["ocstrack>=1.3.1", "earthaccess", "h5py", "utide",
                         "copernicusmarine"],
        "verify_imports": [
            "yaml", "dateutil", "cdsapi", "netCDF4",
            "xarray", "scipy",
            "matplotlib", "pandas",
            "ocstrack", "earthaccess", "h5py", "utide", "copernicusmarine",
        ],
        "verify_tools": [
            "ncks", "ncpdq", "ncap2", "ncrename",
            "ncatted", "ncrcat", "ncwa", "cdo",
        ],
    },
    "coho_plot": {
        # Full plotting stack for SLURM jobs that render frames
        # and assemble GIFs. Adds cartopy, imageio, mpi4py, gsw,
        # dask on top of what coho_main provides.
        "conda_packages": [
            "python=3.11", "xarray", "matplotlib",
            "cartopy", "imageio", "netcdf4", "h5netcdf",
            "pandas", "numpy", "pyyaml",
            "python-dateutil", "mpi4py",
            "gsw", "tqdm", "requests", "dask", "scipy",
        ],
        # ocstrack also in coho_plot for SLURM collocate jobs
        # that use the coho_plot interpreter (collocate_icesat2 needs >=1.3).
        "pip_packages": ["ocstrack>=1.3.1", "utide"],
        "verify_imports": [
            "xarray", "matplotlib", "cartopy", "imageio",
            "netCDF4", "pandas", "numpy", "yaml",
            "dateutil", "mpi4py", "gsw", "ocstrack", "utide",
        ],
        "verify_tools": [],
    },
}


def conda_exe(cfg: dict) -> Path:
    return Path(cfg["conda_base"]) / "bin" / "conda"


def _env_python_by_name(cfg: dict,
                         env_name: str) -> Path:
    if env_name == "base":
        return Path(cfg["conda_base"]) / "bin" / "python"
    return (Path(cfg["conda_base"]) / "envs"
            / env_name / "bin" / "python")


def existing_envs(conda: Path):
    result = subprocess.run(
        [str(conda), "env", "list"],
        capture_output=True, text=True)
    if result.returncode != 0:
        print(f"ERROR: '{conda} env list' failed: "
              f"{result.stderr.strip()}")
        sys.exit(1)
    names = set()
    for line in result.stdout.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.replace("*", " ").split()
        if parts:
            names.add(parts[0])
    return names


def create_env(conda: Path, name: str, packages):
    print(f"\n  Creating env '{name}' ...")
    cmd = ([str(conda), "create", "-y", "-n", name,
            "-c", "conda-forge"] + packages)
    print("  CMD:", " ".join(cmd))
    result = subprocess.run(cmd)
    if result.returncode != 0:
        print(f"  ERROR: failed to create env '{name}'.")
        return False
    print(f"  Created env '{name}'.")
    return True


def pip_install(cfg: dict, name: str,
                packages) -> bool:
    if not packages:
        return True
    py = _env_python_by_name(cfg, name)
    if not py.exists():
        print(f"  ERROR: interpreter not found for env "
              f"'{name}': {py}")
        return False
    cmd = ([str(py), "-m", "pip", "install", "--upgrade"]
           + list(packages))
    print(f"  pip install into '{name}': "
          f"{' '.join(packages)}")
    print("  CMD:", " ".join(cmd))
    result = subprocess.run(cmd)
    if result.returncode != 0:
        print(f"  ERROR: pip install into '{name}' "
              f"failed for: {packages}")
        return False
    return True


def verify_env(cfg: dict, name: str,
               spec: dict) -> bool:
    ok = True
    py = _env_python_by_name(cfg, name)
    if not py.exists():
        print(f"  ERROR: interpreter not found for env "
              f"'{name}': {py}")
        return False

    imports = spec.get("verify_imports", [])
    if imports:
        code = ("import " + ", ".join(imports)
                + "; print('ok')")
        result = subprocess.run(
            [str(py), "-c", code],
            capture_output=True, text=True)
        if result.returncode == 0:
            print(f"  [{name}] python imports OK: "
                  f"{', '.join(imports)}")
        else:
            ok = False
            print(f"  [{name}] MISSING python packages:")
            lines = result.stderr.strip().splitlines()
            print("    " + (lines[-1] if lines
                             else "(no details)"))

    tools   = spec.get("verify_tools", [])
    env_bin = py.parent
    for tool in tools:
        if (env_bin / tool).exists():
            continue
        result = subprocess.run(
            [str(conda_exe(cfg)), "run", "-n", name,
             "which", tool],
            capture_output=True, text=True)
        if result.returncode != 0:
            ok = False
            print(f"  [{name}] MISSING CLI tool: {tool}")
    if tools and ok:
        print(f"  [{name}] CLI tools OK: "
              f"{', '.join(tools)}")

    return ok


def setup_envs(cfg: dict):
    conda = conda_exe(cfg)
    if not conda.exists():
        print(f"ERROR: conda not found at {conda} "
              f"(check conda_base in envs.yaml)")
        sys.exit(1)

    referenced = set(cfg.get("conda_envs", {}).values())
    targets    = [e for e in referenced
                  if e in ENV_SPECS]
    unknown    = [e for e in referenced
                  if e not in ENV_SPECS
                  and e != "base"]

    print(f"\n{'='*60}")
    print(f"  Conda environment setup")
    print(f"  conda: {conda}")
    print(f"  envs referenced by config: "
          f"{sorted(referenced)}")
    print(f"{'='*60}")

    if unknown:
        print(f"  NOTE: no package spec for env(s): "
              f"{unknown}")
        print(f"        They will not be auto-created; "
              f"create them manually.")

    have   = existing_envs(conda)
    all_ok = True

    from coho.core.site import site as _site
    extra = (_site().get("conda_extra") or {})
    for name in targets:
        spec = dict(ENV_SPECS[name])
        if extra.get(name):           # machine-specific packages (site.conda_extra)
            spec["conda_packages"] = (list(spec.get("conda_packages", []))
                                      + [str(x) for x in extra[name]])
        if name in have:
            print(f"\n  Env '{name}' exists -> "
                  f"verifying libraries...")
            if not pip_install(
                    cfg, name,
                    spec.get("pip_packages", [])):
                all_ok = False
            if not verify_env(cfg, name, spec):
                all_ok = False
                print(f"  [{name}] verification found "
                      f"problems (see above).")
        else:
            if not create_env(
                    conda, name,
                    spec["conda_packages"]):
                all_ok = False
                continue
            if not pip_install(
                    cfg, name,
                    spec.get("pip_packages", [])):
                all_ok = False
            verify_env(cfg, name, spec)

    print(f"\n{'='*60}")
    if all_ok:
        print("  Environment setup complete. "
              "All required envs present & verified.")
    else:
        print("  Environment setup finished WITH ISSUES "
              "(see warnings above).")
    print(f"{'='*60}\n")
