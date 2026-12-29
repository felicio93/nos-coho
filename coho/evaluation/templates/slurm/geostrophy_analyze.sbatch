#!/bin/bash --login
# =============================================================================
# SLURM job for compare_geostrophy Stage 2: model and altimetry geostrophic currents,
# maps, skill, sections and the daily GIF (frames in parallel,
# geostrophy_workers). Rendered/submitted by submit_geostrophy.py
# =============================================================================
#SBATCH -D {{WORKDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH -n 1
#SBATCH -c {{CPUS}}
#SBATCH --mem={{MEM}}
#SBATCH -t {{WALLTIME}}
#SBATCH -o {{LOGDIR}}/geo_ana.out
#SBATCH -e {{LOGDIR}}/geo_ana.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

export PYTHONUNBUFFERED=1   # prints reach the log even if the job is killed

set -e

echo "=== geostrophy comparison: $(date) ==="
{{PY}} {{SCRIPT}} --config {{CONFIG_DIR}} analyze
echo "=== geostrophy comparison complete: $(date) ==="
