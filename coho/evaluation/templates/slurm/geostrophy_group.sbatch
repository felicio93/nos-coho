#!/bin/bash --login
# =============================================================================
# SLURM array for compare_geostrophy Stage 1: one task per run group. The model's daily
# water level (tides removed, inverse barometer added) on the altimetry grid.
# Rendered/submitted by submit_geostrophy.py
# =============================================================================
#SBATCH -D {{WORKDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH --array=1-{{NTASKS}}%{{ARRAY_THROTTLE}}
#SBATCH -n 1
#SBATCH --mem={{MEM}}
#SBATCH -t {{WALLTIME}}
#SBATCH -o {{LOGDIR}}/geo_grp_%a.out
#SBATCH -e {{LOGDIR}}/geo_grp_%a.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

export PYTHONUNBUFFERED=1   # prints reach the log even if the job is killed

set -e

GROUP=$(sed -n "${SLURM_ARRAY_TASK_ID}p" {{MANIFEST}})
echo "=== compare_geostrophy: task ${SLURM_ARRAY_TASK_ID} -> group ${GROUP} ==="

{{PY}} {{SCRIPT}} --config {{CONFIG_DIR}} group --group "${GROUP}"

echo "=== done ${GROUP} ==="
