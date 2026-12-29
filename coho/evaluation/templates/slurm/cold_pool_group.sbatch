#!/bin/bash --login
# =============================================================================
# SLURM array for cold_pool Stage 1: one task per run group. The model's
# bottom temperature on the shelf nodes of the cold_pool box.
# Rendered/submitted by submit_cold_pool.py
# =============================================================================
#SBATCH -D {{WORKDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH --array=1-{{NTASKS}}%{{ARRAY_THROTTLE}}
#SBATCH -n 1
#SBATCH --mem={{MEM}}
#SBATCH -t {{WALLTIME}}
#SBATCH -o {{LOGDIR}}/cpool_grp_%a.out
#SBATCH -e {{LOGDIR}}/cpool_grp_%a.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

export PYTHONUNBUFFERED=1   # prints reach the log even if the job is killed

set -e

GROUP=$(sed -n "${SLURM_ARRAY_TASK_ID}p" {{MANIFEST}})
echo "=== cold_pool: task ${SLURM_ARRAY_TASK_ID} -> group ${GROUP} ==="

{{PY}} {{SCRIPT}} --config {{CONFIG_DIR}} group --group "${GROUP}"

echo "=== done ${GROUP} ==="
