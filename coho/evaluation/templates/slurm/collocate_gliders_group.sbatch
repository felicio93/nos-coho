#!/bin/bash --login
# =============================================================================
# SLURM array for collocate_gliders Stage 1: one task per run group.
# Glider depth bins of the group's dates collocated as 3D points with the
# model's temperature and salinity. Rendered/submitted by submit_collocate_gliders.py
# =============================================================================
#SBATCH -D {{WORKDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH --array=1-{{NTASKS}}%{{ARRAY_THROTTLE}}
#SBATCH -n 1
#SBATCH --mem={{MEM}}
#SBATCH -t {{WALLTIME}}
#SBATCH -o {{LOGDIR}}/gld_grp_%a.out
#SBATCH -e {{LOGDIR}}/gld_grp_%a.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

export PYTHONUNBUFFERED=1   # prints reach the log even if the job is killed

set -e

GROUP=$(sed -n "${SLURM_ARRAY_TASK_ID}p" {{MANIFEST}})
echo "=== collocate_gliders: task ${SLURM_ARRAY_TASK_ID} -> group ${GROUP} ==="

{{PY}} {{SCRIPT}} --config {{CONFIG_DIR}} group --group "${GROUP}"

echo "=== done ${GROUP} ==="
