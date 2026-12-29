#!/bin/bash --login
# =============================================================================
# SLURM array for tidal_analysis Stage 1: one task per block of nodes. Least-squares
# tidal fit of the water level of those nodes over the whole window.
# Rendered/submitted by submit_tides.py
# =============================================================================
#SBATCH -D {{WORKDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH --array=1-{{NTASKS}}%{{ARRAY_THROTTLE}}
#SBATCH -n 1
#SBATCH --mem={{MEM}}
#SBATCH -t {{WALLTIME}}
#SBATCH -o {{LOGDIR}}/tides_chunk_%a.out
#SBATCH -e {{LOGDIR}}/tides_chunk_%a.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

export PYTHONUNBUFFERED=1   # prints reach the log even if the job is killed

set -e

CHUNK=$(sed -n "${SLURM_ARRAY_TASK_ID}p" {{MANIFEST}})
echo "=== tidal maps: task ${SLURM_ARRAY_TASK_ID} -> node block ${CHUNK} ==="

{{PY}} {{SCRIPT}} --config {{CONFIG_DIR}} chunk --chunk "${CHUNK}"

echo "=== done block ${CHUNK} ==="
