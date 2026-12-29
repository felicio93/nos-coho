#!/bin/bash --login
# =============================================================================
# SLURM array template for plot_outputs_ww3 Stage 1 (per-file frame rendering).
# Each array task renders a block of *.out_grd.ww3.nc files (one file when
# there are at most plot_outputs_ww3_max_array_tasks). No MPI needed.
# =============================================================================
#SBATCH -D {{WORKDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH -q {{QOS}}
#SBATCH --array=1-{{NTASKS}}%{{ARRAY_THROTTLE}}
#SBATCH -n 1
#SBATCH --mem={{MEM}}
#SBATCH -t {{WALLTIME}}
#SBATCH -o {{LOGDIR}}/ww3frm_%a.out
#SBATCH -e {{LOGDIR}}/ww3frm_%a.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

export PYTHONUNBUFFERED=1   # prints reach the log even if the job is killed

set -e

# Task k renders manifest lines (k-1)*N+1 .. k*N (N = files per task, so the
# array stays within SLURM's MaxArraySize)
N={{FILES_PER_TASK}}
FIRST=$(( (SLURM_ARRAY_TASK_ID - 1) * N + 1 ))
LAST=$(( SLURM_ARRAY_TASK_ID * N ))
sed -n "${FIRST},${LAST}p" {{MANIFEST}} | while read -r NCFILE; do
    [ -n "${NCFILE}" ] || continue
    echo "=== plot_outputs_ww3 frames: task ${SLURM_ARRAY_TASK_ID} -> ${NCFILE} ==="
    {{PY}} {{SCRIPT}} --config {{CONFIG_DIR}} frames --file "${NCFILE}"
    echo "=== done ${NCFILE} ==="
done
