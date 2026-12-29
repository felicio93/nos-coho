#!/bin/bash --login
# =============================================================================
# SLURM job for collocate_gliders Stage 2: merge the group files, skill,
# plots, sentinel. Rendered/submitted by submit_collocate_gliders.py
# =============================================================================
#SBATCH -D {{WORKDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH -n 1
#SBATCH --mem={{MEM}}
#SBATCH -t {{WALLTIME}}
#SBATCH -o {{LOGDIR}}/gld_merge.out
#SBATCH -e {{LOGDIR}}/gld_merge.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

export PYTHONUNBUFFERED=1   # prints reach the log even if the job is killed

set -e

echo "=== collocate_gliders merge: $(date) ==="

{{PY}} {{SCRIPT}} --config {{CONFIG_DIR}} merge

echo "=== collocate_gliders merge complete: $(date) ==="
