#!/bin/bash --login
# =============================================================================
# SLURM job for cold_pool Stage 2: merge the groups, area series, maps and
# GIF (frames drawn in parallel on the node, cold_pool_workers), comparison
# with the observations. Rendered/submitted by submit_cold_pool.py
# =============================================================================
#SBATCH -D {{WORKDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH -n 1
#SBATCH -c {{CPUS}}
#SBATCH --mem={{MEM}}
#SBATCH -t {{WALLTIME}}
#SBATCH -o {{LOGDIR}}/cpool_ana.out
#SBATCH -e {{LOGDIR}}/cpool_ana.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

export PYTHONUNBUFFERED=1   # prints reach the log even if the job is killed

set -e

echo "=== cold_pool analysis: $(date) ==="
{{PY}} {{SCRIPT}} --config {{CONFIG_DIR}} analyze
echo "=== cold_pool analysis complete: $(date) ==="
