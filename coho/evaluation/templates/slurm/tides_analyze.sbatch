#!/bin/bash --login
# =============================================================================
# SLURM job for tidal_analysis Stage 2: merge the node blocks, maps (drawn in
# parallel, tides_workers), CO-OPS stations against the observations and
# NOAA constants. Rendered/submitted by submit_tides.py
# =============================================================================
#SBATCH -D {{WORKDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH -n 1
#SBATCH -c {{CPUS}}
#SBATCH --mem={{MEM}}
#SBATCH -t {{WALLTIME}}
#SBATCH -o {{LOGDIR}}/tides_ana.out
#SBATCH -e {{LOGDIR}}/tides_ana.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

export PYTHONUNBUFFERED=1   # prints reach the log even if the job is killed

set -e

echo "=== tidal analysis: $(date) ==="
{{PY}} {{SCRIPT}} --config {{CONFIG_DIR}} analyze
echo "=== tidal analysis complete: $(date) ==="
