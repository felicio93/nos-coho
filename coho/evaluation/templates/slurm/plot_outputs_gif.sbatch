#!/bin/bash --login
# =============================================================================
# SLURM template for plot_outputs Stage 2 (serial GIF assembly).
# Runs once, after all frame tasks complete (--dependency=afterok).
# Rendered/submitted by coho.evaluation.fields.submit_plot_outputs.
# =============================================================================
#SBATCH -D {{WORKDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH -n 1
#SBATCH --mem={{MEM}}
#SBATCH -t {{WALLTIME}}
#SBATCH -o {{LOGDIR}}/plot_outputs_gif.out
#SBATCH -e {{LOGDIR}}/plot_outputs_gif.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

export PYTHONUNBUFFERED=1   # prints reach the log even if the job is killed

set -e

echo "=== plot_outputs GIF assembly ==="
{{PY}} {{SCRIPT}} --config {{CONFIG_DIR}} assemble
echo "=== plot_outputs GIF assembly complete ==="
