#!/bin/bash --login
# =============================================================================
# SLURM template for plot_transects Stage 2 (GIF assembly and location maps).
# Runs once, after the frames (--dependency=afterok).
# Rendered/submitted by coho.models.schism.postprocess.submit_plot_transects.
# =============================================================================
#SBATCH -D {{WORKDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH -n 1
#SBATCH --mem={{MEM}}
#SBATCH -t {{WALLTIME}}
#SBATCH -o {{LOGDIR}}/plot_transects_gif.out
#SBATCH -e {{LOGDIR}}/plot_transects_gif.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

set -e

echo "=== plot_transects GIF assembly ==="
{{PY}} {{SCRIPT}} --config {{CONFIG_DIR}} assemble
echo "=== plot_transects GIF assembly complete ==="
