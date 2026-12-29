#!/bin/bash --login
# =============================================================================
# SLURM MPI job for plot_transects Stage 1 (vertical-section frames).
# The tasks (one per output file and transect) are spread over the ranks.
# Rendered/submitted by coho.evaluation.fields.submit_plot_transects.
# =============================================================================
#SBATCH -D {{WORKDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH -q {{QOS}}
#SBATCH -N {{NNODES}}
#SBATCH -n {{NTASKS}}
#SBATCH --mem-per-cpu={{MEM}}
#SBATCH -t {{WALLTIME}}
#SBATCH -o {{LOGDIR}}/plot_transects_mpi.out
#SBATCH -e {{LOGDIR}}/plot_transects_mpi.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

export PYTHONUNBUFFERED=1   # prints reach the log even if the job is killed

set -e

# MPI environment for mpi4py (machine profile site.mpi_python.setup; on
# Hercules Intel MPI so mpi4py finds the PMI2 interface).
{{MPI_PY_SETUP}}

echo "=== plot_transects MPI frames: $(date) ==="
echo "  Nodes: ${SLURM_JOB_NUM_NODES}  Ranks: ${SLURM_NTASKS}"

{{MPI_PY_SRUN}} {{PY}} {{SCRIPT}} --config {{CONFIG_DIR}} mpi-frames

echo "=== plot_transects MPI frames complete: $(date) ==="
