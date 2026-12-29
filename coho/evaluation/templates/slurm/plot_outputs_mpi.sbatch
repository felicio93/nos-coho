#!/bin/bash --login
# =============================================================================
# SLURM MPI job for plot_outputs Stage 1 (parallel frame generation).
# Each MPI rank processes a subset of the output stack files independently.
# Rendered/submitted by coho.evaluation.fields.submit_plot_outputs.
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
#SBATCH -o {{LOGDIR}}/plot_outputs_mpi.out
#SBATCH -e {{LOGDIR}}/plot_outputs_mpi.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

export PYTHONUNBUFFERED=1   # prints reach the log even if the job is killed

set -e

# MPI environment for mpi4py (machine profile site.mpi_python.setup; on
# Hercules Intel MPI so mpi4py finds the PMI2 interface).
{{MPI_PY_SETUP}}

echo "=== plot_outputs MPI frames: $(date) ==="
echo "  Nodes: ${SLURM_JOB_NUM_NODES}  Ranks: ${SLURM_NTASKS}"

{{MPI_PY_SRUN}} {{PY}} {{SCRIPT}} --config {{CONFIG_DIR}} mpi-frames

echo "=== plot_outputs MPI frames complete: $(date) ==="
