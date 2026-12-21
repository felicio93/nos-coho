#!/bin/bash --login
# =============================================================================
# SLURM job template for gen_hotstart (single job, first group only).
# Rendered/submitted by coho.models.schism.preprocess.gen_hycom_utils.
# gen_hot_from_nc.in is read from bin/ (no stack ceiling inside it).
# =============================================================================
#SBATCH -D {{IDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH -n 1
#SBATCH --mem={{HOTSTART_MEM}}
#SBATCH -t {{HOTSTART_WALLTIME}}
#SBATCH -o {{LOGDIR}}/gen_hotstart.out
#SBATCH -e {{LOGDIR}}/gen_hotstart.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

set -e

# Load runtime libraries
{{RUNTIME_MODULES}}

# The utilities crash with the default stack size
ulimit -s unlimited || echo "WARNING: could not raise the stack limit"

echo "=== gen_hotstart for group {{GROUP}} ==="
echo "Working dir: $(pwd)"

# Skip if already completed
if [ -f "gen_hotstart.done" ]; then
    echo "gen_hotstart.done exists -- already complete, exiting."
    exit 0
fi

# Symlink fixed mesh files from fix/
for f in hgrid.gr3 hgrid.ll vgrid.in estuary.gr3; do
    [ -L "$f" ] || ln -sf {{FIXDIR}}/$f .
done

# Symlink .in file from bin/ and executable from bin/
[ -L "gen_hot_from_nc.in" ] || ln -sf {{BINDIR}}/gen_hot_from_nc.in .
[ -L "{{HOTSTART_EXE}}" ]   || ln -sf {{BINDIR}}/{{HOTSTART_EXE}} .

echo ""
echo "  Executable: {{HOTSTART_EXE}}  (expects UNPACKED float HYCOM data)"
echo ""

# Run the executable in its own folder: gen_hotstart, gen_3Dth and gen_nudge
# can run at the same time in the same group folder, and the utilities all
# write fort.11 / fort.20 (fatal errors / log) there; a shared folder lost
# one job's error messages to another's.
W=work_gen_hotstart
mkdir -p "$W"
for f in hgrid.gr3 hgrid.ll vgrid.in estuary.gr3 gen_hot_from_nc.in {{HOTSTART_EXE}}; do ln -sf "$(pwd)/$f" "$W/$f"; done
for f in SSH_*.nc TS_*.nc UV_*.nc; do if [ -e "$f" ]; then ln -sf "$(pwd)/$f" "$W/$f"; fi; done
# set -e would end the job the moment the utility exits non-zero, before
# its fort.11 / fort.20 messages are printed below: catch the status.
(cd "$W" && rm -f fort.11 hotstart.nc)
set +e
(cd "$W" && ./{{HOTSTART_EXE}})
rc=$?
set -e

# A Fortran `stop` exits with status 0, so the exit code alone cannot tell
# success from failure.  The utilities write fatal errors to fort.11, which
# is created for every run and stays empty on success.
if [ "$rc" -ne 0 ] || [ -s "$W/fort.11" ]; then
    echo "ERROR: {{HOTSTART_EXE}} failed (exit status $rc)"
    if [ -s "$W/fort.11" ]; then
        echo "  fort.11 (fatal errors):"; head -n 20 "$W/fort.11"
    fi
    if [ -s "$W/fort.20" ]; then
        echo "  last lines of fort.20 (log):"; tail -n 5 "$W/fort.20"
    fi
    exit 1
fi
if [ ! -s "$W/hotstart.nc" ]; then
    echo "ERROR: hotstart.nc was not written (log: $(pwd)/$W/fort.20)"
    exit 1
fi
mv -f "$W/hotstart.nc" .

# Write sentinel on success
touch gen_hotstart.done
echo "=== gen_hotstart complete ==="
