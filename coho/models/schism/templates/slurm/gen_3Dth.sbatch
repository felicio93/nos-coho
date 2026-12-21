#!/bin/bash --login
# =============================================================================
# SLURM job array template for gen_3Dth (one task per group).
# Rendered/submitted by coho.models.schism.preprocess.gen_hycom_utils.
# gen_3Dth_from_nc.in is written per-group into I{ID}_{group_id}/ by
# gen_hycom_utils.py — it is already present in IDIR, no symlink needed.
# =============================================================================
#SBATCH -D {{WORKDIR}}
#SBATCH -J {{JOBNAME}}
#SBATCH -A {{ACCOUNT}}
#SBATCH -p {{PARTITION}}
#SBATCH --array=1-{{NGROUPS}}
#SBATCH -n 1
#SBATCH --mem={{MEM}}
#SBATCH -t {{WALLTIME}}
#SBATCH -o {{LOGDIR}}/gen_3Dth_%a.out
#SBATCH -e {{LOGDIR}}/gen_3Dth_%a.err
#SBATCH --mail-user={{MAILUSER}}
#SBATCH --mail-type=NONE

set -e

# Load runtime libraries
{{RUNTIME_MODULES}}

# The utilities crash with the default stack size
ulimit -s unlimited || echo "WARNING: could not raise the stack limit"

# Map array index to group ID via manifest
GROUP=$(sed -n "${SLURM_ARRAY_TASK_ID}p" {{MANIFEST}})
echo "=== gen_3Dth: array task ${SLURM_ARRAY_TASK_ID} -> group ${GROUP} ==="

IDIR={{IBASEDIR}}/I{{PID}}_${GROUP}
cd "${IDIR}" || { echo "ERROR: cannot cd to ${IDIR}"; exit 1; }
echo "Working dir: $(pwd)"

# Skip if already completed
if [ -f "gen_3Dth.done" ]; then
    echo "gen_3Dth.done exists -- already complete, exiting."
    exit 0
fi

# Symlink fixed mesh files from fix/
for f in hgrid.gr3 hgrid.ll vgrid.in estuary.gr3; do
    [ -L "$f" ] || ln -sf {{FIXDIR}}/$f .
done

# gen_3Dth_from_nc.in is already in IDIR (written by gen_hycom_utils.py)
# — no symlink needed, just verify it exists
if [ ! -f "gen_3Dth_from_nc.in" ]; then
    echo "ERROR: gen_3Dth_from_nc.in not found in ${IDIR}"
    echo "  Run:  coho --run --only gen_3Dth --config <cfg>"
    exit 1
fi

# Symlink executable from bin/
[ -L "{{GEN3DTH_EXE}}" ] || ln -sf {{BINDIR}}/{{GEN3DTH_EXE}} .

echo ""
echo "  Executable: {{GEN3DTH_EXE}}  (expects UNPACKED float HYCOM data)"
echo ""

# Run the executable in its own folder: gen_hotstart, gen_3Dth and gen_nudge
# can run at the same time in the same group folder, and the utilities all
# write fort.11 / fort.20 (fatal errors / log) there; a shared folder lost
# one job's error messages to another's.
W=work_gen_3Dth
mkdir -p "$W"
for f in hgrid.gr3 hgrid.ll vgrid.in estuary.gr3 gen_3Dth_from_nc.in {{GEN3DTH_EXE}}; do ln -sf "$(pwd)/$f" "$W/$f"; done
for f in SSH_*.nc TS_*.nc UV_*.nc; do if [ -e "$f" ]; then ln -sf "$(pwd)/$f" "$W/$f"; fi; done
# set -e would end the job the moment the utility exits non-zero, before
# its fort.11 / fort.20 messages are printed below: catch the status.
(cd "$W" && rm -f fort.11 elev2D.th.nc uv3D.th.nc TEM_3D.th.nc SAL_3D.th.nc)
set +e
(cd "$W" && ./{{GEN3DTH_EXE}})
rc=$?
set -e

# A Fortran `stop` exits with status 0, so the exit code alone cannot tell
# success from failure.  The utilities write fatal errors to fort.11, which
# is created for every run and stays empty on success.
if [ "$rc" -ne 0 ] || [ -s "$W/fort.11" ]; then
    echo "ERROR: {{GEN3DTH_EXE}} failed (exit status $rc)"
    if [ -s "$W/fort.11" ]; then
        echo "  fort.11 (fatal errors):"; head -n 20 "$W/fort.11"
    fi
    if [ -s "$W/fort.20" ]; then
        echo "  last lines of fort.20 (log):"; tail -n 5 "$W/fort.20"
    fi
    exit 1
fi
for f in elev2D.th.nc uv3D.th.nc TEM_3D.th.nc SAL_3D.th.nc; do
    if [ ! -s "$W/$f" ] || ncdump -h "$W/$f" | grep -q "UNLIMITED ; // (0 currently)"; then
        echo "ERROR: $f is missing or has no time records"
        exit 1
    fi
done

for f in elev2D.th.nc uv3D.th.nc TEM_3D.th.nc SAL_3D.th.nc; do mv -f "$W/$f" .; done

# Write sentinel on success
touch gen_3Dth.done
echo "=== gen_3Dth complete for group ${GROUP} ==="
