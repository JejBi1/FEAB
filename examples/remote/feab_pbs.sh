#!/bin/bash
# FEAB on a PBS cluster (MetaCentrum and others): solve a packed project, write the results file beside the ZIP.
#
#   qsub -v PACK=/storage/brno2/home/$USER/feab/plate.feabpack.zip feab_pbs.sh
#
# PACK  = the project ZIP of FEAB (File > Pack for Another Computer, or `python -m feab pack project.feab.json`)
# FEAB  = the FEAB folder with its .venv (default: $HOME/FEAB, installed by `bash installer/install_linux.sh`)
# The resources below are an example; ask for the memory the model needs (the window shows the memory plan of a solve).
#PBS -N feab
#PBS -l select=1:ncpus=8:mem=32gb:scratch_local=20gb
#PBS -l walltime=12:00:00
#PBS -j oe
set -euo pipefail
: "${PACK:?give the project ZIP: qsub -v PACK=/path/project.feabpack.zip feab_pbs.sh}"
FEAB="${FEAB:-$HOME/FEAB}"
PY="$FEAB/.venv/bin/python"
WORK="${SCRATCHDIR:-${TMPDIR:-/tmp}}/feab_${PBS_JOBID:-$$}"
NCPUS="${NCPUS:-${PBS_NCPUS:-$(nproc)}}"
# the memory of the job (PBS gives it in kb); the solver gets 85 % of it, the rest is Python and the mesh
MEM_KB=$(qstat -f "${PBS_JOBID:-none}" 2>/dev/null | awk -F'= ' '/Resource_List.mem/ {print $2}' | sed 's/kb$//' || true)
case "$MEM_KB" in
    *gb) MEM_GB=$(( ${MEM_KB%gb} * 85 / 100 )) ;;
    *mb) MEM_GB=$(( ${MEM_KB%mb} * 85 / 100 / 1024 )) ;;
    ''|*[!0-9]*) MEM_GB="" ;;
    *) MEM_GB=$(( MEM_KB * 85 / 100 / 1048576 )) ;;
esac
export NUMBA_NUM_THREADS="$NCPUS" OMP_NUM_THREADS="$NCPUS"

mkdir -p "$WORK"
trap 'rm -rf "$WORK"' EXIT
cp "$PACK" "$WORK/"
cd "$WORK"
"$PY" -m feab version
ARGS=(run "$(basename "$PACK")" --save-results)
[ -n "$MEM_GB" ] && [ "$MEM_GB" -gt 0 ] && ARGS+=(--memory-gb "$MEM_GB")
rc=0
"$PY" -m feab "${ARGS[@]}" > feab_run.json || rc=$?
cp feab_run.json "$(dirname "$PACK")/" || true
cp ./*/*.feabres "$(dirname "$PACK")/" 2>/dev/null || echo "no results file (see feab_run.json)"
exit $rc
