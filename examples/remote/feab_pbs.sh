#!/bin/bash
# FEAB on a PBS cluster (MetaCentrum and others): solve a packed project, write the results file beside the ZIP.
#
#   qsub -v PACK=/storage/brno2/home/$USER/feab/plate.feabpack.zip feab_pbs.sh
#
# PACK  = the project ZIP of FEAB (File > Pack for Another Computer, or `python -m feab pack project.feab.json`)
# FEAB  = the FEAB folder with its .venv (default: $HOME/FEAB, installed by `bash installer/install_linux.sh`;
#         a folder of the Linux setup .run works too)
# The job works in a new private folder (mktemp -d) in the scratch of the job (SCRATCHDIR, else TMPDIR or /tmp) and
# Python runs isolated (-I), so files of other users take no part. The results file <name of the ZIP>.feabres comes back
# beside the ZIP.
# The resources below are an example; ask for the memory the model needs (the window shows the memory plan of a solve).
#PBS -N feab
#PBS -l select=1:ncpus=8:mem=32gb:scratch_local=20gb
#PBS -l walltime=12:00:00
#PBS -j oe
set -euo pipefail
: "${PACK:?give the project ZIP: qsub -v PACK=/path/project.feabpack.zip feab_pbs.sh}"
FEAB="${FEAB:-$HOME/FEAB}"
PY="$FEAB/.venv/bin/python"
[ -x "$PY" ] || PY="$FEAB/python/bin/python3"           # the Linux setup (.run)
NAME="$(basename -- "$PACK")"
case "$NAME" in                                          # the folder that `feab run` unpacks the ZIP into
    *.feabpack.zip) STEM="${NAME%.feabpack.zip}" ;;
    *) STEM="${NAME%.*}" ;;
esac
OUT="$(CDPATH= cd -- "$(dirname -- "$PACK")" && pwd -P)"  # absolute: the job changes its folder (no CDPATH)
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

WORK="$(mktemp -d "${SCRATCHDIR:-${TMPDIR:-/tmp}}/feab_XXXXXXXX")"     # a new folder with a random name, mode 700
# (its files get the usual permissions: the folder keeps them private, and the copies beside the ZIP are readable as before)
trap 'rm -rf -- "$WORK"' EXIT
if [ ! -d "$WORK" ] || [ -L "$WORK" ] || [ ! -O "$WORK" ]; then
    echo "$WORK is not a new private folder of this user: stopped" >&2
    exit 1
fi
cp -- "$PACK" "$WORK/$NAME"
cd "$WORK"
"$PY" -I -m feab version
RES="$WORK/$STEM/$STEM.feabres"
ARGS=(run "$NAME" --save-results "$RES")
[ -n "$MEM_GB" ] && [ "$MEM_GB" -gt 0 ] && ARGS+=(--memory-gb "$MEM_GB")
rc=0
"$PY" -I -m feab "${ARGS[@]}" > feab_run.json || rc=$?
cp -- feab_run.json "$OUT/" || true
if [ -f "$RES" ]; then
    if ! cp -- "$RES" "$OUT/"; then                 # the only copy of the results: the folder of the job is kept
        echo "the results file could not be copied to $OUT; it stays in $WORK on $(hostname)" >&2
        trap - EXIT
        [ $rc -ne 0 ] || rc=3
    fi
else
    echo "no results file (see feab_run.json)"
fi
exit $rc
