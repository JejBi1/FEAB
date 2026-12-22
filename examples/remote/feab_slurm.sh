#!/bin/bash
# FEAB on a SLURM cluster: solve a packed project, write the results file beside the ZIP.
#
#   sbatch --export=ALL,PACK=$HOME/feab/plate.feabpack.zip feab_slurm.sh
#
# PACK  = the project ZIP of FEAB (File > Pack for Another Computer, or `python -m feab pack project.feab.json`)
# FEAB  = the FEAB folder with its .venv (default: $HOME/FEAB, installed by `bash installer/install_linux.sh`;
#         a folder of the Linux setup .run works too)
# The job works in a new private folder (mktemp -d) on the node's temporary disk and Python runs isolated (-I), so
# files of other users in /tmp take no part. The results file <name of the ZIP>.feabres comes back beside the ZIP.
#SBATCH --job-name=feab
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
set -euo pipefail
: "${PACK:?give the project ZIP: sbatch --export=ALL,PACK=/path/project.feabpack.zip feab_slurm.sh}"
FEAB="${FEAB:-$HOME/FEAB}"
PY="$FEAB/.venv/bin/python"
[ -x "$PY" ] || PY="$FEAB/python/bin/python3"           # the Linux setup (.run)
NAME="$(basename -- "$PACK")"
case "$NAME" in                                          # the folder that `feab run` unpacks the ZIP into
    *.feabpack.zip) STEM="${NAME%.feabpack.zip}" ;;
    *) STEM="${NAME%.*}" ;;
esac
OUT="$(CDPATH= cd -- "$(dirname -- "$PACK")" && pwd -P)"  # absolute: the job changes its folder (no CDPATH)
NCPUS="${SLURM_CPUS_PER_TASK:-$(nproc)}"
MEM_GB=""
if [ -n "${SLURM_MEM_PER_NODE:-}" ]; then              # in MB
    MEM_GB=$(( SLURM_MEM_PER_NODE * 85 / 100 / 1024 ))
fi
export NUMBA_NUM_THREADS="$NCPUS" OMP_NUM_THREADS="$NCPUS"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/feab_XXXXXXXX")"     # a new folder with a random name, mode 700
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
