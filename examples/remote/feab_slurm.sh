#!/bin/bash
# FEAB on a SLURM cluster: solve a packed project, write the results file beside the ZIP.
#
#   sbatch --export=ALL,PACK=$HOME/feab/plate.feabpack.zip feab_slurm.sh
#
# PACK  = the project ZIP of FEAB (File > Pack for Another Computer, or `python -m feab pack project.feab.json`)
# FEAB  = the FEAB folder with its .venv (default: $HOME/FEAB, installed by `bash installer/install_linux.sh`)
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
WORK="${TMPDIR:-/tmp}/feab_${SLURM_JOB_ID:-$$}"
NCPUS="${SLURM_CPUS_PER_TASK:-$(nproc)}"
MEM_GB=""
if [ -n "${SLURM_MEM_PER_NODE:-}" ]; then              # in MB
    MEM_GB=$(( SLURM_MEM_PER_NODE * 85 / 100 / 1024 ))
fi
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
