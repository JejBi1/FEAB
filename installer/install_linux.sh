#!/bin/bash
# FEAB installation on Linux (no admin rights): a virtual environment .venv in the FEAB folder, launchers feab / feab-ui /
# feab-mcp, a menu entry when the window is installed, and a check of Gmsh, the solver and CalculiX.
#
#   bash installer/install_linux.sh                    # default: the window only where a display is
#   bash installer/install_linux.sh --extras mcp,direct  # options of installer/install.py (--help)
#   bash installer/install_linux.sh --uninstall
#
# Python 3.11 or newer: python3.13 ... python3.11 or python3 on PATH, or FEAB_PYTHON=/path/python. On a cluster load a
# module first (MetaCentrum: module add python/3.11...) or use a Miniforge / conda Python in the home folder.
set -u
cd "$(dirname "$0")/.." || exit 1
unset PYTHONHOME PYTHONPATH

ok() { "$1" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 11) else 1)' >/dev/null 2>&1; }
PY=""
for c in "${FEAB_PYTHON:-}" python3.13 python3.12 python3.11 python3 python; do
    [ -n "$c" ] || continue
    if command -v "$c" >/dev/null 2>&1 && ok "$c"; then PY="$(command -v "$c")"; break; fi
done
if [ -z "$PY" ]; then
    echo "Python 3.11 or newer was not found. Install it (or load a module, or Miniforge in your home folder) and run"
    echo "this again; FEAB_PYTHON=/path/to/python3.11 picks one."
    exit 1
fi
echo "Python: $PY ($("$PY" -c 'import sys; print(sys.version.split()[0])'))"
if [ ! -x .venv/bin/python ] && ! "$PY" -c 'import venv' >/dev/null 2>&1; then
    echo "This Python has no venv module. Ask the administrator for python3-venv, or use a conda / Miniforge Python"
    echo "(FEAB_PYTHON=...). Without ensurepip alone the installer still works: it fetches pip from bootstrap.pypa.io."
    exit 1
fi
"$PY" installer/install.py "$@"
rc=$?
echo
case $rc in
    0) echo "FEAB is installed: ./feab-cli run project.feabpack.zip --save-results   (./feab-ui for the window)" ;;
    2) echo "FEAB is installed, but Gmsh does not start (see above): meshing will fail until that is fixed." ;;
    *) echo "The installation failed (code $rc)." ;;
esac
exit $rc
