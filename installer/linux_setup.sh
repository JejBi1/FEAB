#!/bin/sh
# FEAB @VERSION@ (@COMMIT@) for Linux x86-64: an installer in one file (this script + a tar.xz archive). It needs no
# internet, no Python and no admin rights. Built by installer/build_linux.py.
set -u
DATA="${XDG_DATA_HOME:-$HOME/.local/share}"
DEFAULT="$DATA/FEAB"
TARGET="$DEFAULT"; MENU=1; ACTION=install
CODE="python feab feab_plugins modules"          # replaced completely by an update
MARK=.feab-install                               # list of the installed files

usage() {
    cat <<EOF
FEAB @VERSION@ (@COMMIT@) for Linux x86-64
  sh $(basename "$0") [--target DIR] [--no-menu]     install or update (default: $DEFAULT)
  sh $(basename "$0") --uninstall [--target DIR]     remove it; your own files in the folder stay
EOF
}
die() { echo "FEAB: $*" >&2; exit 1; }

while [ $# -gt 0 ]; do
    case "$1" in
        --target) [ $# -ge 2 ] || die "--target needs a folder"; TARGET="$2"; shift ;;
        --target=*) TARGET="${1#--target=}" ;;
        --no-menu) MENU=0 ;;
        --uninstall) ACTION=uninstall ;;
        -h|--help) usage; exit 0 ;;
        *) usage >&2; exit 1 ;;
    esac
    shift
done
[ -n "$TARGET" ] || die "--target needs a folder"
case "$TARGET" in /*) ;; *) TARGET="$(pwd)/$TARGET" ;; esac
case "$0" in /*) SELF="$0" ;; *) SELF="$(pwd)/$0" ;; esac
DESKTOP="$DATA/applications/feab.desktop"

if [ "$ACTION" = uninstall ]; then
    [ -f "$TARGET/$MARK" ] || die "no installation of this setup in $TARGET"
    cd "$TARGET" || exit 1
    for d in $CODE; do rm -rf "./$d"; done
    while IFS= read -r f; do [ -d "./$f" ] || rm -f "./$f"; done < "$MARK"
    sort -r "$MARK" | while IFS= read -r f; do [ -d "./$f" ] && rmdir "./$f" 2>/dev/null; done
    rm -f "./$MARK"
    if [ -f "$DESKTOP" ] && grep -qF "Exec=\"$TARGET/feab-ui\"" "$DESKTOP"; then rm -f "$DESKTOP"; fi
    cd / && rmdir "$TARGET" 2>/dev/null
    echo "FEAB was removed from $TARGET"
    exit 0
fi

[ "$(uname -s)-$(uname -m)" = Linux-x86_64 ] || die "this setup is for Linux x86-64 (here: $(uname -s) $(uname -m))"
for c in tar xz sha256sum tail awk; do
    command -v "$c" >/dev/null 2>&1 || die "the command $c is missing (packages xz-utils, tar, coreutils, gawk)"
done
GLIBC="$(getconf GNU_LIBC_VERSION 2>/dev/null | awk '{print $2}')"
[ -n "$GLIBC" ] || die "this Linux has no glibc (Alpine / musl is not supported)"
[ "$(printf '%s\n' "@GLIBC@" "$GLIBC" | sort -V | head -n 1)" = "@GLIBC@" ] ||
    die "glibc @GLIBC@ or newer is needed (here $GLIBC): use a newer distribution, or the ZIP with installer/install_linux.sh"
if [ -d "$TARGET" ] && [ ! -f "$TARGET/$MARK" ] && [ -n "$(ls -A "$TARGET")" ]; then
    die "$TARGET is not empty and holds no FEAB of this setup; choose another folder with --target"
fi
echo "FEAB @VERSION@ (@COMMIT@) -> $TARGET"
[ "$(tail -n +@LINES@ "$SELF" | sha256sum | cut -d' ' -f1)" = "@SHA256@" ] ||
    die "the file is damaged (wrong checksum): copy or download it again"
mkdir -p "$TARGET" || exit 1
FREE="$(df -Pk "$TARGET" | awk 'NR==2 {print $4}')"
[ "$FREE" -gt $((@SIZE_MB@ * 1024)) ] || die "not enough space in $TARGET: @SIZE_MB@ MB are needed"
for d in $CODE; do rm -rf "${TARGET:?}/$d"; done
echo "unpacking (@SIZE_MB@ MB) ..."
tail -n +@LINES@ "$SELF" | tar -tJf - | sed 's#/$##' > "$TARGET/$MARK"      # first: an interrupted installation can be repeated
tail -n +@LINES@ "$SELF" | tar -xJf - -C "$TARGET" --no-same-owner || die "unpacking failed"

unset PYTHONHOME PYTHONPATH
cd "$TARGET" || exit 1
PY="$TARGET/python/bin/python3"
"$TARGET/feab-cli" version || die "FEAB does not start"
if [ $MENU = 1 ]; then
    "$PY" -E -s -c 'import sys; sys.path.insert(0, "installer"); import install, pathlib
print("menu entry:", *install.make_desktop_entry(pathlib.Path(sys.argv[1])))' "$TARGET"
fi
rc=0
"$PY" -E -s -c 'import sys; sys.path.insert(0, "installer"); import install, pathlib
d = install.doctor(pathlib.Path(sys.argv[1]))
print("Gmsh:", d.get("gmsh") or d); print("solver:", d.get("solver"))
print("CalculiX:", d.get("ccx") or "not found (needed only for nonlinear statics and hex20: package calculix-ccx, conda calculix, or FEAB_CCX)")
sys.exit(d.get("gmsh") != "ok")' "$TARGET" || rc=2
MISSING="$(ldd python/lib/python3.11/site-packages/PySide6/Qt/plugins/platforms/libqxcb.so 2>/dev/null | awk '/not found/ {print $1}' | sort -u | tr '\n' ' ')"
if [ -n "$MISSING" ] || [ $rc = 2 ]; then
    echo "Missing system libraries: ${MISSING:-see Gmsh above}"
    echo "  Debian / Ubuntu: sudo apt install libglu1-mesa libxcursor1 libxft2 libxinerama1 libegl1 libxcb-cursor0 libxkbcommon-x11-0 libxcb-icccm4 libxcb-keysyms1 libxcb-shape0"
fi
echo
echo "FEAB is installed. Window: $TARGET/feab-ui (or FEAB in the applications menu)"
echo "Command line: $TARGET/feab-cli   MCP server: $TARGET/feab-mcp"
exit $rc
