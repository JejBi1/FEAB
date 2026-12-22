"""A FEAB package to hand over (standard library only): a ZIP of the FEAB folder with `Install FEAB.bat` on top.

    python installer/package.py [--out dist] [--dry-run] [--include-untracked]

The files are those git tracks (`git ls-files --cached`, the working-tree versions), so `.venv`, `.scratch`, caches, the
launchers of an installation, `tools/` (third-party binaries), the reference books (*.pdf) and any private file that was
never added stay out. New files that git does not track yet (a new module before its commit) are packed only with
`--include-untracked` (`--others --exclude-standard` added). When git fails nothing is packed: there is no folder walk.
A path that should never be handed over (EXCLUDE) is refused even when it is tracked. The archive is
`<out>/FEAB-<version>-<git commit or date>.zip` with one top folder `FEAB/`: unpack it and run `Install FEAB.bat` (Windows)
or `bash FEAB/installer/install_linux.sh` (Linux; the shell scripts are packed executable, with LF line ends). CalculiX is
not in the package (an installed FEA Studio, FEAB_CCX or tools/calculix). `.github/constraints.txt` is packed: the
installer installs those tested versions.
"""
from __future__ import annotations

import argparse
import datetime as dt
import fnmatch
import json
import subprocess
import sys
import tomllib
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXCLUDE = ("*.pdf", "*.docx", "*.odt", ".venv/*", ".scratch/*", ".git/*", "tools/*", "dist/*", "build/*", "*/__pycache__/*",
           "*.pyc", "*.egg-info/*", ".pytest_cache/*", ".ruff_cache/*", ".claude/*", ".codex/*", ".env", ".mcp.json",
           "tests/*", "modules/*/tests/*", "vypocty/*", "revize/*", "internal/*", "docs/guide/video/*", "*.mp4",
           "modules/feab-abaqus/*", "*.odb", "*.feabres",
           "FEAB.bat", "FEAB MCP.bat", "FEAB shell.bat")


def excluded(rel: str) -> bool:
    return any(fnmatch.fnmatch(rel, p) or fnmatch.fnmatch("/" + rel, "*/" + p) for p in EXCLUDE)


def files(root: Path = ROOT, untracked: bool = False) -> list[str]:
    """Relative paths (with /) of the package, sorted: the files git tracks; `untracked` adds the new ones it does not
    ignore (an explicit choice, e.g. a module before its commit). SystemExit when git fails (no fallback that would pack
    every file of the folder)."""
    cmd = ["git", "ls-files", "-z", "--cached", *(["--others", "--exclude-standard"] if untracked else [])]
    r = subprocess.run(cmd, cwd=root, capture_output=True)
    if r.returncode != 0 or not r.stdout:
        why = r.stderr.decode("utf-8", "replace").strip() or "no files listed"
        raise SystemExit(f"git ls-files failed in {root} ({why}); the package holds only the files git tracks, so it is "
                         "built from a git checkout")
    rels = [p for p in r.stdout.decode("utf-8").split("\0") if p]
    return sorted(p for p in rels if not excluded(p) and (root / p).is_file())


def stamp(root: Path = ROOT) -> str:
    r = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=root, capture_output=True, text=True)
    return r.stdout.strip() if r.returncode == 0 and r.stdout.strip() else dt.date.today().isoformat()


def version(root: Path = ROOT) -> str:
    return tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]


def add(z: zipfile.ZipFile, src: Path, name: str) -> None:
    """One file into the package; a shell script (*.sh) as executable with LF line ends (unzip on Linux keeps the mode;
    a checkout on Windows may have CRLF, which bash refuses)."""
    if not name.endswith(".sh"):
        z.write(src, name)
        return
    info = zipfile.ZipInfo.from_file(src, name)
    info.external_attr = (0o100755 << 16)
    info.compress_type = zipfile.ZIP_DEFLATED
    z.writestr(info, src.read_bytes().replace(b"\r\n", b"\n"))


def build(out: Path, root: Path = ROOT, dry_run: bool = False, untracked: bool = False) -> dict:
    names = files(root, untracked)
    if "Install FEAB.bat" not in names:
        raise SystemExit("Install FEAB.bat is not among the files of the package (is it tracked by git?)")
    zpath = out / f"FEAB-{version(root)}-{stamp(root)}.zip"
    info = {"zip": str(zpath), "files": len(names), "bytes": sum((root / n).stat().st_size for n in names)}
    if dry_run:
        return {**info, "names": names}
    out.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
        for n in names:
            add(z, root / n, "FEAB/" + n)
    info["zip_bytes"] = zpath.stat().st_size
    return info


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="package.py", description="Build a ZIP of FEAB to hand over.")
    ap.add_argument("--out", default=str(ROOT / "dist"), help="folder of the archive (default dist/)")
    ap.add_argument("--dry-run", action="store_true", help="list the files and write nothing")
    ap.add_argument("--include-untracked", action="store_true",
                    help="also pack the files git does not track and does not ignore (default: tracked files only)")
    a = ap.parse_args(argv)
    print(json.dumps(build(Path(a.out).resolve(), dry_run=a.dry_run, untracked=a.include_untracked), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
