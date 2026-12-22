"""Build a trimmed portable offline ZIP bundle of FEAB + its .venv (standard library only).

    python installer/bundle.py [--out dist] [--dry-run]

Includes FEAB source files (via `installer/package.py`: tracked by git) and the local `.venv` runtime without
development/test packages, static `.lib` files (`gmsh.dll.lib` = 40 MB), C/Julia/Fortran headers, `.pyi` stubs,
`__pycache__`, unused VTK modules, the `direct_url.json` of local installs (a path of this machine) or the local
module feab-abaqus.

The files of the environment itself (pyvenv.cfg, the Scripts launchers, the finders of the editable installs) still name
the folders of this machine: the bundle runs only where FEAB lies in the same place. It is not for publishing; the
releases are the ZIP of `package.py` and the setups (`build_exe.py`, `build_linux.py`).
"""
from __future__ import annotations

import argparse
import fnmatch
import json
import sys
import zipfile
from pathlib import Path

from package import ROOT, files as source_files, stamp, version

VENV_EXCLUDE = (
    "*/__pycache__/*",
    "*.pyc",
    "*.pyo",
    "*.pyi",
    "*.lib",
    "*.a",
    "Include/*",
    "share/*",
    "Lib/gmsh.jl",
    "Lib/site-packages/pip*",
    "Lib/site-packages/setuptools*",
    "Lib/site-packages/pytest*",
    "Lib/site-packages/_pytest*",
    "Lib/site-packages/pluggy*",
    "Lib/site-packages/iniconfig*",
    "Lib/site-packages/ruff*",
    "Lib/site-packages/vulture*",
    "Lib/site-packages/vtkmodules/vtkCharts*",
    "Lib/site-packages/vtkmodules/vtkGeovis*",
    "Lib/site-packages/vtkmodules/vtkInfovis*",
    "Lib/site-packages/vtkmodules/vtkParallel*",
    "Lib/site-packages/vtkmodules/vtkRenderingVR*",
    "Lib/site-packages/vtkmodules/vtkRenderingRayTracing*",
    "Lib/site-packages/vtkmodules/vtkTesting*",
    "Lib/site-packages/vtkmodules/vtkViews*",
    "Lib/site-packages/vtkmodules/vtkWeb*",
    "Lib/site-packages/vtkmodules/vtkIOExportPDF*",
    "Lib/site-packages/*.dist-info/direct_url.json",    # file:/// URL of the source folder (the path of this machine)
    "Lib/site-packages/*feab_abaqus*",                  # a local module that is not published
)


def venv_excluded(rel: str) -> bool:
    rel_s = rel.replace("\\", "/")
    return any(fnmatch.fnmatch(rel_s, p) for p in VENV_EXCLUDE)


def venv_files(venv: Path) -> list[tuple[Path, str]]:
    """List (absolute_path, archive_rel_path) for the trimmed virtual environment."""
    if not venv.is_dir():
        return []
    out: list[tuple[Path, str]] = []
    for p in sorted(venv.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(venv).as_posix()
        if not venv_excluded(rel):
            out.append((p, ".venv/" + rel))
    return out


def build(out: Path, root: Path = ROOT, dry_run: bool = False) -> dict:
    src = [(root / n, n) for n in source_files(root)]
    vfiles = venv_files(root / ".venv")
    all_files = src + vfiles
    zpath = out / f"FEAB-bundle-{version(root)}-{stamp(root)}.zip"
    raw_bytes = sum(p.stat().st_size for p, _ in all_files)
    venv_bytes = sum(p.stat().st_size for p, _ in vfiles)
    full_venv_bytes = sum(p.stat().st_size for p in (root / ".venv").rglob("*") if p.is_file()) if (root / ".venv").is_dir() else 0
    info = {
        "zip": str(zpath),
        "source_files": len(src),
        "venv_files": len(vfiles),
        "raw_mb": round(raw_bytes / (1024 * 1024), 2),
        "venv_trimmed_mb": round(venv_bytes / (1024 * 1024), 2),
        "venv_saved_mb": round((full_venv_bytes - venv_bytes) / (1024 * 1024), 2),
    }
    if dry_run:
        return info
    out.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
        for p, rel in all_files:
            z.write(p, "FEAB/" + rel)
    info["zip_mb"] = round(zpath.stat().st_size / (1024 * 1024), 2)
    return info


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="bundle.py", description="Build a trimmed portable offline ZIP bundle of FEAB.")
    ap.add_argument("--out", default=str(ROOT / "dist"), help="output folder (default dist/)")
    ap.add_argument("--dry-run", action="store_true", help="compute bundle statistics without writing the ZIP")
    a = ap.parse_args(argv)
    print(json.dumps(build(Path(a.out).resolve(), dry_run=a.dry_run), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
