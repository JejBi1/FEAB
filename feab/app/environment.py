"""Reproducibility: what a result depends on besides the project - the versions of FEAB and of the libraries and external
programs that compute it, the operating system, and a hash of the project that changes with every input.

`environment()` is the version table (the session command `environment` and the reproducibility block of the report);
`project_hash(project)` = SHA-256 of the canonical JSON of the project (the same project gives the same hash on every
computer; any change of a material, a selection, a load or a setting changes it).
"""
from __future__ import annotations

import hashlib
import platform
import subprocess
import sys
from importlib import metadata
from pathlib import Path

from feab.app.session import Session, command
from feab.model.schema import dump

PACKAGES = ("numpy", "scipy", "numba", "gmsh", "rslab", "PySide6", "vtk", "pyNastran", "mcp")


def _git_commit() -> str | None:
    """The commit of a FEAB working copy (a development install), else None (also when git is not in PATH: git is looked
    up by `feab.backends.which`, never in the working folder)."""
    from feab.backends import which
    root = Path(__file__).resolve().parents[2]
    if not (root / ".git").exists():
        return None
    git = which("git")
    if git is None:
        return None
    try:
        r = subprocess.run([str(git), "-C", str(root), "rev-parse", "--short=12", "HEAD"], capture_output=True,
                           text=True, timeout=10, cwd=root)             # started in the FEAB folder, not the current one
        dirty = subprocess.run([str(git), "-C", str(root), "status", "--porcelain", "--untracked-files=no"],
                               capture_output=True, text=True, timeout=10, cwd=root).stdout.strip()
        return (r.stdout.strip() + (" (modified)" if dirty else "")) if r.returncode == 0 and r.stdout.strip() else None
    except (OSError, subprocess.SubprocessError):
        return None


def environment() -> dict:
    """{'feab', 'feab_commit', 'modules': {optional module: hash of its code}, 'python', 'platform', 'packages': {name: version | None}, 'calculix': {...} | None}."""
    import feab
    from feab import modules
    pk = {}
    for name in PACKAGES:
        pk[name] = None
        for dist in (name, f"{name}_Essentials"):               # PySide6 is installed as PySide6_Essentials
            try:
                pk[name] = metadata.version(dist)
                break
            except metadata.PackageNotFoundError:
                pass
    try:
        from feab.backends.calculix.run import find_ccx, version_info
        exe = find_ccx()
        ccx = version_info(exe) if exe is not None else None
    except Exception:                                          # a missing or broken ccx is just "none"
        ccx = None
    return {"feab": feab.__version__, "feab_commit": _git_commit(),
            "modules": {m.name: modules.digest(m.name) for m in modules.active()}, "python": sys.version.split()[0],
            "platform": platform.platform(), "packages": pk,
            "calculix": {"version": ccx["version"], "exe": ccx["exe"]} if ccx else None}


def project_hash(project) -> str:
    """SHA-256 (hex) of the canonical JSON of the project."""
    return hashlib.sha256(project.to_json().encode("utf-8")).hexdigest()


@command(readonly=True)
def reproducibility(self: Session) -> dict:
    """What the results depend on besides the inputs: the versions of FEAB (and its git commit in a working copy), of
    Python, of the libraries (numpy, scipy, numba, gmsh, rslab, ...) and of CalculiX, the operating system, the SHA-256
    of the project and the mesh settings of every named mesh."""
    p = self.project_data()
    return {**environment(), "project_sha256": project_hash(p),
            "meshes": {name: dump(p.mesh_settings(name)) for name in p.mesh_names()}}
