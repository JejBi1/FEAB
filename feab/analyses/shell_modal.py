"""Natural frequencies of thin-walled parts solved by CalculiX with S6 shell elements (*FREQUENCY, the lowest `modes`).

The same shell model as `shell_static` (supports `shell_support`; without a support = a free body: CalculiX gives the 6
rigid-body modes, which are reported as frequency 0 in addition to the requested modes). Results = `ModalResults`:
frequencies, mass-normalized mode shapes (mid-surface translations), participation factors, effective masses and the
total effective mass as CalculiX prints them (rotations about the origin). Shared code: `_shell`.
"""
from __future__ import annotations

from feab.analyses import _shell
from feab.post import ModalResults

PHYSICS = "shell"
SETTINGS: dict[str, float | None] = {"modes": 10.0, "threads": 0.0, "keep_files": 0.0}
REQUIRES_SUPPORT = False
Results = ModalResults
build = _shell.build


def solve(dm, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> ModalResults:
    return _shell.solve_modal(dm, threads)
