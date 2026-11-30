"""Natural frequencies of a 2D section solved by CalculiX (*FREQUENCY, the lowest `modes`): axisymmetric (CAX6, only
the axisymmetric modes), plane stress (CPS6) or plane strain (CPE6).

The same 2D model as `twod_static` (supports `twod_support`; without one = a free body: 3 rigid-body modes in the
plane, 1 (axial) for axisymmetric, reported as frequency 0 in addition to the requested modes). Results = `ModalResults`:
frequencies, mode shapes mass-normalized over the whole body (axisymmetric: over the whole circumference), participation
factors and effective masses. Shared code: `_twod`.
"""
from __future__ import annotations

from feab.analyses import _twod
from feab.post import ModalResults

PHYSICS = "twod"
SETTINGS: dict[str, float | str | None] = {"kind": None, "thickness": 1.0, "modes": 10.0, "threads": 0.0, "keep_files": 0.0}
CHOICES = {"kind": _twod.KINDS}
REQUIRES_SUPPORT = False
Results = ModalResults
build = _twod.build


def solve(dm, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> ModalResults:
    return _twod.solve_modal(dm, threads)
