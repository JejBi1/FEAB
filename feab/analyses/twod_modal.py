"""Natural frequencies of a 2D section (the lowest `modes`): axisymmetric (only the axisymmetric modes), plane stress or
plane strain. Setting `solver`: feab (default, the own kernel: `_twod_own`) or calculix (*FREQUENCY of CAX6 / CPS6 /
CPE6, `_twod`).

The same 2D model as `twod_static` (supports `twod_support`; without one = a free body: 3 rigid-body modes in the
plane, 1 (axial) for axisymmetric, reported as frequency 0 in addition to the requested modes). Results = `ModalResults`:
frequencies, mode shapes mass-normalized over the whole body (axisymmetric: over the whole circumference), participation
factors and effective masses. Shared code: `_twod`.
Setting `material_temperature` [degC] (empty = none): all parts at this temperature for temperature-dependent materials
(E(T), nu(T) of `Material.temperature_table`, no thermal strain; `_temperature.settle`); without it the constants and a
warning.
"""
from __future__ import annotations

from feab.analyses import _twod
from feab.post import ModalResults

PHYSICS = "twod"
SETTINGS: dict[str, float | str | None] = {"kind": None, "thickness": 1.0, "modes": 10.0, "threads": 0.0, "keep_files": 0.0,
                                           "solver": "feab", "material_temperature": ""}
TEXT_SETTINGS = ("solver", "material_temperature")
CHOICES = {"kind": _twod.KINDS, "solver": ("feab", "calculix")}
REQUIRES_SUPPORT = False
Results = ModalResults
build = _twod.build


def solve(dm, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> ModalResults:
    if dm.info.get("settings", {}).get("solver", "feab") == "feab":
        from feab.analyses import _twod_own
        return _twod_own.solve_modal(dm, budget_gb=budget_gb)
    return _twod.solve_modal(dm, threads)
