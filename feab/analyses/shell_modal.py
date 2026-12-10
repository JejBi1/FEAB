"""Natural frequencies of thin-walled parts solved by CalculiX with S6 shell elements (*FREQUENCY, the lowest `modes`).

The same shell model as `shell_static` (supports `shell_support`; without a support = a free body: CalculiX gives the 6
rigid-body modes, which are reported as frequency 0 in addition to the requested modes). Results = `ModalResults`:
frequencies, mass-normalized mode shapes (mid-surface translations), participation factors, effective masses and the
total effective mass as CalculiX prints them (rotations about the origin). Setting `beams` 1: with the frame members as
B32R beams (docs shells.md mixed_model_beams). Setting `solver` feab: the own solver (`_mixed`). Shared code: `_shell`.
Setting `material_temperature` [degC] (empty = none): all parts at this temperature for temperature-dependent materials
(E(T), nu(T) of `Material.temperature_table`, no thermal strain; `_temperature.settle`); without it the constants and a
warning.
"""
from __future__ import annotations

from feab.analyses import _shell
from feab.post import ModalResults

PHYSICS = "shell"
SETTINGS: dict[str, float | str | None] = {"modes": 10.0, "threads": 0.0, "keep_files": 0.0, "beams": 0.0, "solver": "feab",
                                           "joint": "hinge", "material_temperature": ""}
TEXT_SETTINGS = ("solver", "joint", "material_temperature")
CHOICES = {"solver": ("feab", "calculix"), "joint": ("hinge", "rigid")}
REQUIRES_SUPPORT = False
Results = ModalResults
build = _shell.build


def solve(dm, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> ModalResults:
    if dm.info.get("settings", {}).get("solver", "feab") == "feab":
        from feab.analyses import _mixed
        return _mixed.solve_modal(dm, budget_gb=budget_gb)
    return _shell.solve_modal(dm, threads)
