"""Linear statics of a 2D section: axisymmetric, plane stress or plane strain (six-node triangles). Setting `solver`:
feab (default, the own kernel: `_twod_own`) or calculix (CAX6 / CPS6 / CPE6, `_twod`).

The parts are planar faces of the STEP in the global x-y plane (axisymmetric: x = r >= 0, y = the axis); the mesh is
their tri6 surface mesh. Setting `kind` (axisymmetric | plane_stress | plane_strain), `thickness` [mm] for the plane
kinds. Supports `twod_support`, loads `twod_pressure`, `twod_force` (edges), `twod_acceleration`, `twod_rotation`,
`twod_temperature` (`feab_plugins/twod.py`). Results = `StaticResults`: U (z = 0), stresses xx yy zz xy xz yz (axisymmetric
sigma_r, sigma_z, sigma_theta, tau_rz), reactions [Fx Fy 0] per support as totals over the circumference or the
thickness, equilibrium (limit EQUILIBRIUM_TOL). Solids, shells and 2D sections are not mixed. Shared code: `_twod`.
Temperature-dependent materials: with a `twod_temperature` load the heated parts of a case are at T_ref + dT, the others at
T_ref (setting `T_ref` [degC], the stress-free temperature): E, nu and the secant alpha of `Material.temperature_table`
per case (`_twod.by_temperature`, one solve per distinct dT); without one the constants and a warning.
"""
from __future__ import annotations

from feab.analyses import _twod
from feab.post import StaticResults

PHYSICS = "twod"
SETTINGS: dict[str, float | str | None] = {"equilibrium_tol": 1e-6, "kind": None, "thickness": 1.0, "threads": 0.0, "keep_files": 0.0,
                                           "solver": "feab", "T_ref": 20.0}
TEXT_SETTINGS = ("solver",)
CHOICES = {"kind": _twod.KINDS, "solver": ("feab", "calculix")}
Results = StaticResults
build = _twod.build


def solve(dm, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> StaticResults:
    if dm.info.get("settings", {}).get("solver", "feab") == "feab":
        from feab.analyses import _twod_own
        return _twod.by_temperature(dm, lambda d: _twod_own.solve_static(d, budget_gb=budget_gb))
    return _twod.by_temperature(dm, lambda d: _twod.solve_static(d, threads))
