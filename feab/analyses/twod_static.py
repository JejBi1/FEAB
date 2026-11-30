"""Linear statics of a 2D section solved by CalculiX: axisymmetric (CAX6), plane stress (CPS6) or plane strain (CPE6).

The parts are planar faces of the STEP in the global x-y plane (axisymmetric: x = r >= 0, y = the axis); the mesh is
their tri6 surface mesh. Setting `kind` (axisymmetric | plane_stress | plane_strain), `thickness` [mm] for the plane
kinds. Supports `twod_support`, loads `twod_pressure`, `twod_force` (edges), `twod_acceleration`, `twod_rotation`,
`twod_temperature` (`feab_plugins/twod.py`). Results = `StaticResults`: U (z = 0), stresses xx yy zz xy xz yz (axisymmetric
sigma_r, sigma_z, sigma_theta, tau_rz), reactions [Fx Fy 0] per support as totals over the circumference or the
thickness, equilibrium (limit EQUILIBRIUM_TOL). Solids, shells and 2D sections are not mixed. Shared code: `_twod`.
"""
from __future__ import annotations

from feab.analyses import _twod
from feab.post import StaticResults

PHYSICS = "twod"
SETTINGS: dict[str, float | str | None] = {"kind": None, "thickness": 1.0, "threads": 0.0, "keep_files": 0.0}
CHOICES = {"kind": _twod.KINDS}
Results = StaticResults
build = _twod.build


def solve(dm, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> StaticResults:
    return _twod.solve_static(dm, threads)
