"""Linear statics of thin-walled parts (surface parts with a thickness), solved by the own solver (default) or by CalculiX
with S6 shell elements (setting `solver`).

The mesh is the tri6 surface of the surface parts (faces of the STEP without a solid); `Project.shell_thickness` gives
the thickness of every part, `Project.shell_offset` the position of the mesh in the wall. CalculiX: one *STATIC step per load case.
Supports `shell_support` (fixed, pinned, symmetry, roller; inclined ones in local node axes), `shell_displacement`
(prescribed displacements and rotations), loads `shell_force` (over faces by area, or along an edge), `shell_moment`,
`shell_pressure`, `shell_acceleration` (`feab_plugins/shell.py`). Results: displacements U of the mid-surface (own solver: of the mesh nodes, also with an offset), rotations
about the in-plane axes, stresses on the top (+t/2 from the mid-surface, side of the element normal), mid and bottom
surfaces in global axes (`surface_stress` = in a surface frame), reactions [Fx Fy Fz Mx My Mz] per support. Equilibrium:
the residual of the free translations and the global force balance (limit EQUILIBRIUM_TOL) and the global moment balance
(limit MOMENT_TOL, from the 6-digit .frd). With solids: a mixed model (docs shells.md mixed_model); setting `beams` 1:
the frame members of the project join as CalculiX B32R beams (docs shells.md mixed_model_beams). Setting `solver` feab:
the own solver of the mixed model (`_mixed`: own shell element, tet10, exact frame elements of any section and release;
`joint` rigid ties the rotations of shells and beams on solid nodes to the solid). Shared code: `_shell`.

Layered parts (`Project.shell_layups`, PCOMP): CalculiX *SHELL SECTION, COMPOSITE; the ply stresses and the first-ply
failure (setting `failure_criterion` tsai_wu | tsai_hill | max_stress) per case and part in info["laminate"]
(`_shell.laminate_results`, `feab.kernel.laminate`).
Setting `material_temperature` [degC] (empty = none): all parts at this temperature for temperature-dependent materials
(E(T), nu(T) of `Material.temperature_table`, no thermal strain; `_temperature.settle`); without it the constants and a
warning.
"""
from __future__ import annotations

import dataclasses as dc

import numpy as np

from feab.analyses import _shell
from feab.kernel.recovery import von_mises
from feab.post import StaticResults

PHYSICS = "shell"
SETTINGS: dict[str, float | str | None] = {"equilibrium_tol": 1e-6, "threads": 0.0, "keep_files": 0.0, "failure_criterion": "tsai_wu", "beams": 0.0,
                                           "solver": "feab", "joint": "hinge", "material_temperature": ""}
TEXT_SETTINGS = ("failure_criterion", "solver", "joint", "material_temperature")
CHOICES = {"failure_criterion": ("tsai_wu", "tsai_hill", "max_stress"),       # `feab.kernel.laminate.CRITERIA`
           "solver": ("feab", "calculix"), "joint": ("hinge", "rigid")}
EXTRA_FEATURES = _shell.TEMPERATURE_LOADS       # loads of the structural analyses that this type takes too (own solver)
build = _shell.build


def offset_moments(dm, F: np.ndarray) -> np.ndarray:
    """(6n, nc) the moments of the nodal forces F (6n, nc) about the DOFs of shells with an offset (`_mixed`); for the
    inputs of other programs."""
    from feab.analyses import _mixed
    return _mixed._offset_moments(dm, F)


@dc.dataclass
class ShellStaticResults(StaticResults):
    """StaticResults of a shell: S = mid-surface stress, vm = the larger von Mises of the top and bottom surfaces;
    reactions [Fx Fy Fz Mx My Mz] (moments about the origin)."""

    S_top: np.ndarray | None = None      # (n, 6, nc) xx yy zz xy xz yz at +t/2 (side of the element normal)
    S_bot: np.ndarray | None = None      # (n, 6, nc) at -t/2
    rotation: np.ndarray | None = None   # (n, 3, nc) rad, rotation about the in-plane axes (no drilling rotation)
    normal: np.ndarray | None = None     # (n, 3) unit node normal (mean of the element normals)
    beam_forces: dict | None = None      # {case: {member: {s, N, Vy, Vz, T, My, Mz}}} at the element ends (`_beams.section_forces`)
    META = {"cases": "case_names", "reactions": "reactions", "equilibrium": "equilibrium", "info": "info",
            "beam_forces": "beam_forces"}

    def surface_stress(self, direction=(1.0, 0.0, 0.0)) -> dict[str, np.ndarray]:
        """{'top', 'mid', 'bottom'}: (n, 3, nc) sigma_11, sigma_22, sigma_12 in the surface frame of every node: e1 = the
        direction projected onto the tangent plane, e2 = n x e1, n = the node normal. A node whose normal is parallel to
        the direction has no frame (NaN)."""
        d = np.asarray(direction, float)
        e1 = d - (self.normal @ d)[:, None] * self.normal
        norm = np.linalg.norm(e1, axis=1, keepdims=True)
        e1 = np.where(norm > 1e-6 * np.linalg.norm(d), e1 / np.maximum(norm, 1e-300), np.nan)
        e2 = np.cross(self.normal, e1)
        out = {}
        for key, S in (("top", self.S_top), ("mid", self.S), ("bottom", self.S_bot)):
            T = S[:, [0, 3, 4, 3, 1, 5, 4, 5, 2]].reshape(-1, 3, 3, S.shape[2])    # (n, 3, 3, nc) tensor
            out[key] = np.stack([np.einsum("ni,nijk,nj->nk", a, T, b) for a, b in ((e1, e1), (e2, e2), (e1, e2))], axis=1)
        return out

    def summary(self) -> dict:
        out = super().summary()
        for k, name in enumerate(self.case_names):
            out["cases"][name].update({"max_von_mises_top_MPa": float(von_mises(self.S_top[:, :, k]).max()),
                                       "max_von_mises_bottom_MPa": float(von_mises(self.S_bot[:, :, k]).max()),
                                       "max_rotation_rad": float(np.linalg.norm(self.rotation[:, :, k], axis=1).max())})
        return out


Results = ShellStaticResults


def solve(dm, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> ShellStaticResults:
    if dm.info.get("settings", {}).get("solver", "feab") == "feab":
        from feab.analyses import _mixed
        return _mixed.solve_static(dm, budget_gb=budget_gb)
    return _shell.solve_static(dm, threads)
