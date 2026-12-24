"""The materials of the project in the arrays of the kernel: elasticity, conductivity, the material of every part."""
from __future__ import annotations

import numpy as np

from feab.discrete.model import W_MK, DiscretizationError
from feab.model import Project, SchemaError


def elasticity(project: Project, m) -> np.ndarray:
    """6 x 6 elasticity of a material in global axes: isotropic from E, nu; orthotropic from its constants in the axes of its
    `orientation` (a rectangular coordinate system, '' = global)."""
    from feab.kernel.elements import iso_C, ortho_C, rotate_C
    if m.model != "orthotropic":
        return iso_C(m.E, m.nu)
    try:
        C = ortho_C(m.E, m.E2, m.E3, m.nu, m.nu13, m.nu23, m.G12, m.G13, m.G23)
    except ValueError as e:
        raise DiscretizationError(f"material {m.name!r}: {e}") from None
    return rotate_C(C, _material_axes(project, m))


def conductivity(project: Project, m) -> np.ndarray:
    """3 x 3 conductivity [mW/(mm K)] of a material in global axes (orthotropic: k, k2, k3 along its axes; 0 = k)."""
    if m.model != "orthotropic" or (m.k2 in (0.0, m.k) and m.k3 in (0.0, m.k)):
        return m.k * W_MK * np.eye(3)
    R = _material_axes(project, m)
    return W_MK * R.T @ np.diag([m.k, m.k2 or m.k, m.k3 or m.k]) @ R


def _material_axes(project: Project, m) -> np.ndarray:
    if not m.orientation:
        return np.eye(3)
    from feab.kernel.csys import axes
    try:
        cs = project.csys(m.orientation)
    except SchemaError as e:
        raise DiscretizationError(f"material {m.name!r}: {e}") from None
    if cs.kind != "rectangular":
        raise DiscretizationError(f"material {m.name!r}: the orientation must be a rectangular coordinate system")
    return axes(cs)


def part_materials(project: Project, part_names: list[str], isotropic_elastic: bool = False) -> tuple[list, list[int]]:
    """(the distinct materials of the parts, the index of each part's material); `isotropic_elastic` (shells, 2D sections):
    every material needs E > 0 and the isotropic model."""
    mats, of_part = [], []
    for p in part_names:
        m = project.material_of(p)
        if isotropic_elastic and m.E <= 0:
            raise DiscretizationError(f"material {m.name!r} has no Young's modulus")
        if isotropic_elastic and m.model != "isotropic":
            raise DiscretizationError(f"material {m.name!r}: shell and 2D analyses take isotropic materials only")
        names = [x.name for x in mats]
        if m.name not in names:
            mats.append(m)
            names.append(m.name)
        of_part.append(names.index(m.name))
    return mats, of_part
