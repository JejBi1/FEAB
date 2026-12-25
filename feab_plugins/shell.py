"""Supports and loads of the shell analyses (physics "shell": shell_static, shell_modal). They write into
`feab.analyses._shell.ShellContext`. Supports and a force on a line take the NODES of a selection (rule by rule on
every node: a plane through an edge picks the edge); pressure and a force over an area take its faces."""
from __future__ import annotations

import numpy as np

from feab.discrete import DiscretizationError
from feab.kernel import integrate
from feab.kernel.frames import frame_of
from feab.model import SchemaError
from feab.model.schema import Feature, Vec3, feature, field

SUPPORT_DOFS = {"fixed": (0, 1, 2, 3, 4, 5), "pinned": (0, 1, 2)}


@feature("shell_support", "support", "Shell support", physics="shell")
class ShellSupport(Feature):
    """fixed: all six DOFs (clamped). pinned: the three translations. symmetry: the displacement normal to the plane of
    the selection and the rotations about the two axes in that plane. roller: the displacement along `direction`.
    A symmetry plane or a direction that is not along a global axis is held in local node axes (*TRANSFORM)."""

    selection: str = field(help="Selection (nodes by its rules: a plane through an edge picks the edge)")
    type: str = field("fixed", choices=("fixed", "pinned", "symmetry", "roller"),
                      help="fixed: no displacement, no rotation. pinned: no displacement. symmetry: the plane of symmetry. "
                           "roller: held in one direction only.")
    direction: Vec3 | None = field(None, help="roller: the held direction (any; not along a global axis = local axes)")

    def validate(self) -> None:
        if (self.type == "roller") != (self.direction is not None) or (self.direction and not any(self.direction)):
            raise SchemaError(f"shell_support on {self.selection!r}: a roller needs a direction, and only a roller has one")

    def apply_shell(self, ctx) -> None:
        nodes = ctx.nodes(self.selection)
        if self.type in SUPPORT_DOFS:
            ctx.fix(self.selection, nodes, SUPPORT_DOFS[self.type])
            return
        if self.type == "roller":
            m, dofs = np.asarray(self.direction, float), (0,)
        else:
            plane = ctx._sel(self.selection).plane
            if plane is None:
                raise DiscretizationError(f"shell_support symmetry on {self.selection!r}: the selection needs a plane rule")
            m, dofs = np.asarray(plane.normal, float), (0, 4, 5)
        m = m / np.linalg.norm(m)
        i = int(np.argmax(np.abs(m)))
        if abs(m[i]) > 1 - 1e-12:                                       # along a global axis: global DOFs
            ctx.fix(self.selection, nodes, (i,) if self.type == "roller" else (i, *(3 + j for j in range(3) if j != i)))
        else:
            ctx.fix(self.selection, nodes, dofs, frame=frame_of(m, ctx.normals[nodes]))


@feature("shell_displacement", "support", "Shell prescribed displacement", physics="shell")
class ShellDisplacement(Feature):
    """Given displacement and rotation components (global axes) of the nodes of a selection; an empty one stays free. The
    rotation about the shell normal cannot be held (CalculiX); it is left free unless all three rotations are given: a
    rotation along the normal is dropped, two rotations whose plane contains the normal (rx, ry where the normal lies in
    x-y) hold only the in-plane rotation of that plane (local node axes)."""

    selection: str = field(help="Selection (nodes by its rules)")
    ux: float | None = field(None, unit="mm", help="Displacement in the direction x. Empty = free.")
    uy: float | None = field(None, unit="mm", help="Displacement in the direction y. Empty = free.")
    uz: float | None = field(None, unit="mm", help="Displacement in the direction z. Empty = free.")
    rx: float | None = field(None, unit="rad", help="Rotation about the axis x. Empty = free.")
    ry: float | None = field(None, unit="rad", help="Rotation about the axis y. Empty = free.")
    rz: float | None = field(None, unit="rad", help="Rotation about the axis z. Empty = free.")

    def validate(self) -> None:
        if all(v is None for v in (self.ux, self.uy, self.uz, self.rx, self.ry, self.rz)):
            raise SchemaError(f"shell_displacement on {self.selection!r}: give at least one component")

    def apply_shell(self, ctx) -> None:
        comps = [(i, v) for i, v in enumerate((self.ux, self.uy, self.uz, self.rx, self.ry, self.rz)) if v is not None]
        ctx.fix(self.selection, ctx.nodes(self.selection), [c for c, _ in comps], [v for _, v in comps])


@feature("shell_force", "load", "Shell force", physics="shell")
class ShellForce(Feature):
    """Total force spread uniformly: over the faces of the selection by area, or, when no face of the mesh satisfies the
    selection, along the element edges whose nodes are all in it (a line load on an edge)."""

    selection: str = field(help="Selection of faces or of an edge")
    F: Vec3 = field(unit="N", help="Total force (Fx, Fy, Fz)")

    def apply_shell(self, ctx) -> None:
        try:
            tris = ctx.faces(self.selection)
        except DiscretizationError:
            ctx.add_load(ctx.line_force(self.selection, self.F))
            return
        area = integrate.face_area(ctx.mesh.nodes, tris)
        ctx.add_load(integrate.traction(ctx.mesh.nodes, tris, np.asarray(self.F, float) / area))


@feature("shell_moment", "load", "Shell moment", physics="shell")
class ShellMoment(Feature):
    """Total moment (global axes) spread along the element edges of a selection by length, as nodal moments (DOF 4-6).
    The component about the shell normal (drilling) has no stiffness in CalculiX: it is refused."""

    selection: str = field(help="Selection of an edge (nodes by its rules)")
    M: Vec3 = field(unit="N mm", help="Total moment (Mx, My, Mz)")

    def apply_shell(self, ctx) -> None:
        m = ctx.line_force(self.selection, self.M).reshape(-1, 3)
        if (np.abs(np.einsum("ij,ij->i", m, ctx.normals[:len(m)])) > 1e-9 * np.abs(self.M).max()).any():
            raise DiscretizationError(f"shell_moment on {self.selection!r}: the moment has a component about the shell "
                                      "normal (drilling), which a shell node cannot take")
        ctx.add_load(m.ravel(), moment=True)


@feature("shell_pressure", "load", "Shell pressure", physics="shell")
class ShellPressure(Feature):
    """Uniform pressure on the faces of the selection, positive = against the element normal (the normal of the surface
    of the geometry)."""

    selection: str = field(help="Selection of faces")
    value: float = field(unit="MPa", help="Positive = against the surface normal")

    def apply_shell(self, ctx) -> None:
        ctx.add_load(integrate.pressure(ctx.mesh.nodes, ctx.faces(self.selection), self.value))


@feature("shell_acceleration", "load", "Shell acceleration (gravity)", physics="shell")
class ShellAcceleration(Feature):
    """Inertia load rho t a of all shell parts (and rho a of the solids of a mixed model); gravity = (0, 0, -9810) mm/s^2."""

    a: Vec3 = field((0.0, 0.0, -9810.0), unit="mm/s^2", help="Acceleration field (the load acts in its direction)")

    def apply_shell(self, ctx) -> None:
        m = ctx.nodal_mass()
        ctx.add_load((m[:, None] * np.asarray(self.a, float)[None, :]).ravel())
        if ctx.beams is not None and ctx.case >= 0:            # the deck writes the beam part as *DLOAD GRAV
            ctx.beam_accel[ctx.case] += np.asarray(self.a, float)
