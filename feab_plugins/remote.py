"""Remote loads and supports, supports in local axes: a force and moment at a point carried to faces (distributing or
rigid), a rigid remote support with prescribed displacements and rotations of its reference point, and the cylindrical
support of a pin or a bearing seat.

Distributing (deformable): the traction F / A + a x (x - c) with a = J^-1 M_c over the faces (`integrate.remote_load`); the
faces keep their stiffness, the resultant is exactly the force and the moment at the point. Rigid: the face nodes follow the
rigid motion of a reference point (`Context.rigid_face`, constraint equations of `feab.kernel.constraints`); a held
component of a face node (another support) stays held. The rigid face of a remote load stiffens the faces in every load
case of the analysis.

Supports in local axes (`Context.fix_local`): a direction along a global axis is a plain support; any other gives one
equation per held direction and node among the node's own DOFs.
"""
from __future__ import annotations

import numpy as np

from feab.discrete import Context, DiscretizationError
from feab.kernel import integrate
from feab.kernel.csys import local_axes
from feab.model.schema import Feature, SchemaError, Vec3, feature, field
from feab_plugins.common import CURVE_HELP, Curve, csys_of, curve_json, cylinder_axis

BEHAVIORS = ("deformable", "rigid")


def _reference(ctx: Context, selection: str, point) -> tuple[np.ndarray, np.ndarray]:
    """(faces, reference point: the given one or the area centroid of the faces)."""
    tris = ctx.faces(selection)
    if point is not None:
        return tris, np.asarray(point, float)
    return tris, integrate.area_properties(ctx.mesh.nodes, tris)[1]


@feature("remote_force", "load", "Remote force and moment")
class RemoteForce(Feature):
    """A force and a moment at a reference point, carried to the selected faces: deformable = the distributing coupling
    (the faces keep their stiffness), rigid = the faces move rigidly with the point (in every load case of the analysis).
    The components are global, or in the axes of a coordinate system (a cylindrical one: its axes at the point)."""

    selection: str = field(help="Selection of faces")
    F: Vec3 = field((0.0, 0.0, 0.0), unit="N", help="Force at the point")
    M: Vec3 = field((0.0, 0.0, 0.0), unit="N mm", help="Moment at the point")
    point: Vec3 | None = field(None, unit="mm", help="Reference point (none = the area centroid of the faces)")
    behavior: str = field("deformable", choices=BEHAVIORS, help="deformable (distributing) | rigid (the faces stay rigid)")
    csys: str = field("", help="Coordinate system of the components ('' = global)")
    curve: Curve | None = field(None, help=CURVE_HELP)

    def validate(self) -> None:
        if not any(self.F) and not any(self.M):
            raise SchemaError(f"remote_force on {self.selection!r}: give a force or a moment")

    def discretize(self, ctx: Context) -> None:
        tris, p = _reference(ctx, self.selection, self.point)
        R = np.eye(3)
        if self.csys:
            R = local_axes(csys_of(ctx, self.csys, f"remote_force on {self.selection!r}"), p[None])[0][0]
        try:
            f = integrate.remote_load(ctx.mesh.nodes, tris, R.T @ np.asarray(self.F, float), R.T @ np.asarray(self.M, float), p)
        except ValueError as e:
            raise DiscretizationError(f"remote_force on {self.selection!r}: {e}") from None
        if self.behavior == "rigid":                       # the faces of a rigid body already: that body
            ctx.rigid_face(self.selection, p, f"remote_force on {self.selection!r}", share=True)
        ctx.add_load(f, curve=curve_json(self.curve))


@feature("remote_support", "support", "Remote support (rigid)")
class RemoteSupport(Feature):
    """The selected faces move rigidly with a reference point whose given components are prescribed (none = free):
    displacements ux uy uz [mm] and rotations rx ry rz [rad] in global axes. All six at 0 = a rigid clamp at the point;
    rotations free = a ball joint; a given value = a remote displacement."""

    selection: str = field(help="Selection of faces")
    point: Vec3 | None = field(None, unit="mm", help="Reference point (none = the area centroid of the faces)")
    ux: float | None = field(0.0, unit="mm", help="Displacement in the direction x. Empty = free.")
    uy: float | None = field(0.0, unit="mm", help="Displacement in the direction y. Empty = free.")
    uz: float | None = field(0.0, unit="mm", help="Displacement in the direction z. Empty = free.")
    rx: float | None = field(None, unit="rad", help="Rotation about the axis x. Empty = free.")
    ry: float | None = field(None, unit="rad", help="Rotation about the axis y. Empty = free.")
    rz: float | None = field(None, unit="rad", help="Rotation about the axis z. Empty = free.")

    def validate(self) -> None:
        if all(v is None for v in (self.ux, self.uy, self.uz, self.rx, self.ry, self.rz)):
            raise SchemaError(f"remote_support on {self.selection!r}: give at least one component")

    def discretize(self, ctx: Context) -> None:
        _, p = _reference(ctx, self.selection, self.point)
        pair = ctx.rigid_face(self.selection, p, f"remote_support on {self.selection!r}")
        b = ctx.constraint_builder()
        b.hold(pair, (self.ux, self.uy, self.uz, self.rx, self.ry, self.rz))
        nodes = ctx.nodes_of(self.selection)
        dofs = (3 * nodes[:, None] + np.arange(3)).ravel()
        ctx.add_reaction_dofs(self.selection, [d for d in dofs if b.is_dependent(d)])


@feature("remote_displacement", "load", "Remote displacement in a load case (nonlinear statics)")
class RemoteDisplacement(Feature):
    """The value of the reference point of a `remote_support` (the same selection and point) in this load case: the support
    decides which components are held, this load sets their value in the steps of this case (a remote displacement that
    changes from step to step: a lift 0 -> 5.5 mm after a step at 0). An empty component keeps the value of the support.
    Only nonlinear_static takes it (one *BOUNDARY per step); a step ramps the value from the end of the previous step."""

    selection: str = field(help="Selection of faces of a remote_support")
    point: Vec3 | None = field(None, unit="mm", help="Reference point of that remote_support (none = the area centroid)")
    ux: float | None = field(None, unit="mm", help="Displacement in the direction x in this load case. "
                                                    "Empty = the value of the support stays.")
    uy: float | None = field(None, unit="mm", help="Displacement in the direction y in this load case. "
                                                    "Empty = the value of the support stays.")
    uz: float | None = field(None, unit="mm", help="Displacement in the direction z in this load case. "
                                                    "Empty = the value of the support stays.")
    rx: float | None = field(None, unit="rad", help="Rotation about the axis x in this load case. Empty = the value of the support stays.")
    ry: float | None = field(None, unit="rad", help="Rotation about the axis y in this load case. Empty = the value of the support stays.")
    rz: float | None = field(None, unit="rad", help="Rotation about the axis z in this load case. Empty = the value of the support stays.")

    def validate(self) -> None:
        if all(v is None for v in (self.ux, self.uy, self.uz, self.rx, self.ry, self.rz)):
            raise SchemaError(f"remote_displacement on {self.selection!r}: give at least one component")

    def discretize(self, ctx: Context) -> None:
        label = f"remote_displacement on {self.selection!r}"
        _, p = _reference(ctx, self.selection, self.point)
        key = (self.selection, tuple(np.round(np.asarray(p, float), 9)))
        pair = ctx.rigid_faces.get(key)
        if pair is None:
            raise DiscretizationError(f"{label}: no remote_support on {self.selection!r} at the point "
                                      f"({', '.join(f'{c:g}' for c in p)}); the support holds the components, this load sets "
                                      "their value in a load case")
        dofs = ctx.constraint_builder().pair_dofs(pair)
        comps = [(d, v) for d, v in zip(dofs, (self.ux, self.uy, self.uz, self.rx, self.ry, self.rz)) if v is not None]
        ctx.set_case_values(label, [d for d, _ in comps], [v for _, v in comps])


@feature("cylindrical_support", "support", "Cylindrical support")
class CylindricalSupport(Feature):
    """Holds cylindrical faces (a pin, a hole, a bearing seat) in the radial, tangential and / or axial direction. The axis
    is fitted to the faces, or given by a cylindrical coordinate system. Radial only = the faces may turn and slide
    along the axis; + tangential = no turning; + axial = held in every direction."""

    selection: str = field(help="Selection of cylindrical faces")
    radial: bool = field(True, help="Hold the radial direction")
    tangential: bool = field(False, help="Hold the tangential direction (no turning about the axis)")
    axial: bool = field(False, help="Hold the axial direction")
    csys: str = field("", help="Cylindrical coordinate system of the axis ('' = fitted to the faces)")

    def validate(self) -> None:
        if not (self.radial or self.tangential or self.axial):
            raise SchemaError(f"cylindrical_support on {self.selection!r}: hold at least one direction")

    def discretize(self, ctx: Context) -> None:
        cs = cylinder_axis(ctx, self.selection, self.csys, f"cylindrical_support on {self.selection!r}")
        nodes = ctx.nodes_of(self.selection)
        A, on = local_axes(cs, ctx.mesh.nodes[nodes])
        if on.any():
            raise DiscretizationError(f"cylindrical_support on {self.selection!r}: {int(on.sum())} node(s) lie on the axis")
        comps = [i for i, h in enumerate((self.radial, self.tangential, self.axial)) if h]
        ctx.fix_local(self.selection, nodes, A, comps, np.zeros(len(comps)))
