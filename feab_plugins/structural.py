"""Basic supports and loads of structural analyses."""
from __future__ import annotations

import numpy as np

from feab.discrete import Context, DiscretizationError
from feab.kernel import integrate
from feab.model.schema import Feature, SchemaError, Vec3, dump, feature, field
from feab_plugins.common import CURVE_HELP, Curve, curve_json, displacement_in_csys


@feature("fixed", "support", "Fixed support")
class Fixed(Feature):
    """All displacements of the selected faces are zero."""

    selection: str = field(help="Selection of faces, curves or points")

    def discretize(self, ctx: Context) -> None:
        ctx.fix(self.selection, ctx.nodes_of(self.selection))


@feature("displacement", "support", "Prescribed displacement")
class Displacement(Feature):
    """Given displacement components of the selected faces; an empty component stays free. With a coordinate system
    the components are in its axes (a cylindrical one: ux = radial, uy = tangential, uz = axial at every node; a direction
    that is not along a global axis becomes a constraint equation per node)."""

    selection: str = field(help="Selection of faces, curves or points")
    ux: float | None = field(None, unit="mm", help="Displacement in the direction x. Empty = free.")
    uy: float | None = field(None, unit="mm", help="Displacement in the direction y. Empty = free.")
    uz: float | None = field(None, unit="mm", help="Displacement in the direction z. Empty = free.")
    csys: str = field("", help="Coordinate system of the components ('' = global)")

    def validate(self) -> None:
        if self.ux is None and self.uy is None and self.uz is None:
            raise SchemaError(f"displacement on {self.selection!r}: give at least one component")

    def discretize(self, ctx: Context) -> None:
        if self.csys:
            return displacement_in_csys(ctx, self.selection, self.csys, (self.ux, self.uy, self.uz))
        comps = [(i, v) for i, v in enumerate((self.ux, self.uy, self.uz)) if v is not None]
        ctx.fix(self.selection, ctx.nodes_of(self.selection), [c for c, _ in comps], [v for _, v in comps])


@feature("case_displacement", "load", "Prescribed displacement in a load case (nonlinear statics)")
class CaseDisplacement(Feature):
    """The value of displacement components that a `displacement` support holds on the same nodes, in this load case (the
    steps of a nonlinear_static analysis: a displacement that changes from step to step). An empty component keeps the
    value of the support; every named component must be held by a support (global axes)."""

    selection: str = field(help="Selection of faces, curves or points")
    ux: float | None = field(None, unit="mm", help="Displacement in the direction x in this load case. "
                                                    "Empty = the value of the support stays.")
    uy: float | None = field(None, unit="mm", help="Displacement in the direction y in this load case. "
                                                    "Empty = the value of the support stays.")
    uz: float | None = field(None, unit="mm", help="Displacement in the direction z in this load case. "
                                                    "Empty = the value of the support stays.")

    def validate(self) -> None:
        if self.ux is None and self.uy is None and self.uz is None:
            raise SchemaError(f"case_displacement on {self.selection!r}: give at least one component")

    def discretize(self, ctx: Context) -> None:
        nodes = ctx.nodes_of(self.selection)
        for c, v in enumerate((self.ux, self.uy, self.uz)):
            if v is not None:
                ctx.set_case_values(f"case_displacement on {self.selection!r}", 3 * nodes + c, v)


@feature("force", "load", "Force")
class Force(Feature):
    """Total force spread over the selected faces in proportion to their area; on a selection of curves in proportion to
    their length; on a selection of points in equal parts (a point load on a solid is a singularity: its stress is not
    a result)."""

    selection: str = field(help="Selection of faces, curves or points")
    F: Vec3 = field(unit="N", help="Total force (Fx, Fy, Fz)")
    curve: Curve | None = field(None, help=CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        sel = ctx.selection_of(self.selection)
        F = np.asarray(self.F, float)
        if sel.faces or not (sel.edges or sel.points):
            tris = ctx.faces(self.selection)
            f = integrate.traction(ctx.mesh.nodes, tris, F / integrate.face_area(ctx.mesh.nodes, tris))
        elif sel.edges:
            if sel.points:
                raise DiscretizationError(f"force on {self.selection!r}: the selection holds curves and points; use one kind")
            e = ctx.edges(self.selection)
            f = integrate.line_traction(ctx.mesh.nodes, e, F / integrate.line_length(ctx.mesh.nodes, e))
        else:
            pts = ctx.points(self.selection)
            f = np.zeros((len(ctx.mesh.nodes), 3))
            f[pts] = F / len(pts)
            f = f.ravel()
        ctx.add_load(f, curve=curve_json(self.curve))


@feature("pressure", "load", "Pressure")
class Pressure(Feature):
    """Pressure, positive = into the body: uniform, or linearly varying p(x) = value + gradient . (x - origin)."""

    selection: str = field(help="Selection of faces")
    value: float = field(unit="MPa", help="Positive = into the body (at the origin when a gradient is given)")
    gradient: Vec3 = field((0.0, 0.0, 0.0), unit="MPa/mm", help="Change of the pressure per mm (0 = uniform)")
    origin: Vec3 = field((0.0, 0.0, 0.0), unit="mm", help="Point where the pressure equals the value")
    curve: Curve | None = field(None, help=CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        tris = ctx.faces(self.selection)
        if not any(self.gradient):
            f = integrate.pressure(ctx.mesh.nodes, tris, self.value)
        else:
            gr, o = np.asarray(self.gradient, float), np.asarray(self.origin, float)
            f = integrate.pressure_field(ctx.mesh.nodes, tris, lambda x: self.value + np.einsum("...c,c->...", x - o, gr))
        ctx.add_load(f, curve=curve_json(self.curve))


@feature("acceleration", "load", "Acceleration (gravity)")
class Acceleration(Feature):
    """Inertia load rho * a of all parts; gravity = (0, 0, -9810) mm/s^2."""

    a: Vec3 = field((0.0, 0.0, -9810.0), unit="mm/s^2", help="Acceleration field (the load acts in its direction)")
    curve: Curve | None = field(None, help=CURVE_HELP)
    MASS_LOAD = True                                          # the force follows the mass (refused where the mass changes)

    def discretize(self, ctx: Context) -> None:
        ctx.add_load(integrate.body_force(ctx.mesh.nodes, ctx.mesh.elements, ctx.density, np.asarray(self.a)), curve=curve_json(self.curve))
        ctx.add_acceleration(self.a, curve_json(self.curve))   # the masses outside the mesh (bolts) get rho a too


@feature("base_acceleration_history", "load", "Base acceleration history")
class BaseAccelerationHistory(Feature):
    """Acceleration of the base over time (`transient`, explicit_dynamics): every supported DOF moves together with the
    base; the results are relative to the base, plus the absolute acceleration. Give a table or a curve with a level."""

    direction: Vec3 = field(help="Direction of the base motion")
    table: list[tuple[float, float]] = field(default_factory=list, unit="s, g", help="(time, acceleration) points, linear")
    g: float = field(1.0, unit="g", help="Level of the curve (with `curve`)")
    curve: Curve | None = field(None, help="or a curve shape (ramp, sine, half_sine) times the level g")

    def validate(self) -> None:
        if not np.linalg.norm(np.asarray(self.direction, float)) > 0:
            raise SchemaError("base_acceleration_history: direction must be a non-zero vector")
        if bool(self.table) == (self.curve is not None):
            raise SchemaError("base_acceleration_history: give either a table or a curve")
        if self.table:
            Curve(points=list(self.table)).validate()

    def discretize(self, ctx: Context) -> None:
        d = np.asarray(self.direction, float)
        if self.curve is not None:
            curve, level = dump(self.curve), self.g
        else:
            curve, level = {"shape": "table", "points": [list(p) for p in self.table]}, 1.0
        ctx.add_excitation("base_history", {"direction": [float(x) for x in d / np.linalg.norm(d)], "g": float(level), "curve": curve})
