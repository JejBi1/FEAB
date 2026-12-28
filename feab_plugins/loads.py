"""Loads with a field: rotation (centrifugal and angular acceleration), hydrostatic pressure, bearing load.

Rotation: the inertia load of a body turning at omega [rad/s] about an axis (point c, unit direction e) with the angular
acceleration alpha: rho (omega^2 r_perp - alpha e x r), r = x - c, r_perp = r - (r.e) e (the d'Alembert force: outward,
and against the angular acceleration). Consistent nodal forces by the 64-point rule (exact: the field is linear in x). The
surface masses get M_b a(x); a point mass gets F = m a(p) and the moment - omega x (J omega) - J alpha e at its point,
carried to its faces by the distributing coupling (exact on a rigid face). Linear statics: no stress stiffening and no
spin softening (the stiffness does not change with omega).

Hydrostatic pressure: p = rho_f |g| depth + p_surface, depth = (x - x_s) . (-g / |g|) below the free surface point x_s,
0 above it (the faces above the surface carry only p_surface).

Bearing load: a radial force F on cylindrical faces (a pin in a hole, a shaft in a bearing seat) as the pressure
p = p0 cos(theta) on the half of the cylinder that the force pushes against (theta = the angle between the radial
direction and the force, normal to the axis); p0 from the resultant: the component of the pressure force along F equals |F|.
"""
from __future__ import annotations

import numpy as np

from feab.discrete import Context, DiscretizationError
from feab.kernel import integrate
from feab.kernel.csys import axes as csys_axes
from feab.model.schema import Feature, SchemaError, Vec3, feature, field
from feab_plugins.common import cylinder_axis

RPM = 2.0 * np.pi / 60.0


def _unit(v, what: str) -> np.ndarray:
    v = np.asarray(v, float)
    n = float(np.linalg.norm(v))
    if not n > 0:
        raise SchemaError(f"{what}: the direction is a zero vector")
    return v / n


@feature("rotation", "load", "Rotation (centrifugal)")
class Rotation(Feature):
    """Centrifugal load of all parts (or of the listed parts) turning about an axis, with an optional angular acceleration
    (its inertia load). Point and surface masses are loaded too."""

    speed: float = field(unit="rpm", help="Speed of rotation (revolutions per minute)")
    axis_point: Vec3 = field((0.0, 0.0, 0.0), unit="mm", help="A point on the axis")
    axis: Vec3 = field((0.0, 0.0, 1.0), help="Direction of the axis (right-hand rule for the speed)")
    angular_acceleration: float = field(0.0, unit="rad/s^2", help="Angular acceleration about the axis")
    parts: list[str] = field(default_factory=list, help="Parts that turn (empty = all)")
    MASS_LOAD = True                                          # the force follows the mass (refused where the mass changes)

    def validate(self) -> None:
        _unit(self.axis, "rotation")
        if self.speed == 0.0 and self.angular_acceleration == 0.0:
            raise SchemaError("rotation: give a speed or an angular acceleration")

    def field(self):
        e = _unit(self.axis, "rotation")
        c = np.asarray(self.axis_point, float)
        w2, al = (self.speed * RPM) ** 2, float(self.angular_acceleration)

        def a(x):
            r = x - c
            rp = r - np.einsum("...c,c->...", r, e)[..., None] * e
            return w2 * rp - al * np.cross(e, r)
        return a

    def discretize(self, ctx: Context) -> None:
        a = self.field()
        el = ctx.elements_of(self.parts)
        rho = ctx.density[el]
        ctx.add_load(integrate.body_force_field(ctx.mesh.nodes, ctx.mesh.elements[el], rho, a), label="rotation")
        if self.parts:
            return                                             # the masses outside the mesh turn with all parts only
        f = ctx.block_inertia(a, skip=[pm.label for pm in ctx.point_masses])
        if np.any(f):
            ctx.add_load(f)
        e = _unit(self.axis, "rotation")
        om = self.speed * RPM * e
        for pm in ctx.point_masses:
            F = pm.mass * a(pm.point[None])[0]
            M = -np.cross(om, pm.J @ om) - pm.J @ (self.angular_acceleration * e)
            try:
                ctx.add_load(integrate.remote_load(ctx.mesh.nodes, pm.tris, F, M, pm.point))
            except ValueError as err:
                raise DiscretizationError(f"rotation: {pm.label}: {err}") from None


@feature("hydrostatic_pressure", "load", "Hydrostatic pressure")
class HydrostaticPressure(Feature):
    """Pressure of a liquid on the wetted faces: rho_f |g| depth below the free surface (+ the pressure above the surface)."""

    selection: str = field(help="Selection of the wetted faces")
    fluid_density: float = field(unit="t/mm^3", help="Density of the liquid (water 1e-9)")
    surface_point: Vec3 = field(unit="mm", help="A point of the free surface")
    gravity: Vec3 = field((0.0, 0.0, -9810.0), unit="mm/s^2", help="Gravity (its direction points down)")
    surface_pressure: float = field(0.0, unit="MPa", help="Pressure above the free surface (gas)")

    def validate(self) -> None:
        _unit(self.gravity, f"hydrostatic_pressure on {self.selection!r}")
        if self.fluid_density <= 0:
            raise SchemaError(f"hydrostatic_pressure on {self.selection!r}: the fluid density must be positive")

    def discretize(self, ctx: Context) -> None:
        g = np.asarray(self.gravity, float)
        gn = float(np.linalg.norm(g))
        down, xs = g / gn, np.asarray(self.surface_point, float)
        rg, p0 = self.fluid_density * gn, float(self.surface_pressure)

        def p(x):
            return p0 + rg * np.maximum(np.einsum("...c,c->...", x - xs, down), 0.0)
        ctx.add_load(integrate.pressure_field(ctx.mesh.nodes, ctx.faces(self.selection), p), label=self.selection)


AXIAL_TOL = 0.01                # largest |axial part| / |force| of a bearing load: the lean of an axis fitted to a coarse mesh (measured up to
                                # 0.0014 on holes with straightened elements)


@feature("bearing_load", "load", "Bearing load")
class BearingLoad(Feature):
    """A radial force on cylindrical faces (a hole loaded by a pin, a bearing seat): the pressure p0 cos(theta) on the
    half that the force pushes against. The axis is fitted to the faces or given by a cylindrical coordinate system."""

    selection: str = field(help="Selection of cylindrical faces")
    F: Vec3 = field(unit="N", help="Force (normal to the axis; an axial component is refused)")
    csys: str = field("", help="Cylindrical coordinate system of the axis ('' = fitted to the faces)")

    def validate(self) -> None:
        _unit(self.F, f"bearing_load on {self.selection!r}")

    def discretize(self, ctx: Context) -> None:
        what = f"bearing_load on {self.selection!r}"
        cs = cylinder_axis(ctx, self.selection, self.csys, what)
        ez, c = csys_axes(cs)[2], np.asarray(cs.origin, float)
        F = np.asarray(self.F, float)
        eF = F / np.linalg.norm(F)
        if abs(eF @ ez) > AXIAL_TOL:
            raise DiscretizationError(f"{what}: the force has a component along the axis ({F @ ez:.6g} N); a bearing load is radial")
        ez = ez - (eF @ ez) * eF                    # the axis fitted to a coarse mesh leans a little: the force stays radial
        ez /= np.linalg.norm(ez)
        tris = ctx.faces(self.selection)

        def side(sign):
            def shape(x):
                r = x - c
                rp = r - np.einsum("...c,c->...", r, ez)[..., None] * ez
                cos = np.einsum("...c,c->...", rp, eF) / np.maximum(np.linalg.norm(rp, axis=-1), 1e-300)
                return np.maximum(sign * cos, 0.0)
            return shape
        # a hole: the pin pushes the wall on the side the force points to; a shaft: the seat pushes from the other side.
        # The side whose pressure (into the body) has its resultant along F is the loaded one.
        best = None
        for sign in (1.0, -1.0):
            unit = integrate.pressure_field(ctx.mesh.nodes, tris, side(sign))
            along = float(unit.reshape(-1, 3).sum(axis=0) @ eF)
            if along > 0 and (best is None or along > best[1]):
                best = (unit, along)
        if best is None:
            raise DiscretizationError(f"{what}: the faces carry no pressure in the direction of the force")
        ctx.add_load(best[0] * (np.linalg.norm(F) / best[1]), label=self.selection)
