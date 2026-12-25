"""Supports and loads of the 2D analyses (physics "twod": twod_static, twod_modal). They write into
`feab.analyses._twod.TwodContext`. A support takes the NODES of a selection (rule by rule on every node: a plane through
an edge of the section picks the edge); an edge load acts on the boundary edges whose three nodes are all in it.
Forces are totals: over the whole circumference (axisymmetric) or over the whole thickness (plane stress / strain)."""
from __future__ import annotations

import numpy as np

from feab.discrete import DiscretizationError
from feab.model import SchemaError
from feab.model.schema import Feature, Vec3, feature, field


def _in_plane(v, what: str, axisym: bool = False) -> np.ndarray:
    v = np.asarray(v, float)
    if v[2] or (axisym and v[0]):
        raise DiscretizationError(f"{what}: a 2D load has no z component" + (" and, axisymmetric, no radial (x) body "
                                  "force" if axisym else ""))
    return v


@feature("twod_support", "support", "2D support", physics="twod")
class TwodSupport(Feature):
    """fixed: both displacements. symmetry: the displacement normal to the plane rule of the selection (x or y).
    roller: the displacement along `direction` (x or y). Inclined supports are not in this version."""

    selection: str = field(help="Selection (nodes by its rules: a plane through an edge picks the edge)")
    type: str = field("fixed", choices=("fixed", "symmetry", "roller"),
                      help="fixed: no displacement. symmetry: the line of symmetry. roller: held in one direction only.")
    direction: Vec3 | None = field(None, help="roller: the held direction, (1, 0, 0) or (0, 1, 0)")

    def validate(self) -> None:
        if (self.type == "roller") != (self.direction is not None):
            raise SchemaError(f"twod_support on {self.selection!r}: a roller needs a direction, and only a roller has one")

    def apply_twod(self, ctx) -> None:
        nodes = ctx.nodes(self.selection)
        if self.type == "fixed":
            ctx.fix(self.selection, nodes, (0, 1))
            return
        if self.type == "roller":
            m = np.asarray(self.direction, float)
        else:
            plane = ctx._sel(self.selection).plane
            if plane is None:
                raise DiscretizationError(f"twod_support symmetry on {self.selection!r}: the selection needs a plane rule")
            m = np.asarray(plane.normal, float)
        m = m / (np.linalg.norm(m) or 1.0)
        i = int(np.argmax(np.abs(m)))
        if i == 2 or abs(m[i]) < 1 - 1e-12:
            raise DiscretizationError(f"twod_support on {self.selection!r}: the held direction must be x or y "
                                      "(inclined 2D supports are not in this version)")
        ctx.fix(self.selection, nodes, (i,))


@feature("twod_pressure", "load", "2D pressure", physics="twod")
class TwodPressure(Feature):
    """Uniform pressure on the boundary edges of the selection, positive = pushes on the material (against the outward
    normal)."""

    selection: str = field(help="Selection of an edge of the section")
    value: float = field(unit="MPa", help="Positive = against the outward normal")

    def apply_twod(self, ctx) -> None:
        ctx.add_load(ctx.edge_load(ctx.boundary_edges(self.selection), pressure=self.value)[0])


@feature("twod_force", "load", "2D edge force", physics="twod")
class TwodForce(Feature):
    """Total force spread uniformly over the boundary edges of the selection (by the edge area: length x thickness, or
    length x 2 pi r). Axisymmetric: Fy = the total axial force; Fx = the sum of a uniform radial ring load."""

    selection: str = field(help="Selection of an edge of the section")
    F: Vec3 = field(unit="N", help="Total force (Fx, Fy, 0)")

    def apply_twod(self, ctx) -> None:
        F = _in_plane(self.F, f"twod_force on {self.selection!r}")
        e = ctx.boundary_edges(self.selection)
        measure = ctx.edge_load(e)[1]
        ctx.add_load(ctx.edge_load(e, traction=F / measure)[0])


@feature("twod_acceleration", "load", "2D acceleration (gravity)", physics="twod")
class TwodAcceleration(Feature):
    """Inertia load rho a of all parts; axisymmetric: along the axis (y) only."""

    a: Vec3 = field((0.0, -9810.0, 0.0), unit="mm/s^2", help="Acceleration field (the load acts in its direction)")

    def apply_twod(self, ctx) -> None:
        a = _in_plane(self.a, "twod_acceleration", ctx.kind == "axisymmetric")
        ctx.add_load(ctx.body_load(lambda x, e: ctx.rho[e][:, None] * a[None, :2]))


@feature("twod_rotation", "load", "2D rotation (centrifugal)", physics="twod")
class TwodRotation(Feature):
    """Centrifugal load rho omega^2 r of a steady rotation: axisymmetric about the axis (y), plane about the z axis
    through the origin."""

    omega: float = field(unit="rad/s", help="Angular speed")

    def apply_twod(self, ctx) -> None:
        mask = np.array([1.0, 0.0]) if ctx.kind == "axisymmetric" else np.ones(2)
        ctx.add_load(ctx.body_load(lambda x, e: ctx.rho[e][:, None] * self.omega ** 2 * x * mask))


@feature("twod_temperature", "load", "2D uniform temperature change", physics="twod")
class TwodTemperature(Feature):
    """Uniform temperature change dT of all parts, or of the named `parts` only (thermal strain alpha dT; the materials of
    the heated parts need alpha). The other parts keep no thermal strain, so the strain steps at the boundary of the
    heated parts (a hot spot): this is done by the expansion of the element sets, not by nodal temperatures, which could
    not step at the shared nodes. All the temperature loads of an analysis heat the same parts."""

    dT: float = field(unit="K", help="Temperature change from the stress-free state")
    parts: list[str] = field(default_factory=list, help="Heated parts (empty = all)")

    def apply_twod(self, ctx) -> None:
        if ctx.case < 0:
            raise DiscretizationError("a load can only be added inside a load case")
        ctx.heat_parts(self.parts)
        ctx.dT[ctx.case] += self.dT
