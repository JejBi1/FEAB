"""Basic supports and loads of structural analyses."""
from __future__ import annotations

import dataclasses as dc

import numpy as np

from feab.discrete import Context
from feab.kernel import integrate
from feab.model.schema import Feature, SchemaError, Vec3, dump, feature, field

CURVE_SHAPES = ("table", "ramp", "sine", "half_sine")    # = feab.analyses._dynamics.CURVE_SHAPES (evaluated there)


@dc.dataclass
class Curve:
    """Load-time curve a(t) of the time integrations (transient, explicit_dynamics); the load acts as a(t) times its value.

    table: linear between the (time, factor) points, the end values hold outside the table. ramp: 0 until `start`,
    linear to 1 at start + duration, then 1. half_sine: sin(pi (t - start) / duration) during the pulse, 0 outside.
    sine: sin(2 pi frequency (t - start)) from `start` on, for `duration` (0 = no end), 0 outside.
    """

    shape: str = field("table", choices=CURVE_SHAPES, help="table | ramp | sine | half_sine")
    points: list[tuple[float, float]] = field(default_factory=list, unit="s, -", help="table: (time, factor) points")
    start: float = field(0.0, unit="s", min=0.0, help="ramp, sine, half_sine: start time")
    duration: float = field(0.0, unit="s", min=0.0, help="ramp: rise time; half_sine: pulse length; sine: length (0 = no end)")
    frequency: float = field(0.0, unit="Hz", min=0.0, help="sine: frequency")

    def validate(self) -> None:
        if self.shape == "table":
            if not self.points:
                raise SchemaError("curve: a table needs at least one (time, factor) point")
            ts = [p[0] for p in self.points]
            if any(b <= a for a, b in zip(ts, ts[1:])):
                raise SchemaError("curve: the times of the table must increase")
        elif self.points:
            raise SchemaError(f"curve: points belong to the shape 'table', not {self.shape!r}")
        if self.shape in ("ramp", "half_sine") and not self.duration > 0:
            raise SchemaError(f"curve: a {self.shape} needs a positive duration")
        if self.shape == "sine" and not self.frequency > 0:
            raise SchemaError("curve: a sine needs a positive frequency")


CURVE_HELP = "Load-time curve of the time integrations (none = full load from t = 0); the other analyses use the load at factor 1"


def _curve(c: Curve | None) -> dict | None:
    return None if c is None else dump(c)


@feature("fixed", "support", "Fixed support")
class Fixed(Feature):
    """All displacements of the selected faces are zero."""

    selection: str = field(help="Selection of faces")

    def discretize(self, ctx: Context) -> None:
        ctx.fix(self.selection, ctx.nodes_of(self.selection))


@feature("displacement", "support", "Prescribed displacement")
class Displacement(Feature):
    """Given displacement components of the selected faces; an empty component stays free."""

    selection: str = field(help="Selection of faces")
    ux: float | None = field(None, unit="mm")
    uy: float | None = field(None, unit="mm")
    uz: float | None = field(None, unit="mm")

    def validate(self) -> None:
        if self.ux is None and self.uy is None and self.uz is None:
            raise SchemaError(f"displacement on {self.selection!r}: give at least one component")

    def discretize(self, ctx: Context) -> None:
        comps = [(i, v) for i, v in enumerate((self.ux, self.uy, self.uz)) if v is not None]
        ctx.fix(self.selection, ctx.nodes_of(self.selection), [c for c, _ in comps], [v for _, v in comps])


@feature("force", "load", "Force")
class Force(Feature):
    """Total force spread over the selected faces in proportion to their area."""

    selection: str = field(help="Selection of faces")
    F: Vec3 = field(unit="N", help="Total force (Fx, Fy, Fz)")
    curve: Curve | None = field(None, help=CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        tris = ctx.faces(self.selection)
        area = integrate.face_area(ctx.mesh.nodes, tris)
        ctx.add_load(integrate.traction(ctx.mesh.nodes, tris, np.asarray(self.F) / area), curve=_curve(self.curve))


@feature("pressure", "load", "Pressure")
class Pressure(Feature):
    """Uniform pressure, positive = into the body."""

    selection: str = field(help="Selection of faces")
    value: float = field(unit="MPa", help="Positive = into the body")
    curve: Curve | None = field(None, help=CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        ctx.add_load(integrate.pressure(ctx.mesh.nodes, ctx.faces(self.selection), self.value), curve=_curve(self.curve))


@feature("acceleration", "load", "Acceleration (gravity)")
class Acceleration(Feature):
    """Inertia load rho * a of all parts; gravity = (0, 0, -9810) mm/s^2."""

    a: Vec3 = field((0.0, 0.0, -9810.0), unit="mm/s^2", help="Acceleration field (the load acts in its direction)")
    curve: Curve | None = field(None, help=CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        ctx.add_load(integrate.body_force(ctx.mesh.nodes, ctx.mesh.tets, ctx.density, np.asarray(self.a)), curve=_curve(self.curve))
        ctx.add_acceleration(self.a, _curve(self.curve))   # the masses outside the mesh (bolts) get rho a too


@feature("base_acceleration_history", "load", "Base acceleration history")
class BaseAccelerationHistory(Feature):
    """Acceleration of the base over time (transient, explicit_dynamics): every supported DOF moves together with the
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
