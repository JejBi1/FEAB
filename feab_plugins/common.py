"""Helpers that several plugins share (no feature is registered here): the load-time curve of the time integrations, the lookup of a
coordinate system, the axis of cylindrical faces, a prescribed displacement in a coordinate system and nodes that follow tri6 faces."""
from __future__ import annotations

import dataclasses as dc

import numpy as np

from feab.discrete import Context, DiscretizationError
from feab.kernel import integrate
from feab.kernel.csys import axes as csys_axes
from feab.kernel.csys import fit_cylinder, local_axes
from feab.model import CoordinateSystem
from feab.model.schema import SchemaError, dump, field

CYLINDER_TOL = 0.02                     # largest RMS of |distance - radius| / radius of faces taken for a cylinder

CURVE_SHAPES = ("table", "ramp", "sine", "half_sine")    # = feab.analyses._dynamics.CURVE_SHAPES (evaluated there)


@dc.dataclass
class Curve:
    """Load-time curve a(t) of the time integrations (transient, explicit_dynamics); the load acts as a(t) times its value.

    table: linear between the (time, factor) points, the end values hold outside the table; `period` repeats it. ramp: 0 until `start`,
    linear to 1 at start + duration, then 1. half_sine: sin(pi (t - start) / duration) during the pulse, 0 outside.
    sine: sin(2 pi frequency (t - start)) from `start` on, for `duration` (0 = no end), 0 outside.
    """

    shape: str = field("table", choices=CURVE_SHAPES, help="table | ramp | sine | half_sine")
    points: list[tuple[float, float]] = field(default_factory=list, unit="s, -", help="table: (time, factor) points")
    start: float = field(0.0, unit="s", min=0.0, help="ramp, sine, half_sine: start time")
    duration: float = field(0.0, unit="s", min=0.0, help="ramp: rise time; half_sine: pulse length; sine: length (0 = no end)")
    frequency: float = field(0.0, unit="Hz", min=0.0, help="sine: frequency")
    period: float = field(0.0, unit="s", min=0.0, help="table: repeat it with this period (0 = no repetition)")

    def validate(self) -> None:
        if self.shape == "table":
            if not self.points:
                raise SchemaError("curve: a table needs at least one (time, factor) point")
            ts = [p[0] for p in self.points]
            if any(b <= a for a, b in zip(ts, ts[1:])):
                raise SchemaError("curve: the times of the table must increase")
            if self.period and not (ts[0] >= 0 and ts[-1] <= self.period * (1 + 1e-9)):
                raise SchemaError("curve: the times of a repeated table lie between 0 and the period")
        elif self.points:
            raise SchemaError(f"curve: points belong to the shape 'table', not {self.shape!r}")
        if self.period and self.shape != "table":
            raise SchemaError(f"curve: a period belongs to the shape 'table', not {self.shape!r}")
        if self.shape in ("ramp", "half_sine") and not self.duration > 0:
            raise SchemaError(f"curve: a {self.shape} needs a positive duration")
        if self.shape == "sine" and not self.frequency > 0:
            raise SchemaError("curve: a sine needs a positive frequency")


CURVE_HELP = "Load-time curve of the time integrations (none = full load from t = 0); the other analyses use the load at factor 1"


def curve_json(c: Curve | None) -> dict | None:
    return None if c is None else dump(c)


def csys_of(ctx: Context, name: str, what: str):
    try:
        return ctx.project.csys(name)
    except SchemaError as e:
        raise DiscretizationError(f"{what}: {e}") from None


def cylinder_axis(ctx: Context, selection: str, csys: str, what: str) -> CoordinateSystem:
    """The cylindrical coordinate system of cylindrical faces: `csys` (must be cylindrical), or one fitted to the faces
    (`csys.fit_cylinder`, RMS deviation at most CYLINDER_TOL of the radius)."""
    if csys:
        cs = csys_of(ctx, csys, what)
        if cs.kind != "cylindrical":
            raise DiscretizationError(f"{what}: the coordinate system {csys!r} is not cylindrical")
        return cs
    tris = ctx.faces(selection)
    idx, nrm = integrate.node_normals(ctx.mesh.nodes, tris)
    try:
        c, ax, R, res = fit_cylinder(ctx.mesh.nodes[idx], nrm)
    except ValueError as e:
        raise DiscretizationError(f"{what}: {e}") from None
    if not res <= CYLINDER_TOL:
        raise DiscretizationError(f"{what}: the faces are not a cylinder (RMS deviation {100 * res:.1f} % of the radius "
                                  f"{R:.4g} mm); select cylindrical faces or give a cylindrical coordinate system")
    x = np.cross(ax, np.eye(3)[int(np.argmin(np.abs(ax)))])
    return CoordinateSystem("(fitted)", kind="cylindrical", origin=tuple(c), z=tuple(ax), x=tuple(x))


def displacement_in_csys(ctx: Context, selection: str, csys: str, values) -> None:
    """The prescribed displacement components (u1, u2, u3; None = free) of a selection in the axes of a coordinate system
    (a cylindrical one: radial, tangential, axial at every node)."""
    cs = csys_of(ctx, csys, f"displacement on {selection!r}")
    nodes = ctx.nodes_of(selection)
    if cs.kind == "rectangular":
        A = np.broadcast_to(csys_axes(cs), (len(nodes), 3, 3))
    else:
        A, on = local_axes(cs, ctx.mesh.nodes[nodes])
        if on.any() and any(values[i] is not None for i in (0, 1)):
            raise DiscretizationError(f"displacement on {selection!r}: {int(on.sum())} node(s) lie on the axis of {csys!r} "
                                      "(no radial or tangential direction there)")
    comps = [i for i, v in enumerate(values) if v is not None]
    ctx.fix_local(selection, nodes, A, comps, [values[i] for i in comps])


def follow_faces(ctx: Context, nodes, masters, N, R: np.ndarray, what: str) -> int:
    """Constraint equations u = R sum N_i u_i of every DOF of `nodes` on the tri6 faces `masters` (shape function values N, rotation R);
    a DOF held by a support (consistent when the support repeats) or already dependent is skipped. -> the number of skipped DOFs."""
    b, skipped = ctx.constraint_builder(), 0
    for n, m6, w in zip(nodes, masters, N):
        for i in range(3):
            d = 3 * int(n) + i
            if ctx.fixed[d] or b.is_dependent(d):
                skipped += 1
                continue
            b.equation(d, [(3 * int(m) + j, float(R[i, j] * wk)) for m, wk in zip(m6, w) for j in range(3)
                           if abs(R[i, j] * wk) > 1e-14], 0.0, what)
    return skipped
