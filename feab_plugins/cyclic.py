"""Cyclic symmetry: a sector of a body that repeats N times about an axis, for loads and modes that repeat in every sector
(nodal diameter 0: a rotating disc, a flange with N bolts under the same load, the in-phase modes).

The nodes of the `high` cut face, turned back by the sector angle about the axis, are projected onto the `low` cut face
(`feab.kernel.surface.project`, tri6 shape functions: the meshes of the two faces need not match). Each component of a
high node follows the turned displacement of the low face there: u_h = R(angle) sum N_i u_i (constraint equations,
eliminated like the rigid faces; `Context.constraint_builder().equation`). A node on the axis (it lies on both faces) can
only move along the axis: its two components normal to the axis are held (`Context.fix_local`).

The sector still turns freely about the axis (that motion repeats in every sector): a static analysis needs a support
against it (a tangential support or a point). Modal analyses give the modes of nodal diameter 0 only; the other nodal
diameters need complex constraints and are not computed.
"""
from __future__ import annotations

import numpy as np

from feab.discrete import Context, DiscretizationError
from feab.kernel.surface import project
from feab.model.schema import Feature, SchemaError, Vec3, feature, field

TOL = 1e-3                                  # largest distance from a turned high node to the low face / the model size


def rotation(axis, angle: float) -> np.ndarray:
    """Rotation matrix about the unit `axis` by `angle` [rad] (Rodrigues)."""
    e = np.asarray(axis, float) / np.linalg.norm(axis)
    K = np.array([[0, -e[2], e[1]], [e[2], 0, -e[0]], [-e[1], e[0], 0]])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K


@feature("cyclic_symmetry", "support", "Cyclic symmetry")
class CyclicSymmetry(Feature):
    """The high cut face of a sector follows the low cut face turned by the sector angle 360 / sectors about the axis
    (the right-hand rule turns low into high)."""

    low: str = field(help="Selection of the low cut face")
    high: str = field(help="Selection of the high cut face (= the low face turned by the sector angle)")
    sectors: int = field(help="Number of sectors in 360 degrees", min=2)
    axis_point: Vec3 = field((0.0, 0.0, 0.0), unit="mm", help="A point on the axis")
    axis: Vec3 = field((0.0, 0.0, 1.0), help="Direction of the axis")

    def validate(self) -> None:
        if not np.linalg.norm(self.axis) > 0:
            raise SchemaError("cyclic_symmetry: the axis is a zero vector")

    @property
    def selection(self) -> str:                               # the support label (reactions)
        return self.high

    def discretize(self, ctx: Context) -> None:
        what = f"cyclic_symmetry {self.low!r} -> {self.high!r}"
        X = ctx.mesh.nodes
        c, e = np.asarray(self.axis_point, float), np.asarray(self.axis, float) / np.linalg.norm(self.axis)
        R = rotation(e, 2 * np.pi / self.sectors)
        low_tris = ctx.faces(self.low)
        high = ctx.nodes_of(self.high)
        size = float(np.ptp(X, axis=0).max()) or 1.0
        rel = X[high] - c
        on_axis = np.linalg.norm(rel - np.outer(rel @ e, e), axis=1) <= 1e-9 * size
        if on_axis.any():                                     # u = R u on the axis: only the axial motion is left
            e1 = np.cross(e, np.eye(3)[int(np.argmin(np.abs(e)))])
            e1 /= np.linalg.norm(e1)
            A = np.broadcast_to(np.stack([e1, np.cross(e, e1), e]), (int(on_axis.sum()), 3, 3))
            ctx.fix_local(self.high, high[on_axis], A, [0, 1], [0.0, 0.0])
        high = high[~on_axis]
        back = c + (X[high] - c) @ R                          # R^T (x - c): the high nodes turned back onto the low face
        face, N, dist = project(X, low_tris, back)
        bad = dist > TOL * size
        if bad.any():
            i = int(np.argmax(dist))
            raise DiscretizationError(f"{what}: {int(bad.sum())} node(s) of the high face turned by -{360 / self.sectors:.6g} deg "
                                      f"do not lie on the low face (largest distance {dist[i]:.4g} mm at "
                                      f"{[round(float(x), 4) for x in X[high[i]]]}); check the axis and the number of sectors")
        b = ctx.constraint_builder()
        masters = low_tris[face]                              # (h, 6)
        if np.isin(masters, high).any():
            raise DiscretizationError(f"{what}: the low and the high face share nodes off the axis")
        skipped = 0
        for n, m6, w in zip(high, masters, N):
            for i in range(3):
                d = 3 * int(n) + i
                if ctx.fixed[d] or b.is_dependent(d):
                    skipped += 1                              # held by a support (consistent when the support repeats)
                    continue
                terms = [(3 * int(m) + j, float(R[i, j] * wk)) for m, wk in zip(m6, w) for j in range(3)
                         if abs(R[i, j] * wk) > 1e-14]
                b.equation(d, terms, 0.0, what)
        ctx.add_reaction_dofs(self.high, 3 * high[:, None] + np.arange(3))
        if skipped:
            ctx.notes.setdefault(f"skipped:{self.high}", set()).add(skipped)
