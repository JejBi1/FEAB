"""Elastic support (surface springs), point mass and non-structural surface mass: stiffness and mass blocks outside the
tet10 mesh (`Context.add_block`, `feab.kernel.blocks`), taken by every structural analysis that eliminates constraint
equations (statics, eigen analyses, buckling, model checks, responses, time integrations).

Elastic support: K = int N^T (kn n n^T + kt (I - n n^T)) N dA per tri6 face (`integrate.face_spring`), the foundation of
Winkler with a tangential part; the reaction of the support is - the spring forces.

Point mass (CONM2): a mass m and an inertia tensor J about its centre of gravity at a point, carried by the selected faces:
rigid = on the reference point of the rigid faces (RBE2, the exact 6 x 6 rigid mass); deformable = the distributing coupling
(RBE3): the point moves as D^T u, D = the nodal forces of a unit force / moment at the point (`integrate.remote_operator`),
so the mass on the face DOFs is D M_p D^T (dense over the face nodes, the faces keep their stiffness).

Surface mass: a mass per area mu (or a total mass spread by area) on faces, M = mu int N^T N dA (paint, insulation blankets,
harness, the mass of components smeared over a panel).
"""
from __future__ import annotations

import numpy as np

from feab.discrete import Context, DiscretizationError
from feab.discrete import PointMass as PointMassRecord
from feab.kernel import integrate
from feab.model.schema import Feature, SchemaError, Vec3, feature, field

BEHAVIORS = ("rigid", "deformable")


@feature("elastic_support", "support", "Elastic support (surface springs)")
class ElasticSupport(Feature):
    """Springs between the selected faces and the ground: normal stiffness kn and tangential stiffness kt per area
    (a foundation, a rubber pad, the stiffness of a neighbouring structure that is not modelled). Stiffness per area
    = E / thickness of a pad of modulus E; the total stiffness = k x area."""

    selection: str = field(help="Selection of faces")
    k_normal: float = field(unit="N/mm^3", help="Normal stiffness per area")
    k_tangential: float = field(0.0, unit="N/mm^3", help="Tangential stiffness per area (0 = the faces slide freely)")

    def validate(self) -> None:
        if self.k_normal < 0 or self.k_tangential < 0 or not (self.k_normal > 0 or self.k_tangential > 0):
            raise SchemaError(f"elastic_support on {self.selection!r}: give a positive normal or tangential stiffness")

    def discretize(self, ctx: Context) -> None:
        tris = ctx.faces(self.selection)
        K = integrate.face_spring(ctx.mesh.nodes, tris, self.k_normal, self.k_tangential)
        ctx.add_block(self.selection, (3 * tris[:, :, None] + np.arange(3)).reshape(len(tris), 18), K=K, local=True)


def _inertia(J) -> np.ndarray:
    Ixx, Iyy, Izz, Ixy, Iyz, Ixz = J
    return np.array([[Ixx, Ixy, Ixz], [Ixy, Iyy, Iyz], [Ixz, Iyz, Izz]], float)


@feature("point_mass", "connection", "Point mass")
class PointMass(Feature):
    """A mass at a point (a unit, a battery, a wheel, a camera) carried by the selected faces (its mounting faces): rigid =
    the faces move rigidly with the point (RBE2); deformable = the distributing coupling (RBE3, the faces keep their
    stiffness). The inertia tensor is about the centre of gravity = the point, in global axes (0 = a point mass). A rigid
    point mass on faces that a remote support or a rigid remote load already makes rigid joins that rigid body: its mass
    and inertia act at its own point, off the reference point (a heavy needle under a rigid head)."""

    selection: str = field(help="Selection of the mounting faces")
    mass: float = field(unit="t", help="Mass (1 kg = 0.001 t)")
    point: Vec3 | None = field(None, unit="mm", help="Centre of gravity (none = the area centroid of the faces)")
    inertia: tuple[float, float, float, float, float, float] = field(
        (0.0, 0.0, 0.0, 0.0, 0.0, 0.0), unit="t mm^2", help="Ixx Iyy Izz Ixy Iyz Ixz about the centre of gravity")
    behavior: str = field("rigid", choices=BEHAVIORS, help="rigid: the faces keep their shape (RBE2). deformable: the mass is "
                                                             "spread over the faces and does not stiffen them (RBE3).")

    def validate(self) -> None:
        if not self.mass > 0:
            raise SchemaError(f"point_mass on {self.selection!r}: the mass must be positive")
        J = _inertia(self.inertia)
        if np.linalg.eigvalsh(J).min() < -1e-12 * max(np.abs(J).max(), 1e-300):
            raise SchemaError(f"point_mass on {self.selection!r}: the inertia tensor is not positive semi-definite")

    def discretize(self, ctx: Context) -> None:
        from feab.kernel.constraints import rigid_mass
        label = f"point_mass on {self.selection!r}"
        tris = ctx.faces(self.selection)
        p = integrate.area_properties(ctx.mesh.nodes, tris)[1] if self.point is None else np.asarray(self.point, float)
        M6 = rigid_mass(self.mass, np.zeros(3), _inertia(self.inertia))
        ctx.add_point_mass(PointMassRecord(label, tris, p, float(self.mass), _inertia(self.inertia)))
        if self.behavior == "rigid":
            pair = ctx.rigid_face(self.selection, p, label, share=True)
            r = p - ctx.rigid_point(pair)                  # the centre of gravity off the reference point of the body
            ctx.add_block(label, ctx.constraint_builder().pair_dofs(pair),
                          M=rigid_mass(self.mass, r, _inertia(self.inertia)) if np.any(r) else M6)
            return
        try:
            idx, D = integrate.remote_operator(ctx.mesh.nodes, tris, p)
        except (ValueError, np.linalg.LinAlgError) as e:
            raise DiscretizationError(f"{label}: {e}") from None
        dofs = (3 * idx[:, None] + np.arange(3)).ravel()
        M = D @ M6 @ D.T
        ctx.add_block(label, dofs, M=0.5 * (M + M.T))


@feature("surface_mass", "connection", "Surface (non-structural) mass")
class SurfaceMass(Feature):
    """Mass spread over faces without stiffness: a mass per area, or a total mass spread by area."""

    selection: str = field(help="Selection of faces")
    per_area: float | None = field(None, unit="t/mm^2", help="Mass per area (1 kg/m^2 = 1e-9 t/mm^2)")
    mass: float | None = field(None, unit="t", help="Total mass spread by area (instead of the mass per area)")

    def validate(self) -> None:
        if (self.per_area is None) == (self.mass is None):
            raise SchemaError(f"surface_mass on {self.selection!r}: give either the mass per area or the total mass")
        if not (self.per_area or self.mass or 0.0) > 0:
            raise SchemaError(f"surface_mass on {self.selection!r}: the mass must be positive")

    def discretize(self, ctx: Context) -> None:
        tris = ctx.faces(self.selection)
        mu = self.per_area
        if mu is None:
            mu = self.mass / integrate.face_area(ctx.mesh.nodes, tris)
        M = integrate.face_mass(ctx.mesh.nodes, tris, mu)
        ctx.add_block(f"surface_mass on {self.selection!r}", (3 * tris[:, :, None] + np.arange(3)).reshape(len(tris), 18), M=M,
                      local=True)
