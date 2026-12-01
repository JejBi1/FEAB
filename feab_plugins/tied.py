"""Tied (bonded) contact of non-conforming meshes: two faces of parts meshed apart are glued together (Nastran BSURF /
BGSET glue, Abaqus *TIE).

Every node of the slave faces is projected onto the master faces (`feab.kernel.surface.project`: nearest point on the
tri6 faces); within the search distance `tolerance` its displacement follows the master face there,
u_s = sum N_i(r, s) u_i (constraint equations, eliminated like the rigid faces; `Context.constraint_builder().equation`).
A slave node farther away is not tied (counted in the notes); a gap within the tolerance is bridged rigidly (the slave
node keeps its position: no initial stress). Nodes that both faces share are already joined and are skipped, as are
slave DOFs held by a support or tied by another feature.

Put the finer mesh on the slave side: the coarse master face then carries the fine one (the other way round, master
nodes between the slave nodes are not held and the interface can open between them).
"""
from __future__ import annotations

import numpy as np

from feab.discrete import Context, DiscretizationError
from feab.kernel.surface import project
from feab.model.schema import Feature, SchemaError, feature, field

AUTO_TOL = 0.5                              # default search distance = 0.5 x the mean edge of the master faces


@feature("tied", "connection", "Tied (bonded) contact of non-conforming meshes")
class Tied(Feature):
    """The slave faces are glued to the master faces (the meshes need not match)."""

    slave: str = field(help="Selection of the slave faces (the finer mesh)")
    master: str = field(help="Selection of the master faces")
    tolerance: float = field(0.0, unit="mm", min=0.0, help="Search distance (0 = half of the mean master edge length)")
    name: str = field("", help="Name (empty = 'slave - master')")

    def validate(self) -> None:
        if not self.slave or not self.master or self.slave == self.master:
            raise SchemaError("tied: give two different selections, slave and master")

    def discretize(self, ctx: Context) -> None:
        what = self.name or f"tied {self.slave!r} - {self.master!r}"
        X = ctx.mesh.nodes
        mt = ctx.faces(self.master)
        shared = set(np.unique(mt).tolist())
        slave = np.array([n for n in ctx.nodes_of(self.slave).tolist() if n not in shared], np.int64)
        if not len(slave):
            raise DiscretizationError(f"{what}: every slave node is a node of the master faces (the parts are joined already)")
        c = X[mt[:, :3]]
        edge = float(np.linalg.norm(c - np.roll(c, 1, axis=1), axis=2).mean())
        tol = self.tolerance or AUTO_TOL * edge
        face, N, dist = project(X, mt, X[slave])
        ok = dist <= tol
        if not ok.any():
            raise DiscretizationError(f"{what}: no slave node lies within {tol:.4g} mm of the master faces (closest "
                                      f"{float(dist.min()):.4g} mm); check the selections or raise the tolerance")
        b = ctx.constraint_builder()
        held = 0
        for n, m6, w in zip(slave[ok], mt[face[ok]], N[ok]):
            for i in range(3):
                d = 3 * int(n) + i
                if ctx.fixed[d] or b.is_dependent(d):
                    held += 1
                    continue
                b.equation(d, [(3 * int(m) + i, float(wk)) for m, wk in zip(m6, w) if abs(wk) > 1e-14], 0.0, what)
        if (~ok).any():
            ctx.note(f"{what}: {int((~ok).sum())} slave node(s) farther than {tol:.4g} mm from the master faces are not tied")
        if held:
            ctx.note(f"{what}: {held} slave DOF(s) held by a support or another constraint are not tied")
