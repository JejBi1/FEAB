"""Initial conditions of the nonlinear dynamics in CalculiX (`nonlinear_dynamic`): the initial velocity of parts or of the
nodes of a selection (a drop, an impact). The session refuses it in the other analysis types (`EXCITATIONS`)."""
from __future__ import annotations

import numpy as np

from feab.discrete import Context, DiscretizationError
from feab.model.schema import Feature, SchemaError, Vec3, feature, field


@feature("initial_velocity", "load", "Initial velocity (nonlinear_dynamic)")
class InitialVelocity(Feature):
    """Velocity at t = 0 of every node of the listed parts (empty = all parts), or of the nodes of a selection; the
    motion starts from the undeformed state (nonlinear_dynamic: CalculiX *INITIAL CONDITIONS, TYPE=VELOCITY). Supported
    DOFs keep their prescribed motion. A later initial velocity of the same node replaces the earlier one."""

    v: Vec3 = field(unit="mm/s", help="Velocity (vx, vy, vz) at t = 0")
    parts: list[str] = field(default_factory=list, help="Parts that move (empty = all parts; or give a selection)")
    selection: str = field("", help="Selection of faces: only its nodes move (or give parts)")

    def validate(self) -> None:
        if not np.any(np.asarray(self.v, float)):
            raise SchemaError("initial_velocity: v must not be zero")
        if self.parts and self.selection:
            raise SchemaError("initial_velocity: give parts or a selection, not both")

    def discretize(self, ctx: Context) -> None:
        if self.selection:
            nodes = ctx.nodes_of(self.selection)
        else:
            el = ctx.mesh.elements[ctx.elements_of(self.parts)]
            nodes = np.unique(el[el >= 0])                     # a hex mesh: -1 = the padding of a wedge
        if not len(nodes):
            raise DiscretizationError("initial_velocity: no node")
        ctx.add_excitation("initial_velocity", {"nodes": [int(i) for i in nodes], "v": [float(x) for x in self.v]})
