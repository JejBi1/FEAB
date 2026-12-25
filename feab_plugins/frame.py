"""Supports and loads of the frame analyses (physics "frame"): they write into the supports / loads of a discretized frame
(`feab.analytic.frame.Supports`, `Loads`). Global axes unless stated; units mm, N, N mm, K.

`frame_support` (held components, no springs) and `node_load` also act in the shell analyses of a mixed model with beams
(`apply_shell`: the frame node is a node of the B32R beams, `feab.analyses._shell.ShellContext.frame_node`)."""
from __future__ import annotations

import numpy as np

from feab.discrete import DiscretizationError
from feab.model.frame import COMPONENTS
from feab.model.schema import Feature, SchemaError, Vec3, feature, field


@feature("frame_support", "support", "Frame support", physics="frame")
class FrameSupport(Feature):
    """Held components of a frame node and springs (also rotational) instead of a constraint."""

    node: str = field(help="Frame node")
    fixed: list[str] = field(default_factory=lambda: list(COMPONENTS), choices=COMPONENTS, unique=True,
                             help="Held components: the displacements ux, uy, uz and the rotations rx, ry, rz")
    springs: dict[str, float] = field(default_factory=dict, unit="N/mm, N mm/rad", choices=COMPONENTS,
                                      help="Component on a spring instead of a constraint, and its stiffness (> 0)")

    def validate(self) -> None:
        bad = sorted((set(self.fixed) | set(self.springs)) - set(COMPONENTS))
        if bad:
            raise SchemaError(f"frame_support at {self.node!r}: unknown component(s) {', '.join(bad)} (known: {' '.join(COMPONENTS)})")
        both = sorted(set(self.fixed) & set(self.springs))
        if both:
            raise SchemaError(f"frame_support at {self.node!r}: {', '.join(both)} both held and on a spring")
        if any(not k > 0 for k in self.springs.values()):
            raise SchemaError(f"frame_support at {self.node!r}: a spring stiffness must be positive")

    def apply_shell(self, ctx) -> None:
        if self.springs:
            raise DiscretizationError(f"frame_support at {self.node!r}: springs are not in the shell analyses")
        ctx.fix(f"frame node {self.node}", np.array([ctx.frame_node(self.node)]), [COMPONENTS.index(c) for c in self.fixed])

    def apply_frame(self, sup) -> None:
        sup.fix(self.node, self.fixed)
        for c, k in self.springs.items():
            sup.spring(self.node, c, k)


@feature("node_load", "load", "Frame node load", physics="frame")
class NodeLoad(Feature):
    """Concentrated force and moment at a frame node."""

    node: str = field(help="Frame node")
    force: Vec3 = field((0.0, 0.0, 0.0), unit="N", help="Force in global axes.")
    moment: Vec3 = field((0.0, 0.0, 0.0), unit="N mm", help="Moment in global axes.")

    def apply_shell(self, ctx) -> None:
        f = np.zeros((len(ctx.fixed) // 6, 3))
        i = ctx.frame_node(self.node)
        f[i] = self.force
        ctx.add_load(f.ravel())
        if any(self.moment):
            f[i] = self.moment
            ctx.add_load(f.ravel(), moment=True)

    def apply_frame(self, loads) -> None:
        loads.node(self.node, self.force, self.moment)


@feature("member_load", "load", "Member distributed load", physics="frame")
class MemberLoad(Feature):
    """Distributed load along a member, linear from q (start) to q_end (end; None = uniform); on an arc along its length."""

    member: str = field(help="Frame member")
    q: Vec3 = field(unit="N/mm", help="Load per length at the start of the member.")
    q_end: Vec3 | None = field(None, unit="N/mm", help="Load per length at the end of the member. Off = the same as at the start.")
    axes: str = field("global", choices=("global", "local"), help="local = member axes x, y, z")

    def apply_frame(self, loads) -> None:
        loads.member(self.member, self.q, self.q_end, self.axes)


@feature("member_temperature", "load", "Member temperature", physics="frame")
class MemberTemperature(Feature):
    """Uniform temperature change dT (axial alpha dT) and the differences across the section (linear over the depth):
    grad_z = T(+z edge) - T(-z edge) bends about y, grad_y likewise along y. alpha from the section material."""

    members: list[str] = field(default_factory=list, help="members (empty = all)")
    dT: float = field(0.0, unit="K", help="Change of the temperature of the whole section: the member gets longer or shorter.")
    grad_z: float = field(0.0, unit="K", help="Temperature of the edge at +z minus the one at -z: the member bends about y.")
    grad_y: float = field(0.0, unit="K", help="Temperature of the edge at +y minus the one at -y: the member bends about z.")

    def apply_frame(self, loads) -> None:
        loads.temperature(self.members, self.dT, self.grad_z, self.grad_y)


@feature("frame_acceleration", "load", "Frame acceleration (gravity)", physics="frame")
class FrameAcceleration(Feature):
    """Inertia load rho A a of all members; gravity = (0, 0, -9810) mm/s^2."""

    a: Vec3 = field((0.0, 0.0, -9810.0), unit="mm/s^2", help="acceleration field (the load acts in its direction)")

    def apply_frame(self, loads) -> None:
        loads.acceleration(self.a)
