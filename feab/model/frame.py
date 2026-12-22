"""Frame model of a project: nodes, sections, members (straight or circular arcs, beams or truss bars).

Member axes (EN 1993): x = member axis from `start` to `end`; z = "up" of the section (the web of an I profile); y = z x x
(the strong axis of an I profile: bending by M_y, deflection along z). `up` = a vector whose part normal to the axis gives
z (default global Z, for a member within 18 deg of the vertical global X: |x_z| >= 0.95); an arc without `up` takes `arc_up`: "normal" (z = normal of the arc
plane) or "radial" (z towards the centre). `roll` turns the section about the axis [deg].

Supports and loads are features of the frame analyses (physics "frame", `feab_plugins/frame.py`). Data only.
"""
from __future__ import annotations

import dataclasses as dc

from feab.model.schema import SchemaError, Vec3, field

COMPONENTS = ("ux", "uy", "uz", "rx", "ry", "rz")
END_FORCES = ("N", "Vy", "Vz", "T", "My", "Mz")
SECTION_PROPS = ("A", "Iy", "Iz", "J", "Av_y", "Av_z", "Iw")


@dc.dataclass
class FrameNode:
    name: str
    xyz: Vec3 = field(unit="mm")


@dc.dataclass
class FrameSection:
    """A section and its material: an EN profile or a parametric shape; `override` replaces computed properties."""

    name: str
    material: str = field(help="Material name (project materials)")
    profile: str = field("", help="EN profile, e.g. 'IPE 200', 'CHS 60.3x4'")
    shape: str = field("", help="or a parametric shape (rect, circle, tube, rhs, i, channel, angle, tee, ...)")
    dims: dict[str, float] = field(default_factory=dict, unit="mm", help="dimensions of the shape")
    override: dict[str, float] = field(default_factory=dict, help=f"properties replacing the computed ones: {', '.join(SECTION_PROPS)}")

    def validate(self) -> None:
        if bool(self.profile) == bool(self.shape):
            raise SchemaError(f"section {self.name!r}: give exactly one of 'profile' or 'shape'")
        bad = sorted(set(self.override) - set(SECTION_PROPS))
        if bad:
            raise SchemaError(f"section {self.name!r}: unknown override(s) {', '.join(bad)} (known: {', '.join(SECTION_PROPS)})")


@dc.dataclass
class FrameMember:
    name: str
    start: str = field(help="Start node")
    end: str = field(help="End node")
    section: str = field(help="Section name")
    kind: str = field("beam", choices=("beam", "truss"), help="truss = axial force only (hinged ends, no torsion)")
    through: Vec3 | None = field(None, unit="mm", help="a point of a circular arc start - through - end (None = straight)")
    up: Vec3 | None = field(None, help="direction of the section axis z (None = global Z; a member within 18 deg of the vertical: "
                                      "global X, so the section turns when a member passes this limit)")
    arc_up: str = field("normal", choices=("normal", "radial"), help="z of an arc without 'up'")
    roll: float = field(0.0, unit="deg", help="rotation of the section about the member axis")
    release_start: list[str] = field(default_factory=list, help=f"released end forces at the start: {' '.join(END_FORCES)}")
    release_end: list[str] = field(default_factory=list, help="released end forces at the end")
    segments: int = field(0, min=0, help="elements of the member (0 = automatic)")

    def validate(self) -> None:
        bad = sorted(set(self.release_start + self.release_end) - set(END_FORCES))
        if bad:
            raise SchemaError(f"member {self.name!r}: unknown release(s) {', '.join(bad)} (known: {' '.join(END_FORCES)})")
        if self.kind == "truss" and self.through is not None:
            raise SchemaError(f"member {self.name!r}: a truss member cannot be curved")
        if self.start == self.end:
            raise SchemaError(f"member {self.name!r}: start and end are the same node")


@dc.dataclass
class Frame:
    nodes: list[FrameNode] = field(default_factory=list)
    sections: list[FrameSection] = field(default_factory=list)
    members: list[FrameMember] = field(default_factory=list)
    shear: bool = field(True, help="Timoshenko shear deformation (False = Euler-Bernoulli)")
    arc_angle: float = field(2.0, unit="deg", min=0.01, max=45.0, help="largest angle of one arc element")

    def validate(self) -> None:
        for what, items in (("frame node", self.nodes), ("frame section", self.sections), ("frame member", self.members)):
            names = [i.name for i in items]
            dup = {n for n in names if names.count(n) > 1}
            if dup:
                raise SchemaError(f"{what} name(s) used twice: {', '.join(sorted(dup))}")
        nodes, secs = {n.name for n in self.nodes}, {s.name for s in self.sections}
        for m in self.members:
            for ref, known, what in ((m.start, nodes, "node"), (m.end, nodes, "node"), (m.section, secs, "section")):
                if ref not in known:
                    raise SchemaError(f"member {m.name!r}: unknown {what} {ref!r}")
