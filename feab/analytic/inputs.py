"""Inputs that several calculators share: a cross-section and a load of a beam."""
from __future__ import annotations

from dataclasses import dataclass

from feab.analytic import beams, profiles, shapes
from feab.analytic.section import SectionError, SectionProps
from feab.model.schema import SchemaError, field

SUPPORTS = ("free", "pinned", "fixed", "guided")


@dataclass
class SectionInput:
    profile: str = field("", help="EN profile name, e.g. 'IPE 200', 'CHS 60.3x4', 'L 50x5'")
    shape: str = field("", help=f"or a parametric shape: {', '.join(shapes.SHAPES)}")
    dims: dict[str, float] = field(default_factory=dict, unit="mm", help="dimensions of the shape, e.g. {'h': 200, 'b': 100}")

    def validate(self):
        if bool(self.profile) == bool(self.shape):
            raise SchemaError("section: give exactly one of 'profile' or 'shape' (with 'dims')")

    def resolve(self) -> SectionProps:
        try:
            return profiles.get(self.profile) if self.profile else shapes.parametric(self.shape, **self.dims)
        except SectionError as e:
            raise SchemaError(f"section: {e}") from None


@dataclass
class BeamLoad:
    kind: str = field(choices=("force", "moment", "distributed"), help="positive down (force, q); moment = jump of M by +C")
    value: float = field(help="force [N], moment [N mm] or q at x [N/mm]")
    x: float = field(0.0, unit="mm", help="position, or the start of a distributed load")
    end: float | None = field(None, unit="mm", help="end of a distributed load (None = end of the beam)")
    value_end: float | None = field(None, unit="N/mm", help="q at the end (None = uniform)")

    def make(self):
        if self.kind == "force":
            return beams.Force(self.value, self.x)
        if self.kind == "moment":
            return beams.Moment(self.value, self.x)
        return beams.Distributed(self.value, self.x, self.end, self.value_end)
