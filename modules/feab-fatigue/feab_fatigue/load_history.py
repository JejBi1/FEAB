"""Load history of the stress-life fatigue analysis: one channel = the factor of one load case of the linked static
analysis over the time of the load block.

The stress at a node is the superposition sum_i f_i(t) S_i of the static stresses S_i (linear elasticity); several
channels on the same case add. A block is the whole history of one fatigue case; the analysis setting `blocks` says how
often it repeats.
"""
from __future__ import annotations

from feab.discrete import Context
from feab.model.schema import Feature, SchemaError, dump, feature, field

SHAPES = ("table", "sine")
SINE_SAMPLES = 24               # points per cycle of a sine channel (plus its exact peaks)
MAX_SINE_POINTS = 2_000_000     # points of one sine channel


@feature("load_history", "load", "Load history (fatigue channel)")
class LoadHistory(Feature):
    """table: the factor of the case is linear between the (time, factor) points (the end values hold outside).
    sine: `mean` + `amplitude` sin(2 pi n t / `duration` + phase), n = the cycles in a block."""

    load_case: str = field(help="Load case of the linked static analysis")
    shape: str = field("table", choices=SHAPES, help="table: points in time. sine: a sine wave.")
    points: list[tuple[float, float]] = field(default_factory=list, unit="s, -", help="table: (time, factor) points")
    amplitude: float = field(0.0, help="sine: amplitude of the factor")
    mean: float = field(0.0, help="sine: mean value of the factor")
    cycles: float = field(1.0, min=0.0, help="sine: cycles in one block")
    phase_deg: float = field(0.0, unit="deg", help="sine: phase")
    duration: float = field(1.0, unit="s", min=0.0, help="sine: length of the block")
    scale: float = field(1.0, help="Multiplies the whole channel")

    def validate(self) -> None:
        if not self.load_case:
            raise SchemaError("load_history: the load case of the static analysis is required")
        if self.shape == "table":
            if not self.points:
                raise SchemaError("load_history: a table needs at least one (time, factor) point")
            ts = [p[0] for p in self.points]
            if any(b <= a for a, b in zip(ts, ts[1:])):
                raise SchemaError("load_history: the times of the table must increase")
        else:
            if self.points:
                raise SchemaError("load_history: points belong to the shape 'table'")
            if not (self.duration > 0 and self.cycles > 0):
                raise SchemaError("load_history: a sine needs a positive duration and number of cycles")
            if self.cycles * SINE_SAMPLES > MAX_SINE_POINTS:
                raise SchemaError(f"load_history: more than {MAX_SINE_POINTS // SINE_SAMPLES} sine cycles in one block; use fewer cycles and the "
                                  "setting blocks for the repetition")

    def discretize(self, ctx: Context) -> None:
        data = dump(self)
        data.pop("kind", None)
        ctx.add_excitation("history", data)
