"""Probes of the response and time-integration analyses: the response at a chosen point or the mean over a selection.

A probe lives in the list `probes` of an analysis (command `add_probe`); the analysis records its curves (harmonic:
complex response per frequency, random vibration: response PSD, response spectrum: peak values, transient and
explicit dynamics: the history at every time step). See `feab.post.probes`.
"""
from __future__ import annotations

import numpy as np

from feab.discrete import Context, DiscretizationError
from feab.model.schema import Feature, SchemaError, Vec3, feature, field

DEFAULT_QUANTITIES = ("displacement", "acceleration", "von_mises")
QUANTITIES = ("displacement", "acceleration", "von_mises", "stress")
LOCATIONS = ("interpolate", "node")


@feature("probe", "tool", "Probe")
class Probe(Feature):
    """Response at a point (interpolated with the tet10 shape functions, or the nearest node) or the mean over the
    nodes of a selection: displacement, absolute acceleration [g], von Mises stress, stress components."""

    name: str = field(help="Name of the probe (unique in the analysis)")
    point: Vec3 | None = field(None, unit="mm", help="Point of the probe (or give a selection)")
    selection: str = field("", help="Selection of faces: the mean over its nodes (or give a point)")
    quantities: list[str] = field(default_factory=lambda: list(DEFAULT_QUANTITIES), choices=QUANTITIES, unique=True,
                                  help="What is read at the probe; stress = the six stress components.")
    location: str = field("interpolate", choices=LOCATIONS, help="interpolate: with the shape functions of the element. "
                                                                   "node: the value of the nearest one")
    tolerance: float = field(0.0, unit="mm", min=0.0, help="How far outside the mesh a point may lie (0 = 5 % of the element size)")

    def validate(self) -> None:
        if not self.name.strip():
            raise SchemaError("probe: a name is required")
        if (self.point is None) == (not self.selection):
            raise SchemaError(f"probe {self.name!r}: give either a point or a selection")
        if not self.quantities:
            raise SchemaError(f"probe {self.name!r}: at least one quantity is required")
        bad = [q for q in self.quantities if q not in QUANTITIES]
        if bad:
            raise SchemaError(f"probe {self.name!r}: unknown quantity {', '.join(bad)} (known: {', '.join(QUANTITIES)})")

    def discretize(self, ctx: Context) -> None:
        from feab.post.probes import ProbeError, locate
        quantities = list(dict.fromkeys(self.quantities))
        if self.point is not None:
            try:
                nodes, w, meta = locate(ctx.mesh.nodes, ctx.mesh.tets, self.point, self.location, self.tolerance, self.name,
                                        shells=getattr(ctx, "shell_tris", None))
            except ProbeError as e:
                raise DiscretizationError(str(e)) from None
        else:
            nodes = ctx.nodes_of(self.selection)
            w = np.full(len(nodes), 1.0 / len(nodes))
            meta = {"name": self.name, "method": "mean", "selection": self.selection}
        meta.update(quantities=quantities, nodes=int(len(nodes)))
        ctx.add_probe(self.name, nodes, w, meta)

    apply_shell = discretize
