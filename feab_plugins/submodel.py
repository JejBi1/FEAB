"""Submodel boundary: the displacements of a global static analysis prescribed on the cut faces of a submodel.

The submodel is an analysis on another named mesh: a finer mesh of the same parts, a mesh of some parts only
(`MeshSettings.parts`) or of its own geometry (`MeshSettings.geometry`, a detail with a fillet the global model does not
have). The session moves the global result onto the nodes of the submodel mesh with the tet10 shape functions of the global
mesh (`feab.mesh.transfer`, as for a temperature field), and the cut faces get those displacements. One submodel analysis
follows one case of the global analysis (prescribed values are one set for all load cases); the loads inside the submodel
(pressure on its faces, gravity, temperature) are given in its own load case as in the global model.

The principle of St. Venant: the cut must lie far enough from the detail that the stiffer or softer detail does not change
the displacements there; compare the reaction of the cut with the section force of the global model (`section_force`).
"""
from __future__ import annotations

from feab.discrete import Context, DiscretizationError
from feab.model.schema import Feature, feature, field


@feature("submodel_boundary", "support", "Submodel boundary (displacements of a global analysis)")
class SubmodelBoundary(Feature):
    """The displacements of a case of a global static analysis on the cut faces of this (sub)model, interpolated in the
    global mesh."""

    selection: str = field(help="Selection of the cut faces of the submodel")
    source: str = field(help="Global static analysis")
    case: str = field("", help="Its load case or combination (empty = the only one)")

    def sources(self) -> list[str]:
        return [self.source]

    def discretize(self, ctx: Context) -> None:
        res = ctx.input(self.source)
        U = getattr(res, "U", None)
        if U is None or U.ndim != 3:
            raise DiscretizationError(f"submodel_boundary: {self.source!r} is not a static result")
        try:
            k = res.case(self.case)
        except (KeyError, ValueError) as e:
            raise DiscretizationError(f"submodel_boundary from {self.source!r}: {e}") from None
        u = ctx.on_mesh(U[:, :, k])
        if len(u) != len(ctx.mesh.nodes):
            raise DiscretizationError(f"submodel_boundary: the results of {self.source!r} do not match the nodes of this mesh")
        nodes = ctx.nodes_of(self.selection)
        ctx.fix(self.selection, nodes, (0, 1, 2), [u[nodes, 0], u[nodes, 1], u[nodes, 2]])
