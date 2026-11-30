"""Results of a source analysis on the nodes of another mesh (`feab.mesh.transfer`), for the links that allow it.

- a heat result (temperature_field): T of every output frame and case, and the nodal flux q, interpolated;
- a static result (base_state of a prestressed modal or a buckling analysis): the displacements U and the temperature
  change dT interpolated; the target analysis computes the strains and stresses again on its own elements (K_G at its
  Gauss points). S and vm are interpolated nodal averages for information only. A static result with bolts or with the
  copied nodes of an opened contact (more result rows than mesh nodes) is refused: its state belongs to one discrete
  model.
The copy carries `info["mesh_transfer"]` (source and target mesh, nodes outside the source mesh, largest distance).
"""
from __future__ import annotations

import copy

from feab.mesh.transfer import Transfer, TransferError
from feab.post import StaticResults, ThermalResults


def transfer_results(res, tr: Transfer, report: dict):
    """A copy of `res` on the target points of `tr`; TransferError for a result that cannot be moved."""
    info = {**copy.deepcopy(res.info), "mesh_transfer": report}
    if isinstance(res, ThermalResults):
        if res.T.shape[0] != tr.n_source:
            raise TransferError("the heat result has more nodes than its mesh")
        return ThermalResults(list(res.case_names), res.times.copy(), tr.apply(res.T), tr.apply(res.q), copy.deepcopy(res.heat),
                              copy.deepcopy(res.balance), info)
    if isinstance(res, StaticResults):
        if res.U.shape[0] != tr.n_source:
            raise TransferError("the static result has copied nodes of an opened contact or weld root (more rows than mesh "
                                "nodes): its state belongs to one discrete model and is not moved to another mesh")
        if (res.info.get("bolts") or {}).get("forces") or (res.info.get("constraints") or {}).get("beams"):
            raise TransferError("the static result has FE bolts: the bolt forces belong to its discrete model; use the same mesh")
        return StaticResults(list(res.case_names), tr.apply(res.U), tr.apply(res.S), tr.apply(res.vm), copy.deepcopy(res.reactions),
                             copy.deepcopy(res.equilibrium), info, None if res.dT is None else tr.apply(res.dT))
    raise TransferError(f"a {type(res).__name__} is not moved between meshes")
