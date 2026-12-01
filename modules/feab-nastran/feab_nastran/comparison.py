"""Comparison of FEAB results with Nastran results (an OP2 of NX / Simcenter Nastran, MSC Nastran or MYSTRAN).

Two cases:
- the same mesh (the OP2 of a BDF that FEAB exported, or a model with the same grids): the FEAB nodes are found in the
  OP2 by GRID id (checked by the coordinates) or by the coordinates alone (`op2.node_map`), so the fields are compared
  node by node: displacements, the reaction of every FEAB support (SPC forces on its DOFs), the corner stresses, the
  mode shapes (MAC matrix, pairing by the largest MAC);
- another mesh (the own NX model of the thesis): the FEAB fields are interpolated to the Nastran grids that lie in the
  FEAB mesh (tet10 shape functions, `feab.mesh.transfer.Locator`; a grid farther than MAPPED_FAR x the element size
  outside is left out): the displacements at those grids (tolerance `U_mapped`), the mode shapes paired by the MAC at
  those grids (tolerances `frequency_mapped`, `mac_mapped`: two meshes discretize differently), and the reaction
  resultant; without the grid geometry in the OP2 only the global quantities.

Stresses are NOT in the verdict: Nastran writes CTETRA stresses per element at the centroid and the corner grids
(averaged per grid by the reader), FEAB averages its nodal stresses (Gauss points extrapolated to the corners, the ccx
rule) - two different recoveries of the same field, so the difference shows the recovery, not an error.
Rigid-body modes of a free body (f below RIGID_REL x the first elastic FEAB frequency) are left out on both sides.
"""
from __future__ import annotations

import json

import numpy as np

from feab.backends import cluster_mac, elastic_modes, reaction_scale
from feab_nastran.op2 import Op2Data, Op2Error, node_map
from feab.discrete import DiscreteModel
from feab.post import support_reactions

# OP2 is float32 (7 digits); NX may integrate the mass of the CTETRA with another rule than FEAB (14 points)
TOLERANCES = {"U": 1e-4, "reactions": 1e-4, "frequency": 1e-3, "mac": 0.99,
              "U_mapped": 0.05, "frequency_mapped": 0.05, "mac_mapped": 0.9}       # another mesh: discretization
MAPPED_FAR = 0.05                  # a Nastran grid farther than this x the FEAB element size outside the mesh is left out
RIGID_REL = 1e-2
CLUSTER_REL = 1e-4                 # frequencies within this relative distance are one cluster (compared as a subspace)
STRESS_NOTE = ("stresses are informative only: Nastran CTETRA corner stresses per element (averaged per grid here) "
               "against the FEAB nodal stresses (Gauss points extrapolated to the corners and averaged); compared at the "
               "corner nodes only")


def _rel(a: np.ndarray, b: np.ndarray) -> float:
    """max |a - b| / max |b| (NaN in a are left out)."""
    ok = np.isfinite(a)
    if not ok.any():
        return float("nan")
    scale = float(np.abs(b[ok]).max())
    d = float(np.abs(a[ok] - b[ok]).max())
    return d / scale if scale > 0 else d


def mapped_grids(dm: DiscreteModel, op: Op2Data):
    """(positions in the OP2 arrays of the grids inside the FEAB mesh, interpolation FEAB nodes -> those grids) or None
    (no grid geometry in the OP2, no solid mesh, no grid inside)."""
    from feab.mesh.transfer import Locator
    if op.xyz is None or not len(dm.tets):
        return None
    ok = np.nonzero(np.isfinite(op.xyz).all(axis=1))[0]
    loc = Locator(dm.nodes, dm.tets)
    tr = loc.locate(op.xyz[ok], far=None)
    keep = tr.distance <= MAPPED_FAR * loc.size(tr.elem)
    if not keep.any():
        return None
    return ok[keep], (lambda v: tr.apply(v)[keep])


def compare_static(own, op: Op2Data, dm: DiscreteModel, tol: dict | None = None) -> dict:
    """Own StaticResults against the SOL 101 subcases of the OP2 (subcase k <-> FEAB case k of the deck, in increasing
    order; result cases that are not load cases of the deck, the bolt preload case and combinations, are not compared)."""
    tol = {**TOLERANCES, **(tol or {})}
    if op.U is None:
        raise Op2Error("the OP2 holds no static displacements (SOL 101)")
    names = list(dm.case_names)
    nc = len(names)
    if len(op.subcases) != nc:
        raise Op2Error(f"the OP2 holds {len(op.subcases)} subcase(s), the FEAB analysis {nc} load case(s)")
    missing = [nm for nm in names if nm not in list(own.case_names)]
    if missing:
        raise Op2Error(f"the FEAB results have no case {missing[0]!r} of the deck (another analysis or mesh?)")
    idx, how = node_map(op, dm.nodes)
    mapped = mapped_grids(dm, op) if idx is None else None
    corners = np.unique(dm.tets[:, :4])
    cases = {}
    for k, name in enumerate(names):
        ko = list(own.case_names).index(name)
        Ro = np.array([own.reactions[name][lab] for lab in dm.support_dofs]).reshape(-1, 3)
        R_tot_own = Ro.sum(axis=0) if len(Ro) else np.zeros(3)
        R_tot_nas = op.spc[:, :, k].sum(axis=0)
        rscale = reaction_scale(Ro, dm.F[:, k], float(np.abs(op.spc[:, :, k]).sum()))
        u_own = np.linalg.norm(own.U[:, :, ko], axis=1)
        u_nas = np.linalg.norm(np.nan_to_num(op.U[:, :, k]), axis=1)
        c = {"subcase": int(op.subcases[k]), "label": op.labels[k] if k < len(op.labels) else "",
             "max_U_mm": {"feab": float(u_own.max()), "nastran": float(u_nas.max()),
                          "rel": float(abs(u_nas.max() - u_own.max()) / max(u_own.max(), 1e-300))},
             "reaction_resultant_N": {"feab": [float(x) for x in R_tot_own], "nastran": [float(x) for x in R_tot_nas],
                                      "rel": float(np.abs(R_tot_nas - R_tot_own).max() / rscale)},
             "reaction_scale_N": rscale}
        if idx is not None:
            Un = op.U[idx, :, k]
            c["U"] = _rel(Un, own.U[:, :, ko])
            Rs = support_reactions(dm, op.spc[idx, :, k].reshape(-1))
            Rn_sup = np.array(list(Rs.values())).reshape(-1, 3)
            c["reactions"] = float(np.abs(Rn_sup - Ro).max() / rscale) if len(Ro) else 0.0
            c["reactions_nastran_N"] = Rs
            if op.stress_corner is not None:
                Sn = op.stress_corner[idx[corners], :, k]
                So = own.S[corners, :, ko]
                from feab.kernel.recovery import von_mises
                vm_n = von_mises(Sn[:, :, None])[:, 0]
                c["stress_informative"] = {"tensor": _rel(Sn, So), "von_mises": _rel(vm_n, own.vm[corners, ko]),
                                           "max_von_mises_MPa": {"feab": float(own.vm[corners, ko].max()),
                                                                 "nastran": float(np.nanmax(vm_n))}}
        else:
            c["reaction_resultant"] = c["reaction_resultant_N"]["rel"]
            if mapped is not None:
                grids, interp = mapped
                c["U_mapped"] = _rel(op.U[grids, :, k], interp(own.U[:, :, ko]))
        cases[name] = c
    if idx is not None:
        worst = {q: max(c[q] for c in cases.values()) for q in ("U", "reactions")}
        agrees = all(worst[q] <= tol[q] for q in worst)
    else:
        worst = {"max_U": max(c["max_U_mm"]["rel"] for c in cases.values()),
                 "reaction_resultant": max(c["reaction_resultant"] for c in cases.values())}
        agrees = worst["reaction_resultant"] <= tol["reactions"]
        if mapped is not None:
            worst["U_mapped"] = max(c["U_mapped"] for c in cases.values())
            agrees = agrees and worst["U_mapped"] <= tol["U_mapped"]
    out = {"cases": cases, "node_match": how, "worst": worst, "agrees": bool(agrees),
           "not_compared": [n for n in own.case_names if n not in names],
           "tolerances": {q: tol[q] for q in ("U", "reactions", "U_mapped")}, "stress_note": STRESS_NOTE}
    if idx is None and mapped is None:
        out["limits"] = ("the meshes differ: only the reaction resultant (in the verdict) and the largest displacement "
                         "(informative) are compared")
    elif idx is None:
        out["mapped_grids"] = int(len(mapped[0]))
        out["limits"] = ("the meshes differ: the FEAB displacements interpolated to the Nastran grids inside the FEAB mesh "
                         f"({len(mapped[0])} grids) and the reaction resultant are compared")
    return out


def _mac(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    num = (A.T @ B) ** 2
    den = np.outer((A * A).sum(axis=0), (B * B).sum(axis=0))
    return np.where(den > 0, num / np.where(den > 0, den, 1.0), 0.0)


def compare_modal(own, op: Op2Data, dm: DiscreteModel, tol: dict | None = None) -> dict:
    """Own ModalResults against the SOL 103 modes of the OP2: elastic modes only; the MAC matrix (unweighted,
    translations: of all nodes with the same mesh, of the Nastran grids inside the FEAB mesh with another mesh) pairs
    every FEAB mode with a Nastran mode (largest total MAC), a cluster of near-equal frequencies is compared as a
    subspace; without the grid geometry of another mesh the frequencies are paired in order."""
    tol = {**TOLERANCES, **(tol or {})}
    if op.frequencies is None:
        raise Op2Error("the OP2 holds no eigenvectors (SOL 103)")
    rigid = np.asarray(own.rigid, bool)
    el, f_own, ne = elastic_modes(own, op.frequencies, RIGID_REL)
    f_nas = op.frequencies[ne]
    idx, how = node_map(op, dm.nodes)
    mapped = mapped_grids(dm, op) if idx is None else None
    modes, mac_matrix = [], None
    if (idx is not None or mapped is not None) and len(el) and len(ne):
        if idx is not None:
            A = own.shapes.reshape(3 * len(dm.nodes), -1)[:, el]
            B = op.shapes[idx].reshape(3 * len(dm.nodes), -1)[:, ne]
        else:
            grids, interp = mapped
            A = interp(own.shapes[:, :, el]).reshape(3 * len(grids), -1)
            B = op.shapes[grids].reshape(3 * len(grids), -1)[:, ne]
        M = _mac(A, B)
        from scipy.optimize import linear_sum_assignment
        rows, cols = linear_sum_assignment(-M)
        pair = dict(zip(rows.tolist(), cols.tolist()))
        for i in range(len(el)):
            j = pair.get(i)
            if j is None:
                continue
            mac, ncl = cluster_mac(float(M[i, j]), A[:, i], B, f_nas, j, CLUSTER_REL)
            modes.append({"mode": int(el[i]) + 1, "nastran_mode": int(ne[j]) + 1, "feab_Hz": float(f_own[i]),
                          "nastran_Hz": float(f_nas[j]), "frequency_rel": float(abs(f_nas[j] - f_own[i]) / f_own[i]),
                          "mac": mac, "cluster": int(ncl)})
        mac_matrix = [[round(float(x), 6) for x in row] for row in M[:30, :30]]
    else:
        for i in range(min(len(el), len(ne))):
            modes.append({"mode": int(el[i]) + 1, "nastran_mode": int(ne[i]) + 1, "feab_Hz": float(f_own[i]),
                          "nastran_Hz": float(f_nas[i]), "frequency_rel": float(abs(f_nas[i] - f_own[i]) / f_own[i])})
    worst_f = max((m["frequency_rel"] for m in modes), default=0.0)
    min_mac = min((m["mac"] for m in modes if "mac" in m), default=None)
    tf, tm = (tol["frequency"], tol["mac"]) if mapped is None else (tol["frequency_mapped"], tol["mac_mapped"])
    agrees = bool(modes) and worst_f <= tf and (min_mac is None or min_mac >= tm)
    out = {"modes": modes, "compared": len(modes), "node_match": how,
           "rigid_modes_feab": int(rigid.sum()), "rigid_modes_nastran": int(len(op.frequencies) - len(ne)),
           "worst": {"frequency": worst_f, "mac": min_mac},
           "tolerances": {"frequency": tf, "mac": tm}, "agrees": agrees}
    if mac_matrix is not None:
        out["mac_matrix"] = mac_matrix
        out["mac_note"] = "rows = FEAB elastic modes, columns = Nastran elastic modes (at most 30 x 30), unweighted MAC"
        if mapped is not None:
            out["mapped_grids"] = int(len(mapped[0]))
            out["mac_note"] += (f"; another mesh: the FEAB shapes interpolated to the {len(mapped[0])} Nastran grids "
                                "inside the FEAB mesh")
    else:
        out["limits"] = "the meshes differ: frequencies paired in order, no MAC"
    return out


def compare(dm: DiscreteModel, own, kind: str, op: Op2Data, tol: dict | None = None) -> dict:
    """Dispatch by the FEAB analysis type ('static' | 'modal'); the report is plain JSON."""
    if kind == "static":
        out = compare_static(own, op, dm, tol)
    elif kind == "modal":
        out = compare_modal(own, op, dm, tol)
    else:
        raise Op2Error(f"no Nastran comparison for analysis type {kind!r} (static, modal)")
    out = {"backend": "nastran", "type": kind, "op2": op.path, "op2_info": op.info, **out}
    json.dumps(out)
    return out
