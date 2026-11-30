"""Comparison of FEAB results with Nastran results (an OP2 of NX / Simcenter Nastran, MSC Nastran or MYSTRAN).

Two cases:
- the same mesh (the OP2 of a BDF that FEAB exported, or a model with the same grids): the FEAB nodes are found in the
  OP2 by GRID id (checked by the coordinates) or by the coordinates alone (`op2.node_map`), so the fields are compared
  node by node: displacements, the reaction of every FEAB support (SPC forces on its DOFs), the corner stresses, the
  mode shapes (MAC matrix, pairing by the largest MAC);
- another mesh (the own NX model of the thesis): only global quantities - the reaction resultant, the largest
  displacement, the frequencies in order - and the report says so.

Stresses are NOT in the verdict: Nastran writes CTETRA stresses per element at the centroid and the corner grids
(averaged per grid by the reader), FEAB averages its nodal stresses (Gauss points extrapolated to the corners, the ccx
rule) - two different recoveries of the same field, so the difference shows the recovery, not an error.
Rigid-body modes of a free body (f below RIGID_REL x the first elastic FEAB frequency) are left out on both sides.
"""
from __future__ import annotations

import json

import numpy as np

from feab.backends import cluster_mac, elastic_modes, reaction_scale
from feab.backends.nastran.op2 import Op2Data, Op2Error, node_map
from feab.discrete import DiscreteModel
from feab.post import support_reactions

# OP2 is float32 (7 digits); NX may integrate the mass of the CTETRA with another rule than FEAB (14 points)
TOLERANCES = {"U": 1e-4, "reactions": 1e-4, "frequency": 1e-3, "mac": 0.99}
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


def compare_static(own, op: Op2Data, dm: DiscreteModel, tol: dict | None = None) -> dict:
    """Own StaticResults against the SOL 101 subcases of the OP2 (subcase k <-> FEAB case k, in increasing order)."""
    tol = {**TOLERANCES, **(tol or {})}
    if op.U is None:
        raise Op2Error("the OP2 holds no static displacements (SOL 101)")
    nc = len(own.case_names)
    if len(op.subcases) != nc:
        raise Op2Error(f"the OP2 holds {len(op.subcases)} subcase(s), the FEAB analysis {nc} load case(s)")
    idx, how = node_map(op, dm.nodes)
    corners = np.unique(dm.tets[:, :4])
    cases = {}
    for k, name in enumerate(own.case_names):
        Ro = np.array([own.reactions[name][lab] for lab in dm.support_dofs]).reshape(-1, 3)
        R_tot_own = Ro.sum(axis=0) if len(Ro) else np.zeros(3)
        R_tot_nas = op.spc[:, :, k].sum(axis=0)
        rscale = reaction_scale(Ro, dm.F[:, k], float(np.abs(op.spc[:, :, k]).sum()))
        u_own = np.linalg.norm(own.U[:, :, k], axis=1)
        u_nas = np.linalg.norm(np.nan_to_num(op.U[:, :, k]), axis=1)
        c = {"subcase": int(op.subcases[k]), "label": op.labels[k] if k < len(op.labels) else "",
             "max_U_mm": {"feab": float(u_own.max()), "nastran": float(u_nas.max()),
                          "rel": float(abs(u_nas.max() - u_own.max()) / max(u_own.max(), 1e-300))},
             "reaction_resultant_N": {"feab": [float(x) for x in R_tot_own], "nastran": [float(x) for x in R_tot_nas],
                                      "rel": float(np.abs(R_tot_nas - R_tot_own).max() / rscale)},
             "reaction_scale_N": rscale}
        if idx is not None:
            Un = op.U[idx, :, k]
            c["U"] = _rel(Un, own.U[:, :, k])
            Rs = support_reactions(dm, op.spc[idx, :, k].reshape(-1))
            Rn_sup = np.array(list(Rs.values())).reshape(-1, 3)
            c["reactions"] = float(np.abs(Rn_sup - Ro).max() / rscale) if len(Ro) else 0.0
            c["reactions_nastran_N"] = Rs
            if op.stress_corner is not None:
                Sn = op.stress_corner[idx[corners], :, k]
                So = own.S[corners, :, k]
                from feab.kernel.recovery import von_mises
                vm_n = von_mises(Sn[:, :, None])[:, 0]
                c["stress_informative"] = {"tensor": _rel(Sn, So), "von_mises": _rel(vm_n, own.vm[corners, k]),
                                           "max_von_mises_MPa": {"feab": float(own.vm[corners, k].max()),
                                                                 "nastran": float(np.nanmax(vm_n))}}
        else:
            c["reaction_resultant"] = c["reaction_resultant_N"]["rel"]
        cases[name] = c
    if idx is not None:
        worst = {q: max(c[q] for c in cases.values()) for q in ("U", "reactions")}
        agrees = all(worst[q] <= tol[q] for q in worst)
    else:
        worst = {"max_U": max(c["max_U_mm"]["rel"] for c in cases.values()),
                 "reaction_resultant": max(c["reaction_resultant"] for c in cases.values())}
        agrees = worst["reaction_resultant"] <= tol["reactions"]
    out = {"cases": cases, "node_match": how, "worst": worst, "agrees": bool(agrees),
           "tolerances": {q: tol[q] for q in ("U", "reactions")}, "stress_note": STRESS_NOTE}
    if idx is None:
        out["limits"] = ("the meshes differ: only the reaction resultant (in the verdict) and the largest displacement "
                         "(informative) are compared")
    return out


def _mac(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    num = (A.T @ B) ** 2
    den = np.outer((A * A).sum(axis=0), (B * B).sum(axis=0))
    return np.where(den > 0, num / np.where(den > 0, den, 1.0), 0.0)


def compare_modal(own, op: Op2Data, nodes: np.ndarray, tol: dict | None = None) -> dict:
    """Own ModalResults against the SOL 103 modes of the OP2: elastic modes only; with the same mesh the MAC matrix
    (unweighted, translations of all nodes) pairs every FEAB mode with a Nastran mode (largest total MAC), a cluster of
    near-equal frequencies is compared as a subspace; with another mesh the frequencies are paired in order."""
    tol = {**TOLERANCES, **(tol or {})}
    if op.frequencies is None:
        raise Op2Error("the OP2 holds no eigenvectors (SOL 103)")
    rigid = np.asarray(own.rigid, bool)
    el, f_own, ne = elastic_modes(own, op.frequencies, RIGID_REL)
    f_nas = op.frequencies[ne]
    idx, how = node_map(op, nodes)
    modes, mac_matrix = [], None
    if idx is not None and len(el) and len(ne):
        n = len(nodes)
        A = own.shapes.reshape(3 * n, -1)[:, el]
        B = op.shapes[idx].reshape(3 * n, -1)[:, ne]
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
    agrees = bool(modes) and worst_f <= tol["frequency"] and (min_mac is None or min_mac >= tol["mac"])
    out = {"modes": modes, "compared": len(modes), "node_match": how,
           "rigid_modes_feab": int(rigid.sum()), "rigid_modes_nastran": int(len(op.frequencies) - len(ne)),
           "worst": {"frequency": worst_f, "mac": min_mac},
           "tolerances": {"frequency": tol["frequency"], "mac": tol["mac"]}, "agrees": agrees}
    if mac_matrix is not None:
        out["mac_matrix"] = mac_matrix
        out["mac_note"] = "rows = FEAB elastic modes, columns = Nastran elastic modes (at most 30 x 30), unweighted MAC"
    else:
        out["limits"] = "the meshes differ: frequencies paired in order, no MAC"
    return out


def compare(dm: DiscreteModel, own, kind: str, op: Op2Data, tol: dict | None = None) -> dict:
    """Dispatch by the FEAB analysis type ('static' | 'modal'); the report is plain JSON."""
    if kind == "static":
        out = compare_static(own, op, dm, tol)
    elif kind == "modal":
        out = compare_modal(own, op, dm.nodes, tol)
    else:
        raise Op2Error(f"no Nastran comparison for analysis type {kind!r} (static, modal)")
    out = {"backend": "nastran", "type": kind, "op2": op.path, "op2_info": op.info, **out}
    json.dumps(out)
    return out
