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
TOLERANCES = {"U": 1e-4, "reactions": 1e-4, "frequency": 1e-3, "mac": 0.99, "mass": 1e-5, "sections": 1e-4,
              "harmonic": 0.02, "harmonic_direct": 1e-4, "random": 0.02, "random_mapped": 0.05,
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


def to_basic(dm: DiscreteModel, op: Op2Data, idx: np.ndarray, A: np.ndarray) -> np.ndarray:
    """Nastran values A (n, 3, ...) at the FEAB nodes (OP2 positions `idx`) from the CD axes of their grids to the basic
    axes: a shell node with local axes has GRID CD = a CORD2R of its axes (`feab_nastran.shell`); a grid of the OP2 with
    CD 0 is left as it is (another deck), an unknown CD (no geometry in the OP2) is taken as the FEAB export's."""
    T = dm.arrays.get("shell_frames")
    if T is None:
        return A
    local = ~np.isclose(T, np.eye(3), atol=1e-12).all(axis=(1, 2))
    if op.cd is not None:
        local &= op.cd[idx] != 0
    out = np.array(A, float, copy=True)
    out[local] = np.einsum("nij,nj...->ni...", T[local], A[local])
    return out


def shell_reactions(dm: DiscreteModel, F: np.ndarray, M: np.ndarray) -> dict:
    """{support: [Fx Fy Fz Mx My Mz]} of the nodal SPC forces F and moments M (n, 3) in basic axes, moments about the
    origin; a node held by two supports counts for the first (as the FEAB shell reactions)."""
    seen = np.zeros(len(dm.nodes), bool)
    out = {}
    for lab, dofs in dm.support_dofs.items():
        nodes = np.unique(np.asarray(dofs, np.int64) // 6)
        nodes = nodes[~seen[nodes]]
        seen[nodes] = True
        f = F[nodes].sum(axis=0)
        m = (np.cross(dm.nodes[nodes], F[nodes]) + M[nodes]).sum(axis=0)
        out[lab] = [float(x) for x in (*f, *m)]
    return out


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
    shell = dm.ncomp == 6
    n = len(dm.nodes)
    U_n = S_n = M_n = None
    if idx is not None:
        U_n, S_n = to_basic(dm, op, idx, op.U[idx]), to_basic(dm, op, idx, op.spc[idx])
        M_n = to_basic(dm, op, idx, op.spc_moment[idx]) if op.spc_moment is not None else np.zeros_like(S_n)
    cases = {}
    for k, name in enumerate(names):
        ko = list(own.case_names).index(name)
        Ro6 = np.array([own.reactions[name][lab] for lab in dm.support_dofs], float).reshape(-1, dm.ncomp)
        Ro = Ro6[:, :3]                                       # forces (a shell reaction also has the moments)
        R_tot_own = Ro.sum(axis=0) if len(Ro) else np.zeros(3)
        R_tot_nas = (S_n if S_n is not None else op.spc)[:, :, k].sum(axis=0)
        rscale = reaction_scale(Ro, dm.F[:, k].reshape(n, dm.ncomp)[:, :3], float(np.abs(op.spc[:, :, k]).sum()))
        u_own = np.linalg.norm(own.U[:, :, ko], axis=1)
        u_nas = np.linalg.norm(np.nan_to_num(op.U[:, :, k]), axis=1)
        c = {"subcase": int(op.subcases[k]), "label": op.labels[k] if k < len(op.labels) else "",
             "max_U_mm": {"feab": float(u_own.max()), "nastran": float(u_nas.max()),
                          "rel": float(abs(u_nas.max() - u_own.max()) / max(u_own.max(), 1e-300))},
             "reaction_resultant_N": {"feab": [float(x) for x in R_tot_own], "nastran": [float(x) for x in R_tot_nas],
                                      "rel": float(np.abs(R_tot_nas - R_tot_own).max() / rscale)},
             "reaction_scale_N": rscale}
        if idx is not None:
            c["U"] = _rel(U_n[:, :, k], own.U[:, :, ko])
            if shell:
                Rs = shell_reactions(dm, S_n[:, :, k], M_n[:, :, k])
                Rn6 = np.array(list(Rs.values())).reshape(-1, 6)
                size = float(np.linalg.norm(np.ptp(dm.nodes, axis=0))) or 1.0
                c["reaction_moments_informative"] = (float(np.abs(Rn6[:, 3:] - Ro6[:, 3:]).max() / (rscale * size))
                                                     if len(Ro) else 0.0)
                Rn_sup = Rn6[:, :3]
            else:
                Rs = support_reactions(dm, S_n[:, :, k].reshape(-1))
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
    if idx is None and mapped is None and agrees:
        agrees = None                                                      # the resultant follows from the loads of any model
    out = {"cases": cases, "node_match": how, "worst": worst, "agrees": agrees if agrees is None else bool(agrees),
           "not_compared": [n for n in own.case_names if n not in names],
           "tolerances": {q: tol[q] for q in ("U", "reactions", "U_mapped")}, "stress_note": STRESS_NOTE}
    if idx is None and mapped is None:
        out["limits"] = ("the meshes differ and the OP2 has no grid geometry: only the reaction resultant and the largest "
                         "displacement are compared. Equal resultants say that the loads are equal, not the models: no verdict "
                         "(agrees = null); different ones are a disagreement")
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
            B = to_basic(dm, op, idx, op.shapes[idx]).reshape(3 * len(dm.nodes), -1)[:, ne]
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


def compare_mass(dm: DiscreteModel, op: Op2Data, same_mesh: bool, tol: dict | None = None) -> dict | None:
    """The mass properties of the OP2 (PARAM GRDPNT 0: MO about the origin) against FEAB's rigid mass matrix R^T M R
    (`feab.analyses.model_check.mass_properties`, the same 6 x 6): mass, CG (distance / model size) and the inertia about
    the origin (largest difference / largest term). In the verdict for the same mesh (`agrees`); another mesh: informative.
    Shells: only the masses (the FEAB shell mass is the integral of rho t over the area)."""
    if op.mass_matrix is None:
        return None
    tol = {**TOLERANCES, **(tol or {})}
    MO = op.mass_matrix
    m_n = float(MO[0, 0])
    if dm.ncomp != 3:
        m_f = float(dm.info.get("mass_t", float("nan")))
        return {"mass_t": {"feab": m_f, "nastran": m_n}, "mass_rel": abs(m_n - m_f) / max(abs(m_f), 1e-300),
                "note": "shells: the masses only (informative)"}
    from feab.analyses.model_check import mass_properties
    mp, _ = mass_properties(dm)
    MR = np.asarray(mp["rigid_mass_matrix_origin"])
    m_f = float(MR[0, 0])
    cg_f = np.asarray(mp["cg_mm"])
    cg_n = np.array([MO[1, 5], MO[2, 3], MO[0, 4]]) / m_n if m_n > 0 else np.full(3, np.nan)
    size = float(np.linalg.norm(np.ptp(dm.nodes, axis=0))) or 1.0
    out = {"mass_t": {"feab": m_f, "nastran": m_n}, "mass_rel": abs(m_n - m_f) / max(abs(m_f), 1e-300),
           "cg_mm": {"feab": cg_f.tolist(), "nastran": cg_n.tolist()},
           "cg_rel": float(np.linalg.norm(cg_n - cg_f)) / size,
           "inertia_origin_rel": float(np.abs(MO[3:, 3:] - MR[3:, 3:]).max() / max(np.abs(MR[3:, 3:]).max(), 1e-300)),
           "tolerance": tol["mass"]}
    worst = max(out["mass_rel"], out["cg_rel"], out["inertia_origin_rel"])
    out["worst"] = worst
    out["agrees"] = bool(worst <= tol["mass"]) if same_mesh else None
    if not same_mesh:
        out["note"] = "another mesh: informative (the two meshes hold different volumes)"
    return out


def compare_sections(mesh, dm: DiscreteModel, own, op: Op2Data, sections: list[dict], tol: dict | None = None) -> dict:
    """Section forces (`feab.post.section`) of FEAB against Nastran's grid point forces (GPFORCE) of the same mesh: the
    internal forces of the elements of the positive side at the cut grids, summed (the OP2 of the deck that FEAB exported: element id
    = FEAB element + 1). `sections` = [{name, point, normal | None, parts (indices) | None}]. The difference of the force
    / the case scale (the largest of |T|, the total load, the reactions), of the moment / (scale x model size)."""
    from feab.post.section import cut, resultant, section_forces
    tol = {**TOLERANCES, **(tol or {})}
    if op.grid_forces is None:
        raise Op2Error("the OP2 holds no grid point forces: the deck needs GPFORCE(PLOT) = ALL (export_bdf grid_forces=true)")
    idx, how = node_map(op, dm.nodes)
    if idx is None:
        raise Op2Error("section forces are compared on the same mesh only (the OP2 of the deck that FEAB exported)")
    names = list(dm.case_names)
    kc = [list(own.case_names).index(nm) for nm in names]
    n = len(dm.nodes)
    node_of = np.full(len(op.grid_ids), -1, np.int64)
    node_of[idx] = np.arange(n)
    size = float(np.linalg.norm(np.ptp(dm.nodes, axis=0))) or 1.0
    out, worst = {}, 0.0
    for j, sd in enumerate(sections):
        name = str(sd.get("name") or f"section {j + 1}")
        point, normal, parts = sd["point"], sd.get("normal"), sd.get("parts")
        plus, at = cut(mesh, point, normal, parts)
        own_s = section_forces(mesh, dm, own, kc, point, normal, parts)["cases"]
        eids = np.nonzero(plus)[0] + 1
        on_cut = np.zeros(n, bool)
        on_cut[at] = True
        rows = {}
        for k, cname in enumerate(names):
            g = op.grid_forces[k]
            node = node_of[op.index(g["grid"])]
            sel = np.isin(g["eid"], eids) & (node >= 0)
            sel[sel] = on_cut[node[sel]]
            F = np.zeros((n, 3))
            np.add.at(F, node[sel], g["f"][sel, :3])       # the internal forces of E+ at the cut nodes (op2 reader)
            nas = resultant(dm.nodes[at], F[at], point, normal)
            o = own_s[cname]
            To, Tn = np.array(o["force_N"]), np.array(nas["force_N"])
            Mo, Mn = np.array(o["moment_Nmm"]), np.array(nas["moment_Nmm"])
            scale = max(float(np.linalg.norm(To)), float(np.linalg.norm(dm.F[:, k].reshape(n, dm.ncomp)[:, :3].sum(axis=0))),
                        float(np.abs(op.spc[:, :, k]).sum()) * 1e-2, 1e-300)
            rel = max(float(np.linalg.norm(Tn - To)) / scale, float(np.linalg.norm(Mn - Mo)) / (scale * size))
            worst = max(worst, rel)
            rows[cname] = {"feab": o, "nastran": nas, "rel": rel}
        out[name] = {"cases": rows, "cut_nodes": int(len(at)), "elements_positive": int(plus.sum())}
    return {"sections": out, "worst": worst, "tolerance": tol["sections"], "agrees": bool(worst <= tol["sections"]),
            "node_match": how}


def compare_harmonic(own, op: Op2Data, dm: DiscreteModel, tol: dict | None = None) -> dict:
    """Own harmonic results (`feab.analyses.harmonic`) against the frequency response of the OP2 (SOL 111 / 108 of the
    deck `feab_nastran.response`, subcase k <-> the k-th FEAB case with a load): at the common frequencies (the deck has
    the FEAB points) the curves over frequency of the largest displacement amplitude and of the largest absolute
    acceleration [g] (-w^2 u + the base acceleration of the case), and their envelopes per node (largest over the
    frequencies), both from the complex displacements (amplitude = |u| largest over the phase, as FEAB). Differences
    relative to the largest FEAB value. Tolerance: `harmonic_direct` (1e-4) for the direct method, `harmonic` (2 %) for
    the modal one (the FEAB static correction and the Nastran residual vectors differ)."""
    from feab.analyses.harmonic import max_over_phase_norm
    from feab_nastran.response import G, amplitude, columns
    tol = {**TOLERANCES, **(tol or {})}
    r = op.response
    if r is None:
        raise Op2Error("the OP2 holds no frequency response (SOL 108 / 111)")
    cols = columns(dm)
    loaded = sorted({c["case"] for c in cols})
    if len(r["subcases"]) != len(loaded):
        raise Op2Error(f"the OP2 holds {len(r['subcases'])} subcase(s), the FEAB analysis {len(loaded)} loaded case(s)")
    f_own, f_nas = np.asarray(own.frequencies, float), r["frequencies"]
    j_own, j_nas = [], []
    for i, fr in enumerate(f_own):
        j = int(np.argmin(np.abs(f_nas - fr)))
        if abs(f_nas[j] - fr) <= 1e-6 * fr:
            j_own.append(i)
            j_nas.append(j)
    if not j_own:
        raise Op2Error("the OP2 has none of the FEAB frequencies (export the deck with export_bdf)")
    f = f_own[j_own]
    idx, how = node_map(op, dm.nodes)
    mapped = mapped_grids(dm, op) if idx is None else None
    if idx is None and mapped is None:
        raise Op2Error("the frequency response is compared on the same mesh or on the Nastran grids inside the FEAB mesh")
    method = str(own.info.get("method", "modal"))
    limit = tol["harmonic_direct"] if method == "direct" else tol["harmonic"]
    cases, worst = {}, 0.0
    for jc, k in enumerate(loaded):
        name = dm.case_names[k]
        ko = list(own.case_names).index(name)
        U = r["U"][:, :, j_nas, jc]                                       # (g, 3, nf) complex
        if idx is not None:
            U = U[idx]
        else:
            U = U[mapped[0]]
        b = np.zeros((len(f), 3))
        for col in cols:
            if col["case"] == k and col["kind"] == "sine":
                b += G * amplitude(col, f)[:, None] * np.asarray(col["excitation"]["direction"], float)[None, :]
        om2 = (2 * np.pi * f) ** 2
        planes = np.moveaxis(U, 1, 0)                                      # (3, nodes, nf)
        um = max_over_phase_norm(planes.real, planes.imag)                 # (nodes, nf)
        acc = -om2[None, None, :] * planes + b.T[:, None, :]
        am = max_over_phase_norm(acc.real, acc.imag) / G
        c_u, c_a = um.max(axis=0), am.max(axis=0)
        o_u, o_a = own.curves["max_u_mm"][j_own, ko], own.curves["max_acc_g"][j_own, ko]
        row = {"subcase": int(r["subcases"][jc]), "frequencies": int(len(f)),
               "curve_u": float(np.abs(c_u - o_u).max() / max(o_u.max(), 1e-300)),
               "curve_acc": float(np.abs(c_a - o_a).max() / max(o_a.max(), 1e-300)),
               "peak_u_mm": {"feab": float(o_u.max()), "nastran": float(c_u.max()),
                             "feab_Hz": float(f[o_u.argmax()]), "nastran_Hz": float(f[c_u.argmax()])},
               "peak_acc_g": {"feab": float(o_a.max()), "nastran": float(c_a.max()),
                              "feab_Hz": float(f[o_a.argmax()]), "nastran_Hz": float(f[c_a.argmax()])}}
        if idx is not None and len(j_own) == len(f_own):                 # the envelopes need every FEAB frequency
            e_u, e_a = um.max(axis=1), am.max(axis=1)
            row["envelope_u"] = float(np.abs(e_u - own.fields["u_mm"][:, ko]).max() / max(own.fields["u_mm"][:, ko].max(), 1e-300))
            row["envelope_acc"] = float(np.abs(e_a - own.fields["acc_g"][:, ko]).max() / max(own.fields["acc_g"][:, ko].max(), 1e-300))
        worst = max(worst, *(v for q, v in row.items() if q.startswith(("curve_", "envelope_"))))
        cases[name] = row
    out = {"cases": cases, "node_match": how, "method": method, "worst": {"response": worst},
           "tolerances": {"response": limit}, "agrees": bool(worst <= limit), "compared_frequencies": int(len(f))}
    if mapped is not None:
        out["mapped_grids"] = int(len(mapped[0]))
        out["limits"] = "another mesh: the curves at the Nastran grids inside the FEAB mesh only (no envelopes per node)"
    return out


def compare_random(own, op: Op2Data, dm: DiscreteModel, tol: dict | None = None) -> dict:
    """Own random vibration results (`feab.analyses.random_vibration`) against the transfer functions of the OP2 (the
    random deck of `feab_nastran.response`: subcase j = the j-th random_base column per 1 g, at the FEAB frequencies):
    the RMS (1-sigma) of the relative displacement and of the absolute acceleration per node, integrated here exactly as
    FEAB does (variance = sum over the columns of the case and the frequencies of w S |H|^2, w = the trapezoid weights of
    the FEAB grid, S = the log-log PSD of the column, zero outside its table; the vector sum of the three components).
    Nastran's own RANDOM output is not needed. Same mesh: the fields per node (tolerance `random`); another mesh: the
    FEAB RMS interpolated to the Nastran grids inside the FEAB mesh (`random_mapped`)."""
    from feab.analyses.random_vibration import trapezoid_weights
    from feab_nastran.response import G, columns
    from feab.post.sine import loglog
    tol = {**TOLERANCES, **(tol or {})}
    r = op.response
    if r is None:
        raise Op2Error("the OP2 holds no frequency response (SOL 111 of the random deck)")
    cols = columns(dm)
    if len(r["subcases"]) != len(cols):
        raise Op2Error(f"the OP2 holds {len(r['subcases'])} subcase(s), the random deck {len(cols)} (one per random_base)")
    f = np.asarray(own.frequencies, float)
    j_nas = np.array([int(np.argmin(np.abs(r["frequencies"] - fr))) for fr in f])
    if np.any(np.abs(r["frequencies"][j_nas] - f) > 1e-6 * f):
        raise Op2Error("the OP2 does not have every FEAB frequency (export the deck with export_bdf)")
    idx, how = node_map(op, dm.nodes)
    mapped = mapped_grids(dm, op) if idx is None else None
    if idx is None and mapped is None:
        raise Op2Error("the random response is compared on the same mesh or on the Nastran grids inside the FEAB mesh")
    rows = idx if idx is not None else mapped[0]
    w = trapezoid_weights(f)
    om2 = (2 * np.pi * f) ** 2
    var_u = np.zeros((len(rows), len(dm.case_names)))
    var_a = np.zeros_like(var_u)
    for j, col in enumerate(cols):
        k = col["case"]
        S = loglog(col["excitation"]["table"], f)                         # g^2/Hz
        H = r["U"][rows][:, :, j_nas, j]                                   # (nodes, 3, nf) mm per g
        A = (-om2[None, None, :] * H + G * np.asarray(col["excitation"]["direction"], float)[None, :, None]) / G
        var_u[:, k] += (np.abs(H) ** 2).sum(axis=1) @ (w * S)
        var_a[:, k] += (np.abs(A) ** 2).sum(axis=1) @ (w * S)
    limit = tol["random"] if idx is not None else tol["random_mapped"]
    cases, worst = {}, 0.0
    for k in sorted({c["case"] for c in cols}):
        name = dm.case_names[k]
        ko = list(own.case_names).index(name)
        row = {}
        for key, var in (("u_rms_mm", var_u), ("acc_rms_g", var_a)):
            o = own.fields[key][:, ko]
            if mapped is not None:
                o = mapped[1](o)
            nrm = np.sqrt(var[:, k])
            row[key] = {"rel": float(np.abs(nrm - o).max() / max(o.max(), 1e-300)),
                        "max_feab": float(o.max()), "max_nastran": float(nrm.max())}
            worst = max(worst, row[key]["rel"])
        cases[name] = row
    out = {"cases": cases, "node_match": how, "sigma": 1, "worst": {"random": worst}, "tolerances": {"random": limit},
           "agrees": bool(worst <= limit), "compared_frequencies": int(len(f))}
    if mapped is not None:
        out["mapped_grids"] = int(len(rows))
    return out


MYSTRAN_COUPMASS = ("MYSTRAN 19.0 computes the grid point weight of a deck with PARAM COUPMASS (the consistent mass of "
                    "SOL 103) from the diagonal of the mass matrix (measured: 37 % of the mass of a tet10 bar, while the "
                    "frequencies agree): informative, not in the verdict")


def _both(a: bool | None, b: bool | None) -> bool | None:
    """Two verdicts together: a disagreement of one is a disagreement, no verdict of one (None) is no verdict."""
    return False if a is False or b is False else None if a is None or b is None else True


def compare(dm: DiscreteModel, own, kind: str, op: Op2Data, tol: dict | None = None, mesh=None,
            sections: list[dict] | None = None, mass_note: str = "") -> dict:
    """Dispatch by the FEAB analysis type ('static' | 'modal'), with the mass properties when the OP2 has them (`mass_note`
    = a reason to leave them out of the verdict) and the section forces of `sections` (static, same mesh; needs `mesh`);
    the report is plain JSON."""
    if kind == "static":
        out = compare_static(own, op, dm, tol)
    elif kind == "modal":
        out = compare_modal(own, op, dm, tol)
    elif kind == "frequency":
        out = compare_harmonic(own, op, dm, tol)
    elif kind == "random":
        out = compare_random(own, op, dm, tol)
    else:
        raise Op2Error(f"no Nastran comparison for analysis type {kind!r} (static, modal, frequency, random)")
    same = node_map(op, dm.nodes)[0] is not None
    mass = compare_mass(dm, op, same and not mass_note, tol)
    if mass is not None and mass_note:
        mass["note"] = mass_note
    if mass is not None:
        out["mass_properties"] = mass
        if mass.get("agrees") is not None:
            out["worst"]["mass"] = mass["worst"]
            out["agrees"] = _both(out["agrees"], mass["agrees"])
    if sections:
        if kind != "static" or mesh is None:
            raise Op2Error("section forces are compared for a static analysis with its mesh")
        sec = compare_sections(mesh, dm, own, op, sections, tol)
        out["section_forces"] = sec
        out["worst"]["sections"] = sec["worst"]
        out["agrees"] = _both(out["agrees"], sec["agrees"])
    out = {"backend": "nastran", "type": kind, "op2": op.path, "op2_info": op.info, **out}
    json.dumps(out)
    return out
