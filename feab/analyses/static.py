"""Linear static analysis: one assembly, one factorization, all load cases in one solve.

A temperature change of a load case (uniform or taken from a heat analysis) adds the thermal forces at the 4 Gauss
points of the stiffness, and the stresses are C (eps - alpha dT) at the same points, so the equilibrium check stays exact.

Bolts (constraint equations between nodes: rigid bearing faces and beam elements on extra nodes): the same analysis on the
reduced unknowns of `_space.Space` (T^T K T, one factorization for the load cases and for the unit states of the preload).

Preload convention (the same as FEA Studio): the matrix is the matrix of the continuous bolts. The load cases carry no
preload - they are the change of the state under the load. The case `preload_case` (added as the last case) is the
preload state alone: the cut beam of every preloaded bolt gets the initial elongation g that gives N = F_V. The state of
the joint under a load = preload case + load case (superposition, linear model; the clamped parts stay bonded, the
model shows no separation - the clamp force tells when the joint would open).

Bolt results (`info["bolts"]`, JSON): {"preload_case": name | None, "gaps_mm": {bolt: g},
"forces": {bolt: {case: {"F_axial", "F_shear", "M_bending", "M_torsion"}}}} in N and N mm; F_axial > 0 = tension,
F_shear = |V| of the shank, M_bending = the larger |M| of the two ends, F_clamp = the clamp force through the joint
interface nearest to the head (`feab/post/bolt_clamp.py`; only when a joint plane is found), all of the case alone (no
preload added); info["bolts"]["clamp"] = the clamp report of every plane and state (preload + case). The
analytic bolt calculator takes F_axial of a load case as the increment Phi F_A and F_shear / M_bending as F_Q / M_b.

Temperature change of a load case (uniform or from a heat analysis): the tet10 thermal forces as without bolts, and every
bolt beam gets the free thermal elongation g_th = alpha_bolt L dT_mean (dT_mean = the mean temperature change of the
nodes of its two bearing faces; `con_beam_gth` of the discrete model) as an initial elongation of that case, and every
rigid bearing face expands with the part under it: u = u_ref + theta x (x - p) + alpha_part dT_face (x - p) (offsets
`con_th_dof`, `con_th_off`; u = T w + c_case, right-hand side - T^T K c_case). So a uniform heating of a bolt and parts of
the same alpha is stress free and keeps the bolt force, and a bolt of another alpha changes it by exactly
(alpha_S - alpha_P) L dT / (delta_S + delta_P) of the model (VDI 2230 F_Vth). The preload case has no temperature change.

Acceleration loads (gravity): the mesh load is rho a of the elements; the masses on the extra nodes (bolt shank, head,
nut, washers: the beam mass blocks M_b) get M_b (a, 0, a, 0) on their DOFs (`con_accel`, `Space.inertia`), so the
reactions carry the weight of the bolts too.
"""
from __future__ import annotations

import dataclasses as dc
import time

import numpy as np

from feab.analyses._space import Space
from feab.discrete import DiscreteModel
from feab.kernel.assembly import thermal_forces
from feab.kernel.constraints import preload_gaps
from feab.kernel.recovery import recover, von_mises
from feab.kernel.solver import Factorization, add_warnings
from feab.post import EQUILIBRIUM_TOL, EquilibriumError, StaticResults, reactions_and_balance

PHYSICS = "structural"
SETTINGS: dict[str, float | None] = {}      # setting -> default (None = required)
CONSTRAINTS = True                          # eliminates constraint equations between nodes (bolts: `_space.Space`)
Results = StaticResults


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> StaticResults:
    t = {}
    t0 = time.perf_counter()
    space = Space(dm)
    sysm = space.sysm                                                      # None without constraint equations
    names, F = list(dm.case_names), dm.F
    nc, n3 = F.shape[1], space.n3
    nb = 0 if sysm is None else len(sysm.con.beam_dofs)
    dT, alpha = dm.arrays.get("dT"), dm.arrays.get("alpha")
    B = space.reduce(F) + space.rhs_g[:, None]
    scale = np.zeros(nc)                                                   # loads outside dm.F (equilibrium scale)
    if dT is not None:
        Fth = thermal_forces(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, alpha, dT)
        B += space.reduce(Fth)
        scale += np.abs(Fth).sum(axis=0)
    cut = np.nonzero(space.preloaded)[0]                                   # the bolts of the preload state
    gth = np.asarray(dm.arrays.get("con_beam_gth", np.zeros((nb, nc))), float).reshape(nb, nc)
    Cth = Fin = None
    if space.constrained:
        if np.any(gth):
            Bel = sysm.elongation_loads(range(nb))
            B += Bel @ gth
            scale += np.abs(Bel).sum(axis=0) @ np.abs(gth)
        Cth = np.zeros((n3, nc))                                           # offsets of the expanding rigid faces
        if "con_th_dof" in dm.arrays:
            Cth[np.asarray(dm.arrays["con_th_dof"], np.int64)] = np.asarray(dm.arrays["con_th_off"], float).reshape(-1, nc)
            B -= sysm.M.T @ recover(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, Cth)[1]     # K c (the same 4-point rule as K)
        Fin = space.inertia(dm.arrays.get("con_accel"), nc)                # (n, nc) on the extra unknowns
        B += Fin
        scale += np.abs(Fin).sum(axis=0)
        B = np.hstack([B, sysm.elongation_loads(cut)])                     # load cases | homogeneous unit elongations
    t["assembly"] = time.perf_counter() - t0
    fac = Factorization(space.n, space.indptr, space.indices, space.dK, budget_gb=budget_gb, precision=precision,
                        threads=threads, nrhs=B.shape[1])
    X, sinfo = fac.solve(B)
    t.update(fac.times)
    plan, fwarn = fac.plan.as_dict(), list(fac.warnings)
    fac.release()
    space.release_matrix()
    del fac
    gaps = gth.copy()                                                      # thermal elongations of the load cases
    hom = np.zeros(nc, bool)
    pcase = dm.info.get("constraints", {}).get("preload_case")
    if len(cut):                                                           # the preload state: the unit states x gaps
        Xu = X[:, nc:]
        _, fu = sysm.beam_forces(sysm.extended(Xu, np.ones(len(cut), bool)), np.eye(nb)[:, cut])
        g = preload_gaps(fu[cut, 6, :], space.F_V[cut])                    # C_ij = axial force of bolt i, unit elongation of bolt j
        X = np.hstack([X[:, :nc], Xu @ g[:, None]])
        gaps = np.hstack([gaps, np.zeros((nb, 1))])
        gaps[cut, -1] = g
        hom = np.append(hom, True)
        F = np.hstack([F, np.zeros((len(F), 1))])
        Fin = np.hstack([Fin, np.zeros((len(Fin), 1))])
        if dT is not None:
            dT = np.hstack([dT, np.zeros((len(dT), 1))])                  # the preload case has no temperature change
        names.append(pcase)
    if space.constrained:
        U = sysm.extended(X, hom)
        U[:n3, :nc] += Cth
    else:
        U = space.expand(X)
    Um = np.ascontiguousarray(U[:n3])
    t0 = time.perf_counter()
    S, Fint = recover(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, Um, alpha, dT)
    spring_r = {}
    if space.springs:                                                      # elastic supports: forces of the surface springs
        Fs = space.block_forces(U)
        Fint = Fint + Fs[:n3]
        spring_r = spring_reactions(space, U, len(names))
    extra, residual = scale, None
    if space.constrained:
        fg, fl = sysm.beam_forces(U, gaps)
        residual = sysm.residual(Fint - F, fg) - Fin
        extra = np.zeros(len(names))
        extra[:nc] = scale
        if len(cut):
            extra[-1] = np.abs(sysm.con.beam_preload[cut]).sum()           # the preload state has no external load
    t["recovery"] = time.perf_counter() - t0
    reactions, balance = reactions_and_balance(dc.replace(dm, F=F, case_names=names) if len(cut) else dm, Fint, space.free[:n3],
                                               extra, residual=residual)
    for lab, r in spring_r.items():                    # reaction = - the spring forces (added to a support of the same selection)
        for k, name in enumerate(names):
            reactions[name][lab] = [float(x) for x in np.asarray(reactions[name].get(lab, np.zeros(3))) + r[:, k]]
    worst = max(balance.values()) if balance else 0.0
    if worst > EQUILIBRIUM_TOL:
        raise EquilibriumError(f"equilibrium check failed: imbalance {worst:.2e} (limit {EQUILIBRIUM_TOL:.0e})")
    info = {"dof": int(dm.ndof), "free_dof": int(space.n), "nnz_upper": plan["nnz"], "plan": plan, "solve": sinfo,
            "times_s": {k: round(v, 3) for k, v in t.items()}, "thermal_strain": dT is not None, **dm.info}
    if space.constrained:
        beams = dm.info.get("constraints", {}).get("beams", [])
        bnames = [m.get("name") or f"Bolt {i + 1}" for i, m in enumerate(beams)] or [f"Bolt {i + 1}" for i in range(len(fl))]
        info["bolts"] = {"preload_case": pcase if len(cut) else None,
                         "gaps_mm": {bnames[i]: float(gaps[i, -1]) for i in cut},
                         "thermal_elongation_mm": {bnames[i]: {name: float(gth[i, k]) for k, name in enumerate(dm.case_names)}
                                                   for i in range(nb)} if np.any(gth) else {},
                         "forces": {bnames[i]: {name: _bolt_forces(fl[i, :, k]) for k, name in enumerate(names)}
                                    for i in range(len(fl))}}
    add_warnings(info, "stiffness factor", fwarn)
    if "clamp_meta" in dm.arrays:                         # clamp force at the joint interface (`feab/post/bolt_clamp.py`)
        from feab.post.bolt_clamp import static_report
        fb = info["bolts"]["forces"]
        per_case, rep, cwarn = static_report(dm, names, Um, S, dT, fb, bnames, info["bolts"]["preload_case"],
                                             np.nan_to_num(sysm.con.beam_preload, nan=0.0))
        for nm, row in per_case.items():
            for c, v in row.items():
                fb[nm][c]["F_clamp"] = v
        info["bolts"]["clamp"] = rep
        add_warnings(info, "clamp force", cwarn, limit=20)
    if dT is not None:
        info["alpha"] = [float(x) for x in alpha]          # with dT: a prestressed state (buckling, modal) needs both
    res = StaticResults(names, Um.reshape(len(dm.nodes), 3, -1), S, von_mises(S), reactions, balance, info, dT)
    if dm.info.get("combinations"):                       # load combinations: superposition, appended as cases
        from feab.model import Combination
        from feab.post.combinations import append_static
        res = append_static(res, [Combination(**c) for c in dm.info["combinations"]])
    return res


def spring_reactions(space: Space, U: np.ndarray, nc: int) -> dict[str, np.ndarray]:
    """{elastic support: (3, nc) its reaction = - the sum of its spring forces per global component} for the displacements U."""
    labels = space.dm.info.get("blocks", {}).get("labels", [])
    out = {}
    for i in np.unique(space.kblocks.label):
        f = space.block_forces(U[:, :nc], {int(i)})[:space.n3]
        out[labels[int(i)]] = -f.reshape(-1, 3, f.shape[1]).sum(axis=0)
    return out


def _bolt_forces(f: np.ndarray) -> dict[str, float]:
    """Local end forces (12,) of a bolt beam (u v w rx ry rz at both ends, forces ON the ends) -> the bolt quantities."""
    return {"F_axial": float(f[6]), "F_shear": float(np.hypot(f[7], f[8])),
            "M_bending": float(max(np.hypot(f[4], f[5]), np.hypot(f[10], f[11]))), "M_torsion": float(f[9])}
