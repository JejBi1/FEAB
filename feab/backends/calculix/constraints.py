"""Constraint equations of FEAB (`feab.kernel.constraints`: rigid faces, FE bolts, held reference points, supports in
local axes) in the CalculiX deck of nonlinear_static.

- The extra nodes (pairs of a rigid body: displacement, rotation) are ccx nodes n + 1 ... n + nx in the extended DOF
  numbering of FEAB (DOF d = node d // 3 + 1, component d % 3 + 1), in the set NALL (printed with U and RF);
- every dependent DOF u_d = sum a_k u_k + c_d is one `*EQUATION` (first term = the dependent DOF, eliminated by ccx); an
  offset c_d is the term -c_d u_Z of an extra node Z held at the step factor (ccx equations are homogeneous);
- a beam (bolt) with the stiffness K (12 x 12) on the DOFs u_a theta_a u_b theta_b is written as springs on deformation
  modes: K = k B B^T + sum lambda_m phi_m phi_m^T, B = (-e, 0, e, 0) the axial mode (k = EA/L), phi_m the eigenvectors of
  the rest (bending, shear, torsion; 5 modes). Every mode gets an auxiliary node q with the equation q = phi . u and a
  grounded spring (SPRING1) lambda on it, so the energy is exactly 1/2 u^T K u. The axial mode: q_a = B . u and a
  spring k (SPRING2) between q_a and an anchor node: the bolt force N = k (e . (u_b - u_a) - g), g = the anchor
  displacement;
- preload (the FEA Studio convention, as ANSYS pretension): the first step (the preload case) loads the anchor with
  -F_V (N = F_V, force control, no other load); every later step fixes the anchor where it is (`*BOUNDARY, FIXED`, the
  elongation is locked), so the bolt force then follows the joint (separation, prying). A bolt without preload: anchor
  held at 0. A job without any nonlinearity (no contact, plasticity, NLGEOM) runs in ccx as independent linear steps,
  each from the undeformed state, so FIXED keeps nothing, and a prescribed displacement of a spring node does not enter
  the right-hand side of a linear step (both measured): then a first job of the preload step alone gives the anchor
  displacements g, and in the job of all steps the anchors stay at 0 with the equivalent load k g on the axial node
  (1/2 k (q - g)^2 = 1/2 k q^2 - k g q + const; `anchors`);
- held extra DOFs (remote supports): `*BOUNDARY` at factor x the value per step.

The equations are linear: with NLGEOM the rigid faces and the bolt stay small-rotation (a warning), unless the rigid
faces are written as `*RIGID BODY, NSET, REF NODE, ROT NODE` (`plan(rigid_bodies=True)`: every pair whose face nodes
depend on it in all three components and on nothing else, not a bolt end): ccx then keeps the face rigid under large
rotations (its nonlinear rigid body MPC). The equilibrium check skips the DOFs of these bodies and their reference
nodes (the linear condensation of `condense` does not hold for them).
"""
from __future__ import annotations

import dataclasses as dc

import numpy as np

from itertools import chain

from feab.backends.calculix.deck import REAL, DeckError, _f, _lines
from feab.discrete import DiscreteModel
from feab.kernel.blocks import eigen_modes
from feab.kernel.constraints import Constraints

MODE_TOL = 1e-9                             # modes of the beam rest with lambda below MODE_TOL x the largest are zero
TERMS_PER_LINE = 4                          # *EQUATION: at most 4 terms (12 entries) per line


@dc.dataclass
class Plan:
    con: Constraints
    n: int                                  # mesh nodes
    modes: list                             # per beam: [(node id, lambda, dofs (k,), coefficients (k,))] (bending etc.)
    axial: list                             # per beam: (q node id, anchor node id, k, preload F_V or nan)
    z_node: int                             # node of the offsets (0 = none)
    n_nodes: int                            # nodes added after the mesh (extra + auxiliary)
    first_element: int                      # first element id of the springs
    rigid: list = dc.field(default_factory=list)    # [(pair, ccx node ids (k,))] written as *RIGID BODY
    rigid_rows: np.ndarray | None = None    # (m,) bool: the equations replaced by them

    @property
    def preloaded(self) -> bool:
        return any(not np.isnan(a[3]) for a in self.axial)

    def anchor_ids(self) -> np.ndarray:
        return np.array([a[1] for a in self.axial], np.int64)


def rigid_pairs(con: Constraints, n: int) -> tuple[list, np.ndarray]:
    """The pairs that can be written as *RIGID BODY: [(pair, ccx node ids)] and the mask of their equations. A pair
    qualifies when every equation that names it has only its 6 DOFs as masters and no offset, each of its face nodes
    depends on it in all three components, none of these nodes is a master of another equation, and no beam (bolt) ends
    on it."""
    m = len(con.dep)
    mask = np.zeros(m, bool)
    if not m:
        return [], mask
    nm3 = 3 * n
    row = np.repeat(np.arange(m), np.diff(con.ptr[:m + 1]))
    pr = np.where(con.col >= nm3, (con.col - nm3) // 6, -1)
    lo, hi = np.full(m, np.iinfo(np.int64).max), np.full(m, -2)
    np.minimum.at(lo, row, pr)
    np.maximum.at(hi, row, pr)
    ok = (lo == hi) & (lo >= 0) & (con.c[:m] == 0.0)
    beams = set(((np.asarray(con.beam_dofs).reshape(-1, 12)[:, [0, 6]] - nm3) // 6).ravel().tolist()) if len(con.beam_dofs) else set()
    masters = set(con.col[con.col < nm3].tolist())
    out = []
    for p in np.unique(lo[ok]).tolist():
        if p in beams:
            continue
        rows = ok & (lo == p)
        if (~ok & np.isin(lo, [p])).any() or (~ok & np.isin(hi, [p])).any():
            continue                                         # another equation also uses this pair
        dofs = con.dep[rows]
        nodes, cnt = np.unique(dofs // 3, return_counts=True)
        if not (cnt == 3).all() or masters.intersection(dofs.tolist()):
            continue
        out.append((int(p), (nodes + 1).astype(np.int64)))
        mask |= rows
    return out, mask


def plan(dm: DiscreteModel, first_element: int, rigid_bodies: bool = False) -> Plan | None:
    """The constraint equations of the model laid out for the deck (None without), or DeckError for what is not written.
    `rigid_bodies`: the rigid faces that qualify (`rigid_pairs`) are written as *RIGID BODY (large rotations)."""
    n = len(dm.nodes)
    con = Constraints.from_arrays(dm.arrays, n)
    if con is None:
        return None
    if "con_th_dof" in dm.arrays or np.any(dm.arrays.get("con_beam_gth", 0.0)):
        raise DeckError("the thermal expansion of FE bolts and rigid faces is not written to the CalculiX deck yet (a "
                        "temperature change with bolts)")
    if "con_accel" in dm.arrays:
        raise DeckError("the inertia of the bolt, head and nut masses under an acceleration is not written to the CalculiX "
                        "deck yet (an acceleration load with bolts)")
    nid = n + con.n_extra + 1                                       # the next free node id
    modes, axial = [], []
    for K, dofs, R, k, pre in zip(con.beam_k, con.beam_dofs, con.beam_R, con.beam_axial, con.beam_preload):
        e = R[0]
        B = np.concatenate([-e, np.zeros(3), e, np.zeros(3)])
        rows = []
        for lm, ph in eigen_modes(K - k * np.outer(B, B), MODE_TOL, float(k)):
            nz = np.abs(ph) > 1e-14
            rows.append((nid, float(lm), dofs[nz], ph[nz]))
            nid += 1
        modes.append(rows)
        axial.append((nid, nid + 1, float(k), float(pre)))
        nid += 2
    z = 0
    if np.any(con.c != 0.0):
        z, nid = nid, nid + 1
    rigid, rmask = rigid_pairs(con, n) if rigid_bodies else ([], None)
    return Plan(con, n, modes, axial, z, nid - n - 1, first_element, rigid, rmask if rigid else None)


def _equation(terms) -> str:
    """One *EQUATION of the terms [(node id, component 1..3, coefficient)]."""
    terms = list(terms)
    lines = [", ".join(f"{nd}, {c}, {_f(a)}" for nd, c, a in terms[i:i + TERMS_PER_LINE])
             for i in range(0, len(terms), TERMS_PER_LINE)]
    return f"{len(terms)}\n" + "\n".join(lines) + "\n"


def _equations(eq: np.ndarray, dof: np.ndarray, coef: np.ndarray) -> str:
    """The *EQUATION data (as `_equation`) of all the terms (DOF, coefficient) at once; eq = the equation of every term,
    the terms of an equation together and in their order."""
    m = len(eq)
    if not m:
        return ""
    first = np.r_[True, eq[1:] != eq[:-1]]
    start = np.nonzero(first)[0]
    cnt = np.diff(np.r_[start, m])
    pos = np.arange(m) - np.repeat(start, cnt)
    sep = np.where(np.r_[first[1:], True] | (pos % TERMS_PER_LINE == TERMS_PER_LINE - 1), "\n", ", ").tolist()
    head = [""] * m
    for i, c in zip(start.tolist(), cnt.tolist()):
        head[i] = f"{c}\n"
    terms = _lines(f"%d, %d, {REAL}", zip((dof // 3 + 1).tolist(), (dof % 3 + 1).tolist(), coef.tolist())).split("\n")
    return "".join(chain.from_iterable(zip(head, terms, sep)))


def _node_of(d: int) -> tuple[int, int]:
    return int(d) // 3 + 1, int(d) % 3 + 1


def model_cards(p: Plan) -> str:
    """Nodes (in NALL), spring elements and the equations."""
    con, n = p.con, p.n
    xyz = [(n + i + 1, x) for i, x in enumerate(con.extra_xyz)]
    for b, (rows, ax) in enumerate(zip(p.modes, p.axial)):
        mid = con.extra_xyz[con.beam_dofs[b, [0, 6]] // 3 - n].mean(axis=0)
        xyz += [(r[0], mid) for r in rows] + [(ax[0], mid), (ax[1], mid)]
    if p.z_node:
        xyz.append((p.z_node, np.zeros(3)))
    out = ["** constraint equations of FEAB: extra nodes (rigid bodies), bolt mode springs\n",
           "*NODE, NSET=NALL\n" + _lines("%d, %s, %s, %s", ((i, *map(_f, x)) for i, x in xyz))]
    el = p.first_element
    for b, (rows, ax) in enumerate(zip(p.modes, p.axial), 1):
        for m, (q, lam, _, _) in enumerate(rows, 1):
            out.append(f"*ELEMENT, TYPE=SPRING1, ELSET=EBM{b}_{m}\n{el}, {q}\n*SPRING, ELSET=EBM{b}_{m}\n1\n{_f(lam)}\n")
            el += 1
        out.append(f"*ELEMENT, TYPE=SPRING2, ELSET=EBA{b}\n{el}, {ax[0]}, {ax[1]}\n*SPRING, ELSET=EBA{b}\n1, 1\n{_f(ax[2])}\n")
        el += 1
    m = len(con.dep)                        # u_d - sum a_k u_k - c_d u_Z = 0 of every dependent DOF (zero a_k left out)
    row = np.repeat(np.arange(m), np.diff(con.ptr[:m + 1]))
    keep = np.ones(m, bool) if p.rigid_rows is None else ~p.rigid_rows
    nz = (con.val != 0.0) & keep[row]
    hz = np.nonzero((con.c != 0.0) & keep)[0]
    mine = np.nonzero(keep)[0]
    eqi = np.concatenate([mine, row[nz], hz])
    order = np.argsort(eqi, kind="stable")              # per equation: the dependent DOF, its masters, Z
    dof = np.concatenate([con.dep[mine], con.col[nz], np.full(len(hz), 3 * (p.z_node - 1))]).astype(np.int64)
    coef = np.concatenate([np.ones(len(mine)), -con.val[nz], -con.c[hz]]).astype(np.float64)
    eq = [_equations(eqi[order], dof[order], coef[order])]
    for k, (pair, ids) in enumerate(p.rigid, 1):         # rigid faces under large rotations: ccx's rigid body MPC
        out.append(f"*NSET, NSET=RB{k}\n" + "".join(", ".join(map(str, ids[i:i + 16].tolist())) + "\n"
                                                    for i in range(0, len(ids), 16))
                   + f"*RIGID BODY, NSET=RB{k}, REF NODE={n + 2 * pair + 1}, ROT NODE={n + 2 * pair + 2}\n")
    for b, (rows, ax) in enumerate(zip(p.modes, p.axial)):
        for q, _, dofs, ph in rows:
            eq.append(_equation([(q, 1, 1.0)] + [(*_node_of(d), -a) for d, a in zip(dofs, ph)]))
        e = con.beam_R[b, 0]
        dofs = con.beam_dofs[b]
        eq.append(_equation([(ax[0], 1, 1.0)] + [(*_node_of(dofs[j]), s * e[j % 3]) for s, js in ((1.0, range(3)), (-1.0, range(6, 9)))
                                                 for j in js if e[j % 3] != 0.0]))
    if eq:
        out.append("*EQUATION\n" + "".join(eq))
    return "".join(out)


def step_cards(p: Plan, fac: float, preload_step: bool, first: bool, anchors: np.ndarray | None = None,
               extra_g: np.ndarray | None = None) -> str:
    """The boundary conditions and loads of the constraints in a step (after the *BOUNDARY / *CLOAD of the step, whose
    OP=NEW drops the earlier ones): the unused components of the auxiliary nodes, the anchors, the held extra DOFs, Z.
    `anchors` (b,) = the anchor displacements g of a preload job: the anchors at 0 and the load k g on the axial node.
    `extra_g` (3 nx,) = the values of the held extra DOFs in this step's load case (default: those of the supports)."""
    con, n = p.con, p.n
    aux = [r[0] for rows in p.modes for r in rows] + [i for a in p.axial for i in a[:2]] + ([p.z_node] if p.z_node else [])
    bc = [f"{i}, 2, 3\n" for i in aux]
    fixed_anchor, locked, loads = [], [], []
    for q, a, k, pre in p.axial:
        if np.isnan(pre):
            fixed_anchor.append(f"{a}, 1, 1\n")
        elif anchors is not None:
            fixed_anchor.append(f"{a}, 1, 1\n")
            loads.append(f"{q}, 1, {_f(k * anchors[[x[0] for x in p.axial].index(q)])}\n")
        elif preload_step:
            loads.append(f"{a}, 1, {_f(-pre)}\n")
        elif not first:
            locked.append(f"{a}, 1, 1\n")
        else:                               # a preloaded bolt but no preload step: not reached (the preload step is first)
            fixed_anchor.append(f"{a}, 1, 1\n")
    held = np.nonzero(con.extra_fixed)[0]
    xg = con.extra_g if extra_g is None else extra_g
    bc += fixed_anchor + [f"{n + d // 3 + 1}, {d % 3 + 1}, {d % 3 + 1}, {_f(fac * xg[d])}\n" for d in held]
    if p.z_node:
        bc.append(f"{p.z_node}, 1, 1, {_f(fac)}\n")
    out = "*BOUNDARY\n" + "".join(bc)
    if locked:
        out += "*BOUNDARY, FIXED\n" + "".join(locked)
    if loads:
        out += "*CLOAD\n" + "".join(loads)
    return out


def residual(p: Plan, RF: np.ndarray, F: np.ndarray) -> np.ndarray:
    """The residual of the independent DOFs from the ccx reaction forces RF and the applied loads F (3 N, s). CalculiX
    2.23 counts the load on a dependent DOF once more in its RF (measured: RF - F of a load on a rigid face leaves that
    load on the reference node), so the residual is condense(RF - F - F_dependent)."""
    dep = np.concatenate([p.con.dep, [3 * (r[0] - 1) for rows in p.modes for r in rows],
                          [3 * (a[0] - 1) for a in p.axial]]).astype(np.int64)     # the mesh and the auxiliary equations
    Fd = np.zeros_like(F)
    Fd[dep] = F[dep]
    return condense(p, RF - F - Fd)


def condense(p: Plan, R: np.ndarray) -> np.ndarray:
    """Forces R (3 N, s) on all the DOFs of the deck (mesh, extra, auxiliary) -> on the independent DOFs: the force on a
    dependent DOF moves to its masters with the coefficients of its equation (virtual work), the dependent row is 0."""
    con = p.con
    R = R.copy()
    m = len(con.dep)                        # no dependent DOF is a master: all at once, summed in the order of the equations
    row = np.repeat(np.arange(m), np.diff(con.ptr[:m + 1]))
    np.add.at(R, con.col, con.val[:, None] * R[con.dep][row])
    R[con.dep] = 0.0
    for b, (rows, ax) in enumerate(zip(p.modes, p.axial)):
        for q, _, dofs, ph in rows:
            R[dofs] += ph[:, None] * R[3 * (q - 1)]
            R[3 * (q - 1)] = 0.0
        e = con.beam_R[b, 0]
        dofs = con.beam_dofs[b]
        Bv = np.concatenate([-e, np.zeros(3), e, np.zeros(3)])
        R[dofs] += Bv[:, None] * R[3 * (ax[0] - 1)]
        R[3 * (ax[0] - 1)] = 0.0
    return R


def anchor_displacements(p: Plan, U: np.ndarray) -> np.ndarray:
    """(b,) the anchor displacements in U (3 N,) of all the deck DOFs."""
    return U[3 * (p.anchor_ids() - 1)]


def held_dofs(p: Plan, preload_step: bool) -> np.ndarray:
    """(3 N,) bool: the DOFs held in the deck besides the mesh supports (auxiliary components, anchors, held extra DOFs, Z;
    not the anchors of the preloaded bolts in the preload step)."""
    h = np.zeros(3 * (p.n + p.n_nodes), bool)               # DOF 3 (node id - 1) + component
    for pair, ids in p.rigid:                                # *RIGID BODY: not checked (a nonlinear MPC)
        h[(3 * (ids[:, None] - 1) + np.arange(3)).ravel()] = True
        h[3 * p.n + 6 * pair + np.arange(6)] = True
    for rows, (q, a, _, pre) in zip(p.modes, p.axial):
        for r in rows:
            h[3 * (r[0] - 1) + 1: 3 * (r[0] - 1) + 3] = True
        h[3 * (q - 1) + 1: 3 * (q - 1) + 3] = True
        h[3 * (a - 1) + 1: 3 * (a - 1) + 3] = True
        if np.isnan(pre) or not preload_step:
            h[3 * (a - 1)] = True
    if p.z_node:
        h[3 * (p.z_node - 1): 3 * p.z_node] = True
    h[3 * p.n + np.nonzero(p.con.extra_fixed)[0]] = True
    return h


def gap_loads(p: Plan, anchors: np.ndarray | None, ndof: int) -> np.ndarray:
    """(3 N,) the loads k g on the axial nodes of a linear job with held anchors (zero without)."""
    F = np.zeros(ndof)
    if anchors is not None:
        for (q, _, k, pre), g in zip(p.axial, anchors):
            if not np.isnan(pre):
                F[3 * (q - 1)] = k * g
    return F


def bolt_forces(p: Plan, U: np.ndarray, anchors: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Bolt end forces from the displacements U (3 N, s) of all the deck DOFs: (local (b, 12, s), gap g (b, s) = the
    anchor displacement, or `anchors` of a linear job) with f = K u_e + k g (e, 0, -e, 0)
    (`feab.kernel.constraints.System.beam_forces`)."""
    con = p.con
    g = np.array([U[3 * (a[1] - 1)] for a in p.axial]).reshape(len(p.axial), *U.shape[1:])
    if anchors is not None:
        pre = ~np.isnan([a[3] for a in p.axial])
        g[pre] = np.asarray(anchors, float)[pre, None]
    ue = U[con.beam_dofs]
    fg = np.einsum("bij,bjc->bic", con.beam_k, ue)
    e = con.beam_R[:, 0]
    kg = con.beam_axial[:, None] * g
    fg[:, 0:3] += e[:, :, None] * kg[:, None, :]
    fg[:, 6:9] -= e[:, :, None] * kg[:, None, :]
    T = np.stack([np.kron(np.eye(4), R) for R in con.beam_R]) if len(con.beam_R) else np.zeros((0, 12, 12))
    return np.einsum("bij,bjc->bic", T, fg), g
