"""Own solver of the mixed model (shell_static / shell_modal with the setting `solver` feab): shells, solids and frame
members in one system of 6 DOFs per node, solved by the FEAB kernel instead of CalculiX.

- Shells: the own tri6 shell element (`feab.kernel.shell`: membrane of the six-node triangle on the corner plane, DKT
  bending of its four facets, a drilling rotation tied to the membrane rotation by a penalty); the section of a plain
  part t C and t^3 / 12 C (plane stress), of a layup the A B D of `feab.kernel.laminate` in the layup axes, the offset of
  the mid-surface by the shift of A B D; lumped mass.
- Solids: tet10 of `feab.kernel.assembly` (the consistent mass of `feab.kernel.mass`) on the translations of their nodes.
- Frame members (setting `beams` 1, `feab.analyses._beams` with own=True): every quadratic element of the member chain is
  two exact Timoshenko elements of `feab.analytic.frame` (end - middle, middle - end) with the section values of FEAB
  (any section: I, U, L, T, overrides; the axes in the principal axes of the section), end releases by static
  condensation (any set), truss members with both ends hinged and no torsion; the acceleration of the members as the
  equivalent loads of their elements (the nodal share written by the features is taken back).
- Nodes held in local axes (`shell_frames`): the DOFs of the node are turned into those axes (u = T u').
- Joint `hinge` (default): a node shared by a shell (or a beam) and a solid takes the solid translations only, the
  rotations belong to the shell. Joint `rigid`: the three rotations of such a node follow the rotation of the solid there,
  theta = 1/2 curl u, the mean over the tet10 at the node of the gradient of their shape functions at it (a constraint
  equation per rotation, eliminated as slave DOFs; a rigid motion of the solid gives theta exactly, so no load arises
  from it). A node with a held rotation keeps its support instead.
- Results as the CalculiX path: U, the rotations about the in-plane axes (shell nodes; the full rotation at beam nodes),
  stresses at +t/2, mid, -t/2 of the shells (global axes, mean of the facet corners at a node), the tet10 stresses at the
  nodes of the solids alone, reactions [F M] about the origin per support, the residual and the force and moment balance,
  the section forces of the members at the ends of their elements, the ply stresses of layups; modal: frequencies,
  mass-normalized shapes, participation factors and effective masses of the free DOFs.
"""
from __future__ import annotations

import dataclasses as dc
import time

import numpy as np
import scipy.sparse as sp

from feab.analytic import frame as F
from feab.discrete import DiscretizationError
from feab.kernel import shell as SH
from feab.kernel.recovery import von_mises

RES_TOL = 1e-8           # residual of the free DOFs (relative to the load scale)


def _elastic(C):
    from feab.backends import elastic_constants
    return elastic_constants(C, DiscretizationError, "the own shell element")


# ------------------------------------------------------------------------------------------------ element data
def _shell_sections(dm):
    """Per shell element: ABD (m, 6, 6) about the mesh surface, G t (m,), the reference x of a layup (m, 3) or None rows,
    the per-area mass rho t and rotary inertia, and the data for the stresses (plane stress C or the layup)."""
    tris = dm.arrays["shell_tris"]
    m = len(tris)
    t, z_m = dm.arrays["shell_t"], -dm.arrays.get("shell_offset", np.zeros(m)) * dm.arrays["shell_t"]
    mat, lay = dm.arrays["shell_mat"], dm.arrays["shell_layup"]
    layups = dm.info.get("layups", [])
    A, B, D = np.zeros((m, 3, 3)), np.zeros((m, 3, 3)), np.zeros((m, 3, 3))
    C = np.zeros((m, 3, 3))
    Gt = np.zeros(m)
    ref = np.full((m, 3), np.nan)
    plain = lay < 0
    for mi in np.unique(mat[plain]):
        sel = plain & (mat == mi)
        E, nu = _elastic(dm.Ctab[mi])
        Cm = SH.plane_stress([E], [nu])[0]
        C[sel] = Cm
        A[sel] = t[sel, None, None] * Cm
        D[sel] = t[sel, None, None] ** 3 / 12 * Cm
        Gt[sel] = E / (2 * (1 + nu)) * t[sel]
    if (~plain).any():
        from feab.kernel import laminate as lm
        for li, L in enumerate(layups):
            sel = lay == li
            if not sel.any():
                continue
            Qs = [lm.reduced_stiffness(p["E1"], p["E2"], p["nu12"], p["G12"]) for p in L["plies"]]
            abd = lm.abd(Qs, [p["thickness"] for p in L["plies"]], [p["angle"] for p in L["plies"]])
            A[sel], B[sel], D[sel] = abd[:3, :3], abd[:3, 3:], abd[3:, 3:]
            Gt[sel] = abd[2, 2]
            ref[sel] = L["e1"]
    ABD = SH.section_ABD(A, B, D, z_m)
    rho_t = dm.arrays["shell_rho"] * t
    rot = rho_t * t ** 2 / 12 + rho_t * z_m ** 2
    return ABD, Gt, ref, rho_t, rot, C, z_m


def _shell_K(dm):
    """(element K (m, 36, 36), axes (m, 5, 3, 3), sections) of the shell elements."""
    X6 = dm.nodes[dm.arrays["shell_tris"]]
    ABD, Gt, ref, rho_t, rot, C, z_m = _shell_sections(dm)
    K = np.zeros((len(X6), 36, 36))
    axes = np.zeros((len(X6), 5, 3, 3))
    has_ref = ~np.isnan(ref[:, 0])
    for sel, r in ((~has_ref, None), (has_ref, ref[has_ref])):
        if sel.any():
            K[sel], axes[sel] = SH.element_K(X6[sel], ABD[sel], Gt[sel], r)
    return K, axes, (ABD, Gt, rho_t, rot, C, z_m)


def _beam_elements(dm):
    """The frame elements of the own solver: two per quadratic chain element, one per truss member: an `F.Elements`, the
    member of each and the release flags (n, 12)."""
    bm = dm.info["beams"]
    els, own = dm.arrays["beam_elements"], dm.arrays["beam_member"]
    rows = []
    first_of = {int(o): k for k, o in reversed(list(enumerate(own)))}     # the first and last element of every member
    last_of = {int(o): k for k, o in enumerate(own)}
    for k, e in enumerate(els):
        m = bm["members"][own[k]]
        first, last = k == first_of[int(own[k])], k == last_of[int(own[k])]
        R0 = dm.arrays["beam_axes"][k]
        for h, (a, b) in enumerate(((e[0], e[1]), (e[1], e[2]))):
            d = dm.nodes[b] - dm.nodes[a]
            R = F.member_axes(d, R0[2], 0.0, 0.0)                      # z of the element axes (with the section angle)
            rel = np.zeros(12, bool)
            if first and h == 0:
                rel[:6] = [c in m.get("release_start", []) for c in F.END_FORCES]
            if last and h == 1:
                rel[6:] = [c in m.get("release_end", []) for c in F.END_FORCES]
            rows.append((own[k], int(a), int(b), float(np.linalg.norm(d)), R, m, rel, False))
    for t, mi in enumerate(dm.arrays.get("beam_truss_member", [])):
        m = bm["members"][mi]
        a, b = (int(v) for v in dm.arrays["beam_trusses"][t])
        d = dm.nodes[b] - dm.nodes[a]
        rel = np.zeros(12, bool)
        rel[[4, 5, 10, 11]] = True                                      # hinged ends, no torsion (J = 0)
        rows.append((mi, a, b, float(np.linalg.norm(d)), F.member_axes(d, None, 0.0, 0.0), m, rel, True))
    if not rows:
        return None
    mem = [r[0] for r in rows]
    col = lambda key: np.array([r[5][key] for r in rows], float)      # noqa: E731
    J = np.where([r[7] for r in rows], 0.0, col("J"))
    el = F.Elements([bm["members"][i]["name"] for i in mem], np.array([r[1] for r in rows]), np.array([r[2] for r in rows]),
                    np.array([r[3] for r in rows]), np.array([r[4] for r in rows]), np.zeros(len(rows)), np.array(mem),
                    col("E"), col("G"), col("rho"), np.zeros(len(rows)), col("A"), col("Iy"), col("Iz"), J, col("Asy"),
                    col("Asz"), np.array([r[6] for r in rows]))
    return el


def _beam_matrices(el):
    """Condensed local stiffness, the condensation P and the global K and M (n, 12, 12) of the frame elements."""
    K = F.beam_k(el.L, el.E, el.G, el.A, el.Iy, el.Iz, el.J, el.Asy, el.Asz)
    try:
        P, _ = F.condensation(K, el.rel, el.member)
    except F.FrameError as e:
        raise DiscretizationError(str(e)) from None
    Kc = P.transpose(0, 2, 1) @ K @ P
    M = F.beam_m(el)
    Mc = P.transpose(0, 2, 1) @ M @ P
    return K, P, F.to_global(el.R, Kc), F.to_global(el.R, Mc)


# ------------------------------------------------------------------------------------------------ assembly
def _coo(blocks: np.ndarray, dofs: np.ndarray, n: int) -> sp.csr_matrix:
    k = blocks.shape[1]
    rows = np.repeat(dofs, k, axis=1).ravel()
    cols = np.tile(dofs, (1, k)).ravel()
    return sp.coo_matrix((blocks.ravel(), (rows, cols)), shape=(n, n)).tocsr()


def _solid_embed(dm, n6: int, data_fn) -> sp.csr_matrix:
    """A 3-DOF matrix of the tet10 (upper CSR of `feab.kernel.assembly`, full storage made here) on the translations."""
    from feab.kernel.assembly import assemble
    nn = len(dm.nodes)
    free, indptr, indices, data, _ = assemble(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, np.zeros(3 * nn, bool), np.zeros(3 * nn))
    data = data_fn(free, indptr, indices, data)
    U = sp.csr_matrix((data, indices, indptr), shape=(3 * nn, 3 * nn))     # no DOF fixed: the free numbering is the identity
    full = (U + U.T - sp.diags(U.diagonal())).tocsr()
    full.sort_indices()
    # DOF d -> 6 (d // 3) + d % 3 is increasing: the rows and the sorted columns of the CSR keep their order
    rows6 = np.arange(3 * nn) + 3 * (np.arange(3 * nn) // 3)
    counts = np.zeros(n6, np.int64)
    counts[rows6] = np.diff(full.indptr)
    ind = full.indices.astype(np.int64)
    return sp.csr_matrix((full.data, ind + 3 * (ind // 3), np.concatenate([[0], np.cumsum(counts)])), shape=(n6, n6))


def system(dm, mass: bool = False) -> dict:
    """Global K (and M) in global DOFs (6 per node) and the element data for the results."""
    n = len(dm.nodes)
    n6 = 6 * n
    out: dict = {}
    tris = dm.arrays["shell_tris"]
    Ks, axes, sec = _shell_K(dm)
    sdofs = (6 * tris[:, :, None] + np.arange(6)[None, None, :]).reshape(len(tris), 36)
    K = _coo(Ks, sdofs, n6)
    out.update(shell_axes=axes, shell_sec=sec)
    M = None
    if mass:
        Ms = SH.element_mass(dm.nodes[tris], sec[2], sec[3])
        m = np.zeros(n6)
        np.add.at(m, sdofs.ravel(), Ms.reshape(len(tris), 36).ravel())
        M = sp.diags(m).tocsr()
    if len(dm.tets):
        K = K + _solid_embed(dm, n6, lambda f, ip, ix, d: d)
        if mass:
            from feab.kernel.mass import consistent
            M = M + _solid_embed(dm, n6, lambda f, ip, ix, d: consistent(dm.nodes, dm.tets, dm.density, 3, f, ip, ix))
    el = _beam_elements(dm) if "beams" in dm.info else None
    if el is not None:
        Kl, P, Kg, Mg = _beam_matrices(el)
        bdofs = np.concatenate([6 * el.a[:, None] + np.arange(6), 6 * el.b[:, None] + np.arange(6)], axis=1)
        K = K + _coo(Kg, bdofs, n6)
        if mass:
            M = M + _coo(Mg, bdofs, n6)
        out.update(beam_el=el, beam_Kloc=Kl, beam_P=P, beam_dofs=bdofs)
    out.update(K=K.tocsr(), M=None if M is None else M.tocsr())
    return out


def _beam_loads(dm, out: dict) -> np.ndarray:
    """(6n, nc): the equivalent loads of the frame elements under the accelerations of the cases minus the nodal share
    the features wrote (beam_mass x a), so the members carry their own weight as element loads."""
    n6 = 6 * len(dm.nodes)
    acc = dm.arrays.get("beam_accel")
    nc = max(len(dm.case_names), 1)
    f = np.zeros((n6, nc))
    el = out.get("beam_el")
    if acc is None or el is None:
        return f
    for k in range(nc):
        a = np.asarray(acc[k], float)
        if not a.any():
            continue
        f.reshape(-1, 6, nc)[:, :3, k] -= dm.arrays["beam_mass"][:, None] * a[None, :]
        f.reshape(-1, 6, nc)[:, :3, k] -= _truss_share(dm, a)
        q = np.einsum("nij,j->ni", el.R, a) * (el.rho * el.A)[:, None]              # local load per length
        fe = F.equivalent_loads(el, q, q, np.zeros(el.n), np.zeros(el.n), np.zeros(el.n))
        fe = np.einsum("nji,nj->ni", out["beam_P"], fe)                             # condensed: P^T f
        fg = np.einsum("nkp,nik->nip", el.R, fe.reshape(-1, 4, 3)).reshape(-1, 12)
        np.add.at(f[:, k], out["beam_dofs"].ravel(), fg.ravel())
    return f


def _offset_moments(dm, F: np.ndarray) -> np.ndarray:
    """(6n, nc): the moments that move the nodal forces of the shell nodes from the mesh surface (the DOFs) to the
    mid-surface, where FEAB applies them (as CalculiX, the expanded shell): (x_mid - x) x F, x_mid - x = -offset t n (the
    mean over the elements at the node)."""
    from feab.analyses._shell import node_normals
    from feab.backends.calculix.shell import node_mean
    tris = dm.arrays["shell_tris"]
    off = dm.arrays.get("shell_offset")
    out = np.zeros_like(F)
    if off is None or not np.any(off):
        return out
    n = len(dm.nodes)
    ot = node_mean(tris, np.repeat((off * dm.arrays["shell_t"])[:, None, None], 6, axis=1), n)[:, 0]
    nrm = np.zeros((n, 3))
    nrm[:len(dm.nodes)] = node_normals(dm.nodes, tris)
    arm = -ot[:, None] * nrm
    F6, O6 = F.reshape(n, 6, -1), out.reshape(n, 6, -1)
    O6[:, 3:] = np.cross(arm[:, :, None], F6[:, :3], axisa=1, axisb=1, axisc=1)
    return out


def _truss_share(dm, a: np.ndarray) -> np.ndarray:
    """(n, 3) the nodal forces rho A L / 2 a of the truss members that the features wrote (taken back: element loads)."""
    out = np.zeros((len(dm.nodes), 3))
    for t, mi in enumerate(dm.arrays.get("beam_truss_member", [])):
        m = dm.info["beams"]["members"][mi]
        for node in dm.arrays["beam_trusses"][t]:
            out[node] += m["rho"] * m["A"] * m["length"] / 2 * a
    return out


def _thermal_NM(dm, sec) -> np.ndarray:
    """(m, 6) section forces and moments per kelvin of the hindered expansion of every shell element (element axes, about the
    mesh surface): N_T = int C alpha dz (1 1 0), M_T = int C alpha z dz (1 1 0), one temperature through the thickness."""
    from feab.kernel import laminate as lm
    C, z_m = sec[4], sec[5]
    t, lay, al = dm.arrays["shell_t"], dm.arrays["shell_layup"], dm.arrays["alpha"]
    A, B = np.zeros_like(C), np.zeros_like(C)
    plain = lay < 0
    A[plain] = (al[dm.arrays["shell_mat"][plain]] * t[plain])[:, None, None] * C[plain]
    for li, L in enumerate(dm.info.get("layups", [])):
        ps = L["plies"]
        abd = lm.abd([p["alpha"] * lm.reduced_stiffness(p["E1"], p["E2"], p["nu12"], p["G12"]) for p in ps],
                     [p["thickness"] for p in ps], [p["angle"] for p in ps])
        A[lay == li], B[lay == li] = abd[:3, :3], abd[:3, 3:]
    B = B + z_m[:, None, None] * A
    return np.concatenate([A[:, :, 0] + A[:, :, 1], B[:, :, 0] + B[:, :, 1]], axis=1)


def _thermal_loads(dm, s) -> np.ndarray:
    """(6n, nc) nodal loads of the hindered thermal expansion of the shells and the solids (0 without temperatures)."""
    n = len(dm.nodes)
    out = np.zeros((6 * n, dm.F.shape[1]))
    dT = dm.arrays.get("dT")
    if dT is None:
        return out
    tris = dm.arrays["shell_tris"]
    fe = SH.thermal_load(dm.nodes[tris], _thermal_NM(dm, s["shell_sec"]), dT[tris], s["shell_axes"])
    dofs = (6 * tris[:, :, None] + np.arange(6)[None, None, :]).ravel()
    for k in range(out.shape[1]):
        out[:, k] = np.bincount(dofs, fe[:, :, k].ravel(), minlength=6 * n)
    if len(dm.tets):
        from feab.kernel.assembly import thermal_forces
        f3 = thermal_forces(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, dm.arrays["alpha"], dT)
        out.reshape(n, 6, -1)[:, :3] += f3.reshape(n, 3, -1)
    return out


# ------------------------------------------------------------------------------------------------ constraints
def _frames(dm) -> sp.csr_matrix:
    """Q (6n, 6n): global DOFs = Q local DOFs (block per node of the node axes `shell_frames`)."""
    n = len(dm.nodes)
    T = dm.arrays.get("shell_frames")
    blocks = np.zeros((n, 2, 3, 3))
    blocks[:] = np.eye(3)
    if T is not None:
        blocks[:, 0] = blocks[:, 1] = T
    data, rows, cols = [], [], []
    for g in range(2):
        r = 6 * np.arange(n)[:, None, None] + 3 * g + np.arange(3)[None, :, None]
        c = 6 * np.arange(n)[:, None, None] + 3 * g + np.arange(3)[None, None, :]
        rows.append(np.broadcast_to(r, (n, 3, 3)).ravel())
        cols.append(np.broadcast_to(c, (n, 3, 3)).ravel())
        data.append(blocks[:, g].ravel())
    return sp.coo_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))), shape=(6 * n, 6 * n)).tocsr()


def _joint_rows(dm, nodes_rot: np.ndarray) -> tuple[np.ndarray, sp.csr_matrix]:
    """The rigid joint: the nodes with rotations that are nodes of the tet10 and the rows (3 k, 6n) of theta = 1/2 curl u
    of the solid at them (mean of the tet10 at the node), in global DOFs."""
    from feab.kernel.elements import tet10_dN
    tets = dm.tets
    if not len(tets):
        return np.zeros(0, np.int64), sp.csr_matrix((0, 6 * len(dm.nodes)))
    on_tet = np.zeros(len(dm.nodes), bool)
    on_tet[np.unique(tets)] = True
    joint = np.nonzero(on_tet & nodes_rot)[0]
    if not len(joint):
        return joint, sp.csr_matrix((0, 6 * len(dm.nodes)))
    nat = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.5, 0, 0], [0.5, 0.5, 0], [0, 0.5, 0], [0, 0, 0.5],
                    [0.5, 0, 0.5], [0, 0.5, 0.5]], float)                   # FEAB tet10 nodes (r, s, t)
    dNs = np.stack([np.asarray(tet10_dN(*p), float) for p in nat])         # (10, 3, 10)
    where = np.full(len(dm.nodes), -1, np.int64)
    where[joint] = np.arange(len(joint))
    e, a = np.nonzero(where[tets] >= 0)                                    # every (element, local node) at a joint node
    k = where[tets[e, a]]
    D = dNs[a]                                                             # (q, 3, 10)
    Jm = D @ dm.nodes[tets[e]]                                             # (q, 3, 3) d X / d (r s t)
    G = np.linalg.solve(Jm, D)                                             # (q, 3, 10) d N / d X
    cnt = np.bincount(k, minlength=len(joint)).astype(float)
    w = 0.5 / cnt[k]
    # theta = 1/2 curl u: tx = 1/2 (du_z/dy - du_y/dz), ty = 1/2 (du_x/dz - du_z/dx), tz = 1/2 (du_y/dx - du_x/dy)
    rows, cols, vals = [], [], []
    for comp, (i, j, gi, gj) in enumerate(((2, 1, 1, 2), (0, 2, 2, 0), (1, 0, 0, 1))):
        r = np.broadcast_to((3 * k + comp)[:, None], (len(k), 10))
        rows += [r, r]
        cols += [6 * tets[e] + i, 6 * tets[e] + j]
        vals += [w[:, None] * G[:, gi], -w[:, None] * G[:, gj]]
    rows, cols, vals = (np.concatenate([x.ravel() for x in v]) for v in (rows, cols, vals))
    return joint, sp.coo_matrix((vals, (rows, cols)), shape=(3 * len(joint), 6 * len(dm.nodes))).tocsr()


def reduction(dm, K: sp.csr_matrix) -> dict:
    """The map of the unknowns: u_local = T u_r + u_p (fixed DOFs at their values, slaves of the rigid joint), with
    u_global = Q u_local; Kl = Q^T K Q."""
    n6 = K.shape[0]
    Q = _frames(dm)
    fixed = np.asarray(dm.fixed, bool).copy()
    g = np.asarray(dm.g, float).copy()
    Kl = K.tocsr() if dm.arrays.get("shell_frames") is None else (Q.T @ K @ Q).tocsr()   # K in the node axes (Q = I: K)
    diag = np.abs(Kl.diagonal())
    rot_dofs = (6 * np.arange(n6 // 6)[:, None] + np.arange(3, 6)[None, :]).ravel()
    unused = np.zeros(n6, bool)
    unused[rot_dofs] = diag[rot_dofs] <= 1e-12 * max(diag.max(initial=0.0), 1e-300)   # nodes without rotation
    fixed |= unused
    has_rot = ~unused.reshape(-1, 6)[:, 3:].all(axis=1)
    slave = np.zeros(n6, bool)
    Cl = None
    joint = np.zeros(0, np.int64)
    if dm.info.get("settings", {}).get("joint") == "rigid":
        joint, Cg = _joint_rows(dm, has_rot)
        keep = ~fixed.reshape(-1, 6)[joint, 3:].any(axis=1)                 # a held rotation keeps its support
        joint = joint[keep]
        rows = (3 * np.nonzero(keep)[0][:, None] + np.arange(3)).ravel()
        Cg = Cg[rows]
        if len(joint):
            T = dm.arrays.get("shell_frames")
            Tj = np.eye(3)[None].repeat(len(joint), 0) if T is None else T[joint]
            nj = len(joint)
            Bt = sp.bsr_matrix((Tj.transpose(0, 2, 1), np.arange(nj), np.arange(nj + 1)), shape=(3 * nj, 3 * nj))
            Cl = (Bt.tocsr() @ Cg @ Q).tocsr()                             # local slave rotations from local DOFs
            slave[(6 * joint[:, None] + np.arange(3, 6)).ravel()] = True
    kept = ~fixed & ~slave
    idx = np.full(n6, -1, np.int64)
    idx[kept] = np.arange(kept.sum())
    up = np.where(fixed, g, 0.0)
    eye = sp.coo_matrix((np.ones(kept.sum()), (np.nonzero(kept)[0], np.arange(kept.sum()))), shape=(n6, kept.sum())).tocsr()
    T = eye
    if Cl is not None:
        sl = np.nonzero(slave)[0]
        if (Cl[:, slave]).nnz:
            raise DiscretizationError("rigid joint: a solid node of a joint is a joint node itself (chained constraints)")
        up[sl] = Cl @ up
        Ck = Cl[:, kept].tocoo()
        T = (eye + sp.coo_matrix((Ck.data, (sl[Ck.row], Ck.col)), shape=(n6, kept.sum()))).tocsr()
    return {"Q": Q, "T": T, "Kl": Kl, "u_p": up, "fixed": fixed, "kept": kept, "slave": slave, "joint_nodes": joint, "unused": unused}


def _upper(A: sp.csr_matrix):
    U = sp.triu(A, format="csr")
    U.sort_indices()
    return U


def _common_pattern(n: int, mats) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    """One upper CSR pattern (indptr, indices) of several symmetric matrices and the data of each on it (zeros where a
    matrix has no entry): the eigen driver takes K and M on one pattern."""
    ups = []
    for A in mats:
        A = sp.csr_matrix(A)
        A.sum_duplicates()                                           # one entry per position (sorted rows: sorted keys)
        ups.append(sp.triu(A, format="coo"))
    allk = np.concatenate([u.row.astype(np.int64) * n + u.col for u in ups])
    order = np.argsort(allk, kind="stable")                         # sorted runs: a merge
    sk = allk[order]
    new = np.concatenate([[True], sk[1:] != sk[:-1]]) if len(sk) else np.zeros(0, bool)
    keys = sk[new]
    slot = np.empty(len(allk), np.int64)
    slot[order] = np.cumsum(new) - 1                                # the place of every entry in the common pattern
    rows, cols = keys // n, keys % n
    data, at = [], 0
    for u in ups:
        d = np.zeros(len(keys))
        d[slot[at:at + u.nnz]] = u.data
        at += u.nnz
        data.append(d)
    indptr = np.concatenate([[0], np.cumsum(np.bincount(rows, minlength=n))]).astype(np.int64)
    return indptr, cols.astype(np.int64), data


# ------------------------------------------------------------------------------------------------ static
def _with_combinations(dm):
    """(the model with its load combinations as further cases, the factors W (cases, combinations)): stresses, ply failure,
    reactions and member forces of a combination then come from the superposed displacements like those of a case."""
    from feab.model import Combination
    from feab.post.combinations import matrix
    combos = [Combination(**c) for c in dm.info["combinations"]]
    W = matrix(combos, list(dm.case_names))
    arrays = dict(dm.arrays)
    if arrays.get("dT") is not None:
        arrays["dT"] = np.hstack([arrays["dT"], arrays["dT"] @ W])
    if arrays.get("beam_accel") is not None:
        arrays["beam_accel"] = np.vstack([arrays["beam_accel"], W.T @ np.asarray(arrays["beam_accel"], float)])
    return dc.replace(dm, F=np.hstack([dm.F, dm.F @ W]), case_names=[*dm.case_names, *(c.name for c in combos)], arrays=arrays), W


def solve_static(dm, budget_gb=None):
    from feab.analyses.shell_static import ShellStaticResults
    from feab.kernel.solver import Factorization, SolverError
    from feab.post import EquilibriumError, equilibrium_tol
    t0 = time.perf_counter()
    dT = dm.arrays.get("dT")
    if not len(dm.case_names) or not (np.abs(dm.F).any() or np.abs(dm.g).any() or (dT is not None and np.any(dT))):
        raise DiscretizationError("shell_static needs a load case with a load, a temperature or a prescribed displacement")
    s = system(dm)
    K = s["K"]
    Fg = dm.F + _beam_loads(dm, s) + _offset_moments(dm, dm.F) + _thermal_loads(dm, s)
    r = reduction(dm, K)
    Q, T = r["Q"], r["T"]
    Kl = r["Kl"]
    Fl = Q.T @ Fg
    Kr = (T.T @ Kl @ T).tocsr()
    rhs = T.T @ (Fl - (Kl @ r["u_p"])[:, None])
    if Kr.shape[0] == 0:
        raise DiscretizationError("no free DOF")
    U = _upper(Kr)
    try:
        fac = Factorization(Kr.shape[0], U.indptr, U.indices, U.data, budget_gb=budget_gb)
    except SolverError as e:
        raise EquilibriumError(f"the model is a mechanism or a free body ({e}): a shell joined to a solid along a line is a "
                               "hinge with the joint 'hinge' (try joint 'rigid'), a member with released ends may turn "
                               "freely") from None
    ur, sinfo = fac.solve(np.ascontiguousarray(rhs))
    ul = T @ ur + r["u_p"][:, None]
    if dm.info.get("combinations"):                                         # superposed before the results are made of them
        dm, W = _with_combinations(dm)
        ul, Fl, Fg = (np.hstack([a, a @ W]) for a in (ul, Fl, Fg))
        dT = dm.arrays.get("dT")
    ug = Q @ ul
    n, nc = len(dm.nodes), Fg.shape[1]
    Rl = Kl @ ul - Fl                                                      # in the node axes
    Rl[~r["fixed"]] = 0.0
    Rl[r["unused"]] = 0.0
    Rg = (Q @ Rl).reshape(n, 6, nc)
    scale = float(np.abs(Fg).sum(axis=0).max() + np.abs(Rg).sum(axis=(0, 1)).max()) + 1e-300
    resid = np.abs(T.T @ (Kl @ ul - Fl)).max(axis=0) / scale
    U6 = ug.reshape(n, 6, nc)
    reactions, balance, moments = {}, {}, {}
    owner = np.full(n, -1)                              # a node held by two supports counts for the first
    sup_nodes = {}
    for i, (lab, dofs) in enumerate(dm.support_dofs.items()):
        nodes = np.unique(np.asarray(dofs, np.int64) // 6)
        sup_nodes[lab] = nodes[owner[nodes] < 0]
        owner[sup_nodes[lab]] = i
    for k, name in enumerate(dm.case_names):
        out = {}
        for lab, nodes in sup_nodes.items():
            Rn = Rg[nodes, :, k]
            m = (np.cross(dm.nodes[nodes], Rn[:, :3]) + Rn[:, 3:]).sum(axis=0)
            out[lab] = [float(v) for v in np.concatenate([Rn[:, :3].sum(axis=0), m])]
        reactions[name] = out
        F6 = Fg.reshape(n, 6, nc)[:, :, k]
        fsum = F6[:, :3].sum(axis=0) + Rg[:, :3, k].sum(axis=0)
        msum = (np.cross(dm.nodes, F6[:, :3] + Rg[:, :3, k]) + F6[:, 3:] + Rg[:, 3:, k]).sum(axis=0)
        size = float(np.ptp(dm.nodes, axis=0).max()) or 1.0
        balance[name] = max(float(resid[k]), float(np.linalg.norm(fsum)) / scale)
        moments[name] = {"force_residual_N": [float(c) for c in fsum], "moment_residual_Nmm": [float(c) for c in msum],
                         "moment_imbalance": float(np.linalg.norm(msum) / (scale * size))}
    worst = max(balance.values())
    if worst > max(equilibrium_tol(dm), RES_TOL):
        raise EquilibriumError(f"equilibrium check failed: imbalance {worst:.2e} (limit {equilibrium_tol(dm):.0e}); the model may "
                               "be a mechanism under this load (a shell joined to a solid along a line is a hinge with the "
                               "joint 'hinge')")
    St, Sm, Sb, nrm = _shell_stresses(dm, s, ug)
    rot = U6[:, 3:].copy()
    shell_nodes = np.unique(dm.arrays["shell_tris"])
    proj = np.einsum("ni,nik->nk", nrm[shell_nodes], rot[shell_nodes])
    rot[shell_nodes] -= nrm[shell_nodes][:, :, None] * proj[:, None, :]        # about the in-plane axes (no drilling)
    if len(dm.tets):
        from feab.kernel.recovery import recover
        U3 = U6[:, :3].reshape(3 * n, nc)
        Ssol, _ = recover(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, np.ascontiguousarray(U3),
                          **({} if dT is None else {"alpha": dm.arrays["alpha"], "dT": dT}))
        solid_only = np.setdiff1d(np.unique(dm.tets), shell_nodes)
        for A_ in (St, Sm, Sb):
            A_[solid_only] = Ssol[solid_only]
    beam_forces = _beam_forces(dm, s, ug, Fg) if "beam_el" in s else None
    lam = _laminate(dm, s, ug) if "layups" in dm.info else None
    info = {"backend": "feab", "solver": "own mixed model (feab.analyses._mixed)", "balance": moments, **dm.info,
            "times_s": {"total": round(time.perf_counter() - t0, 3)}, "unknowns": int(Kr.shape[0]),
            "joint": dm.info.get("settings", {}).get("joint", "hinge"), "rigid_joint_nodes": int(len(r["joint_nodes"])),
            **({"beam_forces": _force_summary(beam_forces)} if beam_forces else {}), **({"laminate": lam} if lam else {}),
            "solve": sinfo,
            "note": "own shell element (membrane LST on the corner plane, DKT facets, drilling penalty), tet10, exact "
                    "Timoshenko frame elements; stresses at the nodes as the mean of the facet corners"}
    vm = np.maximum(von_mises(St), von_mises(Sb))
    return ShellStaticResults(list(dm.case_names), U6[:, :3].copy(), Sm, vm, reactions, balance, info, None, St, Sb, rot, nrm,
                              beam_forces)


def _shell_stresses(dm, s, ug):
    """Stresses (n, 6, nc) at the top (+t/2 from the mid-surface, side of the element normal), mid and bottom of the shell
    nodes (global axes, the mean of the facet corners at a node) and the node normals."""
    from feab.analyses._shell import node_normals
    tris = dm.arrays["shell_tris"]
    n, nc = len(dm.nodes), ug.shape[1]
    X6 = dm.nodes[tris]
    axes = s["shell_axes"]
    ABD, _, _, _, C, z_m = s["shell_sec"]
    t = dm.arrays["shell_t"]
    lay = dm.arrays["shell_layup"]
    Qtop, Qbot = _layup_faces(dm)
    dT = dm.arrays.get("dT")                                                   # minus the free thermal strain alpha dT (1 1 0)
    if dT is not None:
        lps = [L["plies"] for L in dm.info.get("layups", [])]
        a_plain = np.where(lay < 0, dm.arrays["alpha"][np.maximum(dm.arrays["shell_mat"], 0)] if len(dm.arrays["alpha"]) else 0.0, 0.0)
        a_top = np.where(lay < 0, a_plain, np.array([p[-1]["alpha"] for p in lps] or [0.0])[np.maximum(lay, 0)])
        a_bot = np.where(lay < 0, a_plain, np.array([p[0]["alpha"] for p in lps] or [0.0])[np.maximum(lay, 0)])
    dofs = (6 * tris[:, :, None] + np.arange(6)[None, None, :]).reshape(len(tris), 36)
    out = [np.zeros((n, 6, nc)) for _ in range(3)]
    corners = tris[:, SH.TRI6_SUB].transpose(1, 0, 2).ravel()                  # the facet corners, facet by facet
    cnt = np.bincount(corners, minlength=n).astype(float)
    for k in range(nc):
        eps, kap = SH.element_strains(X6, ug[dofs, k], axes)                  # (m, 4, 3, 3)
        for which, z in enumerate((z_m + t / 2, z_m, z_m - t / 2)):
            e = eps + z[:, None, None, None] * kap
            if dT is not None:
                a = (a_top, 0.5 * (a_top + a_bot), a_bot)[which]
                e = e - (a[:, None, None] * dT[tris[:, SH.TRI6_SUB], k])[..., None] * np.array([1.0, 1.0, 0.0])
            Cz = np.where((lay >= 0)[:, None, None], Qtop if which == 0 else (Qbot if which == 2 else Qtop), C)
            if which == 1:
                Cz = np.where((lay >= 0)[:, None, None], 0.5 * (Qtop + Qbot), C)
            sig = np.einsum("mij,mfcj->mfci", Cz, e)                           # (m, 4, 3, 3) s11 s22 s12 in the element axes
            Rb = axes[:, 0]
            e1, e2 = Rb[:, 0], Rb[:, 1]
            tens = (sig[..., 0, None, None] * np.einsum("mi,mj->mij", e1, e1)[:, None, None]
                    + sig[..., 1, None, None] * np.einsum("mi,mj->mij", e2, e2)[:, None, None]
                    + sig[..., 2, None, None] * (np.einsum("mi,mj->mij", e1, e2) + np.einsum("mi,mj->mij", e2, e1))[:, None, None])
            voigt = tens[..., [0, 1, 2, 0, 0, 1], [0, 1, 2, 1, 2, 2]]           # xx yy zz xy xz yz
            vals = voigt.transpose(1, 0, 2, 3).reshape(-1, 6)
            for c in range(6):
                out[which][:, c, k] += np.bincount(corners, vals[:, c], minlength=n)
    for A_ in out:
        A_[cnt > 0] /= cnt[cnt > 0, None, None]
    return out[0], out[1], out[2], node_normals(dm.nodes, tris)


def _layup_faces(dm):
    """(m, 3, 3) the plane stress stiffness (in the layup axes) of the top and bottom ply of each layup element (zeros for a
    plain part)."""
    from feab.kernel import laminate as lm
    lay = dm.arrays["shell_layup"]
    top, bot = np.zeros((len(lay), 3, 3)), np.zeros((len(lay), 3, 3))
    for li, L in enumerate(dm.info.get("layups", [])):
        sel = lay == li
        ps = L["plies"]
        for out, p in ((bot, ps[0]), (top, ps[-1])):
            out[sel] = lm.q_bar(lm.reduced_stiffness(p["E1"], p["E2"], p["nu12"], p["G12"]), p["angle"])
    return top, bot


def _laminate(dm, s, ug) -> dict:
    """Ply stresses and first-ply failure as `feab.analyses._shell.laminate_results`, from the strains of the own element
    (the mean over the facet corners of an element, at the bottom and top of the laminate, in the layup axes)."""
    from feab.kernel import laminate as lm
    crit = str(dm.info.get("settings", {}).get("failure_criterion") or "tsai_wu")
    tris, lay_el = dm.arrays["shell_tris"], dm.arrays["shell_layup"]
    X6 = dm.nodes[tris]
    t, z_m = dm.arrays["shell_t"], s["shell_sec"][5]
    dofs = (6 * tris[:, :, None] + np.arange(6)[None, None, :]).reshape(len(tris), 36)
    out = {"criterion": crit, "note": "classical lamination theory, element mean of the facet corners (own solver); "
                                      "R = the load factor to the first-ply failure", "cases": {}}
    for k, name in enumerate(dm.case_names):
        eps, kap = SH.element_strains(X6, ug[dofs, k], s["shell_axes"])
        e0, ka = eps.mean(axis=(1, 2)), kap.mean(axis=(1, 2))
        parts = {}
        for li, L in enumerate(dm.info["layups"]):
            els = np.nonzero(lay_el == li)[0]
            mid = e0[els] + z_m[els, None] * ka[els]
            eb, et = mid - t[els, None] / 2 * ka[els], mid + t[els, None] / 2 * ka[els]
            plies = L["plies"]
            Qs = [lm.reduced_stiffness(p["E1"], p["E2"], p["nu12"], p["G12"]) for p in plies]
            sig = lm.ply_stresses(eb, et, Qs, [p["thickness"] for p in plies], [p["angle"] for p in plies])
            if "dT" in dm.arrays:                                  # the free thermal strain (one alpha per ply, isotropic)
                Tm = dm.arrays["dT"][tris[els], k].mean(axis=1)
                for j, p in enumerate(plies):
                    sig[:, j] -= p["alpha"] * Tm[:, None, None] * (Qs[j][:, 0] + Qs[j][:, 1])
            R = np.full(sig.shape[:3], np.inf)
            for j, p in enumerate(plies):
                if p["strengths"]:
                    R[:, j] = lm.reserve_factor(sig[:, j], p["strengths"], crit)
            rec = {"elements": int(len(els)), "plies": [{"ply": j + 1, "material": p["material"], "angle": p["angle"],
                                                         "min_reserve_factor": float(R[:, j].min()) if p["strengths"] else None,
                                                         "max_abs_stress_MPa": [float(v) for v in np.abs(sig[:, j]).max(axis=(0, 1))]}
                                                        for j, p in enumerate(plies)]}
            if np.isfinite(R).any():
                e, j, f = np.unravel_index(int(np.argmin(R)), R.shape)
                rec.update({"min_reserve_factor": float(R[e, j, f]), "element": int(els[e]), "ply": int(j) + 1,
                            "face": ("bottom", "top")[f], "stress_ply_MPa": [float(v) for v in sig[e, j, f]]})
            parts[L["part"]] = rec
        rs = [p["min_reserve_factor"] for p in parts.values() if "min_reserve_factor" in p]
        out["cases"][name] = {"parts": parts, "min_reserve_factor": min(rs) if rs else None}
    return out


def _beam_forces(dm, s, ug, Fg) -> dict:
    """{case: {member: {s, N Vy Vz T My Mz}}} at the ends of the frame elements (FEAB signs: the start = minus the end force
    on the element there), the element loads of the accelerations taken off."""
    el, Kl, P, bdofs = s["beam_el"], s["beam_Kloc"], s["beam_P"], s["beam_dofs"]
    acc = dm.arrays.get("beam_accel")
    out = {}
    names = el.member
    for k, case in enumerate(dm.case_names):
        ue = ug[bdofs, k]                                                       # (n, 12) global
        ul = np.einsum("nkp,nip->nik", el.R, ue.reshape(-1, 4, 3)).reshape(-1, 12)
        uf = np.einsum("nij,nj->ni", P, ul)
        f = np.einsum("nij,nj->ni", Kl, uf)
        if acc is not None and np.any(acc[k]):
            q = np.einsum("nij,j->ni", el.R, np.asarray(acc[k], float)) * (el.rho * el.A)[:, None]
            f -= F.equivalent_loads(el, q, q, np.zeros(el.n), np.zeros(el.n), np.zeros(el.n))
        per: dict = {}
        for i, name in enumerate(names):
            rec = per.setdefault(name, {"s": [], **{c: [] for c in F.END_FORCES}})
            s0 = rec["s"][-1] if rec["s"] else 0.0
            rec["s"] += [s0, s0 + float(el.L[i])]
            for c, cname in enumerate(F.END_FORCES):
                rec[cname] += [float(-f[i, c]), float(f[i, 6 + c])]
        out[case] = per
    return out


def _force_summary(forces: dict) -> dict:
    from feab.analyses._beams import force_summary
    return force_summary(forces)


# ------------------------------------------------------------------------------------------------ modal
def solve_modal(dm, budget_gb=None):
    from feab.analyses._eigen import modal_modes
    from feab.kernel.solver import Upper, add_warnings
    from feab.post import ModalResults
    t0 = time.perf_counter()
    want = int(dm.info.get("settings", {}).get("modes", 10))
    if want < 1:
        raise DiscretizationError("modes must be at least 1")
    s = system(dm, mass=True)
    K, M = s["K"], s["M"]
    r = reduction(dm, K)
    Q, T = r["Q"], r["T"]
    Kl, Ml = r["Kl"], M.tocsr() if dm.arrays.get("shell_frames") is None else (Q.T @ M @ Q).tocsr()
    Kr, Mr = (T.T @ Kl @ T).tocsr(), (T.T @ Ml @ T).tocsr()
    if (Mr.diagonal() <= 0).any():
        raise DiscretizationError("a free DOF has no mass (every material needs a density)")
    n = Kr.shape[0]
    indptr, indices, (dK, dM) = _common_pattern(n, (Kr, Mr))
    free_body = not (r["fixed"] & ~r["unused"]).any()
    trans = (np.nonzero(r["kept"])[0] % 6) < 3                          # the rigid-mode bound: the median K_ii / M_ii of the
    ratio = Kr.diagonal() / Mr.diagonal()                               # translations (the light rotations would lift a max)
    nn = len(dm.nodes)
    rg = np.zeros((6 * nn, 6))
    X = dm.nodes
    for j in range(3):
        rg[j::6, j] = 1.0
        e = np.zeros(3)
        e[j] = 1.0
        rg.reshape(nn, 6, 6)[:, :3, 3 + j] = np.cross(e, X)
        rg.reshape(nn, 6, 6)[:, 3 + j, 3 + j] = 1.0
    rl = Q.T @ rg
    rl[r["fixed"]] = 0.0
    modes = modal_modes(Upper(n, indptr, indices, dK), Upper(n, indptr, indices, dM), n, indptr, indices, dK, dM, want,
                        free_body=free_body, rigid_scale=float(np.median(ratio[trans])) if trans.any() else None,
                        rigid_motions=rl[r["kept"]], budget_gb=budget_gb, retries=3 if free_body else 0)
    vecs_l = T @ modes.vecs
    vecs = Q @ vecs_l
    shapes = vecs.reshape(nn, 6, -1)[:, :3]
    gamma = (vecs_l.T @ (Ml @ rl))
    total = np.einsum("ij,ij->j", rl, Ml @ rl)
    lam = modes.lam
    freq = np.where(modes.rigid, 0.0, np.sqrt(np.maximum(lam, 0.0)) / (2 * np.pi))
    info = {"backend": "feab", "solver": "own mixed model (feab.analyses._mixed)", "requested_modes": want,
            "free_body": bool(free_body), "rigid_modes": int(modes.rigid.sum()), **dm.info, "eigen": modes.info,
            "times_s": {"total": round(time.perf_counter() - t0, 3)}, "unknowns": int(n),
            "joint": dm.info.get("settings", {}).get("joint", "hinge"), "rigid_joint_nodes": int(len(r["joint_nodes"])),
            "note": "own shell element (lumped mass), tet10 (consistent mass), exact Timoshenko frame elements (consistent "
                    "mass); participation and effective masses of the free DOFs, rotations about the origin"}
    if modes.rigid.any() and not modes.rigid.all():
        low, first = modes.info["rigid_max_Hz"], float(freq[~modes.rigid].min())
        if low > 0.01 * first:
            add_warnings(info, "FEAB", [f"the rigid motions of the free shell have up to {low:.3g} Hz instead of 0 (the first "
                                        f"elastic mode: {first:.4g} Hz): the curved elements are too coarse, refine the mesh"])
    return ModalResults(freq, np.where(modes.rigid, 0.0, lam), shapes, gamma, gamma ** 2, total, modes.rigid, info,
                        rotations=vecs.reshape(nn, 6, -1)[:, 3:].copy())
