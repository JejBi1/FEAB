"""Heat conduction on tet10: conductivity and capacity matrices, film (convection) matrices, radiation to the ambient
(heat and tangent film), flux recovery.

One temperature DOF per node. Units of the kernel: mm, s, mW (= N mm / s), K: conductivity mW/(mm K), volumetric
capacity rho * cp in mW s/(mm^3 K) (= t/mm^3 * N mm/(t K)), film coefficient mW/(mm^2 K). The conversions from the
engineering units of the model (W/(m K), J/(kg K), W/(m^2 K), W) are done by the features and `feab.discrete`.

Conductivity at the 4 Gauss points (as the stiffness), capacity at 64 points (exact for straight elements); both on one
pattern of the free nodes, constraints eliminated while each element is added (rhs -= K_fc g).
"""
from __future__ import annotations

import numba as nb
import numpy as np

from feab.kernel.assembly import (ElementError, _find, add_blocks, chunks, det_jacobian, dof_pattern, element_G, free_numbering,
                                  node_pattern, owners, straight_det)
from feab.kernel.elements import (TET_DN4, TET_DN64, TET_EDGES, TET_EXTRAP, TET_MREF, TET_N64, TET_W4, TET_W64, TRI_GAUSS6, TRI_N6,
                                  TRI_W6, tri6_dN, tri6_N)


@nb.njit(parallel=True, cache=True)
def _batch_KM(nodes, tets, start, count, mat_of, Ktab, cap, with_M, DN4, w4, N64, DN64, w64, Mref, Ke_all, Me_all, dmins):
    """Conductivity and capacity matrices of the elements start .. start + count in parallel into Ke_all, Me_all[:count]."""
    for k in nb.prange(count):
        e = start + k
        X = np.empty((10, 3))
        G = np.empty((3, 10))
        KG = np.empty((3, 10))
        Ke = Ke_all[k]
        Me = Me_all[k]
        dmin = 1e300
        kt = Ktab[mat_of[e]]
        for i in range(10):
            n = tets[e, i]
            for c in range(3):
                X[i, c] = nodes[n, c]
        for i in range(10):
            for j in range(10):
                Ke[i, j] = 0.0
                Me[i, j] = 0.0
        for q in range(4):
            det = element_G(X, DN4[q], G)
            if det < dmin:
                dmin = det
            f = det * w4
            for a in range(3):
                for i in range(10):
                    KG[a, i] = kt[a, 0] * G[0, i] + kt[a, 1] * G[1, i] + kt[a, 2] * G[2, i]
            for i in range(10):
                for j in range(i, 10):
                    Ke[i, j] += (G[0, i] * KG[0, j] + G[1, i] * KG[1, j] + G[2, i] * KG[2, j]) * f
        if with_M and cap[e] != 0.0:
            ok, dj = straight_det(X)
            if ok:                                           # straight: det J = 6 V is constant, one reference matrix
                f = dj * cap[e]
                for i in range(10):
                    for j in range(i, 10):
                        Me[i, j] = Mref[i, j] * f
            else:
                for q in range(N64.shape[0]):
                    f = det_jacobian(X, DN64[q]) * w64[q] * cap[e]
                    for i in range(10):
                        for j in range(i, 10):
                            Me[i, j] += N64[q, i] * N64[q, j] * f
        for i in range(10):
            for j in range(i):
                Ke[i, j] = Ke[j, i]
                Me[i, j] = Me[j, i]
        dmins[k] = dmin


@nb.njit(parallel=True, cache=True)
def _scatter_KM(tets, start, count, with_M, free, g, indptr, indices, dK, dM, rhs_g, Ke_all, Me_all, own, nt):
    """Add the matrices of `_batch_KM` in element order; thread t writes the rows of its nodes (`assembly.owners`)."""
    for t in nb.prange(nt):
        fr = np.empty(10, np.int64)
        for k in range(count):
            e = start + k
            mine = False
            for i in range(10):
                fr[i] = free[tets[e, i]]
                mine |= own[tets[e, i]] == t
            if mine:
                _scatter_KM_rows(tets[e], fr, t, own, with_M, g, indptr, indices, dK, dM, rhs_g, Ke_all[k], Me_all[k])


@nb.njit(cache=True)
def _scatter_KM_rows(te, fr, t, own, with_M, g, indptr, indices, dK, dM, rhs_g, Ke, Me):
    for i in range(10):
        fi = fr[i]
        if fi < 0 or own[te[i]] != t:
            continue
        for j in range(10):
            fj = fr[j]
            if fj < 0:
                gv = g[te[j]]
                if gv != 0.0:
                    rhs_g[fi] -= Ke[i, j] * gv              # prescribed temperatures are constant in time: no M term
            elif fj >= fi:
                p = _find(indices, indptr[fi], indptr[fi + 1], fj)
                dK[p] += Ke[i, j]
                if with_M:
                    dM[p] += Me[i, j]


def face_mass(nodes: np.ndarray, tris: np.ndarray) -> np.ndarray:
    """(k, 6, 6) integral of N_i N_j over each tri6 face (6-point rule, exact for flat faces)."""
    from feab.kernel.integrate import face_geometry
    _, a = face_geometry(nodes, tris)
    da = np.linalg.norm(a, axis=2)                                   # (k, q) includes the weights
    return np.einsum("kq,qi,qj->kij", da, TRI_N6, TRI_N6)


class RadiationFaces:
    """Radiation to the ambient on tri6 faces: q = eps sigma (T_a^4 - T^4) into the body, T in K, at the 6 face points.

    `evaluate(T)` gives the nodal heat f_i = int N_i q dA, the heat per face and (optionally) the tangent film
    H_ij = int 4 eps sigma T^3 N_i N_j dA = -d f_i / d T_j. The same 6 points as the convection film; the integrand is
    not a polynomial of low order, so the rule is not exact on a non-uniform face temperature (a quadrature error that
    falls with the mesh). `sigma` in mW/(mm^2 K^4), `abs_zero` = 273.15 (degC -> K); the kernel does not convert units.
    """

    def __init__(self, nodes, tris, eps, T_ambient, sigma: float, abs_zero: float):
        from feab.kernel.integrate import face_geometry
        _, a = face_geometry(nodes, tris)
        self.tris = np.asarray(tris, np.int64)
        self.nn, self.z = len(nodes), float(abs_zero)
        self.da = np.linalg.norm(a, axis=2)                              # (k, q) incl. the weights
        self.es = np.asarray(eps, float) * sigma                         # (k,)
        self.Ta4 = (np.asarray(T_ambient, float) + abs_zero) ** 4        # (k,)
        # Gershgorin row bound of the tangent per unit T^3: G_i = sum_faces eps sigma sum_q da_q |N_i(q)| sum_j |N_j(q)|
        absN = np.abs(TRI_N6)
        gi = np.einsum("k,kq,qi,q->ki", self.es, self.da, absN, absN.sum(axis=1))
        self.row_bound = np.bincount(self.tris.ravel(), gi.ravel(), minlength=self.nn)
        self.T_ambient_max = float(np.max(np.asarray(T_ambient, float) + abs_zero))

    def evaluate(self, T: np.ndarray, tangent: bool = False):
        """T (n,) nodal temperatures [degC] -> (f (n,) [mW], heat per face (k,) [mW], H (k, 6, 6) | None, T at the points [K] (k, q))."""
        Tk = np.einsum("ki,qi->kq", T[self.tris], TRI_N6) + self.z
        qd = self.es[:, None] * (self.Ta4[:, None] - Tk ** 4) * self.da    # heat density times the weight
        fe = np.einsum("kq,qi->ki", qd, TRI_N6)
        f = np.bincount(self.tris.ravel(), fe.ravel(), minlength=self.nn)
        H = None
        if tangent:
            H = np.einsum("kq,qi,qj->kij", 4.0 * self.es[:, None] * Tk ** 3 * self.da, TRI_N6, TRI_N6)
        return f, qd.sum(axis=1), H, Tk

    def add_tangent(self, H, free, indptr, indices, data) -> None:
        """Add the tangent blocks to the upper CSR data of the free nodes (the blocks of prescribed nodes do not change the rhs:
        the Newton correction of a prescribed temperature is zero)."""
        add_blocks(self.tris, H, free, np.zeros(self.nn), indptr, indices, data, np.zeros(int((free >= 0).sum())))


GAP_DIVISIONS = 4                    # the slave face rule: n x n sub-triangles of the 6-point rule (non-matching meshes)


def sub_rule(n: int) -> tuple[np.ndarray, np.ndarray]:
    """Points (p, 2) and weights (p,) of the 6-point rule on each of the n^2 sub-triangles of the reference triangle."""
    pts, wts = [], []
    for i in range(n):
        for j in range(n - i):
            for a, b, c in (((i, j), (i + 1, j), (i, j + 1)),) + ((((i + 1, j), (i + 1, j + 1), (i, j + 1)),) if i + j < n - 1 else ()):
                A, B, C = (np.array(v, float) / n for v in (a, b, c))
                pts.append(A + np.outer(TRI_GAUSS6[:, 0], B - A) + np.outer(TRI_GAUSS6[:, 1], C - A))
                wts.append(TRI_W6 / n ** 2)
    return np.concatenate(pts), np.concatenate(wts)


def gap_conductance(nodes: np.ndarray, slave: np.ndarray, master: np.ndarray, h: float, divisions: int = GAP_DIVISIONS):
    """Contact conductance h (T_s - T_m) between the tri6 faces `slave` (k, 6) and `master` (m, 6): every point of the
    rule of a slave face (`sub_rule`: the master faces cut a slave face, so N_m is only piecewise smooth on it) is
    projected onto the master faces (nearest point, `feab.kernel.surface.project`); per point v = [N_s, -N_m] on its 12
    nodes (the slave face, the master face it hits) and w = h dA. The block of a point is w v v^T
    (`conductance_blocks`). Returns (conn (pk, 12), v (pk, 12), w (pk,))."""
    from feab.kernel.surface import project
    rs, wq = sub_rule(divisions)
    N = np.stack([tri6_N(r, t) for r, t in rs])                       # (q, 6)
    dN = np.stack([tri6_dN(r, t) for r, t in rs])                     # (q, 2, 6)
    X = nodes[slave]
    x = np.einsum("qi,kic->kqc", N, X)
    da = np.linalg.norm(np.cross(np.einsum("qi,kic->kqc", dN[:, 0], X), np.einsum("qi,kic->kqc", dN[:, 1], X)), axis=2) * wq
    face, Nm, _ = project(nodes, master, x.reshape(-1, 3))
    v = np.concatenate([np.tile(N, (len(slave), 1)), -Nm], axis=1)
    conn = np.concatenate([np.repeat(slave, len(N), axis=0), master[face]], axis=1)
    return conn.astype(np.int64), v, float(h) * da.ravel()


def conductance_blocks(v: np.ndarray, w: np.ndarray) -> np.ndarray:
    """(p, 12, 12) = w v v^T of the conductance points."""
    return w[:, None, None] * v[:, :, None] * v[:, None, :]


def assemble(nodes, tets, mat_of, Ktab, cap, fixed, g, film_tris=None, film_h=None, capacity=True, couple=None):
    """-> (free, indptr, indices, dK, dM | None, rhs_g). Film faces (convection) are added to K (h * int N N), `couple` =
    (conn, v, w) of `gap_conductance` (contact conductance between faces that share no element) too."""
    nn = len(nodes)
    free = free_numbering(fixed)
    pairs = None
    if couple is not None and len(couple[0]):
        a, b = np.triu_indices(couple[0].shape[1])
        ca, cb = couple[0][:, a], couple[0][:, b]
        pairs = (np.minimum(ca, cb), np.maximum(ca, cb))
    nptr, ncol = node_pattern(nn, tets, pairs)
    indptr, indices = dof_pattern(nn, nptr, ncol, free, 1)
    del nptr, ncol
    nf = int((free >= 0).sum())
    dK = np.zeros(len(indices))
    dM = np.zeros(len(indices) if capacity else 1)
    rhs_g = np.zeros(nf)
    tets64, mat64, cap = tets.astype(np.int64), mat_of.astype(np.int64), np.asarray(cap, float)
    size, parts = chunks(len(tets64))
    Ke, Me, dm = np.empty((size, 10, 10)), np.empty((size, 10, 10)), np.empty(size)
    dmin, (own, nt) = 1e300, owners(nn)
    for s, c in parts:
        _batch_KM(nodes, tets64, s, c, mat64, Ktab, cap, capacity, TET_DN4, TET_W4, TET_N64, TET_DN64, TET_W64, TET_MREF, Ke, Me, dm)
        dmin = float(np.fmin.reduce(dm[:c], initial=dmin))
        _scatter_KM(tets64, s, c, capacity, free, g, indptr, indices, dK, dM, rhs_g, Ke, Me, own, nt)
    if not dmin > 0:
        raise ElementError(f"inverted or degenerate element (smallest Jacobian {dmin:.3g})")
    if film_tris is not None and len(film_tris):
        H = face_mass(nodes, film_tris) * np.asarray(film_h, float)[:, None, None]
        add_blocks(film_tris.astype(np.int64), H, free, g, indptr, indices, dK, rhs_g)
    if pairs is not None:
        add_blocks(couple[0], conductance_blocks(couple[1], couple[2]), free, g, indptr, indices, dK, rhs_g)
    return free, indptr, indices, dK, (dM if capacity else None), rhs_g


@nb.njit(parallel=True, cache=True)
def _recover_batch(nodes, tets, start, count, mat_of, Ktab, T, DN4, w, EX, qc_all, r_all):
    """Corner fluxes qc_all (count, 4, 3, nc) and the heat terms r_all (count, 4 points, 10, nc) of a batch, in parallel."""
    nc = T.shape[1]
    for kk in nb.prange(count):
        e = start + kk
        X = np.empty((10, 3))
        G = np.empty((3, 10))
        qq = np.empty((4, 3, nc))
        kt = Ktab[mat_of[e]]
        for i in range(10):
            for c in range(3):
                X[i, c] = nodes[tets[e, i], c]
        for q in range(4):
            det = element_G(X, DN4[q], G)
            f = det * w
            for k in range(nc):
                g0 = g1 = g2 = 0.0
                for i in range(10):
                    t = T[tets[e, i], k]
                    g0 += G[0, i] * t
                    g1 += G[1, i] * t
                    g2 += G[2, i] * t
                for a in range(3):
                    qq[q, a, k] = -(kt[a, 0] * g0 + kt[a, 1] * g1 + kt[a, 2] * g2)
                for i in range(10):                              # internal heat K T = -int G^T q
                    r_all[kk, q, i, k] = (G[0, i] * qq[q, 0, k] + G[1, i] * qq[q, 1, k] + G[2, i] * qq[q, 2, k]) * f
        for c in range(4):
            for a in range(3):
                for k in range(nc):
                    s = 0.0
                    for q in range(4):
                        s += EX[c, q] * qq[q, a, k]
                    qc_all[kk, c, a, k] = s


@nb.njit(parallel=True, cache=True)
def _recover_scatter(tets, start, count, EDGES, qc_all, r_all, Q, cnt, R, own, nt):
    """Add a batch of `_recover_batch` in element order; thread t writes the values of its nodes (`assembly.owners`)."""
    nc = R.shape[1]
    for t in nb.prange(nt):
        for kk in range(count):
            e = start + kk
            qc = qc_all[kk]
            for i in range(10):
                n = tets[e, i]
                if own[n] != t:
                    continue
                for q in range(4):                           # the points in order: the sums of one thread
                    for k in range(nc):
                        R[n, k] -= r_all[kk, q, i, k]
                cnt[n] += 1
                for a in range(3):
                    for k in range(nc):
                        if i < 4:
                            Q[n, a, k] += qc[i, a, k]
                        else:
                            Q[n, a, k] += 0.5 * (qc[EDGES[i - 4, 0], a, k] + qc[EDGES[i - 4, 1], a, k])


def recover(nodes, tets, mat_of, Ktab, T: np.ndarray):
    """T (n, nc) -> nodal heat flux q = -k grad T (n, 3, nc) [mW/mm^2] and the conduction heat K T (n, nc) [mW]."""
    nn, nc = T.shape
    Q = np.zeros((nn, 3, nc))
    cnt = np.zeros(nn, np.int64)
    R = np.zeros((nn, nc))
    tets64, mat64, T = tets.astype(np.int64), mat_of.astype(np.int64), np.ascontiguousarray(T, float)
    size, parts = chunks(len(tets64), 8 * 52 * nc)
    qc, r = np.empty((size, 4, 3, nc)), np.empty((size, 4, 10, nc))
    own, nt = owners(nn)
    for s, c in parts:
        _recover_batch(nodes, tets64, s, c, mat64, Ktab, T, TET_DN4, TET_W4, TET_EXTRAP, qc, r)
        _recover_scatter(tets64, s, c, TET_EDGES, qc, r, Q, cnt, R, own, nt)
    used = cnt > 0
    Q[used] /= cnt[used, None, None]
    return Q, R
