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
                    rhs_g[fi] -= Ke[i, j] * gv              # -K_fc g; a g(t) with its M term: `transient_heat._History`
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


GAP_BESIDE = 0.01                    # a master point this far beside the slave normal (x the face size) is still over it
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


def _on_free_edge(tris: np.ndarray, face: np.ndarray, N: np.ndarray) -> np.ndarray:
    """(p,) the point N (p, 6) (shape functions) of the tri6 `face` (p,) lies on an edge or a corner of the boundary of the
    surface `tris` (an edge that one face uses)."""
    edge = np.sort(tris[:, [[1, 2], [2, 0], [0, 1]]], axis=2)                       # opposite to the corner 0, 1, 2
    _, inv, cnt = np.unique(edge.reshape(-1, 2), axis=0, return_inverse=True, return_counts=True)
    free = cnt[inv.ravel()].reshape(-1, 3) == 1                                      # (k, 3)
    corner = np.isin(tris[:, :3], np.unique(edge[free]))                             # (k, 3) a corner of the boundary
    at = N[:, :3] + 0.5 * (N[:, [3, 4, 5]] + N[:, [5, 3, 4]])                          # area coordinates of the point
    return ((at <= 1e-6) & free[face]).any(axis=1) | ((at >= 1 - 1e-6) & corner[face]).any(axis=1)


def gap_conductance(nodes: np.ndarray, slave: np.ndarray, master: np.ndarray, h: float, divisions: int = GAP_DIVISIONS):
    """Contact conductance h (T_s - T_m) between the tri6 faces `slave` (k, 6) and `master` (m, 6): every point of the
    rule of a slave face (`sub_rule`: the master faces cut a slave face, so N_m is only piecewise smooth on it) is
    projected onto the master faces (nearest point, `feab.kernel.surface.project`); per point v = [N_s, -N_m] on its 12
    nodes (the slave face, the master face it hits) and w = h dA. The block of a point is w v v^T
    (`conductance_blocks`). A point with no master face over it (its nearest point lies beside the normal of the slave
    face, on the free edge of the master) conducts nothing. Returns (conn (pk, 12), v (pk, 12), w (pk,), (coupled area, slave
    area))."""
    from feab.kernel.surface import project
    rs, wq = sub_rule(divisions)
    N = np.stack([tri6_N(r, t) for r, t in rs])                       # (q, 6)
    dN = np.stack([tri6_dN(r, t) for r, t in rs])                     # (q, 2, 6)
    X = nodes[slave]
    x = np.einsum("qi,kic->kqc", N, X)
    nrm = np.cross(np.einsum("qi,kic->kqc", dN[:, 0], X), np.einsum("qi,kic->kqc", dN[:, 1], X))
    da = np.linalg.norm(nrm, axis=2) * wq
    size = np.repeat(np.sqrt(da.sum(axis=1)), len(N))                 # of the slave face
    face, Nm, _ = project(nodes, master, x.reshape(-1, 3))
    d = np.einsum("pi,pic->pc", Nm, nodes[master[face]]) - x.reshape(-1, 3)
    n = nrm.reshape(-1, 3) / np.linalg.norm(nrm.reshape(-1, 3), axis=1, keepdims=True)
    gap = np.einsum("pc,pc->p", d, n)
    # the nearest point inside the master surface: over it (the slack is for curved faces, whose normals differ); on the free
    # edge of the master: the point can lie beside it, so only the round-off of the edge is allowed
    slack = np.where(_on_free_edge(master, face, Nm), 0.01, 0.5)
    over = np.linalg.norm(d - gap[:, None] * n, axis=1) <= GAP_BESIDE * size + slack * np.abs(gap)
    v = np.concatenate([np.tile(N, (len(slave), 1)), -Nm], axis=1)
    conn = np.concatenate([np.repeat(slave, len(N), axis=0), master[face]], axis=1)
    w = da.ravel()
    return conn.astype(np.int64, order="C")[over], v[over], float(h) * w[over], (float(w[over].sum()), float(w.sum()))


def conductance_blocks(v: np.ndarray, w: np.ndarray) -> np.ndarray:
    """(p, 12, 12) = w v v^T of the conductance points."""
    return w[:, None, None] * v[:, :, None] * v[:, None, :]


class ShellHeat:
    """Heat conduction in thin parts (shells) on tri6 faces: one temperature through the thickness, in-plane conduction.

    K_ij = int grad_s N_i . kt grad_s N_j dA (6-point rule, `kt` (m, 3, 3) = the conductivity tensor times the thickness [mW/K],
    of a layup the sum over its plies; grad_s = the gradient in the surface), M_ij = c int N_i N_j dA with c (m,) = rho cp t
    [mW s/(mm^2 K)]. `t` (m,) = the thickness, for the flux per section area."""

    def __init__(self, nodes, tris, kt, cap, t):
        self.nodes, self.tris = nodes, np.asarray(tris, np.int64)
        self.kt, self.cap, self.t = np.asarray(kt, float), np.asarray(cap, float), np.asarray(t, float)
        G, da = self._gradients(TRI_GAUSS6)
        self.K = np.einsum("kq,kqic,kcd,kqjd->kij", da * TRI_W6, G, self.kt, G, optimize=True)
        self.M = face_mass(nodes, self.tris) * self.cap[:, None, None]

    def _gradients(self, rs):
        """Surface gradients (k, q, 6, 3) of the shape functions at the points rs (q, 2) and |x_r x x_s| (k, q)."""
        dN = np.stack([tri6_dN(r, s) for r, s in rs])                     # (q, 2, 6)
        A = np.einsum("qai,kic->kqac", dN, self.nodes[self.tris])         # the tangents x_r, x_s
        g = np.einsum("kqac,kqbc->kqab", A, A)
        det = g[..., 0, 0] * g[..., 1, 1] - g[..., 0, 1] ** 2
        if not (det > 0).all():
            raise ElementError("degenerate shell element (zero area)")
        return np.einsum("qai,kqab,kqbc->kqic", dN, np.linalg.inv(g), A, optimize=True), np.sqrt(det)

    def select(self, mask) -> "ShellHeat":
        out = object.__new__(ShellHeat)
        out.nodes = self.nodes
        for k in ("tris", "kt", "cap", "t", "K", "M"):
            setattr(out, k, getattr(self, k)[mask])
        return out

    def lumped(self) -> np.ndarray:
        """HRZ lumped capacity (n,): the diagonal of the consistent one scaled to the capacity of the element."""
        d = np.einsum("kii->ki", self.M)
        d = d * (self.M.sum(axis=(1, 2)) / np.maximum(d.sum(axis=1), 1e-300))[:, None]
        return np.bincount(self.tris.ravel(), d.ravel(), minlength=len(self.nodes))

    def flux(self, T: np.ndarray) -> np.ndarray:
        """(k, 6, 3, nc) heat flux per section area at the nodes of every element (linear from three inner points)."""
        rs = np.array([[1, 1], [4, 1], [1, 4]]) / 6.0
        G, _ = self._gradients(rs)
        q = -np.einsum("kcd,kqid,kin->kqcn", self.kt / self.t[:, None, None], G, T[self.tris], optimize=True)
        corner = np.array([[5, -1, -1], [-1, 5, -1], [-1, -1, 5]]) / 3.0
        ex = np.vstack([corner, 0.5 * (corner[[0, 1, 2]] + corner[[1, 2, 0]])])
        return np.einsum("iq,kqcn->kicn", ex, q)

    def heat(self, T: np.ndarray) -> np.ndarray:
        """K T (n, nc)."""
        r = np.einsum("kij,kjn->kin", self.K, T[self.tris])
        return np.stack([np.bincount(self.tris.ravel(), r[..., c].ravel(), minlength=len(T)) for c in range(T.shape[1])], axis=1)


def _pairs(conn):
    a, b = np.triu_indices(conn.shape[1])
    ca, cb = conn[:, a].ravel(), conn[:, b].ravel()
    return np.minimum(ca, cb), np.maximum(ca, cb)


def assemble(nodes, tets, mat_of, Ktab, cap, fixed, g, film_tris=None, film_h=None, capacity=True, couple=None,
             shell: ShellHeat | None = None):
    """-> (free, indptr, indices, dK, dM | None, rhs_g). Film faces (convection) are added to K (h * int N N), `couple` =
    (conn, v, w) of `gap_conductance` (contact conductance between faces that share no element) and `shell` (thin parts)
    too."""
    nn = len(nodes)
    free = free_numbering(fixed)
    extra = [_pairs(couple[0])] if couple is not None and len(couple[0]) else []
    coupled = bool(extra)
    if shell is not None:
        extra.append(_pairs(shell.tris))
    pairs = tuple(np.concatenate([e[i] for e in extra]) for i in range(2)) if extra else None
    nptr, ncol = node_pattern(nn, tets, pairs)
    indptr, indices = dof_pattern(nn, nptr, ncol, free, 1)
    del nptr, ncol
    nf = int((free >= 0).sum())
    dK = np.zeros(len(indices))
    dM = np.zeros(len(indices) if capacity else 1)
    rhs_g = np.zeros(nf)
    tets64, mat64, cap = tets.astype(np.int64, order="C"), mat_of.astype(np.int64), np.asarray(cap, float)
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
        add_blocks(film_tris.astype(np.int64, order="C"), H, free, g, indptr, indices, dK, rhs_g)
    if coupled:
        add_blocks(couple[0], conductance_blocks(couple[1], couple[2]), free, g, indptr, indices, dK, rhs_g)
    if shell is not None:
        add_blocks(shell.tris, shell.K, free, g, indptr, indices, dK, rhs_g)
        if capacity:                                          # no M term of the prescribed temperatures (as the tets)
            add_blocks(shell.tris, shell.M, free, np.zeros(nn), indptr, indices, dM, np.zeros(nf))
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


def recover(nodes, tets, mat_of, Ktab, T: np.ndarray, shell: ShellHeat | None = None):
    """T (n, nc) -> nodal heat flux q = -k grad T (n, 3, nc) [mW/mm^2] (the mean of the elements at the node, solid and shell)
    and the conduction heat K T (n, nc) [mW]."""
    nn, nc = T.shape
    Q = np.zeros((nn, 3, nc))
    cnt = np.zeros(nn, np.int64)
    R = np.zeros((nn, nc))
    tets64, mat64, T = tets.astype(np.int64, order="C"), mat_of.astype(np.int64), np.ascontiguousarray(T, float)
    size, parts = chunks(len(tets64), 8 * 52 * nc)
    qc, r = np.empty((size, 4, 3, nc)), np.empty((size, 4, 10, nc))
    own, nt = owners(nn)
    for s, c in parts:
        _recover_batch(nodes, tets64, s, c, mat64, Ktab, T, TET_DN4, TET_W4, TET_EXTRAP, qc, r)
        _recover_scatter(tets64, s, c, TET_EDGES, qc, r, Q, cnt, R, own, nt)
    if shell is not None:
        qs, at = shell.flux(T), shell.tris.ravel()
        for a in range(3):
            for k in range(nc):
                Q[:, a, k] += np.bincount(at, qs[:, :, a, k].ravel(), minlength=nn)
        cnt += np.bincount(at, minlength=nn)
        R += shell.heat(T)
    used = cnt > 0
    Q[used] /= cnt[used, None, None]
    return Q, R
