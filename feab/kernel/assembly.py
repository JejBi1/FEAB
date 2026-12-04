"""Assembly of the tet10 stiffness with the constraints eliminated while each element is added.

The system holds only the free degrees of freedom: the upper triangle in CSR (row <= column), which is the lower
triangle in CSC = the input of rslab without a copy. A prescribed value g of a constrained DOF moves to the right-hand
side element by element (rhs -= K_fc g). No full matrix is ever built: reactions come from the internal forces of the
recovery (`feab.kernel.recovery`).

Deterministic: elements are added in ascending order on one thread; the same mesh gives the same matrix bit for bit.
"""
from __future__ import annotations

import numba as nb
import numpy as np

from feab.kernel.cache import memo
from feab.kernel.elements import TET_DN4, TET_N4, TET_W4


@nb.njit(cache=True)
def _jac(X, DN):
    """J (3, 3) = DN X at one point (X (10, 3), DN (3, 10)) as nine scalars j00, j01, ..., j22 (no array)."""
    j00 = j01 = j02 = j10 = j11 = j12 = j20 = j21 = j22 = 0.0
    for i in range(10):
        x0, x1, x2 = X[i, 0], X[i, 1], X[i, 2]
        j00 += DN[0, i] * x0
        j01 += DN[0, i] * x1
        j02 += DN[0, i] * x2
        j10 += DN[1, i] * x0
        j11 += DN[1, i] * x1
        j12 += DN[1, i] * x2
        j20 += DN[2, i] * x0
        j21 += DN[2, i] * x1
        j22 += DN[2, i] * x2
    return j00, j01, j02, j10, j11, j12, j20, j21, j22


@nb.njit(cache=True)
def det_jacobian(X, DN):
    """det J at one point (X (10, 3), DN (3, 10)) from scalars only: no temporary array."""
    j00, j01, j02, j10, j11, j12, j20, j21, j22 = _jac(X, DN)
    return j00 * (j11 * j22 - j12 * j21) - j01 * (j10 * j22 - j12 * j20) + j02 * (j10 * j21 - j11 * j20)


@nb.njit(cache=True)
def element_G(X, DN, G):
    """Global gradients G (3, 10) = J^-1 DN of the shape functions at one point (X (10, 3), DN (3, 10)); returns det J.
    Scalars only. The strain operator B (6, 30) of the stiffness is these gradients put into the Voigt rows (`element_K`)."""
    j00, j01, j02, j10, j11, j12, j20, j21, j22 = _jac(X, DN)
    det = j00 * (j11 * j22 - j12 * j21) - j01 * (j10 * j22 - j12 * j20) + j02 * (j10 * j21 - j11 * j20)
    i00 = (j11 * j22 - j12 * j21) / det
    i01 = (j02 * j21 - j01 * j22) / det
    i02 = (j01 * j12 - j02 * j11) / det
    i10 = (j12 * j20 - j10 * j22) / det
    i11 = (j00 * j22 - j02 * j20) / det
    i12 = (j02 * j10 - j00 * j12) / det
    i20 = (j10 * j21 - j11 * j20) / det
    i21 = (j01 * j20 - j00 * j21) / det
    i22 = (j00 * j11 - j01 * j10) / det
    for i in range(10):
        G[0, i] = i00 * DN[0, i] + i01 * DN[1, i] + i02 * DN[2, i]
        G[1, i] = i10 * DN[0, i] + i11 * DN[1, i] + i12 * DN[2, i]
        G[2, i] = i20 * DN[0, i] + i21 * DN[1, i] + i22 * DN[2, i]
    return det


STRAIGHT_TOL = 1e-13                                   # mid-side node off the middle of its edge, relative to the longest edge (the matrix error is of this order)
_EDGE_A = np.array([0, 1, 2, 0, 1, 2])
_EDGE_B = np.array([1, 2, 0, 3, 3, 3])


@nb.njit(cache=True)
def straight_det(X):
    """(True, det J) for a straight-sided tet10 (every mid-side node within STRAIGHT_TOL of the middle of its edge): J is
    constant there, det J = 6 V. (False, 0) for a curved element: its J varies and has to be taken at every point."""
    hmax2 = 0.0
    for a in range(3):
        for b in range(a + 1, 4):
            s = 0.0
            for c in range(3):
                s += (X[a, c] - X[b, c]) ** 2
            if s > hmax2:
                hmax2 = s
    lim = STRAIGHT_TOL * STRAIGHT_TOL * hmax2
    for k in range(6):
        s = 0.0
        for c in range(3):
            s += (X[4 + k, c] - 0.5 * (X[_EDGE_A[k], c] + X[_EDGE_B[k], c])) ** 2
        if not s <= lim:
            return False, 0.0
    ax, ay, az = X[1, 0] - X[0, 0], X[1, 1] - X[0, 1], X[1, 2] - X[0, 2]
    bx, by, bz = X[2, 0] - X[0, 0], X[2, 1] - X[0, 1], X[2, 2] - X[0, 2]
    cx, cy, cz = X[3, 0] - X[0, 0], X[3, 1] - X[0, 1], X[3, 2] - X[0, 2]
    return True, ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx)


@nb.njit(cache=True)
def element_K(X, C, DN4, w, Ke, G, CBt):
    """Ke (30, 30) of a tet10; returns the smallest det J of the 4 points. G (3, 10) and CBt (30, 6): scratch arrays.

    B (6, 30) is never formed: node i puts its gradients (gx, gy, gz) = G[:, i] into the Voigt rows xx yy zz xy xz yz as
        column 3i: (gx, 0, 0, gy, gz, 0)    column 3i+1: (0, gy, 0, gx, 0, gz)    column 3i+2: (0, 0, gz, 0, gx, gy)
    so (C B) and B^T (C B) need three terms per entry instead of six. The terms are summed in the order of the full product
    and the skipped ones are exact zeros: the result is, bit for bit, the one of the full B."""
    for i in range(30):
        for j in range(30):
            Ke[i, j] = 0.0
    dmin = 1e300
    for q in range(4):
        det = element_G(X, DN4[q], G)
        if det < dmin:
            dmin = det
        f = det * w
        for j in range(10):                                  # (C B) of node j, by column: CBt[3 j + b, r]
            gx, gy, gz = G[0, j], G[1, j], G[2, j]
            for r in range(6):
                CBt[3 * j, r] = C[r, 0] * gx + C[r, 3] * gy + C[r, 4] * gz
                CBt[3 * j + 1, r] = C[r, 1] * gy + C[r, 3] * gx + C[r, 5] * gz
                CBt[3 * j + 2, r] = C[r, 2] * gz + C[r, 4] * gx + C[r, 5] * gy
        for j in range(10):
            for b in range(3):                               # upper triangle: the rows of the nodes i <= j, row dof <= column dof
                col = 3 * j + b
                c0, c1, c2, c3, c4, c5 = CBt[col, 0], CBt[col, 1], CBt[col, 2], CBt[col, 3], CBt[col, 4], CBt[col, 5]
                for i in range(j + 1):
                    gx, gy, gz = G[0, i], G[1, i], G[2, i]
                    Ke[3 * i, col] += (gx * c0 + gy * c3 + gz * c4) * f
                    if i < j or b >= 1:
                        Ke[3 * i + 1, col] += (gy * c1 + gx * c3 + gz * c5) * f
                    if i < j or b >= 2:
                        Ke[3 * i + 2, col] += (gz * c2 + gx * c4 + gy * c5) * f
    for i in range(30):
        for j in range(i):
            Ke[i, j] = Ke[j, i]
    return dmin


@nb.njit(cache=True)
def _incidence(nn, rows, ncol):
    """CSR of the transposed incidence: rows (m, ncol) -> for every node the entries (element * ncol + position) it has."""
    ptr = np.zeros(nn + 1, np.int64)
    for e in range(rows.shape[0]):
        for k in range(ncol):
            ptr[rows[e, k] + 1] += 1
    for a in range(nn):
        ptr[a + 1] += ptr[a]
    fill = ptr[:nn].copy()
    ent = np.empty(ptr[nn], np.int64)
    for e in range(rows.shape[0]):
        for k in range(ncol):
            a = rows[e, k]
            ent[fill[a]] = e
            fill[a] += 1
    return ptr, ent


@nb.njit(cache=True)
def _node_graph(nn, tets, xi, xj):
    """Upper node graph (b >= a) of the elements and of the extra pairs (xi, xj), columns of a row sorted: two passes over
    the node -> element incidence with a marker array (a node pair is counted once however many elements share it)."""
    eptr, eent = _incidence(nn, tets, tets.shape[1])
    xa = np.concatenate((xi, xj))                                     # the extra pairs in both directions
    xb = np.concatenate((xj, xi))
    xptr = np.zeros(nn + 1, np.int64)
    for k in range(len(xa)):
        xptr[xa[k] + 1] += 1
    for a in range(nn):
        xptr[a + 1] += xptr[a]
    xfill = xptr[:nn].copy()
    xcol = np.empty(len(xa), np.int64)
    for k in range(len(xa)):
        xcol[xfill[xa[k]]] = xb[k]
        xfill[xa[k]] += 1
    mark = np.full(nn, -1, np.int64)
    ptr = np.zeros(nn + 1, np.int64)
    for a in range(nn):                                               # pass 1: count the distinct b >= a of every row
        c = 0
        for p in range(eptr[a], eptr[a + 1]):
            for k in range(tets.shape[1]):
                b = tets[eent[p], k]
                if b >= a and mark[b] != a:
                    mark[b] = a
                    c += 1
        for p in range(xptr[a], xptr[a + 1]):
            b = xcol[p]
            if b >= a and mark[b] != a:
                mark[b] = a
                c += 1
        ptr[a + 1] = ptr[a] + c
    mark[:] = -1
    col = np.empty(ptr[nn], np.int64)
    for a in range(nn):                                               # pass 2: fill and sort the row
        q = ptr[a]
        for p in range(eptr[a], eptr[a + 1]):
            for k in range(tets.shape[1]):
                b = tets[eent[p], k]
                if b >= a and mark[b] != a:
                    mark[b] = a
                    col[q] = b
                    q += 1
        for p in range(xptr[a], xptr[a + 1]):
            b = xcol[p]
            if b >= a and mark[b] != a:
                mark[b] = a
                col[q] = b
                q += 1
        col[ptr[a]:ptr[a + 1]].sort()
    return ptr, col


def node_pattern(nn: int, tets: np.ndarray, extra: tuple[np.ndarray, np.ndarray] | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Upper node graph (a <= b) as CSR (ptr, col), the columns of a row ascending; `extra` = more node pairs (i, j)
    (constraint equations, beams)."""
    if extra is None:
        xi = xj = np.zeros(0, np.int64)
    else:
        xi, xj = np.asarray(extra[0], np.int64).ravel(), np.asarray(extra[1], np.int64).ravel()
    return _node_graph(nn, np.ascontiguousarray(tets, np.int64), xi, xj)


@nb.njit(cache=True)
def dof_pattern(nn, nptr, ncol, free, ncomp):
    """Upper CSR of the free DOFs (DOF = ncomp * node + component; free numbering ascending with the DOF number)."""
    nf = 0
    for d in range(ncomp * nn):
        if free[d] >= 0:
            nf += 1
    counts = np.zeros(nf, np.int64)
    for a in range(nn):
        for ci in range(ncomp):
            fa = free[ncomp * a + ci]
            if fa < 0:
                continue
            c = 0
            for p in range(nptr[a], nptr[a + 1]):
                b = ncol[p]
                for cj in range(ncomp):
                    fb = free[ncomp * b + cj]
                    if fb >= fa:
                        c += 1
            counts[fa] = c
    indptr = np.zeros(nf + 1, np.int64)
    for r in range(nf):
        indptr[r + 1] = indptr[r] + counts[r]
    indices = np.empty(indptr[nf], np.int32)
    for a in range(nn):
        for ci in range(ncomp):
            fa = free[ncomp * a + ci]
            if fa < 0:
                continue
            k = indptr[fa]
            for p in range(nptr[a], nptr[a + 1]):
                b = ncol[p]
                for cj in range(ncomp):
                    fb = free[ncomp * b + cj]
                    if fb >= fa:
                        indices[k] = fb
                        k += 1
    return indptr, indices


def free_numbering(fixed: np.ndarray) -> np.ndarray:
    """-1 for a constrained DOF, else its index among the free DOFs (ascending)."""
    free = np.full(len(fixed), -1, np.int64)
    fm = ~fixed
    free[fm] = np.arange(int(fm.sum()))
    return free


@nb.njit(cache=True)
def _find(indices, lo, hi, col):
    while lo < hi:
        m = (lo + hi) >> 1
        if indices[m] < col:
            lo = m + 1
        else:
            hi = m
    return lo


@nb.njit(parallel=True, cache=True)
def _batch_K(nodes, tets, start, count, mat_of, Ctab, DN4, w, Ke_all, dmins):
    """Compute `count` element stiffness matrices in parallel into `Ke_all[:count]`."""
    for k in nb.prange(count):
        e = start + k
        X = np.empty((10, 3))
        G = np.empty((3, 10))
        CBt = np.empty((30, 6))
        for i in range(10):
            n = tets[e, i]
            for c in range(3):
                X[i, c] = nodes[n, c]
        dmins[k] = element_K(X, Ctab[mat_of[e]], DN4, w, Ke_all[k], G, CBt)


@nb.njit(cache=True)
def _scatter_K(tets, start, count, free, g, indptr, indices, data, rhs_g, Ke_all):
    """Scatter precomputed `Ke_all[:count]` into upper CSR `data` and `rhs_g` in deterministic element order."""
    dof = np.empty(30, np.int64)
    fr = np.empty(30, np.int64)
    for k in range(count):
        e = start + k
        Ke = Ke_all[k]
        for i in range(10):
            n = tets[e, i]
            for c in range(3):
                dof[3 * i + c] = 3 * n + c
                fr[3 * i + c] = free[3 * n + c]
        for i in range(30):
            fi = fr[i]
            if fi < 0:
                continue
            for j in range(10):
                p = -1
                for c in range(3):
                    fj = fr[3 * j + c]
                    if fj < 0:
                        gv = g[dof[3 * j + c]]
                        if gv != 0.0:
                            rhs_g[fi] -= Ke[i, 3 * j + c] * gv
                    elif fj >= fi:
                        if p < 0:
                            p = _find(indices, indptr[fi], indptr[fi + 1], fj)
                        else:
                            p += 1
                        data[p] += Ke[i, 3 * j + c]


@nb.njit(cache=True)
def assemble_K(nodes, tets, mat_of, Ctab, free, g, indptr, indices, data, rhs_g, DN4, w):
    """Add every element into `data` (upper CSR of the free DOFs); rhs_g -= K_fc g. Returns the smallest det J.

    The free DOFs of one node are consecutive in a row of the pattern (`dof_pattern`), so one search per node of the element
    finds the entries of its three DOFs."""
    X = np.empty((10, 3))
    Ke = np.empty((30, 30))
    G = np.empty((3, 10))
    CBt = np.empty((30, 6))
    dof = np.empty(30, np.int64)
    fr = np.empty(30, np.int64)
    dmin = 1e300
    for e in range(tets.shape[0]):
        for i in range(10):
            n = tets[e, i]
            for c in range(3):
                X[i, c] = nodes[n, c]
                dof[3 * i + c] = 3 * n + c
                fr[3 * i + c] = free[3 * n + c]
        d = element_K(X, Ctab[mat_of[e]], DN4, w, Ke, G, CBt)
        if d < dmin:
            dmin = d
        for i in range(30):
            fi = fr[i]
            if fi < 0:
                continue
            for j in range(10):
                p = -1
                for c in range(3):
                    fj = fr[3 * j + c]
                    if fj < 0:
                        gv = g[dof[3 * j + c]]
                        if gv != 0.0:
                            rhs_g[fi] -= Ke[i, 3 * j + c] * gv
                    elif fj >= fi:
                        if p < 0:
                            p = _find(indices, indptr[fi], indptr[fi + 1], fj)
                        else:
                            p += 1                          # the next free DOF of the node is the next entry of the row
                        data[p] += Ke[i, 3 * j + c]
    return dmin


@nb.njit(cache=True)
def _element_energies(nodes, tets, mat_of, Ctab, U, DN4, w, out):
    X = np.empty((10, 3))
    Ke = np.empty((30, 30))
    G = np.empty((3, 10))
    CBt = np.empty((30, 6))
    ue = np.empty(30)
    for e in range(tets.shape[0]):
        for i in range(10):
            for c in range(3):
                X[i, c] = nodes[tets[e, i], c]
        element_K(X, Ctab[mat_of[e]], DN4, w, Ke, G, CBt)
        for k in range(U.shape[1]):
            for i in range(10):
                for c in range(3):
                    ue[3 * i + c] = U[3 * tets[e, i] + c, k]
            s = 0.0
            for i in range(30):
                t = 0.0
                for j in range(30):
                    t += Ke[i, j] * ue[j]
                s += ue[i] * t
            out[e, k] = s


def element_energies(nodes, tets, mat_of, Ctab, U: np.ndarray) -> np.ndarray:
    """u_e^T K_e u_e (twice the strain energy) of every element and column of U (3n, nc) -> (m, nc)."""
    U = np.ascontiguousarray(U, float).reshape(3 * len(nodes), -1)
    out = np.zeros((len(tets), U.shape[1]))
    _element_energies(nodes, tets.astype(np.int64), np.asarray(mat_of, np.int64), Ctab, U, TET_DN4, TET_W4, out)
    return out


@nb.njit(cache=True)
def add_blocks(conn, blocks, free, g, indptr, indices, data, rhs_g):
    """Add small dense blocks (e.g. face matrices) by their DOF lists: conn (k, d) DOFs, blocks (k, d, d) symmetric."""
    for e in range(conn.shape[0]):
        for i in range(conn.shape[1]):
            fi = free[conn[e, i]]
            if fi < 0:
                continue
            for j in range(conn.shape[1]):
                dj = conn[e, j]
                fj = free[dj]
                if fj < 0:
                    if g[dj] != 0.0:
                        rhs_g[fi] -= blocks[e, i, j] * g[dj]
                elif fj >= fi:
                    p = _find(indices, indptr[fi], indptr[fi + 1], fj)
                    data[p] += blocks[e, i, j]


class ElementError(RuntimeError):
    pass


def group_pairs(groups) -> tuple[np.ndarray, np.ndarray] | None:
    """Upper node pairs (i <= j) of every group of nodes (blocks outside the mesh: `feab.kernel.blocks`)."""
    lo, hi = [], []
    for s in groups or ():
        s = np.unique(np.asarray(s, np.int64))
        a, b = np.triu_indices(len(s))
        lo.append(s[a])
        hi.append(s[b])
    return (np.concatenate(lo), np.concatenate(hi)) if lo else None


def assemble(nodes, tets, mat_of, Ctab, fixed: np.ndarray, g: np.ndarray, groups=None):
    """-> (free numbering, indptr, indices, data, rhs_g). `fixed` (3n,) bool, `g` (3n,) prescribed values, `groups` = node
    sets that the pattern couples too (blocks outside the mesh). The same inputs in one compute worker return the same
    (shared) arrays: `feab.kernel.cache`."""
    pairs = group_pairs(groups)
    key = (nodes, tets, mat_of, Ctab, fixed, g) + (() if pairs is None else pairs)
    return memo("K", key, lambda: _assemble(nodes, tets, mat_of, Ctab, fixed, g, pairs))


def _assemble(nodes, tets, mat_of, Ctab, fixed, g, pairs=None):
    nn = len(nodes)
    free = free_numbering(fixed)
    nptr, ncol = node_pattern(nn, tets, pairs)
    indptr, indices = dof_pattern(nn, nptr, ncol, free, 3)
    del nptr, ncol
    data = np.zeros(len(indices))
    rhs_g = np.zeros(int((free >= 0).sum()))
    tets64 = tets.astype(np.int64)
    mat64 = mat_of.astype(np.int64)
    if len(tets64) >= 1024:
        chunk = 4096
        Ke_all = np.empty((chunk, 30, 30))
        dmins = np.empty(chunk)
        dmin = 1e300
        for start in range(0, len(tets64), chunk):
            cnt = min(chunk, len(tets64) - start)
            _batch_K(nodes, tets64, start, cnt, mat64, Ctab, TET_DN4, TET_W4, Ke_all, dmins)
            dm_c = float(dmins[:cnt].min())
            if dm_c < dmin:
                dmin = dm_c
            _scatter_K(tets64, start, cnt, free, g, indptr, indices, data, rhs_g, Ke_all)
    else:
        dmin = assemble_K(nodes, tets64, mat64, Ctab, free, g, indptr, indices, data, rhs_g, TET_DN4, TET_W4)
    if not dmin > 0:
        raise ElementError(f"inverted or degenerate element (smallest Jacobian {dmin:.3g})")
    return free, indptr, indices, data, rhs_g


@nb.njit(cache=True)
def _thermal_forces(nodes, tets, mat_of, Ctab, alpha, dT, N4, DN4, w, F):
    nc = dT.shape[1]
    X = np.empty((10, 3))
    G = np.empty((3, 10))
    for e in range(tets.shape[0]):
        a = alpha[mat_of[e]]
        if a == 0.0:
            continue
        C = Ctab[mat_of[e]]
        for i in range(10):
            for c in range(3):
                X[i, c] = nodes[tets[e, i], c]
        for q in range(4):
            det = element_G(X, DN4[q], G)
            for k in range(nc):
                t = 0.0
                for i in range(10):
                    t += N4[q, i] * dT[tets[e, i], k]
                if t == 0.0:
                    continue
                # sigma_th = C (alpha t) (1, 1, 1, 0, 0, 0), Voigt xx yy zz xy xz yz
                s0 = (C[0, 0] + C[0, 1] + C[0, 2]) * a * t
                s1 = (C[1, 0] + C[1, 1] + C[1, 2]) * a * t
                s2 = (C[2, 0] + C[2, 1] + C[2, 2]) * a * t
                s3 = (C[3, 0] + C[3, 1] + C[3, 2]) * a * t
                s4 = (C[4, 0] + C[4, 1] + C[4, 2]) * a * t
                s5 = (C[5, 0] + C[5, 1] + C[5, 2]) * a * t
                f = det * w
                for i in range(10):                          # B^T sigma_th of node i (the sparse columns of `element_K`)
                    gx, gy, gz = G[0, i], G[1, i], G[2, i]
                    n3 = 3 * tets[e, i]
                    F[n3, k] += (gx * s0 + gy * s3 + gz * s4) * f
                    F[n3 + 1, k] += (gy * s1 + gx * s3 + gz * s5) * f
                    F[n3 + 2, k] += (gz * s2 + gx * s4 + gy * s5) * f


def thermal_forces(nodes, tets, mat_of, Ctab, alpha, dT: np.ndarray) -> np.ndarray:
    """Equivalent nodal forces of the thermal strain alpha dT (dT (n, nc) nodal, at the same 4 points as K) -> (3n, nc)."""
    F = np.zeros((3 * len(nodes), dT.shape[1]))
    _thermal_forces(nodes, tets.astype(np.int64), mat_of.astype(np.int64), Ctab, np.asarray(alpha, float), np.ascontiguousarray(dT, float),
                    TET_N4, TET_DN4, TET_W4, F)
    return F
