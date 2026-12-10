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


@nb.njit(parallel=True, cache=True)
def _node_graph(nn, tets, xi, xj, nblk):
    """Upper node graph (b >= a) of the elements and of the extra pairs (xi, xj), columns of a row sorted: two passes over
    the node -> element incidence with a marker array (a node pair is counted once however many elements share it). The
    rows are split into nblk blocks (one per thread, a marker array each); every row is the same as on one thread."""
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
    cnt = np.zeros(nn, np.int64)
    for blk in nb.prange(nblk):                                       # pass 1: count the distinct b >= a of every row
        mark = np.full(nn, -1, np.int32)
        for a in range(blk * nn // nblk, (blk + 1) * nn // nblk):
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
            cnt[a] = c
    ptr = np.zeros(nn + 1, np.int64)
    for a in range(nn):
        ptr[a + 1] = ptr[a] + cnt[a]
    col = np.empty(ptr[nn], np.int64)
    for blk in nb.prange(nblk):                                       # pass 2: fill and sort the rows
        mark = np.full(nn, -1, np.int32)
        for a in range(blk * nn // nblk, (blk + 1) * nn // nblk):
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
    return _node_graph(nn, np.ascontiguousarray(tets, np.int64), xi, xj, min(nb.get_num_threads(), max(nn, 1)))


@nb.njit(parallel=True, cache=True)
def dof_pattern(nn, nptr, ncol, free, ncomp):
    """Upper CSR of the free DOFs (DOF = ncomp * node + component; free numbering ascending with the DOF number); the rows
    of a node are counted and filled by one thread (no shared writes)."""
    nf = 0
    for d in range(ncomp * nn):
        if free[d] >= 0:
            nf += 1
    counts = np.zeros(nf, np.int64)
    for a in nb.prange(nn):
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
    for a in nb.prange(nn):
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


CHUNK = 4096                           # elements of one parallel batch (element matrices computed in parallel, then added in order)
CHUNK_BYTES = 64 * 1024 ** 2           # at most this much scratch per batch


def chunks(m: int, per_element: int = 0) -> tuple[int, list[tuple[int, int]]]:
    """(batch size, [(start, count)]) of m elements: a batch holds at most CHUNK elements and CHUNK_BYTES of scratch
    (`per_element` bytes each). The kernels compute a batch in parallel and add it serially in element order, so the result
    does not depend on the number of threads (bit for bit the one of a single loop)."""
    size = max(1, min(CHUNK, CHUNK_BYTES // max(per_element, 1), m))
    return size, [(s, min(size, m - s)) for s in range(0, m, size)]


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


OWNER_SHIFT = 5                        # parallel scatter: blocks of 32 consecutive nodes (rows) dealt out to the threads in turn


def owners(n: int) -> tuple[np.ndarray, int]:
    """(own (n,), nt): the thread (of nt) that writes the rows / values of each node (or row) in a parallel scatter
    (`_scatter_K`). Every row is written by one thread in element order: bit for bit the result of a single thread."""
    nt = nb.get_num_threads()
    return ((np.arange(n, dtype=np.int64) >> OWNER_SHIFT) % nt).astype(np.int32), nt


@nb.njit(parallel=True, cache=True)
def _scatter_K(tets, start, count, free, g, indptr, indices, data, rhs_g, Ke_all, own, nt):
    """Scatter precomputed `Ke_all[:count]` into upper CSR `data` and `rhs_g` in element order, thread t the rows of the
    nodes it owns (`owners`)."""
    for t in nb.prange(nt):
        dof = np.empty(30, np.int64)
        fr = np.empty(30, np.int64)
        for k in range(count):
            e = start + k
            mine = False
            for i in range(10):
                n = tets[e, i]
                if own[n] == t:
                    mine = True
                for c in range(3):
                    dof[3 * i + c] = 3 * n + c
                    fr[3 * i + c] = free[3 * n + c]
            if mine:
                _scatter_rows(Ke_all[k], dof, fr, t, own, g, indptr, indices, data, rhs_g)


@nb.njit(cache=True)
def _scatter_rows(Ke, dof, fr, t, own, g, indptr, indices, data, rhs_g):
    """The rows of one element matrix Ke (30, 30) whose node thread t owns."""
    for i in range(30):
        fi = fr[i]
        if fi < 0 or own[dof[i] // 3] != t:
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
                        p += 1                              # the next free DOF of the node is the next entry of the row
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


@nb.njit(parallel=True, cache=True)
def _element_energies(nodes, tets, mat_of, Ctab, U, DN4, w, out):
    for e in nb.prange(tets.shape[0]):                   # one row of `out` per element: no shared writes
        X = np.empty((10, 3))
        Ke = np.empty((30, 30))
        G = np.empty((3, 10))
        CBt = np.empty((30, 6))
        ue = np.empty(30)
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


@nb.njit(cache=True)
def group_pairs_csr(ptr, items):
    """Upper node pairs (i <= j) of the distinct nodes of every group items[ptr[g]:ptr[g + 1]] (groups as CSR)."""
    ng = len(ptr) - 1
    uptr = np.zeros(ng + 1, np.int64)
    uniq = np.empty(len(items), np.int64)
    tot = 0
    for g in range(ng):                                   # the distinct nodes of every group, ascending
        s = np.sort(items[ptr[g]:ptr[g + 1]])
        m = uptr[g]
        for i in range(len(s)):
            if i == 0 or s[i] != s[i - 1]:
                uniq[m] = s[i]
                m += 1
        uptr[g + 1] = m
        d = m - uptr[g]
        tot += d * (d + 1) // 2
    lo = np.empty(tot, np.int64)
    hi = np.empty(tot, np.int64)
    k = 0
    for g in range(ng):
        for a in range(uptr[g], uptr[g + 1]):
            for b in range(a, uptr[g + 1]):
                lo[k] = uniq[a]
                hi[k] = uniq[b]
                k += 1
    return lo, hi


def group_pairs(groups) -> tuple[np.ndarray, np.ndarray] | None:
    """Upper node pairs (i <= j) of every group of nodes (blocks outside the mesh: `feab.kernel.blocks`)."""
    groups = [np.asarray(s, np.int64).ravel() for s in groups or ()]
    if not groups:
        return None
    ptr = np.concatenate([[0], np.cumsum([len(s) for s in groups])]).astype(np.int64)
    return group_pairs_csr(ptr, np.concatenate(groups))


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
    data, rhs_g = assemble_values(nodes, tets, mat_of, Ctab, free, g, indptr, indices)
    return free, indptr, indices, data, rhs_g


def assemble_values(nodes, tets, mat_of, Ctab, free, g, indptr, indices) -> tuple[np.ndarray, np.ndarray]:
    """The values (data, rhs_g = -K_fc g) of the stiffness on a given pattern (`dof_pattern` of `free`), the elements in
    parallel batches (bit for bit the serial sum). A per-element elasticity (Ctab (m, 6, 6), mat_of = arange(m)) scales
    each element on its own (topology: E(x_e) C_e)."""
    nn = len(nodes)
    data = np.zeros(len(indices))
    rhs_g = np.zeros(int((free >= 0).sum()))
    tets64 = tets.astype(np.int64)
    mat64 = mat_of.astype(np.int64)
    if len(tets64) >= 1024:
        size, parts = chunks(len(tets64))
        Ke_all = np.empty((size, 30, 30))
        dmins = np.empty(size)
        own, nt = owners(nn)
        dmin = 1e300
        for start, cnt in parts:
            _batch_K(nodes, tets64, start, cnt, mat64, Ctab, TET_DN4, TET_W4, Ke_all, dmins)
            dm_c = float(dmins[:cnt].min())
            if dm_c < dmin:
                dmin = dm_c
            _scatter_K(tets64, start, cnt, free, g, indptr, indices, data, rhs_g, Ke_all, own, nt)
    else:
        dmin = assemble_K(nodes, tets64, mat64, Ctab, free, g, indptr, indices, data, rhs_g, TET_DN4, TET_W4)
    if not dmin > 0:
        raise ElementError(f"inverted or degenerate element (smallest Jacobian {dmin:.3g})")
    return data, rhs_g


@nb.njit(parallel=True, cache=True)
def _thermal_batch(nodes, tets, start, count, mat_of, Ctab, alpha, dT, N4, DN4, w, f_all, on):
    """The nodal force terms f_all (count, 4 points, 30, nc) of a batch in parallel; on[k, q, c] = the point has a term."""
    nc = dT.shape[1]
    for kk in nb.prange(count):
        e = start + kk
        for q in range(4):
            for k in range(nc):
                on[kk, q, k] = False
        a = alpha[mat_of[e]]
        if a == 0.0:
            continue
        C = Ctab[mat_of[e]]
        X = np.empty((10, 3))
        G = np.empty((3, 10))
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
                on[kk, q, k] = True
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
                    f_all[kk, q, 3 * i, k] = (gx * s0 + gy * s3 + gz * s4) * f
                    f_all[kk, q, 3 * i + 1, k] = (gy * s1 + gx * s3 + gz * s5) * f
                    f_all[kk, q, 3 * i + 2, k] = (gz * s2 + gx * s4 + gy * s5) * f


@nb.njit(parallel=True, cache=True)
def _thermal_scatter(tets, start, count, f_all, on, F, own, nt):
    """Add a batch of `_thermal_batch` in element order; thread t writes the forces of its nodes (`owners`)."""
    for t in nb.prange(nt):
        for kk in range(count):
            e = start + kk
            for i in range(10):
                if own[tets[e, i]] != t:
                    continue
                n3 = 3 * tets[e, i]
                for q in range(4):                           # the points in order: the sums of one thread
                    for k in range(F.shape[1]):
                        if on[kk, q, k]:
                            for c in range(3):
                                F[n3 + c, k] += f_all[kk, q, 3 * i + c, k]


def thermal_forces(nodes, tets, mat_of, Ctab, alpha, dT: np.ndarray) -> np.ndarray:
    """Equivalent nodal forces of the thermal strain alpha dT (dT (n, nc) nodal, at the same 4 points as K) -> (3n, nc)."""
    nc = dT.shape[1]
    F = np.zeros((3 * len(nodes), nc))
    tets64, mat64, a, dT = tets.astype(np.int64), mat_of.astype(np.int64), np.asarray(alpha, float), np.ascontiguousarray(dT, float)
    size, parts = chunks(len(tets64), 8 * 121 * nc)
    fq, on = np.empty((size, 4, 30, nc)), np.empty((size, 4, nc), np.bool_)
    own, nt = owners(len(nodes))
    for s, c in parts:
        _thermal_batch(nodes, tets64, s, c, mat64, Ctab, a, dT, TET_N4, TET_DN4, TET_W4, fq, on)
        _thermal_scatter(tets64, s, c, fq, on, F, own, nt)
    return F
