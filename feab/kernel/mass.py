"""Mass (or heat capacity) of tet10: the consistent matrix on the stiffness pattern, and the lumped diagonal.

Consistent: rho int N_i N_j dV, added to the upper CSR of the free DOFs with `ncomp` components per node (3 = structural,
1 = heat). A straight-sided element (every mid-side node in the middle of its edge) has a constant det J = 6 V, so its
matrix is det J times one reference matrix (`TET_MREF`); a curved element is integrated at 64 points (exact for straight
elements, the rule of the curved ones). Lumped: HRZ - the diagonal of the consistent element matrix scaled to the element
mass, so every node gets a positive share (a row sum gives negative corner masses for tet10) and the total mass is exact.
The explicit integrators need only this diagonal: no factorization at all.
"""
from __future__ import annotations

import numba as nb
import numpy as np

from feab.kernel.assembly import _find, chunks, det_jacobian, owners, straight_det
from feab.kernel.cache import memo
from feab.kernel.elements import TET_DN64, TET_HRZ, TET_MREF, TET_N64, TET_W64, TET_WSUM


@nb.njit(cache=True)
def _element_m(X, N64, DN64, w64, Mref, wsum, me):
    """me (10, 10) = int N_i N_j dV (without the density); returns the element volume."""
    ok, d = straight_det(X)
    if ok:
        for i in range(10):
            for j in range(10):
                me[i, j] = d * Mref[i, j]
        return d * wsum
    for i in range(10):
        for j in range(10):
            me[i, j] = 0.0
    V = 0.0
    for q in range(N64.shape[0]):
        f = det_jacobian(X, DN64[q]) * w64[q]
        V += f
        for i in range(10):
            for j in range(i, 10):
                me[i, j] += N64[q, i] * N64[q, j] * f
    for i in range(10):
        for j in range(i):
            me[i, j] = me[j, i]
    return V


@nb.njit(parallel=True, cache=True)
def batch_m(nodes, tets, start, count, coef, N64, DN64, w64, Mref, wsum, me_all):
    """`_element_m` of the elements start .. start + count with coef != 0 in parallel into me_all[:count]."""
    for k in nb.prange(count):
        e = start + k
        if coef[e] == 0.0:
            continue
        X = np.empty((10, 3))
        for i in range(10):
            for c in range(3):
                X[i, c] = nodes[tets[e, i], c]
        _element_m(X, N64, DN64, w64, Mref, wsum, me_all[k])


@nb.njit(parallel=True, cache=True)
def _scatter_M(tets, start, count, coef, ncomp, free, indptr, indices, data, me_all, own, nt):
    """Add a batch of `batch_m` in element order; thread t writes the rows of its nodes (`assembly.owners`)."""
    for t in nb.prange(nt):
        for k in range(count):
            e = start + k
            if coef[e] == 0.0:
                continue
            me = me_all[k]
            for i in range(10):
                if own[tets[e, i]] != t:
                    continue
                for c in range(ncomp):
                    fi = free[ncomp * tets[e, i] + c]
                    if fi < 0:
                        continue
                    for j in range(10):
                        fj = free[ncomp * tets[e, j] + c]
                        if fj >= fi:
                            p = _find(indices, indptr[fi], indptr[fi + 1], fj)
                            data[p] += coef[e] * me[i, j]


def consistent(nodes, tets, coef, ncomp, free, indptr, indices) -> np.ndarray:
    """Data of the consistent matrix on an existing upper CSR pattern of the free DOFs (coef = density per element);
    shared between the analyses of one compute worker (`feab.kernel.cache`)."""
    def make():
        data = np.zeros(len(indices))
        tets64, cf = tets.astype(np.int64, order="C"), np.asarray(coef, float)
        size, parts = chunks(len(tets64))
        me, (own, nt) = np.empty((size, 10, 10)), owners(len(nodes))
        for s, c in parts:
            batch_m(nodes, tets64, s, c, cf, TET_N64, TET_DN64, TET_W64, TET_MREF, TET_WSUM, me)
            _scatter_M(tets64, s, c, cf, ncomp, free, indptr, indices, data, me, own, nt)
        return data
    return memo(f"M{ncomp}", (nodes, tets, coef, free, indptr, indices), make)


@nb.njit(parallel=True, cache=True)
def _lumped_batch(nodes, tets, start, count, coef, N64, DN64, w64, Mref, wsum, hrz, share):
    """The HRZ nodal shares share[:count] (count, 10) of a batch, in parallel."""
    for k in nb.prange(count):
        e = start + k
        X = np.empty((10, 3))
        for i in range(10):
            for c in range(3):
                X[i, c] = nodes[tets[e, i], c]
        ok, dj = straight_det(X)
        if ok:                                               # the HRZ shares of a straight element are the same constants
            V = coef[e] * dj * wsum
            for i in range(10):
                share[k, i] = V * hrz[i]
            continue
        me = np.empty((10, 10))
        V = _element_m(X, N64, DN64, w64, Mref, wsum, me)
        d = 0.0
        for i in range(10):
            d += me[i, i]
        for i in range(10):
            share[k, i] = coef[e] * V * me[i, i] / d


@nb.njit(cache=True)
def _lumped_scatter(tets, start, count, share, out):
    for k in range(count):                              # one add per node and element: cheaper serial than parallel
        for i in range(10):
            out[tets[start + k, i]] += share[k, i]


def lumped(nodes, tets, coef) -> np.ndarray:
    """HRZ lumped nodal mass (n,) [coef * volume]; the same value for every component of a node."""
    out = np.zeros(len(nodes))
    tets64, cf = tets.astype(np.int64, order="C"), np.asarray(coef, float)
    size, parts = chunks(len(tets64))
    share = np.empty((size, 10))
    for s, c in parts:
        _lumped_batch(nodes, tets64, s, c, cf, TET_N64, TET_DN64, TET_W64, TET_MREF, TET_WSUM, TET_HRZ, share)
        _lumped_scatter(tets64, s, c, share, out)
    return out


def full_csr(n, indptr, indices, data):
    """Whole symmetric CSR from the upper one (for the many products of an explicit integrator)."""
    import scipy.sparse as sp
    U = sp.csr_matrix((data, indices, indptr), shape=(n, n))
    return (U + U.T - sp.diags(U.diagonal())).tocsr()


def max_eigenvalue(A, m: np.ndarray, iters: int = 100, seed: int = 0) -> tuple[float, float]:
    """Largest eigenvalue of A x = lam diag(m) x: (power-iteration estimate, Gershgorin upper bound)."""
    s = 1.0 / np.sqrt(m)
    rng = np.random.default_rng(seed)
    x = rng.standard_normal(len(m))
    lam = 0.0
    for _ in range(iters):
        y = s * (A @ (s * x))
        lam = float(x @ y / (x @ x))
        nrm = np.linalg.norm(y)
        if nrm == 0:
            break
        x = y / nrm
    absA = abs(A)
    gersh = float((np.asarray(absA.sum(axis=1)).ravel() / m).max())
    return lam, gersh


def stable_step(A, m: np.ndarray, kind: str) -> tuple[float, dict]:
    """Critical step of the explicit scheme with a safety factor: heat dt < 2/lam, dynamics dt < 2/omega_max."""
    est, gersh = max_eigenvalue(A, m)
    lam = min(gersh, 1.1 * est)                         # never above the guaranteed bound; 10 % above the estimate
    crit = 2.0 / lam if kind == "heat" else 2.0 / np.sqrt(lam)
    return 0.9 * crit, {"lambda_estimate": est, "lambda_gershgorin": gersh, "critical_step_s": crit}
