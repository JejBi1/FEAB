"""Parallel product of a symmetric matrix stored as its upper CSR triangle: y = U x + U^T x - diag(U) x.

SciPy's sparse matrix-vector product runs on one thread; in a Lanczos run of a large model it took as long as the
solves with the factor (measured: 252 k DOF, 186 products, 10.8 s of 44 s). Here both triangles are row-parallel over
CSR arrays (U, and U^T made once), so every thread writes only its own rows: no atomic adds, and the summation order of
each row is fixed - the result does not depend on the number of threads, and it equals the SciPy product (same order:
row i of U, then row i of U^T, both in ascending column order).
"""
from __future__ import annotations

import numba as nb
import numpy as np


@nb.njit(parallel=True, cache=True)
def _sym_matvec(indptr, indices, data, tptr, tind, tdata, diag, x, y):
    n, k = x.shape
    for i in nb.prange(n):
        for c in range(k):
            a = 0.0
            for p in range(indptr[i], indptr[i + 1]):
                a += data[p] * x[indices[p], c]
            b = 0.0
            for p in range(tptr[i], tptr[i + 1]):
                b += tdata[p] * x[tind[p], c]
            y[i, c] = (a + b) - diag[i] * x[i, c]


def sym_matvec(U, Ut, d: np.ndarray, x: np.ndarray) -> np.ndarray:
    """y = (U + U^T - diag d) x for scipy CSR `U` and its transpose `Ut` (CSR, sorted indices); x (n,) or (n, k)."""
    one = x.ndim == 1
    X = np.ascontiguousarray(x.reshape(-1, 1) if one else x, np.float64)
    Y = np.empty_like(X)
    _sym_matvec(U.indptr, U.indices, U.data, Ut.indptr, Ut.indices, Ut.data, d, X, Y)
    return Y[:, 0] if one else Y
