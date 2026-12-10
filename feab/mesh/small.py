"""Inverses and solves of many small (2 x 2, 3 x 3) matrices at once, in closed form.

`numpy.linalg.inv / solve` on a stack of small matrices calls LAPACK once per matrix, and OpenBLAS starts its threads for
each call: on 10^5 Jacobians that is 40-200 x slower than the adjugate formulas here (measured: 3 x 3 inverse of 65 000
matrices 3.4 s vs 0.02 s). Singular matrices give inf / nan; the callers mask them by the determinant first.
"""
from __future__ import annotations

import numpy as np


def inv3(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(inverse (..., 3, 3), determinant (...)) of a stack of 3 x 3 matrices, by the adjugate (rows of A crossed)."""
    a, b, c = A[..., 0, :], A[..., 1, :], A[..., 2, :]
    r0, r1, r2 = np.cross(b, c), np.cross(c, a), np.cross(a, b)
    det = np.einsum("...i,...i->...", a, r0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.stack([r0, r1, r2], axis=-1) / det[..., None, None], det


def inv2(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(inverse (..., 2, 2), determinant (...)) of a stack of 2 x 2 matrices."""
    det = A[..., 0, 0] * A[..., 1, 1] - A[..., 0, 1] * A[..., 1, 0]
    adj = np.stack([np.stack([A[..., 1, 1], -A[..., 0, 1]], -1), np.stack([-A[..., 1, 0], A[..., 0, 0]], -1)], -2)
    with np.errstate(divide="ignore", invalid="ignore"):
        return adj / det[..., None, None], det


def solve_small(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    """x of A x = b for a stack of 2 x 2 or 3 x 3 matrices A (..., n, n) and right-hand sides b (..., n) or (..., n, k)."""
    Ai = (inv3 if A.shape[-1] == 3 else inv2)(A)[0]
    return np.einsum("...ij,...j->...i", Ai, b) if b.ndim == A.ndim - 1 else Ai @ b
