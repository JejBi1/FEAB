"""Projection of points onto tri6 faces: the face, the local coordinates and the 6 shape function values of the nearest point
of a face set. Used where nodes of one surface are tied to another surface whose mesh does not match (cyclic symmetry,
tied contact).

Per point: the k nearest faces by their centroid (KD-tree), on each a Newton iteration of the closest point in (r, s)
(Gauss-Newton on |x(r, s) - p|^2, the step clamped into the triangle r, s >= 0, r + s <= 1), the face with the smallest
distance wins.
"""
from __future__ import annotations

import numpy as np

K_NEAREST = 8
ITERATIONS = 12


def _N(r, s):
    u = 1 - r - s
    return np.stack([u * (2 * u - 1), r * (2 * r - 1), s * (2 * s - 1), 4 * u * r, 4 * r * s, 4 * s * u], axis=-1)


def _dN(r, s):
    u = 1 - r - s
    dr = np.stack([-(4 * u - 1), 4 * r - 1, 0 * r, 4 * (u - r), 4 * s, -4 * s], axis=-1)
    ds = np.stack([-(4 * u - 1), 0 * r, 4 * s - 1, -4 * r, 4 * r, 4 * (u - s)], axis=-1)
    return dr, ds


def _clamp(r, s):
    r, s = np.clip(r, 0.0, 1.0), np.clip(s, 0.0, 1.0)
    t = np.maximum(r + s, 1.0)                                 # inside: t = 1, no change
    return r / t, s / t


def project(nodes: np.ndarray, tris: np.ndarray, points: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(face index (p,), shape function values (p, 6), distance (p,)) of the nearest point of the faces `tris` (k, 6) to
    every point (p, 3)."""
    from scipy.spatial import cKDTree
    points = np.asarray(points, float)
    X = nodes[tris]                                            # (k, 6, 3)
    k = min(K_NEAREST, len(tris))
    _, cand = cKDTree(X[:, :3].mean(axis=1)).query(points, k=k)
    cand = np.asarray(cand).reshape(len(points), k)
    Xc = X[cand]                                               # (p, k, 6, 3)
    r = np.full(cand.shape, 1 / 3)
    s = np.full(cand.shape, 1 / 3)
    P = points[:, None, :]
    for _ in range(ITERATIONS):
        N = _N(r, s)
        dr, ds = _dN(r, s)
        x = np.einsum("pki,pkic->pkc", N, Xc)
        xr = np.einsum("pki,pkic->pkc", dr, Xc)
        xs = np.einsum("pki,pkic->pkc", ds, Xc)
        d = x - P
        a, b, c = (xr * xr).sum(-1), (xr * xs).sum(-1), (xs * xs).sum(-1)
        gr, gs = (xr * d).sum(-1), (xs * d).sum(-1)
        det = a * c - b * b
        det = np.where(np.abs(det) > 1e-300, det, 1e-300)
        r, s = _clamp(r - (c * gr - b * gs) / det, s - (a * gs - b * gr) / det)
    N = _N(r, s)
    dist = np.linalg.norm(np.einsum("pki,pkic->pkc", N, Xc) - P, axis=-1)
    j = np.argmin(dist, axis=1)
    i = np.arange(len(points))
    return cand[i, j], N[i, j], dist[i, j]
