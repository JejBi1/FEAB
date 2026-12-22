"""Projection of points onto tri6 faces: the face, the local coordinates and the 6 shape function values of the nearest point
of a face set. Used where nodes of one surface are tied to another surface whose mesh does not match (cyclic symmetry,
tied contact).

Per point: the k nearest faces by their centroid (KD-tree), on each a Newton iteration of the closest point in (r, s)
(Gauss-Newton on |x(r, s) - p|^2, each step to the minimum over the triangle r, s >= 0, r + s <= 1), the face with the smallest
distance wins.
"""
from __future__ import annotations

import numpy as np

K_NEAREST = 8
K_WIDE = 128
ITERATIONS = 12


def _N(r, s):
    u = 1 - r - s
    return np.stack([u * (2 * u - 1), r * (2 * r - 1), s * (2 * s - 1), 4 * u * r, 4 * r * s, 4 * s * u], axis=-1)


def _dN(r, s):
    u = 1 - r - s
    dr = np.stack([-(4 * u - 1), 4 * r - 1, 0 * r, 4 * (u - r), 4 * s, -4 * s], axis=-1)
    ds = np.stack([-(4 * u - 1), 0 * r, 4 * s - 1, -4 * r, 4 * r, 4 * (u - s)], axis=-1)
    return dr, ds


def _step(r, s, a, b, c, gr, gs):
    """The minimum over the triangle of the quadratic model with the gradient (gr, gs) and the matrix [[a, b], [b, c]] at
    (r, s): the free minimum when it lies inside, else the best of the minima on the three sides (exact for a flat face)."""
    det = a * c - b * b
    det = np.where(np.abs(det) > 1e-300, det, 1e-300)
    R, S = r - (c * gr - b * gs) / det, s - (a * gs - b * gr) / det
    outside = (R < 0) | (S < 0) | (R + S > 1)
    best = np.full(r.shape, np.inf)
    for r0, s0, dr, ds in ((0.0, 0.0, 1.0, 0.0), (0.0, 0.0, 0.0, 1.0), (1.0, 0.0, -1.0, 1.0)):
        x, y = r0 - r, s0 - s                                  # the start of the side, from (r, s)
        slope = dr * (gr + a * x + b * y) + ds * (gs + b * x + c * y)
        t = np.clip(-slope / np.maximum(a * dr * dr + 2 * b * dr * ds + c * ds * ds, 1e-300), 0.0, 1.0)
        x, y = x + t * dr, y + t * ds
        q = gr * x + gs * y + 0.5 * (a * x * x + 2 * b * x * y + c * y * y)
        use = outside & (q < best)
        R, S, best = np.where(use, r + x, R), np.where(use, s + y, S), np.where(use, q, best)
    return R, S


def project(nodes: np.ndarray, tris: np.ndarray, points: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(face index (p,), shape function values (p, 6), distance (p,)) of the nearest point of the faces `tris` (k, 6) to
    every point (p, 3)."""
    from scipy.spatial import cKDTree
    points = np.asarray(points, float)
    X = nodes[tris]                                            # (k, 6, 3)
    mid = X[:, :3].mean(axis=1)
    size = np.linalg.norm(X - mid[:, None], axis=2).max(axis=1)
    k = min(K_NEAREST, len(tris))
    tree = cKDTree(mid)
    away, cand = tree.query(points, k=k)
    away, cand = np.asarray(away).reshape(len(points), k), np.asarray(cand).reshape(len(points), k)
    N, dist = _nearest(X[cand], points[:, None, :])
    j = np.argmin(dist, axis=1)
    i = np.arange(len(points))
    face, N, dist = cand[i, j], N[i, j], dist[i, j]
    # a long or large face can be the nearest one though its centre is not among the K_NEAREST: look further where a face
    # behind the last candidate can still be nearer than the one found
    more = np.flatnonzero(away[:, -1] - size.max() < dist) if k < len(tris) else np.zeros(0, int)
    for part in np.array_split(more, len(more) // 20000 + 1) if len(more) else []:
        away, cand = tree.query(points[part], k=min(K_WIDE, len(tris)))
        near = away - size[cand] < dist[part][:, None]
        near[:, :k] = False                                    # done above
        p, c = np.nonzero(near)
        if not len(p):
            continue
        Np, dp = _nearest(X[cand[p, c]], points[part[p]])
        order = np.lexsort((dp, p))
        p, first = np.unique(p[order], return_index=True)
        best = order[first]
        ok = dp[best] < dist[part[p]]
        to, best = part[p[ok]], best[ok]
        face[to], N[to], dist[to] = cand[np.nonzero(near)][best], Np[best], dp[best]
    return face, N, dist


def _nearest(X: np.ndarray, P: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(shape function values (..., 6), distance (...)) of the nearest point of the faces X (..., 6, 3) to the points P."""
    r = np.full(X.shape[:-2], 1 / 3)
    s = np.full(X.shape[:-2], 1 / 3)
    for _ in range(ITERATIONS):
        dr, ds = _dN(r, s)
        d = np.einsum("...i,...ic->...c", _N(r, s), X) - P
        xr = np.einsum("...i,...ic->...c", dr, X)
        xs = np.einsum("...i,...ic->...c", ds, X)
        r, s = _step(r, s, (xr * xr).sum(-1), (xr * xs).sum(-1), (xs * xs).sum(-1), (xr * d).sum(-1), (xs * d).sum(-1))
    N = _N(r, s)
    return N, np.linalg.norm(np.einsum("...i,...ic->...c", N, X) - P, axis=-1)
