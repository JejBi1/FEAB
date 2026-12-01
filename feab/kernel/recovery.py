"""Stresses and internal nodal forces from the displacements (the method of CalculiX C3D10).

Stress at the 4 Gauss points -> linear extrapolation to the corners -> mid-side = mean of its two corners -> plain
average over the elements of a node. Internal forces f = sum w det J B^T sigma at the same points = K u, so the
reactions need no matrix. With a temperature change dT the stress is C (eps - alpha dT), so the internal forces are
K u - f_th and the reactions stay internal minus external mechanical forces.
"""
from __future__ import annotations

import numba as nb
import numpy as np

from feab.kernel.assembly import element_G
from feab.kernel.elements import TET_DN4, TET_EDGES, TET_EXTRAP, TET_N4, TET_W4


@nb.njit(cache=True)
def _recover(nodes, tets, mat_of, Ctab, U, alpha, dT, has_T, N4, DN4, w, EX, EDGES, S, cnt, F):
    nc = U.shape[1]
    X = np.empty((10, 3))
    G = np.empty((3, 10))
    sq = np.empty((4, 6, nc))
    sc = np.empty((4, 6, nc))
    for e in range(tets.shape[0]):
        C = Ctab[mat_of[e]]
        for i in range(10):
            for c in range(3):
                X[i, c] = nodes[tets[e, i], c]
        for q in range(4):
            det = element_G(X, DN4[q], G)
            f = det * w
            for k in range(nc):
                # strain B u from the gradients (the sparse columns of `assembly.element_K`), summed in the order of the full B
                e0 = e1 = e2 = e3 = e4 = e5 = 0.0
                for i in range(10):
                    n3 = 3 * tets[e, i]
                    ux, uy, uz = U[n3, k], U[n3 + 1, k], U[n3 + 2, k]
                    gx, gy, gz = G[0, i], G[1, i], G[2, i]
                    e0 += gx * ux
                    e1 += gy * uy
                    e2 += gz * uz
                    e3 += gy * ux
                    e3 += gx * uy
                    e4 += gz * ux
                    e4 += gx * uz
                    e5 += gz * uy
                    e5 += gy * uz
                if has_T:
                    t = 0.0
                    for i in range(10):
                        t += N4[q, i] * dT[tets[e, i], k]
                    t *= alpha[mat_of[e]]
                    e0 -= t
                    e1 -= t
                    e2 -= t
                for r in range(6):
                    sq[q, r, k] = C[r, 0] * e0 + C[r, 1] * e1 + C[r, 2] * e2 + C[r, 3] * e3 + C[r, 4] * e4 + C[r, 5] * e5
                s0, s1, s2, s3, s4, s5 = sq[q, 0, k], sq[q, 1, k], sq[q, 2, k], sq[q, 3, k], sq[q, 4, k], sq[q, 5, k]
                for i in range(10):                          # internal force B^T sigma
                    gx, gy, gz = G[0, i], G[1, i], G[2, i]
                    n3 = 3 * tets[e, i]
                    F[n3, k] += (gx * s0 + gy * s3 + gz * s4) * f
                    F[n3 + 1, k] += (gy * s1 + gx * s3 + gz * s5) * f
                    F[n3 + 2, k] += (gz * s2 + gx * s4 + gy * s5) * f
        for c in range(4):
            for r in range(6):
                for k in range(nc):
                    s = 0.0
                    for q in range(4):
                        s += EX[c, q] * sq[q, r, k]
                    sc[c, r, k] = s
        for i in range(10):
            n = tets[e, i]
            cnt[n] += 1
            for r in range(6):
                for k in range(nc):
                    if i < 4:
                        S[n, r, k] += sc[i, r, k]
                    else:
                        a = EDGES[i - 4, 0]
                        b = EDGES[i - 4, 1]
                        S[n, r, k] += 0.5 * (sc[a, r, k] + sc[b, r, k])


def recover(nodes, tets, mat_of, Ctab, U: np.ndarray, alpha=None, dT=None):
    """U (3n, nc) -> nodal stresses S (n, 6, nc) and internal forces F (3n, nc); dT (n, nc) temperature change."""
    nn = len(nodes)
    nc = U.shape[1]
    S = np.zeros((nn, 6, nc))
    cnt = np.zeros(nn, np.int64)
    F = np.zeros((3 * nn, nc))
    has_T = dT is not None
    a = np.asarray(alpha if alpha is not None else np.zeros(len(Ctab)), float)
    t = np.ascontiguousarray(dT, float) if has_T else np.zeros((1, nc))
    _recover(nodes, tets.astype(np.int64), mat_of.astype(np.int64), Ctab, np.ascontiguousarray(U), a, t, has_T, TET_N4, TET_DN4, TET_W4,
             TET_EXTRAP, TET_EDGES, S, cnt, F)
    used = cnt > 0
    S[used] /= cnt[used, None, None]
    return S, F


def von_mises(S: np.ndarray, axis: int = 1) -> np.ndarray:
    """von Mises of Voigt stresses xx yy zz xy xz yz with the 6 components on `axis` (default 1: S (n, 6, ...))."""
    sx, sy, sz, txy, txz, tyz = np.moveaxis(np.asarray(S), axis, 0)
    return np.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3 * (txy ** 2 + txz ** 2 + tyz ** 2))
