"""Geometric (initial stress) stiffness K_G of tet10 from a static state, on the stiffness pattern of the free DOFs.

    K_G[3i + a, 3j + b] = delta_ab  int  G_i^T S G_j  dV,     G_i = grad N_i,  S = 3x3 Cauchy stress of the state

at the same 4 Gauss points as the stiffness (`feab.kernel.assembly.element_K`). The stress is computed again at the points
from the displacements U of the state, with the formula of the recovery: S = C (B u - alpha dT (1, 1, 1, 0, 0, 0)). So the
nodal averaging of the recovery does not enter K_G. Tension is positive: a tensioned body gets a positive semi-definite
K_G (stress stiffening), a compressed one a negative contribution (buckling: K phi = lambda (-K_G) phi).

Deterministic like the assembly: the element matrices of a batch in parallel, added in ascending element order on one thread.
"""
from __future__ import annotations

import math

import numba as nb
import numpy as np

from feab.kernel.assembly import _find, chunks, element_G, owners
from feab.kernel.elements import TET_DN4, TET_N4, TET_W4


@nb.njit(cache=True)
def _rotate(app, aqq, apq, arp, arq):
    """One Jacobi rotation of a symmetric matrix that zeroes a_pq: the new a_pp, a_qq, a_rp, a_rq (r = the third index)."""
    theta = (aqq - app) / (2.0 * apq)
    if abs(theta) > 1e150:
        t = 0.5 / theta
    else:
        t = (1.0 if theta >= 0.0 else -1.0) / (abs(theta) + math.sqrt(theta * theta + 1.0))
    c = 1.0 / math.sqrt(t * t + 1.0)
    s = t * c
    return app - t * apq, aqq + t * apq, c * arp - s * arq, s * arp + c * arq


@nb.njit(cache=True)
def _extreme_principal(sxx, syy, szz, sxy, sxz, syz):
    """(smallest, largest) principal stress of a symmetric tensor by cyclic Jacobi rotations: no array, and exact to rounding
    also for a double principal stress (uniaxial, equibiaxial), where the closed form of the cubic (`rainflow.principal`)
    loses half of the digits."""
    a, b, c = sxx, syy, szz
    d01, d02, d12 = sxy, sxz, syz
    for _ in range(12):
        if d01 * d01 + d02 * d02 + d12 * d12 <= 1e-36 * (a * a + b * b + c * c):
            break
        if d01 != 0.0:
            a, b, d02, d12 = _rotate(a, b, d01, d02, d12)
            d01 = 0.0
        if d02 != 0.0:
            a, c, d01, d12 = _rotate(a, c, d02, d01, d12)
            d02 = 0.0
        if d12 != 0.0:
            b, c, d01, d02 = _rotate(b, c, d12, d01, d02)
            d12 = 0.0
    return min(a, b, c), max(a, b, c)


@nb.njit(cache=True)
def element_KG(X, C, ue, alpha, te, has_T, N4, DN4, w, kg, G):
    """kg (10, 10) = int G_i^T S G_j dV of one element (the 3x3 identity block is implied); ue (30,) displacements,
    te (10,) nodal temperature changes, G (3, 10) scratch. Returns (smallest, largest principal stress, size of the terms
    C eps and C alpha dT whose difference the stress is - the scale of its rounding) over the 4 points."""
    for i in range(10):
        for j in range(10):
            kg[i, j] = 0.0
    smin, smax, smag = 1e300, -1e300, 0.0
    for q in range(4):
        det = element_G(X, DN4[q], G)
        e0 = e1 = e2 = e3 = e4 = e5 = 0.0                    # strain B u (the order of the sums of the full B)
        for i in range(10):
            ux, uy, uz = ue[3 * i], ue[3 * i + 1], ue[3 * i + 2]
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
        t = 0.0
        if has_T:
            for i in range(10):
                t += N4[q, i] * te[i]
            t *= alpha
            e0 -= t
            e1 -= t
            e2 -= t
        sxx = syy = szz = sxy = sxz = syz = 0.0
        for r in range(6):
            s = C[r, 0] * e0 + C[r, 1] * e1 + C[r, 2] * e2 + C[r, 3] * e3 + C[r, 4] * e4 + C[r, 5] * e5
            if r == 0:
                sxx = s
            elif r == 1:
                syy = s
            elif r == 2:
                szz = s
            elif r == 3:
                sxy = s
            elif r == 4:
                sxz = s
            else:
                syz = s
            if has_T:
                th = abs((C[r, 0] + C[r, 1] + C[r, 2]) * t)
                if th > smag:
                    smag = th
            if abs(s) > smag:
                smag = abs(s)
        lo, hi = _extreme_principal(sxx, syy, szz, sxy, sxz, syz)
        if lo < smin:
            smin = lo
        if hi > smax:
            smax = hi
        f = det * w
        for i in range(10):
            a0 = sxx * G[0, i] + sxy * G[1, i] + sxz * G[2, i]
            a1 = sxy * G[0, i] + syy * G[1, i] + syz * G[2, i]
            a2 = sxz * G[0, i] + syz * G[1, i] + szz * G[2, i]
            for j in range(10):
                kg[i, j] += (a0 * G[0, j] + a1 * G[1, j] + a2 * G[2, j]) * f
    return smin, smax, smag


@nb.njit(parallel=True, cache=True)
def _batch_KG(nodes, tets, start, count, mat_of, Ctab, U, alpha, dT, has_T, N4, DN4, w, kg_all, stats):
    """`element_KG` of the elements start .. start + count in parallel; stats[k] = (smallest, largest principal, scale)."""
    for k in nb.prange(count):
        e = start + k
        X = np.empty((10, 3))
        ue = np.empty(30)
        te = np.zeros(10)
        G = np.empty((3, 10))
        for i in range(10):
            n = tets[e, i]
            for c in range(3):
                X[i, c] = nodes[n, c]
                ue[3 * i + c] = U[3 * n + c]
            if has_T:
                te[i] = dT[n]
        lo, hi, mg = element_KG(X, Ctab[mat_of[e]], ue, alpha[mat_of[e]], te, has_T, N4, DN4, w, kg_all[k], G)
        stats[k, 0], stats[k, 1], stats[k, 2] = lo, hi, mg


@nb.njit(parallel=True, cache=True)
def _scatter_KG(tets, start, count, free, indptr, indices, data, kg_all, stats, ext, own, nt):
    """Add a batch of `_batch_KG` in element order, thread t the rows of its nodes (`assembly.owners`); ext = (smin, smax,
    smag) so far, updated."""
    for k in range(count):
        ext[0] = min(ext[0], stats[k, 0])
        ext[1] = max(ext[1], stats[k, 1])
        ext[2] = max(ext[2], stats[k, 2])
    for t in nb.prange(nt):
        for k in range(count):
            e = start + k
            kg = kg_all[k]
            for i in range(10):
                if own[tets[e, i]] != t:
                    continue
                for c in range(3):
                    fi = free[3 * tets[e, i] + c]
                    if fi < 0:
                        continue
                    for j in range(10):
                        fj = free[3 * tets[e, j] + c]
                        if fj >= fi:
                            p = _find(indices, indptr[fi], indptr[fi + 1], fj)
                            data[p] += kg[i, j]


def geometric(nodes, tets, mat_of, Ctab, U: np.ndarray, free, indptr, indices, alpha=None, dT=None) -> tuple[np.ndarray, dict]:
    """Data of K_G on the upper CSR pattern of the free DOFs (`assembly.assemble`) for the displacements U (3n,) of one
    static state (dT (n,) its nodal temperature change, alpha per material). Returns (data, info) with the smallest and
    the largest principal stress at the Gauss points and the stress scale of their rounding [MPa]."""
    data = np.zeros(len(indices))
    has_T = dT is not None
    a = np.asarray(alpha if alpha is not None else np.zeros(len(Ctab)), float)
    t = np.ascontiguousarray(dT, float) if has_T else np.zeros(1)
    tets64, mat64, U = tets.astype(np.int64), mat_of.astype(np.int64), np.ascontiguousarray(U, float)
    size, parts = chunks(len(tets64))
    kg, st = np.empty((size, 10, 10)), np.empty((size, 3))
    ext = np.array([1e300, -1e300, 0.0])
    own, nt = owners(len(nodes))
    for s, c in parts:
        _batch_KG(nodes, tets64, s, c, mat64, Ctab, U, a, t, has_T, TET_N4, TET_DN4, TET_W4, kg, st)
        _scatter_KG(tets64, s, c, free, indptr, indices, data, kg, st, ext, own, nt)
    smin, smax, smag = ext
    return data, {"min_principal_MPa": float(smin), "max_principal_MPa": float(smax), "stress_terms_MPa": float(smag)}
