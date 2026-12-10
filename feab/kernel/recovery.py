"""Stresses and internal nodal forces from the displacements (the method of CalculiX C3D10).

Stress at the 4 Gauss points -> linear extrapolation to the corners -> mid-side = mean of its two corners -> plain
average over the elements of a node (`recover`); at a node shared by several parts also the average over the elements of
each part alone (`part_sides`: a step of the material or of the thermal strain across a part boundary is not averaged
away, as the region averaging of other FE programs). Internal forces f = sum w det J B^T sigma at the same points = K u, so the
reactions need no matrix. With a temperature change dT the stress is C (eps - alpha dT), so the internal forces are
K u - f_th and the reactions stay internal minus external mechanical forces.
"""
from __future__ import annotations

import numba as nb
import numpy as np

from feab.kernel.assembly import chunks, element_G, owners
from feab.kernel.elements import TET_DN4, TET_EDGES, TET_EXTRAP, TET_N4, TET_W4


@nb.njit(parallel=True, cache=True)
def _recover_batch(nodes, tets, start, count, mat_of, Ctab, U, alpha, dT, has_T, N4, DN4, w, EX, sc_all, f_all):
    """Corner stresses sc_all (count, 4, 6, nc) and the force terms f_all (count, 4 points, 30, nc) of a batch, in parallel."""
    nc = U.shape[1]
    for kk in nb.prange(count):
        e = start + kk
        X = np.empty((10, 3))
        G = np.empty((3, 10))
        sq = np.empty((4, 6, nc))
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
                    f_all[kk, q, 3 * i, k] = (gx * s0 + gy * s3 + gz * s4) * f
                    f_all[kk, q, 3 * i + 1, k] = (gy * s1 + gx * s3 + gz * s5) * f
                    f_all[kk, q, 3 * i + 2, k] = (gz * s2 + gx * s4 + gy * s5) * f
        for c in range(4):
            for r in range(6):
                for k in range(nc):
                    s = 0.0
                    for q in range(4):
                        s += EX[c, q] * sq[q, r, k]
                    sc_all[kk, c, r, k] = s


@nb.njit(parallel=True, cache=True)
def _recover_scatter(tets, start, count, EDGES, sc_all, f_all, S, cnt, F, own, nt):
    """Add a batch of `_recover_batch` in element order; thread t writes the values of its nodes (`assembly.owners`)."""
    nc = F.shape[1]
    for t in nb.prange(nt):
        for kk in range(count):
            e = start + kk
            sc = sc_all[kk]
            for i in range(10):
                n = tets[e, i]
                if own[n] != t:
                    continue
                for q in range(4):                           # the points in order: the sums of one thread
                    for c in range(3):
                        for k in range(nc):
                            F[3 * n + c, k] += f_all[kk, q, 3 * i + c, k]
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
    tets64, mat64, U = tets.astype(np.int64), mat_of.astype(np.int64), np.ascontiguousarray(U)
    size, parts = chunks(len(tets64), 8 * 144 * nc)
    sc, fq = np.empty((size, 4, 6, nc)), np.empty((size, 4, 30, nc))
    own, nt = owners(nn)
    for s, c in parts:
        _recover_batch(nodes, tets64, s, c, mat64, Ctab, U, a, t, has_T, TET_N4, TET_DN4, TET_W4, TET_EXTRAP, sc, fq)
        _recover_scatter(tets64, s, c, TET_EDGES, sc, fq, S, cnt, F, own, nt)
    used = cnt > 0
    S[used] /= cnt[used, None, None]
    return S, F


def interface_groups(elems: np.ndarray, elem_part: np.ndarray, n: int) -> tuple[np.ndarray, list[tuple[int, np.ndarray]]]:
    """(the nodes shared by the elements of two or more parts (k,), [(part, the elements of that part with such a node)]);
    no shared node: an empty array and []. `elems` (m, w), padding -1 allowed."""
    elems, elem_part = np.asarray(elems, np.int64), np.asarray(elem_part, np.int64)
    parts = np.unique(elem_part)
    if len(parts) < 2:
        return np.zeros(0, np.int64), []
    count = np.zeros(n, np.int64)
    for p in parts:
        e = elems[elem_part == p]
        count[np.unique(e[e >= 0])] += 1
    shared = count > 1
    if not shared.any():
        return np.zeros(0, np.int64), []
    groups = []
    for p in parts:
        sel = np.flatnonzero((elem_part == p) & (shared[np.maximum(elems, 0)] & (elems >= 0)).any(axis=1))
        if len(sel):
            groups.append((int(p), sel))
    return np.flatnonzero(shared), groups


def part_sides(elems: np.ndarray, elem_part: np.ndarray, n: int, nodal) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    """The nodal values averaged per part at the nodes shared by several parts: (nodes (k,), parts (k,), values (k, ...)),
    one row per node and part that has elements at it; None without a shared node. `nodal(element indices)` -> the nodal
    average (n, ...) over those elements only (the recovery of the analysis on a subset)."""
    shared, groups = interface_groups(elems, elem_part, n)
    if not groups:
        return None
    is_shared = np.zeros(n, bool)
    is_shared[shared] = True
    nodes, parts, vals = [], [], []
    for p, sel in groups:
        e = np.asarray(elems)[sel]
        at = np.unique(e[e >= 0])
        at = at[is_shared[at]]
        nodes.append(at)
        parts.append(np.full(len(at), p, np.int32))
        vals.append(np.asarray(nodal(sel))[at])
    return np.concatenate(nodes), np.concatenate(parts), np.concatenate(vals)


def recover_sides(nodes, tets, mat_of, Ctab, U: np.ndarray, part_of: np.ndarray, alpha=None, dT=None):
    """`part_sides` of the stresses of `recover`: (nodes, parts, S (k, 6, nc)) or None."""
    tets, mat_of = np.asarray(tets), np.asarray(mat_of)
    return part_sides(tets, part_of, len(nodes),
                      lambda sel: recover(nodes, tets[sel], mat_of[sel], Ctab, U, alpha, dT)[0])


def von_mises(S: np.ndarray, axis: int = 1) -> np.ndarray:
    """von Mises of Voigt stresses xx yy zz xy xz yz with the 6 components on `axis` (default 1: S (n, 6, ...))."""
    sx, sy, sz, txy, txz, tyz = np.moveaxis(np.asarray(S), axis, 0)
    return np.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3 * (txy ** 2 + txz ** 2 + tyz ** 2))
