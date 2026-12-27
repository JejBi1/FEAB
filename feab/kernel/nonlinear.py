"""Geometrically nonlinear tet10 (total Lagrangian, St. Venant-Kirchhoff): internal forces and the tangent stiffness for
large displacements and rotations with a linear elastic material between the second Piola-Kirchhoff stress S and the
Green-Lagrange strain E (the material law of CalculiX *ELASTIC with NLGEOM).

At a Gauss point of the reference element (the 4 points of the linear stiffness, `assembly.element_K`):
    H = grad_X u = sum_i u_i (x) G_i,  F = I + H,  E = (H + H^T + H^T H) / 2  (Voigt xx yy zz 2xy 2xz 2yz),  S = C E
    B (6 x 30), column 3i + a:  (F_a0 G_0i, F_a1 G_1i, F_a2 G_2i, F_a0 G_1i + F_a1 G_0i, F_a0 G_2i + F_a2 G_0i,
                                 F_a1 G_2i + F_a2 G_1i)          (the variation of E; F = I gives the linear B)
    f_int = int B^T S dV,   K_T = int B^T C B dV + K_sigma,   K_sigma[3i + a, 3j + b] = delta_ab int G_i^T S G_j dV.
The loads are dead loads on the reference configuration (consistent nodal forces of `dm.F`: a force on a face is a
nominal traction). Deterministic: the element matrices of a batch are computed in parallel and added in ascending element
order on one thread, like the linear assembly.
"""
from __future__ import annotations

import numba as nb
import numpy as np

from feab.kernel.assembly import _scatter_rows, chunks, element_G, owners
from feab.kernel.elements import TET_DN4, TET_W4


@nb.njit(cache=True)
def element_tl(X, C, ue, DN4, w, Ke, fe, G, B, CB, Smean):
    """Tangent Ke (30, 30), internal force fe (30,) and the mean PK2 stress Smean (6,) of a tet10 at the displacements ue
    (30,); returns the smallest det J. G (3, 10), B (6, 30), CB (6, 30): scratch."""
    for i in range(30):
        fe[i] = 0.0
        for j in range(30):
            Ke[i, j] = 0.0
    for r in range(6):
        Smean[r] = 0.0
    dmin = 1e300
    vol = 0.0
    for q in range(4):
        det = element_G(X, DN4[q], G)
        if det < dmin:
            dmin = det
        f = det * w
        vol += f
        H = np.zeros((3, 3))
        for i in range(10):
            for a in range(3):
                for b in range(3):
                    H[a, b] += ue[3 * i + a] * G[b, i]
        Fd = np.eye(3) + H
        Ev = np.empty(6)
        Ev[0] = H[0, 0] + 0.5 * (H[0, 0] ** 2 + H[1, 0] ** 2 + H[2, 0] ** 2)
        Ev[1] = H[1, 1] + 0.5 * (H[0, 1] ** 2 + H[1, 1] ** 2 + H[2, 1] ** 2)
        Ev[2] = H[2, 2] + 0.5 * (H[0, 2] ** 2 + H[1, 2] ** 2 + H[2, 2] ** 2)
        Ev[3] = H[0, 1] + H[1, 0] + H[0, 0] * H[0, 1] + H[1, 0] * H[1, 1] + H[2, 0] * H[2, 1]
        Ev[4] = H[0, 2] + H[2, 0] + H[0, 0] * H[0, 2] + H[1, 0] * H[1, 2] + H[2, 0] * H[2, 2]
        Ev[5] = H[1, 2] + H[2, 1] + H[0, 1] * H[0, 2] + H[1, 1] * H[1, 2] + H[2, 1] * H[2, 2]
        S = C @ Ev
        for r in range(6):
            Smean[r] += S[r] * f
        for i in range(10):
            g0, g1, g2 = G[0, i], G[1, i], G[2, i]
            for a in range(3):
                c = 3 * i + a
                B[0, c] = Fd[a, 0] * g0
                B[1, c] = Fd[a, 1] * g1
                B[2, c] = Fd[a, 2] * g2
                B[3, c] = Fd[a, 0] * g1 + Fd[a, 1] * g0
                B[4, c] = Fd[a, 0] * g2 + Fd[a, 2] * g0
                B[5, c] = Fd[a, 1] * g2 + Fd[a, 2] * g1
        for r in range(6):
            for c in range(30):
                s = 0.0
                for k in range(6):
                    s += C[r, k] * B[k, c]
                CB[r, c] = s
        for c in range(30):
            s = 0.0
            for r in range(6):
                s += B[r, c] * S[r]
            fe[c] += s * f
            for d in range(c, 30):
                s = 0.0
                for r in range(6):
                    s += B[r, c] * CB[r, d]
                Ke[c, d] += s * f
        for i in range(10):                                  # geometric part: G_i^T S G_j on the diagonal blocks
            for j in range(i, 10):
                s = (G[0, i] * (S[0] * G[0, j] + S[3] * G[1, j] + S[4] * G[2, j])
                     + G[1, i] * (S[3] * G[0, j] + S[1] * G[1, j] + S[5] * G[2, j])
                     + G[2, i] * (S[4] * G[0, j] + S[5] * G[1, j] + S[2] * G[2, j])) * f
                for a in range(3):
                    Ke[3 * i + a, 3 * j + a] += s
    for c in range(30):
        for d in range(c):
            Ke[c, d] = Ke[d, c]
    for r in range(6):
        Smean[r] /= vol
    return dmin


@nb.njit(parallel=True, cache=True)
def _batch_tl(nodes, tets, start, count, mat_of, Ctab, U, DN4, w, Ke_all, fe_all, Sel, dmins):
    """`element_tl` of the elements start .. start + count in parallel (Sel: the row of each element)."""
    for k in nb.prange(count):
        e = start + k
        X = np.empty((10, 3))
        ue = np.empty(30)
        G = np.empty((3, 10))
        B = np.empty((6, 30))
        CB = np.empty((6, 30))
        for i in range(10):
            n = tets[e, i]
            for c in range(3):
                X[i, c] = nodes[n, c]
                ue[3 * i + c] = U[3 * n + c]
        dmins[k] = element_tl(X, Ctab[mat_of[e]], ue, DN4, w, Ke_all[k], fe_all[k], G, B, CB, Sel[e])


@nb.njit(parallel=True, cache=True)
def _scatter_tl(tets, start, count, free, indptr, indices, data, fint, Ke_all, fe_all, g0, own, nt):
    """Add a batch of `_batch_tl` in element order; thread t writes the rows and forces of its nodes (`assembly.owners`).
    g0 = zeros (3n,): no prescribed values (the tangent of the Newton correction)."""
    for t in nb.prange(nt):
        dof = np.empty(30, np.int64)
        fr = np.empty(30, np.int64)
        rhs0 = np.zeros(1)
        for k in range(count):
            e = start + k
            mine = False
            for i in range(10):
                n = tets[e, i]
                for c in range(3):
                    dof[3 * i + c] = 3 * n + c
                    fr[3 * i + c] = free[3 * n + c]
                if own[n] == t:
                    mine = True
                    for c in range(3):
                        fint[3 * n + c] += fe_all[k, 3 * i + c]
            if mine:
                _scatter_rows(Ke_all[k], dof, fr, t, own, g0, indptr, indices, data, rhs0)


def tangent(nodes, tets, mat_of, Ctab, U: np.ndarray, free, indptr, indices) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """(K_T data on the upper CSR pattern of the free DOFs, internal forces (3n,) of every DOF, the mean PK2 stress of every
    element (m, 6), the smallest det J) at the displacements U (3n,)."""
    data = np.zeros(len(indices))
    fint = np.zeros(3 * len(nodes))
    Sel = np.zeros((len(tets), 6))
    tets64, mat64, U = tets.astype(np.int64, order="C"), mat_of.astype(np.int64), np.ascontiguousarray(U, float)
    size, parts = chunks(len(tets64))
    Ke, fe, dm = np.empty((size, 30, 30)), np.empty((size, 30)), np.empty(size)
    dmin, g0, (own, nt) = 1e300, np.zeros(3 * len(nodes)), owners(len(nodes))
    for s, c in parts:
        _batch_tl(nodes, tets64, s, c, mat64, Ctab, U, TET_DN4, TET_W4, Ke, fe, Sel, dm)
        dmin = float(np.fmin.reduce(dm[:c], initial=dmin))
        _scatter_tl(tets64, s, c, free, indptr, indices, data, fint, Ke, fe, g0, own, nt)
    return data, fint, Sel, dmin
