"""Reference elements: shape functions, derivatives and integration rules.

One table per element type serves assembly, residual, stress recovery and load integration.
tet10 = CalculiX C3D10 order with the 4 Gauss points of C3D10; tri6 = corners, mid-sides 01 12 20, 6-point rule (degree 4).
"""
from __future__ import annotations

import numpy as np

from feab.mesh.transfer import dshape, shape

GA, GB = 0.5854101966249685, 0.1381966011250105
TET_GAUSS4 = np.array([[GB, GB, GB], [GA, GB, GB], [GB, GA, GB], [GB, GB, GA]])
TET_W4 = 1.0 / 24.0


def tet10_N(r: float, s: float, t: float) -> np.ndarray:
    """(10,) shape functions at one local point (the formulas of `feab.mesh.transfer.shape`)."""
    return shape(np.array([[r, s, t]], float))[0]


def tet10_dN(r: float, s: float, t: float) -> np.ndarray:
    """(3, 10): derivatives by r, s, t."""
    return dshape(np.array([[r, s, t]], float))[0]


TET_N4 = np.ascontiguousarray(np.stack([tet10_N(*p) for p in TET_GAUSS4]))      # (4, 10)
TET_DN4 = np.ascontiguousarray(np.stack([tet10_dN(*p) for p in TET_GAUSS4]))    # (4, 3, 10)



def _collapsed_rule(n: int):
    """Gauss rule on the reference tet from an n x n x n Gauss rule on the cube (Duffy collapse); exact to degree 2n - 3."""
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = 0.5 * (x + 1), 0.5 * w
    pts, wts = [], []
    for a, wa in zip(x, w):
        for b, wb in zip(x, w):
            for c, wc in zip(x, w):
                pts.append([a, b * (1 - a), c * (1 - a) * (1 - b)])
                wts.append(wa * wb * wc * (1 - a) ** 2 * (1 - b))
    return np.array(pts), np.array(wts)


# mass / capacity rule: 64 points, exact to degree 5 (N_i N_j of a straight tet10 is degree 4)
TET_GAUSS64, TET_W64 = _collapsed_rule(4)
TET_N64 = np.ascontiguousarray(np.stack([tet10_N(*p) for p in TET_GAUSS64]))     # (64, 10)
TET_DN64 = np.ascontiguousarray(np.stack([tet10_dN(*p) for p in TET_GAUSS64]))   # (64, 3, 10)

# reference consistent mass of a straight tet10 (det J constant: M_e = det J * TET_MREF) and the HRZ share of every node
TET_MREF = np.ascontiguousarray(np.einsum("q,qi,qj->ij", TET_W64, TET_N64, TET_N64))        # (10, 10)
TET_WSUM = float(TET_W64.sum())                                                              # 1/6 (volume of the reference tet)
TET_HRZ = np.ascontiguousarray(np.diag(TET_MREF) / np.trace(TET_MREF))                       # (10,) sums to 1

# Gauss point q lies next to corner q: corner values from point values by inverting the linear interpolation
_L = np.array([[1 - p.sum(), *p] for p in TET_GAUSS4])                           # barycentric (u, r, s, t) of the points
TET_EXTRAP = np.ascontiguousarray(np.linalg.inv(_L))                             # corners = TET_EXTRAP @ points
TET_EDGES = np.array([[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]])          # mid-side nodes 4..9


def tri6_N(r: float, s: float) -> np.ndarray:
    u = 1 - r - s
    return np.array([u * (2 * u - 1), r * (2 * r - 1), s * (2 * s - 1), 4 * u * r, 4 * r * s, 4 * s * u])


def tri6_dN(r: float, s: float) -> np.ndarray:
    u = 1 - r - s
    return np.array([
        [-(4 * u - 1), 4 * r - 1, 0, 4 * (u - r), 4 * s, -4 * s],
        [-(4 * u - 1), 0, 4 * s - 1, -4 * r, 4 * r, 4 * (u - s)],
    ])


_a1, _w1 = 0.445948490915965, 0.223381589678011
_a2, _w2 = 0.091576213509771, 0.109951743655322
TRI_GAUSS6 = np.array([[_a1, _a1], [1 - 2 * _a1, _a1], [_a1, 1 - 2 * _a1],
                       [_a2, _a2], [1 - 2 * _a2, _a2], [_a2, 1 - 2 * _a2]])
TRI_W6 = 0.5 * np.array([_w1] * 3 + [_w2] * 3)
TRI_N6 = np.stack([tri6_N(*p) for p in TRI_GAUSS6])                             # (6, 6)
TRI_DN6 = np.stack([tri6_dN(*p) for p in TRI_GAUSS6])                           # (6, 2, 6)


def iso_C(E: float, nu: float) -> np.ndarray:
    """Isotropic elasticity (6, 6), Voigt xx yy zz xy xz yz, engineering shear."""
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    C = np.zeros((6, 6))
    C[:3, :3] = lam
    C[range(3), range(3)] += 2 * mu
    C[range(3, 6), range(3, 6)] = mu
    return C
