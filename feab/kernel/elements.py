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


def tri6_N(r, s) -> np.ndarray:
    """(..., 6) shape functions at the points (r, s) (scalars or arrays of one shape)."""
    u = 1 - r - s
    return np.stack([u * (2 * u - 1), r * (2 * r - 1), s * (2 * s - 1), 4 * u * r, 4 * r * s, 4 * s * u], axis=-1)


def tri6_dN(r, s) -> np.ndarray:
    """(..., 2, 6): derivatives by r, s."""
    u = 1 - r - s
    return np.stack([np.stack([-(4 * u - 1), 4 * r - 1, 0 * r, 4 * (u - r), 4 * s, -4 * s], axis=-1),
                     np.stack([-(4 * u - 1), 0 * r, 4 * s - 1, -4 * r, 4 * r, 4 * (u - s)], axis=-1)], axis=-2)


_a1, _w1 = 0.445948490915965, 0.223381589678011
_a2, _w2 = 0.091576213509771, 0.109951743655322
TRI_GAUSS6 = np.array([[_a1, _a1], [1 - 2 * _a1, _a1], [_a1, 1 - 2 * _a1],
                       [_a2, _a2], [1 - 2 * _a2, _a2], [_a2, 1 - 2 * _a2]])
TRI_W6 = 0.5 * np.array([_w1] * 3 + [_w2] * 3)
TRI_N6 = np.stack([tri6_N(*p) for p in TRI_GAUSS6])                             # (6, 6)
TRI_DN6 = np.stack([tri6_dN(*p) for p in TRI_GAUSS6])                           # (6, 2, 6)


def ortho_C(E1, E2, E3, nu12, nu13, nu23, G12, G13, G23) -> np.ndarray:
    """Orthotropic elasticity (6, 6) in its material axes, Voigt 11 22 33 12 13 23, engineering shear; nu_ij = the strain
    -eps_j / eps_i under sigma_i alone (nu_ji = nu_ij E_j / E_i). ValueError when it is not positive definite."""
    S = np.zeros((6, 6))
    S[0, 0], S[1, 1], S[2, 2] = 1 / E1, 1 / E2, 1 / E3
    S[0, 1] = S[1, 0] = -nu12 / E1
    S[0, 2] = S[2, 0] = -nu13 / E1
    S[1, 2] = S[2, 1] = -nu23 / E2
    S[3, 3], S[4, 4], S[5, 5] = 1 / G12, 1 / G13, 1 / G23
    if not (np.linalg.eigvalsh(S) > 0).all():
        raise ValueError("the orthotropic constants do not give a positive definite elasticity (check the Poisson's ratios: "
                         "nu12^2 < E1 / E2, nu13^2 < E1 / E3, nu23^2 < E2 / E3 and 1 - nu12 nu21 - nu23 nu32 - nu13 nu31 "
                         "- 2 nu21 nu32 nu13 > 0)")
    C = np.linalg.inv(S)
    return 0.5 * (C + C.T)


VOIGT = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))


def strain_rotation(R: np.ndarray) -> np.ndarray:
    """(6, 6) T with eps_local = T eps_global (Voigt xx yy zz xy xz yz, engineering shear) for the axes R (rows = the local
    axes in global coordinates)."""
    T = np.zeros((6, 6))
    for j, (k, m) in enumerate(VOIGT):
        e = np.zeros((3, 3))
        if k == m:
            e[k, k] = 1.0
        else:
            e[k, m] = e[m, k] = 0.5                        # engineering shear 1 = tensor 1/2
        el = R @ e @ R.T
        for i, (a, b) in enumerate(VOIGT):
            T[i, j] = el[a, b] if a == b else 2.0 * el[a, b]
    return T


def rotate_C(C_local: np.ndarray, R: np.ndarray) -> np.ndarray:
    """Elasticity of the material axes R (rows) in global axes: T^T C T (the energy eps^T C eps is the same in both)."""
    T = strain_rotation(np.asarray(R, float))
    C = T.T @ C_local @ T
    return 0.5 * (C + C.T)


def iso_C(E, nu) -> np.ndarray:
    """Isotropic elasticity, Voigt xx yy zz xy xz yz, engineering shear: (6, 6) of scalars E, nu, (m, 6, 6) of arrays (m,)
    (E and nu of the same shape)."""
    E, nu = np.asarray(E, float), np.asarray(nu, float)
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    C = np.zeros(E.shape + (6, 6))
    C[..., :3, :3] = lam[..., None, None]
    for i in range(3):
        C[..., i, i] += 2 * mu
        C[..., i + 3, i + 3] = mu
    return C


# ------------------------------------------------------------------------------------------------ hex20, wedge15, quad8 (CalculiX)
# Node orders of CalculiX C3D20 / C3D15 / S8 (= VTK 25 / 26 / 23). FEAB solves none of them itself: the tables give the
# consistent loads and volumes of a hex mesh whose analysis runs in CalculiX. Derivatives by the complex step (exact for
# polynomials).
HEX20_XI = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1],
                     [0, -1, -1], [1, 0, -1], [0, 1, -1], [-1, 0, -1], [0, -1, 1], [1, 0, 1], [0, 1, 1], [-1, 0, 1],
                     [-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0]], float)
QUAD8_XI = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1], [0, -1], [1, 0], [0, 1], [-1, 0]], float)
WEDGE15_EDGES = np.array([[0, 1], [1, 2], [2, 0], [3, 4], [4, 5], [5, 3], [0, 3], [1, 4], [2, 5]])     # mid-side nodes 6..14


def serendipity_N(x: np.ndarray, X: np.ndarray) -> np.ndarray:
    """(q, w) shape functions of the quadratic serendipity element (quad8 in 2D, hex20 in 3D) with the local node
    coordinates X (w, d) at the points x (q, d)."""
    d = X.shape[1]
    out = []
    for xi in X:
        f = np.prod([1 + x[:, k] * xi[k] if xi[k] else 1 - x[:, k] ** 2 for k in range(d)], axis=0)
        out.append(f * ((x @ xi) - (d - 1)) / 2 ** d if np.all(xi) else f / 2 ** (d - 1))
    return np.stack(out, axis=1)


def wedge15_N(x: np.ndarray) -> np.ndarray:
    """(q, 15) shape functions of the 15-node wedge at the points x (q, 3) = (r, s, zeta): triangle L = 1 - r - s, r, s;
    zeta = -1 at the corners 0-2, +1 at 3-5."""
    lam = np.stack([1 - x[:, 0] - x[:, 1], x[:, 0], x[:, 1]], axis=1)
    z = x[:, 2]
    out = []
    for i in range(6):
        li, zi = lam[:, i % 3], (-1.0 if i < 3 else 1.0)
        out.append(0.5 * li * ((2 * li - 1) * (1 + z * zi) - (1 - z * z)))
    for a, b in WEDGE15_EDGES[:6]:
        out.append(2 * lam[:, a % 3] * lam[:, b % 3] * (1 + z * (-1.0 if a < 3 else 1.0)))
    for a, _ in WEDGE15_EDGES[6:]:
        out.append(lam[:, a] * (1 - z * z))
    return np.stack(out, axis=1)


def complex_step(fn, x: np.ndarray) -> np.ndarray:
    """(q, d, w) derivatives of the shape functions fn(x (q, d)) -> (q, w) by the complex step."""
    h = 1e-30
    return np.stack([fn(x + 1j * h * np.eye(x.shape[1])[k]).imag / h for k in range(x.shape[1])], axis=1)


def _gauss_box(n: int, d: int) -> tuple[np.ndarray, np.ndarray]:
    g, w = np.polynomial.legendre.leggauss(n)
    pts = np.stack(np.meshgrid(*[g] * d, indexing="ij"), axis=-1).reshape(-1, d)
    return pts, np.prod(np.stack(np.meshgrid(*[w] * d, indexing="ij"), axis=-1).reshape(-1, d), axis=1)


_G3, _W3 = np.polynomial.legendre.leggauss(3)
QUAD_GAUSS9, QUAD_W9 = _gauss_box(3, 2)                                          # 3 x 3 Gauss
HEX_GAUSS27, HEX_W27 = _gauss_box(3, 3)                                          # 3 x 3 x 3 Gauss
WEDGE_GAUSS18 = np.array([[r, s, z] for r, s in TRI_GAUSS6 for z in _G3])        # 6-point triangle x 3-point Gauss
WEDGE_W18 = np.array([wt * wz for wt in TRI_W6 for wz in _W3])
QUAD_N8 = serendipity_N(QUAD_GAUSS9, QUAD8_XI)                                   # (9, 8)
QUAD_DN8 = complex_step(lambda x: serendipity_N(x, QUAD8_XI), QUAD_GAUSS9.astype(complex)).real   # (9, 2, 8)
HEX_N20 = serendipity_N(HEX_GAUSS27, HEX20_XI)                                   # (27, 20)
HEX_DN20 = complex_step(lambda x: serendipity_N(x, HEX20_XI), HEX_GAUSS27.astype(complex)).real   # (27, 3, 20)
WEDGE_N15 = wedge15_N(WEDGE_GAUSS18)                                             # (18, 15)
WEDGE_DN15 = complex_step(wedge15_N, WEDGE_GAUSS18.astype(complex)).real         # (18, 3, 15)
