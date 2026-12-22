"""Own shell element of FEAB on the tri6 mesh: 6 DOFs per node (u v w and the rotations rx ry rz).

- Membrane: the six-node plane stress triangle on the element projected onto the plane of its corners (the in-plane
  components of the six translations): quadratic, exact for in-plane bending (cantilever strip 20 x 2 elements: 0.9965 of
  Timoshenko). A membrane on the curved tri6 locks in curved shells (measured, Scordelis-Lo roof: 0.25 / 0.51 / 0.79 of
  the reference on 4 / 8 / 16 elements), Allman's facet membrane is 2 - 4 % too stiff in in-plane bending: both left.
- Bending: DKT (discrete Kirchhoff triangle, Batoz, Bathe and Ho 1980 [1]) on each of the four flat facets of the tri6
  (corner - mid-side - mid-side, and the middle one); the DOFs of a corner are w, rx = dw/dy, ry = -dw/dx (right-hand
  rotations about the local axes), the curvatures kappa = -(w,xx, w,yy, 2 w,xy) linear, integrated by 3 points (exact).
  No transverse shear (thin shells: a strip t / b = 0.5 is 0.37 % stiffer than the S6 of CalculiX).
- Drilling rotation (about the normal): tied to the rotation of the membrane field at the facet centroid by the penalty
  gamma G t A_f (mean rz of the facet corners - 1/2 (v,x - u,y))^2 / 2 (Hughes and Brezzi [2], gamma = G: `DRILL_PENALTY`;
  measured: no effect on the benchmarks from 1e-3 to 1, and it keeps spurious drilling modes out of the spectrum).
- Section: [N; M] = [A B; B D] [eps0; kappa] about the reference surface (the mesh): a plain wall A = t C, D = t^3 / 12 C
  (C = plane stress), a layup the A B D of `feab.kernel.laminate`; the offset of the mid-surface z_m (at x + z_m n) moves
  them: B' = B + z_m A, D' = D + 2 z_m B + z_m^2 A. Membrane and bending are integrated together at the 3 points of every
  facet, so B couples them.
- Mass: lumped per facet: rho_t A / 3 on the translations of each corner, (rho t^3 / 12 + rho_t z_m^2) A / 3 on the three
  rotations.
- Benchmarks (tests/test_shell_own.py): square plate under uniform load 16 x 16: simply supported 0.9994, clamped 1.002
  of Kirchhoff; Scordelis-Lo roof 4 / 8 / 16 elements: 1.031 / 1.001 / 0.995 of 0.3024.

Axes: element = the corner plane (z = (x1 - x0) x (x2 - x0)), x = side 0-1 or a given direction projected; facet = its own
plane with x = the element x projected. Everything is vectorized over the elements (arrays (n, ...)).

Sources: [1] J.-L. Batoz, K.-J. Bathe, L.-W. Ho: A study of three-node triangular plate bending elements. IJNME 15 (1980)
1771-1812. [2] T. J. R. Hughes, F. Brezzi: On drilling degrees of freedom. CMAME 72 (1989) 105-121.
"""
from __future__ import annotations

import numpy as np

from feab.mesh.small import inv2

DRILL_PENALTY = 1.0                      # gamma of the drilling penalty (x G t A; Hughes and Brezzi: gamma = G)
DRILL_CORNER = 1e-4      # share of that penalty taken at every facet corner by itself: the facet means alone leave two drilling
                         # patterns (1, -1, 0 on a mesh whose nodes take three colours: a regular one) without stiffness
# 3-point rule (area coordinates of the mid-sides, weight 1/3 of the area): exact for quadratic integrands
G3 = (np.array([[0.5, 0.0], [0.5, 0.5], [0.0, 0.5]]), np.full(3, 1.0 / 3.0))
TRI6_SUB = np.array([[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]])    # the four facets of a tri6 (corners 0 1 2, mid 3 4 5)


def facet_axes(X: np.ndarray, ref: np.ndarray | None = None) -> np.ndarray:
    """Local axes (n, 3, 3) (rows x y z) of the facets X (n, 3, 3): z = the normal, x = `ref` (n, 3) projected onto the
    plane when given (else the side 1-2), y = z x x."""
    z = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
    z /= np.linalg.norm(z, axis=1, keepdims=True)
    x = X[:, 1] - X[:, 0] if ref is None else np.asarray(ref, float) * np.ones((len(X), 3))
    x = x - np.einsum("ni,ni->n", x, z)[:, None] * z
    x /= np.linalg.norm(x, axis=1, keepdims=True)
    return np.stack([x, np.cross(z, x), z], axis=1)


def local_xy(X: np.ndarray, R: np.ndarray) -> np.ndarray:
    """(n, 3, 2) corner coordinates in the facet axes (corner 1 at the origin)."""
    d = X - X[:, :1]
    return np.einsum("nki,nai->nak", R[:, :2], d)


def _tri6_N(xi, eta):
    """Quadratic shape functions N1 ... N6 and their derivatives (d/dxi, d/deta) at (xi, eta); node 1 (0, 0), 2 (1, 0),
    3 (0, 1), 4 = mid of 2-3, 5 = mid of 3-1, 6 = mid of 1-2 (the DKT numbering)."""
    z = 1.0 - xi - eta
    N = np.array([z * (2 * z - 1), xi * (2 * xi - 1), eta * (2 * eta - 1), 4 * xi * eta, 4 * eta * z, 4 * xi * z])
    dxi = np.array([-(4 * z - 1), 4 * xi - 1, 0.0, 4 * eta, -4 * eta, 4 * (z - xi)])
    deta = np.array([-(4 * z - 1), 0.0, 4 * eta - 1, 4 * xi, 4 * (z - eta), -4 * xi])
    return N, dxi, deta


def _dkt_coefficients(xy: np.ndarray):
    """a b c d e (n, 3) of the sides 4 (2-3), 5 (3-1), 6 (1-2) of the DKT element [1]."""
    i, j = np.array([1, 2, 0]), np.array([2, 0, 1])
    xij = xy[:, i, 0] - xy[:, j, 0]
    yij = xy[:, i, 1] - xy[:, j, 1]
    l2 = xij ** 2 + yij ** 2
    a = -xij / l2
    b = 0.75 * xij * yij / l2
    c = (0.25 * xij ** 2 - 0.5 * yij ** 2) / l2
    d = -yij / l2
    e = (0.25 * yij ** 2 - 0.5 * xij ** 2) / l2
    return a, b, c, d, e


def _dkt_H(N: np.ndarray, coef) -> tuple[np.ndarray, np.ndarray]:
    """Hx, Hy (n, 9) (or the derivatives, given dN) of the DKT element: beta_x = Hx U, beta_y = Hy U, U = (w1 rx1 ry1 ...)."""
    a, b, c, d, e = coef
    N1, N2, N3, N4, N5, N6 = (np.broadcast_to(v, a[:, 0].shape) for v in N)
    a4, a5, a6 = a.T
    b4, b5, b6 = b.T
    c4, c5, c6 = c.T
    d4, d5, d6 = d.T
    e4, e5, e6 = e.T
    Hx = np.stack([1.5 * (a6 * N6 - a5 * N5), b5 * N5 + b6 * N6, N1 - c5 * N5 - c6 * N6,
                   1.5 * (a4 * N4 - a6 * N6), b6 * N6 + b4 * N4, N2 - c6 * N6 - c4 * N4,
                   1.5 * (a5 * N5 - a4 * N4), b4 * N4 + b5 * N5, N3 - c4 * N4 - c5 * N5], axis=1)
    Hy = np.stack([1.5 * (d6 * N6 - d5 * N5), -N1 + e5 * N5 + e6 * N6, -b5 * N5 - b6 * N6,
                   1.5 * (d4 * N4 - d6 * N6), -N2 + e6 * N6 + e4 * N4, -b6 * N6 - b4 * N4,
                   1.5 * (d5 * N5 - d4 * N4), -N3 + e4 * N4 + e5 * N5, -b4 * N4 - b5 * N5], axis=1)
    return Hx, Hy


def _jac(xy: np.ndarray):
    """d(xi, eta)/d(x, y) of the linear map (n, 2, 2) and the area (n,)."""
    x21, y21 = xy[:, 1, 0] - xy[:, 0, 0], xy[:, 1, 1] - xy[:, 0, 1]
    x31, y31 = xy[:, 2, 0] - xy[:, 0, 0], xy[:, 2, 1] - xy[:, 0, 1]
    det = x21 * y31 - x31 * y21
    inv = np.stack([np.stack([y31, -x31], axis=1), np.stack([-y21, x21], axis=1)], axis=1) / det[:, None, None]
    return inv, 0.5 * det        # inv[:, r, c]: d(xi_r) / d(x_c)


def dkt_B(xy: np.ndarray, xi: float, eta: float) -> np.ndarray:
    """Curvature matrix (n, 3, 9) of the DKT element at (xi, eta)."""
    coef = _dkt_coefficients(xy)
    _, dxi, deta = _tri6_N(xi, eta)
    Hx_xi, Hy_xi = _dkt_H(dxi, coef)
    Hx_eta, Hy_eta = _dkt_H(deta, coef)
    inv, _ = _jac(xy)
    gx = lambda f_xi, f_eta, c: inv[:, 0, c, None] * f_xi + inv[:, 1, c, None] * f_eta   # noqa: E731
    return np.stack([gx(Hx_xi, Hx_eta, 0), gx(Hy_xi, Hy_eta, 1), gx(Hx_xi, Hx_eta, 1) + gx(Hy_xi, Hy_eta, 0)], axis=1)


TRI6_PARAM = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]])   # FEAB tri6 nodes (r, s)


def _tri6_dN_rs(r: float, s: float) -> np.ndarray:
    """(2, 6) derivatives d/dr, d/ds of the FEAB tri6 shape functions (corners 0 1 2, mid-sides 3 = 0-1, 4 = 1-2, 5 = 2-0)."""
    u = 1 - r - s
    return np.array([[-(4 * u - 1), 4 * r - 1, 0, 4 * (u - r), 4 * s, -4 * s],
                     [-(4 * u - 1), 0, 4 * s - 1, -4 * r, 4 * r, 4 * (u - s)]])


def _surface_gradient(X6: np.ndarray, r: float, s: float, R: np.ndarray) -> np.ndarray:
    """(n, 2, 6): d N_a / d x1, d N_a / d x2 along the in-plane axes R[:, 0], R[:, 1] of the tri6 surface X6 at (r, s)."""
    dN = _tri6_dN_rs(r, s)                                     # (2, 6)
    g = np.einsum("ka,nai->nki", dN, X6)                       # (n, 2, 3): dX/dr, dX/ds
    J = np.stack([np.einsum("nki,ni->nk", g, R[:, 0]), np.einsum("nki,ni->nk", g, R[:, 1])], axis=2)   # (n, rs, x1 x2)
    return np.einsum("nck,ka->nca", inv2(J)[0], dN)


def membrane_B(X6: np.ndarray, r: float, s: float, R: np.ndarray) -> np.ndarray:
    """Membrane strains (eps_11, eps_22, gamma_12) in the in-plane axes R[:, 0], R[:, 1] (R (n, 3, 3) rows) of the
    quadratic tri6 surface X6 (n, 6, 3) at (r, s): (n, 3, 18), DOFs ux uy uz of the six nodes (global). The displacement
    field is the tri6 interpolation of the nodal translations; its gradient along the surface is taken in the given axes."""
    dx = _surface_gradient(X6, r, s, R)
    e1, e2 = R[:, 0], R[:, 1]
    B = np.zeros((len(X6), 3, 18))
    for a in range(6):
        sl = slice(3 * a, 3 * a + 3)
        B[:, 0, sl] = dx[:, 0, a, None] * e1
        B[:, 1, sl] = dx[:, 1, a, None] * e2
        B[:, 2, sl] = dx[:, 1, a, None] * e1 + dx[:, 0, a, None] * e2
    return B


def _rotation_row(X6: np.ndarray, r: float, s: float, R: np.ndarray) -> np.ndarray:
    """(n, 18): the rotation about the normal R[:, 2] of the membrane field (1/2 (e2 . u,1 - e1 . u,2)) at (r, s)."""
    dx = _surface_gradient(X6, r, s, R)
    e1, e2 = R[:, 0], R[:, 1]
    row = np.zeros((len(X6), 18))
    for a in range(6):
        row[:, 3 * a:3 * a + 3] = 0.5 * (dx[:, 0, a, None] * e2 - dx[:, 1, a, None] * e1)
    return row


TRANS = (6 * np.arange(6)[:, None] + np.arange(3)[None, :]).ravel()     # element DOFs (of 36) of the translations


def _bending_B(Bb_loc: np.ndarray, R: np.ndarray) -> np.ndarray:
    """(n, 3, 18) curvatures from the global DOFs (u r) of the three facet corners: w = z . u, rx = x . r, ry = y . r."""
    Bb = np.zeros((len(R), 3, 18))
    for c in range(3):
        Bb[:, :, 6 * c:6 * c + 3] += Bb_loc[:, :, 3 * c, None] * R[:, None, 2]
        Bb[:, :, 6 * c + 3:6 * c + 6] += Bb_loc[:, :, 3 * c + 1, None] * R[:, None, 0] + Bb_loc[:, :, 3 * c + 2, None] * R[:, None, 1]
    return Bb


def element_axes(X6: np.ndarray, ref: np.ndarray | None = None) -> np.ndarray:
    """(n, 3, 3) axes of tri6 elements: the plane of the three corners (z = its normal), x = `ref` projected (else the side
    0-1), y = z x x."""
    return facet_axes(X6[:, :3], ref)


def projected(X6: np.ndarray, Rb: np.ndarray) -> np.ndarray:
    """The six nodes moved onto the plane of the corners along its normal Rb[:, 2] (the membrane geometry)."""
    return X6 - np.einsum("nai,ni->na", X6 - X6[:, :1], Rb[:, 2])[:, :, None] * Rb[:, None, 2]


def element_K(X6: np.ndarray, ABD: np.ndarray, G_t: np.ndarray, ref: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Stiffness (n, 36, 36) of tri6 shell elements in global DOFs (ux uy uz rx ry rz of the six nodes) and the axes (n, 5,
    3, 3): the element (corner plane) and its four facets. Membrane: the six-node plane triangle on the element projected
    onto its corner plane (the in-plane components of the six translations, `membrane_B`, exact for in-plane bending);
    bending: DKT of each flat facet (`TRI6_SUB`, axes with x = the element x projected); both at the 3 points of every
    facet with the section ABD (n, 6, 6) in the element axes; the drilling penalty DRILL_PENALTY G t A_f (mean rotation of
    the facet corners about the element normal - the rotation of the membrane field at the facet centroid)^2 / 2."""
    n = len(X6)
    K = np.zeros((n, 36, 36))
    axes = np.zeros((n, 5, 3, 3))
    Rb = element_axes(X6, ref)
    Xp = projected(X6, Rb)
    axes[:, 0] = Rb
    for f, sub in enumerate(TRI6_SUB):
        P = X6[:, sub]
        R = facet_axes(P, Rb[:, 0])
        axes[:, f + 1] = R
        xy = local_xy(P, R)
        _, area = _jac(xy)
        corner = (6 * sub[:, None] + np.arange(6)[None, :]).ravel()          # the 18 element DOFs of the facet corners
        pr = TRI6_PARAM[sub]                                                  # parametric points of the facet corners
        for (l2, l3), w in zip(*G3):
            r, s = (1 - l2 - l3) * pr[0] + l2 * pr[1] + l3 * pr[2]
            Bfull = np.zeros((n, 6, 36))
            Bfull[:, :3, TRANS] = membrane_B(Xp, r, s, Rb)
            Bfull[:, 3:, corner] += _bending_B(dkt_B(xy, l2, l3), R)
            K += (w * area)[:, None, None] * np.matmul(Bfull.swapaxes(1, 2), np.matmul(ABD, Bfull))
        p = np.zeros((n, 36))
        p[:, TRANS] = -_rotation_row(Xp, *(pr.mean(axis=0)), Rb)
        for c in range(3):
            p[:, 6 * sub[c] + 3:6 * sub[c] + 6] += Rb[:, 2] / 3.0
        K += (DRILL_PENALTY * G_t * area)[:, None, None] * (p[:, :, None] * p[:, None, :])
        for c in range(3):
            p = np.zeros((n, 36))
            p[:, TRANS] = -_rotation_row(Xp, *pr[c], Rb)
            p[:, 6 * sub[c] + 3:6 * sub[c] + 6] = Rb[:, 2]
            K += (DRILL_CORNER * DRILL_PENALTY * G_t * area / 3)[:, None, None] * (p[:, :, None] * p[:, None, :])
    return K, axes


def thermal_load(X6: np.ndarray, NM: np.ndarray, dT: np.ndarray, axes: np.ndarray) -> np.ndarray:
    """(n, 36, nc) nodal loads int B^T (N_T, M_T) dT dA of tri6 elements: `NM` (n, 6) = the section forces and moments per
    kelvin of a hindered expansion (element axes, about the reference surface), dT (n, 6, nc) = the nodal temperature
    changes; the points and the B matrices are those of `element_K`."""
    from feab.kernel.elements import tri6_N
    out = np.zeros((len(X6), 36, dT.shape[2]))
    Rb = axes[:, 0]
    Xp = projected(X6, Rb)
    for f, sub in enumerate(TRI6_SUB):
        R = axes[:, f + 1]
        xy = local_xy(X6[:, sub], R)
        _, area = _jac(xy)
        corner = (6 * sub[:, None] + np.arange(6)[None, :]).ravel()
        pr = TRI6_PARAM[sub]
        for (l2, l3), w in zip(*G3):
            r, s = (1 - l2 - l3) * pr[0] + l2 * pr[1] + l3 * pr[2]
            fe = np.zeros((len(X6), 36))
            fe[:, TRANS] = np.einsum("nij,ni->nj", membrane_B(Xp, r, s, Rb), NM[:, :3])
            fe[:, corner] += np.einsum("nij,ni->nj", _bending_B(dkt_B(xy, l2, l3), R), NM[:, 3:])
            out += (w * area)[:, None, None] * fe[:, :, None] * np.einsum("a,nac->nc", tri6_N(r, s), dT)[:, None, :]
    return out


def element_strains(X6: np.ndarray, U: np.ndarray, axes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Membrane strains (element axes) and curvatures (facet axes) (n, 4, 3, 3) (facet, corner, component) at the corners
    of the facets, from the element DOFs U (n, 36) and the axes of `element_K`."""
    n = len(X6)
    eps, kap = np.zeros((n, 4, 3, 3)), np.zeros((n, 4, 3, 3))
    Rb = axes[:, 0]
    Xp = projected(X6, Rb)
    for f, sub in enumerate(TRI6_SUB):
        R = axes[:, f + 1]
        xy = local_xy(X6[:, sub], R)
        corner = (6 * sub[:, None] + np.arange(6)[None, :]).ravel()
        for c, (l2, l3) in enumerate(((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))):
            r, s = TRI6_PARAM[sub[c]]
            eps[:, f, c] = np.einsum("nij,nj->ni", membrane_B(Xp, r, s, Rb), U[:, TRANS])
            kap[:, f, c] = np.einsum("nij,nj->ni", _bending_B(dkt_B(xy, l2, l3), R), U[:, corner])
    return eps, kap


def element_mass(X6: np.ndarray, rho_t: np.ndarray, rot: np.ndarray) -> np.ndarray:
    """Lumped masses (n, 6, 6) of tri6 shell elements: per facet rho_t A / 3 on the translations of each corner and
    rot A / 3 (rot = rho t^3 / 12 + rho_t z_m^2 per area) on the three rotations."""
    out = np.zeros((len(X6), 6, 6))
    for sub in TRI6_SUB:
        P = X6[:, sub]
        A = 0.5 * np.linalg.norm(np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), axis=1)
        for c in sub:
            out[:, c, :3] += (rho_t * A / 3)[:, None]
            out[:, c, 3:] += (rot * A / 3)[:, None]
    return out


def section_ABD(A: np.ndarray, B: np.ndarray, D: np.ndarray, z_m: np.ndarray) -> np.ndarray:
    """(n, 6, 6) [A B; B D] about the reference surface for the mid-surface at z_m (n,) from it."""
    zm = np.asarray(z_m, float)[:, None, None]
    out = np.zeros((len(zm), 6, 6))
    out[:, :3, :3] = A
    out[:, :3, 3:] = out[:, 3:, :3] = B + zm * A
    out[:, 3:, 3:] = D + 2 * zm * B + zm ** 2 * A
    return out


def plane_stress(E, nu) -> np.ndarray:
    """(n, 3, 3) plane stress matrices of E, nu (n,)."""
    E, nu = np.atleast_1d(np.asarray(E, float)), np.atleast_1d(np.asarray(nu, float))
    C = np.zeros((len(E), 3, 3))
    f = E / (1 - nu ** 2)
    C[:, 0, 0] = C[:, 1, 1] = f
    C[:, 0, 1] = C[:, 1, 0] = f * nu
    C[:, 2, 2] = f * (1 - nu) / 2
    return C
