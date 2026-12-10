"""Classical lamination theory (CLT) of a layered shell and the first-ply failure criteria.

Plane stress of a ply in its axes 1 (fibre), 2, engineering shear: sigma = Q eps, Q = the reduced stiffness of E1, E2,
nu12, G12. A ply at the angle theta (about the shell normal, from the 0 deg reference direction to the fibre) has
Qbar = T^-1 Q T^-T in the laminate axes (x = reference, y = normal x reference). Plies are listed from the bottom
(-t/2, the side opposite to the element normal) to the top; z is measured from the mid-plane of the laminate.

    A = sum Qbar_k (z_k+1 - z_k),  B = 1/2 sum Qbar_k (z_k+1^2 - z_k^2),  D = 1/3 sum Qbar_k (z_k+1^3 - z_k^3)
    eps(z) = eps0 + z kappa,  [N; M] = [A B; B D] [eps0; kappa]

Failure of a ply with the stresses (sigma1, sigma2, tau12) and the strengths Xt, Xc, Yt, Yc, S (all positive): the
reserve factor R = the factor on the (proportional) load at which the criterion reaches 1, failure index FI = 1 / R:
- max_stress: R = min(X / |sigma1|, Y / |sigma2|, S / |tau12|) with the tension or compression strength of the sign;
- tsai_hill: sigma1^2 / X^2 - sigma1 sigma2 / X^2 + sigma2^2 / Y^2 + tau12^2 / S^2 = 1 / R^2 (X, Y of the sign);
- tsai_wu: F1 s1 + F2 s2 + F11 s1^2 + F22 s2^2 + F66 t^2 + 2 F12 s1 s2, F12 = -1/2 sqrt(F11 F22): the quadratic in R
  a R^2 + b R = 1 (a = the quadratic part, b = the linear part).
"""
from __future__ import annotations

import numpy as np

from feab.mesh.small import inv2

CRITERIA = ("tsai_wu", "tsai_hill", "max_stress")


class LaminateError(ValueError):
    pass


def reduced_stiffness(E1: float, E2: float, nu12: float, G12: float) -> np.ndarray:
    """Q (3, 3) of a ply in its axes (plane stress, engineering shear)."""
    if min(E1, E2, G12) <= 0:
        raise LaminateError("a ply needs E1, E2 and G12 > 0")
    nu21 = nu12 * E2 / E1
    d = 1.0 - nu12 * nu21
    if d <= 0:
        raise LaminateError("the Poisson's ratios of a ply give no positive stiffness")
    return np.array([[E1 / d, nu12 * E2 / d, 0.0], [nu12 * E2 / d, E2 / d, 0.0], [0.0, 0.0, G12]])


def strain_rotation(theta_deg) -> np.ndarray:
    """T_eps (..., 3, 3): laminate strains (eps_x, eps_y, gamma_xy) -> ply strains (eps_1, eps_2, gamma_12) of a ply at theta."""
    t = np.radians(np.asarray(theta_deg, float))
    c, s = np.cos(t), np.sin(t)
    return np.stack([np.stack([c * c, s * s, c * s], -1), np.stack([s * s, c * c, -c * s], -1),
                     np.stack([-2 * c * s, 2 * c * s, c * c - s * s], -1)], -2)


def q_bar(Q: np.ndarray, theta_deg: float) -> np.ndarray:
    """Qbar (3, 3) of a ply at theta in the laminate axes: T_eps^T Q T_eps (energy: eps^T Qbar eps = eps_ply^T Q eps_ply)."""
    T = strain_rotation(theta_deg)
    return T.T @ Q @ T


def interfaces(thicknesses) -> np.ndarray:
    """z of the ply faces (n + 1,) from the bottom -t/2 to the top +t/2."""
    t = np.asarray(thicknesses, float)
    if not len(t) or (t <= 0).any():
        raise LaminateError("every ply needs a thickness > 0")
    z = np.concatenate([[0.0], np.cumsum(t)])
    return z - z[-1] / 2


def abd(Qs: list[np.ndarray], thicknesses, angles) -> np.ndarray:
    """The 6 x 6 [A B; B D] of the plies (bottom to top)."""
    z = interfaces(thicknesses)
    A, B, D = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))
    for Q, th, z0, z1 in zip(Qs, angles, z[:-1], z[1:]):
        Qb = q_bar(Q, th)
        A += Qb * (z1 - z0)
        B += Qb * (z1 ** 2 - z0 ** 2) / 2
        D += Qb * (z1 ** 3 - z0 ** 3) / 3
    return np.block([[A, B], [B, D]])


def ply_stresses(eps_bot: np.ndarray, eps_top: np.ndarray, Qs, thicknesses, angles) -> np.ndarray:
    """Ply stresses (sigma1, sigma2, tau12) at the bottom and top face of every ply: (..., n_ply, 2, 3) from the laminate
    strains (..., 3) at the bottom (-t/2) and top (+t/2) faces (linear through the thickness)."""
    z = interfaces(thicknesses)
    h = z[-1] - z[0]
    eb, et = np.asarray(eps_bot, float), np.asarray(eps_top, float)
    out = []
    for Q, th, z0, z1 in zip(Qs, angles, z[:-1], z[1:]):
        T = strain_rotation(th)
        out.append(np.stack([(eb + (zz - z[0]) / h * (et - eb)) @ T.T @ Q.T for zz in (z0, z1)], axis=-2))
    return np.stack(out, axis=-3)


def reserve_factor(sig: np.ndarray, strengths, criterion: str = "tsai_wu") -> np.ndarray:
    """R (...) of the ply stresses sig (..., 3) and strengths (Xt, Xc, Yt, Yc, S); inf = no stress."""
    if criterion not in CRITERIA:
        raise LaminateError(f"criterion {criterion!r} is not one of {', '.join(CRITERIA)}")
    Xt, Xc, Yt, Yc, S = (float(x) for x in strengths)
    if min(Xt, Xc, Yt, Yc, S) <= 0:
        raise LaminateError("the ply strengths Xt, Xc, Yt, Yc, S must be > 0")
    s1, s2, t = (np.asarray(sig, float)[..., i] for i in range(3))
    X, Y = np.where(s1 >= 0, Xt, Xc), np.where(s2 >= 0, Yt, Yc)
    with np.errstate(divide="ignore", invalid="ignore"):
        if criterion == "max_stress":
            fi = np.maximum.reduce([np.abs(s1) / X, np.abs(s2) / Y, np.abs(t) / S])
            return np.where(fi > 0, 1.0 / fi, np.inf)
        if criterion == "tsai_hill":
            q = s1 ** 2 / X ** 2 - s1 * s2 / X ** 2 + s2 ** 2 / Y ** 2 + t ** 2 / S ** 2
            return np.where(q > 0, 1.0 / np.sqrt(np.maximum(q, 0.0)), np.inf)
        F1, F2 = 1 / Xt - 1 / Xc, 1 / Yt - 1 / Yc
        F11, F22, F66 = 1 / (Xt * Xc), 1 / (Yt * Yc), 1 / S ** 2
        F12 = -0.5 * np.sqrt(F11 * F22)
        a = F11 * s1 ** 2 + F22 * s2 ** 2 + F66 * t ** 2 + 2 * F12 * s1 * s2
        b = F1 * s1 + F2 * s2
        disc = np.sqrt(np.maximum(b * b + 4 * a, 0.0))
        R = np.where(a > 0, (-b + disc) / (2 * np.where(a > 0, a, 1.0)), np.where(b > 0, 1.0 / np.where(b > 0, b, 1.0), np.inf))
        return R


def tri6_surface_strain(X: np.ndarray, u: np.ndarray, e1: np.ndarray, e2: np.ndarray) -> np.ndarray:
    """In-plane strains (eps_x, eps_y, gamma_xy) (m, 3) at the centroid of tri6 faces X (m, 6, 3) with the displacements
    u (m, 6, 3), in the axes e1, e2 (3,) of the (flat) faces."""
    from feab.kernel.elements import tri6_dN
    dN = tri6_dN(1 / 3, 1 / 3)                                          # (2, 6)
    P = np.stack([e1, e2], axis=1)                                      # (3, 2)
    J = np.einsum("ai,mib->mab", dN, X @ P)                             # (m, 2, 2) d(x, y) / d(r, s)
    G = inv2(J)[0] @ dN                                                 # (m, 2, 6) d N / d(x, y)
    ul = u @ P                                                          # (m, 6, 2)
    g = np.einsum("mai,mib->mab", G, ul)                                # (m, 2 (d/dx, d/dy), 2 (u_x, u_y))
    return np.stack([g[:, 0, 0], g[:, 1, 1], g[:, 1, 0] + g[:, 0, 1]], axis=1)
