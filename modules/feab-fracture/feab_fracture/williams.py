"""Asymptotic displacement fields of a straight crack front in plane strain (Williams), for K = 1 MPa sqrt(mm) of one mode.

Axes: x1 = the direction of crack growth, x2 = the normal of the crack plane, x3 = the tangent of the front; r, theta = polar
coordinates of (x1, x2), the crack faces at theta = +- pi. With kappa = 3 - 4 nu and c = sqrt(r / 2 pi) / (2 mu):

  mode I    u1 = c cos(th/2) (kappa - 1 + 2 sin^2(th/2))     u2 = c sin(th/2) (kappa + 1 - 2 cos^2(th/2))
  mode II   u1 = c sin(th/2) (kappa + 1 + 2 cos^2(th/2))     u2 = -c cos(th/2) (kappa - 1 - 2 sin^2(th/2))
  mode III  u3 = 4 c sin(th/2)
"""
from __future__ import annotations

import numpy as np

MODES = ("I", "II", "III")


def _angular(th: np.ndarray, kappa: float) -> tuple[np.ndarray, np.ndarray]:
    """(g, dg / d theta), each (3 modes, k, 3 components), with u = sqrt(r / 2 pi) / (2 mu) g(theta)."""
    c, s = np.cos(th / 2), np.sin(th / 2)
    g, d = np.zeros((3, len(th), 3)), np.zeros((3, len(th), 3))
    g[0, :, 0], d[0, :, 0] = c * (kappa - 1 + 2 * s * s), -0.5 * s * (kappa - 1 + 2 * s * s) + 2 * s * c * c
    g[0, :, 1], d[0, :, 1] = s * (kappa + 1 - 2 * c * c), 0.5 * c * (kappa + 1 - 2 * c * c) + 2 * c * s * s
    g[1, :, 0], d[1, :, 0] = s * (kappa + 1 + 2 * c * c), 0.5 * c * (kappa + 1 + 2 * c * c) - 2 * c * s * s
    g[1, :, 1], d[1, :, 1] = -c * (kappa - 1 - 2 * s * s), 0.5 * s * (kappa - 1 - 2 * s * s) + 2 * s * c * c
    g[2, :, 2], d[2, :, 2] = 4 * s, 2 * c
    return g, d


def displacement(x: np.ndarray, mu: float, nu: float) -> np.ndarray:
    """(3 modes, k, 3) displacements at the points x (k, 3) given in the crack axes."""
    r, th = np.hypot(x[:, 0], x[:, 1]), np.arctan2(x[:, 1], x[:, 0])
    return (np.sqrt(r / (2 * np.pi)) / (2 * mu))[None, :, None] * _angular(th, 3 - 4 * nu)[0]


def gradient(x: np.ndarray, mu: float, nu: float) -> np.ndarray:
    """(3 modes, k, 3, 3) displacement gradients [j, i] = d u_j / d x_i at the points x (k, 3), r > 0."""
    r, th = np.hypot(x[:, 0], x[:, 1]), np.arctan2(x[:, 1], x[:, 0])
    g, d = _angular(th, 3 - 4 * nu)
    f = (1.0 / (np.sqrt(2 * np.pi * r) * 2 * mu))[None, :, None]           # sqrt(r / 2 pi) / (2 mu) / r
    c, s = np.cos(th)[None, :, None], np.sin(th)[None, :, None]
    out = np.zeros(g.shape + (3,))
    out[..., 0] = f * (0.5 * g * c - d * s)
    out[..., 1] = f * (0.5 * g * s + d * c)
    return out
