"""Consistent nodal loads: exact Gauss integration over curved tri6 faces and tet10 volumes."""
from __future__ import annotations

import numpy as np

from feab.kernel.elements import TET_DN4, TET_N4, TET_W4, TRI_DN6, TRI_N6, TRI_W6


def face_geometry(nodes: np.ndarray, tris: np.ndarray):
    """Points x (k, q, 3), area vectors a = (x_r x x_s) w (k, q, 3) - outward, |a| sums to the area."""
    X = nodes[tris]                                            # (k, 6, 3)
    x = np.einsum("qi,kic->kqc", TRI_N6, X)
    xr = np.einsum("qi,kic->kqc", TRI_DN6[:, 0], X)
    xs = np.einsum("qi,kic->kqc", TRI_DN6[:, 1], X)
    a = np.cross(xr, xs) * TRI_W6[None, :, None]
    return x, a


def face_area(nodes: np.ndarray, tris: np.ndarray) -> float:
    _, a = face_geometry(nodes, tris)
    return float(np.linalg.norm(a, axis=2).sum())


def scatter_faces(nn: int, tris: np.ndarray, fq: np.ndarray) -> np.ndarray:
    """fq (k, q, 3) force density times weight at the points -> nodal forces (3n,)."""
    fe = np.einsum("qi,kqc->kic", TRI_N6, fq)                 # (k, 6, 3)
    F = np.zeros((nn, 3))
    for c in range(3):
        F[:, c] = np.bincount(tris.ravel(), fe[:, :, c].ravel(), minlength=nn)
    return F.ravel()


def traction(nodes: np.ndarray, tris: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Uniform traction t [MPa] (3,) over the faces."""
    _, a = face_geometry(nodes, tris)
    da = np.linalg.norm(a, axis=2)
    return scatter_faces(len(nodes), tris, da[:, :, None] * np.asarray(t, float)[None, None, :])


def pressure(nodes: np.ndarray, tris: np.ndarray, p: float) -> np.ndarray:
    """Pressure p [MPa], positive = into the body (traction -p n)."""
    _, a = face_geometry(nodes, tris)
    return scatter_faces(len(nodes), tris, -p * a)


def body_force(nodes: np.ndarray, tets: np.ndarray, density: np.ndarray, accel: np.ndarray) -> np.ndarray:
    """Forces of rho * accel [N] (accel in mm/s^2, density per element) - the 4-point rule of C3D10."""
    X = nodes[tets]                                            # (m, 10, 3)
    J = np.einsum("qai,mic->mqac", TET_DN4, X)
    det = np.linalg.det(J)                                     # (m, 4)
    w = det * TET_W4 * density[:, None]                        # (m, 4)
    fe = np.einsum("qi,mq->mi", TET_N4, w)                     # (m, 10)
    nn = len(nodes)
    F = np.zeros((nn, 3))
    m = np.bincount(tets.ravel(), fe.ravel(), minlength=nn)
    F += m[:, None] * np.asarray(accel, float)[None, :]
    return F.ravel()


def tet_volumes(nodes: np.ndarray, tets: np.ndarray) -> np.ndarray:
    X = nodes[tets]
    J = np.einsum("qai,mic->mqac", TET_DN4, X)
    return np.linalg.det(J).sum(axis=1) * TET_W4


def face_scalar(nodes: np.ndarray, tris: np.ndarray, q) -> np.ndarray:
    """Nodal values of int N_i q dA (q a constant, or one value per face) -> (n,)."""
    _, a = face_geometry(nodes, tris)
    da = np.linalg.norm(a, axis=2) * np.broadcast_to(np.asarray(q, float), (len(tris),))[:, None]
    fe = np.einsum("qi,kq->ki", TRI_N6, da)
    return np.bincount(tris.ravel(), fe.ravel(), minlength=len(nodes))


def volume_scalar(nodes: np.ndarray, tets: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Nodal values of int N_i q dV with q per element (4-point rule) -> (n,)."""
    X = nodes[tets]
    J = np.einsum("qai,mic->mqac", TET_DN4, X)
    w = np.linalg.det(J) * TET_W4 * np.asarray(q, float)[:, None]
    fe = np.einsum("qi,mq->mi", TET_N4, w)
    return np.bincount(tets.ravel(), fe.ravel(), minlength=len(nodes))
