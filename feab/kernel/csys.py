"""Coordinate systems (`feab.model.CoordinateSystem`) as axes: rectangular x y z, cylindrical r theta z at points.

`axes(cs)` = the rows x, y, z of the system in global coordinates (z normalized, x made normal to z, y = z x x).
`local_axes(cs, X)` = per point the rows of the local axes: the same x y z everywhere for a rectangular system; for a
cylindrical one e_r (from the axis to the point), e_theta = e_z x e_r, e_z. A point on the axis has no radial direction:
it takes the x axis of the system as e_r (`on_axis` tells which points)."""
from __future__ import annotations

import numpy as np

AXIS_TOL = 1e-9                     # relative distance from the axis (to the size of the model) below which a point is on it


def axes(cs) -> np.ndarray:
    """(3, 3) rows = the unit x, y, z axes of a coordinate system in global coordinates."""
    z = np.asarray(cs.z, float)
    z = z / np.linalg.norm(z)
    x = np.asarray(cs.x, float)
    x = x - (x @ z) * z
    x = x / np.linalg.norm(x)
    return np.stack([x, np.cross(z, x), z])


def local_axes(cs, X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(axes (n, 3, 3) rows = the local directions at the points X (n, 3), on_axis (n,) bool)."""
    R = axes(cs)
    X = np.asarray(X, float).reshape(-1, 3)
    if cs.kind == "rectangular":
        return np.broadcast_to(R, (len(X), 3, 3)).copy(), np.zeros(len(X), bool)
    d = X - np.asarray(cs.origin, float)
    rad = d - (d @ R[2])[:, None] * R[2]
    r = np.linalg.norm(rad, axis=1)
    size = max(float(np.abs(d).max()) if len(d) else 0.0, 1.0)
    on = r <= AXIS_TOL * size
    er = np.where(on[:, None], R[0], rad / np.where(on, 1.0, r)[:, None])
    et = np.cross(R[2], er)
    return np.stack([er, et, np.broadcast_to(R[2], er.shape)], axis=1), on


def fit_cylinder(X: np.ndarray, normals: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float]:
    """(point on the axis (3,), unit axis (3,), radius, relative residual) of a cylinder through the points X (n, 3) with the
    outward or inward normals (n, 3): the axis is the direction most normal to all normals (the eigenvector of sum n n^T
    with the smallest eigenvalue), the centre the least-squares circle (Kasa) of the points projected on the plane normal to
    it. The residual is the RMS of |distance - radius| / radius."""
    w, V = np.linalg.eigh(normals.T @ normals)
    ax = V[:, 0]
    if w[1] < 1e-6 * max(w[2], 1e-300):
        raise ValueError("the faces are not cylindrical (their normals do not turn about an axis)")
    e1 = np.cross(ax, np.eye(3)[int(np.argmin(np.abs(ax)))])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(ax, e1)
    o = X.mean(axis=0)
    u, v = (X - o) @ e1, (X - o) @ e2
    A = np.column_stack([2 * u, 2 * v, np.ones(len(u))])
    sol, *_ = np.linalg.lstsq(A, u * u + v * v, rcond=None)
    cu, cv = sol[0], sol[1]
    R = float(np.sqrt(max(sol[2] + cu * cu + cv * cv, 0.0)))
    c = o + cu * e1 + cv * e2
    d = X - c
    r = np.linalg.norm(d - np.outer(d @ ax, ax), axis=1)
    res = float(np.sqrt(np.mean((r - R) ** 2)) / R) if R > 0 else float("inf")
    return c, ax, R, res


def to_local(cs, X: np.ndarray) -> np.ndarray:
    """Coordinates of the points X (n, 3) in the system: x y z (rectangular) or r theta[rad] z (cylindrical)."""
    R = axes(cs)
    d = (np.asarray(X, float).reshape(-1, 3) - np.asarray(cs.origin, float)) @ R.T
    if cs.kind == "rectangular":
        return d
    return np.column_stack([np.hypot(d[:, 0], d[:, 1]), np.arctan2(d[:, 1], d[:, 0]), d[:, 2]])
