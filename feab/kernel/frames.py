"""Local axes of nodes (held in local axes: inclined supports, symmetry planes and rollers of the shell features)."""
from __future__ import annotations

import numpy as np


def frame_of(m: np.ndarray, normals: np.ndarray) -> np.ndarray:
    """Local axes (k, 3, 3) of nodes: x' = m (unit), y' = the node normal made normal to m (any normal of m when it is
    parallel to m), z' = x' x y'."""
    m = np.asarray(m, float) / np.linalg.norm(m)
    y = normals - (normals @ m)[:, None] * m
    bad = np.linalg.norm(y, axis=1) < 1e-6
    y[bad] = np.cross(m, np.eye(3)[int(np.argmin(np.abs(m)))])
    y /= np.linalg.norm(y, axis=1, keepdims=True)
    return np.stack([np.broadcast_to(m, y.shape), y, np.cross(m, y)], axis=2)
