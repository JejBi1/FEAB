"""The geometric rules of a selection at points: the one evaluation for the mesher child process (`feab.mesh.worker`, the
rules as JSON dicts) and for `feab.discrete.point_rules` (the rules as dataclasses). numpy only.

- plane {point, normal, tol}: |(x - point) . n| <= tol;
- box {lo, hi}: lo <= x <= hi in every coordinate;
- sphere {center, radius}: |x - center| <= radius (1 + 1e-6) + 1e-9 (the nodes of an imprinted circle lie on it).
"""
from __future__ import annotations

import numpy as np


def _get(rule, key):
    return rule[key] if isinstance(rule, dict) else getattr(rule, key)


def satisfies(X: np.ndarray, plane=None, box=None, sphere=None) -> np.ndarray:
    """True where a point of X (..., 3) satisfies every given rule (none = True)."""
    X = np.asarray(X, float)
    ok = np.ones(X.shape[:-1], bool)
    if plane is not None:
        n = np.asarray(_get(plane, "normal"), float)
        n = n / np.linalg.norm(n)
        tol = float(_get(plane, "tol")) if not isinstance(plane, dict) else float(plane.get("tol", 1e-3))
        ok &= np.abs((X - np.asarray(_get(plane, "point"), float)) @ n) <= tol
    if box is not None:
        ok &= ((X >= np.asarray(_get(box, "lo"), float)) & (X <= np.asarray(_get(box, "hi"), float))).all(axis=-1)
    if sphere is not None:
        r = float(_get(sphere, "radius"))
        ok &= np.linalg.norm(X - np.asarray(_get(sphere, "center"), float), axis=-1) <= r * (1 + 1e-6) + 1e-9
    return ok
