"""Results along a straight path and the stress linearization over it (a stress classification line, ASME VIII-2 Annex 5-A).

Sampling: n points from A to B, each located in its tet10 element (`feab.mesh.transfer`), the nodal fields interpolated with
the shape functions (nodal stresses = the averaged recovery, as everywhere in FEAB).

Linearization of the stress tensor components sigma_ij(s), s in [0, t] along the line of length t:
  membrane    sigma_m = 1/t int sigma ds
  bending     sigma_b = 6/t^2 int sigma (t/2 - s) ds         (at s = 0; - sigma_b at s = t)
  peak        sigma_p(s) = sigma(s) - sigma_m - sigma_b (1 - 2 s / t)
The integrals by the composite Simpson rule (n odd), exact for a stress quadratic along the line. Equivalent stresses of the
tensors (von Mises and Tresca): of the membrane tensor, of membrane + bending at both ends, of the total at both ends and
of the peak part at both ends.
"""
from __future__ import annotations

import numpy as np

from feab.kernel.recovery import von_mises

VOIGT = ("xx", "yy", "zz", "xy", "xz", "yz")       # FEAB order of the 6 stress components (feab.kernel.recovery)


class PathError(ValueError):
    pass


def points(a, b, n: int) -> tuple[np.ndarray, np.ndarray]:
    """(points (n, 3), distances s (n,)) equally spaced from a to b."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != (3,) or b.shape != (3,):
        raise PathError("the start and the end need three coordinates")
    L = float(np.linalg.norm(b - a))
    if not L > 0:
        raise PathError("the start and the end of the path are the same point")
    if n < 3:
        raise PathError("a path needs at least 3 points")
    s = np.linspace(0.0, L, int(n))
    return a + np.outer(s / L, b - a), s


def simpson(y: np.ndarray, s: np.ndarray) -> np.ndarray:
    """int y ds over equally spaced s (y (n, ...)), composite Simpson for an odd n, else Simpson + one trapezoid."""
    n = len(s)
    h = s[1] - s[0]
    m = n if n % 2 else n - 1
    w = np.ones(m)
    w[1:-1:2], w[2:-1:2] = 4.0, 2.0
    out = np.tensordot(w, y[:m], axes=1) * h / 3.0
    if m < n:
        out = out + 0.5 * h * (y[-2] + y[-1])
    return out


def tresca(S: np.ndarray) -> np.ndarray:
    """Tresca stress (max - min principal) of Voigt tensors (..., 6)."""
    T = np.empty(S.shape[:-1] + (3, 3))
    T[..., 0, 0], T[..., 1, 1], T[..., 2, 2] = S[..., 0], S[..., 1], S[..., 2]
    T[..., 0, 1] = T[..., 1, 0] = S[..., 3]
    T[..., 0, 2] = T[..., 2, 0] = S[..., 4]
    T[..., 1, 2] = T[..., 2, 1] = S[..., 5]
    w = np.linalg.eigvalsh(T)
    return w[..., -1] - w[..., 0]


def _vm(S):
    return float(von_mises(S, axis=0))


def linearize(s: np.ndarray, S: np.ndarray) -> dict:
    """Membrane, bending and peak parts of the stress tensors S (n, 6) at the distances s (n,) along a line."""
    t = float(s[-1] - s[0])
    x = s - s[0]
    m = simpson(S, x) / t
    b = 6.0 / t ** 2 * simpson(S * (t / 2 - x)[:, None], x)
    lin = m[None] + b[None] * (1 - 2 * x / t)[:, None]
    p = S - lin
    ends = {"start": 0, "end": -1}
    out = {"thickness_mm": t, "membrane": dict(zip(VOIGT, map(float, m))), "bending": dict(zip(VOIGT, map(float, b))),
           "membrane_von_mises": _vm(m), "membrane_tresca": float(tresca(m))}
    for k, i in ends.items():
        mb = m + (b if i == 0 else -b)
        out[k] = {"membrane_plus_bending_von_mises": _vm(mb), "membrane_plus_bending_tresca": float(tresca(mb)),
                  "total_von_mises": _vm(S[i]), "total_tresca": float(tresca(S[i])),
                  "peak_von_mises": _vm(p[i]), "peak": dict(zip(VOIGT, map(float, p[i])))}
    return out
