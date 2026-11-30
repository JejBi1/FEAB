"""Linear buckling of a frame: (K + lambda K_G) phi = 0 with K_G from the axial forces of the ONE load case of the
analysis (the reference load), on `segments` elements per straight member.

Sign convention: K_G is assembled with the axial force N positive in tension, so a compressed member has a negative
K_G and the critical state is K phi = lambda B phi with B = -K_G; the load factors lambda > 0 multiply the reference load
(lambda < 0 would reverse it and is not reported). The shared driver `_eigen.lowest` solves B phi = nu K phi (K positive
definite, lambda = 1 / nu, largest nu first); its Sturm count reads the inertia of K - sigma B = K + sigma K_G, whose
negative pivots are the number of load factors in (0, sigma). A reference state without compression has no critical
load: an error.

Limits (port review C11): linear (no imperfections, no plasticity), Engesser's shear correction through the Timoshenko
functions, no warping or lateral-torsional modes; the torsion term N (I_y + I_z) / A of St. Venant torsion only with the
setting torsion = 1. Check the members by EN 1993-1-1, 6.3 as well.
"""
from __future__ import annotations

import numpy as np

from feab.analyses import _eigen, _frame
from feab.analytic import frame as F
from feab.post import FrameModeResults

PHYSICS = "frame"
SETTINGS: dict[str, float | None] = {"modes": 4.0, "segments": 8.0, "torsion": 0.0}
SOLVES_PROJECT = True
Results = FrameModeResults
DENSE_LIMIT = 900


def solve_project(project, analysis, settings: dict, inputs: dict | None = None, budget_gb: float | None = None) -> FrameModeResults:
    want, seg = int(settings["modes"]), max(int(settings["segments"]), 1)
    if want < 1:
        raise F.FrameError("modes must be at least 1")
    sys_, cases = _frame.build(project, analysis, seg)
    if len(cases) != 1:
        raise F.FrameError(f"analysis {analysis.name!r}: buckling takes exactly one load case (the reference load), it has {len(cases)}")
    _frame.require_free(sys_)
    dK = sys_.stiffness()
    (sol,), fac, _ = _frame.statics(sys_, cases, budget_gb, dK)
    fac.release()
    N = sys_.axial_gauss(sol)
    if not (N < -1e-12 * max(float(np.abs(N).max()), 1e-300)).any():
        raise F.FrameError(f"case {cases[0][0]!r}: no member is in compression, so no critical load exists")
    dB = -sys_.geometric(sol, bool(settings["torsion"]))
    lam, vecs, einfo, plan, worst = _eigen.buckling_modes(sys_.n, sys_.indptr, sys_.indices, dK, dB, want,
                                                          dense_limit=DENSE_LIMIT, budget_gb=budget_gb)
    if not len(lam):
        raise F.FrameError(f"case {cases[0][0]!r}: the compression gives no positive load factor")
    shapes = sys_.expand(vecs)
    shapes /= np.linalg.norm(shapes[:, :3], axis=1).max(axis=0)
    k = len(lam)
    info = {**_frame.model_info(sys_, seg), **einfo, "plan": plan, "case": cases[0][0], "max_residual": worst,
            "torsion_term": bool(settings["torsion"]),
            "validity": {**F.VALIDITY, "buckling": "linear (no imperfections), no warping or lateral-torsional buckling"}}
    return FrameModeResults("buckling", lam, lam, sys_.fm.xyz, list(sys_.fm.joint), shapes, np.zeros((k, 6)),
                            np.zeros((k, 6)), np.zeros(6), np.zeros(k, bool), info)
