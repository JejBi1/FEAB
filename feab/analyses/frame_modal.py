"""Natural frequencies of a frame: K phi = lambda M phi with the consistent Timoshenko mass (translation, rotary inertia,
torsion) on `segments` elements per straight member (the mass is not exact on one element: O(h^2)).

The eigen problem goes through the shared driver `_eigen.lowest`: dense LAPACK up to DENSE_LIMIT free DOFs, otherwise
Lanczos of ARPACK over one rslab factor of K + s M with the completeness proved by the Sturm count; every pair is checked
by its residual. A frame without supports gets its six rigid-body modes as 0 Hz in addition to the requested modes.
Participation, effective masses and the total mass as in `modal`: free DOFs, rotations about the origin.
"""
from __future__ import annotations

import numpy as np

from feab.analyses import _eigen, _frame
from feab.analytic import frame as F
from feab.kernel.solver import Upper
from feab.post import FrameModeResults

PHYSICS = "frame"
SETTINGS: dict[str, float | None] = {"modes": 10.0, "segments": 8.0}
SOLVES_PROJECT = True
Results = FrameModeResults
DENSE_LIMIT = 900


def solve_project(project, analysis, settings: dict, inputs: dict | None = None, budget_gb: float | None = None) -> FrameModeResults:
    want, seg = int(settings["modes"]), max(int(settings["segments"]), 1)
    if want < 1:
        raise F.FrameError("modes must be at least 1")
    sys_, _ = _frame.build(project, analysis, seg)
    _frame.require_free(sys_)
    dK, dM = sys_.stiffness(), sys_.mass()
    K, M = Upper(sys_.n, sys_.indptr, sys_.indices, dK), Upper(sys_.n, sys_.indptr, sys_.indices, dM)
    if not (M.d > 0).all():
        raise F.FrameError("natural frequencies: every section material needs a density")
    free_body = not sys_.fixed.any() and not (sys_.ks > 0).any()
    if not free_body:
        _frame.factor(sys_, dK, budget_gb).release()       # a held frame must be stable: else the mechanism with its node
    k_scale = float((Upper(sys_.n, sys_.indptr, sys_.indices, sys_.data(sys_.Kg, None, sys_.ks)).d / M.d).max())
    modes = _eigen.modal_modes(K, M, sys_.n, sys_.indptr, sys_.indices, dK, dM, want, free_body=free_body, rigid_scale=k_scale,
                               rigid_motions=sys_.rigid_motions(),
                               dense_limit=DENSE_LIMIT, budget_gb=budget_gb)     # the rigid limit without the spin penalty
    lam, vecs, rigid = modes.lam, modes.vecs, modes.rigid
    Rf = sys_.rigid_motions()
    MR = M @ Rf
    gamma = vecs.T @ MR
    info = {**_frame.model_info(sys_, seg), **modes.info, "plan": modes.plan, "free_body": free_body, "requested_modes": want}
    return FrameModeResults("modal", np.sqrt(np.maximum(lam, 0.0)) / (2 * np.pi), lam, sys_.fm.xyz, list(sys_.fm.joint),
                            sys_.expand(vecs), gamma, gamma ** 2, np.einsum("ij,ij->j", Rf, MR), rigid, info)
