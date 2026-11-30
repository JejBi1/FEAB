"""Shared steps of the frame analyses (`frame_static`, `frame_modal`, `frame_buckling`): the frame model of the project
discretized with the supports and load cases of the analysis, ONE rslab factorization of K, the statics of all cases and
the report of a mechanism with the node that moves. They solve from the project in the main process (no mesh, no worker).
"""
from __future__ import annotations

import numpy as np

from feab.analytic import frame as F
from feab.kernel.solver import Factorization, MemoryPlanError, SolverError


def build(project, analysis, segments: int | None = None) -> tuple[F.System, list[tuple[str, F.Loads]]]:
    """System of the analysis (`segments` elements per straight member, None = one) and its load cases."""
    fr = project.frame
    if fr is None or not fr.members:
        raise F.FrameError("the project has no frame model (command set_frame)")
    for f in [*analysis.supports, *analysis.connections, *(ld for c in analysis.cases for ld in c.loads)]:
        if f.PHYSICS != "frame":
            raise F.FrameError(f"analysis {analysis.name!r}: {f.KIND!r} is not a frame feature")
    fm = F.discretize(fr, project.material, segments)
    sup = F.Supports(fm)
    for f in analysis.supports:
        f.apply_frame(sup)
    sys_ = F.System(fm, sup)
    cases = []
    for lc in analysis.cases:
        ld = F.Loads(fm)
        for f in lc.loads:
            f.apply_frame(ld)
        cases.append((lc.name, ld))
    return sys_, cases


def factor(sys_: F.System, data: np.ndarray, budget_gb: float | None = None) -> Factorization:
    try:
        return Factorization(sys_.n, sys_.indptr, sys_.indices, data, budget_gb=budget_gb, precision="float64")
    except MemoryPlanError:
        raise
    except SolverError:
        raise F.FrameError(mechanism(sys_, data)) from None


def mechanism(sys_: F.System, data: np.ndarray) -> str:
    """Message naming the node and component of the largest free motion: inverse iteration on K + 1e-8 diag(K)."""
    msg = "the frame is unstable (mechanism) or not held enough"
    rows = np.repeat(np.arange(sys_.n), np.diff(sys_.indptr))
    on_diag = rows == sys_.indices
    d = np.zeros(sys_.n)
    d[rows[on_diag]] = data[on_diag]
    try:
        shifted = data.copy()
        shifted[on_diag] += 1e-8 * np.abs(data[on_diag])
        fac = Factorization(sys_.n, sys_.indptr, sys_.indices, shifted, precision="float64")
        x = np.random.default_rng(0).standard_normal((sys_.n, 1))
        for _ in range(3):
            x = fac.solve(x / np.linalg.norm(x), max_refine=2)[0]
        dof = sys_.free[int(np.argmax(np.abs(x[:, 0]) * np.sqrt(np.abs(d))))]
        msg += f": the largest free motion at node {sys_.dof_name(dof)}"
    except (SolverError, ValueError):
        pass
    return msg + (". Check the supports (at least six held components) and the joints (a node of truss members only "
                  "needs three members that are not in one plane, or a support)")


def statics(sys_: F.System, cases: list[tuple[str, F.Loads]], budget_gb: float | None = None, data=None):
    """Solutions of all cases with one factorization; returns (solutions, factorization, solver info)."""
    prepared = [sys_.prepare(ld) for _, ld in cases]
    if not sys_.n:                                        # everything held: the element forces come from the loads alone
        return [sys_.recover(c, np.zeros(0)) for c in prepared], None, {}
    fac = factor(sys_, sys_.stiffness() if data is None else data, budget_gb)
    B = np.stack([c.F[sys_.free] for c in prepared], axis=1)
    X, info = fac.solve(B, tol=1e-14, max_refine=5)
    return [sys_.recover(c, X[:, k]) for k, c in enumerate(prepared)], fac, info


def require_free(sys_: F.System) -> None:
    if not sys_.n:
        raise F.FrameError("the frame has no free degree of freedom")


def model_info(sys_: F.System, segments: int | None) -> dict:
    el = sys_.fm.el
    return {"elements": int(el.n), "nodes": int(sys_.nn), "dof": int(sys_.ndof), "free_dof": int(sys_.n),
            "segments_per_member": segments or 1, "validity": F.VALIDITY}
