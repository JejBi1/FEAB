"""Frame statics: all load cases of a frame with one rslab factorization of the exact Timoshenko system.

One element per straight member is exact (nodal loads, linear distributed loads, temperature), so the members are not
subdivided; the diagrams N, V, T, M and the displacements along the members come analytically from the end forces.
Checks of every case: the global force and moment balance with the exactly integrated loads (imbalance above
EQUILIBRIUM_TOL = error, no result) and the residual of the free node DOFs. A mechanism is reported with its node.
"""
from __future__ import annotations

import time

import numpy as np

from feab.analyses import _frame
from feab.analytic import frame as F
from feab.kernel.solver import add_warnings
from feab.post import FrameResults

PHYSICS = "frame"
SETTINGS: dict[str, float | None] = {"samples": 21.0}
SOLVES_PROJECT = True
Results = FrameResults
EQUILIBRIUM_TOL = 1e-6


def solve_project(project, analysis, settings: dict, inputs: dict | None = None, budget_gb: float | None = None) -> FrameResults:
    t0 = time.perf_counter()
    sys_, cases = _frame.build(project, analysis)
    if not cases:
        raise F.FrameError(f"analysis {analysis.name!r} has no load case")
    sols, fac, sinfo = _frame.statics(sys_, cases, budget_gb)
    fm = sys_.fm
    names = list(fm.joint)
    members = list(fm.member_segs)
    U = np.stack([s.u.reshape(-1, 6)[[fm.joint[n] for n in names]] for s in sols], axis=2)
    held = [fm.node_name(j) for j in sys_.held]
    reactions, equilibrium, diagrams, ends = {}, {}, [], []
    for (name, _), sol in zip(cases, sols):
        eq = sys_.equilibrium(sol)
        if eq["imbalance"] > EQUILIBRIUM_TOL:
            raise F.FrameError(f"case {name!r}: the reactions are not in equilibrium with the loads (imbalance {eq['imbalance']:.3g})")
        R = sys_.reactions(sol)
        reactions[name] = {h: [float(v) for v in R[j]] for h, j in zip(held, sys_.held)}
        equilibrium[name] = eq
        diagrams.append(F.diagrams(sys_, sol, int(settings["samples"])))
        ef = F.end_forces(sys_, sol)
        ends.append(np.array([ef[m] for m in members]))
    info = {**_frame.model_info(sys_, None), "solver": {**(fac.plan.as_dict() if fac else {}), **sinfo},
            "time_s": round(time.perf_counter() - t0, 3)}
    add_warnings(info, "stiffness factor", fac)
    if fac:
        fac.release()
    return FrameResults([c for c, _ in cases], names, members, U, reactions, np.stack(ends, axis=2), diagrams, equilibrium, info)
