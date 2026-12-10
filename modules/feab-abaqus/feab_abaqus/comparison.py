"""Abaqus solutions of a FEAB DiscreteModel (same mesh) and the comparison with the own results.

`solve_static` gives a FEAB `StaticResults` (U, RF and the averaged element-nodal stresses of the odb; reactions = RF - F
on the DOFs of every support, as the CalculiX cross-check), `solve_modal` the frequencies and mass-normalized shapes,
`solve_heat` the nodal temperatures. The comparisons reuse those of the CalculiX cross-check (`feab.backends.calculix
.check`: the largest difference relative to the largest own value, MAC of paired elastic modes); temperatures are compared
as the largest difference relative to the largest temperature rise above the lowest one.

Same mesh, so the expected differences are those of the solvers: the stresses differ more than the displacements because
Abaqus extrapolates the C3D10 integration point stresses to the nodes in its own way (FEAB recovers them as CalculiX).
"""
from __future__ import annotations


import numpy as np

from feab.backends.calculix.check import CcxModal as AbqModal  # the same fields: frequencies, eigenvalues, shapes, info
from feab.backends.calculix.check import compare_modal as _compare_modal
from feab.backends.calculix.check import compare_static as _compare_static
from feab.backends.calculix.check import prepare as _prepare
from feab.discrete import DiscreteModel
from feab.kernel.recovery import von_mises
from feab.post import StaticResults, reactions_and_balance
from feab_abaqus import inp
from feab_abaqus.run import read_odb, run_job

JOB = "feab"
TOLERANCES = {"U": 1e-4, "von_mises": 0.05, "reactions": 1e-4, "frequency": 1e-4, "mac": 0.999, "T": 1e-4}


def solve_static(dm: DiscreteModel, workdir, *, title: str = "", **run) -> StaticResults:
    wd = _prepare(workdir)
    winfo = inp.write_static(dm, wd / f"{JOB}.inp", title=title)
    rinfo = run_job(wd, JOB, **run)
    r = read_odb(wd, JOB)
    n, nc = len(dm.nodes), len(dm.case_names)
    steps = [i for i, k in enumerate(r["kinds"]) if str(k) == "static"]
    if len(steps) != nc:
        raise inp.InpError(f"expected {nc} static steps in the odb, got {len(steps)}")
    U = np.stack([r[f"s{i}_U"][:n] for i in steps], axis=2)
    RF = np.stack([r[f"s{i}_RF"][:n] for i in steps], axis=2)
    S = np.stack([r[f"s{i}_S"][:n] for i in steps], axis=2)
    free = np.where(dm.fixed, -1, 0)
    reactions, balance = reactions_and_balance(dm, RF.reshape(3 * n, nc), free)
    Rn = RF.reshape(3 * n, nc) - dm.F
    gross = np.abs(Rn[dm.fixed]).sum(axis=0) + np.abs(dm.F).sum(axis=0)
    info = {"backend": "abaqus", "deck": winfo, "run": rinfo, "gross_reaction_N": [float(x) for x in gross]}
    return StaticResults(list(dm.case_names), U, S, von_mises(S), reactions, balance, info, dm.arrays.get("dT"))


def solve_modal(dm: DiscreteModel, workdir, modes: int, *, title: str = "", **run) -> AbqModal:
    wd = _prepare(workdir)
    winfo = inp.write_modal(dm, wd / f"{JOB}.inp", modes, title=title)
    rinfo = run_job(wd, JOB, **run)
    r = read_odb(wd, JOB)
    i = [j for j, k in enumerate(r["kinds"]) if str(k) == "frequency"][0]
    n = len(dm.nodes)
    return AbqModal(r[f"s{i}_freq"], r[f"s{i}_eig"], r[f"s{i}_shapes"][:n], {"backend": "abaqus", "deck": winfo, "run": rinfo})


def solve_heat(dm: DiscreteModel, workdir, *, title: str = "", transient: dict | None = None, **run) -> dict:
    """{"times": (f,), "T": (n, f, nc), "RFL": (n, nc), "info"}."""
    wd = _prepare(workdir)
    winfo = inp.write_heat(dm, wd / f"{JOB}.inp", title=title, transient=transient)
    rinfo = run_job(wd, JOB, **run)
    r = read_odb(wd, JOB)
    n = len(dm.nodes)
    steps = [i for i, k in enumerate(r["kinds"]) if str(k) == "heat"]
    T = np.stack([r[f"s{i}_NT"][:n] for i in steps], axis=2)
    return {"times": r[f"s{steps[0]}_time"], "T": T, "RFL": np.column_stack([r[f"s{i}_RFL"][:n] for i in steps]),
            "info": {"backend": "abaqus", "deck": winfo, "run": rinfo}}


def compare_static(own, abq: StaticResults, dm: DiscreteModel, tol: dict | None = None) -> dict:
    return _compare_static(own, abq, dm, {**TOLERANCES, **(tol or {})}, label="abaqus")


def compare_modal(own, abq: AbqModal, tol: dict | None = None) -> dict:
    return _compare_modal(own, abq, {**TOLERANCES, **(tol or {})}, label="abaqus")


def compare_heat(own, abq: dict, tol: dict | None = None) -> dict:
    """Steady: the last temperatures of every case; transient: every common output time (Abaqus writes every increment)."""
    tol = {**TOLERANCES, **(tol or {})}
    cases = {}
    for k, name in enumerate(own.case_names):
        if len(own.times) == 1:
            pairs = [(float(own.times[-1]), own.T[:, -1, k], abq["T"][:, -1, k])]
        else:
            ta = np.asarray(abq["times"])
            pairs = []
            for j, t in enumerate(own.times):
                hit = np.nonzero(np.abs(ta - t) <= 1e-9 * max(1.0, abs(t)))[0]
                if len(hit):
                    pairs.append((float(t), own.T[:, j, k], abq["T"][:, hit[0], k]))
        worst, rows = 0.0, []
        for t, To, Ta in pairs:
            rise = float(To.max() - To.min()) or 1.0
            d = float(np.abs(Ta - To).max() / rise)
            worst = max(worst, d)
            rows.append({"time_s": t, "max_T_own": float(To.max()), "max_T_abaqus": float(Ta.max()), "T_rel": d})
        cases[name] = {"times": rows, "T_rel": worst}
    w = max((c["T_rel"] for c in cases.values()), default=0.0)
    return {"cases": cases, "worst": {"T": w}, "tolerances": {"T": tol["T"]}, "agrees": bool(w <= tol["T"])}
