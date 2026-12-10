"""CalculiX solutions of a DiscreteModel and the cross-check against the own FEAB results.

`solve_static` gives a FEAB `StaticResults` from ccx: U and RF from the .dat (7 significant digits), nodal stresses from
the .frd (6 significant digits, the C3D10 extrapolation and averaging that the FEAB recovery copies), reactions = RF - F
on the DOFs of every support and the ccx equilibrium (RF - F on the free DOFs, the same measure as the own check).
`solve_modal` gives the frequencies and the mass-normalized mode shapes. `cross_check` runs one of them on the SAME
DiscreteModel as the own solution and reports the largest relative differences.
"""
from __future__ import annotations

import dataclasses as dc
import json
import shutil
from pathlib import Path

import numpy as np

from feab.backends import cluster_mac, elastic_modes, reaction_scale
from feab.backends.calculix import deck, frd
from feab.backends.calculix.run import run_ccx
from feab.discrete import DiscreteModel
from feab.kernel.recovery import von_mises
from feab.post import StaticResults, reactions_and_balance

JOB = "feab"
CCX_TO_FEAB_S = [0, 1, 2, 3, 5, 4]          # ccx SXX SYY SZZ SXY SYZ SZX -> FEAB xx yy zz xy xz yz
# default limits of the verdict: the .dat holds 7 and the .frd 6 significant digits, ccx ARPACK about 1e-6 on the low modes
TOLERANCES = {"U": 1e-5, "von_mises": 1e-4, "reactions": 1e-5, "frequency": 1e-4, "mac": 0.999}
RIGID_REL = 1e-2                            # a ccx mode below 1 % of the first elastic own frequency is a rigid mode


@dc.dataclass
class CcxModal:
    frequencies: np.ndarray                 # (k,) Hz, as in the eigenvalue table (negative eigenvalues left out by ccx)
    eigenvalues: np.ndarray                 # (k,) (rad/s)^2
    shapes: np.ndarray                      # (n, 3, k) mass-normalized
    info: dict


def prepare(workdir: str | Path) -> Path:
    """An empty work folder."""
    wd = Path(workdir)
    shutil.rmtree(wd, ignore_errors=True)
    wd.mkdir(parents=True, exist_ok=True)
    return wd


def solve_static(dm: DiscreteModel, workdir: str | Path, *, title: str = "", **run) -> StaticResults:
    """Linear statics in CalculiX: one *STATIC step per load case."""
    wd = prepare(workdir)
    winfo = deck.write_deck(dm, wd / f"{JOB}.inp", "static", title=title)
    rinfo = run_ccx(wd, JOB, **run)
    n, nc = len(dm.nodes), len(dm.case_names)
    dat = frd.read_dat_blocks(wd / f"{JOB}.dat")                       # the .dat read once
    disp, forc = dat["displacements"], dat["forces"]
    stress = frd.blocks(wd / f"{JOB}.frd", "STRESS")
    if len(disp) != nc or len(forc) != nc or len(stress) != nc:
        raise frd_error(wd, f"expected {nc} load case(s): got {len(disp)} displacement, {len(forc)} force and "
                            f"{len(stress)} stress blocks")
    U = np.zeros((n, 3, nc))
    RF = np.zeros((n, 3, nc))
    S = np.zeros((n, 6, nc))
    for k in range(nc):
        U[:, :, k], RF[:, :, k] = frd.nodal(disp[k], n), frd.nodal(forc[k], n)
        S[:, :, k] = frd.nodal(stress[k], n, 6)[:, CCX_TO_FEAB_S]
    free = np.where(dm.fixed, -1, 0)
    dT = dm.arrays.get("dT")
    reactions, balance = reactions_and_balance(dm, RF.reshape(3 * n, nc), free)
    Rn = RF.reshape(3 * n, nc) - dm.F
    gross = np.abs(Rn[dm.fixed]).sum(axis=0) + np.abs(dm.F).sum(axis=0)
    info = {"backend": "calculix", "deck": winfo, "run": rinfo, "thermal_strain": dT is not None,
            "gross_reaction_N": [float(x) for x in gross],
            "note": "U and RF from the .dat (7 significant digits), stresses from the .frd (6 significant digits)"}
    return StaticResults(list(dm.case_names), U, S, von_mises(S), reactions, balance, info, dT)


def frd_error(wd: Path, msg: str):
    from feab.backends.calculix.run import CcxError
    return CcxError(f"CalculiX output in {wd}: {msg}")


def solve_modal(dm: DiscreteModel, workdir: str | Path, modes: int, *, title: str = "", **run) -> CcxModal:
    """Natural frequencies in CalculiX (*FREQUENCY, the lowest `modes` modes)."""
    wd = prepare(workdir)
    winfo = deck.write_deck(dm, wd / f"{JOB}.inp", "modal", modes=modes, title=title)
    rinfo = run_ccx(wd, JOB, **run)
    rows = frd.read_eigenvalues(wd / f"{JOB}.dat")
    disp = frd.blocks(wd / f"{JOB}.frd", "DISP")
    if len(disp) < len(rows):
        raise frd_error(wd, f"{len(rows)} eigenvalues but {len(disp)} mode shape blocks")
    n = len(dm.nodes)
    shapes = np.stack([frd.nodal(b, n, 3) for b in disp[:len(rows)]], axis=-1) if rows else np.zeros((n, 3, 0))
    return CcxModal(np.array([r[2] for r in rows]), np.array([r[1] for r in rows]), shapes,
                    {"backend": "calculix", "deck": winfo, "run": rinfo, "mode_numbers": [r[0] for r in rows]})


def _rel(a: np.ndarray, b: np.ndarray) -> float:
    scale = float(np.abs(b).max()) if b.size else 0.0
    return float(np.abs(a - b).max() / scale) if scale > 0 else float(np.abs(a - b).max() if a.size else 0.0)


def compare_static(own: StaticResults, ccx: StaticResults, dm: DiscreteModel, tol: dict | None = None,
                   label: str = "ccx") -> dict:
    """The load cases of `dm` (combinations of the own results are left out); `label` names the other program in the keys."""
    tol = {**TOLERANCES, **(tol or {})}
    cases = {}
    for k, name in enumerate(dm.case_names):
        Ro = np.array([own.reactions[name][lab] for lab in dm.support_dofs]).reshape(-1, 3)
        Rc = np.array([ccx.reactions[name][lab] for lab in dm.support_dofs]).reshape(-1, 3)
        rscale = reaction_scale(Ro, dm.F[:, k], float(ccx.info.get("gross_reaction_N", [0.0] * (k + 1))[k]))
        c = {"U": _rel(ccx.U[:, :, k], own.U[:, :, k]), "von_mises": _rel(ccx.vm[:, k], own.vm[:, k]),
             "stress": _rel(ccx.S[:, :, k], own.S[:, :, k]),
             "reactions": float(np.abs(Rc - Ro).max() / rscale) if len(Ro) else 0.0,
             "reaction_scale_N": rscale, "max_U_mm": float(np.linalg.norm(own.U[:, :, k], axis=1).max()),
             "max_von_mises_MPa": float(own.vm[:, k].max()),
             f"{label}_equilibrium": float(ccx.equilibrium[name]),
             f"reactions_{label}_N": {lab: ccx.reactions[name][lab] for lab in dm.support_dofs}}
        cases[name] = c
    worst = {q: max((c[q] for c in cases.values()), default=0.0) for q in ("U", "von_mises", "stress", "reactions")}
    agrees = all(worst[q] <= tol[q] for q in ("U", "von_mises", "reactions"))
    return {"cases": cases, "worst": worst, "tolerances": {q: tol[q] for q in ("U", "von_mises", "reactions")}, "agrees": agrees}


def compare_modal(own, ccx: CcxModal, tol: dict | None = None, label: str = "ccx") -> dict:
    """Elastic modes paired in order (rigid modes of a free body left out on both sides); MAC unweighted over all DOFs,
    and for a cluster of near-equal frequencies (1e-4) the share of the own shape in the ccx subspace of the cluster."""
    tol = {**TOLERANCES, **(tol or {})}
    n = own.shapes.shape[0]
    el, f_own, ce = elastic_modes(own, ccx.frequencies, RIGID_REL)
    m = min(len(el), len(ce))
    A = own.shapes.reshape(3 * n, -1)[:, el[:m]]
    B = ccx.shapes.reshape(3 * n, -1)[:, ce[:m]]
    fc = ccx.frequencies[ce[:m]]
    modes = []
    for j in range(m):
        a, b = A[:, j], B[:, j]
        mac = float((a @ b) ** 2 / ((a @ a) * (b @ b))) if (a @ a) > 0 and (b @ b) > 0 else 0.0
        mac, _ = cluster_mac(mac, a, B, fc, j, 1e-4)
        modes.append({"mode": j + 1, "own_Hz": float(f_own[j]), f"{label}_Hz": float(fc[j]),
                      "frequency_rel": float(abs(fc[j] - f_own[j]) / f_own[j]), "mac": mac})
    worst_f = max((x["frequency_rel"] for x in modes), default=0.0)
    min_mac = min((x["mac"] for x in modes), default=1.0)
    return {"modes": modes, "compared": m, "rigid_modes_own": int(np.sum(own.rigid)),
            f"rigid_modes_{label}": int(len(ccx.frequencies) - len(ce)),
            "worst": {"frequency": worst_f, "mac": min_mac},
            "tolerances": {"frequency": tol["frequency"], "mac": tol["mac"]},
            "agrees": bool(m > 0 and worst_f <= tol["frequency"] and min_mac >= tol["mac"])}


def cross_check(dm: DiscreteModel, own, kind: str, workdir: str | Path, *, title: str = "", tol: dict | None = None,
                keep_files: bool = False, **run) -> dict:
    """Solve `dm` in CalculiX and compare with the own results `own` of analysis type `kind` ('static' | 'modal').
    `run` goes to `run_ccx` (exe, threads, timeout, cancel). The work folder is removed unless `keep_files`."""
    wd = Path(workdir)
    try:
        if kind == "static":
            ccx = solve_static(dm, wd, title=title, **run)
            out = compare_static(own, ccx, dm, tol)
            info = ccx.info
        elif kind == "modal":
            if own.info.get("prestress"):
                raise deck.DeckError("a prestressed modal analysis cannot be cross-checked with CalculiX yet")
            ccx_m = solve_modal(dm, wd, len(own.frequencies), title=title, **run)
            out = compare_modal(own, ccx_m, tol)
            info = ccx_m.info
        else:
            raise deck.DeckError(f"no CalculiX cross-check for analysis type {kind!r} (static, modal)")
    finally:
        if not keep_files:
            shutil.rmtree(wd, ignore_errors=True)
    out = {"backend": "calculix", "type": kind, **out,
           "ccx": {"exe": info["run"]["exe"], "version": info["run"]["version"], "seconds": info["run"]["seconds"],
                   "threads": info["run"]["threads"], "equation_solver_threads": info["run"]["equation_solver_threads"]}}
    if keep_files:
        out["workdir"] = str(wd)
    json.dumps(out)                                        # the report must be plain JSON (MCP, CLI)
    return out
