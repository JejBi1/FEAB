"""Response spectrum (shock): peak response to a base shock given by its shock response spectrum (SRS).

Mode j responds with the peak modal displacement |Gamma_j . d| SRS(f_j) / w_j^2 (the SRS read as pseudo-acceleration);
the modal peaks are combined by SRSS or CQC (correlated close modes, zeta from `damping`). The missing mass - what the
computed modes do not carry - is the static correction times the zero-period acceleration (the SRS at its highest
frequency) and is added by SRSS. Displacements and stress components are combined per component; von Mises is then
taken of the combined components (common practice; the signs of the components are lost). Several shock_base excitations of one case
(directions) are combined by SRSS.

Probes (`feab.post.probes`): the same combination of the probe rows only - peak displacement and stress components,
von Mises of the combined components, and the peak absolute acceleration [g]: mode j adds its pseudo-acceleration
-phi_j p_j SRS(f_j), the missing mass adds (d + sum_j phi_j p_j) ZPA (the part of the rigid base motion that the
computed modes do not carry moves with the base).
FE bolts: every bolt section force combines like a stress component (`bolts[name]["peak"]`, (1, 9, nc), with the clamp force F_clamp); the summary
gives the peaks and N_static +/- the axial peak.
"""
from __future__ import annotations

import time

import numpy as np

from feab.analyses import _response as rsp
from feab.analyses._response import (CONSTRAINTS, INHERIT_SUPPORTS, INPUTS, OPTIONAL_INPUTS, PHYSICS, PROBES,  # noqa: F401
                                     SHELL_BASIS, TEXT_SETTINGS, attach, build)
from feab.analyses.harmonic import _columns
from feab.discrete import DiscreteModel
from feab.kernel.recovery import von_mises
from feab.kernel.solver import add_warnings, merge_info
from feab.model.units import G
from feab.post import ResponseResults
from feab.post.probes import Probes

# the other declarations (inputs, FE bolts, probes, supports of the basis) come from `_response`
EXCITATIONS = frozenset({'shock_base'})   # base excitation features this analysis uses (the session refuses the others)
SETTINGS: dict[str, float | str | None] = {"combination": "srss", "damping": 0.05, "base_case": ""}
CHOICES = {"combination": ("srss", "cqc")}
Results = ResponseResults


def spectrum_at(table: np.ndarray, f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(SRS at the frequencies f, mask of the f below the table). Above the table a mode follows the base: the value at the
    highest frequency (ZPA). Below it the first slope of the table goes on in log-log, or its first value when the table
    falls there (a mode without a value would drop out of the result)."""
    x, y = np.log(table[:, 0]), np.log(np.maximum(table[:, 1], 1e-300))
    lf = np.log(f)
    out = np.exp(np.interp(lf, x, y))
    low = lf < x[0] - 1e-12
    if low.any() and len(x) > 1 and table[0, 1] > 0:
        out[low] = np.exp(y[0] + max((y[1] - y[0]) / (x[1] - x[0]), 0.0) * (lf[low] - x[0]))
    return out, low


def cqc_rho(w: np.ndarray, zeta: float) -> np.ndarray:
    """Der Kiureghian correlation of modal peaks (equal damping)."""
    r = w[None, :] / w[:, None]
    z = zeta
    return 8 * z * z * (1 + r) * r ** 1.5 / ((1 - r * r) ** 2 + 4 * z * z * r * (1 + r) ** 2)


def _combine(X: np.ndarray, rho: np.ndarray | None) -> np.ndarray:
    """Combine modal peaks X (..., k) -> (...)."""
    if rho is None:
        return np.sqrt((X * X).sum(axis=-1))
    return np.sqrt(np.maximum(np.einsum("...i,ij,...j->...", X, rho, X), 0.0))


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> ResponseResults:
    s = {**SETTINGS, **dm.info.get("settings", {})}
    t0 = time.perf_counter()
    if np.any(dm.g):
        raise rsp.ResponseError("prescribed displacements are not used by a response spectrum analysis: hold the faces and "
                                "use shock_base for a moving base")
    sysm = rsp.System(dm, mass=True)
    cols, forces, dirs, _ = _columns(dm, sysm.force_loads(), "srs")
    if forces:
        raise rsp.ResponseError("a response spectrum analysis takes shock_base excitations only")
    L = sysm.base_loads(dirs)
    phi, lam = dm.arrays["phi"], dm.arrays["lam"]
    phi_r = sysm.basis(phi)                                               # the mode shapes in the unknowns
    p = phi_r.T @ L                                                       # (k, m) modal load per unit base acceleration
    R, plan = sysm.static_correction(L, phi_r, lam, p, budget_gb)
    Sphi, SR = sysm.stresses(phi, phi_r), sysm.stresses(R, sysm.R_red)   # (ns, 6, k): shells top, bottom
    w = np.sqrt(lam)
    fj = w / (2 * np.pi)
    rho = cqc_rho(w, float(s["damping"])) if s["combination"] == "cqc" else None
    n, nc = len(dm.nodes), len(dm.case_names)
    U2, S2 = np.zeros((3 * n, nc)), np.zeros((sysm.layers * n, 6, nc))
    space = sysm.space
    nb = space.n_bolts
    if nb:
        Bphi, BR = space.bolt_components(phi_r), space.bolt_components(sysm.R_red)   # (b, 8, k), (b, 8, m)
        B2 = np.zeros((nb, len(rsp.bd.COMPONENTS), nc))
    pr = Probes.of(dm)
    if pr is not None:
        phi_p, R_p, Sphi_p, SR_p = pr.vectors(phi), pr.vectors(R), pr.nodal(Sphi[:n]), pr.nodal(SR[:n])
        Pu2, Pa2, PS2 = np.zeros((len(pr), 3, nc)), np.zeros((len(pr), 3, nc)), np.zeros((len(pr), 6, nc))
    below: list[str] = []
    for i, (k, e, _) in enumerate(cols):
        tb = np.asarray(e["table"], float)
        sg, low = spectrum_at(tb, fj)
        sa = G * sg                                                   # mm/s^2 at every mode
        low &= p[:, i] ** 2 > 1e-3 * (p[:, i] ** 2).sum()                 # only the modes that take part
        if low.any():
            below.append(f"case {dm.case_names[k]!r}: the SRS starts at {tb[0, 0]:g} Hz, above {int(low.sum())} excited mode(s) from "
                         f"{fj[low].min():.4g} Hz; the table was extended down by its first slope: give the SRS from a lower "
                         "frequency")
        q = np.abs(p[:, i]) * sa / lam                                    # peak modal displacement
        zpa = G * tb[-1, 1]
        Uj = phi * (np.sign(p[:, i]) * q)[None, :]                        # (3n, k) signed modal peaks
        Sj = Sphi * (np.sign(p[:, i]) * q)[None, None, :]
        U2[:, k] += _combine(Uj, rho) ** 2 + (R[:, i] * zpa) ** 2
        S2[:, :, k] += _combine(Sj, rho) ** 2 + (SR[:, :, i] * zpa) ** 2
        if nb:
            B2[:, :, k] += _combine(Bphi * (np.sign(p[:, i]) * q)[None, None, :], rho) ** 2 + (BR[:, :, i] * zpa) ** 2
        if pr is not None:
            qs = np.sign(p[:, i]) * q
            Pu2[:, :, k] += _combine(phi_p * qs, rho) ** 2 + (R_p[:, :, i] * zpa) ** 2
            PS2[:, :, k] += _combine(Sphi_p * qs, rho) ** 2 + (SR_p[:, :, i] * zpa) ** 2
            Aj = -phi_p * (p[:, i] * sa / G)                          # modal pseudo-accelerations [g]
            miss = (np.asarray(cols[i][2], float)[None, :] + phi_p @ p[:, i]) * tb[-1, 1]
            Pa2[:, :, k] += _combine(Aj, rho) ** 2 + miss ** 2
    U = np.sqrt(U2).reshape(n, 3, nc)
    S = np.sqrt(S2)
    info = {"combination": s["combination"], "damping": float(s["damping"]), "modes": int(len(lam)), "warnings": rsp.mass_check(dm, dirs) + below,
            "dof": int(dm.ndof), "plan": plan, "times_s": {"total": round(time.perf_counter() - t0, 3)}}
    merge_info(info, dm.info)
    add_warnings(info, "static correction factor", sysm)
    fields = {"u_mm": np.linalg.norm(U, axis=1), "von_mises_MPa": sysm.worst(von_mises(S).T).T}
    probes = {}
    if pr is not None:
        PS = np.sqrt(PS2)
        probes = pr.collect({"u_mm": np.sqrt(Pu2)[:, None], "acc_g": np.sqrt(Pa2)[:, None], "S_MPa": PS[:, None],
                             "von_mises_MPa": von_mises(PS, axis=1)[:, None]})
        info["probe_kind"] = "spectrum"
    bolts = rsp.bolt_results(info, "spectrum", space, np.sqrt(B2)[:, None] if nb else None, np.zeros(0), dm.case_names)
    return ResponseResults(dm.case_names, np.zeros(0), fields, {}, info, probes=probes, bolts=bolts)
