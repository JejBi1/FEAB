"""Harmonic response: steady vibration under a force or a sine base excitation over a frequency range.

Two independent methods that check each other:
- `modal` (default): mode superposition over the linked modal basis + the static (mode-acceleration) correction for the
  truncated modes; one factorization of K, everything else is small. Modal damping ratio, structural eta, Rayleigh.
- `direct`: the complex symmetric system (K (1 + i eta) + i w (a M + b K) - w^2 M) u = F at every frequency, one rslab
  symbolic analysis for the whole sweep and a numeric complex LDL^T factor per frequency. Exact for the given damping,
  no basis needed; a modal damping ratio does not exist here (use eta or Rayleigh).

Loads of a case: structural loads (force, pressure ...) with their amplitude at every frequency, and `sine_base`
excitations (relative response to a moving base). Results: envelopes over frequency of the displacement amplitude, the
von Mises stress (largest over the phase) and the absolute acceleration [g]; curves of their maxima over frequency.
Probes (`feab.post.probes`): the complex response at every frequency (displacement, absolute acceleration [g] and the
transmissibility = absolute acceleration per g of base input, stress components, von Mises largest over the phase).
FE bolts: the complex section forces of every bolt per frequency (`bolts[name]["forces"]`, (nf, 9, nc), with the clamp force F_clamp); the summary
gives the largest amplitudes and N_static +/- the axial amplitude (`_response.bolt_results`).
"""
from __future__ import annotations

import time

import numpy as np

from feab.analyses import _response as rsp
from feab.analyses._response import (CONSTRAINTS, INHERIT_SUPPORTS, INPUTS, OPTIONAL_INPUTS, PHYSICS, PROBES,  # noqa: F401
                                     SHELL_BASIS, TEXT_SETTINGS, attach, build)
from feab.discrete import DiscreteModel
from feab.kernel.solver import SymmetricSweep, add_warnings, merge_info
from feab.post import ResponseResults
from feab.post.probes import Probes

# the other declarations (inputs, FE bolts, probes, supports of the basis) come from `_response`
EXCITATIONS = frozenset({'sine_base'})   # base excitation features this analysis uses (the session refuses the others)
SETTINGS: dict[str, float | str | None] = {"f_min": None, "f_max": None, "points": 200.0, "spacing": "log", "method": "modal",
                                            **rsp.DAMPING, "base_case": ""}
CHOICES = {"spacing": ("log", "linear"), "method": ("modal", "direct")}
Results = ResponseResults


def _columns(dm: DiscreteModel, F: np.ndarray, kind: str):
    """Load columns: (case, amplitude(f) -> scalar, direction or None), the force vectors of the force columns, the
    directions of the base columns and onehot (m, nc) = 1 at (column, its case).
    F (nf, nc) = the structural loads of the cases on the unknowns (`_response.System.force_loads`)."""
    cols, forces, dirs = [], [], []
    for k, name in enumerate(dm.case_names):
        Fk = F[:, k]
        if np.any(Fk):
            cols.append((k, None, None))
            forces.append(Fk)
        for e in dm.info.get("excitation", {}).get(name, []):
            if e["kind"] != kind:
                raise rsp.ResponseError(f"case {name!r}: a {e['kind']} excitation does not belong to this analysis")
            cols.append((k, e, e["direction"]))
            dirs.append(e["direction"])
    if not cols:
        raise rsp.ResponseError("no load: give a force / pressure or a base excitation in a load case")
    onehot = np.zeros((len(cols), len(dm.case_names)))
    onehot[np.arange(len(cols)), [k for k, _, _ in cols]] = 1.0
    return cols, forces, dirs, onehot


def frequency_grid(dm: DiscreteModel) -> np.ndarray:
    """The frequencies of the sweep: the log or linear grid of the settings plus the points around every mode of the basis
    (resonance, half-power points of the effective damping)."""
    s = {**SETTINGS, **dm.info.get("settings", {})}
    return rsp.grid(s, dm.arrays["lam"], max(float(s["damping"]), 0.5 * float(s["eta"])), dense=False)


def base_load_vector(dm: DiscreteModel, direction) -> np.ndarray:
    """The base load of a unit acceleration [mm/s^2] along `direction` as nodal forces on the extended DOFs (mesh, then the
    extra nodes): the load -M r d of the unknowns (`_response.System.base_loads`: the fixed-base convention of the
    participation factors, the rows of M of the free DOFs times the rigid translation of the free DOFs) placed on the DOF
    that each unknown is, so that T^T f = that load (an external solver that reduces its constraints the same way sees the
    same load)."""
    sysm = rsp.System(dm, mass=True)
    g = sysm.base_loads([direction])[:, 0]
    T, _ = sysm.space.block_map()
    T = T.tocsr()
    rows = np.nonzero((np.diff(T.indptr) == 1) & (np.abs(T.data[np.minimum(T.indptr[:-1], len(T.data) - 1)] - 1.0) < 1e-15))[0]
    own = np.full(sysm.nf, -1, np.int64)
    own[T.indices[T.indptr[rows]]] = rows
    if (own < 0).any():
        raise rsp.ResponseError("an unknown of the model is no DOF of a node: the base load has no nodal form")
    f = np.zeros(T.shape[0])
    f[own] = g
    return f


def _amplitudes(cols, f: float) -> np.ndarray:
    out = np.empty(len(cols))
    for i, (_, e, _) in enumerate(cols):
        if e is None:
            out[i] = 1.0
        elif e.get("g") is not None:
            out[i] = rsp.G * e["g"]
        else:
            out[i] = rsp.G * rsp.loglog(e["table"], np.array([f]))[0]
    return out


def max_over_phase_norm(re: np.ndarray, im: np.ndarray) -> np.ndarray:
    """|vector| largest over the phase of the complex vectors re + i im given by their component planes (3, nc, n)."""
    A = re[0] * re[0] + re[1] * re[1] + re[2] * re[2]
    B = im[0] * im[0] + im[1] * im[1] + im[2] * im[2]
    C = re[0] * im[0] + re[1] * im[1] + re[2] * im[2]
    return np.sqrt(np.maximum(0.5 * (A + B) + np.sqrt(0.25 * (A - B) ** 2 + C ** 2), 0.0))


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> ResponseResults:
    s = {**SETTINGS, **dm.info.get("settings", {})}
    t, t0 = {}, time.perf_counter()
    if np.any(dm.g):
        raise rsp.ResponseError("prescribed displacements are not a harmonic load: use sine_base for a moving base")
    sysm = rsp.System(dm, mass=True)
    cols, forces, dirs, onehot = _columns(dm, sysm.force_loads(), "sine")
    L = np.zeros((sysm.nf, len(cols)))
    fi = di = 0
    base_vecs = sysm.base_loads(dirs) if dirs else None
    for i, (_, e, _) in enumerate(cols):
        if e is None:
            L[:, i] = forces[fi]
            fi += 1
        else:
            L[:, i] = base_vecs[:, di]
            di += 1
    nc, n = len(dm.case_names), len(dm.nodes)
    basedir = np.array([d if d is not None else (0.0, 0.0, 0.0) for (_, _, d) in cols])      # (m, 3)
    phi, lam = dm.arrays["phi"], dm.arrays["lam"]
    f = frequency_grid(dm)
    t["setup"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    info: dict = {"method": s["method"], "frequencies": len(f), "damping": {k: s[k] for k in rsp.DAMPING}, "warnings": rsp.mass_check(dm, dirs)}
    u_env = np.zeros((nc, n))                                              # envelopes (case, node), transposed at the end
    vm_env = np.zeros((nc, n))
    a_env = np.zeros((nc, n))
    curves = {"max_u_mm": np.zeros((len(f), nc)), "max_vm_MPa": np.zeros((len(f), nc)), "max_acc_g": np.zeros((len(f), nc))}
    pr = Probes.of(dm)
    if pr is not None:
        npr, nfq = len(pr), len(f)
        P_u, P_a = np.zeros((npr, nfq, 3, nc), complex), np.zeros((npr, nfq, 3, nc), complex)
        P_S, P_vm, P_in = np.zeros((npr, nfq, 6, nc), complex), np.zeros((npr, nfq, nc)), np.zeros((nfq, nc))
    space = sysm.space
    nb = space.n_bolts
    if nb:
        Bf = np.zeros((nb, len(f), len(rsp.bd.COMPONENTS), nc), complex)                       # bolt section forces per frequency
    if s["method"] == "modal":
        phi_r = sysm.basis(phi)                                            # the mode shapes in the unknowns
        p = phi_r.T @ L                                                    # (k, m)
        R, plan = sysm.static_correction(L, phi_r, lam, p, budget_gb)
        # u = basis Z and sigma = stress Z with the coordinates Z = (modal q; the static factor) of a frequency: REAL
        # matrices, so each field is one real product of the (2 nc, K) real and imaginary parts of Z with the basis (no
        # promotion of the mesh-sized matrices to complex). The bases are stored (K, component, node): the products give
        # contiguous planes (case, node) of every component, the layout of the envelopes below.
        K = len(lam) + len(cols)
        phi_T = np.ascontiguousarray(np.concatenate([phi, R], axis=1).reshape(n, 3, K).transpose(2, 1, 0))     # (K, 3, n)
        S_T = np.ascontiguousarray(np.concatenate([sysm.stresses(phi, phi_r), sysm.stresses(R, sysm.R_red)], axis=2).transpose(2, 1, 0))   # (K, 6, ns)
        if pr is not None:                                                 # the probes work on their small bases (shells: the top)
            Bp, Sp = pr.nodal(phi_T.transpose(2, 1, 0)), pr.nodal(S_T[:, :, :n].transpose(2, 1, 0))      # (np, 3, K), (np, 6, K)
        dfun = rsp.damping_terms(s, lam)
        info["modes"] = int(len(lam))
        if nb:
            Bcat = np.concatenate([space.bolt_components(phi_r), space.bolt_components(sysm.R_red)], axis=2)
    else:
        if float(s["damping"]) > 0:
            raise rsp.ResponseError("the direct method has no modal damping ratio: set damping 0 and use eta or Rayleigh")
        sweep = SymmetricSweep(sysm.nf, sysm.indptr, sysm.indices, budget_gb=budget_gb, threads=threads, nrhs=nc)
        plan = sweep.plan.as_dict() if sweep.plan else {"engine": "scipy-splu"}
        eta, ra, rb = float(s["eta"]), float(s["rayleigh_a"]), float(s["rayleigh_b"])
    for j, fr in enumerate(f):
        om = 2 * np.pi * fr
        W = onehot * _amplitudes(cols, fr)[:, None]                        # (m, nc) amplitude of each column per case
        if s["method"] == "modal":
            Q = (p / dfun(om)[:, None]) @ W                                # (k, nc)
            Wr = W * rsp.residual_factor(s, om)                           # the static correction is quasi-static
            Z = np.concatenate([Q, Wr], axis=0)                            # (k + m, nc) complex
            Zr = np.concatenate([Z.real, Z.imag], axis=1)                  # (k + m, 2 nc) real
            UR = (Zr.T @ phi_T.reshape(K, 3 * n)).reshape(2, nc, 3, n)     # real, imaginary part of the components
            SR_ = (Zr.T @ S_T.reshape(K, -1)).reshape(2, nc, 6, -1)
            ur, ui, sr, si = (a.transpose(1, 0, 2) for a in (UR[0], UR[1], SR_[0], SR_[1]))     # (3 or 6, nc, n or ns) planes
            if nb:
                Bf[:, j] = np.einsum("brk,kc->brc", Bcat, Z)
            if pr is not None:
                pu, ps = np.einsum("prk,kc->prc", Bp, Z), np.einsum("prk,kc->prc", Sp, Z)    # (np, 3, nc), (np, 6, nc)
        else:
            data = sysm.dK * (1 + 1j * eta) + 1j * om * (ra * sysm.dM + rb * sysm.dK) - om * om * sysm.dM
            X = sweep.solve(data, L @ W)
            U = space.expand(X, offsets=False)
            if nb:
                Bf[:, j] = space.bolt_components(X)
            Sri = sysm.stresses(np.concatenate([U.real, U.imag], axis=1), np.concatenate([X.real, X.imag], axis=1))
            U3 = U.reshape(n, 3, nc)
            ur, ui = (np.ascontiguousarray(a.transpose(1, 2, 0)) for a in (U3.real, U3.imag))           # (3, nc, n)
            sr, si = (np.ascontiguousarray(a.transpose(1, 2, 0)) for a in (Sri[:, :, :nc], Sri[:, :, nc:]))   # (6, nc, ns)
            if pr is not None:
                pu, ps = pr.vectors(U), pr.nodal(Sri[:n, :, :nc] + 1j * Sri[:n, :, nc:])      # (np, 3, nc), (np, 6, nc)
        um = max_over_phase_norm(ur, ui)
        vm = sysm.worst(rsp.vm_envelope(np.moveaxis(sr, 0, -1), np.moveaxis(si, 0, -1)))   # (nc, n)
        b = (W.T @ basedir)                                                # (nc, 3) base acceleration amplitude per case
        am = max_over_phase_norm(-om * om * ur + b.T[:, :, None], -om * om * ui) / rsp.G
        u_env, vm_env, a_env = np.maximum(u_env, um), np.maximum(vm_env, vm), np.maximum(a_env, am)
        if pr is not None:
            P_u[:, j], P_S[:, j] = pu, ps
            P_a[:, j] = (-om * om * pu + b.T[None]) / rsp.G
            P_vm[:, j] = rsp.vm_max_over_phase(np.moveaxis(ps, 1, -1))
            P_in[j] = np.linalg.norm(b, axis=1) / rsp.G
        curves["max_u_mm"][j], curves["max_vm_MPa"][j], curves["max_acc_g"][j] = um.max(axis=1), vm.max(axis=1), am.max(axis=1)
    t["sweep"] = time.perf_counter() - t0
    merge_info(info, {"dof": int(dm.ndof), "plan": plan, "times_s": {k: round(v, 3) for k, v in t.items()}, **dm.info})
    add_warnings(info, "static correction factor", sysm)
    if s["method"] != "modal":
        add_warnings(info, "sweep factor", sweep)
    probes = {}
    if pr is not None:
        arrays = {"u_mm": P_u, "acc_g": P_a, "S_MPa": P_S, "von_mises_MPa": P_vm}
        if P_in.any():                                                     # base excitation: transmissibility in g per g
            with np.errstate(divide="ignore", invalid="ignore"):
                arrays["transmissibility"] = np.where(P_in[None, :, None, :] > 0, P_a / P_in[None, :, None, :], np.nan)
            arrays["input_g"] = np.broadcast_to(P_in, (len(pr), *P_in.shape))
        probes = pr.collect(arrays)
        info["probe_kind"] = "harmonic"
    bolts = rsp.bolt_results(info, "harmonic", space, Bf if nb else None, f, dm.case_names)
    fields = {"u_mm": u_env, "von_mises_MPa": vm_env, "acc_g": a_env}
    return ResponseResults(dm.case_names, f, {k: np.ascontiguousarray(v.T) for k, v in fields.items()}, curves, info, probes=probes,
                           bolts=bolts)
