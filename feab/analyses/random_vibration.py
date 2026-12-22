"""Random vibration: RMS (1-sigma) response to a stationary random base acceleration given by its PSD.

Mode superposition over the linked modal basis with the static correction (see `_response`). The RMS is
sqrt(integral |H(f)|^2 S(f) df) over a grid that is dense around every mode (the peaks are only about 2 zeta f_j wide).
Several `random_base` excitations of one case are taken as uncorrelated (their variances add). The von Mises RMS is the
Segalman equivalent sqrt(E[sigma^T P sigma]).

Every field is a linear function of the small vector Z(f) of generalized coordinates (the k modal ones and the static
factor of each load column), so the displacement variance and the von Mises moments are quadratic forms of it: the
real covariances C_p = sum_f w S f^p Re(Z Z^H) (p = 0, 1, 2, 4) are summed over the grid and the mesh is visited once
(`_node_variances`), not once per frequency. Only the largest acceleration PSD over the mesh at every frequency needs
the field itself (`_acceleration`, real blocked products); the probes and bolts work on their small bases.

Results are 1-sigma; the summary also gives 3-sigma explicitly (as users of commercial codes otherwise scale by hand).

For spectral fatigue (`fatigue` linked to this analysis) the spectral moments m_p = integral f^p G_vm(f) df, p = 0, 1, 2, 4,
of the equivalent von Mises stress process (Preumont and Pieffort 1994: its one-sided PSD is G_vm = trace(Q G_sigma),
the same quadratic form as the Segalman RMS, so m_0 = the von Mises variance) are kept per node in `moments["vm_eq"]`
(n, 4, nc) [MPa^2 Hz^p]; four numbers per node instead of the PSD.

Probes (`feab.post.probes`): the one-sided response PSD at every frequency of the grid - displacement components
[mm^2/Hz], absolute acceleration components [g^2/Hz], stress components [MPa^2/Hz] and the equivalent von Mises PSD
(the Segalman quadratic form, so its integral is the von Mises variance) - with the input PSD; the summary gives the
RMS (trapezoid over the same grid), 3-sigma and a single-mode Miles estimate at the PSD peak as a sanity line.
FE bolts: the one-sided PSD of every bolt section force (`bolts[name]["psd"]`, (nf, 9, nc), with the clamp force F_clamp); the summary gives the RMS,
3-sigma and N_static +/- 3 sigma of the axial force.
"""
from __future__ import annotations

import time

import numpy as np

from feab.analyses import _response as rsp
from feab.analyses._response import (CONSTRAINTS, INHERIT_SUPPORTS, INPUTS, OPTIONAL_INPUTS, PHYSICS, PROBES,  # noqa: F401
                                     SHELL_BASIS, TEXT_SETTINGS, attach, build)
from feab.analyses.harmonic import _columns
from feab.discrete import DiscreteModel
from feab.kernel.solver import add_warnings, merge_info
from feab.post import ResponseResults
from feab.post.probes import Probes

# the other declarations (inputs, FE bolts, probes, supports of the basis) come from `_response`
EXCITATIONS = frozenset({'random_base'})   # base excitation features this analysis uses (the session refuses the others)
SETTINGS: dict[str, float | str | None] = {"f_min": 0.0, "f_max": 0.0, "points": 200.0, "spacing": "log", **rsp.DAMPING, "base_case": ""}
CHOICES = {"spacing": ("log", "linear")}
Results = ResponseResults


def frequency_grid(dm: DiscreteModel) -> np.ndarray:
    """The frequencies of the integration: the grid of the settings (f_min / f_max 0 = the band of the PSD tables) plus a
    dense set of points around every mode of the basis (the peaks are about 2 zeta f_j wide)."""
    s = {**SETTINGS, **dm.info.get("settings", {})}
    tables = [np.asarray(e["table"], float) for e in (x for v in dm.info.get("excitation", {}).values() for x in v)
              if e["kind"] == "psd"]
    if not tables:
        raise rsp.ResponseError("no random_base excitation")
    s["f_min"] = float(s["f_min"]) or min(tb[0, 0] for tb in tables)
    s["f_max"] = float(s["f_max"]) or max(tb[-1, 0] for tb in tables)
    return rsp.grid(s, dm.arrays["lam"], dense=True)


def trapezoid_weights(f: np.ndarray) -> np.ndarray:
    """Weights of the trapezoid rule over the frequency points: integral g df = sum w g."""
    w = np.zeros_like(f)
    w[1:] += 0.5 * np.diff(f)
    w[:-1] += 0.5 * np.diff(f)
    return w


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> ResponseResults:
    s = {**SETTINGS, **dm.info.get("settings", {})}
    t, t0 = {}, time.perf_counter()
    if np.any(dm.g):
        raise rsp.ResponseError("prescribed displacements are not used by a random vibration analysis: hold the faces and "
                                "use random_base for a moving base")
    sysm = rsp.System(dm, mass=True)
    cols, forces, dirs, onehot = _columns(dm, sysm.force_loads(), "psd")
    if forces:
        raise rsp.ResponseError("random vibration takes random_base excitations only")
    L = sysm.base_loads(dirs)
    nc, n, m = len(dm.case_names), len(dm.nodes), len(cols)
    tables = [np.asarray(e["table"], float) for (_, e, _) in cols]
    phi, lam = dm.arrays["phi"], dm.arrays["lam"]
    f = frequency_grid(dm)
    w = trapezoid_weights(f)
    phi_r = sysm.basis(phi)                                               # the mode shapes in the unknowns
    p = phi_r.T @ L
    R, plan = sysm.static_correction(L, phi_r, lam, p, budget_gb)
    space = sysm.space
    nb = space.n_bolts
    k = len(lam)
    K = k + m                                                             # generalized coordinates: k modal + m static ones
    basis = np.concatenate([phi, R], axis=1).reshape(n, 3, K)             # displacement u = basis Z, (n, 3, K)
    stress = np.concatenate([sysm.stresses(phi, phi_r), sysm.stresses(R, sysm.R_red)], axis=2)    # sigma = stress Z, (ns, 6, K)
    dfun = rsp.damping_terms(s, lam)
    D = np.asarray(dirs, float)                                           # (m, 3)
    t["setup"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    # Only the small complex coordinates Z_j of each frequency depend on the frequency. The mesh fields are quadratic
    # forms of them, summed over the frequencies in real K x K covariances and evaluated once per node.
    Sg = np.array([rsp.loglog(tb, f) for tb in tables]).T                 # (nf, m) g^2/Hz per column
    psd_in = Sg @ onehot
    act = np.flatnonzero(Sg.any(axis=1))                                  # the frequencies the input reaches
    fa, Sga, wa = f[act], Sg[act], w[act]
    om = 2 * np.pi * fa
    Z = np.zeros((len(act), K, m), complex)
    Z[:, :k] = p[None] / dfun(om[:, None])[:, :, None]                    # (na, K, m) per unit base acceleration
    Z[:, k + np.arange(m), np.arange(m)] = np.array([rsp.residual_factor(s, o) for o in om])[:, None]   # the static correction
    Wc = onehot[None] * (Sga * rsp.G ** 2)[:, :, None] * wa[:, None, None]    # (na, m, nc) S(f) df per case
    C = np.empty((nc, len(MOMENTS), K, K))
    for c in range(nc):
        for q, e in enumerate(MOMENTS):
            C[c, q] = _covariance(Z, Wc[:, :, c] * fa[:, None] ** e)
    var_u, mom = _node_variances(basis, stress[:n], C)                    # (n, nc), m0, m1, m2, m4 of the von Mises: (n, 4, nc)
    if sysm.layers == 2:                                                  # shells: the surface with the larger RMS, all its moments
        low = _node_variances(basis, stress[n:], C)[1]
        mom = np.where(low[:, :1] > mom[:, :1], low, mom)
    var_vm = mom[:, 0]
    var_a, acc_psd = np.zeros((n, nc)), np.zeros((len(f), nc))
    Phia = np.ascontiguousarray(np.concatenate([basis, np.broadcast_to(D.T[None], (n, 3, m))], axis=2).transpose(1, 0, 2))   # (3, n, K + m)
    Za = np.concatenate([-(om ** 2)[:, None, None] * Z, np.broadcast_to(np.eye(m, dtype=complex), (len(act), m, m))], axis=1)
    _acceleration(Phia, Za, onehot, Sga, wa, act, var_a, acc_psd)         # absolute acceleration per unit base acceleration (g/g)
    if nb:
        Bphi, BR = space.bolt_components(phi_r), space.bolt_components(sysm.R_red)   # (b, 9, k), (b, 9, m)
        Hb = np.einsum("brk,jkm->bjrm", np.concatenate([Bphi, BR], axis=2), Z)       # bolt forces per unit base acceleration
        Bpsd = np.zeros((nb, len(f), len(rsp.bd.COMPONENTS), nc))
        Bpsd[:, act] = np.einsum("bjrm,jmc->bjrc", np.abs(Hb) ** 2, onehot[None] * (Sga * rsp.G ** 2)[:, :, None])
    pr = Probes.of(dm)
    if pr is not None:
        npr, nfq = len(pr), len(f)
        P_u, P_a = np.zeros((npr, nfq, 3, nc)), np.zeros((npr, nfq, 3, nc))
        P_S, P_vm = np.zeros((npr, nfq, 6, nc)), np.zeros((npr, nfq, nc))
        _probes(pr, basis, stress[:n], Z, D, om, onehot, Sga, act, P_u, P_a, P_S, P_vm)
    t["integration"] = time.perf_counter() - t0
    info = {"sigma": 1, "frequencies": len(f), "band_Hz": [float(f[0]), float(f[-1])], "modes": int(len(lam)),
            "damping": {k: s[k] for k in rsp.DAMPING}, "warnings": rsp.mass_check(dm, dirs),
            "input_grms": {name: float(np.sqrt((psd_in[:, k] * w).sum())) for k, name in enumerate(dm.case_names)},
            "dof": int(dm.ndof), "plan": plan, "times_s": {k: round(v, 3) for k, v in t.items()}}
    merge_info(info, dm.info)
    add_warnings(info, "static correction factor", sysm)
    fields = {"u_rms_mm": np.sqrt(var_u), "von_mises_rms_MPa": np.sqrt(var_vm), "acc_rms_g": np.sqrt(var_a)}
    probes = {}
    if pr is not None:
        probes = pr.collect({"u_psd_mm2Hz": P_u, "acc_psd_g2Hz": P_a, "S_psd_MPa2Hz": P_S, "von_mises_psd_MPa2Hz": P_vm,
                             "input_psd_g2Hz": np.broadcast_to(psd_in, (len(pr), *psd_in.shape))})
        info["probe_kind"] = "random"
        info["probes"] = [_miles(dict(m), P_a[i], psd_in, f, s, dm.case_names) for i, m in enumerate(pr.meta)]
    bolts = rsp.bolt_results(info, "random", space, Bpsd if nb else None, f, dm.case_names)
    return ResponseResults(dm.case_names, f, fields, {"input_psd_g2Hz": psd_in, "max_acc_psd_g2Hz": acc_psd}, info,
                           moments={"vm_eq": mom}, probes=probes, bolts=bolts)


MOMENTS = (0, 1, 2, 4)                                                   # orders p of the spectral moments m_p kept for fatigue
_VM = np.array([[rsp.vm_parts(x, y)[2] for y in np.eye(6)] for x in np.eye(6)])   # von Mises^2 of a Voigt stress = s^T _VM s
NODE_CHUNK = 4096                                                        # nodes per block of the quadratic forms
ACC_COLUMNS = 256                                                        # real columns of a block of the acceleration pass
ACC_CHUNK = 2048                                                         # nodes of its chunk (the arrays stay in the cache)


def _covariance(Z: np.ndarray, wgt: np.ndarray) -> np.ndarray:
    """sum_{j,m} wgt[j, m] Re(Z[j, :, m] Z[j, :, m]^H): the real symmetric (K, K) covariance of the coordinates Z (nf, K, m)."""
    na, K, m = Z.shape
    X = np.ascontiguousarray(Z.real.transpose(1, 0, 2)).reshape(K, na * m)
    Y = np.ascontiguousarray(Z.imag.transpose(1, 0, 2)).reshape(K, na * m)
    wv = wgt.reshape(-1)
    Cv = (X * wv) @ X.T + (Y * wv) @ Y.T
    return 0.5 * (Cv + Cv.T)


def _node_variances(basis: np.ndarray, stress: np.ndarray, C: np.ndarray):
    """Per node and case: the displacement variance sum_r (B C B^T)_rr (n, nc) from the displacement basis (n, 3, K) and the
    spectral moments of the equivalent von Mises stress (n, 4, nc), the quadratic forms tr(P S C S^T) of the stress basis
    (n, 6, K); C (nc, 4, K, K) are the covariances of the moments (`MOMENTS`)."""
    n, _, K = basis.shape
    nc, nq = C.shape[:2]
    Cu = np.concatenate(list(C[:, 0]), axis=1)                           # (K, nc K)
    Cv = np.concatenate(list(C.reshape(nc * nq, K, K)), axis=1)          # (K, nc nq K), column block c * nq + q
    var_u, mom = np.empty((n, nc)), np.empty((n, nq, nc))
    for a in range(0, n, NODE_CHUNK):
        sl = slice(a, a + NODE_CHUNK)
        B, S = basis[sl], stress[sl]
        nn = len(B)
        T = (B.reshape(nn * 3, K) @ Cu).reshape(nn, 3, nc, K)
        var_u[sl] = np.einsum("nrk,nrck->nc", B, T)
        T = (S.reshape(nn * 6, K) @ Cv).reshape(nn, 6, nc * nq, K)
        mom[sl] = np.einsum("nrk,nrck->nc", np.matmul(_VM, S), T).reshape(nn, nc, nq).transpose(0, 2, 1)
    return var_u, mom


def _acceleration(Phia: np.ndarray, Za: np.ndarray, onehot: np.ndarray, Sg: np.ndarray, w: np.ndarray, act: np.ndarray,
                  var_a: np.ndarray, acc_psd: np.ndarray) -> None:
    """Absolute acceleration (g/g) of every node: its variance goes into var_a (n, nc) and the largest acceleration PSD over
    the nodes at every frequency of the input into acc_psd (nf, nc). The latter needs the field at every frequency; it is
    evaluated by real products of the basis Phia (3, n, K + m) with the coordinates Za (na, K + m, m) (the input PSD Sg
    (na, m) folded into them as its square root), in blocks of frequencies and chunks of nodes that stay in the cache."""
    _, n, Ka = Phia.shape
    na, _, m = Za.shape
    step = max(1, ACC_COLUMNS // (2 * m))
    for a in range(0, na, step):
        jb = slice(a, a + step)
        Zs = Za[jb] * np.sqrt(Sg[jb])[:, None, :]
        nb = len(Zs)
        h = nb * m
        Zr = np.concatenate([Zs.real.transpose(1, 0, 2).reshape(Ka, h), Zs.imag.transpose(1, 0, 2).reshape(Ka, h)], axis=1)
        wb, gmax = w[jb], np.zeros((nb, onehot.shape[1]))
        A = np.empty((min(ACC_CHUNK, n), 2 * h))
        tot = np.empty_like(A)
        for c0 in range(0, n, ACC_CHUNK):
            c1 = min(c0 + ACC_CHUNK, n)
            Ac, tc = A[:c1 - c0], tot[:c1 - c0]
            for r in range(3):
                np.matmul(Phia[r, c0:c1], Zr, out=Ac)                  # real and imaginary part of component r
                if r == 0:
                    np.square(Ac, out=tc)
                else:
                    np.square(Ac, out=Ac)
                    tc += Ac
            g = (tc[:, :h] + tc[:, h:]).reshape(c1 - c0, nb, m) @ onehot   # (nodes, nb, nc) PSD of the case, g^2/Hz
            var_a[c0:c1] += g.transpose(0, 2, 1) @ wb
            np.maximum(gmax, g.max(axis=0), out=gmax)
        acc_psd[act[jb]] = gmax


def _probes(pr: Probes, basis: np.ndarray, stress: np.ndarray, Z: np.ndarray, D: np.ndarray, om: np.ndarray, onehot: np.ndarray,
            Sg: np.ndarray, act: np.ndarray, P_u, P_a, P_S, P_vm) -> None:
    """The response PSDs of the probes at the frequencies of the input (small: the probe bases only)."""
    Bp, Sp = pr.nodal(basis), pr.nodal(stress)                           # (np, 3, K), (np, 6, K)
    Sw = onehot[None] * Sg[:, :, None]                                   # (na, m, nc) input PSD [g^2/Hz] of each column
    for a in range(0, len(act), 128):
        jb = slice(a, a + 128)
        Up = np.einsum("prk,jkm->pjrm", Bp, Z[jb])                       # (np, nb, 3, m)
        Stp = np.einsum("prk,jkm->pjmr", Sp, Z[jb])                      # (np, nb, m, 6)
        j, Sb = act[jb], Sw[jb]
        P_u[:, j] = np.einsum("pjrm,jmc->pjrc", np.abs(Up) ** 2, Sb * rsp.G ** 2)
        acc = -(om[jb] ** 2)[None, :, None, None] * Up + D.T[None, None]
        P_a[:, j] = np.einsum("pjrm,jmc->pjrc", np.abs(acc) ** 2, Sb)
        P_S[:, j] = np.einsum("pjmr,jmc->pjrc", np.abs(Stp) ** 2, Sb * rsp.G ** 2)
        Ap, Bq, _ = rsp.vm_parts(Stp.real, Stp.imag)
        P_vm[:, j] = np.einsum("pjm,jmc->pjc", Ap + Bq, Sb * rsp.G ** 2)


def _miles(meta: dict, acc_psd: np.ndarray, psd_in: np.ndarray, f: np.ndarray, s: dict, cases: list[str]) -> dict:
    """Single-mode Miles estimates at the peak f_n of the probe's acceleration PSD, Q = 1 / (2 zeta): `grms` =
    sqrt(pi/2 f_n G_out(f_n) / Q) from the probe's own peak (the mode at the probe, its transmissibility included) and
    `grms_sdof` = sqrt(pi/2 f_n Q G_in(f_n)), the classic line of a single oscillator on the base. A sanity line for the
    computed RMS: it carries one mode only and assumes a flat input near it."""
    if "acceleration" not in meta.get("quantities", ()):
        return meta
    zeta = max(float(s["damping"]), 0.5 * float(s["eta"]))
    if zeta <= 0:
        return meta
    Q = 1.0 / (2.0 * zeta)
    meta["miles"] = {}
    for c, cn in enumerate(cases):
        out = acc_psd[:, :, c].sum(axis=1)
        j = int(np.argmax(out))
        meta["miles"][cn] = {"grms": float(np.sqrt(0.5 * np.pi * f[j] * out[j] / Q)),
                             "grms_sdof": float(np.sqrt(0.5 * np.pi * f[j] * Q * psd_in[j, c])), "f_n_Hz": float(f[j]), "Q": Q,
                             "peak_psd_g2Hz": float(out[j]), "input_psd_g2Hz": float(psd_in[j, c]),
                             "note": "single-mode estimate (Miles) at the PSD peak of the probe; a check only"}
    return meta
