"""Explicit structural dynamics: central differences with the lumped (HRZ) mass - no factorization, no factor memory.

u_{n+1} = u_n + h v_{n+1/2},  a_{n+1} = M_L^-1 (F(t_{n+1}) - K u_{n+1} - C v_{n+1/2}),  v_{n+3/2} = v_{n+1/2} + h a_{n+1}.
Second order, conditionally stable: h < (2 / omega_max)(sqrt(1 + xi^2) - xi), xi = damping ratio of the highest
mode. omega_max is estimated by power iteration (never above the Gershgorin bound), safety 0.9; the given dt (the
output step of the history) is split into equal sub-steps below that limit. The critical step is about the time a
stress wave needs to cross the smallest element, so explicit suits short events (impact, shock, wave travel) and the
implicit `transient` suits slow ones. Mass-proportional damping uses the half-step velocity (first order in damping).

The load of every sub-step is taken at the time of its displacement. Loads over time (curves, base acceleration
history, with the lumped mass in -M r a_b): see `_dynamics`; without them the loads are a step at t = 0 from rest.

FE bolts: the reduced unknowns of u = T w + c (`_space.Space`). The lumped mass is the HRZ mass reduced by T: the free
mesh DOFs keep their diagonal masses, the face nodes of each rigid body and the bolt beam mass (shank, head, nut,
washers, consistent) give one 12 x 12 block per bolt on its four extra nodes; M_L^-1 is exact (block by block). The
stability estimate takes the largest eigenvalue of M_L^-1/2 K M_L^-1/2 (power iteration, capped by its Gershgorin
bound), so the bolt blocks are in it. Preloaded bolts: the start state is the static preload state (ONE factorization of
K, only then), at rest; the preload load stays on every case.
"""
from __future__ import annotations

import math
import time

import numpy as np

from feab.analyses._dynamics import COMMON, Loads, Recorder, SettingsError, bolt_start, schedule, settings, work
from feab.analyses._space import Space
from feab.discrete import DiscreteModel
from feab.kernel import mass as mk
from feab.kernel.solver import add_warnings
from feab.post import TransientResults

PHYSICS = "structural"
EXCITATIONS = frozenset({'base_acceleration_history'})   # base excitation features this analysis uses (the session refuses the others)
PROBES = True                            # records the probes of the analysis (feab.post.probes)
SETTINGS: dict[str, float | None] = {**COMMON, "max_substeps": 1e6}
CONSTRAINTS = True                       # FE bolts: the reduced system, block lumped mass, the preload as the start state
Results = TransientResults


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> TransientResults:
    s = settings(dm, SETTINGS)
    dt, nsteps, out = schedule(s)
    ra, rb = float(s["rayleigh_a"]), float(s["rayleigh_b"])
    t = {}
    t0 = time.perf_counter()
    space = Space(dm)
    free, indptr, indices, dK, rhs_g = space.free, space.indptr, space.indices, space.dK, space.rhs_g
    nf = len(rhs_g)
    if space.constrained:
        ML, Minv, Mih = space.lumped_mass()
        mass_times, inv_times = (lambda x: ML @ x), (lambda x: Minv @ x)          # noqa: E731
    else:
        m = space.lumped_mass()                                    # HRZ of the mesh (+ the surface and point masses)
        inv = (1.0 / m)[:, None]
        Mv = m[:, None]
        mass_times, inv_times = (lambda x: m * x if x.ndim == 1 else Mv * x), (lambda x: inv * x)   # noqa: E731
    loads = Loads(dm, free, rhs_g, mass_times, space)
    U0, gaps, fwarn = bolt_start(dm, space, loads, budget_gb, precision, threads)
    load = loads.at(0.0)
    nc = load.shape[1]
    K = mk.full_csr(nf, indptr, indices, dK)
    del dK, indices, indptr
    t["assembly"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    if space.constrained:
        _, est = mk.stable_step((Mih @ K @ Mih).tocsr(), np.ones(nf), "dynamics")
    else:
        _, est = mk.stable_step(K, m, "dynamics")
    lam = min(est["lambda_gershgorin"], 1.1 * est["lambda_estimate"])
    w = math.sqrt(lam)
    xi = 0.5 * (rb * w + ra / w)
    h_max = 0.9 * (2.0 / w) * (math.sqrt(1 + xi * xi) - xi)
    sub = max(1, math.ceil(dt / h_max))
    if sub > s["max_substeps"]:
        raise SettingsError(f"the explicit scheme needs {sub} sub-steps per output step (critical step {h_max / 0.9:.3g} s); "
                            "use the implicit transient analysis or raise max_substeps")
    h = dt / sub
    t["stability"] = time.perf_counter() - t0
    if U0 is None:
        U = np.zeros((nf, nc))
        A = inv_times(load)
    else:
        U = np.repeat(U0[:, None], nc, axis=1)
        A = inv_times(load - K @ U)                         # at rest in the preload state: A = 0 up to the round-off
    Vh = 0.5 * h * A                                        # v_{1/2}
    W = np.zeros(nc)                                        # work of the time-varying loads
    F_n = load
    rec = Recorder(dm, free, out, nsteps, dt, loads, space, gaps)

    def energy():
        V = Vh - 0.5 * h * A                                # back to the full step
        e = 0.5 * np.einsum("ij,ij->j", V, mass_times(V)) + 0.5 * np.einsum("ij,ij->j", U, K @ U)
        return e - (np.einsum("ij,ij->j", U, load) if loads.constant else W)

    rec.step(0, U, lambda: np.zeros(nc), A)
    t0 = time.perf_counter()
    for k in range(1, nsteps + 1):
        for j in range(sub):
            U1 = U + h * Vh
            if loads.constant:
                F_1 = load
            else:
                F_1 = loads.at(((k - 1) * sub + j + 1) * h)
                W += work(F_n, F_1, U1 - U)
                F_n = F_1
            f = F_1 - K @ (U1 + rb * Vh if rb else U1)      # K u1 + rb K v: one product
            U = U1
            if ra:
                f -= ra * mass_times(Vh)
            A = inv_times(f)
            Vh = Vh + h * A
        if not np.isfinite(U).all():
            raise SettingsError("the explicit solution became unstable (NaN): use the implicit transient analysis")
        rec.step(k, U, energy, A)
    t["stepping"] = time.perf_counter() - t0
    info = {"method": "explicit central differences (lumped mass)", "dof": int(dm.ndof), "free_dof": int(nf), "steps": nsteps,
            "dt_s": dt, "substeps": sub, "step_s": h, "omega_max_rad_s": w, **est, "plan": {"engine": "none (explicit)", "nnz": int(K.nnz)},
            "load_curves": len(loads.curves), "temperature_histories": len(loads.follow), "times_s": {k: round(v, 3) for k, v in t.items()}, **dm.info}
    add_warnings(info, "preload factor", fwarn)
    return rec.results(info)
