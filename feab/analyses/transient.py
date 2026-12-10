"""Implicit transient structural dynamics: HHT-alpha (Newmark when alpha = 0), ONE factorization for all steps and cases.

M a_{n+1} + (1 + alpha)(C v_{n+1} + K u_{n+1}) - alpha (C v_n + K u_n) = (1 + alpha) F_{n+1} - alpha F_n with the
consistent mass, beta = (1 - alpha)^2 / 4, gamma = (1 - 2 alpha) / 2, alpha in [-1/3, 0]. alpha = 0 is the average
acceleration rule: unconditionally stable, no numerical damping, and for a linear undamped system with a constant load
it keeps the total energy exactly (checked by the tests); alpha < 0 damps the highest (mesh) frequencies. Any step is
stable - the step is chosen for accuracy (about T / 20 of the highest mode of interest, and short against the fastest
change of a load curve).

The initial acceleration a_0 = M^-1 (F(0) - K u_0) comes from Jacobi-preconditioned CG on the consistent mass (well
conditioned: tens of iterations, relative residual 1e-12); only when CG does not converge from a factorization of M.
Loads over time (curves, base acceleration history): see `_dynamics`; without them the loads are a step at t = 0 from rest.

FE bolts: the reduced unknowns of u = T w + c (`_space.Space`), K = T^T K T, the consistent mass T^T M T + the bolt
beam masses (shank, head, nut, washers). Preloaded bolts: the start state is the static preload state u_0 = K^-1 k g B
with the gaps g of N = F_V (one more factorization, of K, with the unit states as in `static`), at rest (v_0 = 0); the
preload load k g B stays on every case, so a model with no other load stays at u_0. The bolt forces of every step are
totals (preload included).
"""
from __future__ import annotations

import time

import numpy as np

from feab.analyses._dynamics import COMMON, Loads, Recorder, SettingsError, bolt_start, schedule, settings, work
from feab.analyses._space import Space
from feab.discrete import DiscreteModel
from feab.kernel.solver import Factorization, Upper, add_warnings
from feab.post import TransientResults

PHYSICS = "structural"
EXCITATIONS = frozenset({'base_acceleration_history'})   # base excitation features this analysis uses (the session refuses the others)
PROBES = True                            # records the probes of the analysis (feab.post.probes)
SETTINGS: dict[str, float | None] = {**COMMON, "alpha": 0.0}
CONSTRAINTS = True                       # FE bolts: the reduced system (`_space`), the preload as the start state
Results = TransientResults


def initial_acceleration(M: Upper, R: np.ndarray, rtol: float = 1e-12) -> np.ndarray | None:
    """M^-1 R (R (n, nc)) by CG with the diagonal of M as preconditioner, column by column (a zero column gives 0);
    None when a column does not reach |r| <= rtol |b| (2-norm) in 1000 iterations or M has a diagonal entry <= 0."""
    import scipy.sparse.linalg as sla
    n = R.shape[0]
    A = np.zeros_like(R, dtype=float)
    if not R.any():
        return A
    d = np.asarray(M.d, float)
    if not (d > 0).all():
        return None
    op = sla.LinearOperator((n, n), matvec=lambda v: M @ v, dtype=float)
    jacobi = sla.LinearOperator((n, n), matvec=lambda v: v / d, dtype=float)
    for j in range(R.shape[1]):
        if R[:, j].any():
            x, info = sla.cg(op, R[:, j], rtol=rtol, atol=0.0, M=jacobi, maxiter=1000)
            if info != 0:
                return None
            A[:, j] = x
    return A


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> TransientResults:
    s = settings(dm, SETTINGS)
    dt, nsteps, out = schedule(s)
    al = float(s["alpha"])
    if not -1 / 3 - 1e-12 <= al <= 0:
        raise SettingsError("alpha (HHT) must be between -1/3 and 0")
    beta, gamma = (1 - al) ** 2 / 4, (1 - 2 * al) / 2
    ra, rb = float(s["rayleigh_a"]), float(s["rayleigh_b"])
    t = {}
    t0 = time.perf_counter()
    space = Space(dm)
    free, indptr, indices, dK, rhs_g = space.free, space.indptr, space.indices, space.dK, space.rhs_g
    dM = space.consistent_mass()
    nf = len(rhs_g)
    K, M = Upper(nf, indptr, indices, dK), Upper(nf, indptr, indices, dM)
    loads = Loads(dm, free, rhs_g, lambda x: M @ x, space)
    U0, gaps, fwarn = bolt_start(dm, space, loads, budget_gb, precision, threads)
    load = loads.at(0.0)
    t["assembly"] = time.perf_counter() - t0
    nc = load.shape[1]
    U = np.zeros((nf, nc)) if U0 is None else np.repeat(U0[:, None], nc, axis=1)
    R0 = load if U0 is None else load - K @ U               # F(0) - K u0
    t0 = time.perf_counter()
    A, fm = initial_acceleration(M, R0), None                # a0 = M^-1 (F(0) - K u0) (at rest)
    if A is None:                                            # CG did not converge: the factor of M
        fm = Factorization(nf, indptr, indices, dM, budget_gb=budget_gb, precision=precision, threads=threads, nrhs=nc)
        A, _ = fm.solve(R0)
        fm.release()
    t["initial_acceleration"] = time.perf_counter() - t0
    c0 = 1.0 / (beta * dt * dt)
    c1 = (1 + al) * gamma / (beta * dt)
    fac = Factorization(nf, indptr, indices, (c0 + c1 * ra) * dM + (c1 * rb + 1 + al) * dK, budget_gb=budget_gb, precision=precision,
                        threads=threads, nrhs=nc)
    t.update({f"factor_{k}": v for k, v in fac.times.items()})
    V = np.zeros((nf, nc))
    W = np.zeros(nc)                                        # work of the time-varying loads
    rec = Recorder(dm, free, out, nsteps, dt, loads, space, gaps)

    def energy():
        e = 0.5 * np.einsum("ij,ij->j", V, M @ V) + 0.5 * np.einsum("ij,ij->j", U, K @ U)
        return e - (np.einsum("ij,ij->j", U, load) if loads.constant else W)

    rec.step(0, U, energy, A)
    worst = 0.0
    F_n = load
    t0 = time.perf_counter()
    for k in range(1, nsteps + 1):
        F_1 = loads.at(k * dt)
        Fh = F_1 if loads.constant or al == 0.0 else (1 + al) * F_1 - al * F_n
        Uh = U + dt * V + dt * dt * (0.5 - beta) * A
        Vh = V + dt * (1 - gamma) * A
        # rhs = Fh + c0 M Uh - (1 + al) C x + al (C V + K U) with x = Vh - g Uh and C = ra M + rb K: one product with M
        # and one with K of the summed vectors
        x = Vh - gamma / (beta * dt) * Uh
        yM, yK = c0 * Uh, None
        if ra:
            yM -= (1 + al) * ra * x
        if rb:
            yK = -(1 + al) * rb * x
        if al != 0.0:
            if ra:
                yM += al * ra * V
            yK = al * (rb * V + U) if yK is None else yK + al * (rb * V + U)
        rhs = Fh + M @ yM
        if yK is not None:
            rhs += K @ yK
        Un, info = fac.solve(rhs)
        worst = max(worst, info.get("backward_error", 0.0))
        A = (Un - Uh) * c0
        V = Vh + gamma * dt * A
        if not loads.constant:
            W += work(F_n, F_1, Un - U)
            F_n = F_1
        U = Un
        rec.step(k, U, energy, A)
    t["stepping"] = time.perf_counter() - t0
    plan = fac.plan.as_dict()
    fac.release()
    info = {"method": f"implicit HHT-alpha (alpha {al}, beta {beta:.4g}, gamma {gamma:.4g})", "dof": int(dm.ndof), "free_dof": int(nf),
            "steps": nsteps, "dt_s": dt, "plan": plan, "max_backward_error": worst, "times_s": {k: round(v, 3) for k, v in t.items()},
            "load_curves": len(loads.curves), "temperature_histories": len(loads.follow), **dm.info}
    add_warnings(info, "mass factor", fm)
    add_warnings(info, "time-step factor", fac)
    add_warnings(info, "preload factor", fwarn)
    return rec.results(info)
