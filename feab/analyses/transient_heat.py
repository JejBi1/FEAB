"""Transient heat conduction with a constant step: implicit (theta method) or explicit (forward Euler), same results format.

Implicit, theta in [0.5, 1]: (M/dt + theta K) T_{n+1} = (M/dt - (1 - theta) K) T_n + F with the consistent capacity M -
ONE factorization for every step and every load case. theta = 1 (backward Euler, default) damps the start-up jump;
theta = 0.5 (Crank-Nicolson) is second order but oscillates after a sudden jump.

Explicit, theta = 0: C_L dT/dt = F - K T with the lumped (HRZ) capacity, T += h C_L^-1 (F - K T). No factorization and
no factor memory; stable only for h < 2 / lambda_max(C_L^-1 K), so the given dt is split into equal sub-steps below the
critical step (estimated by power iteration, never above the Gershgorin bound, safety 0.9). Cheap per step, but the
critical step falls with the square of the element size: implicit is the choice for slow processes on fine meshes.

Radiation to the ambient (f_r(T), nonlinear): implicit = the theta method on f_r too, solved per step and per load case
by our own Newton iteration (tangent M/dt + theta (K + H_r(T)), values factored again on the one symbolic analysis in every
iteration: cost = steps x cases x iterations factorizations). Explicit = f_r at the start of each sub-step; the critical
step includes the radiation tangent by the bound lambda_max <= lambda(K) + 4 T_max^3 max_i G_i / C_i (Weyl, Gershgorin),
re-planned at every output step dt and repeated from its start when a face point becomes hotter than the plan.

Time curves (`curve` of the features, the shapes of `_dynamics.curve_factor`): heat flux, heat flow and heat generation
are a(t) times their value; a prescribed temperature, a convection ambient and a radiation ambient are value * a(t).
Without a curve a value acts from t = 0 and stays constant (the former behaviour, bit for bit). Implicit: the loads are
theta-weighted, theta F(t_{n+1}) + (1 - theta) F(t_n), like the conduction terms; a prescribed temperature g(t) gives
-K_fc (theta g_{n+1} + (1 - theta) g_n) - M_fc (g_{n+1} - g_n) / dt on the free nodes (the matrix does not change, so
no new factorization); radiation takes the ambient of t_{n+1} in f_r(T_{n+1}) and that of t_n in f_r(T_n). Explicit:
everything at the start time of each sub-step (forward Euler), the lumped capacity has no M_fc. All load cases march
together as columns. Every case starts from `initial_temperature`.

Temperature-dependent k and cp (`Material.temperature_table`; the explicit scheme takes them without radiation and without curves of a
prescribed temperature): k(T) and rho cp of every element at
its mean temperature, the capacity as the secant (H(T_{n+1}) - H(T_n)) / (T_{n+1} - T_n) of the enthalpy H = int cp dT, so
every step stores exactly the enthalpy change of each element (energy balance). Each step and case is iterated with the
secant (Picard) matrix M(T)/dt + theta K(T) (+ the radiation tangent), assembled again at every iterate.
"""
from __future__ import annotations

import dataclasses as dc
import math
import time

import numpy as np

from feab.analyses._dynamics import Loads, SettingsError, curve_factor, schedule
from feab.analyses.heat import (FLOOR, Conduction, NonlinearError, TangentSolver, cavity_info, conductance_info, couple, heat_flows,
                                lumped, newton, radiation_faces, radiation_tangent, shell)
from feab.kernel import temperature as kt
from feab.discrete import ABS_ZERO, W_M2, DiscreteModel
from feab.kernel import heat as hk
from feab.kernel import mass as mk
from feab.kernel.elements import TET_DN64, TET_N64, TET_W64
from feab.kernel.solver import Factorization, SolverError, Upper, merge_info
from feab.post import ThermalResults

PHYSICS = "thermal"
SETTINGS: dict[str, float | None] = {"end_time": None, "dt": None, "theta": 1.0, "frames": 10.0, "initial_temperature": 20.0,
                                     "max_substeps": 1e6}
Results = ThermalResults
RAD_MARGIN = 1.05           # explicit with radiation: the step is planned for 1.05 x the hottest face point [K]


class _Rad:
    """Radiation on the free nodes of all load case columns."""

    def __init__(self, rf: hk.RadiationFaces, g: np.ndarray, free: np.ndarray):
        self.rf, self.g, self.fm = rf, g, free >= 0

    def heat(self, X: np.ndarray) -> tuple[np.ndarray, float]:
        """X (nf, nc) -> (radiation heat at the free nodes (nf, nc), hottest face point [K])."""
        out = np.empty_like(X)
        Tfull = self.g.copy()
        hot = 0.0
        for k in range(X.shape[1]):
            Tfull[self.fm] = X[:, k]
            f, _, _, Tk = self.rf.evaluate(Tfull)
            out[:, k] = f[self.fm]
            hot = max(hot, float(Tk.max()))
        return out, hot


def _capacity_coupling(nodes, tets, cap, free, G, sh: hk.ShellHeat | None = None) -> np.ndarray:
    """-M_fc G at the free nodes: the consistent capacity (64 points, as the assembly) between the free nodes and the
    prescribed nodes with the values G; only the elements that have both. `sh` = the thin parts."""
    fixed = free < 0
    if sh is not None:
        c = -np.einsum("kij,kj->ki", sh.M, np.where(fixed[sh.tris], G[sh.tris], 0.0))
        full = np.bincount(sh.tris.ravel(), c.ravel(), minlength=len(nodes))
        return full[~fixed] + _capacity_coupling(nodes, tets, cap, free, G)
    hasG = (G != 0.0) & fixed
    sel = np.nonzero(hasG[tets].any(axis=1) & (~fixed)[tets].any(axis=1))[0]
    nf = int((~fixed).sum())
    if not len(sel):
        return np.zeros(nf)
    te = tets[sel]
    X = nodes[te]                                                          # (m, 10, 3)
    J = np.einsum("qai,mib->mqab", TET_DN64, X)
    det = np.linalg.det(J)
    wq = TET_W64[None, :] * det * np.asarray(cap, float)[sel][:, None]       # (m, q)
    Me = (wq @ (TET_N64[:, :, None] * TET_N64[:, None, :]).reshape(len(TET_W64), 100)).reshape(len(sel), 10, 10)
    gv = np.where(fixed[te], G[te], 0.0)
    c = -np.einsum("mij,mj->mi", Me, gv)
    rows = free[te]
    keep = rows >= 0
    return np.bincount(rows[keep], c[keep], minlength=nf)


def _conduction_coupling(dm: DiscreteModel, G: np.ndarray) -> np.ndarray:
    """-K_fc G at the free nodes (conduction and the convection films): the right-hand side of `hk.assemble` for the prescribed
    temperatures G. Only the elements (and film faces) that have a prescribed node with a nonzero G and a free node
    contribute, so only those are assembled, not the whole mesh once per curve."""
    a = dm.arrays
    fixed = dm.fixed
    hasG = (G != 0.0) & fixed
    tets = dm.tets.astype(np.int64)
    sel = np.nonzero(hasG[tets].any(axis=1) & (~fixed)[tets].any(axis=1))[0]
    sh = shell(dm)
    if sh is not None:
        sh = sh.select(hasG[sh.tris].any(axis=1) & (~fixed)[sh.tris].any(axis=1))
    if not len(sel) and (sh is None or not len(sh.tris)):
        return np.zeros(int((~fixed).sum()))
    ft, fh = a.get("film_tris"), a.get("film_h")
    if ft is not None and len(ft):
        hit = hasG[ft].any(axis=1)
        ft, fh = ft[hit], np.asarray(fh, float)[hit]
    cp = couple(dm)
    if cp is not None:
        hit = hasG[cp[0]].any(axis=1)
        cp = tuple(x[hit] for x in cp)
    return hk.assemble(dm.nodes, tets[sel], dm.mat_of[sel], dm.Ctab, np.asarray(a["capacity"], float)[sel], fixed, G, ft, fh,
                       capacity=False, couple=cp, shell=sh)[5]


class _History:
    """Loads and boundary temperatures over time: F(t) of the free nodes per case (`Loads`, incl. the ambient heat of a
    convection with a curve), the prescribed temperatures g(t) = g_c + sum_i a_i(t) G_i with their coupling to the free
    nodes (kc_i = -K_fc G_i by the assembly itself, mc_i = -M_fc G_i), the radiation ambients."""

    def __init__(self, dm: DiscreteModel, free, rhs_g, g_const, explicit: bool):
        a = dm.arrays
        self.dm, self.free = dm, free
        self.loads = Loads(dm, free, rhs_g, None)
        self.g_const = g_const
        self.gcurves = list(dm.info.get("g_curves", []))
        nf = int((free >= 0).sum())
        self.G, kc, mc = [], [], []
        for i in range(len(self.gcurves)):
            Gi = np.where(a["g_curve"] == i, dm.g, 0.0)
            self.G.append(Gi)
            kc.append(_conduction_coupling(dm, Gi))
            if not explicit:
                mc.append(_capacity_coupling(dm.nodes, dm.tets.astype(np.int64), a["capacity"], free, Gi, shell(dm)))
        self.kc = np.stack(kc, axis=1) if kc else np.zeros((nf, 0))
        self.mc = np.stack(mc, axis=1) if mc else np.zeros((nf, 0))
        self.rad_curves = dm.info.get("rad_curves")
        self.film_curves = dm.info.get("film_curves")
        self.cav_curves = [(c["space_temperature"], c.get("curve")) for c in dm.info.get("cavities") or []]

    def ag(self, t: float) -> np.ndarray:
        return np.array([curve_factor(c, t) for c in self.gcurves])

    def load(self, t: float) -> np.ndarray:
        """F(t) - K_fc g(t) at the free nodes (nf, nc)."""
        L = self.loads.at(t)
        return L + (self.kc @ self.ag(t))[:, None] if self.gcurves else L

    def theta_load(self, L0, L1, t0: float, t1: float, theta: float, dt: float) -> np.ndarray:
        """theta L(t1) + (1 - theta) L(t0) - M_fc (g(t1) - g(t0)) / dt."""
        L = L1 if theta == 1.0 else theta * L1 + (1.0 - theta) * L0
        if self.mc.shape[1]:
            L = L + (self.mc @ (self.ag(t1) - self.ag(t0)) / dt)[:, None]
        return L

    def g(self, t: float) -> np.ndarray:
        if not self.gcurves:
            return self.dm.g
        out = self.g_const.copy()
        for c, Gi in zip(self.gcurves, self.G):
            out += curve_factor(c, t) * Gi
        return out

    def ambient_factors(self, curves, t: float) -> np.ndarray:
        return np.array([1.0 if c is None else curve_factor(c, t) for c in curves])

    def set_rad(self, rad: _Rad | None, t: float) -> None:
        """Radiation of time t: the ambient temperatures and the prescribed temperatures of the face points."""
        if rad is None:
            return
        if self.gcurves:
            rad.g = self.g(t)
        if self.rad_curves:
            a = self.dm.arrays
            Ta = a["rad_T"] * self.ambient_factors(self.rad_curves, t)[a["rad_label"]] + ABS_ZERO
            if not Ta.min() > 0.0:
                raise SettingsError(f"radiation: the ambient temperature at t = {t:g} s is below absolute zero")
            rad.rf.Ta4 = Ta ** 4
            rad.rf.T_ambient_max = float(Ta.max())
        if any(c is not None for _, c in self.cav_curves):              # cavity space temperature value * a(t)
            for cav, (Ts, c) in zip(rad.rf.cav, self.cav_curves):
                if c is not None:
                    try:
                        cav.set_space(Ts * curve_factor(c, t))
                    except ValueError:
                        raise SettingsError(f"cavity radiation: the space temperature at t = {t:g} s is below absolute "
                                            "zero") from None

    def end_model(self, t: float) -> DiscreteModel:
        """The discrete model with the loads and temperatures of time t (for the heat flows of the last frame)."""
        dm, a = self.dm, dict(self.dm.arrays)
        info = dict(dm.info)
        F = dm.F
        if "curve_F" in a:
            m = a["curve_F"].shape[1]
            fac = self.loads.factors(t)[:m]
            P = np.zeros((m, dm.F.shape[1]))
            P[np.arange(m), a["curve_case"]] = fac
            F = a["F_step"] + a["curve_F"] @ P
            totals = {k: dict(v) for k, v in info.get("load_totals", {}).items()}
            for j, lab in enumerate(info.get("curve_labels", [])):
                if lab:
                    name = dm.case_names[int(a["curve_case"][j])]
                    tot = totals.setdefault(name, {})
                    tot[lab] = tot.get(lab, 0.0) + (fac[j] - 1.0) * float(a["curve_F"][:, j].sum())
            info["load_totals"] = totals
        if self.film_curves:
            a["film_T"] = a["film_T"] * self.ambient_factors(self.film_curves, t)[a["film_label"]]
        if self.rad_curves:
            a["rad_T"] = a["rad_T"] * self.ambient_factors(self.rad_curves, t)[a["rad_label"]]
        return dc.replace(dm, F=F, g=self.g(t), arrays=a, info=info)


def _varies(dm: DiscreteModel) -> bool:
    i = dm.info
    return bool("curve_F" in dm.arrays or i.get("g_curves") or i.get("rad_curves") or i.get("film_curves")
                or any(c.get("curve") is not None for c in i.get("cavities") or []))


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> ThermalResults:
    s = {**SETTINGS, **dm.info.get("settings", {})}
    missing = [k for k, v in s.items() if v is None]
    if missing:
        raise SettingsError(f"transient heat needs the setting(s) {', '.join(missing)}")
    dt, nsteps, out = schedule(s)
    theta = float(s["theta"])
    explicit = theta == 0.0
    if not explicit and not 0.5 <= theta <= 1.0:
        raise SettingsError("theta must be 0 (explicit) or between 0.5 (Crank-Nicolson) and 1 (backward Euler)")
    t = {}
    t0 = time.perf_counter()
    a = dm.arrays
    g_const = np.where(a["g_curve"] < 0, dm.g, 0.0) if "g_curve" in a else dm.g
    free, indptr, indices, dK, dM, rhs_g = hk.assemble(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, a["capacity"], dm.fixed, g_const,
                                                       a.get("film_tris"), a.get("film_h"), capacity=not explicit,
                                                       couple=couple(dm), shell=shell(dm))
    nf, nc = len(rhs_g), dm.F.shape[1]
    hist = _History(dm, free, rhs_g, g_const, explicit) if _varies(dm) else None
    load = dm.F[free >= 0] + rhs_g[:, None] if hist is None else hist.load(0.0)     # constant in time without curves
    T0 = float(s["initial_temperature"])
    X = np.full((nf, nc), T0)
    frames = [X.copy()]
    rf = radiation_faces(dm)
    rad = _Rad(rf, dm.g, free) if rf is not None else None
    cond = Conduction(dm) if "temperature_tables" in dm.info else None
    if cond is not None and ((explicit and rad is not None) or (hist is not None and hist.gcurves)):
        raise SettingsError("temperature-dependent k / cp need prescribed temperatures without a time curve, and with radiation "
                            "the implicit scheme (theta >= 0.5)")
    info: dict = {"method": "explicit (forward Euler, lumped capacity)" if explicit else f"implicit (theta {theta})"}
    if hist is not None:
        info["time_curves"] = {"loads": len(hist.loads.curves), "prescribed_temperatures": len(hist.gcurves),
                               "radiation_ambients": sum(c is not None for c in hist.rad_curves or []),
                               "convection_ambients": sum(c is not None for c in hist.film_curves or [])}
    if explicit:
        Cf = lumped(dm, a["capacity"])[free >= 0]      # one DOF per node: free numbering = node order
        K = mk.full_csr(nf, indptr, indices, dK)
        t["assembly"] = time.perf_counter() - t0
        t0 = time.perf_counter()
        if cond is None:
            h_max, est = mk.stable_step(K, Cf, "heat")
        else:                     # k(T), cp(T): the limit of the largest k and the smallest cp of every material (any T)
            dKx, capx = cond.bounds()
            h_max, est = mk.stable_step(mk.full_csr(nf, indptr, indices, dKx), lumped(dm, capx)[free >= 0], "heat")
            est["temperature_dependent"] = "critical step of the largest k and the smallest cp of the tables"
        t["stability"] = time.perf_counter() - t0
        t0 = time.perf_counter()
        if rad is None:
            sub = max(1, math.ceil(dt / h_max))
            if sub > s["max_substeps"]:
                raise SettingsError(f"the explicit scheme needs {sub} sub-steps per step (critical step {est['critical_step_s']:.3g} s); "
                                    "use the implicit scheme (theta 1) or raise max_substeps")
            h = dt / sub
            info.update(substeps=sub, step_s=h, **est)
            inv = (h / Cf)[:, None]
            Tn = np.repeat(dm.g[:, None], nc, axis=1)
            fm = free >= 0
            for step in range(1, nsteps + 1):
                if cond is not None:      # k(T), cp(T) at the start of every step, kept over its sub-steps
                    Tn[fm] = X
                    mats = [cond.explicit(Tn[:, k]) for k in range(nc)]
                    Cf = np.stack([m_[1] for m_ in mats], axis=1)
                    inv = h / Cf
                for j in range(sub):
                    L = load if hist is None else hist.load(((step - 1) * sub + j) * h)
                    if cond is None:
                        Xn = X + inv * (L - K @ X)
                    else:
                        Xn = X + inv * np.stack([L[:, k] - rhs_g + m_[2] - m_[0] @ X[:, k] for k, m_ in enumerate(mats)], axis=1)
                    rate = (Xn - X) / h
                    X = Xn
                if not np.isfinite(X).all():
                    raise SettingsError("the explicit solution became unstable (NaN): use the implicit scheme")
                if step in out:
                    frames.append(X.copy())
        else:
            X, rate, rinfo = _explicit_radiation(X, load, K, Cf, rad, est, dt, nsteps, out, frames, s["max_substeps"], hist)
            info.update(rinfo)
        t["stepping"] = time.perf_counter() - t0
        Mrate_f = (Cf if Cf.ndim == 2 else Cf[:, None]) * rate
        plan = {"engine": "none (explicit)", "n": nf, "nnz": int(K.nnz)}
        if cond is not None:
            info["temperature_dependent"] = "k(T), cp(T) at the element mean temperature of the start of every step"
    else:
        t["assembly"] = time.perf_counter() - t0
        K = Upper(nf, indptr, indices, dK)
        M = Upper(nf, indptr, indices, dM)
        t0 = time.perf_counter()
        if rad is None and cond is None:
            fac = Factorization(nf, indptr, indices, dM / dt + theta * dK, budget_gb=budget_gb, precision=precision, threads=threads,
                                nrhs=nc)
            t.update(fac.times)
            worst_be, refinements = 0.0, 0
            t0 = time.perf_counter()
            L0 = load
            R = None if theta == 1.0 else Upper(nf, indptr, indices, dM / dt - (1.0 - theta) * dK)   # M/dt - (1 - theta) K
            for step in range(1, nsteps + 1):
                if hist is None:
                    Lt = load
                else:
                    L1 = hist.load(step * dt)
                    Lt = hist.theta_load(L0, L1, (step - 1) * dt, step * dt, theta, dt)
                    L0 = L1
                rhs = (M @ X) / dt + Lt if R is None else R @ X + Lt
                Xn, sinfo = fac.solve(rhs)
                worst_be = max(worst_be, sinfo.get("backward_error", 0.0))
                refinements += sinfo.get("refinements", 0)
                rate = (Xn - X) / dt
                X = Xn
                if step in out:
                    frames.append(X.copy())
            plan = fac.plan.as_dict()
            if fac.warnings:
                info["warnings"] = list(fac.warnings)
            fac.release()
            info["solve"] = {"max_backward_error": worst_be, "refinements": refinements}
            Mrate_f = M @ rate
        else:
            try:
                X, rate, plan, rinfo, Mrate_f = _implicit_radiation(X, load, K, M, dK, dM, rad, free, indptr, indices, dt, theta,
                                                                    nsteps, out, frames, dm.case_names, budget_gb, precision,
                                                                    threads, hist, cond, g_const, rhs_g)
            except SolverError as e:
                raise NonlinearError(f"{'radiation' if cond is None else 'k(T), cp(T)'}: {e}") from None
            if rinfo.get("warnings"):
                info["warnings"] = rinfo.pop("warnings")
            info["nonlinear"] = rinfo
        t["stepping"] = time.perf_counter() - t0
    nn = len(dm.nodes)
    T = np.empty((nn, len(out), nc))
    for j, Xf in enumerate(frames):
        gj = dm.g if hist is None else hist.g(out[j] * dt)
        Tj = np.repeat(gj[:, None], nc, axis=1)
        Tj[free >= 0] = Xf
        T[:, j] = Tj
    q, Qc = hk.recover(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, T[:, -1], shell(dm)) if cond is None else cond.recover(T[:, -1])
    Mrate = np.zeros((nn, nc))
    Mrate[free >= 0] = Mrate_f                              # capacity heat rate of the last step (free nodes)
    dm_end = dm if hist is None else hist.end_model(nsteps * dt)
    rf_end = None
    if rf is not None and getattr(rf, "coupled", False):              # the cavities of the same model (no new view factors)
        if hist is not None:
            hist.set_rad(rad, nsteps * dt)
        rf_end = rf
    heat, balance = heat_flows(dm_end, T[:, -1], free, Qc, capacity_rate=Mrate, rf=rf_end)
    if cavity_info(rf):
        info["cavity_radiation"] = cavity_info(rf)
    if "tc_conn" in a:
        info["contact_conductance_W"] = conductance_info(dm, T[:, -1])
    merge_info(info, {"dof": int(dm.ndof), "free_dof": int(nf), "plan": plan, "steps": nsteps, "dt_s": dt, "theta": theta,
                      "times_s": {k: round(v, 3) for k, v in t.items()}, **dm.info})
    return ThermalResults(dm.case_names, out * dt, T, q / W_M2, heat, balance, info)


def _explicit_radiation(X, load, K, Cf, rad: _Rad, est: dict, dt, nsteps, out, frames, max_sub, hist: _History | None = None):
    """Forward Euler with radiation; the sub-step is planned per output step for the hottest face point (with RAD_MARGIN)."""
    lam_K = min(est["lambda_gershgorin"], 1.1 * est["lambda_estimate"])        # the rule of mass.stable_step
    ratio = float((rad.rf.row_bound[rad.fm] / Cf).max(initial=0.0))           # 4 T^3 ratio bounds lambda(C^-1 H_r)
    subs, replans = [], 0
    rate = np.zeros_like(X)
    for step in range(1, nsteps + 1):
        ts = (step - 1) * dt
        if hist is not None:
            hist.set_rad(rad, ts)
        _, hot = rad.heat(X)
        T_plan = RAD_MARGIN * max(hot, rad.rf.T_ambient_max)
        while True:
            lam = lam_K + 4.0 * T_plan ** 3 * ratio
            sub = max(1, math.ceil(dt / (0.9 * 2.0 / lam)))
            if sub > max_sub:
                raise SettingsError(f"the explicit scheme needs {sub} sub-steps per step (critical step {2.0 / lam:.3g} s with the "
                                    "radiation); use the implicit scheme (theta 1) or raise max_substeps")
            h = dt / sub
            inv = (h / Cf)[:, None]
            Xs, too_hot = X, False
            for j in range(sub):
                L = load
                if hist is not None:
                    hist.set_rad(rad, ts + j * h)
                    L = hist.load(ts + j * h)
                fr, hot = rad.heat(Xs)
                if hot > T_plan:
                    too_hot = True
                    break
                Xn = Xs + inv * (L - K @ Xs + fr)
                rate = (Xn - Xs) / h
                Xs = Xn
            if not too_hot:
                break
            replans += 1
            T_plan = RAD_MARGIN * hot                     # a face point is hotter than the plan: repeat the step
        X = Xs
        subs.append(sub)
        if not np.isfinite(X).all():
            raise SettingsError("the explicit solution became unstable (NaN): use the implicit scheme")
        if step in out:
            frames.append(X.copy())
    info = {"substeps": max(subs), "substeps_min": min(subs), "step_s": dt / max(subs), "replans": replans,
            "lambda_estimate": est["lambda_estimate"], "lambda_gershgorin": est["lambda_gershgorin"],
            "critical_step_s": est["critical_step_s"], "radiation_bound_per_K3": 4.0 * ratio}
    return X, rate, info


def _implicit_radiation(X, load, K, M, dK, dM, rad: _Rad | None, free, indptr, indices, dt, theta, nsteps, out, frames, names,
                        budget_gb, precision, threads, hist: _History | None = None, cond: Conduction | None = None,
                        g: np.ndarray | None = None, rhs_g: np.ndarray | None = None):
    """Theta method with radiation: our own Newton per step and per case on the tangent M/dt + theta (K + H_r). With `cond`
    (k(T), cp(T)): M(T), K(T) and -K_fc(T) g of the iterate (secant, Picard), assembled at every residual; `g` = the
    prescribed temperatures, `rhs_g` = the -K_fc g of the constant materials that `load` holds.
    -> (X, rate, plan, info, capacity heat rate M (X_n+1 - X_n) / dt of the last step)."""
    nf, nc = X.shape
    solve = TangentSolver(nf, indptr, indices, budget_gb=budget_gb, precision=precision, threads=threads)
    base = dM / dt + theta * dK
    rf, fm = (rad.rf, rad.fm) if rad is not None else (None, free >= 0)
    Tfull = (rad.g if rad is not None else g).copy()
    iters = 0
    max_it = 0

    def heat(Y):
        return rad.heat(Y)[0] if rad is not None else np.zeros_like(Y)

    if hist is not None:
        hist.set_rad(rad, 0.0)
    f_old = heat(X)
    rate = np.zeros_like(X)
    Mrate = np.zeros_like(X)
    L0, Lt = load, load
    last: dict = {}
    for step in range(1, nsteps + 1):
        if hist is not None:
            L1 = hist.load(step * dt)
            Lt = hist.theta_load(L0, L1, (step - 1) * dt, step * dt, theta, dt)
            L0 = L1
            hist.set_rad(rad, step * dt)                  # ambient and prescribed temperatures of t_{n+1}
            if rad is not None:
                Tfull = rad.g.copy()
        Xn = np.empty_like(X)
        for k in range(nc):
            x0 = X[:, k]
            if cond is None:
                KX0 = K @ x0
                b = Lt[:, k] - (1.0 - theta) * (KX0 - f_old[:, k])
                sc0 = float(np.abs(Lt[:, k]).sum() + (1.0 - theta) * (np.abs(KX0).sum() + np.abs(f_old[:, k]).sum()))
            else:
                Tfull[fm] = x0
                Te0 = kt.element_mean(cond.dm.tets, Tfull)
                KX0, rg0 = 0.0, 0.0
                if theta < 1.0:
                    dK0, rg0 = cond.matrix(Tfull, Tfull)
                    KX0 = Upper(nf, indptr, indices, dK0) @ x0
                b = Lt[:, k] - rhs_g + (1.0 - theta) * (rg0 - KX0 + f_old[:, k])
                sc0 = float(np.abs(b).sum())

            def residual(x1):
                Tfull[fm] = x1
                Kk, Mk, bk = K, M, b
                if cond is not None:
                    dK1, dM1, rg1 = cond.matrix(Tfull, Tfull, cond.capacity(Te0, Tfull))
                    last.update(X=x1.copy(), dK=dK1, dM=dM1)
                    Kk, Mk, bk = Upper(nf, indptr, indices, dK1), Upper(nf, indptr, indices, dM1), b + theta * rg1
                f, qf, _, Tk = rf.evaluate(Tfull) if rf is not None else (None, 0.0, None, np.ones(1))
                cap = Mk @ (x0 - x1) / dt
                KX1 = Kk @ x1
                fr = f[fm] if rf is not None else 0.0
                r = cap + bk - theta * (KX1 - fr)
                scale = sc0 + float(np.abs(cap).sum() + theta * (np.abs(KX1).sum() + np.abs(fr).sum() + np.abs(qf).sum())) + 1e-300
                if cond is not None:                      # + a round-off floor of the products (the matrix changes)
                    scale += float(np.abs(bk - b).sum()) + FLOOR * float(np.abs(dK1).sum() + np.abs(dM1).sum() / dt) * float(np.abs(x1).max())
                return r, scale, bool(Tk.min() > 0.0)

            def tangent(x1):
                tb = base
                if cond is not None:
                    if not np.array_equal(last.get("X"), x1):
                        residual(x1)
                    tb = last["dM"] / dt + theta * last["dK"]
                return tb if rf is None else radiation_tangent(rf, Tfull, fm, x1, tb, free, indptr, indices, theta)

            try:
                Xn[:, k], it, _ = newton(x0, residual, tangent, solve, picard=cond is not None)
            except NonlinearError as e:
                solve.release()
                raise NonlinearError(f"load case {names[k]!r}, step {step}: {e}") from None
            iters += it
            max_it = max(max_it, it)
            if step == nsteps and cond is not None:
                Mrate[:, k] = Upper(nf, indptr, indices, last["dM"]) @ (Xn[:, k] - x0) / dt
        rate = (Xn - X) / dt
        X = Xn
        f_old = heat(X)
        if step in out:
            frames.append(X.copy())
    if cond is None:
        Mrate = M @ rate
    plan = solve.plan()
    method = "Newton per step with the tangent radiation film (own iteration, rslab solves)" if cond is None else \
        ("Picard per step: secant k(T), enthalpy-secant cp(T) at the element mean temperatures"
         + ("" if rf is None else " + Newton tangent of the radiation"))
    info = {"method": method, "iterations": iters, "max_iterations_per_step": max_it, **solve.info()}
    if cond is not None:
        info["assemblies"] = cond.assemblies
    solve.release()
    return X, rate, plan, info, Mrate
