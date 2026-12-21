"""Steady heat conduction: one assembly (conduction + convection films), one factorization, all load cases in one solve.

Radiation to the ambient makes the problem nonlinear (T^4): then each load case is solved by our own Newton iteration
around the rslab solver. The tangent K + H + H_r(T) (H_r = int 4 eps sigma T^3 N N dA) has the pattern of K, so the
symbolic analysis is made once and only the values are factored again in every iteration.

Heat balance (the thermal equilibrium check): the conduction heat K T of the recovery plus the film heat must equal the
applied heat (plus the radiation heat) at every free node; the residual relative to the sum of all heat flows must stay
below `BALANCE_TOL`.

Temperature-dependent conductivity (`Material.temperature_table` with k): k(T) at the element mean temperature
(`feab.kernel.temperature`) makes conduction nonlinear. Each load case is solved by the same iteration with the secant
(Picard) matrix K(T) + H in place of the tangent: residual r = F - K(T) T (+ radiation), correction K(T)^-1 r, i.e.
T_new = K(T)^-1 F; the matrix is assembled again at every iterate (same pattern: one symbolic analysis, values refactored).
With radiation the radiation part of the matrix stays the Newton tangent H_r. Linear convergence; the same tolerances.
"""
from __future__ import annotations

import time

import numpy as np

from feab.discrete import ABS_ZERO, J_KGK, SIGMA_SB, W, W_M2, DiscreteModel
from feab.kernel import cavity
from feab.kernel import heat as hk
from feab.kernel import integrate
from feab.kernel import temperature as kt
from feab.kernel.solver import Factorization, SolverError, Upper
from feab.post import ThermalResults

PHYSICS = "thermal"
SETTINGS: dict[str, float | None] = {}
Results = ThermalResults
BALANCE_TOL = 1e-6
NEWTON_TOL = 1e-10          # |residual|_1 / sum of the heat flow terms
NEWTON_DT_TOL = 1e-6        # K, largest temperature correction of the last iteration
NEWTON_MAX = 50
STALLED = 4                 # iterates in a row within NEWTON_TOL whose correction does not fall: round-off
FLOOR = 1e-5               # k(T): residual scale + FLOOR sum|K| max|T| (the round-off of K T; relative 1e-15 with NEWTON_TOL)


class HeatBalanceError(RuntimeError):
    pass


class NonlinearError(RuntimeError):
    pass


def radiation_faces(dm: DiscreteModel):
    """Radiation of the model: None, the radiation to the ambient (`RadiationFaces`, unchanged without cavities) or a
    `cavity.RadiationSet` (ambient + cavities). The view factors of the cavities are computed once per model (cached)."""
    a = dm.arrays
    cavs = dm.info.get("cavities") or []
    amb = hk.RadiationFaces(dm.nodes, a["rad_tris"], a["rad_eps"], a["rad_T"], SIGMA_SB, ABS_ZERO) if "rad_tris" in a else None
    if not cavs:
        return amb
    built = getattr(dm, "_cavities", None)
    if built is None:
        built = []
        for i, c in enumerate(cavs):
            try:
                built.append(cavity.Cavity(dm.nodes, a[f"cav{i}_tris"], a[f"cav{i}_eps"], a[f"cav{i}_group"], closed=c["closed"],
                                           T_space=c["space_temperature"], patch_size=c["patch_size"], max_patches=c["max_patches"],
                                           rays=c["rays"], obstruction=c["obstruction"], sigma=SIGMA_SB, abs_zero=ABS_ZERO,
                                           keep_factors=False))
            except cavity.ViewFactorError as e:
                raise NonlinearError(f"{c['label']}: {e}") from None
        dm._cavities = built
    for b, c in zip(built, cavs):
        b.set_space(c["space_temperature"])            # a transient run with a curve may have changed it
    names =list(dm.info.get("rad_labels", [])) if amb is not None else []
    labels = []
    for i, c in enumerate(cavs):
        labels.append(a[f"cav{i}_group"] + len(names))
        names += c["selections"]
    return cavity.RadiationSet(amb, a.get("rad_label"), built, labels, names, len(dm.nodes))


def cavity_info(rf) -> list[dict] | None:
    """Statistics of the cavities (patches, closure and reciprocity errors before the correction, times) or None."""
    return rf.stats() if isinstance(rf, cavity.RadiationSet) else None


def newton(X0: np.ndarray, residual, tangent, solve, tol: float = NEWTON_TOL, dt_tol: float = NEWTON_DT_TOL,
           max_iter: int = NEWTON_MAX, picard: bool = False):
    """Own Newton iteration with a backtracking line search (the linear systems are solved by `solve`, i.e. rslab).

    residual(X) -> (r, scale, ok): r = heat out of balance at the free nodes, scale = sum of the absolute heat terms,
    ok = False when a point is at or below absolute zero. tangent(X) -> matrix data; solve(data, r) -> correction.
    Converged when |r|_1 / scale <= tol and the last correction <= dt_tol (K). Newton (not `picard`, whose steps may raise
    |r|): a step must also lower |r|_1 itself - from a cold start (3 K) the tangent is soft and the first correction is far
    too long, which the relative residual alone does not show - and STALLED iterates in a row within tol end the iteration:
    the correction of a part that is held by a radiation of a few K only is round-off. -> (X, iterations, relative residual)."""
    X = X0.copy()
    r, sc, ok = residual(X)
    if not ok:
        raise NonlinearError("the start temperature is at or below absolute zero")
    size = float(np.abs(r).sum())
    res = size / sc
    last = np.inf
    within = 0
    for it in range(max_iter + 1):
        within = within + 1 if res <= tol and it else 0
        if res <= tol and last <= dt_tol or (within >= STALLED and not picard):
            return X, it, res
        if it == max_iter:
            break
        dX = solve(tangent(X), r)
        step = 1.0
        for _ in range(40):
            Xn = X + step * dX
            rn, scn, okn = residual(Xn)
            sizen = float(np.abs(rn).sum())
            resn = sizen / scn
            if okn and (resn < res and (picard or sizen < size) or resn <= tol):
                break
            if okn and step * float(np.abs(dX).max(initial=0.0)) <= dt_tol:
                break                                  # round-off floor: the correction no longer changes the temperature
            step *= 0.5
        else:
            raise NonlinearError(f"the Newton line search failed (relative residual {res:.2e})")
        last = step * float(np.abs(dX).max(initial=0.0))
        X, r, res, size = Xn, rn, resn, sizen
    raise NonlinearError(f"the Newton iteration did not converge in {max_iter} iterations (relative residual {res:.2e})")


def radiation_tangent(rf, Tfull: np.ndarray, fm: np.ndarray, x: np.ndarray, base: np.ndarray, free, indptr, indices,
                      weight: float | None = None):
    """Matrix data of the Newton tangent `base` + weight H_r(x) of the radiation films at the free temperatures x (`Tfull`
    holds the prescribed ones, `fm` marks the free nodes; weight None = 1): steady (base = K) and the theta method
    (base = M/dt + theta K, weight = theta). A cavity pair also returns the coupling blocks: (data, coupling)."""
    Tfull[fm] = x
    _, _, H, _ = rf.evaluate(Tfull, tangent=True)
    data = base.copy()
    if weight is not None:
        H = weight * H
    rf.add_tangent(H, free, indptr, indices, data)
    return (data, rf.coupling(H, free)) if getattr(rf, "coupled", False) else data


def couple(dm: DiscreteModel):
    """The contact conductance points of the model for `hk.assemble` (None without)."""
    a = dm.arrays
    return (a["tc_conn"], a["tc_v"], a["tc_w"]) if "tc_conn" in a else None


def conductance_heat(dm: DiscreteModel, T: np.ndarray):
    """Contact conductance for nodal temperatures T (n, nc): (C T (n, nc), heat from the master into the slave faces per
    label [mW] (nc lists))."""
    nn, nc = T.shape
    CT = np.zeros((nn, nc))
    per = [dict() for _ in range(nc)]
    if "tc_conn" not in dm.arrays:
        return CT, per
    conn, v, w, lab = (dm.arrays[k] for k in ("tc_conn", "tc_v", "tc_w", "tc_label"))
    for k in range(nc):
        q = w * np.einsum("pi,pi->p", v, T[conn, k])                       # h dA (T_s - T_m) per point
        CT[:, k] = np.bincount(conn.ravel(), (q[:, None] * v).ravel(), minlength=nn)
        for i, name in enumerate(dm.info.get("conductance_labels", [])):
            per[k][name] = -float(q[lab == i].sum())
    return CT, per


def conductance_info(dm: DiscreteModel, T: np.ndarray) -> dict:
    """{case: {conductance label: heat from the master into the slave faces [W]}} (T (n, nc) of the cases)."""
    per = conductance_heat(dm, T)[1]
    return {name: {k: v / W for k, v in per[i].items()} for i, name in enumerate(dm.case_names)}


def shell(dm: DiscreteModel) -> hk.ShellHeat | None:
    """The thin parts (shells) of the model (None without), made once per model."""
    a = dm.arrays
    if "hshell_tris" not in a:
        return None
    if getattr(dm, "_shell_heat", None) is None:
        dm._shell_heat = hk.ShellHeat(dm.nodes, a["hshell_tris"], a["hshell_kt"], a["hshell_cap"], a["hshell_t"])
    return dm._shell_heat


def lumped(dm: DiscreteModel, cap: np.ndarray) -> np.ndarray:
    """(n,) lumped capacity of the solids (`cap` per tet10) and of the thin parts."""
    from feab.kernel import mass as mk
    C, sh = mk.lumped(dm.nodes, dm.tets, cap), shell(dm)
    return C if sh is None else C + sh.lumped()


def film_heat(dm: DiscreteModel, T: np.ndarray):
    """Film contributions for nodal temperatures T (n, nc): (H T (n, nc), heat into the body per film label [mW] (nc lists))."""
    a = dm.arrays
    nn, nc = T.shape
    HT = np.zeros((nn, nc))
    per = [dict() for _ in range(nc)]
    if "film_tris" not in a:
        return HT, per
    tris, h, Ta, lab = a["film_tris"], a["film_h"], a["film_T"], a["film_label"]
    Hf = hk.face_mass(dm.nodes, tris) * h[:, None, None]                 # (k, 6, 6)
    for k in range(nc):
        Te = T[tris, k]                                                    # (k, 6)
        he = np.einsum("fij,fj->fi", Hf, Te)                               # H T per face node
        HT[:, k] = np.bincount(tris.ravel(), he.ravel(), minlength=nn)
        # heat into the body per face: int h (Ta - T) dA = sum_i (h Ta int N_i - (H T)_i)
        rhs = np.einsum("fij->fi", Hf) * Ta[:, None]                       # h Ta int N_i (since sum_j int N_i N_j = int N_i)
        qf = (rhs - he).sum(axis=1)
        for i, name in enumerate(dm.info.get("film_labels", [])):
            per[k][name] = float(qf[lab == i].sum())
    return HT, per


def radiation_heat(dm: DiscreteModel, T: np.ndarray, rf: hk.RadiationFaces | None = None):
    """Radiation for nodal temperatures T (n, nc): (nodal heat into the body (n, nc) [mW], heat per radiation label [mW] (nc lists))."""
    nn, nc = T.shape
    f = np.zeros((nn, nc))
    per = [dict() for _ in range(nc)]
    rf = rf or radiation_faces(dm)
    if rf is None:
        return f, per
    lab = getattr(rf, "face_label", None)
    names = getattr(rf, "label_names", None)
    if lab is None:
        lab, names = dm.arrays["rad_label"], dm.info.get("rad_labels", [])
    for k in range(nc):
        fk, qf, _, _ = rf.evaluate(T[:, k])
        f[:, k] = fk
        for i, name in enumerate(names):
            per[k][name] = per[k].get(name, 0.0) + float(qf[lab == i].sum())
    return f, per


def heat_flows(dm: DiscreteModel, T: np.ndarray, free: np.ndarray, Qc: np.ndarray, capacity_rate: np.ndarray | None = None,
               floor: float = 0.0, rf=None):
    """Heat into the body of every condition [W] and the relative imbalance of the free nodes (None when capacity_rate is given).

    `floor` = a size of the conduction terms (1e-6 * sum |K| |T|) so that a body without any heat flow is judged by round-off.
    """
    HT, films = film_heat(dm, T)
    HT = HT + conductance_heat(dm, T)[0]                  # inside the model: in the balance, not a heat of a condition
    Fr, rads = radiation_heat(dm, T, rf)
    a = dm.arrays
    film_rhs = np.zeros(len(dm.nodes))
    if "film_tris" in a:
        film_rhs = integrate.face_scalar(dm.nodes, a["film_tris"], a["film_h"] * a["film_T"])
    R = Qc + HT - dm.F - Fr                               # = heat supplied by the prescribed temperatures at fixed nodes
    if capacity_rate is not None:
        R = R + capacity_rate
    heat, balance = {}, {}
    for k, name in enumerate(dm.case_names):
        h: dict[str, float] = {}
        for lab, dofs in dm.support_dofs.items():
            h[lab] = float(R[dofs, k].sum()) / W
        for what, items in (("convection", films[k]), ("radiation", rads[k])):
            for lab, v in items.items():                  # a selection that also holds a temperature: two heats, two names
                key = f"{lab} ({what})" if lab in dm.support_dofs else lab
                h[key] = h.get(key, 0.0) + v / W
        for lab, v in dm.info.get("load_totals", {}).get(name, {}).items():
            h[lab] = h.get(lab, 0.0) + v / W
        heat[name] = h
        res = R[free >= 0, k]
        if capacity_rate is None:
            Floads = dm.F[:, k] - film_rhs
            scale = (np.abs(Floads).sum() + np.abs(R[dm.fixed, k]).sum() + sum(abs(v) for v in films[k].values())
                     + sum(abs(v) for v in rads[k].values()) + floor + 1e-300)
            balance[name] = float(np.abs(res).sum() / scale)
        else:
            balance[name] = None
    return heat, balance


class TangentSolver:
    """The linear solves of a Newton iteration: the first tangent is analysed and factored (memory plan, precision rule),
    every later tangent (same pattern) only factored again (`Factorization.refactor`). Call: solve(data, r) -> correction.

    With cavity radiation the tangent is dense in the patches: `data` is then (sparse part, product of the rest); the
    Newton correction comes from GMRES (SciPy) on the full tangent with the factored sparse part as the preconditioner."""

    def __init__(self, n, indptr, indices, *, budget_gb=None, precision="auto", threads=0):
        self.n, self.indptr, self.indices = n, indptr, indices
        self.kw = {"budget_gb": budget_gb, "precision": precision, "threads": threads, "nrhs": 1}
        self.fac: Factorization | None = None
        self.factorizations = 0
        self.refinements = 0
        self.worst_be = 0.0
        self.krylov = 0

    def __call__(self, data, r: np.ndarray) -> np.ndarray:
        rest = None
        if isinstance(data, tuple):
            data, rest = data
        if self.fac is None:
            self.fac = Factorization(self.n, self.indptr, self.indices, data, **self.kw)
        else:
            self.fac.refactor(data)
        self.factorizations += 1
        x, si = self.fac.solve(r[:, None])
        self.refinements += si.get("refinements", 0)
        self.worst_be = max(self.worst_be, si.get("backward_error", 0.0))
        if rest is None:
            return x[:, 0]
        from scipy.sparse.linalg import LinearOperator, gmres
        A = Upper(self.n, self.indptr, self.indices, data)
        op = LinearOperator((self.n, self.n), matvec=lambda v: A @ v + rest(v), dtype=float)
        pre = LinearOperator((self.n, self.n), matvec=lambda v: self.fac.solve(np.asarray(v, float)[:, None])[0][:, 0], dtype=float)
        count = [0]

        def cb(_):
            count[0] += 1
        dx, _ = gmres(op, r, x0=x[:, 0], M=pre, rtol=1e-12, atol=0.0, restart=40, maxiter=5, callback=cb,
                      callback_type="pr_norm")
        self.krylov += count[0]
        return dx

    def plan(self) -> dict:
        return self.fac.plan.as_dict() if self.fac is not None else {"engine": "none", "n": self.n}

    def info(self) -> dict:
        out = {"factorizations": self.factorizations, "refinements": self.refinements, "max_backward_error": self.worst_be}
        if self.krylov:
            out["gmres_iterations"] = self.krylov
        if self.fac is not None and self.fac.warnings:
            out["warnings"] = list(self.fac.warnings)
        return out

    def release(self) -> None:
        if self.fac is not None:
            self.fac.release()


class Conduction:
    """Temperature-dependent conductivity: the conduction matrix (with the films and the contact conductance) assembled with
    k(T) of every element at its mean temperature; `matrix(T, g)` -> (dK, rhs_g = -K_fc g) and, with `capacity` (m,), dM."""

    def __init__(self, dm: DiscreteModel):
        self.dm, self.tabs, self.consts = dm, dm.info["temperature_tables"], dm.info["material_constants"]
        self.ids = np.arange(len(dm.tets), dtype=np.int32)
        self.assemblies = 0

    def ktab(self, T: np.ndarray) -> np.ndarray:
        """(m, 3, 3) conductivity of the elements at the nodal temperatures T (n,)."""
        dm = self.dm
        return kt.element_conductivity(dm.Ctab, dm.mat_of, self.tabs, self.consts, kt.element_mean(dm.tets, T))

    def matrix(self, T: np.ndarray, g: np.ndarray, capacity: np.ndarray | None = None):
        dm, a = self.dm, self.dm.arrays
        self.assemblies += 1
        _, _, _, dK, dM, rg = hk.assemble(dm.nodes, dm.tets, self.ids, self.ktab(T), a["capacity"] if capacity is None else capacity,
                                          dm.fixed, g, a.get("film_tris"), a.get("film_h"), capacity=capacity is not None,
                                          couple=couple(dm), shell=shell(dm))
        return (dK, rg) if capacity is None else (dK, dM, rg)

    def capacity(self, T0e: np.ndarray, T1: np.ndarray) -> np.ndarray:
        """(m,) rho cp of the elements for a step from the element mean temperatures T0e to the nodal temperatures T1: the
        secant (H(T1) - H(T0)) / (T1 - T0) of cp(T), so that a step stores exactly the enthalpy change of every element."""
        dm = self.dm
        cap = np.array(dm.arrays["capacity"], float)
        T1e = kt.element_mean(dm.tets, T1)
        for mi, tab in enumerate(self.tabs):
            if tab and kt.given(tab, "cp"):
                sel = np.nonzero(dm.mat_of == mi)[0]
                c = self.consts[mi]
                cap[sel] = c["rho"] * J_KGK * kt.secant_cp(tab, c["cp"], T0e[sel], T1e[sel])
        return cap

    def bounds(self):
        """(dK, capacity (m,)) of the largest k and the smallest cp of every material over its table (and its constant): the
        bound of the stability limit of the explicit scheme."""
        dm, f = self.dm, np.ones(len(self.dm.Ctab))
        g = np.ones(len(self.dm.Ctab))
        for mi, tab in enumerate(self.tabs):
            if tab:
                f[mi] = kt.max_ratio(tab, "k", self.consts[mi]["k"])
                g[mi] = kt.min_ratio(tab, "cp", self.consts[mi]["cp"])
        _, _, _, dK, _, _ = hk.assemble(dm.nodes, dm.tets, dm.mat_of, dm.Ctab * f[:, None, None], dm.arrays["capacity"], dm.fixed,
                                        dm.g, dm.arrays.get("film_tris"), dm.arrays.get("film_h"), capacity=False, couple=couple(dm),
                                        shell=shell(dm))
        return dK, dm.arrays["capacity"] * g[dm.mat_of]

    def explicit(self, T: np.ndarray):
        """(K (full CSR of the free DOFs), lumped capacity (nf,), -K_fc g) at the nodal temperatures T (n,): k(T) and cp(T)
        of every element at its mean temperature (the explicit scheme)."""
        from feab.kernel import mass as mk
        dm, a = self.dm, self.dm.arrays
        self.assemblies += 1
        cap = self.capacity(kt.element_mean(dm.tets, T), T)
        free, indptr, indices, dK, _, rg = hk.assemble(dm.nodes, dm.tets, self.ids, self.ktab(T), cap, dm.fixed, dm.g,
                                                       a.get("film_tris"), a.get("film_h"), capacity=False, couple=couple(dm),
                                                       shell=shell(dm))
        return mk.full_csr(len(rg), indptr, indices, dK), lumped(dm, cap)[free >= 0], rg

    def recover(self, T: np.ndarray):
        """Flux and conduction heat (`hk.recover`) of every case column of T (n, nc) with k at its own temperatures."""
        dm = self.dm
        out = [hk.recover(dm.nodes, dm.tets, self.ids, self.ktab(T[:, k]), T[:, k:k + 1], shell(dm)) for k in range(T.shape[1])]
        return np.concatenate([q for q, _ in out], axis=2), np.concatenate([r for _, r in out], axis=1)


def _solve_radiation(dm, rf, free, indptr, indices, dK, B, *, budget_gb, precision, threads, cond: Conduction | None = None):
    """Newton per load case (radiation is nonlinear, so the cases do not superpose) -> (X (nf, nc), plan, nonlinear info).
    `cond` (k(T)): the conduction part is the secant matrix of the iterate (Picard), assembled at every residual."""
    nf, nc = B.shape
    Kup = Upper(nf, indptr, indices, dK)
    known = [*dm.g[dm.fixed], *dm.arrays.get("rad_T", []), *dm.arrays.get("film_T", []),
             *[c["space_temperature"] for c in dm.info.get("cavities", []) if not c["closed"]]]
    T0 = float(max(known))                                 # start above the sinks: the tangent is not too soft
    Tfull = dm.g.copy()
    fm = free >= 0
    X = np.empty((nf, nc))
    iters, resid = {}, {}
    solve = TangentSolver(nf, indptr, indices, budget_gb=budget_gb, precision=precision, threads=threads)
    Fb = dm.F[fm]                                          # the loads without -K_fc g (k(T): -K_fc(T) g of the iterate)
    last: dict = {}
    floor0 = FLOOR * float(np.abs(dK).sum()) * (abs(T0) + 1.0)      # fixed: a floor that grows with X would mislead the line search

    for k, name in enumerate(dm.case_names):
        b = B[:, k]

        def residual(Xk):
            Tfull[fm] = Xk
            Kk, bk = Kup, b
            if cond is not None:
                dKk, rg = cond.matrix(Tfull, dm.g)
                Kk, bk = Upper(nf, indptr, indices, dKk), Fb[:, k] + rg
                last.update(X=Xk.copy(), dK=dKk)
            f, qf, _, Tk = rf.evaluate(Tfull) if rf is not None else (None, 0.0, None, np.ones(1))
            KX = Kk @ Xk
            fr = f[fm] if rf is not None else 0.0
            r = bk - KX + fr
            # the heat of every face too: on a shell the heat into one side and out of the other cancel at its nodes
            floor = floor0 if cond is None else FLOOR * float(np.abs(last["dK"]).sum()) * float(np.abs(Xk).max())
            return (r, float(np.abs(bk).sum() + np.abs(KX).sum() + np.abs(fr).sum() + np.abs(qf).sum()) + floor + 1e-300,
                    bool(Tk.min() > 0.0))

        def tangent(Xk):
            base = dK
            if cond is not None:
                if not np.array_equal(last.get("X"), Xk):
                    residual(Xk)
                base = last["dK"]
            return base if rf is None else radiation_tangent(rf, Tfull, fm, Xk, base, free, indptr, indices)

        try:
            X[:, k], iters[name], resid[name] = newton(np.full(nf, T0), residual, tangent, solve, picard=cond is not None)
        except NonlinearError as e:
            solve.release()
            raise NonlinearError(f"load case {name!r}: {e}") from None
    plan = solve.plan()
    method = "Newton with the tangent radiation film (own iteration, rslab solves)" if cond is None else \
        ("Picard: secant conductivity k(T) at the element mean temperatures" + ("" if rf is None else
                                                                                " + Newton tangent of the radiation"))
    info = {"method": method, "iterations": iters, "relative_residual": resid, "start_temperature": T0, **solve.info()}
    if cond is not None:
        info["assemblies"] = cond.assemblies
    solve.release()
    return X, plan, info


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> ThermalResults:
    t = {}
    t0 = time.perf_counter()
    a = dm.arrays
    free, indptr, indices, dK, _, rhs_g = hk.assemble(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, a["capacity"], dm.fixed, dm.g,
                                                      a.get("film_tris"), a.get("film_h"), capacity=False, couple=couple(dm),
                                                      shell=shell(dm))
    t["assembly"] = time.perf_counter() - t0
    nf = len(rhs_g)
    B = dm.F[free >= 0] + rhs_g[:, None]
    rf = radiation_faces(dm)
    cond = Conduction(dm) if "temperature_tables" in dm.info else None
    nonlinear = None
    if rf is None and cond is None:
        fac = Factorization(nf, indptr, indices, dK, budget_gb=budget_gb, precision=precision, threads=threads, nrhs=B.shape[1])
        X, sinfo = fac.solve(B)
        t.update(fac.times)
        plan = fac.plan.as_dict()
        warnings = list(fac.warnings)
        fac.release()
    else:
        t0 = time.perf_counter()
        try:
            X, plan, nonlinear = _solve_radiation(dm, rf, free, indptr, indices, dK, B, budget_gb=budget_gb, precision=precision,
                                                  threads=threads, cond=cond)
        except SolverError as e:
            raise NonlinearError(f"{'radiation' if cond is None else 'k(T)'}: {e}") from None
        t["newton"] = time.perf_counter() - t0
        sinfo = {}
        warnings = nonlinear.pop("warnings", [])
    T = np.repeat(dm.g[:, None], B.shape[1], axis=1)
    T[free >= 0] = X
    t0 = time.perf_counter()
    q, Qc = hk.recover(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, T, shell(dm)) if cond is None else cond.recover(T)
    heat, balance = heat_flows(dm, T, free, Qc, floor=2e-6 * float(np.abs(dK).sum()) * float(np.abs(T).max()), rf=rf)
    t["recovery"] = time.perf_counter() - t0
    worst = max(balance.values()) if balance else 0.0
    info = {"dof": int(dm.ndof), "free_dof": int(nf), "plan": plan, "solve": sinfo, "times_s": {k: round(v, 3) for k, v in t.items()},
            **dm.info}
    if nonlinear is not None:
        info["nonlinear"] = nonlinear
    if "tc_conn" in a:
        info["contact_conductance_W"] = conductance_info(dm, T)
    if cavity_info(rf):
        info["cavity_radiation"] = cavity_info(rf)
    if warnings:
        info["warnings"] = [*info.get("warnings", []), *warnings]
    if worst > BALANCE_TOL:
        raise HeatBalanceError(f"heat balance check failed: imbalance {worst:.2e} (limit {BALANCE_TOL:.0e})")
    return ThermalResults(dm.case_names, np.zeros(1), T[:, None, :], q / W_M2, heat, balance, info)
