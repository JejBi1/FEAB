"""Geometrically nonlinear statics with the arc-length method (Riks / Crisfield) on the own tet10 kernel: the equilibrium
path of a structure under a proportional load lambda F past limit points (snap-through, softening), where load control
stops.

Model: total Lagrangian tet10 with a linear elastic material between the 2nd Piola-Kirchhoff stress and the
Green-Lagrange strain (St. Venant-Kirchhoff, `feab.kernel.nonlinear`; the law of CalculiX *ELASTIC with NLGEOM): large
displacements and rotations, small strains. The reference load F = the load case of the analysis (dead load on the
reference configuration); the supports hold at zero.

Method (Crisfield 1981, cylindrical constraint ||du||^2 = dl^2):
- predictor: K du_t = F, dlambda = +- dl / ||du_t||, the sign of the previous increment (du_prev . du_t > 0, Feng);
- corrector (full Newton): K [du_R, du_t] = [R, F], R = lambda F - f_int(u); dlambda from the quadratic of the
  constraint, the root whose increment is closest to the previous one; until ||R|| <= tolerance ||F||;
- the arc length adapts to the iterations (dl sqrt(desired / used), factor 0.25 ... 2, at most 10 x the first); a step that
  does not converge (or whose quadratic has no real root) is repeated with half the arc length;
- the end: lambda reaches `load_factor_max` (the last step is corrected at the fixed load factor, Newton, so the final
  state is exactly at lambda_max), `max_steps` steps or `max_displacement`.
The tangent can be indefinite past a limit point: the factorization accepts negative pivots (float64) and their number is
recorded per step (a change = a limit or bifurcation point passed).

Results (`ArcLengthResults` = `StaticResults` of the saved states, one 'case' per state, + the path): U, the nodal mean of
the element PK2 stress (S, von Mises of S), reactions, the equilibrium of every state; `path` = load factor, the
displacement of the monitor node (the node of the largest displacement of the first tangent solution) and the number
of negative pivots of every converged step; `info["arc_length"]` = the limit points (local maxima / minima of lambda).
"""
from __future__ import annotations

import dataclasses as dc
import time

import numpy as np

from feab.discrete import DiscreteModel
from feab.kernel.assembly import dof_pattern, free_numbering, node_pattern
from feab.kernel.nonlinear import tangent
from feab.kernel.recovery import von_mises
from feab.kernel.solver import Factorization
from feab.post import StaticResults, support_reactions

PHYSICS = "structural"
SETTINGS: dict[str, float | None] = {"initial_increment": 0.05, "load_factor_max": 1.0, "max_steps": 200.0,
                                     "max_iterations": 25.0, "desired_iterations": 6.0, "tolerance": 1e-8,
                                     "max_displacement": 0.0, "saved_states": 50.0}
MIN_ARC = 1e-6            # the smallest arc length relative to the first one before the analysis gives up


class ArcLengthError(ValueError):
    pass


@dc.dataclass
class ArcLengthResults(StaticResults):
    path: dict | None = None             # load_factor (k,), monitor_mm (k, 3), negative_pivots (k,), max_u_mm (k,)
    DICTS = {"path": "path_"}            # saved as the arrays 'path_<key>' (a dict would be an object array: no pickle)

    def summary(self) -> dict:
        out = super().summary()
        out["arc_length"] = {k: self.info["arc_length"][k] for k in ("steps", "final_load_factor", "max_load_factor",
                                                                      "limit_points", "stopped_by")}
        return out


Results = ArcLengthResults


def _check(dm: DiscreteModel) -> None:
    if dm.arrays.get("dT") is not None:
        raise ArcLengthError("the arc-length analysis takes mechanical loads only (no temperature change)")
    if np.any(dm.g):
        raise ArcLengthError("the supports of the arc-length analysis hold at zero (no prescribed displacement)")
    if any(k.startswith(("con_", "blk_")) for k in dm.arrays):
        raise ArcLengthError("the arc-length analysis takes the mesh only (no bolts, rigid faces, springs or point masses)")
    if dm.F.shape[1] != 1 or not np.abs(dm.F).any():
        raise ArcLengthError("the arc-length analysis needs exactly one load case with a load (the reference load)")


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> ArcLengthResults:
    s = {**SETTINGS, **dm.info.get("settings", {})}
    t0 = time.perf_counter()
    _check(dm)
    lam_max, tol = float(s["load_factor_max"]), float(s["tolerance"])
    it_max, it_want, umax = int(s["max_iterations"]), float(s["desired_iterations"]), float(s["max_displacement"])
    nodes, tets = dm.nodes, dm.tets.astype(np.int64)
    nn = len(nodes)
    free = free_numbering(dm.fixed)
    nptr, ncol = node_pattern(nn, tets)
    indptr, indices = dof_pattern(nn, nptr, ncol, free, 3)
    act = free >= 0
    F = dm.F[act, 0]
    fnorm = float(np.linalg.norm(F))
    fac: Factorization | None = None

    def state(u):
        """(K_T data, f_int (3n,), element PK2 (m, 6)) at the free displacements u."""
        U = np.zeros(3 * nn)
        U[act] = u
        data, fint, Sel, dmin = tangent(nodes, tets, dm.mat_of, dm.Ctab, U, free, indptr, indices)
        if not dmin > 0:
            raise ArcLengthError(f"inverted or degenerate element in the reference configuration ({dmin:.3g})")
        return data, fint, Sel

    def factor(data):
        nonlocal fac
        if fac is None:
            fac = Factorization(len(F), indptr, indices, data, budget_gb=budget_gb, threads=threads, nrhs=2, indefinite=True)
        else:
            fac.refactor(data)
        return fac.negative

    u, lam = np.zeros(len(F)), 0.0
    data, fint, Sel = state(u)
    factor(data)
    ut = fac.solve(F[:, None])[0][:, 0]
    monitor = int(np.argmax(np.linalg.norm(_full(ut, act, nn), axis=1)))
    dl0 = float(s["initial_increment"]) * float(np.linalg.norm(ut))
    dl, du_prev = dl0, None
    path = {"load_factor": [0.0], "monitor_mm": [[0.0, 0.0, 0.0]], "negative_pivots": [0], "max_u_mm": [0.0]}
    states = [(0.0, u.copy(), Sel.copy(), fint.copy())]
    steps, stopped, iters_total = 0, "max_steps", 0
    while steps < int(s["max_steps"]):
        ok = False
        while not ok:
            if dl < MIN_ARC * dl0:
                raise ArcLengthError(f"the arc length fell below {MIN_ARC:g} x the first one at the load factor {lam:.6g}: "
                                     "no convergence (a bifurcation, a mechanism?)")
            data, fint, _ = state(u)
            factor(data)
            ut = fac.solve(F[:, None])[0][:, 0]
            sign = 1.0 if du_prev is None or float(du_prev @ ut) >= 0 else -1.0
            dlam = sign * dl / float(np.linalg.norm(ut))
            du = dlam * ut
            for k in range(1, it_max + 1):
                data, fint, Sel = state(u + du)
                R = (lam + dlam) * F - fint[act]
                if np.linalg.norm(R) <= tol * fnorm:
                    ok = True
                    break
                factor(data)
                X = fac.solve(np.column_stack([R, F]))[0]
                dr, dt = X[:, 0], X[:, 1]
                a = float(dt @ dt)
                w = du + dr
                b, c = 2.0 * float(dt @ w), float(w @ w) - dl * dl
                disc = b * b - 4 * a * c
                if disc < 0:
                    break
                r1, r2 = (-b + np.sqrt(disc)) / (2 * a), (-b - np.sqrt(disc)) / (2 * a)
                d1, d2 = w + r1 * dt, w + r2 * dt
                dlk = r1 if float(d1 @ du) >= float(d2 @ du) else r2
                du = w + dlk * dt
                dlam += dlk
            if not ok:
                dl *= 0.5
        iters_total += k
        if lam < lam_max <= lam + dlam:                      # crossed the end: Newton at the fixed load factor lambda_max
            uf = u + du * (lam_max - lam) / dlam
            for _ in range(it_max):
                data, fint, Sel = state(uf)
                R = lam_max * F - fint[act]
                if np.linalg.norm(R) <= tol * fnorm:
                    break
                factor(data)
                uf = uf + fac.solve(R[:, None])[0][:, 0]
            else:
                raise ArcLengthError("the final state at load_factor_max did not converge")
            du, dlam = uf - u, lam_max - lam
        u, lam = u + du, lam + dlam
        du_prev = du
        steps += 1
        neg = fac.negative
        Uf = _full(u, act, nn)
        path["load_factor"].append(lam)
        path["monitor_mm"].append(Uf[monitor].tolist())
        path["negative_pivots"].append(int(neg))
        path["max_u_mm"].append(float(np.linalg.norm(Uf, axis=1).max()))
        states.append((lam, u.copy(), Sel.copy(), fint.copy()))
        if lam >= lam_max - 1e-12 * max(abs(lam_max), 1.0):
            stopped = "load_factor_max"
            break
        if umax > 0 and path["max_u_mm"][-1] >= umax:
            stopped = "max_displacement"
            break
        dl = min(dl * float(np.clip(np.sqrt(it_want / max(k, 1)), 0.25, 2.0)), 10.0 * dl0)
    if fac is not None:
        fac.release()
    lf = np.asarray(path["load_factor"])
    limits = [{"step": int(i), "load_factor": float(lf[i]), "kind": "maximum" if lf[i] > lf[i - 1] else "minimum"}
              for i in range(1, len(lf) - 1) if (lf[i] - lf[i - 1]) * (lf[i + 1] - lf[i]) < 0]
    keep = _saved(len(states), int(s["saved_states"]), [d["step"] for d in limits])
    m = len(tets)
    cnt = np.maximum(np.bincount(tets.ravel(), minlength=nn), 1).astype(float)
    U = np.stack([_full(states[i][1], act, nn) for i in keep], axis=-1)                     # (n, 3, k)
    S = np.stack([np.stack([np.bincount(tets.ravel(), np.repeat(states[i][2][:, r], 10), minlength=nn) / cnt
                            for r in range(6)], axis=1) for i in keep], axis=-1)              # (n, 6, k)
    names = [f"step {i} (load factor {states[i][0]:.6g})" for i in keep]
    reactions, balance = {}, {}
    for name, i in zip(names, keep):
        lam_i, _, _, fi = states[i]
        Rr = fi - lam_i * dm.F[:, 0]
        reactions[name] = support_reactions(dm, Rr)
        scale = abs(lam_i) * float(np.abs(dm.F).sum()) + float(np.abs(Rr[dm.fixed]).sum()) + 1e-300
        balance[name] = float(np.abs(Rr[act]).sum() / scale) if i else 0.0
    info = {**dm.info, "arc_length": {"steps": steps, "iterations": iters_total, "final_load_factor": float(lam),
                                      "max_load_factor": float(lf.max()), "limit_points": limits, "stopped_by": stopped,
                                      "first_arc_mm": dl0, "monitor_node": monitor, "saved_steps": keep, "elements": m,
                                      "stress": "nodal mean of the element mean 2nd Piola-Kirchhoff stress (reference axes)"},
            "times_s": {"total": round(time.perf_counter() - t0, 3)}}
    return ArcLengthResults(names, U, S, von_mises(S), reactions, balance, info, None,
                            {k: np.asarray(v) for k, v in path.items()})


def _full(u: np.ndarray, act: np.ndarray, nn: int) -> np.ndarray:
    U = np.zeros(3 * nn)
    U[act] = u
    return U.reshape(nn, 3)


def _saved(n: int, most: int, limits: list[int]) -> list[int]:
    """The states that are kept: the first, the last, the limit points and evenly spaced ones, at most `most` (+ limits)."""
    if n <= most:
        return list(range(n))
    idx = set(np.linspace(0, n - 1, max(most, 2)).round().astype(int).tolist()) | set(limits) | {0, n - 1}
    return sorted(idx)

