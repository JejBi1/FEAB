"""Topology optimization (SIMP) of solid parts on the own tet10 kernel: the stiffest layout (least compliance) of a given
volume fraction under the supports and load cases of the analysis.

Element densities x (x_min ... 1) scale the elasticity: E(x) = (x_min + (1 - x_min) x^p) E (modified SIMP, penalty p);
compliance c = sum over the cases of F^T u; sensitivity dc/dx_e = -p x_e^(p-1) (1 - x_min) u_e^T K0_e u_e (K0 = the solid
element). Mesh-independent sensitivity filter (Sigmund 2001): dc~_e = sum_f H_ef x_f dc_f / (x_e sum_f H_ef), H_ef =
max(0, r - |c_e - c_f|) of the element centroids. Optimality-criteria update with a move limit, the Lagrange multiplier of
the volume sum x_e V_e = f sum V_e by bisection. Elements at loaded or supported nodes stay solid (`keep_boundary`).
The pattern of K and the symbolic factor are made once; every iteration assembles the values in parallel with the
elasticities E(x_e) C_e (`assemble_values`), factors them again (`Factorization.refactor`) and takes u_e^T K0_e u_e from
`element_energies` (no stored element matrices: with their scatter map they took 6 kB per element).

Loads by the mass (acceleration, rotation) are refused: the loads are those of the solid body, the design would carry the
weight of the material that is not there.

Results (`TopologyResults` = `StaticResults` of the final design + `density` per node (mean of its elements) and per
element, the compliance history): the viewer shows the field 'density [-]'; a threshold (e.g. 0.5) gives the layout.
"""
from __future__ import annotations

import dataclasses as dc
import time

import numpy as np

from feab.discrete import DiscreteModel
from feab.kernel import integrate
from feab.kernel.assembly import assemble_values, dof_pattern, element_energies, free_numbering, node_pattern
from feab.kernel.recovery import recover, von_mises
from feab.kernel.solver import Factorization, add_warnings
from feab.post import StaticResults, reactions_and_balance

PHYSICS = "structural"
VARYING_MASS = True             # the design changes the mass: loads by the mass (gravity, rotation) are refused
SETTINGS: dict[str, float | None] = {"volume_fraction": 0.4, "penalty": 3.0, "filter_radius": 0.0, "iterations": 60.0,
                                     "move": 0.2, "tolerance": 0.01, "x_min": 1e-3, "keep_boundary": 1.0}


ITERATION_MIXED_GB = 0.5        # float64 plan from which the iterations factor in float32 (the sensitivities need no more)


class TopologyError(ValueError):
    pass


@dc.dataclass
class TopologyResults(StaticResults):
    density: np.ndarray | None = None            # (n,) node density = the mean of its elements
    element_density: np.ndarray | None = None    # (m,)
    compliance: np.ndarray | None = None         # (iterations,) N mm

    def summary(self) -> dict:
        out = super().summary()
        out["topology"] = {k: self.info["topology"][k] for k in ("iterations", "converged", "volume_fraction",
                                                                   "compliance_Nmm", "solid_share")}
        return out


Results = TopologyResults


def sensitivity_filter(centroids: np.ndarray, r: float):
    """The filter weights H (sparse, m x m) and their row sums."""
    from scipy.spatial import cKDTree
    t = cKDTree(centroids)
    D = t.sparse_distance_matrix(t, r, output_type="coo_matrix")
    H = D.copy()
    H.data = r - D.data
    H = H.tocsr()
    H.setdiag(r)                                           # the element itself (distance 0 is not stored)
    return H, np.asarray(H.sum(axis=1)).ravel()


def oc_update(x, dc_, vol, target, move, x_min, keep):
    """Optimality criteria: x_new = clip(x sqrt(-dc / (lam V)), x +- move, [x_min, 1]) with the sum x V = target."""
    lo, hi = 1e-12, 1e12
    b = np.sqrt(np.maximum(-dc_, 0.0) / vol)
    while hi / lo > 1 + 1e-9:
        lam = np.sqrt(lo * hi)
        xn = np.clip(x * b / np.sqrt(lam), np.maximum(x - move, x_min), np.minimum(x + move, 1.0))
        xn[keep] = 1.0
        if (xn * vol).sum() > target:
            lo = lam
        else:
            hi = lam
    return xn


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> TopologyResults:
    s = {**SETTINGS, **dm.info.get("settings", {})}
    t0 = time.perf_counter()
    vf, p, move, tol, xmin = (float(s[k]) for k in ("volume_fraction", "penalty", "move", "tolerance", "x_min"))
    if not 0 < vf <= 1:
        raise TopologyError("volume_fraction must be in (0, 1]")
    if dm.arrays.get("dT") is not None:
        raise TopologyError("topology optimization takes mechanical loads only (no temperature change)")
    if not np.abs(dm.F).any():
        raise TopologyError("topology optimization needs a load case with a force")
    nodes, tets = dm.nodes, dm.tets.astype(np.int64)
    m, nn = len(tets), len(nodes)
    C0 = dm.Ctab[dm.mat_of]                                       # the solid elasticity of every element
    own = np.arange(m)
    vol = integrate.tet_volumes(nodes, tets)
    cen = nodes[tets[:, :4]].mean(axis=1)
    edge = float(np.cbrt(6 * np.sqrt(2) * vol.mean()))              # the edge of a regular tet of the mean volume
    r = float(s["filter_radius"]) or 1.5 * edge
    H, Hs = sensitivity_filter(cen, r)
    keep = np.zeros(m, bool)
    if float(s["keep_boundary"]):
        mark = dm.fixed.reshape(nn, 3).any(axis=1) | (np.abs(dm.F).reshape(nn, 3, -1).sum(axis=(1, 2)) > 0)
        keep = mark[tets].any(axis=1)
    target = vf * vol.sum()
    if vol[keep].sum() > target:
        raise TopologyError(f"the elements kept solid at the supports and loads already take {vol[keep].sum() / vol.sum():.0%} "
                            "of the volume: raise volume_fraction or set keep_boundary 0")
    x = np.full(m, (target - vol[keep].sum()) / max(vol[~keep].sum(), 1e-300))   # uniform start at the target volume
    x[keep] = 1.0
    x = np.clip(x, xmin, 1.0)
    free = free_numbering(dm.fixed)
    nptr, ncol = node_pattern(nn, tets)
    indptr, indices = dof_pattern(nn, nptr, ncol, free, 3)
    del nptr, ncol
    g = np.asarray(dm.g, float)
    fac, factors = None, []

    def analyse(x, final=False):
        """Displacements (3n, nc) of the design x (the pattern and the symbolic factor made once). The iterations of a large
        model factor in float32 (+ refinement, `ITERATION_MIXED_GB`); the final design again by the plain rule (float64)."""
        nonlocal fac
        E = xmin + (1 - xmin) * x ** p
        data, rhs = assemble_values(nodes, tets, own, C0 * E[:, None, None], free, g, indptr, indices)
        pl = None if fac is None else fac.plan
        if final and pl is not None and pl.precision == "float32" and precision == "auto" and (
                pl.budget_gb is None or pl.plan_gb["float64"] <= pl.budget_gb):   # float32 by the size rule: float64 now
            fac.release()
            fac = None
        if fac is None:
            fac = Factorization(len(rhs), indptr, indices, data, budget_gb=budget_gb, precision=precision, threads=threads,
                                nrhs=dm.F.shape[1], mixed_above_gb=None if final else ITERATION_MIXED_GB)
            factors.append(fac)
        else:
            fac.refactor(data)
        X, _ = fac.solve(dm.F[free >= 0] + rhs[:, None])
        U = np.repeat(dm.g[:, None], dm.F.shape[1], axis=1)
        U[free >= 0] = X
        return U, E

    history, converged, it = [], False, 0
    for it in range(1, int(s["iterations"]) + 1):
        U, E = analyse(x)
        e0 = element_energies(nodes, tets, dm.mat_of, dm.Ctab, U).sum(axis=1)   # u^T K0_e u over the cases
        history.append(float((E * e0).sum()))
        dc_ = -p * (1 - xmin) * x ** (p - 1) * e0
        dc_ = (H @ (x * dc_)) / (Hs * np.maximum(x, 1e-3))
        xn = oc_update(x, dc_, vol, target, move, xmin, keep)
        change = float(np.abs(xn - x).max())
        x = xn
        if change < tol:
            converged = True
            break
    U, E = analyse(x, final=True)                                     # the results of the final design
    fac.release()
    S, Fint = recover(nodes, tets, own, C0 * E[:, None, None], U)
    reactions, balance = reactions_and_balance(dm, Fint, free)
    cnt = np.bincount(tets.ravel(), minlength=nn).astype(float)
    dens = np.bincount(tets.ravel(), np.repeat(x, 10), minlength=nn) / np.maximum(cnt, 1)
    info = {**dm.info, "topology": {"iterations": it, "converged": converged, "volume_fraction": float((x * vol).sum() / vol.sum()),
                                    "compliance_Nmm": history[-1] if history else None, "penalty": p,
                                    "filter_radius_mm": r, "kept_solid": int(keep.sum()),
                                    "solid_share": float((x > 0.5).mean())},
            "plan": fac.plan.as_dict(), "times_s": {"total": round(time.perf_counter() - t0, 3)}}
    add_warnings(info, "stiffness factor", [w for f in factors for w in f.warnings])
    return TopologyResults(list(dm.case_names), U.reshape(nn, 3, -1), S, von_mises(S), reactions, balance, info, None,
                           dens, x, np.asarray(history))
