"""Linear buckling of solids: (K + lambda K_G) phi = 0 with K_G from the stresses of ONE static state (the reference load).

The state comes from a linked static analysis (link role `base_state`, setting `base_case` = the name of its load case;
empty = its only case). K_G is the geometric stiffness of tet10 at the 4 Gauss points of K (`feab.kernel.geometric`),
from the displacements of that case (and its temperature change). Sign convention as `frame_buckling`: K_G is positive
in tension, so the critical state is K phi = lambda B phi with B = -K_G; the shared driver `_eigen.lowest` solves
B phi = nu K phi (K positive definite, lambda = 1 / nu, largest nu first) and its Sturm count reads the inertia of
K - sigma B = K + sigma K_G (negative pivots = the number of load factors in (0, sigma)). Only lambda > 0 are reported:
they multiply the reference load. A state without compression has no critical load: an error.

Temperature-dependent materials: a base state solved with them (its temperature field, `static._by_temperature`) gives K,
K_G and the stresses of the case with the same E(T), nu(T), alpha(T) per element (`_temperature.at_nodes`); without one
the constants (a warning of the result).

Supports: the analysis' own supports, or those of the static analysis when it has none. Limits: linear (no
imperfections, no plasticity, no follower loads - the loads are dead); the prestress is the linear static stress.

Bolts (FE bolt, `feab_plugins/bolt.py`): the analysis eliminates the same constraint equations as the static one
(`_space.Space`: K = T^T K T, K_G = T^T K_G,solid T + sum N_b K_G,b with the axial force N_b of each bolt beam in the base
state). The base state and this analysis must have the same bolts. Setting `include_preload` (default 1 = yes): the
state of the joint is the preload case + the chosen load case (the documented superposition). The preload is a CONSTANT
part of that state, the load case the part that the load factor multiplies:
    (K + K_G,preload + lambda K_G,load) phi = 0,
so lambda multiplies the load and keeps the preload at F_V. 0 = the load case alone. The preload case itself can be the
base case (then lambda multiplies the preload).
"""
from __future__ import annotations

import time

import numpy as np

from feab.analyses import _eigen
from feab.analyses._space import Space
from feab.discrete import DiscreteModel
from feab.kernel.solver import SolverError
from feab.post import BucklingResults

PHYSICS = "structural"
SETTINGS: dict[str, float | str | None] = {"modes": 4.0, "base_case": "", "include_preload": 1.0}
TEXT_SETTINGS = ("base_case",)
CONSTRAINTS = True                          # bolts: the same elimination as the static analysis
INPUTS = {"base_state": "static"}
INHERIT_SUPPORTS = "base_state"
Results = BucklingResults
DENSE_LIMIT = 600
COMPRESSION_REL = 1e-9    # a principal stress below -1e-9 of the stress scale is a compression


class BucklingError(RuntimeError):
    pass


STATE = ("base_U", "base_U0", "base_beam_N", "base_beam_N0", "base_dT", "base_alpha")    # the arrays of the state, see `attach`


def attach(dm: DiscreteModel, inputs: dict, error: type[Exception] = BucklingError) -> None:
    """Copy the prestressed state (displacements of one case, its temperature change) into the discrete model.
    Shared with the prestressed `modal` (which passes its own `error`); nothing is done when no `base_state` is linked."""
    res = inputs.get("base_state")
    if res is None:
        return
    if not (hasattr(res, "U") and hasattr(res, "case_names") and hasattr(res, "reactions")):
        raise error("the 'base_state' link must point to a static analysis")
    n = len(dm.nodes)
    if res.U.shape[0] != n:
        raise error("the base state belongs to another mesh")
    mats = res.info.get("materials")
    if mats is not None and mats != dm.info.get("materials"):
        raise error("the base state has other materials than this analysis")
    st = dm.info.get("settings", {})
    name = str(st.get("base_case", "") or "")
    include = bool(float(st.get("include_preload", 1.0) or 0.0))
    names = list(res.case_names)
    bolts = res.info.get("bolts") or {}
    pcase = bolts.get("preload_case")
    pool = [c for c in names if c != pcase] or names       # the preload case is added to a load case, not chosen by default
    if not name:
        if len(pool) != 1:
            raise error(f"the base state has {len(pool)} load cases: choose one with the setting base_case "
                                f"({', '.join(pool)})")
        k = names.index(pool[0])
    elif name in names:
        k = names.index(name)
    else:
        raise error(f"the base state has no load case {name!r} (cases: {', '.join(names)})")
    k0 = names.index(pcase) if include and pcase is not None and names[k] != pcase else None   # the joint = preload + load
    here = [str(m.get("name")) for m in dm.info.get("constraints", {}).get("beams", [])]
    there = list(bolts.get("forces", {}))
    if here != there:
        raise error(f"the base state has the bolts {there or 'none'}, this analysis {here or 'none'}: "
                            "the prestress needs the same model")
    dm.arrays["base_U"] = np.ascontiguousarray(res.U[:, :, k].reshape(3 * n), float)
    if k0 is not None:
        dm.arrays["base_U0"] = np.ascontiguousarray(res.U[:, :, k0].reshape(3 * n), float)
    if here:
        dm.arrays["base_beam_N"] = np.array([bolts["forces"][b][names[k]]["F_axial"] for b in here], float)
        if k0 is not None:
            dm.arrays["base_beam_N0"] = np.array([bolts["forces"][b][names[k0]]["F_axial"] for b in here], float)
    dT = getattr(res, "dT", None)
    thermal = dT is not None and bool(np.any(dT[:, k] != 0))
    if thermal:
        alpha = res.info.get("alpha")
        if alpha is None:
            raise error("the base state has a temperature change but no expansion coefficients")
        dm.arrays["base_dT"] = np.ascontiguousarray(dT[:, k], float)
        dm.arrays["base_alpha"] = np.asarray(alpha, float)
    Uj = res.U[:, :, k] + (res.U[:, :, k0] if k0 is not None else 0.0)
    dm.info["base_state"] = {"case": names[k], "preload_case": names[k0] if k0 is not None else None,
                             "max_displacement_mm": float(np.linalg.norm(Uj, axis=1).max()), "thermal_strain": thermal}
    if here:
        N = dm.arrays["base_beam_N"] + dm.arrays.get("base_beam_N0", 0.0)
        dm.info["base_state"]["bolt_axial_N"] = {b: float(v) for b, v in zip(here, N)}
    td = res.info.get("temperature_dependent")
    if td and "T_ref" in td:            # E(T), nu(T), alpha(T) of the static state: K, K_G and its stresses as in the static
        from feab.analyses import _temperature
        Tn = td["T_ref"] + (dT[:, k] if dT is not None else 0.0) * np.ones(n)
        _temperature.at_nodes(dm, Tn, f"the temperature of case {names[k]!r} of the base state")
        dm.arrays["state_T"] = np.asarray(Tn, float)


def prestress(dm: DiscreteModel, st: Space, part: str = "joint") -> tuple[np.ndarray, dict] | None:
    """K_G data of the attached base state on the pattern of `st` (bolt beams included), or None without it.
    part: "joint" = load case + preload (prestressed modal), "load" = the load case, "preload" = the constant preload part
    (None when the preload is not included)."""
    U = dm.arrays.get("base_U")
    if U is None:
        return None
    U0, N0 = dm.arrays.get("base_U0"), dm.arrays.get("base_beam_N0")
    N = dm.arrays.get("base_beam_N")
    if part == "preload":
        if U0 is None:
            return None
        return st.geometric(U0, None, None, N0)
    if part == "joint" and U0 is not None:
        U = U + U0
        N = None if N is None else N + N0
    return st.geometric(U, dm.arrays.get("base_alpha"), dm.arrays.get("base_dT"), N)


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> BucklingResults:
    s_ = {**SETTINGS, **dm.info.get("settings", {})}
    want = int(s_["modes"])
    if want < 1:
        raise BucklingError("modes must be at least 1")
    if "base_U" not in dm.arrays:
        raise BucklingError("buckling needs a link base_state -> a static analysis (command link_analysis)")
    case = dm.info["base_state"]["case"]
    t = {}
    t0 = time.perf_counter()
    st = Space.homogeneous(dm)
    indptr, indices, dK = st.indptr, st.indices, st.dK
    dG, ginfo = prestress(dm, st, "load")
    pre = prestress(dm, st, "preload")
    if pre is not None:
        dK = dK + pre[0]                                   # the constant preload state: K + K_G,preload
        ginfo = {**ginfo, "preload": pre[1]}
    t["assembly"] = time.perf_counter() - t0
    nf = st.n
    lo, hi = ginfo["min_principal_MPa"], ginfo["max_principal_MPa"]
    bolt_compressed = any(x < 0 for x in ginfo.get("bolt_axial_N", []))
    # compression above the rounding of the stress (a free thermal expansion is C eps - C alpha dT = 0 to round-off)
    if not (lo < -COMPRESSION_REL * max(abs(lo), abs(hi), ginfo["stress_terms_MPa"], 1e-300) or bolt_compressed):
        raise BucklingError(f"case {case!r}: no compression in the base state, so no critical load exists")
    dB = -dG
    t0 = time.perf_counter()
    try:
        lam, vecs, einfo, plan, worst = _eigen.buckling_modes(nf, indptr, indices, dK, dB, want, dense_limit=DENSE_LIMIT,
                                                              budget_gb=budget_gb, threads=threads)
    except SolverError as e:
        if pre is None:
            raise
        raise BucklingError(f"K + K_G of the preload is not positive definite: the preload alone is above its critical "
                            f"load ({e})") from None
    t["eigen"] = time.perf_counter() - t0
    if not len(lam):
        raise BucklingError(f"case {case!r}: the compression gives no positive load factor")
    n = len(dm.nodes)
    shapes = st.expand(vecs, offsets=False).reshape(n, 3, -1)
    shapes /= np.linalg.norm(shapes, axis=1).max(axis=0)
    info = {**einfo, "dof": int(dm.ndof), "free_dof": nf, "plan": plan, "case": case, "max_residual": worst,
            "prestress": ginfo, "times_s": {a: round(b, 3) for a, b in t.items()},
            "validity": "linear buckling: no imperfections, no plasticity, dead loads; check by the design code as well", **dm.info}
    return BucklingResults(lam, shapes, info)
