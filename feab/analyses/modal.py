"""Natural frequencies and mode shapes: K phi = lambda M phi with the consistent mass, the lowest `modes` modes.

The eigen problem goes through the shared driver `_eigen.lowest` (no own eigensolver): dense LAPACK up to
`DENSE_LIMIT` free DOFs, otherwise Lanczos of ARPACK over ONE rslab factor of K + s M (the shift -s below the spectrum keeps
the factor positive definite also for a free body), completeness proved by the Sturm count, every pair checked by its
residual ||K phi - lambda M phi|| <= RES_TOL max(||K phi||, lambda ||M phi||) (or a backward error <= 1e-12).

Participation factors Gamma = phi^T M r for the rigid motions r about the origin (x, y, z, rx, ry, rz) of the free
DOFs; effective mass Gamma^2 (mass-normalized modes); the total is r^T M r of the free DOFs (the mass that can move).
A free body gets its rigid-body modes as frequency 0, in addition to the requested elastic modes.

Prestressed (optional link `base_state` -> a static analysis, setting `base_case`): (K + K_G) phi = lambda M phi with the
geometric stiffness K_G of that static state (stress stiffening; no spin softening, no follower terms). Without the link
the analysis is exactly the plain one. A compression above the critical load makes K + K_G indefinite: an error.

Temperature-dependent materials (`_temperature`): E(T), nu(T) per element at the temperature of the base state, or all
parts at the setting `material_temperature` [degC] (empty = none); without either the constants and a warning. The
temperature goes with the modes (`ModalResults.T`) to the response analyses of the basis.

Bolts (FE bolt): the same elimination as the static analysis (`_space.Space`): T^T K T, T^T M T with the consistent mass
of the bolt shank on its extra nodes (the rigid bearing faces add no mass of their own), the rigid motions mapped through
T. The preload does not change K unless the analysis is prestressed (then K_G of the joint state, setting
`include_preload` as in `buckling`).
"""
from __future__ import annotations

import time

import numpy as np

from feab.analyses import _eigen, _hex, _temperature, buckling
from feab.analyses._eigen import EigenError
from feab.analyses._space import Space
from feab.discrete import DiscreteModel
from feab.kernel.constraints import rigid_motions  # noqa: F401  (the rigid motions of `modal`, used by tests and scripts)
from feab.kernel.solver import Upper
from feab.post import ModalResults

PHYSICS = "structural"
SETTINGS: dict[str, float | str | None] = {"modes": 10.0, "base_case": "", "include_preload": 1.0, "material_temperature": ""}
TEXT_SETTINGS = ("base_case", "material_temperature")
Results = ModalResults
REQUIRES_SUPPORT = False
CONSTRAINTS = True                          # bolts: T^T K T, T^T M T
HEX20 = True                                # a hex20 / wedge15 mesh is solved in CalculiX (`_hex`)
INPUTS = {"base_state": "static"}           # optional: the prestress
OPTIONAL_INPUTS = ("base_state",)
INHERIT_SUPPORTS = "base_state"
DENSE_LIMIT = 600
FREE_RETRIES = 2          # a free body whose modes fail the residual check is solved again with the larger shift (`_eigen.SHIFT_STEP`)


class ModalError(EigenError):
    pass


def attach(dm: DiscreteModel, inputs: dict) -> None:
    """The prestress of the optional link `base_state`: the base state of `buckling.attach`, its errors are ModalErrors.
    Temperature-dependent materials: the temperature of the base state, else the setting material_temperature (all parts at
    one temperature), else the constants with a warning (`_temperature`)."""
    buckling.attach(dm, inputs, ModalError)
    T = _temperature.setting(dm, ModalError)
    if T is not None:
        if "state_T" in dm.arrays:
            raise ModalError("the setting material_temperature and a base state with temperature-dependent materials: the "
                             "temperature comes from the base state (leave the setting empty)")
        _temperature.uniform(dm, T, "setting material_temperature")
        if _temperature.tables(dm) is not None:
            dm.arrays["state_T"] = np.full(len(dm.nodes), T)


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> ModalResults:
    s_ = {**SETTINGS, **dm.info.get("settings", {})}
    want = int(s_["modes"])
    if want < 1:
        raise ModalError("modes must be at least 1")
    if _hex.is_hex(dm):
        return _hex.solve_modal(dm, want, threads)
    t = {}
    t0 = time.perf_counter()
    st = Space.homogeneous(dm)
    indptr, indices, dK = st.indptr, st.indices, st.dK
    dM = st.consistent_mass()
    pre = buckling.prestress(dm, st)
    stressed = pre is not None and bool(np.any(pre[0]))   # a zero prestress leaves the plain analysis bit for bit
    if stressed:
        dK = dK + pre[0]                                   # stress stiffening (K + K_G)
    t["assembly"] = time.perf_counter() - t0
    nf = st.n
    K, M = Upper(nf, indptr, indices, dK), Upper(nf, indptr, indices, dM)
    if not (M.d > 0).all():
        raise ModalError("every material needs a density for natural frequencies")
    free_body = not dm.supported
    info: dict = {"requested_modes": want, "free_body": free_body}
    if pre is not None:
        info["prestress"] = {**dm.info.get("base_state", {}), **pre[1]}
    t0 = time.perf_counter()
    # a compression prestress brings K + K_G near singular: the larger shift keeps the factor well conditioned
    # (measured: at 98-99 % of the critical load the 1e-9 shift lost the Sturm count, 1e-6 keeps it)
    modes = _eigen.modal_modes(K, M, nf, indptr, indices, dK, dM, want, free_body=free_body, stressed=stressed,
                               rigid_motions=st.rigid_motions(),
                               retries=FREE_RETRIES, dense_limit=DENSE_LIMIT, budget_gb=budget_gb, threads=threads)
    lam, vecs, rigid, plan = modes.lam, modes.vecs, modes.rigid, modes.plan
    info.update(modes.info)
    t["eigen"] = time.perf_counter() - t0
    freq = np.sqrt(np.maximum(lam, 0.0)) / (2 * np.pi)
    Rf = st.rigid_motions()
    MR = M @ Rf
    gamma = vecs.T @ MR                                     # (k, 6)
    total = np.einsum("ij,ij->j", Rf, MR)
    n = len(dm.nodes)
    shapes = st.expand(vecs, offsets=False)
    if st.constrained:
        info["bolt_mass_t"] = float(sum(m.get("mass_t", 0.0) for m in dm.info.get("constraints", {}).get("beams", [])))
    info.update({"dof": int(dm.ndof), "free_dof": int(nf), "plan": plan, "rigid_modes": int(rigid.sum()),
                 "times_s": {a: round(b, 3) for a, b in t.items()}, **dm.info})
    base = {k: v for k in buckling.STATE if (v := dm.arrays.get(k)) is not None} if stressed else {}
    return ModalResults(freq, lam, shapes.reshape(n, 3, -1), gamma, gamma ** 2, total, rigid, info, dm.arrays.get("state_T"),
                        prestress=base)

