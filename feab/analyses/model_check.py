"""Model checks of a solid model (NASA-STD-5002B, 4.9.3.1 [LAR 69], plus two industry checks): one run, one table.

Every check gives a value, a limit, a status (pass | fail | warning | not_applicable), the reference and an explanation:
1. mass properties: mass, centre of gravity, inertia tensor about the CG and the origin (rigid mass matrix R^T M R of the
   consistent mass of ALL DOFs), cross-checked by the nodal masses of the 4-point rule; optional target mass / CG.
2. free-free modes: the 6 lowest modes of the UNCONSTRAINED model (supports ignored) must be rigid-body modes below
   1e-4 Hz, with a clear gap to the first elastic mode. The rigid frequencies are the Ritz values of K on the computed
   rigid subspace. In float64 they cannot be below the rounding floor of the stored K (bounded by
   eps |r|^T |K| |r| / r^T M r); where that floor is above 1e-4 Hz the limit is raised to it and the status is a warning.
3. strain energy: 0.5 r^T K r of the six unit rigid motions (translations, rotations about the CG) of the unconstrained K;
   limit 1e-10 x max K_ii x max |r|^2 and max |K r| <= 1e-10 x max K_ii x max |r| (MSC Nastran GROUNDCHECK convention).
4. unit 1 g (only with supports): statics under 1 g in X, Y, Z with the supports; sum of reactions = weight to 1e-6.
5. modal basis (optional link "basis"): cumulative effective mass per direction against the 90 % goal, and the highest
   mode against 1.5 x the cutoff frequency of the load analysis (setting `cutoff_Hz`).
6. grid point singularities: DOFs of the unconstrained K with a zero diagonal (no element stiffness).

Extra stiffness blocks of the discrete model (springs, connectors) in `arrays["stiffness_conn"]` (k, d) DOFs and
`arrays["stiffness_blocks"]` (k, d, d) are added to K; that is how a grounding element shows in checks 2 and 3.

Bolts (FE bolt): every check runs on the reduced unknowns of the constraint elimination (`_space.Space`): K = T^T K T with
the bolt beams, M = T^T M T + the bolt shank mass, the rigid motions mapped through T. The mass properties add the bolt
mass with the head, nut and washers (cross-check: the bolt mass at its centre of gravity); the 1 g check loads it too.
"""
from __future__ import annotations

import time

import numpy as np

from feab.analyses import _eigen
from feab.analyses._eigen import EigenError
from feab.analyses._space import Space
from feab.discrete import DiscreteModel
from feab.kernel import integrate
from feab.kernel.assembly import add_blocks
from feab.kernel.recovery import recover
from feab.kernel.solver import Factorization, SolverError, Upper, add_warnings
from feab.post import ModelCheckResults

PHYSICS = "structural"
SETTINGS: dict[str, float | None] = {"free_modes": 4.0, "target_mass": 0.0, "mass_tol": 0.01, "target_cg_x": 0.0,
                                     "target_cg_y": 0.0, "target_cg_z": 0.0, "cg_tol": 0.0, "cutoff_Hz": 0.0}
Results = ModelCheckResults
REQUIRES_SUPPORT = False
CONSTRAINTS = True                          # bolts: the checks run on the reduced unknowns
INPUTS = {"basis": "modal"}
OPTIONAL_INPUTS = ("basis",)

G = 9810.0                 # mm/s^2
RIGID_LIMIT_HZ = 1e-4      # NASA-STD-5002B 4.9.3.1 a
GAP_RATIO = 1e3            # first elastic mode >= GAP_RATIO x the applied rigid limit (FEAB convention)
ENERGY_TOL = 1e-10         # MSC Nastran GROUNDCHECK default: 1e-10 x the largest diagonal stiffness
GRAVITY_TOL = 1e-6         # sum of reactions = weight
MASS_GOAL, MASS_TYPICAL = 0.90, 0.80    # NASA-STD-5002B 4.9.1.2 explanatory text
CUTOFF_FACTOR = 1.5        # NASA-STD-5002B 4.4.2.2 [LAR 26]
SINGULAR_REL = 1e-12       # K_ii below SINGULAR_REL x max K_ii = no stiffness
DENSE_LIMIT = 600
SHIFT_REL = 1e-6           # shift of the free body, as `modal`
DIRS = ("x", "y", "z")

REF = {
    "mass": "NASA-STD-5002B 4.9.3.1 [LAR 69] b: \"Mass Properties Check: (1) Compute the rigid-body mass properties at the CG "
            "for the modeled configuration. (2) Compare output to those specified in the appropriate vehicle's mass property report.\"",
    "free": "NASA-STD-5002B 4.9.3.1 [LAR 69] a: \"Free-Free Mode Check: Demonstrate modal frequencies of the unconstrained system "
            "in applicable rigid-body modes with frequencies less than 1.0E-4 Hz.\"",
    "energy": "NASA-STD-5002B 4.9.3.1 [LAR 69] c: \"Strain-Energy Check: Subject the unconstrained model to an enforced unit, "
              "rigid-body displacement for all six DOFs independently. Strain energies should be negligible or zero.\" "
              "Limit: MSC Nastran GROUNDCHECK default (1e-10 x the largest diagonal stiffness), not a NASA value.",
    "gravity": "Industry practice, not in NASA-STD-5002B: unit gravity in 3 axes, sum of the reactions = weight "
               "(ATA Engineering, FEA model checking procedures; Nastran GRAV + SPCFORCE against the GRDPNT weight).",
    "eff_mass": "NASA-STD-5002B 4.9.1.2 [LAR 51], explanatory text: \"For typical payload/spacecraft, these modal effective mass "
                "totals are often above 80 percent, with a goal of being greater than 90 percent.\" (a goal, not a requirement)",
    "cutoff": "NASA-STD-5002B 4.4.2.2 [LAR 26]: \"Subsystem resonances and overall spacecraft and payload system modes shall be "
              "modeled up to a model upper bound frequency of at least 1.5 times the cutoff frequency of the load analysis, "
              "assuming fixed boundary condition at its mounting interface.\"",
    "singular": "NASA-STD-5002B 4.9.3.1 [LAR 69] d: \"Grid Point Singularities Check: Explain all grid point singularities.\"",
}


class ModelCheckError(ValueError):
    pass


def attach(dm: DiscreteModel, inputs: dict) -> None:
    """Copy what the checks need of a linked modal basis into the discrete model (small, JSON)."""
    basis = inputs.get("basis")
    if basis is None:
        return
    if not hasattr(basis, "effective_mass"):
        raise ModelCheckError("the 'basis' link must point to a modal analysis")
    if basis.shapes.shape[0] != len(dm.nodes):
        raise ModelCheckError("the modal basis belongs to another mesh")
    rigid = np.asarray(basis.rigid, bool)
    sturm = basis.info.get("sturm")
    dm.info["check_basis"] = {
        "modes": int((~rigid).sum()), "rigid_modes": int(rigid.sum()),
        "f_max_Hz": float(np.max(basis.frequencies[~rigid])) if (~rigid).any() else 0.0,
        "total_mass": [float(x) for x in basis.total_mass[:3]],
        "effective_mass": [float(x) for x in np.asarray(basis.effective_mass)[~rigid, :3].sum(axis=0)],
        "complete": bool(sturm.get("complete", True)) if isinstance(sturm, dict) else True}


def _row(cid, name, status, value, limit, ref, explanation, **extra) -> dict:
    return {"id": cid, "name": name, "status": status, "value": value, "limit": limit, "reference": REF[ref],
            "explanation": explanation, **extra}


def stiffness(dm: DiscreteModel, fixed: np.ndarray) -> Space:
    """K with the given constrained DOFs: the tet10 elements (+ the bolts, reduced) + the extra blocks."""
    st = Space.homogeneous(dm, fixed)
    conn, blocks = dm.arrays.get("stiffness_conn"), dm.arrays.get("stiffness_blocks")
    if conn is not None and len(conn):
        conn = np.asarray(conn, np.int64)
        if conn.max() >= dm.ndof or conn.min() < 0:
            raise ModelCheckError("an extra stiffness block names a DOF outside the model")
        if st.constrained and ((st.free[conn] < 0) & ~fixed[conn]).any():
            raise ModelCheckError("an extra stiffness block names a DOF of a rigid bolt face (a dependent DOF)")
        st.dK = st.dK.copy()                                      # the assembled matrix may be shared (`feab.kernel.cache`): read-only
        add_blocks(conn, np.asarray(blocks, float), st.free, np.zeros(len(st.free)), st.indptr, st.indices, st.dK,
                   np.zeros(st.n))
    return st


def _bolts(dm: DiscreteModel) -> list[dict]:
    return dm.info.get("constraints", {}).get("beams", [])


def _extra_forces(dm: DiscreteModel, U: np.ndarray) -> np.ndarray:
    """Forces K_extra U (3n, nc) of the extra blocks."""
    F = np.zeros_like(U)
    conn, blocks = dm.arrays.get("stiffness_conn"), dm.arrays.get("stiffness_blocks")
    if conn is not None and len(conn):
        conn = np.asarray(conn, np.int64)
        f = np.einsum("eij,ejc->eic", np.asarray(blocks, float), U[conn])
        np.add.at(F, conn.ravel(), f.reshape(-1, U.shape[1]))
    return F


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> ModelCheckResults:
    s = {**SETTINGS, **dm.info.get("settings", {})}
    t: dict[str, float] = {}
    rows: list[dict] = []
    info: dict = {"dof": int(dm.ndof), **dm.info}
    nd, n = dm.ndof, len(dm.nodes)

    # unconstrained K and the consistent mass of all DOFs, on one pattern
    t0 = time.perf_counter()
    st0 = stiffness(dm, np.zeros(nd, bool))
    nr, ip, ix, dK = st0.n, st0.indptr, st0.indices, st0.dK
    dM = st0.consistent_mass()
    K, M = Upper(nr, ip, ix, dK), Upper(nr, ip, ix, dM)
    t["assembly"] = time.perf_counter() - t0

    # 1. mass properties
    R0 = st0.rigid_motions()
    MR = R0.T @ (M @ R0)
    MR = 0.5 * (MR + MR.T)
    m3 = np.diag(MR)[:3]
    mass = float(m3.mean())
    nodal = integrate.body_force(dm.nodes, dm.tets, dm.density, np.ones(3)).reshape(n, 3)[:, 0]
    bolts = _bolts(dm)
    m_b = np.array([float(b.get("mass_t", 0.0)) for b in bolts])
    x_b = np.array([b.get("cg_mm") or 0.5 * (np.asarray(b["head_point"]) + np.asarray(b["nut_point"]))
                    for b in bolts], float).reshape(-1, 3)        # CG of shank + head + nut + washers
    mass_int = float(nodal.sum() + m_b.sum())
    mass_ok = mass > 0
    cg = np.array([MR[1, 5], MR[2, 3], MR[0, 4]]) / mass if mass_ok else np.zeros(3)
    cg_int = (nodal @ dm.nodes + m_b @ x_b) / mass_int if mass_int > 0 else np.zeros(3)
    J_o = MR[3:, 3:].copy()
    J_cg = J_o - mass * (float(cg @ cg) * np.eye(3) - np.outer(cg, cg))
    principal = np.linalg.eigvalsh(J_cg)
    consist = max(abs(mass - mass_int) / max(mass, 1e-300), float(np.abs(cg - cg_int).max()) / max(float(np.abs(dm.nodes).max()), 1e-300),
                  float(np.ptp(m3)) / max(mass, 1e-300))
    mprops = {"mass_t": mass, "mass_xyz_t": [float(x) for x in m3], "mass_element_integration_t": mass_int,
              "cg_mm": [float(x) for x in cg], "cg_element_integration_mm": [float(x) for x in cg_int],
              "inertia_cg_t_mm2": J_cg.tolist(), "inertia_origin_t_mm2": J_o.tolist(),
              "principal_inertia_cg_t_mm2": [float(x) for x in principal], "weight_N": mass * G,
              "rigid_mass_matrix_origin": MR.tolist()}
    if st0.constrained:
        mprops["bolt_mass_t"] = float(m_b.sum())
    if not mass_ok:
        rows.append(_row("mass", "Mass properties", "fail", mass, "> 0", "mass", "The model has no mass: every material needs a density."))
    elif consist > 1e-9:
        rows.append(_row("mass", "Mass properties", "fail", consist, 1e-9, "mass",
                         "The mass matrix and the element integration disagree (or the three translational masses differ)."))
    else:
        rows.append(_row("mass", "Mass properties", "pass", mass, None, "mass",
                         f"Mass {mass:.6g} t, CG ({cg[0]:.6g}, {cg[1]:.6g}, {cg[2]:.6g}) mm; the rigid mass matrix R^T M R and "
                         f"the nodal masses of the element integration agree to {consist:.1e}.", consistency=consist))
    tm = float(s["target_mass"])
    if tm > 0:
        dev = abs(mass - tm) / tm
        rows.append(_row("target_mass", "Mass against the target", "pass" if dev <= s["mass_tol"] else "fail", dev, float(s["mass_tol"]),
                         "mass", f"Mass {mass:.6g} t against the target {tm:.6g} t (relative deviation; tolerance = setting mass_tol)."))
    if s["cg_tol"] > 0:
        tc = np.array([s["target_cg_x"], s["target_cg_y"], s["target_cg_z"]], float)
        dev = float(np.linalg.norm(cg - tc))
        rows.append(_row("target_cg", "CG against the target", "pass" if dev <= s["cg_tol"] else "fail", dev, float(s["cg_tol"]), "mass",
                         f"Distance of the CG from the target ({tc[0]:.6g}, {tc[1]:.6g}, {tc[2]:.6g}) mm; tolerance = setting cg_tol."))

    # 6. grid point singularities (diagonal of the unconstrained K)
    dmax = float(np.abs(K.d).max(initial=0.0))
    sing = np.flatnonzero(np.abs(K.d) <= SINGULAR_REL * max(dmax, 1e-300))
    if len(sing):
        dof = np.flatnonzero(st0.free >= 0)[sing]           # unknown -> DOF (mesh, or extended with the bolt nodes)
        rows.append(_row("singularities", "Grid point singularities", "warning", int(len(sing)), 0, "singular",
                         f"{len(sing)} DOF(s) have no stiffness (first: {st0.dof_name(int(sing[0]))}); "
                         "they must be explained (nodes outside every element?).", dofs=[int(x) for x in dof[:20]]))
    else:
        rows.append(_row("singularities", "Grid point singularities", "pass", 0, 0, "singular",
                         "Every DOF has element stiffness (no zero diagonal in the unconstrained K)."))

    # 3. strain energy of the unit rigid motions about the CG
    Rc = st0.rigid_motions(cg)
    KR = K @ Rc
    energy = 0.5 * np.einsum("ij,ij->j", Rc, KR)
    rmax = np.abs(Rc).max(axis=0)
    e_lim = ENERGY_TOL * dmax * rmax ** 2
    f_rel = np.abs(KR).max(axis=0) / np.maximum(dmax * rmax, 1e-300)
    bad = (np.abs(energy) > e_lim) | (f_rel > ENERGY_TOL)
    names = ("tx", "ty", "tz", "rx", "ry", "rz")
    rows.append(_row("strain_energy", "Strain energy of unit rigid motions", "fail" if bad.any() else "pass",
                     {k: float(v) for k, v in zip(names, energy)}, {k: float(v) for k, v in zip(names, e_lim)}, "energy",
                     ("Grounded: the unconstrained model stores energy under the rigid motion(s) "
                      f"{', '.join(np.asarray(names)[bad])}." if bad.any() else
                      "0.5 r^T K r [N mm] of unit translations (1 mm) and rotations (1 rad about the CG) is at the rounding "
                      f"level; largest |K r| / (max K_ii max |r|) = {f_rel.max():.1e}."),
                     force_ratio={k: float(v) for k, v in zip(names, f_rel)}))

    # 2. free-free modes
    t0 = time.perf_counter()
    nfree = int(max(1, s["free_modes"]))
    free_f = np.zeros(0)
    if not (M.d > 0).all():
        rows.append(_row("free_free", "Free-free modes", "fail", None, RIGID_LIMIT_HZ, "free",
                         "Natural frequencies need a density on every element."))
    else:
        try:
            free_f, rigid_f, floor_f, finfo = _free_free(nr, ip, ix, dK, dM, K, M, Rc, 6 + nfree, budget_gb, threads)
            info["free_free"] = finfo
            limit = max(RIGID_LIMIT_HZ, floor_f)
            n_below = int(np.sum(np.abs(free_f) < limit))
            f7 = float(free_f[6]) if len(free_f) > 6 else float("nan")
            worst = float(np.abs(rigid_f).max())
            gap_ok = len(free_f) > 6 and f7 >= GAP_RATIO * limit
            value = {"rigid_Hz": [float(x) for x in rigid_f], "first_elastic_Hz": f7, "rounding_floor_Hz": floor_f}
            if n_below != 6 or not gap_ok:
                status = "fail"
                expl = (f"{n_below} mode(s) are below {limit:.1e} Hz (6 expected), the first elastic mode is {f7:.4g} Hz: "
                        + ("a mechanism (an unconnected part or node) or a missing stiffness." if n_below > 6 else
                           "the unconstrained model is grounded (a rigid motion stores energy)." if n_below < 6 else
                           f"no clear gap (first elastic mode below {GAP_RATIO:.0e} x the limit)."))
            elif worst < RIGID_LIMIT_HZ:
                status, expl = "pass", (f"6 rigid-body modes, the largest {worst:.1e} Hz < 1e-4 Hz; first elastic mode {f7:.4g} Hz.")
            else:
                status = "warning"
                expl = (f"6 rigid-body modes at the float64 rounding floor of this mesh ({floor_f:.1e} Hz > 1e-4 Hz), the largest "
                        f"{worst:.1e} Hz; 1e-4 Hz cannot be demonstrated in double precision for this mesh (stiff, fine "
                        f"elements). The strain-energy check shows that the model is not grounded. First elastic mode {f7:.4g} Hz.")
            rows.append(_row("free_free", "Free-free modes", status, value, limit, "free", expl))
        except (EigenError, SolverError) as e:
            rows.append(_row("free_free", "Free-free modes", "fail", None, RIGID_LIMIT_HZ, "free", f"The free-free modes failed: {e}"))
    t["free_free"] = time.perf_counter() - t0

    # 4. unit 1 g with the supports
    t0 = time.perf_counter()
    U1g = np.zeros((n, 3, 0))
    gwarn: list[str] = []                                  # solver warnings of the 1 g factorization
    if not dm.fixed.any():
        rows.append(_row("gravity", "Unit 1 g reactions", "not_applicable", None, GRAVITY_TOL, "gravity",
                         "The analysis has no supports: the unit gravity check needs the supported model."))
    else:
        try:
            U1g, grow = _gravity(dm, mass, budget_gb, threads, gwarn)
            rows.append(grow)
        except SolverError as e:
            rows.append(_row("gravity", "Unit 1 g reactions", "fail", None, GRAVITY_TOL, "gravity",
                             f"The supported model cannot be solved under 1 g: {e}"))
    t["gravity"] = time.perf_counter() - t0

    # 5. modal basis
    rows += _basis_rows(dm.info.get("check_basis"), float(s["cutoff_Hz"]))

    info["times_s"] = {k: round(v, 3) for k, v in t.items()}
    info["warnings"] = [*(dm.info.get("warnings") or []),
                        *(f"{r['name']}: {r['status']} - {r['explanation']}" for r in rows if r["status"] in ("fail", "warning"))]
    add_warnings(info, "free-free", info.get("free_free", {}).get("warnings"))
    add_warnings(info, "1 g stiffness factor", gwarn)
    return ModelCheckResults(rows, mprops, np.asarray(free_f, float), U1g, info)


def _free_free(nd, ip, ix, dK, dM, K, M, Rc, k, budget_gb, threads):
    """Lowest k modes of the unconstrained pencil; rigid frequencies = Ritz values on the 6 lowest vectors; rounding floor."""
    ratio = K.d / M.d
    lam, V, einfo, plan = _eigen.lowest(nd, ip, ix, dK, dM, k, shift=SHIFT_REL * float(ratio.min()), scale=float(ratio.max()),
                                        dense_limit=DENSE_LIMIT, budget_gb=budget_gb, threads=threads)
    import scipy.linalg as la
    V6 = V[:, :6]
    mu = la.eigh(V6.T @ (K @ V6), V6.T @ (M @ V6), eigvals_only=True)
    rigid_f = np.sign(mu) * np.sqrt(np.abs(mu)) / (2 * np.pi)
    f = np.sign(lam) * np.sqrt(np.abs(lam)) / (2 * np.pi)
    f[:6] = rigid_f
    Ka = Upper(nd, ip, ix, np.abs(dK))
    A = np.abs(Rc)
    floor_lam = np.finfo(float).eps * np.einsum("ij,ij->j", A, Ka @ A) / np.einsum("ij,ij->j", Rc, M @ Rc)
    floor_f = float(np.sqrt(floor_lam.max()) / (2 * np.pi))
    return f, rigid_f, floor_f, {**einfo, "plan": plan}


def _gravity(dm: DiscreteModel, mass: float, budget_gb, threads, warns: list[str] | None = None):
    n = len(dm.nodes)
    st = stiffness(dm, dm.fixed)
    F = np.stack([integrate.body_force(dm.nodes, dm.tets, dm.density, G * np.eye(3)[d]) for d in range(3)], axis=1)
    applied = F.reshape(n, 3, 3).sum(axis=0)                 # (component, direction)
    if st.constrained:
        B = st.sysm.rhs(F, homogeneous=True)
        con = st.sysm.con
        for dofs, Mb in zip(con.beam_dofs, con.beam_m):      # 1 g on the bolt shank mass: M_b times the translation
            tr = np.zeros((12, 3))
            tr[0:3] = tr[6:9] = G * np.eye(3)
            fb = Mb @ tr
            B[st.free[dofs]] += fb
            applied += fb[0:3] + fb[6:9]
    else:
        B = F[st.free >= 0]
    fac = Factorization(st.n, st.indptr, st.indices, st.dK, budget_gb=budget_gb, precision="float64", threads=threads, nrhs=3)
    X, _ = fac.solve(B)
    if warns is not None:
        warns += fac.warnings
    fac.release()
    U = st.expand(X, offsets=False)
    _, Fint = recover(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, U)
    Fint += _extra_forces(dm, U)
    R = Fint - F
    W = mass * G
    sums, devs, umax = [], [], []
    for d in range(3):
        r = np.zeros(3)
        np.add.at(r, np.flatnonzero(dm.fixed) % 3, R[dm.fixed, d])
        sums.append(r)
        devs.append(float(np.linalg.norm(r + applied[:, d]) / max(W, 1e-300)))
        umax.append(float(np.linalg.norm(U[:, d].reshape(n, 3), axis=1).max()))
    worst = max(devs)
    ok = worst <= GRAVITY_TOL and W > 0
    value = {"reaction_sum_N": {DIRS[d]: [float(x) for x in sums[d]] for d in range(3)}, "weight_N": W,
             "relative_deviation": {DIRS[d]: devs[d] for d in range(3)}, "max_displacement_mm": {DIRS[d]: umax[d] for d in range(3)}}
    expl = (f"Under 1 g in X, Y, Z the sums of the reactions equal the weight {W:.6g} N to {worst:.1e}; max displacement "
            f"{umax[0]:.3g} / {umax[1]:.3g} / {umax[2]:.3g} mm." if ok else
            f"The reactions under 1 g do not balance the weight {W:.6g} N (deviation {worst:.1e}).")
    return U.reshape(n, 3, 3), _row("gravity", "Unit 1 g reactions", "pass" if ok else "fail", value, GRAVITY_TOL, "gravity", expl)


def _basis_rows(b: dict | None, cutoff: float) -> list[dict]:
    if b is None:
        rows = [_row("effective_mass", "Effective mass of the modal basis", "not_applicable", None, MASS_GOAL, "eff_mass",
                     "No modal analysis is linked (link role 'basis').")]
        if cutoff > 0:
            rows.append(_row("cutoff", "Modal frequency range", "not_applicable", None, CUTOFF_FACTOR * cutoff, "cutoff",
                             "No modal analysis is linked (link role 'basis')."))
        return rows
    rows = []
    tot = np.asarray(b["total_mass"], float)
    eff = np.asarray(b["effective_mass"], float)
    ratio = {DIRS[d]: float(eff[d] / tot[d]) if tot[d] > 0 else 0.0 for d in range(3)}
    low = [d for d, v in ratio.items() if v < MASS_GOAL]
    pct = ", ".join(f"{d} {100 * v:.1f} %" for d, v in ratio.items())
    if b["rigid_modes"]:
        status, expl = "warning", (f"The basis is free-free ({b['rigid_modes']} rigid modes): the effective-mass measure applies to a "
                                    f"fixed-base basis. Elastic modes: {pct}.")
    elif low:
        status = "warning"
        expl = (f"Cumulative effective mass of {b['modes']} modes: {pct}. Below the 90 % goal in {', '.join(low)}"
                + (" and below the typical 80 %" if any(ratio[d] < MASS_TYPICAL for d in low) else "")
                + " (a goal, not a requirement; small stiff structures can have much less).")
    else:
        status, expl = "pass", f"Cumulative effective mass of {b['modes']} modes: {pct} (goal 90 %)."
    if not b.get("complete", True):
        status, expl = "warning", expl + " The modal analysis did not prove its modes complete."
    rows.append(_row("effective_mass", "Effective mass of the modal basis", status, ratio, MASS_GOAL, "eff_mass", expl))
    if cutoff > 0:
        need = CUTOFF_FACTOR * cutoff
        ok = b["f_max_Hz"] >= need
        rows.append(_row("cutoff", "Modal frequency range", "pass" if ok else "fail", b["f_max_Hz"], need, "cutoff",
                         f"Highest elastic mode of the basis {b['f_max_Hz']:.4g} Hz against 1.5 x the cutoff {cutoff:.4g} Hz = "
                         f"{need:.4g} Hz" + ("." if ok else ": ask for more modes.")
                         + ("" if not b["rigid_modes"] else " The standard assumes a fixed base; this basis is free-free.")))
    return rows
