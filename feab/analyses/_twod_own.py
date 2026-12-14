"""Own solver of the 2D sections (twod_static / twod_modal with the setting `solver` feab, the default): six-node
triangles in the x-y plane on the DiscreteModel of `_twod.build`, the same elements as CAX6 / CPS6 / CPE6 of CalculiX.

- Plane stress and plane strain: u = (u_x, u_y), strains (eps_x, eps_y, gamma_xy), D of plane stress or plane strain,
  times the thickness t. Axisymmetric (x = r, y = the axis): strains (eps_r, eps_z, eps_theta = u_r / r, gamma_rz), the
  4 x 4 D of the axisymmetric solid, times 2 pi r. Forces and reactions are totals over the thickness or the whole
  circumference (as the loads of the 2D features).
- Integration: Dunavant degree 4 (6 points; `_twod.G6`) on the straight or curved tri6, stiffness, consistent mass and the
  thermal forces f = int B^T D eps_th (eps_th = alpha dT in every normal direction; plane strain with the restrained
  eps_z, plane stress free through the thickness) of the heated elements.
- Stresses at the nodes: the strains of every element at its six nodes, the mean over the elements at a node, output
  as xx yy zz xy xz yz (axisymmetric sigma_r, sigma_z, sigma_theta, tau_rz as CalculiX; plane strain sigma_z =
  nu (sigma_x + sigma_y) - E alpha dT, plane stress 0). At a node on the axis eps_theta = du_r / dr (the limit).
- Reactions = K u - F at the held DOFs, per support; checks: the residual of the free DOFs and the force (and in the
  plane the moment) balance. Modal: the eigen driver of the kernel; a free body has 3 rigid modes in the plane, 1 axial
  axisymmetric (reported as frequency 0); participation and effective masses in x, y and about z (axisymmetric: y).
"""
from __future__ import annotations

import time

import numpy as np
import scipy.sparse as sp

from feab.analyses._twod import G6, tri6_shape
from feab.backends import elastic_constants
from feab.discrete import DiscretizationError
from feab.kernel.recovery import von_mises

NODE_NAT = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]])   # tri6 nodes (xi, eta)


def _materials(dm):
    """Per element: E, nu, rho, alpha and whether it is heated."""
    mat = dm.arrays["twod_mat"]
    En = np.array([elastic_constants(C)[0] for C in dm.Ctab])
    nun = np.array([elastic_constants(C)[1] for C in dm.Ctab])
    from feab.backends.calculix.twod import heated
    return En[mat], nun[mat], dm.arrays["twod_mat_rho"][mat], dm.arrays["twod_mat_alpha"][mat], heated(dm)


def _D(kind: str, E: np.ndarray, nu: np.ndarray) -> np.ndarray:
    """(m, k, k) elasticity of the strains of the kind (k = 3 plane, 4 axisymmetric: r z theta rz)."""
    m = len(E)
    if kind == "plane_stress":
        D = np.zeros((m, 3, 3))
        f = E / (1 - nu ** 2)
        D[:, 0, 0] = D[:, 1, 1] = f
        D[:, 0, 1] = D[:, 1, 0] = f * nu
        D[:, 2, 2] = f * (1 - nu) / 2
        return D
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    k = 3 if kind == "plane_strain" else 4
    D = np.zeros((m, k, k))
    normal = [0, 1] if k == 3 else [0, 1, 2]
    for i in normal:
        for j in normal:
            D[:, i, j] = lam + (2 * mu if i == j else 0.0)
    D[:, k - 1, k - 1] = mu
    return D


def _B(kind: str, X: np.ndarray, xi: float, eta: float):
    """Strain matrix (m, k, 12) (DOFs u_x u_y of the six nodes), the weight w = det J x (2 pi r or 1) and N at (xi, eta)."""
    N, dN = tri6_shape(xi, eta)
    J = np.einsum("ai,kic->kac", dN, X)
    det = J[:, 0, 0] * J[:, 1, 1] - J[:, 0, 1] * J[:, 1, 0]
    inv = np.stack([np.stack([J[:, 1, 1], -J[:, 0, 1]], 1), np.stack([-J[:, 1, 0], J[:, 0, 0]], 1)], 1) / det[:, None, None]
    d = np.einsum("kca,ai->kci", inv, dN)                  # (m, 2, 6) dN/dx, dN/dy
    k = 4 if kind == "axisymmetric" else 3
    B = np.zeros((len(X), k, 12))
    B[:, 0, 0::2] = d[:, 0]
    B[:, 1, 1::2] = d[:, 1]
    B[:, k - 1, 0::2], B[:, k - 1, 1::2] = d[:, 1], d[:, 0]
    r = X[:, :, 0] @ N
    if kind == "axisymmetric":
        safe = np.where(r > 0, r, 1.0)
        B[:, 2, 0::2] = np.where((r > 0)[:, None], N[None, :] / safe[:, None], d[:, 0])   # on the axis: u_r / r -> du_r / dr
    return B, det, N, r


def _weight(kind: str, det, r, t):
    return det * (2 * np.pi * r if kind == "axisymmetric" else t)


def _thermal_strain(kind: str, nu, alpha, dT):
    """(m, k) the strain the free thermal expansion would give (plane stress: free through the thickness; plane strain:
    eps_z = 0 restrained, written as the in-plane strain of the same stress)."""
    a = alpha * dT
    if kind == "axisymmetric":
        return np.stack([a, a, a, 0 * a], 1)
    if kind == "plane_strain":
        return np.stack([(1 + nu) * a, (1 + nu) * a, 0 * a], 1)
    return np.stack([a, a, 0 * a], 1)


def system(dm, mass: bool = False):
    kind, t = dm.info["kind"], float(dm.info.get("thickness") or 1.0)
    tris = dm.arrays["twod_tris"]
    X = dm.nodes[tris][:, :, :2]
    E, nu, rho, alpha, hot = _materials(dm)
    D = _D(kind, E, nu)
    m = len(tris)
    Ke, Me = np.zeros((m, 12, 12)), np.zeros((m, 12, 12))
    fth = np.zeros((m, 12))                                # per unit dT
    for (xi, eta), wg in zip(*G6):
        B, det, N, r = _B(kind, X, xi, eta)
        w = wg * _weight(kind, det, r, t)
        Ke += w[:, None, None] * np.einsum("kai,kab,kbj->kij", B, D, B)
        eth = _thermal_strain(kind, nu, alpha, 1.0) * hot[:, None]
        fth += w[:, None] * np.einsum("kai,kab,kb->ki", B, D, eth)
        if mass:
            Nm = np.zeros((12, 2))
            Nm[0::2, 0] = Nm[1::2, 1] = N
            Me += (w * rho)[:, None, None] * (Nm @ Nm.T)[None]
    dofs = (3 * tris[:, :, None] + np.arange(2)).reshape(m, 12)
    n3 = 3 * len(dm.nodes)
    coo = lambda A: sp.coo_matrix((A.ravel(), (np.repeat(dofs, 12, 1).ravel(), np.tile(dofs, (1, 12)).ravel())),   # noqa: E731
                                  shape=(n3, n3)).tocsr()
    th = np.zeros(n3)
    np.add.at(th, dofs.ravel(), fth.ravel())
    return {"K": coo(Ke), "M": coo(Me) if mass else None, "f_thermal": th, "D": D, "dofs": dofs, "E": E, "nu": nu,
            "alpha": alpha, "hot": hot}


def _kept(dm):
    fixed = dm.fixed.copy()
    fixed[2::3] = True                                     # no z
    return fixed


def solve_static(dm, budget_gb=None):
    from feab.kernel.solver import Factorization, SolverError
    from feab.post import EquilibriumError, equilibrium_tol, StaticResults, support_reactions
    t0 = time.perf_counter()
    dT = dm.arrays["twod_dT"]
    if not len(dm.case_names) or not (np.abs(dm.F).any() or np.abs(dT).any()):
        raise DiscretizationError("twod_static needs a load case with a load or a temperature change")
    s = system(dm)
    K = s["K"]
    n, nc = len(dm.nodes), len(dm.case_names)
    F = dm.F + np.outer(s["f_thermal"], dT[:nc])
    fixed = _kept(dm)
    free = np.nonzero(~fixed)[0]
    up = np.where(dm.fixed, dm.g, 0.0)
    Kff = K[free][:, free].tocsr()
    U_ = sp.triu(Kff, format="csr")
    U_.sort_indices()
    try:
        fac = Factorization(len(free), U_.indptr, U_.indices, U_.data, budget_gb=budget_gb)
    except SolverError as e:
        raise EquilibriumError(f"the 2D model is a mechanism or a free body ({e}): hold it against the rigid motions "
                               "in its plane (axisymmetric: axially)") from None
    u = np.zeros((3 * n, nc)) + up[:, None]
    uf, sinfo = fac.solve(np.ascontiguousarray((F - (K @ u))[free]))
    u[free] = uf
    R = K @ u - F
    R[~dm.fixed] = 0.0
    R[2::3] = 0.0
    axi = dm.info["kind"] == "axisymmetric"
    if axi:                                              # radial reactions: a ring force balances itself (0, as CalculiX)
        R[0::3] = 0.0
    reactions, balance, glob = {}, {}, {}
    for k, name in enumerate(dm.case_names):
        reactions[name] = support_reactions(dm, R[:, k])
        G = (F[:, k] + R[:, k]).reshape(n, 3)[:, :2]
        scale = float(np.abs(F[:, k]).sum() + np.abs(R[:, k]).sum()) + 1e-300
        resid = float(np.abs((K @ u[:, k] - F[:, k])[free]).sum()) / scale
        fsum = G.sum(axis=0)
        x = dm.nodes[:, :2] - dm.nodes[:, :2].mean(axis=0)
        msum = float((x[:, 0] * G[:, 1] - x[:, 1] * G[:, 0]).sum())
        bal = abs(fsum[1]) if axi else max(np.linalg.norm(fsum), abs(msum) / dm.info["size"])
        balance[name] = float(max(resid, bal / scale))
        glob[name] = ({"axial_force_residual_N": float(fsum[1])} if axi else
                      {"force_residual_N": [float(c) for c in fsum], "moment_residual_Nmm": msum})
    if max(balance.values()) > equilibrium_tol(dm):
        raise EquilibriumError(f"equilibrium check failed: imbalance {max(balance.values()):.2e} (limit {equilibrium_tol(dm):.0e})")
    U = u.reshape(n, 3, nc)
    S = _stresses(dm, s, u, dT[:nc])
    info = {"backend": "feab", "solver": "own 2D solver (feab.analyses._twod_own)", "balance": glob, **dm.info, "solve": sinfo,
            "times_s": {"total": round(time.perf_counter() - t0, 3)},
            "note": "six-node triangles of the own kernel; reactions are totals over the whole circumference or thickness; "
                    "axisymmetric: the radial reactions are not given (0; a ring force balances itself)"}
    dTn = None
    if np.any(dT):
        hotn = np.zeros(n, bool)
        hotn[dm.arrays["twod_tris"][s["hot"]]] = True
        dTn = np.where(hotn[:, None], dT[None, :nc], 0.0)
    res = StaticResults(list(dm.case_names), U, S, von_mises(S), reactions, balance, info, dTn)
    return res.with_sides(stress_sides(dm, u, s))


def stress_sides(dm, u, s=None):
    """At the nodes shared by several parts: the nodal stresses averaged over the elements of each part alone
    (`feab.kernel.recovery.part_sides`); None without such a node. `u` (3n, nc), `s` = the `system` of the solve."""
    from feab.kernel.recovery import part_sides
    part = dm.arrays.get("twod_part")
    if part is None or len(np.unique(part)) < 2:
        return None
    s = system(dm) if s is None else s
    dT = dm.arrays["twod_dT"]
    return part_sides(dm.arrays["twod_tris"], part, len(dm.nodes), lambda sel: _stresses(dm, s, u, dT[:u.shape[1]], sel))


def _stresses(dm, s, u, dT, els=None):
    """(n, 6, nc) the nodal stresses, mean over the elements at a node (see the module text); `els` = only these
    elements (the per-part average at the nodes shared by parts)."""
    kind = dm.info["kind"]
    els = np.arange(len(dm.arrays["twod_tris"])) if els is None else np.asarray(els)
    tris = dm.arrays["twod_tris"][els]
    X = dm.nodes[tris][:, :, :2]
    n, nc = len(dm.nodes), u.shape[1]
    D, E, nu, alpha, hot = s["D"][els], s["E"][els], s["nu"][els], s["alpha"][els], s["hot"][els]
    dofs = s["dofs"][els]
    S = np.zeros((n, 6, nc))
    cnt = np.bincount(tris.ravel(), minlength=n).astype(float)
    for a, (xi, eta) in enumerate(NODE_NAT):
        B, _, _, _ = _B(kind, X, xi, eta)
        for k in range(nc):
            eps = np.einsum("mij,mj->mi", B, u[dofs, k])
            eth = _thermal_strain(kind, nu, alpha, dT[k]) * hot[:, None]
            sig = np.einsum("mij,mj->mi", D, eps - eth)
            out = np.zeros((len(tris), 6))
            if kind == "axisymmetric":
                out[:, [0, 1, 2, 3]] = sig                    # r z theta rz
            else:
                out[:, [0, 1, 3]] = sig
                if kind == "plane_strain":
                    out[:, 2] = nu * (sig[:, 0] + sig[:, 1]) - E * alpha * dT[k] * hot
            for c in range(6):
                S[:, c, k] += np.bincount(tris[:, a], out[:, c], minlength=n)
    return S / np.maximum(cnt, 1)[:, None, None]


def solve_modal(dm, budget_gb=None):
    from feab.analyses._eigen import check_residuals, lowest, residuals
    from feab.kernel.solver import Upper
    from feab.post import ModalResults
    t0 = time.perf_counter()
    want = int(dm.info.get("settings", {}).get("modes", 10))
    if want < 1:
        raise DiscretizationError("modes must be at least 1")
    if (dm.arrays["twod_mat_rho"][np.unique(dm.arrays["twod_mat"])] <= 0).any():
        raise DiscretizationError("every material needs a density for natural frequencies")
    s = system(dm, mass=True)
    axi = dm.info["kind"] == "axisymmetric"
    n_rigid = 0 if dm.info["user_support"] else (1 if axi else 3)
    fixed = _kept(dm)
    free = np.nonzero(~fixed)[0]
    Kf, Mf = s["K"][free][:, free], s["M"][free][:, free]
    from feab.analyses._mixed import _common_pattern
    nf = len(free)
    indptr, indices, (dK, dM) = _common_pattern(nf, (Kf, Mf))
    Kd, Md = Upper(nf, indptr, indices, dK), Upper(nf, indptr, indices, dM)
    ratio = Kd.d / Md.d
    shift = (1e-6 if n_rigid else 1e-9) * float(ratio.min())
    lam, vec, einfo, _ = lowest(nf, indptr, indices, dK, dM, want + n_rigid, shift=shift, scale=float(ratio.max()),
                                budget_gb=budget_gb)
    vec = vec / np.sqrt(np.einsum("ij,ij->j", vec, Md @ vec))
    rigid = np.zeros(len(lam), bool)
    if n_rigid:
        rigid[np.argsort(np.abs(lam))[:n_rigid]] = True
    max_res = check_residuals(residuals(Kd, Md, lam, vec), ~rigid)
    n = len(dm.nodes)
    full = np.zeros((3 * n, len(lam)))
    full[free] = vec
    shapes = full.reshape(n, 3, -1)
    rg = np.zeros((3 * n, 6))
    rg[0::3, 0], rg[1::3, 1] = 1.0, 1.0
    rg[0::3, 5], rg[1::3, 5] = -dm.nodes[:, 1], dm.nodes[:, 0]
    if axi:
        rg[:, [0, 5]] = 0.0
    rf = rg[free]
    gamma = vec.T @ (Md @ rf)
    total = np.einsum("ij,ij->j", rf, Md @ rf)
    lam = np.where(rigid, 0.0, lam)
    freq = np.sqrt(np.maximum(lam, 0.0)) / (2 * np.pi)
    info = {"backend": "feab", "solver": "own 2D solver (feab.analyses._twod_own)", "requested_modes": want,
            "rigid_modes": int(rigid.sum()), **dm.info, "eigen": einfo,
            "max_residual": max_res, "times_s": {"total": round(time.perf_counter() - t0, 3)},
            "note": "six-node triangles of the own kernel, consistent mass; shapes mass-normalized over the whole body "
                    "(axisymmetric: the whole circumference); axisymmetric: only the axial (y) direction has a meaning"}
    return ModalResults(freq, lam, shapes, gamma, gamma ** 2, total, rigid, info)
