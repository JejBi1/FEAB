"""Shared part of `twod_static` and `twod_modal`: the 2D DiscreteModel (tri6 in the global x-y plane, CAX6 / CPS6 /
CPE6 of CalculiX) made from the surface mesh of planar parts, the context of the 2D features (`feab_plugins/twod.py`)
and the CalculiX solutions.

Geometry convention: the parts are planar faces of the STEP in the global x-y plane (z = 0). Axisymmetric: x = radius
r >= 0, y = the axis of symmetry (the r-z half-section); the nodes on the axis (x = 0) are held radially. Plane stress
and plane strain: the section of the part, the setting `thickness` [mm] is the thickness (out of the plane). All loads
and reactions are totals: over the whole circumference (axisymmetric) or over the whole thickness (plane).
Selections: as for the shells (`_shell.ShellContext.nodes`), a support and an edge load take the NODES of the selection
rule by rule (a plane through an edge of the section picks the edge) and the nodes of its geometry curves; an edge load
acts on the boundary edges of the mesh whose three nodes are all in the selection, or with curves (`edges`, the curve
numbers of the viewer) on the segments of those curves: a curved edge alone.
"""
from __future__ import annotations

import time

import numpy as np

from feab.analyses import _shell, _temperature
from feab.backends.calculix import frd, twod as cct
from feab.backends.calculix.deck import elastic_constants
from feab.discrete import DiscreteModel, DiscretizationError, part_materials
from feab.kernel.elements import iso_C
from feab.kernel.recovery import von_mises
from feab.post import EquilibriumError, equilibrium_tol, StaticResults, support_reactions

PHYSICS = "twod"
KINDS = ("axisymmetric", "plane_stress", "plane_strain")
AXIS = "axis (r = 0)"           # label of the radial hold of the axis nodes
PLANE_TOL = 1e-9                # |z| and the axis distance, relative to the size of the model
G6 = (np.array([[0.445948490915965, 0.445948490915965], [0.108103018168070, 0.445948490915965],
                [0.445948490915965, 0.108103018168070], [0.091576213509771, 0.091576213509771],
                [0.816847572980459, 0.091576213509771], [0.091576213509771, 0.816847572980459]]),
      np.array([0.223381589678011] * 3 + [0.109951743655322] * 3) / 2)     # Dunavant degree 4 on the unit triangle


def tri6_shape(xi: float, eta: float) -> tuple[np.ndarray, np.ndarray]:
    """Shape functions (6,) and their derivatives (2, 6) of tri6 (corners 0 1 2, mid-sides 01 12 20) at (xi, eta)."""
    a, b, c = 1 - xi - eta, xi, eta
    N = np.array([a * (2 * a - 1), b * (2 * b - 1), c * (2 * c - 1), 4 * a * b, 4 * b * c, 4 * c * a])
    dN = np.array([[1 - 4 * a, 4 * b - 1, 0, 4 * (a - b), 4 * c, -4 * c],
                   [1 - 4 * a, 0, 4 * c - 1, -4 * b, 4 * b, 4 * (a - c)]])
    return N, dN


class TwodContext(_shell.SurfaceContext):
    """What a 2D feature may do when it is discretized (`apply_twod(ctx)`). Node selection as for the shells."""

    def __init__(self, project, mesh, n_cases: int, kind: str, thickness: float, tris: np.ndarray):
        super().__init__(project, mesh, n_cases, 3)
        self.kind, self.thickness, self.tris = kind, thickness, tris
        self.dT = np.zeros(max(n_cases, 1))
        self.rho = np.zeros(len(tris))             # filled by `build`
        self.heated: list[str] | None = None       # parts with the thermal strain (set by the first temperature load)

    def heat_parts(self, parts) -> None:
        """The parts a temperature load heats ([] = all); every temperature load of the analysis must name the same."""
        parts = sorted(parts or [])
        unknown = [p for p in parts if p not in self.mesh.part_names]
        if unknown:
            raise DiscretizationError(f"twod_temperature: unknown part(s) {unknown} (parts: {', '.join(self.mesh.part_names)})")
        if self.heated is not None and self.heated != parts:
            raise DiscretizationError("all the twod_temperature loads of an analysis must heat the same parts "
                                      f"({self.heated or 'all'} and {parts or 'all'})")
        self.heated = parts

    def weight(self, x: np.ndarray) -> np.ndarray:
        """Length out of the plane at the points x (..., 2): 2 pi r (axisymmetric) or the thickness."""
        return 2 * np.pi * x[..., 0] if self.kind == "axisymmetric" else np.full(x.shape[:-1], self.thickness)

    def fix(self, label: str, nodes: np.ndarray, dofs) -> None:
        """Hold the DOFs (0 = x, 1 = y) of nodes at 0; a DOF held before keeps its first owner."""
        if label not in self.labels:
            self.labels.append(label)
        for c in dofs:
            d = 3 * np.asarray(nodes) + c
            new = ~self.fixed[d]
            self.owner[d[new]] = self.labels.index(label)
            self.fixed[d] = True

    def add_load(self, f: np.ndarray) -> None:
        """Nodal forces (n, 3) of the current load case (totals over the circumference or the thickness)."""
        if self.case < 0:
            raise DiscretizationError("a load can only be added inside a load case")
        self.F[:, self.case] += np.asarray(f).ravel()

    def boundary_edges(self, selection: str) -> np.ndarray:
        """Boundary edges (start, middle, end; counterclockwise, so the outward normal is (dy, -dx)) of the selection:
        all three nodes in it, or the segments of its geometry curves (`edges`: one curved edge on its own)."""
        e = self.tris[:, np.array(_shell.TRI_EDGES)].reshape(-1, 3)
        _, inv, cnt = np.unique(np.sort(e, axis=1), axis=0, return_inverse=True, return_counts=True)
        e = e[(cnt[inv.ravel()] == 1) & self.curve_edge_mask(selection, e)]
        if not len(e):
            raise DiscretizationError(f"selection {selection!r}: no boundary edge of the 2D mesh has all its nodes in it")
        return e

    def edge_load(self, edges: np.ndarray, pressure: float = 0.0, traction=None) -> tuple[np.ndarray, float]:
        """Consistent nodal forces (n, 3) of a pressure (positive = against the outward normal) or of a traction vector
        on edges (3-point Gauss on the quadratic edge), and the edge measure sum of w ds (w = `weight`)."""
        X = self.mesh.nodes[edges][:, :, :2]
        f, measure = np.zeros((len(self.mesh.nodes), 3)), 0.0
        for s, wg in zip(*_shell.G3):
            N = np.array([s * (s - 1) / 2, 1 - s * s, s * (s + 1) / 2])
            dX = np.einsum("i,kic->kc", np.array([s - 0.5, -2 * s, s + 0.5]), X)
            w = wg * self.weight(np.einsum("i,kic->kc", N, X))
            q = -pressure * np.stack([dX[:, 1], -dX[:, 0]], axis=1)
            if traction is not None:
                q = q + np.linalg.norm(dX, axis=1)[:, None] * np.asarray(traction, float)[:2]
            measure += float((w * np.linalg.norm(dX, axis=1)).sum())
            for c in range(2):
                np.add.at(f[:, c], edges.ravel(), (N[None, :] * (w * q[:, c])[:, None]).ravel())
        return f, measure

    def body_load(self, density) -> np.ndarray:
        """Consistent nodal forces (n, 3) of a body force density(x (m, 2), element indices) -> (m, 2) per volume."""
        X = self.mesh.nodes[self.tris][:, :, :2]
        f = np.zeros((len(self.mesh.nodes), 3))
        for (xi, eta), wg in zip(*G6):
            N, dN = tri6_shape(xi, eta)
            J = np.einsum("ai,kic->kac", dN, X)
            x = np.einsum("i,kic->kc", N, X)
            w = wg * (J[:, 0, 0] * J[:, 1, 1] - J[:, 0, 1] * J[:, 1, 0]) * self.weight(x)
            q = density(x, np.arange(len(self.tris))) * w[:, None]
            for c in range(2):
                np.add.at(f[:, c], self.tris.ravel(), (N[None, :] * q[:, c][:, None]).ravel())
        return f


def _oriented(nodes: np.ndarray, tris: np.ndarray) -> np.ndarray:
    """tri6 elements with the corners counterclockwise seen from +z (as CalculiX needs)."""
    a, b, c = (nodes[tris[:, i], :2] for i in range(3))
    neg = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]) < 0
    out = tris.copy()
    out[neg] = tris[neg][:, [0, 2, 1, 5, 4, 3]]
    return out


def build(project, mesh, analysis, physics: str, inputs=None, settings=None, require_support: bool = True) -> DiscreteModel:
    """2D DiscreteModel of an analysis (the signature of `feab.discrete.build`)."""
    from feab import plugins
    plugins.load()
    s = dict(settings or {})
    kind, t = s.get("kind"), float(s.get("thickness") or 0.0)
    if kind not in KINDS:
        raise DiscretizationError(f"analysis {analysis.name!r}: setting kind must be one of {', '.join(KINDS)}")
    if len(mesh.tets) or not len(mesh.tris):
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}): 2D analyses need planar surface parts "
                                  "(faces without a solid) in the x-y plane; this geometry has solids. Solids, shells and "
                                  "2D sections are not mixed in one analysis")
    size = float(np.ptp(mesh.nodes, axis=0).max()) or 1.0
    if np.abs(mesh.nodes[:, 2]).max() > PLANE_TOL * size:
        raise DiscretizationError("2D analyses need the parts in the global x-y plane (z = 0); this geometry is not "
                                  "planar there (a shell geometry? use shell_static / shell_modal)")
    if kind == "axisymmetric" and mesh.nodes[:, 0].min() < -PLANE_TOL * size:
        raise DiscretizationError("axisymmetric: the section must lie at x = r >= 0 (y = the axis)")
    if kind != "axisymmetric" and not t > 0:
        raise DiscretizationError(f"{kind}: the setting thickness must be > 0")
    for f in [*analysis.supports, *analysis.connections, *(ld for c in analysis.cases for ld in c.loads), *analysis.probes]:
        if f.PHYSICS != "twod":
            raise DiscretizationError(f"{f.KIND!r} is a {f.PHYSICS} feature; analysis {analysis.name!r} is a 2D analysis "
                                      "(twod_support, twod_pressure, twod_force, twod_acceleration, twod_rotation, "
                                      "twod_temperature)")
    cases = analysis.cases or []
    tris = _oriented(mesh.nodes, mesh.tris)
    ctx = TwodContext(project, mesh, len(cases), kind, t, tris)
    mats, mat_of_part = part_materials(project, mesh.part_names, isotropic_elastic=True)
    mat = np.asarray(mat_of_part, np.int32)[mesh.tri_parts[:, 0]]
    mrho, malpha = np.array([m.rho for m in mats]), np.array([m.alpha for m in mats])
    ctx.rho = mrho[mat]
    for sup in analysis.supports:
        sup.apply_twod(ctx)
    user_held = ctx.fixed.any()
    if kind == "axisymmetric":
        on_axis = np.nonzero(mesh.nodes[:, 0] <= PLANE_TOL * size)[0]
        if len(on_axis):
            ctx.fix(AXIS, on_axis, (0,))
    for i, case in enumerate(cases):
        ctx.case = i
        for ld in case.loads:
            ld.apply_twod(ctx)
    if require_support and not user_held:
        raise DiscretizationError(f"analysis {analysis.name!r} has no support")
    heated = np.ones(len(tris), bool)               # elements with the thermal strain
    if ctx.heated:
        heated = np.isin(mesh.tri_parts[:, 0], [mesh.part_names.index(p) for p in ctx.heated])
    if np.any(ctx.dT) and (malpha[np.unique(mat[heated])] <= 0).any():
        raise DiscretizationError("a temperature change needs a thermal expansion coefficient (alpha) of every material"
                                  + (" of the heated parts" if ctx.heated else ""))
    vol = ctx.body_load(lambda x, e: np.ones((len(e), 2)))[:, 0].sum()
    mass = ctx.body_load(lambda x, e: np.stack([ctx.rho[e]] * 2, axis=1))[:, 0].sum()
    info = {"physics": PHYSICS, "type": analysis.type, "settings": s, "kind": kind, "mesh": mesh.summary(),
            "element": cct.ELEMENT[kind], "materials": [m.name for m in mats], "thickness": t if kind != "axisymmetric" else None,
            "volume_mm3": float(vol), "mass_t": float(mass), "user_support": bool(user_held), "size": size,
            "heated_parts": ctx.heated or "all",
            "stress_components": ("sigma_r, sigma_z (axial), sigma_theta (hoop), tau_rz, 0, 0" if kind == "axisymmetric"
                                  else "sigma_x, sigma_y, sigma_z, tau_xy, 0, 0")}
    sup = {lab: np.nonzero(ctx.owner == i)[0] for i, lab in enumerate(ctx.labels)}
    arrays = {"twod_tris": tris.astype(np.int64), "twod_mat": mat, "twod_mat_rho": mrho, "twod_mat_alpha": malpha,
              "twod_dT": ctx.dT[:max(len(cases), 1)], "twod_heated": heated,
              "twod_part": np.asarray(mesh.tri_parts[:, 0], np.int32)}
    dm = DiscreteModel(mesh.nodes, np.zeros((0, 10), np.int64), np.zeros(0, np.int32), np.stack([iso_C(m.E, m.nu) for m in mats]),
                       np.zeros(0), ctx.fixed, ctx.g, ctx.F, [c.name for c in cases] or ["(no load)"], sup, info, 3, arrays)
    if analysis.type != "twod_static":                    # temperature-dependent materials (`_temperature`, `by_temperature`)
        _temperature.settle(dm, mats)
    elif _temperature.put_tables(mats, info):
        if np.any(ctx.dT):
            arrays["twod_T_ref"] = np.array([float(s.get("T_ref", 20.0))])
        else:
            _temperature.warn(dm, [m.name for m in mats], info["temperature_tables"], "no twod_temperature load")
    return dm


def by_temperature(dm, solve) -> StaticResults:
    """twod_static with temperature-dependent materials and a twod_temperature load: per distinct dT of the cases one model
    whose materials are doubled - the elements not heated at T_ref, the heated ones at T_ref + dT (E, nu, secant alpha of
    the tables) - solved by `solve` (the own solver or CalculiX), the cases merged in their order."""
    import dataclasses as dc
    from feab.backends.calculix.twod import heated
    from feab.kernel import temperature as kt
    tc = _temperature.tables(dm)
    if tc is None or "twod_T_ref" not in dm.arrays:
        return solve(dm)
    tabs, consts = tc
    a, T_ref, nm = dm.arrays, float(dm.arrays["twod_T_ref"][0]), len(dm.Ctab)
    dT = a["twod_dT"]
    groups: dict[float, list[int]] = {}
    for k in range(len(dm.case_names)):
        groups.setdefault(float(dT[k]), []).append(k)
    C0, a0 = kt.uniform_elasticity(dm.Ctab, a["twod_mat_alpha"], tabs, consts, T_ref)
    mat = np.where(heated(dm), a["twod_mat"] + nm, a["twod_mat"])
    out = []
    for d, idx in groups.items():
        C1, a1 = kt.uniform_elasticity(dm.Ctab, a["twod_mat_alpha"], tabs, consts, T_ref + d)
        arr = {**a, "twod_mat": mat, "twod_mat_alpha": np.concatenate([a0, a1]), "twod_mat_rho": np.tile(a["twod_mat_rho"], 2),
               "twod_dT": dT[idx]}
        out.append(solve(dc.replace(dm, Ctab=np.concatenate([C0, C1]), F=dm.F[:, idx], arrays=arr,
                                    case_names=[dm.case_names[k] for k in idx])))
    order = np.argsort([k for idx in groups.values() for k in idx])
    n = len(dm.nodes)
    cat = lambda f: np.concatenate([getattr(r, f) for r in out], axis=-1)[..., order]   # noqa: E731
    dTn = np.concatenate([r.dT if r.dT is not None else np.zeros((n, len(r.case_names))) for r in out], axis=1)[:, order]
    info = {**out[0].info, "materials": dm.info["materials"],
            "balance": {c: b for r in out for c, b in r.info.get("balance", {}).items()},
            "temperature_dependent": {"T_ref": T_ref, "temperature_fields": len(groups), "source": "twod_temperature",
                                      "rule": "E, nu, secant alpha of the heated parts at T_ref + dT, the others at T_ref"}}
    res = StaticResults(list(dm.case_names), cat("U"), cat("S"), cat("vm"), {c: v for r in out for c, v in r.reactions.items()},
                        {c: v for r in out for c, v in r.equilibrium.items()}, info, dTn)
    if all(r.side_S is not None for r in out):            # the same shared nodes in every group: the cases side by side
        res = res.with_sides((out[0].side_node, out[0].side_part, cat("side_S")))
    return res


def run(dm, procedure: str, threads: int, modes: int = 10):
    """`_shell.run_job` of the 2D deck."""
    return _shell.run_job(dm, cct, procedure, threads, modes)


def solve_static(dm, threads: int = 0) -> StaticResults:
    t0 = time.perf_counter()
    if not len(dm.case_names) or not (np.abs(dm.F).any() or np.abs(dm.arrays["twod_dT"]).any()):
        raise DiscretizationError("twod_static needs a load case with a load or a temperature change")
    wd, winfo, rinfo = run(dm, "static", threads)
    try:
        n, nc = len(dm.nodes), len(dm.case_names)
        U, RF = frd.read_dat_all(wd / f"{cct.JOB}.dat", n, nc)
        stress = frd.blocks(wd / f"{cct.JOB}.frd", "STRESS")
        if len(stress) != nc:
            raise cct.DeckError(f"the .frd output has not {nc} STRESS blocks")
        S = np.stack([frd.nodal(b, n, 6)[:, [0, 1, 2, 3, 5, 4]] for b in stress], axis=-1)
    finally:
        _shell.cleanup(dm, wd)
    axi = dm.info["kind"] == "axisymmetric"
    if axi:
        RF *= cct.SEGMENT
    U[:, 2], RF[:, 2] = 0.0, 0.0
    held = dm.fixed.reshape(n, 3)
    reactions, balance, glob = {}, {}, {}
    # thermal force scale: sum E alpha |dT| V / L (a free expansion has no load and no reaction)
    E = np.array([elastic_constants(C)[0] for C in dm.Ctab])
    Ea = (E * dm.arrays["twod_mat_alpha"]).max(initial=0.0)
    # axisymmetric: the radial RF of CAX6 (.dat and .frd) is not the residual of the axisymmetric equations (found by
    # trial: -29 N at a free interior node of the Lame ring), so only the axial (y) DOFs are judged and reported
    dofs = [1] if axi else [0, 1]
    for k, name in enumerate(dm.case_names):
        F = dm.F[:, k].reshape(n, 3)
        R = np.zeros((n, 3))
        R[:, dofs] = np.where(held[:, dofs], RF[:, dofs, k] - F[:, dofs], 0.0)
        reactions[name] = support_reactions(dm, R.ravel())
        scale = (np.abs(F).sum() + np.abs(R).sum() + Ea * abs(dm.arrays["twod_dT"][k]) * dm.info["volume_mm3"] / dm.info["size"]
                 + 1e-300)
        resid = np.abs((RF[:, dofs, k] - F[:, dofs])[~held[:, dofs]]).sum() / scale
        G = F[:, :2] + R[:, :2]
        fsum = G.sum(axis=0)
        x = dm.nodes[:, :2] - dm.nodes[:, :2].mean(axis=0)
        msum = float((x[:, 0] * G[:, 1] - x[:, 1] * G[:, 0]).sum())
        bal = abs(fsum[1]) if axi else max(np.linalg.norm(fsum), abs(msum) / dm.info["size"])
        balance[name] = float(max(resid, bal / scale))
        glob[name] = ({"axial_force_residual_N": float(fsum[1])} if axi else
                      {"force_residual_N": [float(c) for c in fsum], "moment_residual_Nmm": msum})
    worst = max(balance.values())
    if worst > equilibrium_tol(dm):
        raise EquilibriumError(f"equilibrium check failed: imbalance {worst:.2e} (limit {equilibrium_tol(dm):.0e})")
    info = {**_shell.ccx_info(winfo, rinfo, t0), "balance": glob, **dm.info,
            "note": "U and RF from the .dat (7 significant digits), stresses from the .frd (6 digits). Reactions are totals "
                    "over the whole circumference or the whole thickness; axisymmetric: "
                    "the radial reaction is not given (0) and the radial DOFs are not in the equilibrium check"}
    dT = None
    if np.any(dm.arrays["twod_dT"]):                    # nodal dT: the nodes of the heated elements (a step: shown at them)
        hot = np.zeros(n, bool)
        hot[dm.arrays["twod_tris"][cct.heated(dm)]] = True
        dT = np.where(hot[:, None], dm.arrays["twod_dT"][None, :nc], 0.0)
    if len(np.unique(dm.arrays["twod_part"])) > 1:
        info["part_stresses"] = ("CalculiX averages the nodal stresses over all the elements at a node, also across parts "
                                 "(a step of the material or of the thermal strain is mixed there); the own solver keeps "
                                 "them per part")
    return StaticResults(list(dm.case_names), U, S, von_mises(S), reactions, balance, info, dT)


def solve_modal(dm, threads: int = 0):
    axi = dm.info["kind"] == "axisymmetric"
    n_rigid = 0 if dm.info["user_support"] else (1 if axi else 3)   # axisymmetric: the axial translation only
    return _shell.solve_modal_ccx(
        dm, threads, cct, n_rigid, "frequencies, mode shapes (mass-normalized over the whole body), participation factors and "
        "effective masses from the CalculiX .dat; axisymmetric: only the axial (y) direction has a meaning",
        segment=cct.SEGMENT if axi else None)
