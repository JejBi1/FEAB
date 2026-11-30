"""Shared part of `shell_static` and `shell_modal`: the shell DiscreteModel (S6 = tri6 mid-surface, 6 DOFs per node) made
from a surface mesh, the context of the shell features (`feab_plugins/shell.py`) and the CalculiX solutions.

The mesh is the project mesh of surface parts (the mesher gives tri6 faces and no tet10 when the geometry has faces
without a solid). Every part needs a thickness in `Project.shell_thickness`; `Project.shell_offset` places the mesh surface
in the wall (CalculiX OFFSET, units of the thickness: the mid-surface is at x - offset t n).
Supports are held in global axes, or in local node axes (`ShellContext.T`, written as *TRANSFORM, TYPE=R): CalculiX then
reads every *BOUNDARY and *CLOAD of the node in those axes, so the deck writer turns the loads of the node into them.
Selections: a load over an area takes the mesh faces of the selection (`feab.discrete.resolve_selection`); a support,
and a force on a line, take the NODES of the selection: the nodes of the faces allowed by its `faces` / `parts` rules
that satisfy its `plane` / `box` rule one by one (an edge of a shell is not a face, so a plane through the edge picks
its nodes).
"""
from __future__ import annotations

import os
import shutil
import tempfile
import time
from pathlib import Path

import numpy as np

from feab.backends.calculix import frd, shell as ccs
from feab.backends.calculix.run import run_ccx
from feab.discrete import DiscreteModel, DiscretizationError, resolve_selection
from feab.kernel import integrate
from feab.kernel.elements import iso_C
from feab.kernel.recovery import von_mises
from feab.model import SchemaError
from feab.post import EQUILIBRIUM_TOL, EquilibriumError

PHYSICS = "shell"
RIGID_REL = 1e-6           # free body: |lambda| below RIGID_REL * the largest |lambda| of the run is a rigid-body mode
MOMENT_TOL = 1e-4          # global moment balance: the expanded-node forces in the .frd have 6 significant digits
TRI_EDGES = ((0, 3, 1), (1, 4, 2), (2, 5, 0))
G3 = (np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)]), np.array([5.0, 8.0, 5.0]) / 9.0)   # Gauss-Legendre 3 points


class SurfaceContext:
    """What the contexts of the shell and of the 2D features share: the held DOFs (`ncomp` per node: 6 / 3), their values and
    owners, the load vectors and the selections of faces, nodes and edges of the surface mesh."""

    def __init__(self, project, mesh, n_cases: int, ncomp: int):
        self.project, self.mesh = project, mesh
        nd = ncomp * len(mesh.nodes)
        self.fixed = np.zeros(nd, bool)
        self.g = np.zeros(nd)
        self.owner = np.full(nd, -1, np.int64)
        self.labels: list[str] = []
        self.F = np.zeros((nd, max(n_cases, 1)))
        self.case = -1

    def _sel(self, name: str):
        try:
            return self.project.selection(name)
        except SchemaError as e:
            raise DiscretizationError(str(e)) from None

    def faces(self, selection: str) -> np.ndarray:
        return self.mesh.tris[resolve_selection(self._sel(selection), self.mesh)]

    def nodes(self, selection: str) -> np.ndarray:
        """Nodes of a selection, rule by rule on every node (see the module text)."""
        sel, m = self._sel(selection), self.mesh
        ok = np.ones(len(m.tris), bool)
        if sel.faces:
            ok &= np.isin(m.tri_face, np.asarray(sel.faces, np.int32))
        if sel.parts:
            ok &= np.isin(m.tri_parts[:, 0], [m.part_index(p) for p in sel.parts])
        v = np.unique(m.tris[ok])
        X = m.nodes[v]
        keep = np.ones(len(v), bool)
        if sel.plane is not None:
            nrm = np.asarray(sel.plane.normal, float)
            keep &= np.abs((X - np.asarray(sel.plane.point, float)) @ (nrm / np.linalg.norm(nrm))) <= sel.plane.tol
        if sel.box is not None:
            keep &= ((X >= np.asarray(sel.box.lo, float)) & (X <= np.asarray(sel.box.hi, float))).all(axis=1)
        if not keep.any():
            raise DiscretizationError(f"selection {selection!r} has no node of the shell mesh")
        return v[keep]

    def edges(self, selection: str) -> np.ndarray:
        """Element edges (corner, mid-side, corner) whose three nodes are all nodes of the selection, each edge once."""
        inset = np.zeros(len(self.mesh.nodes), bool)
        inset[self.nodes(selection)] = True
        e = self.mesh.tris[:, np.array(TRI_EDGES)].reshape(-1, 3)
        e = e[inset[e].all(axis=1)]
        _, first = np.unique(np.sort(e, axis=1), axis=0, return_index=True)
        return e[np.sort(first)]


class ShellContext(SurfaceContext):
    """What a shell feature may do when it is discretized (`apply_shell(ctx)`)."""

    def __init__(self, project, mesh, n_cases: int):
        super().__init__(project, mesh, n_cases, 6)
        n = len(mesh.nodes)
        self.T = np.tile(np.eye(3), (n, 1, 1))   # local axes (columns) of every node; identity = global axes
        self.dropped_drilling = 0
        self.normals = node_normals(mesh.nodes, mesh.tris)
        self.rho_t = np.zeros(len(mesh.tris))      # filled by `build`

    def fix(self, label: str, nodes: np.ndarray, dofs, values=None, frame=None) -> None:
        """Hold the DOFs (0-5: ux uy uz rx ry rz) of nodes at `values` (default 0), in the axes `frame` (3, 3) or (k, 3, 3)
        (columns = local axes; None = global). A node keeps one frame: DOFs given in another frame are allowed only when
        they do not depend on it (of the translations and of the rotations none or all three, values 0). A held rotation
        about the shell normal is left out unless all three rotations of the node are held (CalculiX cannot hold the
        drilling rotation alone)."""
        if label not in self.labels:
            self.labels.append(label)
        li, dofs = self.labels.index(label), list(dofs)
        vals = np.broadcast_to(np.zeros(len(dofs)) if values is None else np.asarray(values, float), (len(dofs),))
        T = np.broadcast_to(np.eye(3) if frame is None else np.asarray(frame, float), (len(nodes), 3, 3))
        other = ~np.isclose(self.T[nodes], T, atol=1e-12).all(axis=(1, 2))
        if other.any():
            v = nodes[other]
            new = np.zeros((len(v), 6), bool)
            new[:, dofs] = True
            old_ok = _frame_free(self.fixed.reshape(-1, 6)[v], self.g.reshape(-1, 6)[v])
            bad = ~old_ok & ~(_frame_free(new, np.zeros((len(v), 6))) & ~vals.any())
            for node, Tn in zip(v[bad], T[other][bad]):         # a new DOF along an axis of the present frame: in that frame
                dot = np.abs(self.T[node].T @ Tn)                 # (present axis, new axis)
                if vals.any() or (dot[:, [c % 3 for c in dofs]].max(axis=0) < 1 - 1e-9).any():
                    raise DiscretizationError(f"support {label!r}: a node is held in two different axis systems "
                                              "(inclined supports meet); hold all translations or rotations there, or none")
                self.fix(label, np.array([node]), [3 * (c // 3) + int(dot[:, c % 3].argmax()) for c in dofs], frame=self.T[node])
            self.T[v[old_ok]] = T[other][old_ok]
            nodes = np.setdiff1d(nodes, v[bad])
        for c, val in zip(dofs, vals):
            d = 6 * nodes + c
            new = ~self.fixed[d]
            self.owner[d[new]] = li
            self.g[d[new]] = val
            self.fixed[d] = True
        rot = self.fixed.reshape(-1, 6)[:, 3:]
        part = rot.any(axis=1) & ~rot.all(axis=1)
        drill = part[:, None] & rot & (np.abs(np.einsum("nij,ni->nj", self.T, self.normals)) > 1 - 1e-6)
        if drill.any():
            self.dropped_drilling += int(drill.sum())
            idx = np.nonzero(drill)
            d = 6 * idx[0] + 3 + idx[1]
            self.fixed[d] = False
            self.owner[d] = -1
        self.T[_frame_free(self.fixed.reshape(-1, 6), self.g.reshape(-1, 6))] = np.eye(3)   # need no local axes

    def add_load(self, f3: np.ndarray, moment: bool = False) -> None:
        """Nodal forces (3n,) of the current load case, or nodal moments (moment=True), in global axes."""
        if self.case < 0:
            raise DiscretizationError("a load can only be added inside a load case")
        self.F.reshape(-1, 6, self.F.shape[1])[:, 3 * moment:3 * moment + 3, self.case] += np.asarray(f3).reshape(-1, 3)

    def line_force(self, selection: str, F) -> np.ndarray:
        """Total force F spread uniformly along the edges of a selection (3-point Gauss on the quadratic edges) -> (3n,)."""
        e = self.edges(selection)
        if not len(e):
            raise DiscretizationError(f"selection {selection!r}: no element edge has all its nodes in the selection")
        X = self.mesh.nodes[e]                                            # (k, 3, 3): ends, middle
        q = np.zeros((len(e), 3))
        for s, w in zip(*G3):
            N = np.array([s * (s - 1) / 2, 1 - s * s, s * (s + 1) / 2])
            dN = np.array([s - 0.5, -2 * s, s + 0.5])
            q += w * np.linalg.norm(np.einsum("i,kic->kc", dN, X), axis=1)[:, None] * N[None, :]
        length = q.sum()
        out = np.zeros(len(self.mesh.nodes))
        np.add.at(out, e.ravel(), q.ravel())
        return (out[:, None] * (np.asarray(F, float) / length)[None, :]).ravel()


def _frame_free(held: np.ndarray, g: np.ndarray) -> np.ndarray:
    """Per node: the held DOFs (k, 6) and their values do not depend on the axes (none or all of each group, values 0)."""
    grp = held.reshape(-1, 2, 3)
    return (grp.all(axis=2) | ~grp.any(axis=2)).all(axis=1) & ~g.any(axis=1)


def node_normals(nodes: np.ndarray, tris: np.ndarray) -> np.ndarray:
    """Unit normals at the nodes: the mean of the unit corner-plane normals of the elements around the node."""
    x0, x1, x2 = (nodes[tris[:, i]] for i in range(3))
    n = np.cross(x1 - x0, x2 - x0)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    out = np.zeros_like(nodes)
    for c in range(3):
        out[:, c] = np.bincount(tris.ravel(), np.repeat(n[:, c], 6), minlength=len(nodes))
    return out / np.maximum(np.linalg.norm(out, axis=1, keepdims=True), 1e-300)


def build(project, mesh, analysis, physics: str, inputs=None, settings=None, require_support: bool = True) -> DiscreteModel:
    """Shell DiscreteModel of an analysis (the signature of `feab.discrete.build`)."""
    from feab import plugins
    plugins.load()
    if len(mesh.tets):
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}): shell analyses need surface parts (faces "
                                  "without a solid); this geometry has solids. Solids and shells are not mixed in one analysis")
    if not len(mesh.tris):
        raise DiscretizationError("the mesh has no shell element")
    for f in [*analysis.supports, *analysis.connections, *(ld for c in analysis.cases for ld in c.loads), *analysis.probes]:
        if f.PHYSICS != "shell":
            raise DiscretizationError(f"{f.KIND!r} is a {f.PHYSICS} feature; analysis {analysis.name!r} is a shell analysis "
                                      "(shell_support, shell_displacement, shell_force, shell_moment, shell_pressure, shell_acceleration)")
    cases = analysis.cases or []
    ctx = ShellContext(project, mesh, len(cases))
    th, offs = project.shell_thickness, project.shell_offset
    mats, mat_of_part, t_part = [], [], []
    for p in mesh.part_names:
        if not th.get(p, 0.0) > 0:
            raise DiscretizationError(f"part {p!r} has no shell thickness (command set_shell_thickness)")
        m = project.material_of(p)
        if m.E <= 0:
            raise DiscretizationError(f"material {m.name!r} has no Young's modulus")
        if m.name not in [x.name for x in mats]:
            mats.append(m)
        mat_of_part.append([x.name for x in mats].index(m.name))
        t_part.append(float(th[p]))
    part = mesh.tri_parts[:, 0]
    t_el = np.asarray(t_part)[part]
    o_el = np.array([float(offs.get(p, 0.0)) for p in mesh.part_names])[part]
    rho_el = np.array([mats[i].rho for i in mat_of_part])[part]
    ctx.rho_t = rho_el * t_el
    for s in analysis.supports:
        s.apply_shell(ctx)
    for i, case in enumerate(cases):
        ctx.case = i
        for ld in case.loads:
            ld.apply_shell(ctx)
    if require_support and not ctx.fixed.any():
        raise DiscretizationError(f"analysis {analysis.name!r} has no support")
    names = [c.name for c in cases] or ["(no load)"]
    area = integrate.face_scalar(mesh.nodes, mesh.tris, 1.0)
    info = {"physics": "shell", "type": analysis.type, "settings": dict(settings or {}), "mesh": mesh.summary(),
            "materials": [m.name for m in mats], "thickness": {p: float(th[p]) for p in mesh.part_names},
            "area": float(area.sum()), "mass_t": float(integrate.face_scalar(mesh.nodes, mesh.tris, ctx.rho_t).sum()),
            "element": "S6 (CalculiX: expanded to C3D15)",
            "offset": {p: float(offs.get(p, 0.0)) for p in mesh.part_names}}
    if ctx.dropped_drilling:
        info["drilling_rotations_left_free"] = ctx.dropped_drilling
    local = ~np.isclose(ctx.T, np.eye(3), atol=1e-12).all(axis=(1, 2))
    held_t = ctx.fixed.reshape(-1, 6)[:, :3]
    inplane = held_t & (np.abs(np.einsum("nij,ni->nj", ctx.T, ctx.normals)) < 1 - 1e-6)
    if (local[:, None] & inplane).any():
        info["warnings"] = [f"{int((local[:, None] & inplane).any(axis=1).sum())} node(s) hold a displacement in the shell "
                            "plane in inclined axes: CalculiX holds the two face nodes of the expanded element there and "
                            "leaves its mid-surface node free, so the membrane response near those supports is too soft "
                            "(bending is not affected; see docs/methods shells)"]
    sup = {lab: np.nonzero(ctx.owner == i)[0] for i, lab in enumerate(ctx.labels)}
    arrays = {"shell_tris": mesh.tris.astype(np.int64), "shell_mat": np.asarray(mat_of_part, np.int32)[part],
              "shell_t": t_el, "shell_rho": rho_el, "shell_part": part.astype(np.int32), "shell_offset": o_el,
              "shell_frames": ctx.T}
    return DiscreteModel(mesh.nodes, np.zeros((0, 10), np.int64), np.zeros(0, np.int32), np.stack([iso_C(m.E, m.nu) for m in mats]),
                         np.zeros(0), ctx.fixed, ctx.g, ctx.F, names, sup, info, 6, arrays)


def workdir(dm) -> Path:
    """A new work folder of a CalculiX run (under FEAB_CCX_WORKDIR or the temporary folder)."""
    base = Path(os.environ.get("FEAB_CCX_WORKDIR") or tempfile.gettempdir())
    base.mkdir(parents=True, exist_ok=True)
    return Path(tempfile.mkdtemp(prefix="feab_ccx_shell_", dir=base))


def cleanup(dm, wd) -> None:
    """Remove the work folder of a run unless the analysis keeps its files."""
    if not dm.info.get("settings", {}).get("keep_files"):
        shutil.rmtree(wd, ignore_errors=True)


def run_job(dm, backend, procedure: str, threads: int, modes: int = 10):
    """Write the deck of `backend` (`calculix.shell` or `calculix.twod`), run ccx; returns (work folder, deck info, run
    info). The caller removes the folder (`cleanup`)."""
    wd = workdir(dm)
    winfo = backend.write_deck(dm, wd / f"{backend.JOB}.inp", procedure, modes)
    rinfo = run_ccx(wd, backend.JOB, threads=int(threads or dm.info.get("settings", {}).get("threads", 0) or 0))
    return wd, winfo, rinfo


def run(dm, procedure: str, threads: int, modes: int = 10):
    """`run_job` of the shell deck."""
    return run_job(dm, ccs, procedure, threads, modes)


def ccx_info(winfo, rinfo, t0) -> dict:
    return {"backend": "calculix", "deck": winfo, "times_s": {"total": round(time.perf_counter() - t0, 3)},
            "ccx": {k: rinfo[k] for k in ("exe", "version", "seconds", "threads")}}


def solve_static(dm, threads: int = 0):
    from feab.analyses.shell_static import ShellStaticResults
    t0 = time.perf_counter()
    if not len(dm.case_names) or not (np.abs(dm.F).any() or np.abs(dm.g).any()):
        raise DiscretizationError("shell_static needs a load case with a load or a prescribed displacement")
    wd, winfo, rinfo = run(dm, "static", threads)
    try:
        n, nc, tris = len(dm.nodes), len(dm.case_names), dm.arrays["shell_tris"]
        U, RF = ccs.read_dat_all(wd / f"{ccs.JOB}.dat", n, nc)
        conn, got = ccs.read_expanded(wd / f"{ccs.JOB}.frd", len(tris), ("DISP", "STRESS", "FORC"))
        disp, stress, forc = got["DISP"], got["STRESS"], got["FORC"]
        if not (len(disp) == len(stress) == len(forc) == nc):
            raise ccs.DeckError(f"the .frd output has not {nc} DISP, STRESS and FORC blocks")
        nrm = node_normals(dm.nodes, tris)
        t_el = dm.arrays["shell_t"]
        per = np.stack([t_el, dm.arrays.get("shell_offset", 0 * t_el) * t_el], axis=1)
        t_node, ot_node = ccs.node_mean(tris, np.repeat(per[:, None, :], 6, axis=1), n).T
        St, Sb, rot = np.zeros((n, 6, nc)), np.zeros((n, 6, nc)), np.zeros((n, 3, nc))
        reactions, balance, moments = {}, {}, {}
        for k, name in enumerate(dm.case_names):
            St[:, :, k] = ccs.node_mean(tris, ccs.gather(stress[k], conn[:, TOP_], 6), n)[:, [0, 1, 2, 3, 5, 4]]
            Sb[:, :, k] = ccs.node_mean(tris, ccs.gather(stress[k], conn[:, BOT_], 6), n)[:, [0, 1, 2, 3, 5, 4]]
            du = ccs.node_mean(tris, ccs.gather(disp[k], conn[:, TOP_], 3) - ccs.gather(disp[k], conn[:, BOT_], 3), n)
            rot[:, :, k] = np.cross(nrm, du) / t_node[:, None]
            reactions[name], balance[name], moments[name] = _balance(dm, RF[:, :, k], dm.F[:, k].reshape(n, 6), forc[k],
                                                                     conn, nrm, -ot_node[:, None] * nrm)
    finally:
        if not dm.info.get("settings", {}).get("keep_files"):
            shutil.rmtree(wd, ignore_errors=True)
    worst = max(balance.values())
    if worst > EQUILIBRIUM_TOL:
        raise EquilibriumError(f"equilibrium check failed: imbalance {worst:.2e} (limit {EQUILIBRIUM_TOL:.0e})")
    worst_m = max(m["moment_imbalance"] for m in moments.values())
    if worst_m > MOMENT_TOL:
        raise EquilibriumError(f"moment balance check failed: imbalance {worst_m:.2e} (limit {MOMENT_TOL:.0e})")
    info = {**ccx_info(winfo, rinfo, t0), "balance": moments, **dm.info,
            "note": "U (of the mid-surface point of a node) and RF from the .dat (7 significant digits); stresses, rotations and reaction "
                    "moments from the expanded C3D15 nodes in the .frd (6 significant digits); rotations about the shell "
                    "normal not given"}
    Sm = 0.5 * (St + Sb)
    vm = np.maximum(von_mises(St), von_mises(Sb))
    return ShellStaticResults(list(dm.case_names), U, Sm, vm, reactions, balance, info, None, St, Sb, rot, nrm)


TOP_, BOT_ = np.array(ccs.TOP), np.array(ccs.BOT)


def _balance(dm, RF: np.ndarray, F: np.ndarray, forc, conn: np.ndarray, nrm: np.ndarray, arm_load: np.ndarray):
    """Reactions {support: [Fx Fy Fz Mx My Mz]} (moments about the origin; a node held by two supports counts for the first),
    the equilibrium measure (the residual of the free translations, as the other analyses, or the global force balance,
    the larger one) and the global moment balance of one case. F (n, 6) = nodal forces and moments; a nodal force acts on
    the mid-surface, at x + arm_load."""
    n = len(dm.nodes)
    fixed = dm.fixed.reshape(n, 6)
    held = fixed.any(axis=1)
    R = RF - F[:, :3]
    # moment of the forces of the expanded nodes about their shell node: arm = (side t/2 - offset t) n, side -1 0 +1
    tris, t_el = dm.arrays["shell_tris"], dm.arrays["shell_t"]
    o_el = dm.arrays.get("shell_offset", 0 * t_el)
    slots = np.array([[0, 3, 9], [1, 4, 10], [2, 5, 11], [6, 12, 12], [7, 13, 13], [8, 14, 14]])
    side = np.tile(np.array([[-0.5, 0.5, 0.0]] * 3 + [[-0.5, 0.5, 0.5]] * 3).ravel(), len(tris))
    v = np.repeat(tris.ravel(), 3)
    xid = conn[:, slots].reshape(-1)
    arm = ((side - np.repeat(o_el, 18)) * np.repeat(t_el, 18))[:, None] * nrm[v]
    keep = held[v]
    _, u = np.unique(np.stack([v[keep], xid[keep]], axis=1), axis=0, return_index=True)
    v, xid, arm = v[keep][u], xid[keep][u], arm[keep][u]
    Mn = np.zeros((n, 3))
    np.add.at(Mn, v, np.cross(arm, ccs.gather(forc, xid, 3)))
    Mr = Mn - np.cross(arm_load, F[:, :3]) - F[:, 3:]                    # reaction moment about the node
    owner = np.full(n, -1)
    out = {}
    for i, (lab, dofs) in enumerate(dm.support_dofs.items()):
        nodes = np.unique(dofs // 6)
        nodes = nodes[owner[nodes] < 0]
        owner[nodes] = i
        r = np.concatenate([R[nodes].sum(axis=0), (np.cross(dm.nodes[nodes], R[nodes]) + Mr[nodes]).sum(axis=0)])
        out[lab] = [float(x) for x in r]
    # force scale: the forces and reactions, and the couples (moment / thickness) of the nodal moments and reaction moments
    scale = float(np.abs(F[:, :3]).sum() + np.abs(R[held]).sum()
                  + (np.abs(F[:, 3:]).sum() + np.abs(Mr[held]).sum()) / t_el.mean()) + 1e-300
    Rl = np.einsum("nji,nj->ni", dm.arrays["shell_frames"], R)             # in the node axes of the held DOFs
    resid = float(np.abs(Rl[~fixed[:, :3]]).sum() / scale)
    fsum = F[:, :3].sum(axis=0) + R[held].sum(axis=0)
    x = dm.nodes - dm.nodes.mean(axis=0)                                  # moments about the centroid of the nodes
    mF, mR = np.cross(x + arm_load, F[:, :3]) + F[:, 3:], np.cross(x[held], R[held]) + Mr[held]
    msum = mF.sum(axis=0) + mR.sum(axis=0)
    size = float(np.linalg.norm(x.max(axis=0) - x.min(axis=0))) or 1.0
    mscale = float(np.linalg.norm(mF, axis=1).sum() + np.linalg.norm(mR, axis=1).sum()) + 1e-6 * size * scale
    return out, max(resid, float(np.linalg.norm(fsum)) / scale), {
        "force_residual_N": [float(c) for c in fsum], "moment_residual_Nmm": [float(c) for c in msum],
        "moment_imbalance": float(np.linalg.norm(msum) / mscale)}


def solve_modal_ccx(dm, threads: int, backend, n_rigid: int, note: str, head: dict | None = None, segment: float | None = None):
    """Natural frequencies by CalculiX of a shell (`calculix.shell`) or 2D (`calculix.twod`) model: `n_rigid` rigid-body modes
    are asked for in addition and told from the elastic ones by their eigenvalue; `head` = entries of the result info before
    "rigid_modes"; `segment` = the share of the body that CalculiX models (CAX6: the 2-degree segment, 1 / SEGMENT of the
    whole circumference), the mass-normalized shapes, factors and masses are scaled to the whole body."""
    from feab.post import ModalResults
    t0 = time.perf_counter()
    want = int(dm.info.get("settings", {}).get("modes", 10))
    if want < 1:
        raise DiscretizationError("modes must be at least 1")
    wd, winfo, rinfo = run_job(dm, backend, "modal", threads, want + n_rigid)
    try:
        dat = wd / f"{backend.JOB}.dat"
        rows = frd.read_eigenvalues(dat)
        k = len(rows)
        shapes = frd.read_dat(dat, "displacements", len(dm.nodes), k)
        gamma = frd.mode_table(dat, "P A R T I C I P A T I O N   F A C T O R S")[:k]
        meff = frd.mode_table(dat, "E F F E C T I V E   M O D A L   M A S S")[:k]
        total = frd.mode_table(dat, "T O T A L   E F F E C T I V E   M A S S")[0]
    finally:
        cleanup(dm, wd)
    if segment:
        shapes, gamma, meff, total = shapes / np.sqrt(segment), gamma * np.sqrt(segment), meff * segment, total * segment
    lam = np.array([r[1] for r in rows])
    rigid = np.zeros(k, bool)
    if n_rigid:
        rigid = np.abs(lam) < RIGID_REL * np.abs(lam).max(initial=0.0)
    if k - rigid.sum() < want:
        raise DiscretizationError(f"CalculiX gave {k - rigid.sum()} of the {want} requested elastic modes")
    info = {**ccx_info(winfo, rinfo, t0), "requested_modes": want, **(head or {}), "rigid_modes": int(rigid.sum()), **dm.info,
            "note": note}
    return ModalResults(np.where(rigid, 0.0, [r[2] for r in rows]), np.where(rigid, 0.0, lam), shapes, gamma, meff, total,
                        rigid, info)


def solve_modal(dm, threads: int = 0):
    free = not dm.fixed.any()                              # a free body: 6 rigid-body modes in addition
    return solve_modal_ccx(dm, threads, ccs, 6 * free,
                           "frequencies, mode shapes (mass-normalized, mid-surface translations), participation factors and "
                           "effective masses from the CalculiX .dat", {"free_body": free})
