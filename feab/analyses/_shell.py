"""Shared part of `shell_static` and `shell_modal`: the shell DiscreteModel (S6 = tri6 mid-surface, 6 DOFs per node) made
from a surface mesh, the context of the shell features (`feab_plugins/shell.py`) and the CalculiX solutions.

The mesh is the project mesh of surface parts (the mesher gives tri6 faces and no tet10 when the geometry has faces
without a solid), or a MIXED mesh: solid parts (tet10, C3D10 in the deck) and shell parts (the faces without a solid)
that share the nodes where a shell edge meets a solid face (CalculiX couples the expanded shell to the solid there).
The shell elements are the faces of the shell parts (the parts without tet10); the faces of the solids only carry loads
and supports. A node of the solids alone has no rotation: its rotational DOFs are never held, a moment on it is refused.
Every shell part needs a thickness in `Project.shell_thickness`; `Project.shell_offset` places the mesh surface
in the wall (CalculiX OFFSET, units of the thickness: the mid-surface is at x - offset t n).
Supports are held in global axes, or in local node axes (`ShellContext.T`, written as *TRANSFORM, TYPE=R): CalculiX then
reads every *BOUNDARY and *CLOAD of the node in those axes, so the deck writer turns the loads of the node into them.
Selections: a load over an area takes the mesh faces of the selection (`feab.discrete.resolve_selection`); a support,
and a force on a line, take the NODES of the selection: the nodes of the faces allowed by its `faces` / `parts` rules
that satisfy its `plane` / `box` rule one by one (an edge of a shell is not a face, so a plane through the edge picks
its nodes), and the nodes of its geometry curves (`edges`) and points (`points`): a curved edge is picked on its own by
its curve number.
"""
from __future__ import annotations

import os
import shutil
import tempfile
import time
from pathlib import Path

import numpy as np

from feab.analyses import _beams
from feab.backends.calculix import frd, shell as ccs
from feab.backends.calculix.run import run_ccx
from feab.discrete import (CAPABILITIES, DiscreteModel, DiscretizationError, add_probe_arrays, elasticity, part_materials, point_rules,
                           resolve_selection, selection_edges, selection_points, selection_tris)
from feab.kernel import integrate
from feab.kernel.elements import iso_C
from feab.kernel.recovery import von_mises
from feab.model import SchemaError
from feab.post import EquilibriumError, equilibrium_tol

PHYSICS = "shell"
RIGID_REL = 1e-6           # free body: |lambda| below RIGID_REL * the largest |lambda| of the run is a rigid-body mode
MOMENT_TOL = 1e-4          # global moment balance: the expanded-node forces in the .frd have 6 significant digits
TRI_EDGES = ((0, 3, 1), (1, 4, 2), (2, 5, 0))
PAIR_NORMAL_TOL = 0.1     # two held rotations: the node normal within ~6 deg of their plane holds the drilling (see fix)
G3 = (np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)]), np.array([5.0, 8.0, 5.0]) / 9.0)   # Gauss-Legendre 3 points


RESPONSE_TYPES = ("harmonic", "random_vibration", "response_spectrum")       # on a `shell_modal` basis (`_response.build`)
RESPONSE_FEATURES = ("sine_base", "random_base", "shock_base", "probe")
TEMPERATURE_LOADS = ("uniform_temperature", "temperature_expression", "temperature_field")     # shell_static, own solver


class SurfaceContext:
    """What the contexts of the shell and of the 2D features share: the held DOFs (`ncomp` per node: 6 / 3), their values and
    owners, the load vectors and the selections of faces, nodes and edges of the surface mesh."""

    def __init__(self, project, mesh, n_cases: int, ncomp: int, n_extra: int = 0):
        self.project, self.mesh = project, mesh
        nd = ncomp * (len(mesh.nodes) + n_extra)          # n_extra: nodes after the mesh nodes (the beams of a mixed model)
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
        """Nodes of a selection, rule by rule on every node (see the module text); with geometry curves (`edges`) or
        points (`points`) also their nodes (the curves of a shell or 2D mesh: its boundary and the lines between parts)."""
        sel, m = self._sel(selection), self.mesh
        v = np.unique(m.tris[selection_tris(sel, m, outer=False, rules=False)])
        v = v[point_rules(sel, m.nodes[v])] if len(v) else v
        if sel.edges or sel.points:
            if sel.edges and not len(m.edges) or sel.points and not len(m.vertex_node):
                raise DiscretizationError(f"selection {selection!r}: the mesh has no geometry curves / points (mesh the "
                                          "geometry again)")
            v = np.unique(np.concatenate([v, m.edges[selection_edges(sel, m)].ravel(), selection_points(sel, m)]))
        if not len(v):
            raise DiscretizationError(f"selection {selection!r} has no node of the shell mesh")
        return v

    def curve_edge_mask(self, selection: str, e: np.ndarray) -> np.ndarray:
        """Mask of the element edges e (k, 3) that a selection takes: all three nodes in `nodes`, and with geometry curves
        (and no faces) only the segments of those curves (an element edge across a corner between two picked curves is
        not one of them)."""
        sel = self._sel(selection)
        inset = np.zeros(len(self.mesh.nodes), bool)
        inset[self.nodes(selection)] = True
        ok = inset[e].all(axis=1)
        if sel.edges and not sel.faces:
            seg = self.mesh.edges[selection_edges(sel, self.mesh)]
            key = lambda a: np.sort(a, axis=1) @ np.array([1, 1 << 21, 1 << 42], np.int64)    # noqa: E731
            ok &= np.isin(key(e), key(seg))
        return ok

    def edges(self, selection: str) -> np.ndarray:
        """Element edges (corner, mid-side, corner) of the selection (`curve_edge_mask`), each edge once."""
        e = self.mesh.tris[:, np.array(TRI_EDGES)].reshape(-1, 3)
        e = e[self.curve_edge_mask(selection, e)]
        _, first = np.unique(np.sort(e, axis=1), axis=0, return_index=True)
        return e[np.sort(first)]


class ShellContext(SurfaceContext):
    """What a shell feature may do when it is discretized (`apply_shell(ctx)`)."""

    def __init__(self, project, mesh, n_cases: int, shell_tris: np.ndarray | None = None, beams=None):
        super().__init__(project, mesh, n_cases, 6, 0 if beams is None else len(beams.xyz))
        n = len(self.fixed) // 6
        self.beams = beams                         # `feab.analyses._beams.Beams` of a mixed model with frame members
        self.T = np.tile(np.eye(3), (n, 1, 1))   # local axes (columns) of every node; identity = global axes
        self.dropped_drilling = 0
        self.shell_tris = mesh.tris if shell_tris is None else shell_tris     # the shell elements (mixed: not the solid faces)
        self.normals = np.zeros((n, 3))
        self.normals[:len(mesh.nodes)] = node_normals(mesh.nodes, self.shell_tris)
        self.beam_accel = np.zeros((max(n_cases, 1), 3))   # acceleration of the beams per case (CalculiX *DLOAD GRAV)
        self.rho_t = np.zeros(len(self.shell_tris))   # filled by `build`
        self.density = np.zeros(len(mesh.tets))       # of the solid elements (mixed), filled by `build`
        self.inputs: dict = {}                        # results of the linked analyses (temperature_field)
        self.dT: np.ndarray | None = None             # (mesh nodes, nc) temperature changes
        self.excitation: dict[int, list[dict]] = {}   # base excitations of the cases (the response analyses)
        self.probes: list = []

    def input(self, analysis: str):
        """Results of a linked analysis (solved before this one by the session)."""
        if analysis not in self.inputs:
            raise DiscretizationError(f"the results of analysis {analysis!r} are not available (is it solved and linked?)")
        return self.inputs[analysis]

    def on_mesh(self, values: np.ndarray) -> np.ndarray:
        return np.asarray(values)                     # a shell model has no split nodes

    def part_nodes(self, parts: list[str]) -> np.ndarray:
        """Mesh nodes of the elements (shells and solids) of parts (all for an empty list)."""
        m = self.mesh
        if not parts:
            return np.union1d(np.unique(self.shell_tris), np.unique(m.tets))
        try:
            idx = [m.part_index(p) for p in parts]
        except Exception as e:
            raise DiscretizationError(str(e)) from None
        shell = np.isin(m.tri_parts[:, 0], [i for i in idx if i in shell_parts(m)])
        return np.union1d(np.unique(m.tris[shell]), np.unique(m.tets[np.isin(m.tet_part, idx)])).astype(np.int64)

    def add_temperature_change(self, dT: np.ndarray, curve=None, follow=None, T_ref: float | None = None) -> None:
        """Nodal temperature change of the current load case (adds up; one temperature through the thickness)."""
        if self.case < 0:
            raise DiscretizationError("a temperature change belongs to a load case")
        if self.dT is None:
            self.dT = np.zeros((len(self.mesh.nodes), self.F.shape[1]))
        self.dT[:, self.case] += dT

    def add_excitation(self, kind: str, data: dict) -> None:
        """Response analyses: a base excitation of the current load case."""
        if self.case < 0:
            raise DiscretizationError("an excitation belongs to a load case")
        self.excitation.setdefault(self.case, []).append({"kind": kind, **data})

    nodes_of = SurfaceContext.nodes                   # the name of the solid context (the mean of a probe over a selection)

    def add_probe(self, name: str, nodes: np.ndarray, weights: np.ndarray, meta: dict) -> None:
        """A probe (`feab.post.probes`): the response = the sum of weights times the nodal values."""
        if any(p[0] == name for p in self.probes):
            raise DiscretizationError(f"probe name {name!r} used twice")
        self.probes.append((name, np.asarray(nodes, np.int64), np.asarray(weights, float),
                            {**meta, "stress_surface": "top (+t/2, the side of the element normal)"}))

    def nodal_mass(self) -> np.ndarray:
        """(n,) consistent nodal masses of the shells (rho t over the area), of the solid elements and of the beams of a
        mixed model."""
        m = np.zeros(len(self.fixed) // 6)
        m[:len(self.mesh.nodes)] = integrate.face_scalar(self.mesh.nodes, self.shell_tris, self.rho_t)
        if len(self.mesh.tets):
            m[:len(self.mesh.nodes)] += integrate.volume_scalar(self.mesh.nodes, self.mesh.tets, self.density)
        if self.beams is not None:
            m += self.beams.node_mass
        return m

    def frame_node(self, name: str) -> int:
        """Node id of a frame node of the beams (DiscretizationError without beams or for an unknown node)."""
        if self.beams is None:
            raise DiscretizationError("a frame node needs the beams of a mixed model (the setting beams 1 and the project "
                                      "frame with members)")
        if name not in self.beams.joint:
            raise DiscretizationError(f"frame node {name!r} is not a node of a member (nodes: {', '.join(self.beams.joint)})")
        return self.beams.joint[name]

    def fix(self, label: str, nodes: np.ndarray, dofs, values=None, frame=None) -> None:
        """Hold the DOFs (0-5: ux uy uz rx ry rz) of nodes at `values` (default 0), in the axes `frame` (3, 3) or (k, 3, 3)
        (columns = local axes; None = global). A node keeps one frame: DOFs given in another frame are allowed only when
        they do not depend on it (of the translations and of the rotations none or all three, values 0). A held rotation
        about the shell normal is left out unless all three rotations of the node are held (CalculiX cannot hold the
        drilling rotation alone); two held rotations that span the normal are reduced after all supports
        (`free_drilling_of_rotation_pairs`)."""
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

    def free_drilling_of_rotation_pairs(self) -> None:
        """Two held rotations of a node whose plane contains the shell normal n (a symmetry plane across the shell: rx, ry
        held where n lies in the x-y plane) also hold the drilling rotation about n, which CalculiX cannot hold (the
        expanded S6 node is tied to its knot; holding the rotation about n there locks the wall, measured 8-11 x too stiff
        on the Scordelis-Lo roof). The node gets the axes (a, n, w), w = the free rotation axis and a = n x w: the
        rotation about a stays held, the drilling one is left free (as for one held rotation along n), the held
        displacements keep their directions (only those along w, or all / none of the other two with value 0)."""
        n = len(self.fixed) // 6
        held = self.fixed.reshape(-1, 6)
        g = self.g.reshape(-1, 6)
        rot = held[:, 3:]
        cand = np.nonzero((rot.sum(axis=1) == 2) & (np.linalg.norm(self.normals[:n], axis=1) > 0.5))[0]
        for node in cand:
            c = int(np.flatnonzero(~rot[node])[0])                     # the free rotation: its axis w
            i, j = (k for k in range(3) if k != c)
            Tn = self.T[node]
            w, nv = Tn[:, c], self.normals[node] / np.linalg.norm(self.normals[node])
            if abs(nv @ w) > PAIR_NORMAL_TOL or g[node, 3:].any():
                continue                                               # n is not in the held plane / given rotations
            nv = nv - (nv @ w) * w                                     # the corner-plane normals of a curved wall tilt
            nv /= np.linalg.norm(nv)
            tr = held[node, :3]
            if tr[i] != tr[j] or (tr[i] and (g[node, i] or g[node, j])):
                continue                                               # a displacement in that plane that needs its axes
            a = np.cross(nv, w)
            Tnew = np.zeros((3, 3))
            Tnew[:, c], Tnew[:, i], Tnew[:, j] = w, a, nv
            if np.linalg.det(Tnew) < 0:
                Tnew[:, i] = -a
            self.T[node] = Tnew
            d = 6 * node + 3 + j
            self.fixed[d] = False
            self.owner[d] = -1
            self.dropped_drilling += 1

    def add_load(self, f3: np.ndarray, moment: bool = False) -> None:
        """Nodal forces (3n,) of the current load case, or nodal moments (moment=True), in global axes."""
        if self.case < 0:
            raise DiscretizationError("a load can only be added inside a load case")
        f3 = np.asarray(f3).reshape(-1, 3)                 # the mesh nodes (a load from the mesh) or all nodes
        self.F.reshape(-1, 6, self.F.shape[1])[:len(f3), 3 * moment:3 * moment + 3, self.case] += f3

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


FLAT_TOL = 1e-6           # a layup part is flat: every element normal within 1e-6 of the mean normal


def ply_material(m) -> dict:
    """Engineering constants of a ply material (isotropic: E1 = E2 = E3 = E, nu, G = E / 2 (1 + nu)), its density and
    strengths (None when not given)."""
    if m.E <= 0:
        raise DiscretizationError(f"material {m.name!r} has no Young's modulus")
    if m.model == "orthotropic":
        c = {"E1": m.E, "E2": m.E2, "E3": m.E3, "nu12": m.nu, "nu13": m.nu13, "nu23": m.nu23, "G12": m.G12, "G13": m.G13,
             "G23": m.G23}
    else:
        G = m.E / (2 * (1 + m.nu))
        c = {"E1": m.E, "E2": m.E, "E3": m.E, "nu12": m.nu, "nu13": m.nu, "nu23": m.nu, "G12": G, "G13": G, "G23": G}
    return {"material": m.name, **{k: float(v) for k, v in c.items()}, "rho": float(m.rho), "alpha": float(m.alpha),
            "strengths": m.ply_strengths}


def layup_info(project, mesh, ip: int, name: str, lay) -> dict:
    """The layup of a flat part as JSON: its axes (e1 = the reference projected onto the plane, e2 = n x e1, n = the
    common element normal), thickness, areal mass and the plies with their material constants."""
    tris = mesh.tris[mesh.tri_parts[:, 0] == ip]
    x = mesh.nodes[tris[:, :3]]
    nrm = np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])
    nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
    n = nrm.mean(axis=0)
    n /= np.linalg.norm(n)
    if (nrm @ n < 1 - FLAT_TOL).any():
        flip = bool((nrm @ n < 0).any())
        raise DiscretizationError(f"part {name!r}: a layup needs a flat part with one element normal "
                                  + ("(the element normals point to both sides)" if flip else "(the part is curved)"))
    r = np.asarray(lay.reference, float)
    e1 = r - (r @ n) * n
    if not np.linalg.norm(e1) > 1e-6 * np.linalg.norm(r):
        raise DiscretizationError(f"part {name!r}: the layup reference direction is normal to the part")
    e1 /= np.linalg.norm(e1)
    try:
        plies = [{**ply_material(project.material(p.material)), "thickness": float(p.thickness), "angle": float(p.angle)}
                 for p in lay.plies]
    except SchemaError as e:
        raise DiscretizationError(f"part {name!r}: {e}") from None
    return {"part": name, "part_index": ip, "e1": e1.tolist(), "e2": np.cross(n, e1).tolist(), "normal": n.tolist(),
            "thickness": lay.thickness, "areal_mass_t_mm2": float(sum(p["rho"] * p["thickness"] for p in plies)),
            "plies": plies}


def _combinations(analysis, names: list[str], own: bool) -> list[dict]:
    """The load combinations of a shell analysis for the model info."""
    from feab.model.project import COMBINED_TYPES, check_combinations
    if analysis.type not in COMBINED_TYPES:
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}): load combinations superpose the cases of a "
                                  "linear static analysis only")
    if not own:
        raise DiscretizationError(f"analysis {analysis.name!r}: the load combinations of shells need the own solver (setting "
                                  "solver = feab)")
    try:
        check_combinations(analysis.combinations, names)
    except SchemaError as e:
        raise DiscretizationError(f"analysis {analysis.name!r}: {e}") from None
    return [{"name": c.name, "factors": dict(c.factors), "kind": c.kind} for c in analysis.combinations]


def build(project, mesh, analysis, physics: str, inputs=None, settings=None, require_support: bool = True) -> DiscreteModel:
    """Shell DiscreteModel of an analysis (the signature of `feab.discrete.build`)."""
    from feab import plugins
    plugins.load()
    shell_idx = shell_parts(mesh)
    is_shell = np.isin(mesh.tri_parts[:, 0], shell_idx)
    if not is_shell.any():
        raise DiscretizationError("the mesh has no shell element" + (" (a solid mesh: use static or modal; a mixed mesh needs "
                                                                     "faces without a solid)" if len(mesh.tets) else ""))
    tris = mesh.tris[is_shell].astype(np.int64)
    solid_names = [mesh.part_names[i] for i in np.unique(mesh.tet_part)]
    shell_names = [mesh.part_names[i] for i in shell_idx]
    st = settings or {}
    own = st.get("solver", "feab") == "feab"
    if st.get("joint", "hinge") == "rigid" and not own:
        raise DiscretizationError("joint 'rigid' (shell and beam rotations tied to the solid) needs the own solver (setting "
                                  "solver 'feab'): CalculiX takes no equation on a shell rotation")
    beams = _beams.build(project, mesh, np.unique(tris), own=own) if st.get("beams") else None
    for f in [*analysis.supports, *analysis.connections, *(ld for c in analysis.cases for ld in c.loads), *analysis.probes]:
        if f.KIND in TEMPERATURE_LOADS and analysis.type == "shell_static":
            if not own:
                raise DiscretizationError(f"{f.KIND!r} on shells needs the own solver (setting solver 'feab')")
            if beams is not None:
                raise DiscretizationError(f"{f.KIND!r}: temperatures of the frame members of a mixed model are not supported; "
                                          "set beams 0")
            continue
        if f.KIND in RESPONSE_FEATURES and analysis.type in RESPONSE_TYPES:
            continue
        if f.PHYSICS != "shell" and not (f.PHYSICS == "frame" and hasattr(f, "apply_shell") and beams is not None):
            raise DiscretizationError(f"{f.KIND!r} is a {f.PHYSICS} feature; analysis {analysis.name!r} is a shell analysis "
                                      "(shell_support, shell_displacement, shell_force, shell_moment, shell_pressure, shell_acceleration; "
                                      "with the setting beams 1 also frame_support and node_load)")
    cases = analysis.cases or []
    ctx = ShellContext(project, mesh, len(cases), tris, beams)
    ctx.inputs = inputs or {}
    th, offs, lays = project.shell_thickness, project.shell_offset, project.shell_layups
    missing = [p for p in shell_names if p not in lays and not th.get(p, 0.0) > 0]
    if missing:
        raise DiscretizationError(f"part {missing[0]!r} has no shell thickness (command set_shell_thickness or set_shell_layup)")
    plain = [p for p in shell_names if p not in lays]
    mats, of_plain = part_materials(project, plain, isotropic_elastic=True)
    part = mesh.tri_parts[is_shell, 0]
    layups = [layup_info(project, mesh, i, p, lays[p]) for i, p in enumerate(mesh.part_names) if p in lays]
    lay_of_part = np.full(len(mesh.part_names), -1, np.int32)
    for k, li in enumerate(layups):
        lay_of_part[li["part_index"]] = k
    mat_of_part = np.full(len(mesh.part_names), -1, np.int32)
    mat_of_part[[mesh.part_names.index(p) for p in plain]] = of_plain
    t_part = [lays[p].thickness if p in lays else float(th.get(p, 0.0)) for p in mesh.part_names]
    rho_t_part = [layups[lay_of_part[i]]["areal_mass_t_mm2"] if lay_of_part[i] >= 0 else
                  (mats[mat_of_part[i]].rho * t_part[i] if mat_of_part[i] >= 0 else 0.0) for i in range(len(mesh.part_names))]
    t_el = np.asarray(t_part)[part]
    o_el = np.array([float(offs.get(p, 0.0)) for p in mesh.part_names])[part]
    rho_el = np.asarray(rho_t_part)[part] / t_el
    ctx.rho_t = rho_el * t_el
    smats, of_solid = part_materials(project, solid_names) if len(mesh.tets) else ([], [])
    tet_mat = np.zeros(len(mesh.tets), np.int32)
    if len(mesh.tets):
        solid_of_part = np.full(len(mesh.part_names), -1, np.int32)
        solid_of_part[[mesh.part_names.index(p) for p in solid_names]] = np.asarray(of_solid) + len(mats)
        tet_mat = solid_of_part[mesh.tet_part]
        ctx.density = np.array([smats[i - len(mats)].rho for i in tet_mat], float)
    for s in analysis.supports:
        s.apply_shell(ctx)
    ctx.free_drilling_of_rotation_pairs()                 # after all supports: a node held by two of them keeps its axes
    for i, case in enumerate(cases):
        ctx.case = i
        for ld in case.loads:
            ld.apply_shell(ctx)
    ctx.case = -1
    for p in analysis.probes:
        p.apply_shell(ctx)
    if beams is not None and not own:
        moment_axes(ctx, beams)
    nn = len(ctx.fixed) // 6                              # mesh nodes and the new nodes of the beams
    so = np.ones(nn, bool)                                # nodes without rotation: of the solids or of truss members alone
    so[np.unique(tris)] = False
    if beams is not None:
        so[np.unique(beams.elements)] = False             # a beam node has rotations (CalculiX: the knot of the expanded beam)
    if so.any():
        rot = (6 * np.nonzero(so)[0][:, None] + np.arange(3, 6)[None, :]).ravel()
        ctx.fixed[rot], ctx.g[rot], ctx.owner[rot] = False, 0.0, -1
        if np.abs(ctx.F.reshape(-1, 6, ctx.F.shape[1])[so][:, 3:]).max(initial=0.0) > 0:
            raise DiscretizationError("a moment acts on nodes without rotation (of the solids or of truss members alone): "
                                      "put it on a shell or a beam, or use a remote load")
    if require_support and not ctx.fixed.any():
        raise DiscretizationError(f"analysis {analysis.name!r} has no support")
    names = [c.name for c in cases] or ["(no load)"]
    area = integrate.face_scalar(mesh.nodes, tris, 1.0)
    info = {"physics": "shell", "type": analysis.type, "settings": dict(settings or {}), "mesh": mesh.summary(),
            "materials": [m.name for m in mats + smats],
            "thickness": {p: t_part[mesh.part_names.index(p)] for p in shell_names},
            "area": float(area.sum()), "mass_t": float(ctx.nodal_mass().sum()),
            "element": "S6 (CalculiX: expanded to C3D15)",
            "offset": {p: float(offs.get(p, 0.0)) for p in shell_names}}
    if len(mesh.tets):
        info["mixed"] = {"solid_parts": solid_names, "shell_parts": shell_names, "tet10": int(len(mesh.tets)),
                         "solid_mass_t": float(integrate.volume_scalar(mesh.nodes, mesh.tets, ctx.density).sum()),
                         "coupling": "shared nodes: CalculiX ties the expanded shell to the solid elements there"}
    if beams is not None:
        info["beams"] = _beams.info(beams)
    if getattr(analysis, "combinations", None):          # superposed by the own solver (`_mixed.solve_static`)
        info["combinations"] = _combinations(analysis, names, own)
    if ctx.excitation:
        info["excitation"] = {names[k]: v for k, v in ctx.excitation.items()}
    if ctx.dropped_drilling:
        info["drilling_rotations_left_free"] = ctx.dropped_drilling
    if layups:
        info["layups"] = layups
    local = ~np.isclose(ctx.T, np.eye(3), atol=1e-12).all(axis=(1, 2))
    held_t = ctx.fixed.reshape(-1, 6)[:, :3]
    inplane = held_t & (np.abs(np.einsum("nij,ni->nj", ctx.T, ctx.normals)) < 1 - 1e-6)
    if (local[:, None] & inplane).any() and not own:
        info["warnings"] = [f"{int((local[:, None] & inplane).any(axis=1).sum())} node(s) hold a displacement in the shell "
                            "plane in inclined axes: CalculiX holds the two face nodes of the expanded element there and "
                            "leaves its mid-surface node free, so the membrane response near those supports is too soft "
                            "(bending is not affected; see docs/methods shells)"]
    sup = {lab: np.nonzero(ctx.owner == i)[0] for i, lab in enumerate(ctx.labels)}
    arrays = {"shell_tris": tris, "shell_mat": mat_of_part[part], "shell_layup": lay_of_part[part],
              "shell_t": t_el, "shell_rho": rho_el, "shell_part": part.astype(np.int32), "shell_offset": o_el,
              "shell_frames": ctx.T}
    if ctx.probes:
        add_probe_arrays(ctx, analysis, CAPABILITIES.get(analysis.type, frozenset()), arrays, info)
    nodes = mesh.nodes
    if beams is not None:
        arrays.update(beam_elements=beams.elements, beam_member=beams.member, beam_mass=beams.beam_mass,
                      beam_accel=ctx.beam_accel[:max(len(cases), 1)], beam_axes=beams.axes, beam_trusses=beams.trusses,
                      beam_truss_member=beams.truss_member, beam_ties=beams.ties, beam_node_mass=beams.node_mass)
        nodes = np.vstack([mesh.nodes, beams.xyz])
    Ctab = np.stack([iso_C(m.E, m.nu) for m in mats] + [elasticity(project, m) for m in smats]) if mats or smats \
        else np.zeros((0, 6, 6))
    if ctx.dT is not None:
        cold = [m.name for m in mats + smats if m.alpha == 0.0]
        cold += [p["material"] for li in layups for p in li["plies"] if p["alpha"] == 0.0 and project.material(p["material"]).model
                 != "orthotropic"]                        # a carbon ply may have alpha = 0 on purpose
        if cold:
            raise DiscretizationError(f"material(s) {', '.join(dict.fromkeys(cold))} have no thermal expansion coefficient (alpha)")
        arrays.update(dT=ctx.dT, alpha=np.array([m.alpha for m in mats + smats]))
    dm = DiscreteModel(nodes, mesh.tets.astype(np.int64), tet_mat, Ctab, ctx.density, ctx.fixed, ctx.g, ctx.F, names,
                       sup, info, 6, arrays)
    from feab.analyses import _temperature                # temperature-dependent materials: the setting material_temperature
    others = {p["material"] for li in layups for p in li["plies"]} | ({m["material"] for m in beams.members} if beams else set())
    _temperature.settle(dm, mats + smats, [project.material(nm) for nm in sorted(others)])
    return dm


def moment_axes(ctx: ShellContext, beams) -> None:
    """A moment on a beam node that no shell shares is given in the member axes of the node (its *TRANSFORM). CalculiX
    applies such a moment through a mean-rotation constraint of the expanded section about the axis of each component
    (gen3dforc); about a global axis that is no axis of the section the moment comes out wrong (measured on a tube along
    (1, 1, 0): 1000 N mm about x acted as 1000 about x and 333 about y; RECT, BOX 10 - 15 %), about the member axes it is
    exact (measured). A node shared with a shell is a knot and takes any moment. A node held in global directions that
    depend on the axes (a roller) cannot take the member axes: refused."""
    n = len(ctx.fixed) // 6
    M = np.abs(ctx.F.reshape(n, 6, -1)[:, 3:]).max(axis=(1, 2))
    if not M.any():
        return
    keep = np.zeros(n, bool)
    keep[np.unique(ctx.shell_tris)] = True                  # knots: the shell carries the rotation
    for m in beams.members:
        R = np.array([m["axis"], m["y"], np.cross(m["axis"], m["y"])])
        for node in m["nodes"]:
            if M[node] == 0 or keep[node]:
                continue
            keep[node] = True
            if not np.allclose(ctx.T[node], np.eye(3), atol=1e-12) or not _frame_free(
                    ctx.fixed.reshape(n, 6)[node][None], ctx.g.reshape(n, 6)[node][None])[0]:
                raise DiscretizationError(f"member {m['name']!r}: a moment on a beam node that is held in some global "
                                          "directions only: CalculiX takes a moment on a beam node correctly only in its "
                                          "member axes; hold all translations (and rotations) there, or move the moment")
            ctx.T[node] = R.T                               # columns: the member axes x, y, z


def shell_parts(mesh) -> list[int]:
    """The shell parts of a mesh: the parts of its faces that have no tet10 (all parts of a surface mesh)."""
    solid = set(np.unique(mesh.tet_part).tolist())
    return sorted(set(np.unique(mesh.tri_parts[:, 0]).tolist()) - solid - {-1})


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


def _one_case(dm, k: int):
    """The discrete model with the load case k only (the arrays per case cut to it)."""
    import dataclasses
    arr = dict(dm.arrays)
    if "beam_accel" in arr:
        arr["beam_accel"] = arr["beam_accel"][k:k + 1]
    return dataclasses.replace(dm, F=dm.F[:, k:k + 1], case_names=[dm.case_names[k]], arrays=arr)


def _merge_cases(parts: list):
    """One ShellStaticResults of the results of single load cases (in their order)."""
    from feab.analyses.shell_static import ShellStaticResults
    r0 = parts[0]
    cat = lambda name: None if getattr(r0, name) is None else np.concatenate([getattr(p, name) for p in parts], axis=-1)  # noqa: E731
    info = dict(r0.info)
    info["balance"] = {k: v for p in parts for k, v in p.info["balance"].items()}
    if "beam_forces" in info:
        info["beam_forces"] = {k: v for p in parts for k, v in p.info["beam_forces"].items()}
    info["runs"] = len(parts)
    return ShellStaticResults([c for p in parts for c in p.case_names], cat("U"), cat("S"), cat("vm"),
                              {k: v for p in parts for k, v in p.reactions.items()},
                              {k: v for p in parts for k, v in p.equilibrium.items()}, info, None, cat("S_top"), cat("S_bot"),
                              cat("rotation"), r0.normal, {k: v for p in parts for k, v in (p.beam_forces or {}).items()} or None)


def solve_static(dm, threads: int = 0):
    from feab.analyses.shell_static import ShellStaticResults
    t0 = time.perf_counter()
    if not len(dm.case_names) or not (np.abs(dm.F).any() or np.abs(dm.g).any()):
        raise DiscretizationError("shell_static needs a load case with a load or a prescribed displacement")
    if len(dm.case_names) > 1 and len(dm.arrays.get("beam_trusses", ())):
        # CalculiX carries the force of a SPRINGA into the next step as a prestress (measured: the own weight after a case
        # with 100 N in the bar deflected 5.5 % less): one run per load case
        return _merge_cases([solve_static(_one_case(dm, k), threads) for k in range(len(dm.case_names))])
    wd, winfo, rinfo = run(dm, "static", threads)
    try:
        n, nc, tris = len(dm.nodes), len(dm.case_names), dm.arrays["shell_tris"]
        U, RF = ccs.read_dat_all(wd / f"{ccs.JOB}.dat", n, nc)
        beamed = "beam_elements" in dm.arrays
        layers, got, expanded, *bx = ccs.read_expanded(wd / f"{ccs.JOB}.frd", len(tris), ("DISP", "STRESS", "FORC"),
                                                       dm if beamed else None)
        beam_forces = _beams.section_forces(dm, bx[1], frd.read_dat_element_stresses(wd / f"{ccs.JOB}.dat"), U) if beamed \
            else None
        conn = ccs.faces(layers)
        disp, stress, forc = got["DISP"], got["STRESS"], got["FORC"]
        if not (len(disp) == len(stress) == len(forc) == nc):
            raise ccs.DeckError(f"the .frd output has not {nc} DISP, STRESS and FORC blocks")
        nrm = node_normals(dm.nodes, tris)
        t_el = dm.arrays["shell_t"]
        solid_nodes = None
        if len(dm.tets):
            on_shell = np.zeros(n, bool)
            on_shell[np.unique(tris)] = True
            solid_nodes = np.setdiff1d(np.unique(dm.tets), np.nonzero(on_shell)[0])
        per = np.stack([t_el, dm.arrays.get("shell_offset", 0 * t_el) * t_el], axis=1)
        t_node, ot_node = ccs.node_mean(tris, np.repeat(per[:, None, :], 6, axis=1), n).T
        St, Sb, rot = np.zeros((n, 6, nc)), np.zeros((n, 6, nc)), np.zeros((n, 3, nc))
        lam = laminate_results(dm, conn, disp) if "layups" in dm.info else None
        reactions, balance, moments = {}, {}, {}
        for k, name in enumerate(dm.case_names):
            St[:, :, k] = ccs.node_mean(tris, ccs.gather(stress[k], conn[:, TOP_], 6), n)[:, [0, 1, 2, 3, 5, 4]]
            Sb[:, :, k] = ccs.node_mean(tris, ccs.gather(stress[k], conn[:, BOT_], 6), n)[:, [0, 1, 2, 3, 5, 4]]
            du = ccs.node_mean(tris, ccs.gather(disp[k], conn[:, TOP_], 3) - ccs.gather(disp[k], conn[:, BOT_], 3), n)
            rot[:, :, k] = np.cross(nrm, du) / np.where(t_node > 0, t_node, np.inf)[:, None]
            if solid_nodes is not None:                       # mixed: the solid nodes keep their ids in the .frd
                Ss = ccs.gather(stress[k], solid_nodes + 1, 6)[:, [0, 1, 2, 3, 5, 4]]
                St[solid_nodes, :, k] = Sb[solid_nodes, :, k] = Ss
            reactions[name], balance[name], moments[name] = _balance(dm, RF[:, :, k], dm.F[:, k].reshape(n, 6), forc[k],
                                                                     layers, expanded, -ot_node[:, None] * nrm,
                                                                     bx[0] if bx else None)
    finally:
        if not dm.info.get("settings", {}).get("keep_files"):
            shutil.rmtree(wd, ignore_errors=True)
    worst = max(balance.values())
    if worst > equilibrium_tol(dm):
        hint = ("; a shell joined to a solid along a line is a hinge about that line (the solid nodes have no rotation): "
                "the model may be a mechanism under this load - hold the shell otherwise or join it over an area"
                if len(dm.tets) else "")
        if "beam_elements" in dm.arrays:
            hint += ("; a beam joined to a shell at one node turns freely about the shell normal (the expanded shell gives "
                     "the joint no stiffness about the normal): join it along a line of the shell (a stiffener), or to "
                     "two or more shell nodes")
        raise EquilibriumError(f"equilibrium check failed: imbalance {worst:.2e} (limit {equilibrium_tol(dm):.0e}){hint}")
    worst_m = max((m["moment_imbalance"] for m in moments.values() if m["moment_imbalance"] is not None), default=0.0)
    if worst_m > MOMENT_TOL:
        raise EquilibriumError(f"moment balance check failed: imbalance {worst_m:.2e} (limit {MOMENT_TOL:.0e})")
    info = {**ccx_info(winfo, rinfo, t0), "balance": moments, **dm.info, **({"laminate": lam} if lam else {}),
            **({"beam_forces": _beams.force_summary(beam_forces)} if beam_forces else {}),
            "note": "U (of the mid-surface point of a node) and RF from the .dat (7 significant digits); stresses, rotations and reaction "
                    "moments from the expanded C3D15 nodes in the .frd (6 significant digits); rotations about the shell "
                    "normal not given"}
    Sm = 0.5 * (St + Sb)
    vm = np.maximum(von_mises(St), von_mises(Sb))
    return ShellStaticResults(list(dm.case_names), U, Sm, vm, reactions, balance, info, None, St, Sb, rot, nrm, beam_forces)


TOP_, BOT_ = np.array(ccs.TOP), np.array(ccs.BOT)


def laminate_results(dm, conn: np.ndarray, disp: list) -> dict:
    """Ply stresses and the first-ply failure of the layup parts per case (`feab.kernel.laminate`): the in-plane strains of
    the bottom and top faces at the centroid of every element (tri6 gradient of the displacements of the expanded
    nodes in the layup axes e1, e2), linear through the thickness, the ply stresses (sigma1, sigma2, tau12) at the bottom
    and top face of every ply, the reserve factor R of the criterion (setting `failure_criterion`) where the ply
    material has strengths. Per case and part: the smallest R with its element, ply and face, and per ply the smallest R
    and the largest stresses."""
    from feab.kernel import laminate as lm
    crit = str(dm.info.get("settings", {}).get("failure_criterion") or "tsai_wu")
    tris, lay_el = dm.arrays["shell_tris"], dm.arrays["shell_layup"]
    out = {"criterion": crit, "note": "classical lamination theory at the element centroids (no transverse shear stress); "
                                      "R = the load factor to the first-ply failure", "cases": {}}
    for k, name in enumerate(dm.case_names):
        parts = {}
        for li, lay in enumerate(dm.info["layups"]):
            els = np.nonzero(lay_el == li)[0]
            e1, e2 = np.asarray(lay["e1"]), np.asarray(lay["e2"])
            X = dm.nodes[tris[els]]
            eb = lm.tri6_surface_strain(X, ccs.gather(disp[k], conn[els][:, BOT_], 3), e1, e2)
            et = lm.tri6_surface_strain(X, ccs.gather(disp[k], conn[els][:, TOP_], 3), e1, e2)
            plies = lay["plies"]
            Qs = [lm.reduced_stiffness(p["E1"], p["E2"], p["nu12"], p["G12"]) for p in plies]
            sig = lm.ply_stresses(eb, et, Qs, [p["thickness"] for p in plies], [p["angle"] for p in plies])   # (m, np, 2, 3)
            R = np.full(sig.shape[:3], np.inf)
            for j, p in enumerate(plies):
                if p["strengths"]:
                    R[:, j] = lm.reserve_factor(sig[:, j], p["strengths"], crit)
            per_ply = []
            for j, p in enumerate(plies):
                r = R[:, j]
                per_ply.append({"ply": j + 1, "material": p["material"], "angle": p["angle"],
                                "min_reserve_factor": float(r.min()) if p["strengths"] else None,
                                "max_abs_stress_MPa": [float(v) for v in np.abs(sig[:, j]).max(axis=(0, 1))]})
            rec = {"elements": int(len(els)), "plies": per_ply}
            if np.isfinite(R).any():
                e, j, f = np.unravel_index(int(np.argmin(R)), R.shape)
                rec.update({"min_reserve_factor": float(R[e, j, f]), "element": int(els[e]), "ply": int(j) + 1,
                            "face": ("bottom", "top")[f], "centroid": [float(v) for v in X[e, :3].mean(axis=0)],
                            "stress_ply_MPa": [float(v) for v in sig[e, j, f]]})
            parts[lay["part"]] = rec
        rs = [p["min_reserve_factor"] for p in parts.values() if "min_reserve_factor" in p]
        out["cases"][name] = {"parts": parts, "min_reserve_factor": min(rs) if rs else None}
    return out


SLOT_NODE = np.array([0, 1, 2, 0, 1, 2, 3, 4, 5, 0, 1, 2, 3, 4, 5])   # C3D15 slot -> its tri6 node


def _balance(dm, RF: np.ndarray, F: np.ndarray, forc, layers: np.ndarray, expanded, arm_load: np.ndarray, beam_x=None):
    """Reactions {support: [Fx Fy Fz Mx My Mz]} (moments about the origin; a node held by two supports counts for the first),
    the equilibrium measure (the residual of the free translations, as the other analyses, or the global force balance,
    the larger one) and the global moment balance of one case. F (n, 6) = nodal forces and moments; a nodal force acts on
    the mid-surface, at x + arm_load. A model with composite sections: CalculiX 2.23 writes no forces of the expanded
    nodes of a composite element (measured: zero), so the reaction moment is the one that balances the loads and the
    reaction forces (given for a single support only; the moment balance is then not a check: None). `beam_x` = (beam
    node ids, expanded node ids) of the B32R beams: their expanded-node forces give the reaction moments of held beam
    nodes as for the shells."""
    n = len(dm.nodes)
    fixed = dm.fixed.reshape(n, 6)
    held = fixed.any(axis=1)
    R = RF - F[:, :3]
    tr = np.asarray(dm.arrays.get("beam_trusses", np.zeros((0, 2))), np.int64).ravel()
    if len(tr):        # CalculiX evaluates a SPRINGA force on the deformed line (a second-order force along the bar at its
        Tn = dm.arrays["shell_frames"][tr]         # ends, measured): no reaction in the free directions of those nodes
        Rl_ = np.einsum("nji,nj->ni", Tn, R[tr])
        Rl_[~fixed[tr, :3]] = 0.0
        R[tr] = np.einsum("nij,nj->ni", Tn, Rl_)
    # moment of the forces of the expanded nodes (every layer) about their shell node: arm = the expanded node - the node
    tris, t_el = dm.arrays["shell_tris"], dm.arrays["shell_t"]
    v = np.broadcast_to(tris[:, None, SLOT_NODE], layers.shape).reshape(-1)
    xid = layers.reshape(-1)
    if beam_x is not None:
        v, xid = np.concatenate([v, beam_x[0]]), np.concatenate([xid, beam_x[1]])
    keep = held[v]
    _, u = np.unique(np.stack([v[keep], xid[keep]], axis=1), axis=0, return_index=True)
    v, xid = v[keep][u], xid[keep][u]
    eids, exyz = expanded
    lut = np.full(int(max(eids.max(initial=0), xid.max(initial=0))) + 1, -1, np.int64)
    lut[eids] = np.arange(len(eids))
    arm = exyz[lut[xid]] - dm.nodes[v]
    Mn = np.zeros((n, 3))
    np.add.at(Mn, v, np.cross(arm, ccs.gather(forc, xid, 3)))
    Mr = Mn - np.cross(arm_load, F[:, :3]) - F[:, 3:]                    # reaction moment about the node
    composite = "layups" in dm.info
    if composite:                                                         # no expanded-node forces: global balance
        Mr[:] = 0.0
        m_total = -(np.cross(dm.nodes + arm_load, F[:, :3]) + F[:, 3:]).sum(axis=0) - np.cross(dm.nodes[held], R[held]).sum(axis=0)
    owner = np.full(n, -1)
    out = {}
    for i, (lab, dofs) in enumerate(dm.support_dofs.items()):
        nodes = np.unique(dofs // 6)
        nodes = nodes[owner[nodes] < 0]
        owner[nodes] = i
        m = (np.cross(dm.nodes[nodes], R[nodes]) + Mr[nodes]).sum(axis=0)
        if composite:
            m = m + m_total if len(dm.support_dofs) == 1 else np.full(3, np.nan)
        out[lab] = [float(x) for x in np.concatenate([R[nodes].sum(axis=0), m])]
    # force scale: the forces and reactions, and the couples (moment / thickness) of the nodal moments and reaction moments
    scale = float(np.abs(F[:, :3]).sum() + np.abs(R[held]).sum()
                  + (np.abs(F[:, 3:]).sum() + np.abs(Mr[held]).sum()) / t_el.mean()) + 1e-300
    Rl = np.einsum("nji,nj->ni", dm.arrays["shell_frames"], R)             # in the node axes of the held DOFs
    free = ~fixed[:, :3]
    coupled = np.zeros(n, bool)                         # mixed: at a node shared by a shell and a solid CalculiX reports the
    if len(dm.tets):                                    # force of the expanded shell as RF (measured), not a residual
        coupled[np.intersect1d(np.unique(tris), np.unique(dm.tets))] = True
    if "beam_elements" in dm.arrays:                    # likewise a beam node on a mesh node (the joint), and the two
        bn = np.unique(dm.arrays["beam_elements"])      # nodes of a released end (the force of the tie)
        coupled[bn[bn < dm.info["beams"]["first_node"]]] = True
        coupled[np.asarray(dm.arrays["beam_ties"], np.int64).ravel()] = True
    coupled[tr] = True
    free &= ~coupled[:, None]
    resid = float(np.abs(Rl[free]).sum() / scale)
    fsum = F[:, :3].sum(axis=0) + R[held].sum(axis=0)
    x = dm.nodes - dm.nodes.mean(axis=0)                                  # moments about the centroid of the nodes
    mF, mR = np.cross(x + arm_load, F[:, :3]) + F[:, 3:], np.cross(x[held], R[held]) + Mr[held]
    msum = mF.sum(axis=0) + mR.sum(axis=0)
    size = float(np.linalg.norm(x.max(axis=0) - x.min(axis=0))) or 1.0
    mscale = float(np.linalg.norm(mF, axis=1).sum() + np.linalg.norm(mR, axis=1).sum()) + 1e-6 * size * scale
    return out, max(resid, float(np.linalg.norm(fsum)) / scale), {
        "force_residual_N": [float(c) for c in fsum], "moment_residual_Nmm": None if composite else [float(c) for c in msum],
        "moment_imbalance": None if composite else float(np.linalg.norm(msum) / mscale)}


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
        txt = frd.read_dat_text(dat)                                     # the .dat read once
        rows = frd.read_eigenvalues(dat, txt)
        k = len(rows)
        shapes = frd.read_dat(dat, "displacements", len(dm.nodes), k, txt)
        gamma = frd.mode_table(dat, "P A R T I C I P A T I O N   F A C T O R S", txt)[:k]
        meff = frd.mode_table(dat, "E F F E C T I V E   M O D A L   M A S S", txt)[:k]
        total = frd.mode_table(dat, "T O T A L   E F F E C T I V E   M A S S", txt)[0]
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
