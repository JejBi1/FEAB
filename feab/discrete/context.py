"""`Context`: what a feature (support, load, connection, probe) may do when it is discretized."""
from __future__ import annotations

import dataclasses as dc
import itertools

import numpy as np

from feab.discrete.model import ABS_ZERO, DiscretizationError
from feab.discrete.selections import (ShellSections, point_rules, resolve_selection, selection_edges, selection_points, selection_tris,
                                      shared_faces, shell_part_ids, shell_sections)
from feab.mesh import Mesh
from feab.model import Project, SchemaError


@dc.dataclass
class PointMass:
    """A point mass for the loads of a rotation: its faces (tri6), the point, the mass [t] and the inertia (3, 3) [t mm^2]."""
    label: str
    tris: np.ndarray
    point: np.ndarray
    mass: float
    J: np.ndarray


class Context:
    """What a feature may do when it is discretized."""

    def __init__(self, project: Project, mesh: Mesh, n_cases: int, physics: str = "structural", inputs: dict | None = None):
        self.project, self.mesh, self.physics = project, mesh, physics
        self.ncomp = 3 if physics == "structural" else 1
        nd = self.ncomp * len(mesh.nodes)
        self.fixed = np.zeros(nd, bool)
        self.g = np.zeros(nd)
        self.F = np.zeros((nd, max(n_cases, 1)))
        self.owner = np.full(nd, -1, np.int64)
        self.labels: list[str] = []
        self._clashes: dict[tuple[int, int], dict] = {}   # (first owner, later support) -> nodes and example values of a value clash
        self.case = -1                       # -1 while the supports are discretized
        self.case_values: dict[int, dict[int, float]] = {}   # case -> {DOF (extended numbering): value}: `set_case_values`
        self.inputs = inputs or {}
        self.totals: dict[int, dict[str, float]] = {}
        self.films: list[tuple[str, np.ndarray, float, float, dict | None]] = []        # (label, tris, h, ambient, curve)
        self.conductances: list[tuple[str, np.ndarray, np.ndarray, float]] = []         # (label, slave, master tris, h)
        self.radiations: list[tuple[str, np.ndarray, float, float, dict | None]] = []   # (label, tris, eps, ambient, curve)
        self.cavities: list[dict] = []          # cavity radiation: settings + (selection, tris, emissivity) per surface
        self.dT: np.ndarray | None = None
        self.T_refs: set = set()                 # strain-free reference temperatures of the temperature loads (None = not given)
        self.excitation: dict[int, list[dict]] = {}
        self.curved: list[tuple[int, np.ndarray, dict, str]] = []   # (case, load vector, curve, label) of the loads with a curve
        self.F_step: np.ndarray | None = None                  # the loads without a curve, made when the first curve comes
        self.g_curve = np.full(nd, -1, np.int32)               # thermal: index into g_curves of a time-varying prescribed value
        self.g_curves: list[dict] = []
        self.dT_step: np.ndarray | None = None                 # structural: the temperature changes without a curve
        self.dT_curved: list[tuple[int, np.ndarray, dict]] = []          # (case, dT, curve)
        self.dT_follow: list[tuple[int, np.ndarray, np.ndarray]] = []    # (case, times, dT frames (n, nt)) of a heat history
        self._sel: dict[str, np.ndarray] = {}
        self._density: np.ndarray | None = None
        self.constraints = None              # feab.kernel.constraints.Builder (rigid bodies, beams), made on first use
        self.accel: np.ndarray | None = None  # (3, nc) acceleration fields of the cases (inertia of the masses outside the mesh)
        self.accel_curved: list[tuple[int, np.ndarray, dict]] = []   # (case, a, curve) of the accelerations with a curve
        self.probes: list[tuple[str, np.ndarray, np.ndarray, dict]] = []   # (name, nodes, weights, description) of the probes
        self.contacts: list[dict] = []       # contact pairs (feab_plugins/contact.py; nonlinear_static only)
        self.analysis_type = ""              # type of the analysis being discretized (set by `build`)
        self.split_alias: np.ndarray | None = None   # open weld roots, contacts: original node of every extra node (feab.mesh.split)
        self.split_part: np.ndarray | None = None    # part whose elements use every extra node
        self.split_share: np.ndarray | None = None   # rows (extra node i, part q): part q uses that copy too
        self.reaction_dofs: dict[str, set[int]] = {}  # support label -> DOFs tied by its equations (their reaction is summed)
        self.rigid_faces: dict[tuple, int] = {}      # (selection, reference point) -> pair of a rigid face
        self.notes: dict[str, set] = {}              # "tied:<label>" / "skipped:<label>" -> what `warnings` reports
        self.blocks = None                   # feab.kernel.blocks.Collector (springs, point and surface masses), on first use
        self.point_masses: list[PointMass] = []     # the point masses (their loads under a rotation)
        self.reports: dict[str, list] = {}           # result info that features write (kind -> rows)
        self.memo: dict = {}                         # expensive intermediate results that several features share
        self._shells: ShellSections | None | bool = False   # `shells`, read on first use

    def on_mesh(self, values: np.ndarray) -> np.ndarray:
        """Nodal values (first axis = nodes) of the unsplit mesh, for example the temperatures of a heat analysis without
        welds, on the nodes of this (split) mesh: an extra node takes the value of its original node."""
        v = np.asarray(values)
        a = self.split_alias
        if a is None or len(v) != len(self.mesh.nodes) - len(a):
            return v
        return np.concatenate([v, v[a]])

    def constraint_builder(self):
        """Constraint equations between nodes (rigid bodies, beam elements on extra nodes); structural only."""
        if self.physics != "structural":
            raise DiscretizationError("constraint equations between nodes belong to a structural analysis")
        if self.constraints is None:
            from feab.kernel.constraints import Builder
            self.constraints = Builder(self.mesh.nodes)
        return self.constraints

    # geometry access
    def faces(self, selection: str) -> np.ndarray:
        """Mesh faces of a selection: tri6 connectivity, or (k, 8) quad8 / padded tri6 on a hex mesh (`Mesh.surface`)."""
        if selection not in self._sel:
            sel = self.selection_of(selection)
            if (sel.edges or sel.points) and not sel.faces:
                raise DiscretizationError(f"selection {selection!r} holds curves or points; this feature needs faces")
            self._sel[selection] = resolve_selection(sel, self.mesh)
        return self.mesh.surface[0][self._sel[selection]]

    @property
    def shells(self) -> ShellSections | None:
        """The thin (shell) parts of the mesh with their thickness; None without."""
        if self._shells is False:
            self._shells = shell_sections(self.project, self.mesh)
        return self._shells

    def sided_faces(self, selection: str, side: str = "top") -> np.ndarray:
        """Faces of a selection with the shell faces on the given side: `top` = the side of the surface normal (the faces as
        they are), `bottom` = the other side (the faces reversed), `both` = both. The faces of solids have one side."""
        tris = self.faces(selection)
        if side == "top":
            return tris
        thin = np.isin(self.mesh.tri_parts[self._sel[selection], 0], shell_part_ids(self.mesh))
        if not thin.any():
            raise DiscretizationError(f"selection {selection!r}: the side {side!r} needs faces of shell parts; the selection has "
                                      "only faces of solids")
        back = tris[thin][:, [0, 2, 1, 5, 4, 3]]
        return np.concatenate([tris, back]) if side == "both" else np.concatenate([tris[~thin], back])

    def rule_nodes(self, selection: str) -> np.ndarray:
        """`nodes_of`, and on shell parts every node that satisfies the plane / box / sphere rules by itself (a plane through
        an edge of a shell takes the edge, as the shell supports)."""
        sel = self.selection_of(selection)
        thin = shell_part_ids(self.mesh)
        if not len(thin) or not sel.has_point_rules or ((sel.edges or sel.points) and not sel.faces):
            return self.nodes_of(selection)
        on = selection_tris(sel, self.mesh, rules=False) & np.isin(self.mesh.tri_parts[:, 0], thin)
        n = np.unique(self.mesh.tris[on])
        n = n[point_rules(sel, self.mesh.nodes[n])]
        if not len(n):
            return self.nodes_of(selection)
        try:
            return np.union1d(n, self.nodes_of(selection))
        except DiscretizationError:                            # no whole face: the edge alone
            return n

    def face_index(self, selection: str) -> np.ndarray:
        """Indices of the mesh faces of a selection."""
        self.faces(selection)
        return self._sel[selection]

    def selection_of(self, selection: str):
        """The Selection of a name (a DiscretizationError when it does not exist)."""
        try:
            return self.project.selection(selection)
        except SchemaError as e:
            raise DiscretizationError(str(e)) from None

    def edges(self, selection: str) -> np.ndarray:
        """Line3 elements (end, end, middle) of the curves of a selection."""
        sel = self.selection_of(selection)
        idx = selection_edges(sel, self.mesh)
        if not len(idx):
            raise DiscretizationError(f"selection {selection!r} has no curve in the mesh"
                                      + ("" if len(self.mesh.edges) else " (the mesh has no curves: mesh the geometry again)"))
        return self.mesh.edges[idx]

    def points(self, selection: str) -> np.ndarray:
        """Nodes of the geometry points of a selection."""
        sel = self.selection_of(selection)
        out = selection_points(sel, self.mesh)
        if not len(out):
            raise DiscretizationError(f"selection {selection!r} has no point in the mesh"
                                      + ("" if len(self.mesh.vertex_node) else " (the mesh has no points: mesh the geometry again)"))
        return out

    def nodes_of(self, selection: str) -> np.ndarray:
        """All nodes of a selection: of its faces, of its curves and its points."""
        sel = self.selection_of(selection)
        parts = []
        if sel.faces or not (sel.edges or sel.points):
            parts.append(self.faces(selection).ravel())
        if sel.edges:
            parts.append(self.edges(selection).ravel())
        if sel.points:
            parts.append(self.points(selection))
        out = np.unique(np.concatenate(parts))
        return out[1:] if len(out) and out[0] < 0 else out             # the padding of the faces of a hex mesh

    def elements_of(self, parts: list[str]) -> np.ndarray:
        """Element indices of parts (all elements for an empty list)."""
        if not parts:
            return np.arange(len(self.mesh.elements))
        try:
            idx = [self.mesh.part_index(p) for p in parts]
        except Exception as e:
            raise DiscretizationError(str(e)) from None
        return np.nonzero(np.isin(self.mesh.element_part, idx))[0]

    def part_nodes(self, parts: list[str]) -> np.ndarray:
        """Nodes of the elements of parts (all elements for an empty list)."""
        n = np.unique(self.mesh.elements[self.elements_of(parts)])
        return n[n >= 0]                                    # a hex mesh: -1 = padding

    @property
    def density(self) -> np.ndarray:
        if self._density is None:
            solid = set(np.unique(self.mesh.element_part).tolist())
            rho = np.array([self.project.material_of(p).rho if i in solid else 0.0 for i, p in enumerate(self.mesh.part_names)])
            self._density = rho[self.mesh.element_part]
        return self._density

    def input(self, analysis: str):
        """Results of a linked analysis (solved before this one by the session)."""
        if analysis not in self.inputs:
            raise DiscretizationError(f"the results of analysis {analysis!r} are not available (is it solved and linked?)")
        return self.inputs[analysis]

    # contributions
    def fix(self, label: str, nodes: np.ndarray, comps=None, values=None, curve: dict | None = None) -> None:
        """Constrain components of nodes (`values`: one value per component, or an array with one value per node); a DOF
        already held by another support keeps its first owner and its first value.
        When the later support prescribes another value (faces that share an edge), the first value stays and one warning
        per pair of supports is made (`warnings`). `curve` (thermal time integration): the value is value * a(t); the last
        support written to a DOF sets its curve (a DOF that kept the first value also keeps the first curve)."""
        comps = tuple(range(self.ncomp)) if comps is None else tuple(comps)
        values = (0.0,) * len(comps) if values is None else tuple(values)
        if label not in self.labels:
            self.labels.append(label)
        li = self.labels.index(label)
        ci = -1
        if curve is not None:
            self.g_curves.append(dict(curve))
            ci = len(self.g_curves) - 1
        tied = self._tied_dofs()
        nodes = np.asarray(nodes, np.int64)
        for c, v in zip(comps, values):
            d = self.ncomp * nodes + c
            v = np.broadcast_to(np.asarray(v, float), d.shape).copy()      # one value, or one per node
            if tied is not None and tied[d].any():             # a DOF that an equation ties already stays tied
                self.notes.setdefault(f"tied:{label}", set()).update((d[tied[d]] // self.ncomp).tolist())
                v = v[~tied[d]]
                d = d[~tied[d]]
            held = self.fixed[d]
            keep_first = np.zeros(len(d), bool)
            if held.any():
                old = self.g[d[held]]
                vh = v[held]
                clash = np.abs(old - vh) > 1e-12 * np.maximum(np.abs(old), np.abs(vh))
                if clash.any():
                    keep_first[np.nonzero(held)[0][clash]] = True
                    dk = d[held][clash]
                    for o in np.unique(self.owner[dk]):
                        sel = self.owner[dk] == o
                        rec = self._clashes.setdefault((int(o), li), {"nodes": set(), "first": float(self.g[dk[sel][0]]),
                                                                      "later": float(vh[clash][sel][0])})
                        rec["nodes"].update((dk[sel] // self.ncomp).tolist())
            new = ~held
            self.owner[d[new]] = li
            self.fixed[d] = True
            self.g[d[new]] = v[new]                              # a held DOF keeps its first value
            self.g_curve[d[~keep_first]] = ci

    def _tied_dofs(self) -> np.ndarray | None:
        """(ndof,) bool: the DOFs that a constraint equation makes dependent (None without equations)."""
        b = self.constraints
        if b is None or not b.dep_owner:
            return None
        out = np.zeros(len(self.fixed), bool)
        out[np.fromiter(b.dep_owner, np.int64)] = True
        return out

    def fix_local(self, label: str, nodes: np.ndarray, axes: np.ndarray, comps, values) -> None:
        """Hold components of nodes in local axes: `axes` (k, 3, 3) rows = the local directions at each node, `comps` = the
        local indices held, `values` = their prescribed values [mm]. A local direction along a global axis is a plain `fix`.
        Otherwise the node gets constraint equations among its own DOFs, Q u = v: u_S = Q_S^-1 (v - Q_h g_h - Q_I u_I), the
        dependent global components S = the best pivots among its free ones, h = components another support holds, I = the
        rest (structural analyses with the capability "constraints"). A node that another feature has tied already, or whose
        free components cannot carry the condition, is skipped (a warning names how many)."""
        comps, values = list(comps), np.asarray(values, float)
        nodes = np.asarray(nodes, np.int64)
        if not len(comps):
            return
        Q = np.asarray(axes, float)[:, comps]                 # (n, k, 3) the held local directions
        if len(comps) == 3:                                   # every direction held: u = Q^T v in global axes
            u = np.einsum("nkj,k->nj", Q, values)
            self.fix(label, nodes, (0, 1, 2), [u[:, 0], u[:, 1], u[:, 2]])
            return
        j = np.argmax(np.abs(Q), axis=2)                      # (n, k) the global axis of every held direction
        sgn = np.sign(np.take_along_axis(Q, j[..., None], axis=2)[..., 0])
        plain = (np.abs(np.abs(np.take_along_axis(Q, j[..., None], axis=2)[..., 0]) - 1.0) < 1e-12).all(axis=1)
        for key in {tuple(r) for r in np.concatenate([j, sgn], axis=1)[plain].tolist()}:   # one fix per (axes, signs)
            js, ss = key[:len(comps)], key[len(comps):]
            grp = nodes[plain & (np.concatenate([j, sgn], axis=1) == key).all(axis=1)]
            self.fix(label, grp, [int(x) for x in js], [s_ * v for s_, v in zip(ss, values)])
        skipped = 0
        for i in np.nonzero(~plain)[0]:
            n, Q_ = nodes[i], Q[i]
            dofs = 3 * int(n) + np.arange(3)
            b = self.constraint_builder()
            if any(b.is_dependent(d) for d in dofs) or int(n) in b.owner:
                skipped += 1
                continue
            held = self.fixed[dofs]
            free = [c for c in range(3) if not held[c]]
            rhs = values - Q_[:, held] @ self.g[dofs][held]
            best, S = 0.0, None
            for S_ in itertools.combinations(free, len(comps)):
                det = abs(np.linalg.det(Q_[:, list(S_)]))
                if det > best + 1e-12:
                    best, S = det, list(S_)
            if S is None or best < 1e-6:
                skipped += 1
                continue
            inv = np.linalg.inv(Q_[:, S])
            I = [c for c in free if c not in S]
            C = inv @ Q_[:, I] if I else np.zeros((len(S), 0))
            off = inv @ rhs
            for r, s_ in enumerate(S):
                b.equation(dofs[s_], [(dofs[c], -C[r, q]) for q, c in enumerate(I) if abs(C[r, q]) > 1e-14], off[r], label)
            self.add_reaction_dofs(label, dofs)
        if label not in self.labels:
            self.labels.append(label)
        if skipped:
            self.notes.setdefault(f"skipped:{label}", set()).add(skipped)

    def rigid_face(self, selection: str, point, label: str, share: bool = False) -> int:
        """The faces of a selection made rigid about a reference point (a pair of extra nodes, `Builder.rigid_body`); the same
        selection and point give the same pair (a rigid remote load in several load cases). Components that a support
        holds already stay held. `share`: the selection made rigid already at another point is the same rigid body: its
        pair (a point mass with its centre of gravity off the reference point of a remote support; `rigid_point` gives
        the point of the pair). -> the pair."""
        key = (selection, tuple(np.round(np.asarray(point, float), 9)))
        if share and key not in self.rigid_faces:
            for (sel, _), pr in self.rigid_faces.items():
                if sel == selection:
                    return pr
        if key not in self.rigid_faces:
            nodes = self.nodes_of(selection)
            from feab.kernel.constraints import ConstraintError
            try:
                self.rigid_faces[key] = self.constraint_builder().rigid_body(nodes, point, label, fixed=self.fixed)
            except ConstraintError as e:
                raise DiscretizationError(f"{label}: {e}") from None
        return self.rigid_faces[key]

    def rigid_point(self, pair: int) -> np.ndarray:
        """The reference point of a pair of `rigid_face`."""
        return np.asarray(self.constraint_builder().extra[2 * pair], float)

    @property
    def warnings(self) -> list[str]:
        """One text per pair of supports that prescribed different values at the same degrees of freedom, and per support
        that left nodes to an equation of another feature."""
        out = [f"supports {self.labels[o]!r} and {self.labels[li]!r} prescribe different values ({r['first']:.6g} and "
               f"{r['later']:.6g}) at {len(r['nodes'])} shared node(s) (faces that share an edge): the value of "
               f"{self.labels[o]!r} (the first) is kept; give the shared edge to one support to decide it" for (o, li), r in self._clashes.items()]
        for k, v in self.notes.items():
            kind, label = k.split(":", 1)
            if kind == "tied":
                out.append(f"support {label!r}: {len(v)} node(s) are tied by a constraint equation of another feature (a rigid "
                           "face, a support in local axes) and keep it")
            elif kind == "skipped":
                out.append(f"support {label!r}: {sum(v)} node(s) skipped: another feature ties them already, or their free "
                           "components cannot carry the condition (held by other supports)")
            elif kind == "note":                                 # a text of a feature (`Context.note`)
                out.append(label)
        return out

    def note(self, text: str) -> None:
        """A warning of a feature for the results (once per text)."""
        self.notes.setdefault(f"note:{text}", set())

    def set_case_values(self, label: str, dofs, values) -> None:
        """The value of DOFs that a support holds, in the current load case only (a remote displacement in one step of a
        nonlinear analysis): the support decides which DOFs are held, a load case may change the value. `dofs` in the
        extended numbering (mesh DOFs, then the extra nodes of `constraint_builder`). Only the analysis types with the
        capability "case_values" take them (`build`)."""
        if self.case < 0:
            raise DiscretizationError(f"{label}: a value of a load case belongs to a load case, not to the supports")
        nm = len(self.fixed)
        held_extra = self.constraints.held if self.constraints is not None else {}
        vals = self.case_values.setdefault(self.case, {})
        for d, v in zip(np.asarray(dofs, np.int64).ravel().tolist(), np.broadcast_to(np.asarray(values, float), np.shape(dofs)).ravel()):
            held = bool(self.fixed[d]) if d < nm else d in held_extra
            if not held:
                raise DiscretizationError(f"{label}: the DOF is not held by a support; a load case can only change the value "
                                          "of a held DOF (add the support - displacement, remote_support - that holds it)")
            vals[int(d)] = float(v)

    def add_load(self, f: np.ndarray, label: str = "", curve: dict | None = None) -> None:
        """A nodal load of the current case. `curve` (JSON of a load-time curve) = the time integrations multiply this load
        by its own factor a(t); `F` (what the other analyses use) always holds the load at factor 1."""
        if self.case < 0:
            raise DiscretizationError("a load can only be added inside a load case")
        if curve is not None:
            if self.F_step is None:
                self.F_step = self.F.copy()
            self.curved.append((self.case, np.array(f, float), dict(curve), label))
        elif self.F_step is not None:
            self.F_step[:, self.case] += f
        self.F[:, self.case] += f
        if label:
            t = self.totals.setdefault(self.case, {})
            t[label] = t.get(label, 0.0) + float(f.sum())

    def _thermal_boundary(self, what: str) -> None:
        """A thermal boundary condition that changes the matrix: refused in a structural analysis and in a load case."""
        if self.physics != "thermal":
            raise DiscretizationError(f"{what} belongs to a thermal analysis")
        if self.case >= 0:
            raise DiscretizationError(f"{what} changes the matrix: put it among the boundary conditions, not in a load case")

    def add_film(self, label: str, tris: np.ndarray, h: float, ambient: float, curve: dict | None = None) -> None:
        """Thermal: convection h (T - ambient) on faces [h in mW/(mm^2 K)]; it changes the matrix, so boundary conditions only.
        `curve`: the ambient temperature of a transient heat analysis is ambient * a(t)."""
        self._thermal_boundary("a film condition")
        self.films.append((label, tris, float(h), float(ambient), None if curve is None else dict(curve)))

    def add_conductance(self, label: str, slave: np.ndarray, master: np.ndarray, h: float) -> None:
        """Thermal: contact conductance h (T_slave - T_master) between two face sets that share no node [h in mW/(mm^2 K)];
        it changes the matrix, so boundary conditions only."""
        self._thermal_boundary("a contact conductance")
        if np.intersect1d(slave, master).size:
            raise DiscretizationError(f"contact conductance {label!r}: the faces share mesh nodes (the parts are bonded); "
                                      "mesh the two parts apart")
        self.conductances.append((label, slave, master, float(h)))

    def add_radiation(self, label: str, tris: np.ndarray, emissivity: float, ambient: float, curve: dict | None = None) -> None:
        """Thermal: radiation eps sigma (T^4 - T_ambient^4) to the ambient on faces [ambient in degC]; nonlinear in T, so it
        is a boundary condition (the analyses iterate on it)."""
        self._thermal_boundary("a radiation condition")
        if not 0.0 <= emissivity <= 1.0:
            raise DiscretizationError(f"radiation {label!r}: the emissivity must be between 0 and 1")
        if ambient + ABS_ZERO <= 0.0:
            raise DiscretizationError(f"radiation {label!r}: the ambient temperature is below absolute zero")
        for cav in self.cavities:
            for sel, t, _ in cav["surfaces"]:
                if shared_faces(tris, t):
                    raise DiscretizationError(f"radiation {label!r}: faces of {sel!r} are also in {cav['label']!r}; a face "
                                              "radiates either to the ambient or in a cavity, not in both (it would count twice)")
        self.radiations.append((label, tris, float(emissivity), float(ambient), None if curve is None else dict(curve)))

    def add_cavity(self, label: str, surfaces: list[tuple[str, np.ndarray, float]], **settings) -> None:
        """Thermal: grey diffuse radiation between the faces `surfaces` [(selection, tris, emissivity)] of one enclosure
        (view factors, radiosity; feab.kernel.cavity). `settings`: closed, space_temperature [degC], patch_size [mm],
        max_patches, rays, obstruction. Nonlinear in T: a boundary condition."""
        self._thermal_boundary("a cavity radiation")
        for sel, _, eps in surfaces:
            if not 0.0 <= eps <= 1.0:
                raise DiscretizationError(f"cavity radiation {label!r}: the emissivity of {sel!r} must be between 0 and 1")
        for i, (sa, ta, _) in enumerate(surfaces):
            for sb, tb, _ in surfaces[i + 1:]:
                if shared_faces(ta, tb):
                    raise DiscretizationError(f"cavity radiation {label!r}: the selections {sa!r} and {sb!r} share faces; "
                                              "every face must be in one selection only")
            for rl, tr, *_ in self.radiations:
                if shared_faces(ta, tr):
                    raise DiscretizationError(f"cavity radiation {label!r}: faces of {sa!r} are also under the radiation "
                                              f"{rl!r}; a face radiates either to the ambient or in a cavity, not in both")
            for cav in self.cavities:
                for sc, tc, _ in cav["surfaces"]:
                    if shared_faces(ta, tc):
                        raise DiscretizationError(f"cavity radiation {label!r}: faces of {sa!r} are also in "
                                                  f"{cav['label']!r} ({sc!r})")
        if not settings["closed"] and settings["space_temperature"] + ABS_ZERO < 0.0:
            raise DiscretizationError(f"cavity radiation {label!r}: the space temperature is below absolute zero")
        self.cavities.append({"label": label, "surfaces": [(s, np.asarray(t, np.int64), float(e)) for s, t, e in surfaces],
                              **settings})

    def add_reaction_dofs(self, label: str, dofs) -> None:
        """A support held by constraint equations (local axes, rigid faces, cyclic symmetry): its reaction is the sum over
        these DOFs."""
        self.reaction_dofs.setdefault(label, set()).update(int(d) for d in np.asarray(dofs).ravel())
        if label not in self.labels:
            self.labels.append(label)

    def add_point_mass(self, pm: "PointMass") -> None:
        """Record a point mass (its blocks are added by the feature), for the loads of a rotation."""
        self.point_masses.append(pm)

    def add_block(self, label: str, dofs, K=None, M=None, local: bool = False) -> None:
        """Dense stiffness and / or mass blocks on DOFs (extended numbering: mesh DOFs, then the extra nodes of the constraint
        equations), outside the tet10 elements (`feab.kernel.blocks`): `dofs` (d,) or (k, d), K / M (d, d) or (k, d, d);
        `local` = every block lies on one mesh face (the pattern couples its nodes already). Structural, before the loads
        (supports, connections)."""
        if self.physics != "structural":
            raise DiscretizationError(f"{label}: stiffness and mass blocks belong to a structural analysis")
        if self.case >= 0:
            raise DiscretizationError(f"{label}: stiffness and mass blocks belong to the supports or connections, not to a load case")
        from feab.kernel.blocks import BlockError, Collector
        if self.blocks is None:
            self.blocks = Collector()
        try:
            self.blocks.add(label, dofs, K, M, local)
        except BlockError as e:
            raise DiscretizationError(str(e)) from None

    def block_inertia(self, a, skip=()) -> np.ndarray:
        """Mesh nodal loads M_b r of the mass blocks on mesh DOFs under the acceleration `a`: a vector (3,) (uniform) or a
        field a(x (k, 3)) -> (k, 3); `skip` = labels left out (point masses, whose rotation loads are their own)."""
        n3 = 3 * len(self.mesh.nodes)
        f = np.zeros(n3)
        if self.blocks is None:
            return f
        acc = (a(self.mesh.nodes) if callable(a) else np.broadcast_to(np.asarray(a, float), self.mesh.nodes.shape)).ravel()
        skip = {self.blocks.labels.index(x) for x in skip if x in self.blocks.labels}
        for d, M, li, _ in self.blocks.batches["M"]:
            m = d < n3
            if li in skip or not m.any():
                continue
            f_b = np.einsum("kij,kj->ki", M, np.where(m, acc[np.minimum(d, n3 - 1)], 0.0))
            np.add.at(f, d[m], f_b[m])
        return f

    def add_excitation(self, kind: str, data: dict) -> None:
        """Response analyses: a base excitation of the current load case (kind sine | psd | srs, JSON data)."""
        if self.case < 0:
            raise DiscretizationError("an excitation belongs to a load case")
        self.excitation.setdefault(self.case, []).append({"kind": kind, **data})

    def add_acceleration(self, a, curve: dict | None = None) -> None:
        """Structural: record an acceleration field a [mm/s^2] of the current case, so that masses outside the mesh (bolt
        shanks, heads, nuts, washers on extra nodes) get the inertia load rho a too; the mesh load itself is `add_load`.
        `accel` holds every field (statics: factor 1); the time integrations take a field with a `curve` as a(t) a."""
        if self.physics != "structural" or self.case < 0:
            raise DiscretizationError("an acceleration belongs to a load case of a structural analysis")
        if self.accel is None:
            self.accel = np.zeros((3, self.F.shape[1]))
        self.accel[:, self.case] += np.asarray(a, float)
        if curve is not None:
            self.accel_curved.append((self.case, np.asarray(a, float).copy(), dict(curve)))
        if self.blocks is not None:                            # the mass blocks on mesh DOFs (surface mass, distributed point mass)
            f = self.block_inertia(a)
            if np.any(f):
                self.add_load(f, curve=curve)

    def add_probe(self, name: str, nodes: np.ndarray, weights: np.ndarray, meta: dict) -> None:
        """A probe (`feab.post.probes`): the response = sum of weights times the nodal values; structural only."""
        if self.physics != "structural":
            raise DiscretizationError("a probe belongs to a structural analysis")
        if any(p[0] == name for p in self.probes):
            raise DiscretizationError(f"probe name {name!r} used twice")
        self.probes.append((name, np.asarray(nodes, np.int64), np.asarray(weights, float), dict(meta)))

    def add_temperature_change(self, dT: np.ndarray, curve: dict | None = None, follow: tuple | None = None,
                               T_ref: float | None = None) -> None:
        """Structural: nodal temperature change T - T_ref of the current load case (adds up). The time integrations take
        `curve` = a(t) dT, or `follow` = (times (nt,), dT frames (n, nt)) linear between the frames, end frame after the
        last; `dT` (what the other analyses use) is the change at factor 1 / at the time of the feature. `T_ref` = the
        strain-free temperature of the load: the absolute temperature T_ref + dT reaches temperature-dependent materials."""
        if self.physics != "structural" or self.case < 0:
            raise DiscretizationError("a temperature change belongs to a load case of a structural analysis")
        self.T_refs.add(None if T_ref is None else float(T_ref))
        if self.dT is None:
            self.dT = np.zeros((len(self.mesh.nodes), self.F.shape[1]))
        if curve is not None or follow is not None:
            if self.dT_step is None:
                self.dT_step = self.dT.copy()
            if curve is not None:
                self.dT_curved.append((self.case, np.array(dT, float), dict(curve)))
            else:
                self.dT_follow.append((self.case, np.asarray(follow[0], float), np.asarray(follow[1], float)))
        elif self.dT_step is not None:
            self.dT_step[:, self.case] += dT
        self.dT[:, self.case] += dT
