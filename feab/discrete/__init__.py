"""DiscreteModel: the one input of every analysis and backend, made from the project model and the mesh.

Features translate themselves into it through `Context` (constraints, nodal loads, films, temperature changes); no
analysis reads the project features directly. Results of linked analyses reach the features through `Context.input`,
so the discrete model already carries everything it took from them (for example the nodal temperatures).

Structural: 3 DOFs per node (ux uy uz), `Ctab` = 6x6 elasticity per material. Thermal: 1 DOF per node (T), `Ctab` =
3x3 conductivity per material in mW/(mm K); the other arrays are in `arrays`.

Layering: this layer knows no analysis type, no post-processing and no plugin. What an analysis type can take from the
discretization (`CAPABILITIES`: "constraints" = constraint equations between nodes, "probes") reaches `build` as a set of
names (filled by `feab.analyses`, or passed by the caller), and a feature that needs a step after the arrays are made
(for example the bolt: the interface regions of the clamp force) has a classmethod `finalize(ctx, analysis, arrays, info)`,
called once per feature class of the analysis at the end of `build` (like `split_pieces` at its start).
"""
from __future__ import annotations

import dataclasses as dc
import itertools
import json
from pathlib import Path

import numpy as np

from feab.mesh import Mesh
from feab.mesh.rules import satisfies
from feab.model import Analysis, Project, SchemaError, Selection


class DiscretizationError(ValueError):
    pass


MASS_LOAD_TEXT = ("analysis {name!r} ({type}), case {case!r}: the load {kind!r} follows the mass, and the design changes the mass: "
                  "the force of the full solid would be wrong. Give the loads that the layout carries as forces")
CAPABILITIES: dict[str, frozenset[str]] = {}     # analysis type -> its capabilities; `feab.analyses` fills it when it is imported


# engineering units of the model -> units of the kernel (mm, s, t, N, mW = N mm/s)
W = 1e3          # W -> mW
W_M2 = 1e-3      # W/m^2 -> mW/mm^2, also W/(m^2 K) -> mW/(mm^2 K)
W_MK = 1.0       # W/(m K) -> mW/(mm K)
J_KGK = 1e6      # J/(kg K) -> N mm/(t K); rho [t/mm^3] * cp -> mW s/(mm^3 K)
SIGMA_SB = 5.670374419e-8 * W_M2   # Stefan-Boltzmann constant (CODATA 2018, exact in SI) W/(m^2 K^4) -> mW/(mm^2 K^4)
ABS_ZERO = 273.15                  # degC -> K


@dc.dataclass
class DiscreteModel:
    nodes: np.ndarray            # (n, 3)
    tets: np.ndarray             # (m, 10)
    mat_of: np.ndarray           # (m,) index into Ctab
    Ctab: np.ndarray             # (k, 6, 6) elasticity | (k, 3, 3) conductivity
    density: np.ndarray          # (m,) t/mm^3
    fixed: np.ndarray            # (ndof,) bool
    g: np.ndarray                # (ndof,) prescribed values
    F: np.ndarray                # (ndof, nc) external nodal loads per load case
    case_names: list[str]
    support_dofs: dict[str, np.ndarray]   # support label -> constrained DOFs it owns
    info: dict = dc.field(default_factory=dict)
    ncomp: int = 3               # DOFs per node
    arrays: dict = dc.field(default_factory=dict)   # physics-specific arrays (dT, alpha, capacity, film_*)

    @property
    def ndof(self) -> int:
        return self.ncomp * len(self.nodes)

    @property
    def supported(self) -> bool:
        """Held against rigid motion by something: fixed DOFs, supports by equations (local axes, rigid faces), held reference
        points of remote supports or surface springs (a free body has none of them)."""
        a = self.arrays
        return bool(self.fixed.any() or any(len(d) for d in self.support_dofs.values())
                    or np.any(a.get("con_extra_fixed", False)) or "blk_K_ptr" in a)

    def save(self, path: str | Path) -> None:
        names = list(self.support_dofs)
        np.savez(path, nodes=self.nodes, tets=self.tets, mat_of=self.mat_of, Ctab=self.Ctab, density=self.density, fixed=self.fixed,
                 g=self.g, F=self.F, **{f"sup{i}": self.support_dofs[n] for i, n in enumerate(names)},
                 **{f"a_{k}": v for k, v in self.arrays.items()},
                 meta=np.array(json.dumps({"cases": self.case_names, "supports": names, "info": self.info, "ncomp": self.ncomp})))

    @classmethod
    def load(cls, path: str | Path) -> "DiscreteModel":
        with np.load(path, allow_pickle=False) as z:
            meta = json.loads(str(z["meta"]))
            sup = {n: z[f"sup{i}"] for i, n in enumerate(meta["supports"])}
            arrays = {k[2:]: z[k] for k in z.files if k.startswith("a_")}
            return cls(z["nodes"], z["tets"], z["mat_of"], z["Ctab"], z["density"], z["fixed"], z["g"], z["F"], meta["cases"], sup,
                       meta["info"], int(meta.get("ncomp", 3)), arrays)


def elasticity(project: Project, m) -> np.ndarray:
    """6 x 6 elasticity of a material in global axes: isotropic from E, nu; orthotropic from its constants in the axes of its
    `orientation` (a rectangular coordinate system, '' = global)."""
    from feab.kernel.elements import iso_C, ortho_C, rotate_C
    if m.model != "orthotropic":
        return iso_C(m.E, m.nu)
    try:
        C = ortho_C(m.E, m.E2, m.E3, m.nu, m.nu13, m.nu23, m.G12, m.G13, m.G23)
    except ValueError as e:
        raise DiscretizationError(f"material {m.name!r}: {e}") from None
    return rotate_C(C, _material_axes(project, m))


def conductivity(project: Project, m) -> np.ndarray:
    """3 x 3 conductivity [mW/(mm K)] of a material in global axes (orthotropic: k, k2, k3 along its axes; 0 = k)."""
    if m.model != "orthotropic" or (m.k2 in (0.0, m.k) and m.k3 in (0.0, m.k)):
        return m.k * W_MK * np.eye(3)
    R = _material_axes(project, m)
    return W_MK * R.T @ np.diag([m.k, m.k2 or m.k, m.k3 or m.k]) @ R


def _material_axes(project: Project, m) -> np.ndarray:
    if not m.orientation:
        return np.eye(3)
    from feab.kernel.csys import axes
    try:
        cs = project.csys(m.orientation)
    except SchemaError as e:
        raise DiscretizationError(f"material {m.name!r}: {e}") from None
    if cs.kind != "rectangular":
        raise DiscretizationError(f"material {m.name!r}: the orientation must be a rectangular coordinate system")
    return axes(cs)


def point_rules(sel: Selection, X: np.ndarray) -> np.ndarray:
    """The geometric rules of a selection (`plane`, `box`, `sphere`) at points X (..., 3): True where a point satisfies all
    of them (no rule = True).

    The one evaluation of these rules. Its callers differ only in what must hold at all points (see `selection_tris`):
    a mesh triangle (all its 6 nodes), a geometry face of the preview (all its nodes) or a single node (shell supports)."""
    return satisfies(X, sel.plane, sel.box, sel.sphere)


def selection_tris(sel: Selection, mesh: Mesh, *, outer: bool = True, rules: bool = True) -> np.ndarray:
    """Mask of the mesh triangles that a selection takes: its `faces` and `parts` rules, the outer faces only (`outer`; not the
    interfaces between parts) and, with `rules`, the `plane` / `box` rule at all 6 nodes of the triangle. `rules=False` leaves
    the geometric rules to the caller (the shell supports apply them node by node)."""
    tris, face_id, tri_parts = mesh.surface                   # the quad8 / tri6 faces of a hex mesh (-1 = padding)
    ok = tri_parts[:, 1] < 0 if outer else np.ones(len(tris), bool)
    if (sel.edges or sel.points) and not sel.faces:            # an edge or point selection: no faces
        return np.zeros(len(tris), bool)
    if sel.faces:
        ok &= np.isin(face_id, np.asarray(sel.faces, np.int32))
    if sel.parts:
        ok &= np.isin(tri_parts[:, 0], [mesh.part_index(p) for p in sel.parts])
    if rules and sel.has_point_rules and len(tris):
        ok &= (point_rules(sel, mesh.nodes[tris]) | (tris < 0)).all(axis=1)
    return ok


def selection_edges(sel: Selection, mesh: Mesh) -> np.ndarray:
    """Indices of the line3 elements of the curves of a selection (`edges`, filtered by `plane` / `box` at all 3 nodes)."""
    if not sel.edges or not len(mesh.edges):
        return np.zeros(0, np.int64)
    ok = np.isin(mesh.edge_id, np.asarray(sel.edges, np.int32))
    if sel.has_point_rules:
        ok &= point_rules(sel, mesh.nodes[mesh.edges]).all(axis=1)
    return np.nonzero(ok)[0]


def selection_points(sel: Selection, mesh: Mesh) -> np.ndarray:
    """Nodes of the geometry points of a selection (`points`, filtered by `plane` / `box`)."""
    if not sel.points or not len(mesh.vertex_node):
        return np.zeros(0, np.int64)
    ok = np.isin(mesh.vertex_id, np.asarray(sel.points, np.int32))
    if sel.has_point_rules:
        ok &= point_rules(sel, mesh.nodes[mesh.vertex_node])
    return np.unique(mesh.vertex_node[ok])


def resolve_selection(sel: Selection, mesh: Mesh) -> np.ndarray:
    """Indices of the mesh faces (`Mesh.surface`: tris, or the quads of a hex mesh) of a selection; an error when it takes none."""
    out = np.nonzero(selection_tris(sel, mesh))[0]
    if not len(out):
        raise DiscretizationError(f"selection {sel.name!r} has no face in the mesh")
    return out


def selection_face_ids(sel: Selection, mesh: Mesh) -> list[int]:
    """The geometry face numbers of a selection on a mesh, sorted ([] when it takes none)."""
    face_id = mesh.surface[1]
    return sorted({int(f) for f in face_id[selection_tris(sel, mesh)]}) if len(face_id) else []


def shell_part_ids(mesh: Mesh) -> np.ndarray:
    """Part numbers of the shell parts of a mesh: parts of its faces without a solid element."""
    ids = np.setdiff1d(np.unique(mesh.tri_parts[:, 0]), np.unique(mesh.element_part))
    return ids[ids >= 0]


@dc.dataclass
class ShellSections:
    """The thin parts of a thermal model: their tri6 faces, the part of each and the thickness of each [mm]."""
    tris: np.ndarray             # (m, 6)
    part: np.ndarray             # (m,)
    t: np.ndarray                # (m,)
    names: list[str]


def shell_sections(project: Project, mesh: Mesh) -> ShellSections | None:
    """The shell parts with their thickness (set_shell_thickness, or the sum of the plies of set_shell_layup); None without."""
    ids = shell_part_ids(mesh)
    if not len(ids):
        return None
    t_part = np.zeros(len(mesh.part_names))
    for i in ids:
        name = mesh.part_names[i]
        t_part[i] = project.shell_layups[name].thickness if name in project.shell_layups else project.shell_thickness.get(name, 0.0)
        if not t_part[i] > 0:
            raise DiscretizationError(f"part {name!r} has no shell thickness (command set_shell_thickness or set_shell_layup)")
    on = np.isin(mesh.tri_parts[:, 0], ids)
    part = mesh.tri_parts[on, 0]
    return ShellSections(mesh.tris[on].astype(np.int64), part, t_part[part], [mesh.part_names[i] for i in ids])


SHELL_SIDES = ("top", "bottom", "both")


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


def part_materials(project: Project, part_names: list[str], isotropic_elastic: bool = False) -> tuple[list, list[int]]:
    """(the distinct materials of the parts, the index of each part's material); `isotropic_elastic` (shells, 2D sections):
    every material needs E > 0 and the isotropic model."""
    mats, of_part = [], []
    for p in part_names:
        m = project.material_of(p)
        if isotropic_elastic and m.E <= 0:
            raise DiscretizationError(f"material {m.name!r} has no Young's modulus")
        if isotropic_elastic and m.model != "isotropic":
            raise DiscretizationError(f"material {m.name!r}: shell and 2D analyses take isotropic materials only")
        names = [x.name for x in mats]
        if m.name not in names:
            mats.append(m)
            names.append(m.name)
        of_part.append(names.index(m.name))
    return mats, of_part


def build(project: Project, mesh: Mesh, analysis: Analysis, physics: str = "structural", inputs: dict | None = None,
          settings: dict | None = None, require_support: bool = True, capabilities: frozenset[str] | None = None) -> DiscreteModel:
    """Discretize one analysis. `physics` comes from its analysis type, `inputs` = results of the linked analyses;
    `require_support` False for types that take a free body (natural frequencies); `capabilities` = what the analysis type
    takes from the discretization ("constraints", "probes"; default: those registered for its type in `CAPABILITIES`)."""
    caps = CAPABILITIES.get(analysis.type, frozenset()) if capabilities is None else capabilities
    cases = analysis.cases or []
    if len(mesh.tets) and len(mesh.tris) and physics != "thermal":       # heat: solids and shells in one model
        loose = set(np.unique(mesh.tri_parts[:, 0]).tolist()) - set(np.unique(mesh.tet_part).tolist()) - {-1}
        if loose:
            raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}): the mesh has shell parts (faces without "
                                      f"a solid: {', '.join(mesh.part_names[i] for i in sorted(loose))}); a model of solids "
                                      "and shells is solved by shell_static / shell_modal")
    if mesh.is_hex:
        _check_hex(project, mesh, analysis, caps)
    mesh, split = _open_contacts(project, mesh, analysis, physics)      # weld roots, contacts: copy nodes first
    ctx = Context(project, mesh, len(cases), physics, inputs)
    ctx.analysis_type = analysis.type
    ctx.split_alias = None if split is None else split["alias"]
    ctx.split_part = None if split is None else split["part"]
    ctx.split_share = None if split is None else split["share"]
    for s in analysis.supports:
        _check_physics(s, physics, analysis)
        if s.DOMAIN == "connection":
            raise DiscretizationError(f"analysis {analysis.name!r}: {s.KIND!r} is a connection; put it in the connections "
                                      "of the analysis (command add_connection), not in its supports")
        s.discretize(ctx)
    for c in getattr(analysis, "connections", []):     # after the supports: a connection checks itself against them
        _check_physics(c, physics, analysis)
        c.discretize(ctx)
    for i, case in enumerate(cases):
        ctx.case = i
        for ld in case.loads:
            _check_physics(ld, physics, analysis)
            if getattr(ld, "MASS_LOAD", False) and "varying_mass" in caps:
                raise DiscretizationError(MASS_LOAD_TEXT.format(name=analysis.name, type=analysis.type, case=case.name, kind=ld.KIND))
            ld.discretize(ctx)
    for pr in getattr(analysis, "probes", []):          # probes of the response / time-integration analyses
        _check_physics(pr, physics, analysis)
        pr.discretize(ctx)
    if physics == "thermal" and ctx.shells is not None:       # a layup part has the materials of its plies
        plain = [i for i, p in enumerate(mesh.part_names) if not (p in ctx.shells.names and p in project.shell_layups)]
        mats, of_plain = part_materials(project, [mesh.part_names[i] for i in plain])
        mat_of_part = np.full(len(mesh.part_names), -1, np.int32)
        mat_of_part[plain] = of_plain
    else:
        mats, mat_of_part = part_materials(project, mesh.part_names)
    mat_of = np.asarray(mat_of_part, np.int32)[mesh.element_part]
    sup = {lab: np.nonzero(ctx.owner == i)[0] for i, lab in enumerate(ctx.labels)}
    for lab, dofs in ctx.reaction_dofs.items():             # supports by equations (local axes, rigid faces): their tied DOFs
        sup[lab] = np.union1d(sup.get(lab, np.zeros(0, np.int64)), np.fromiter(dofs, np.int64)).astype(np.int64)
    from feab.kernel import integrate
    names = [c.name for c in cases] or ["(no load)"]
    info = {"physics": physics, "type": analysis.type, "settings": dict(settings or {}), "mesh": mesh.summary(),
            "materials": [m.name for m in mats],
            "volume": float((integrate.cell_volumes(mesh.nodes, mesh.cells) if mesh.is_hex else
                             integrate.tet_volumes(mesh.nodes, mesh.tets)).sum()),
            "load_totals": {names[k]: v for k, v in ctx.totals.items()},
            "excitation": {names[k]: v for k, v in ctx.excitation.items()}}
    if getattr(analysis, "combinations", None):          # superposed after the solution (`feab.post.combinations`)
        if analysis.type != "static":
            raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}): load combinations superpose the cases of a "
                                      "linear static analysis only")
        from feab.model.project import check_combinations
        try:
            check_combinations(analysis.combinations, names)
        except SchemaError as e:
            raise DiscretizationError(f"analysis {analysis.name!r}: {e}") from None
        info["combinations"] = [{"name": c.name, "factors": dict(c.factors), "kind": c.kind} for c in analysis.combinations]
    if ctx.warnings:                                       # reaches the result info (`session.summarize`: "warnings")
        info["warnings"] = ctx.warnings
    arrays: dict[str, np.ndarray] = {}
    F = ctx.F
    if physics == "structural":
        held = ctx.constraints is not None and (bool(ctx.constraints.held) or bool(ctx.reaction_dofs))
        springs = ctx.blocks is not None and ctx.blocks.has("K")
        if require_support and not ctx.fixed.any() and not held and not springs:
            raise DiscretizationError(f"analysis {analysis.name!r} has no support")
        for m in mats:
            if m.E <= 0:
                raise DiscretizationError(f"material {m.name!r} has no Young's modulus")
        Ctab = np.stack([elasticity(project, m) for m in mats])
        if ctx.curved:                                         # load-time curves (transient, explicit_dynamics)
            arrays.update(F_step=ctx.F_step, curve_F=np.stack([c[1] for c in ctx.curved], axis=1),
                          curve_case=np.array([c[0] for c in ctx.curved], np.int32))
            info["curves"] = [c[2] for c in ctx.curved]
        if ctx.dT is not None:
            missing = [m.name for m in mats if m.alpha == 0.0]
            if missing:
                raise DiscretizationError(f"material(s) {', '.join(missing)} have no thermal expansion coefficient (alpha)")
            arrays.update(dT=ctx.dT, alpha=np.array([m.alpha for m in mats]))
            if ctx.dT_step is not None:                        # temperature-time curves (transient, explicit_dynamics)
                _temperature_histories(ctx, arrays, info)
        if any(m.temperature_table for m in mats):
            Ctab = _temperature_tables(ctx if ctx.dT is not None else None, mats, arrays, info, Ctab, analysis, caps)
        if ctx.constraints is not None:
            _add_constraints(ctx, analysis, caps, names, arrays, info)
            if ctx.rigid_faces:                            # the reference points (deck export, reference histories)
                info["reference_points"] = [{"selection": s, "point": [float(c) for c in p], "pair": int(pr)}
                                            for (s, p), pr in ctx.rigid_faces.items()]
        if ctx.case_values:
            _add_case_values(ctx, analysis, caps, len(names), arrays, info)
        if ctx.blocks is not None:
            _add_blocks(ctx, analysis, caps, arrays, info)
        if ctx.probes:
            add_probe_arrays(ctx, analysis, caps, arrays, info)
        if ctx.contacts:
            if mesh.is_hex:                            # the contact faces and ground elements are tet10 ones
                _check_hex(project, mesh, analysis, frozenset(), "a contact (compression-only support)")
            _add_contacts(ctx, analysis, arrays, info)
    else:
        transient = analysis.type == "transient_heat"
        for m in mats:
            if m.k <= 0:
                raise DiscretizationError(f"material {m.name!r} has no thermal conductivity (k)")
            if transient and (m.cp <= 0 or m.rho <= 0):
                raise DiscretizationError(f"material {m.name!r} needs a density and a specific heat (cp) for a transient analysis")
        Ctab = np.stack([conductivity(project, m) for m in mats]) if mats else np.zeros((0, 3, 3))
        arrays["capacity"] = np.array([m.rho * m.cp * J_KGK for m in mats])[mat_of] if len(mat_of) else np.zeros(0)
        if ctx.shells is not None:
            _add_shell_heat(ctx, mats, np.asarray(mat_of_part), Ctab, arrays, info, transient)
        if any(given(m.temperature_table, "k") or (transient and given(m.temperature_table, "cp")) for m in mats):
            _temperature_tables(None, mats, arrays, info)
        if ctx.films:
            arrays["film_tris"] = np.concatenate([f[1] for f in ctx.films]).astype(np.int64)
            arrays["film_h"] = np.concatenate([np.full(len(f[1]), f[2]) for f in ctx.films])
            arrays["film_T"] = np.concatenate([np.full(len(f[1]), f[3]) for f in ctx.films])
            arrays["film_label"] = np.concatenate([np.full(len(f[1]), i) for i, f in enumerate(ctx.films)]).astype(np.int32)
            info["film_labels"] = [f[0] for f in ctx.films]
            if any(f[4] is not None for f in ctx.films):
                info["film_curves"] = [f[4] for f in ctx.films]
            else:
                F = F + integrate.face_scalar(mesh.nodes, arrays["film_tris"], arrays["film_h"] * arrays["film_T"])[:, None]
        if ctx.conductances:
            from feab.kernel import heat as hk
            pts = [hk.gap_conductance(mesh.nodes, s, m, h) for _, s, m, h in ctx.conductances]
            arrays["tc_conn"], arrays["tc_v"], arrays["tc_w"] = (np.concatenate([p[i] for p in pts]) for i in range(3))
            arrays["tc_label"] = np.concatenate([np.full(len(p[2]), i) for i, p in enumerate(pts)]).astype(np.int32)
            info["conductance_labels"] = [c[0] for c in ctx.conductances]
            info["conductance_area_mm2"] = {c[0]: {"coupled": p[3][0], "slave": p[3][1]} for c, p in zip(ctx.conductances, pts)}
            for label, a in info["conductance_area_mm2"].items():
                if not a["coupled"] > 0:
                    raise DiscretizationError(f"contact_conductance {label}: no master face lies over the slave faces")
                if a["coupled"] < 0.99 * a["slave"]:
                    info.setdefault("warnings", []).append(
                        f"contact_conductance {label}: {100 * a['coupled'] / a['slave']:.0f} % of the slave area has a master face "
                        "over it; only this part conducts")
        rad = [r for r in ctx.radiations if r[2] > 0.0]
        if rad:
            arrays["rad_tris"] = np.concatenate([r[1] for r in rad]).astype(np.int64)
            arrays["rad_eps"] = np.concatenate([np.full(len(r[1]), r[2]) for r in rad])
            arrays["rad_T"] = np.concatenate([np.full(len(r[1]), r[3]) for r in rad])
            arrays["rad_label"] = np.concatenate([np.full(len(r[1]), i) for i, r in enumerate(rad)]).astype(np.int32)
            info["rad_labels"] = [r[0] for r in rad]
            if any(r[4] is not None for r in rad):
                info["rad_curves"] = [r[4] for r in rad]
        if ctx.cavities:
            cav_info = []
            for i, c in enumerate(ctx.cavities):
                arrays[f"cav{i}_tris"] = np.concatenate([x[1] for x in c["surfaces"]]).astype(np.int64)
                arrays[f"cav{i}_eps"] = np.concatenate([np.full(len(x[1]), x[2]) for x in c["surfaces"]])
                arrays[f"cav{i}_group"] = np.concatenate([np.full(len(x[1]), j) for j, x in enumerate(c["surfaces"])]).astype(np.int32)
                cav_info.append({k: v for k, v in c.items() if k != "surfaces"} | {"selections": [x[0] for x in c["surfaces"]]})
            info["cavities"] = cav_info
        if transient and (ctx.curved or "film_curves" in info or ctx.g_curves):
            F = _thermal_histories(ctx, arrays, info, F)
        elif "film_curves" in info:                            # steady: every curve at factor 1
            F = F + integrate.face_scalar(mesh.nodes, arrays["film_tris"], arrays["film_h"] * arrays["film_T"])[:, None]
        open_cavity = any(not c["closed"] for c in ctx.cavities)
        if not ctx.fixed.any() and not ctx.films and not rad and not open_cavity:
            raise DiscretizationError(f"analysis {analysis.name!r} has no prescribed temperature, no convection, no radiation and no "
                                      "open cavity: "
                                      "the temperature level is not defined")
    info.update(ctx.reports)
    _finalize(ctx, analysis, arrays, info)
    if physics == "structural" and len(mesh.part_names) > 1:   # the part of every element: stresses averaged per part too
        arrays["elem_part"] = np.asarray(mesh.element_part, np.int32)
    if mesh.is_hex:                                        # the elements of the CalculiX deck (`backends.calculix.deck`)
        arrays["cells"] = mesh.cells
        info["element"] = "C3D20" if project.mesh_settings(analysis.mesh).hex_full_integration else "C3D20R"
    if split is not None:                                  # the extra nodes of the open weld roots (feab.mesh.split)
        arrays.update(split_alias=split["alias"], split_part=split["part"])
        if len(split["share"]):
            arrays["split_share"] = split["share"]
        info["open_root"] = split["info"]
    return DiscreteModel(mesh.nodes, mesh.tets, mat_of, Ctab, ctx.density, ctx.fixed, ctx.g, F, names, sup, info, ctx.ncomp, arrays)


def _add_shell_heat(ctx: Context, mats: list, mat_of_part: np.ndarray, Ctab: np.ndarray, arrays: dict, info: dict,
                    transient: bool) -> None:
    """The thin parts of a heat analysis -> `hshell_*`: faces, conductivity tensor times thickness [mW/K] (a layup: the sum
    over its plies, k along and k2 across the fibre), rho cp t [mW s/(mm^2 K)] and thickness."""
    from feab.kernel import integrate
    s, project = ctx.shells, ctx.project
    kt, cap = np.zeros((len(s.tris), 3, 3)), np.zeros(len(s.tris))
    X = ctx.mesh.nodes[s.tris[:, :3]]
    n = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
    n /= np.linalg.norm(n, axis=1, keepdims=True)

    def check(m, part):
        if m.k <= 0:
            raise DiscretizationError(f"material {m.name!r} (part {part!r}) has no thermal conductivity (k)")
        if transient and (m.cp <= 0 or m.rho <= 0):
            raise DiscretizationError(f"material {m.name!r} (part {part!r}) needs a density and a specific heat (cp) for a "
                                      "transient analysis")
        if given(m.temperature_table, "k") or (transient and given(m.temperature_table, "cp")):
            raise DiscretizationError(f"material {m.name!r}: a temperature table of k or cp is not supported on the shell part "
                                      f"{part!r}; use constants, or model the part as a solid")

    for i in np.unique(s.part):
        name, sel = ctx.mesh.part_names[i], s.part == i
        lay = project.shell_layups.get(name)
        if lay is None:
            m, t = mats[mat_of_part[i]], s.t[sel][0]
            check(m, name)
            kt[sel], cap[sel] = Ctab[mat_of_part[i]] * t, m.rho * m.cp * J_KGK * t
            continue
        nrm, ref = n[sel], np.asarray(lay.reference, float)
        e1 = ref[None, :] - (nrm @ ref)[:, None] * nrm
        size = np.linalg.norm(e1, axis=1, keepdims=True)
        if not (size > 1e-6 * np.linalg.norm(ref)).all():
            raise DiscretizationError(f"part {name!r}: the layup reference direction is normal to the part")
        e1 /= size
        e2 = np.cross(nrm, e1)
        for ply in lay.plies:
            try:
                m = project.material(ply.material)
            except SchemaError as e:
                raise DiscretizationError(f"part {name!r}: {e}") from None
            check(m, name)
            a = np.radians(ply.angle)
            f1, f2 = np.cos(a) * e1 + np.sin(a) * e2, np.cos(a) * e2 - np.sin(a) * e1
            k2 = (m.k2 or m.k) if m.model == "orthotropic" else m.k
            kt[sel] += ply.thickness * W_MK * (m.k * f1[:, :, None] * f1[:, None, :] + k2 * f2[:, :, None] * f2[:, None, :])
            cap[sel] += ply.thickness * m.rho * m.cp * J_KGK
    arrays.update(hshell_tris=s.tris, hshell_kt=kt, hshell_cap=cap, hshell_t=s.t)
    info["shells"] = {"thickness_mm": {ctx.mesh.part_names[i]: float(s.t[s.part == i][0]) for i in np.unique(s.part)},
                      "area_mm2": integrate.face_area(ctx.mesh.nodes, s.tris), "elements": int(len(s.tris)),
                      "model": "one temperature through the thickness, conduction in the surface"}


def given(table, name: str) -> bool:
    return any(getattr(r, name) is not None for r in table or ())


def _temperature_tables(ctx: Context | None, mats: list, arrays: dict, info: dict, Ctab: np.ndarray | None = None,
                        analysis: Analysis | None = None, caps: frozenset[str] = frozenset()) -> np.ndarray | None:
    """The temperature tables of the materials (`feab.kernel.temperature`) and their constants into the info. Structural
    (`analysis` given): with a temperature load (`ctx` given) the one strain-free reference temperature T_ref of the temperature
    loads (`arrays["T_ref"]`): the absolute temperature T_ref + dT evaluates the tables and is the ZERO of the secant alpha.
    A type without a temperature field of its own (no capability "temperature_field": transient, explicit_dynamics) gets
    Ctab and alpha at T_ref; a model without a temperature load keeps the constants. Both say so in the warnings, unless the
    type evaluates the tables itself (capability "temperature_own"). Returns Ctab (evaluated or not)."""
    from feab.model import dump
    info["temperature_tables"] = [[{k: v for k, v in dump(r).items() if v is not None} for r in m.temperature_table] for m in mats]
    info["material_constants"] = [{k: float(getattr(m, k)) for k in ("E", "nu", "alpha", "k", "cp", "rho", "Re", "Rm")} for m in mats]
    if analysis is None:
        return Ctab
    T_ref = None
    if ctx is not None:
        refs = ctx.T_refs
        if None in refs or len(refs) != 1:
            raise DiscretizationError("temperature-dependent materials need one reference temperature T_ref of all temperature "
                                      f"loads of the analysis (got {', '.join('none' if r is None else f'{r:g}' for r in refs)})")
        arrays["T_ref"] = np.array([next(iter(refs))])
        if "temperature_field" in caps:
            return Ctab
        T_ref = float(arrays["T_ref"][0])
        from feab.kernel.temperature import uniform_elasticity
        Ctab, arrays["alpha"] = uniform_elasticity(Ctab, arrays["alpha"], info["temperature_tables"], info["material_constants"], T_ref)
        info["temperature_dependent"] = {"T_uniform": T_ref, "source": "T_ref of the temperature loads",
                                         "rule": "E, nu, alpha of every material at T_ref (the field is not evaluated)"}
    if "temperature_own" not in caps:
        from feab.kernel.temperature import table_warning
        why = ("the analysis type does not evaluate a temperature field; the thermal strain uses alpha(T_ref)" if T_ref is not None
               else "no temperature state: no temperature load, no temperature-dependent linked result, no setting "
                  "material_temperature")
        info.setdefault("warnings", []).append(table_warning([m.name for m in mats], info["temperature_tables"],
                                                                   f"analysis {analysis.name!r} ({analysis.type})", why, T_ref))
    return Ctab


def _check_hex(project: Project, mesh: Mesh, analysis: Analysis, caps: frozenset[str], feature: str = "") -> None:
    """A hex20 / wedge15 mesh: only the analysis types that run in CalculiX (capability "hex20"), without connections
    (bolts, welds, contacts, tied faces: they work on tet10 faces and elements); `feature` = refuse it for this feature."""
    from feab.mesh import MeshError
    if not feature and "hex20" in caps:
        if not (getattr(analysis, "connections", None) or split_features(project, analysis)):
            return
        feature = "a connection (bolt, weld, contact, tied faces)"
    try:
        mesh.require_tet10(f"analysis {analysis.name!r} ({analysis.type})" + (f": {feature}" if feature else ""))
    except MeshError as e:
        raise DiscretizationError(str(e)) from None


def _finalize(ctx: Context, analysis: Analysis, arrays: dict, info: dict) -> None:
    """The classmethod `finalize(ctx, analysis, arrays, info)` of every feature class of the analysis that has one (once per
    class): the steps of a plugin that need the finished arrays."""
    done = set()
    for f in [*analysis.supports, *getattr(analysis, "connections", []), *(ld for c in analysis.cases or [] for ld in c.loads),
              *getattr(analysis, "probes", [])]:
        cls = type(f)
        if cls not in done:
            done.add(cls)
            if hasattr(cls, "finalize"):
                cls.finalize(ctx, analysis, arrays, info)


def split_features(project: Project, analysis: Analysis) -> list:
    """Features that open a part of a contact (class attribute SPLITS_MESH: weld, contact) of the analysis and of the analyses
    it takes results from (links and feature sources, recursively): linked analyses need the same split mesh."""
    feats, seen, keys = [], set(), set()
    todo = [analysis]
    while todo:
        a = todo.pop()
        if a.name in seen:
            continue
        seen.add(a.name)
        for f in [*a.supports, *getattr(a, "connections", [])]:
            if getattr(type(f), "SPLITS_MESH", False):
                from feab.model import dump
                k = json.dumps({"kind": f.KIND, **dump(f)}, sort_keys=True, default=str)
                if k not in keys:
                    keys.add(k)
                    feats.append(f)
        srcs = list(a.links.values())
        for f in [*a.supports, *getattr(a, "connections", []), *(ld for c in a.cases for ld in c.loads)]:
            srcs += f.sources()
        for s in srcs:
            try:
                todo.append(project.analysis(s))
            except SchemaError:
                pass
    return feats


def _open_contacts(project: Project, mesh: Mesh, analysis: Analysis, physics: str) -> tuple[Mesh, dict | None]:
    """Structural: the split mesh of the features that open a part of a contact (weld roots, contacts by parts), and its arrays / info."""
    feats = split_features(project, analysis) if physics == "structural" else []
    if not feats:
        return mesh, None
    from feab.mesh import MeshError, split
    pre = Context(project, mesh, 0, physics)
    pieces, info, groups = [], [], {}
    pairs: dict[frozenset, str] = {}
    for f in feats:
        groups.setdefault(type(f), []).append(f)
        pp = tuple(getattr(f, "parts", None) or ())
        if len(pp) == 2:                                   # a weld and a contact (by parts) on one part pair: refused
            k, other = frozenset(pp), pairs.get(frozenset(pp))
            if other is not None and other != f.KIND:
                raise DiscretizationError(f"parts {pp[0]!r} - {pp[1]!r}: a {other} and a {f.KIND} on the same part pair "
                                          "would open the same interface")
            pairs.setdefault(k, f.KIND)
    for cls, fs in groups.items():
        p, i = cls.split_pieces(pre, fs)
        pieces += p
        info += i
    try:
        new, alias, part, share = split.duplicate(mesh, pieces)
    except MeshError as e:
        raise DiscretizationError(str(e)) from None
    if not len(alias):
        return mesh, None
    return new, {"alias": alias, "part": part, "share": share,
                 "info": {"mesh_nodes": int(len(mesh.nodes)), "duplicated_nodes": int(len(alias)), "pairs": info,
                          "original_of_extra": [int(x) for x in alias]}}   # node mesh_nodes + i is a copy of this node


def _thermal_histories(ctx: Context, arrays: dict, info: dict, F: np.ndarray) -> np.ndarray:
    """Thermal load-time curves (transient_heat) -> F_step + curve_F (heat loads, and the ambient heat h T_a of a convection
    with a curve, one column per case), g_curve / g_curves (prescribed temperatures); returns F at factor 1 (with all films)."""
    from feab.kernel import integrate
    nodes, nc = ctx.mesh.nodes, F.shape[1]
    F_step = (ctx.F if ctx.F_step is None else ctx.F_step).copy()
    vecs, cases = [c[1] for c in ctx.curved], [c[0] for c in ctx.curved]
    curves, labels = [c[2] for c in ctx.curved], [c[3] for c in ctx.curved]
    if "film_curves" in info:                                  # F has no film term yet: one per film
        for f in ctx.films:
            ff = integrate.face_scalar(nodes, f[1], np.full(len(f[1]), f[2] * f[3]))
            F = F + ff[:, None]
            if f[4] is None:
                F_step += ff[:, None]
            else:
                for k in range(nc):
                    vecs.append(ff)
                    cases.append(k)
                    curves.append(f[4])
                    labels.append("")
    elif ctx.films:
        F_step += integrate.face_scalar(nodes, arrays["film_tris"], arrays["film_h"] * arrays["film_T"])[:, None]
    if vecs:
        arrays.update(F_step=F_step, curve_F=np.stack(vecs, axis=1), curve_case=np.array(cases, np.int32))
        info["curves"], info["curve_labels"] = curves, labels
    if ctx.g_curves:
        arrays["g_curve"] = ctx.g_curve.copy()
        info["g_curves"] = list(ctx.g_curves)
    return F


def _temperature_histories(ctx: Context, arrays: dict, info: dict) -> None:
    """Structural temperature changes over time (transient, explicit_dynamics): dT_step (no curve), dT_curve (n, m) with
    dT_curve_case + info dT_curves, dT_follow<i> (n, nt) + dT_follow<i>_t (nt,) + info dT_follow_cases."""
    arrays["dT_step"] = ctx.dT_step
    if ctx.dT_curved:
        arrays["dT_curve"] = np.stack([c[1] for c in ctx.dT_curved], axis=1)
        arrays["dT_curve_case"] = np.array([c[0] for c in ctx.dT_curved], np.int32)
        info["dT_curves"] = [c[2] for c in ctx.dT_curved]
    for i, (k, t, fr) in enumerate(ctx.dT_follow):
        arrays[f"dT_follow{i}"], arrays[f"dT_follow{i}_t"] = fr, t
    if ctx.dT_follow:
        info["dT_follow_cases"] = [c[0] for c in ctx.dT_follow]


def _add_contacts(ctx: Context, analysis: Analysis, arrays: dict, info: dict) -> None:
    """Contact pairs -> `ct{i}_s` / `ct{i}_m` = (element, face number 1..4 of the C3D10 / FEAB tet10 face order) of the slave
    and master faces and `info["contacts"]`; only the analysis types with the capability "contacts" (CalculiX:
    nonlinear_static, nonlinear_dynamic) take them."""
    if "contacts" not in CAPABILITIES.get(analysis.type, frozenset()):
        users = ", ".join(k for k, c in CAPABILITIES.items() if "contacts" in c) or "nonlinear_static"
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}): contact pairs need the analysis type {users}")
    from feab.mesh.worker import TET_FACES
    tets = ctx.mesh.tets
    nn = np.int64(len(ctx.mesh.nodes))

    def face_keys(corners):                                    # a face = its 3 sorted corner nodes as one key
        s = np.sort(corners, axis=1).astype(np.int64)
        if nn < 2_000_000:                                     # nn^3 < 2^63
            return (s[:, 0] * nn + s[:, 1]) * nn + s[:, 2]
        return np.ascontiguousarray(s).view(np.dtype((np.void, 24))).ravel()

    keys = face_keys(tets[:, :4][:, TET_FACES].reshape(-1, 3))
    order = np.argsort(keys, kind="stable")
    keys = keys[order]
    out = []
    for i, c in enumerate(ctx.contacts):
        for side in ("slave", "master"):
            if c[f"{side}_tris"] is None:                     # a compression-only support: the deck writes the ground
                continue
            q = face_keys(c[f"{side}_tris"][:, :3])
            pos = np.searchsorted(keys, q, side="right") - 1     # the last element face with the key (as a dict of them)
            if len(q) and (not len(keys) or not ((pos >= 0) & (keys[np.maximum(pos, 0)] == q)).all()):
                raise DiscretizationError(f"contact {c['name']!r}: a {side} face is not a face of an element")
            j = order[pos]
            arrays[f"ct{i}_{side[0]}"] = np.column_stack([j // 4, j % 4 + 1]).astype(np.int64).reshape(-1, 2)
        arrays[f"ct{i}_n"] = np.unique(c["slave_tris"]).astype(np.int64)      # all slave nodes (corners + mid-sides)
        out.append({k: v for k, v in c.items() if not k.endswith("_tris")})
    info["contacts"] = out


def add_probe_arrays(ctx: Context, analysis: Analysis, caps: frozenset[str], arrays: dict, info: dict) -> None:
    """Probes -> CSR weights over the nodes (`probe_ptr`, `probe_node`, `probe_w`) and `info["probes"]`; only analysis
    types with the capability "probes" (PROBES = True) record them."""
    if "probes" not in caps:
        users = ", ".join(k for k, c in CAPABILITIES.items() if "probes" in c)
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}) does not record probes; {users} do")
    arrays["probe_ptr"] = np.cumsum([0] + [len(p[1]) for p in ctx.probes]).astype(np.int64)
    arrays["probe_node"] = np.concatenate([p[1] for p in ctx.probes]).astype(np.int64)
    arrays["probe_w"] = np.concatenate([p[2] for p in ctx.probes])
    info["probes"] = [p[3] for p in ctx.probes]


def _add_constraints(ctx: Context, analysis: Analysis, caps: frozenset[str], names: list[str], arrays: dict, info: dict) -> None:
    """Constraint equations of the features (bolts, rigid faces, supports in local axes) -> `arrays` (prefix con_) and `info["constraints"]`; only analysis types
    with the capability "constraints" (CONSTRAINTS = True) eliminate them."""
    from feab.kernel.constraints import ConstraintError
    if "constraints" not in caps:
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}) cannot take constraint equations between "
                                  "nodes (FE bolts, rigid faces of remote loads and supports, supports in local axes); static, modal, buckling, "
                                  "model_check, the response analyses and the "
                                  "time integrations can")
    b = ctx.constraints
    try:
        con = b.finish(ctx.fixed)
    except ConstraintError as e:
        raise DiscretizationError(f"analysis {analysis.name!r}: {e}") from None
    beams = [bm["meta"] for bm in b.beams]
    pcases = {m.get("preload_case") for m, bm in zip(beams, b.beams) if not np.isnan(bm["preload"])}
    if len(pcases) > 1:
        raise DiscretizationError(f"analysis {analysis.name!r}: the preloaded bolts name different preload cases {sorted(pcases)}")
    pcase = pcases.pop() if pcases else None
    if pcase in names:
        raise DiscretizationError(f"analysis {analysis.name!r}: the bolt preload case {pcase!r} has the name of a load case")
    arrays.update(con.to_arrays())
    th1_dof, th1_off = b.thermal_offsets(np.ones((len(ctx.mesh.nodes), 1)))    # per 1 K (model_check: unit temperature)
    if len(th1_dof):
        arrays["con_th1_dof"], arrays["con_th1_off"] = th1_dof, th1_off[:, 0]
    if any(bm.get("thermal") for bm in b.beams):                    # free elongation of every beam per 1 K
        arrays["con_beam_gth1"] = np.array([(bm.get("thermal") or {}).get("alpha_L", 0.0) for bm in b.beams], float)
    info["constraints"] = {"rigid_bodies": con.n_extra // 2, "dependent_dofs": int(len(con.dep)), "beams": beams,
                           "preload_case": pcase}
    if ctx.dT is not None:
        # free thermal elongation of every beam per case: alpha L x the mean temperature change of its node set
        # (the bolt: the nodes of both bearing faces) -> an initial elongation of the case (`static`)
        gth = np.zeros((len(b.beams), ctx.dT.shape[1]))
        for i, bm in enumerate(b.beams):
            th = bm.get("thermal")
            if th is not None:
                gth[i] = th["alpha_L"] * ctx.dT[th["nodes"]].mean(axis=0)
        arrays["con_beam_gth"] = gth
        th_dof, th_off = b.thermal_offsets(ctx.dT)        # the rigid bearing faces expand with their part
        if len(th_dof):
            arrays["con_th_dof"], arrays["con_th_off"] = th_dof, th_off
        info["constraints"]["thermal_elongation_mm"] = {
            names[k]: {str(m.get("name") or f"Bolt {i + 1}"): float(gth[i, k]) for i, m in enumerate(beams)}
            for k in range(min(gth.shape[1], len(names)))}
    if ctx.accel is not None and np.any(ctx.accel):
        arrays["con_accel"] = ctx.accel                # the inertia of the beam masses (bolt + fittings) per case
        if ctx.accel_curved:                           # the part of it with a load-time curve (time integrations)
            arrays["con_accel_curve"] = np.stack([c[1] for c in ctx.accel_curved], axis=1)
            arrays["con_accel_curve_case"] = np.array([c[0] for c in ctx.accel_curved], np.int32)
            info["constraints"]["accel_curves"] = [c[2] for c in ctx.accel_curved]


def _add_case_values(ctx: Context, analysis: Analysis, caps: frozenset[str], nc: int, arrays: dict, info: dict) -> None:
    """The values of held DOFs per load case (`Context.set_case_values`) -> `case_g` (ndof, nc): the prescribed mesh values
    of every case, and `case_extra_g` (3 nx, nc): those of the extra nodes (reference points); a DOF a case does not name
    keeps the value of its support."""
    if "case_values" not in caps:
        users = ", ".join(k for k, c in CAPABILITIES.items() if "case_values" in c) or "nonlinear_static"
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}): a prescribed value in a load case "
                                  f"(remote_displacement, case_displacement) needs a step-wise analysis ({users})")
    nm = len(ctx.g)
    G = np.repeat(ctx.g[:, None], nc, axis=1)
    xg = np.asarray(arrays.get("con_extra_g", np.zeros(0)), float)
    XG = np.repeat(xg[:, None], nc, axis=1)
    for k, vals in ctx.case_values.items():
        for d, v in vals.items():
            if d < nm:
                G[d, k] = v
            else:
                XG[d - nm, k] = v
    arrays["case_g"] = G
    if len(XG):
        arrays["case_extra_g"] = XG
    info["case_values"] = {analysis.cases[k].name: len(v) for k, v in ctx.case_values.items()}


def _add_blocks(ctx: Context, analysis: Analysis, caps: frozenset[str], arrays: dict, info: dict) -> None:
    """Stiffness and mass blocks outside the mesh (`feab.kernel.blocks`) -> `arrays` (prefix blk_) and `info["blocks"]`; the
    analysis types that eliminate constraint equations (`_space.Space`) take them."""
    if "constraints" not in caps:
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}) cannot take surface springs or point / "
                                  f"surface masses ({', '.join(ctx.blocks.labels)}); static, modal, buckling, model_check, the "
                                  "response analyses and the time integrations can")
    for kind in ("K", "M"):
        blk = ctx.blocks.finish(kind)
        if blk is not None:
            arrays.update(blk.to_arrays(f"blk_{kind}_"))
    info["blocks"] = {"labels": list(ctx.blocks.labels)}


def _check_physics(f, physics: str, analysis: Analysis) -> None:
    if f.PHYSICS != physics:
        raise DiscretizationError(f"{f.KIND!r} is a {f.PHYSICS} feature; analysis {analysis.name!r} is {physics}")


def shared_faces(a: np.ndarray, b: np.ndarray) -> bool:
    """True when two face lists (tri connectivity) have a face in common: the same corner nodes in the same sense of
    rotation (the two sides of a shell face are different faces)."""
    if len(a) == 0 or len(b) == 0:
        return False

    def keys(t):                                            # the smallest corner first, the cyclic order kept
        c = np.asarray(t)[:, :3]
        i = np.argmin(c, axis=1)
        return {tuple(r) for r in np.take_along_axis(c, (i[:, None] + np.arange(3)) % 3, axis=1).tolist()}
    return bool(keys(a) & keys(b))
