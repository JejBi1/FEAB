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
import json
from pathlib import Path

import numpy as np

from feab.kernel import integrate
from feab.kernel.elements import iso_C
from feab.mesh import Mesh
from feab.model import Analysis, Project, SchemaError, Selection


class DiscretizationError(ValueError):
    pass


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


def resolve_selection(sel: Selection, mesh: Mesh) -> np.ndarray:
    """Indices of the mesh faces (tris) of a selection."""
    k = len(mesh.tris)
    ok = mesh.tri_parts[:, 1] < 0                              # outer faces only (not the interfaces between parts)
    if sel.faces:
        ok &= np.isin(mesh.tri_face, np.asarray(sel.faces, np.int32))
    if sel.parts:
        idx = [mesh.part_index(p) for p in sel.parts]
        ok &= np.isin(mesh.tri_parts[:, 0], idx)
    X = mesh.nodes[mesh.tris] if k else np.zeros((0, 6, 3))
    if sel.plane is not None:
        n = np.asarray(sel.plane.normal, float)
        n /= np.linalg.norm(n)
        dist = np.abs((X - np.asarray(sel.plane.point, float)) @ n)
        ok &= (dist <= sel.plane.tol).all(axis=1)
    if sel.box is not None:
        lo, hi = np.asarray(sel.box.lo, float), np.asarray(sel.box.hi, float)
        ok &= ((X >= lo) & (X <= hi)).all(axis=(1, 2))
    out = np.nonzero(ok)[0]
    if not len(out):
        raise DiscretizationError(f"selection {sel.name!r} has no face in the mesh")
    return out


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
        self.inputs = inputs or {}
        self.totals: dict[int, dict[str, float]] = {}
        self.films: list[tuple[str, np.ndarray, float, float, dict | None]] = []        # (label, tris, h, ambient, curve)
        self.radiations: list[tuple[str, np.ndarray, float, float, dict | None]] = []   # (label, tris, eps, ambient, curve)
        self.cavities: list[dict] = []          # cavity radiation: settings + (selection, tris, emissivity) per surface
        self.dT: np.ndarray | None = None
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
        self.split_alias: np.ndarray | None = None   # open weld roots, contacts: original node of every extra node (feab.mesh.split)
        self.split_part: np.ndarray | None = None    # part whose elements use every extra node
        self.split_share: np.ndarray | None = None   # rows (extra node i, part q): part q uses that copy too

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
        """Mesh faces (tri6 connectivity) of a selection."""
        if selection not in self._sel:
            try:
                sel = self.project.selection(selection)
            except SchemaError as e:
                raise DiscretizationError(str(e)) from None
            self._sel[selection] = resolve_selection(sel, self.mesh)
        return self.mesh.tris[self._sel[selection]]

    def nodes_of(self, selection: str) -> np.ndarray:
        return np.unique(self.faces(selection))

    def elements_of(self, parts: list[str]) -> np.ndarray:
        """Element indices of parts (all elements for an empty list)."""
        if not parts:
            return np.arange(len(self.mesh.tets))
        try:
            idx = [self.mesh.part_index(p) for p in parts]
        except Exception as e:
            raise DiscretizationError(str(e)) from None
        return np.nonzero(np.isin(self.mesh.tet_part, idx))[0]

    @property
    def density(self) -> np.ndarray:
        if self._density is None:
            rho = np.array([self.project.material_of(p).rho for p in self.mesh.part_names])
            self._density = rho[self.mesh.tet_part]
        return self._density

    def input(self, analysis: str):
        """Results of a linked analysis (solved before this one by the session)."""
        if analysis not in self.inputs:
            raise DiscretizationError(f"the results of analysis {analysis!r} are not available (is it solved and linked?)")
        return self.inputs[analysis]

    # contributions
    def fix(self, label: str, nodes: np.ndarray, comps=None, values=None, curve: dict | None = None) -> None:
        """Constrain components of nodes; a DOF already held by another support keeps its first owner and its first value.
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
        for c, v in zip(comps, values):
            d = self.ncomp * nodes + c
            held = self.fixed[d]
            keep_first = np.zeros(len(d), bool)
            if held.any():
                old = self.g[d[held]]
                clash = np.abs(old - v) > 1e-12 * np.maximum(np.abs(old), abs(v))
                if clash.any():
                    keep_first[np.nonzero(held)[0][clash]] = True
                    dk = d[held][clash]
                    for o in np.unique(self.owner[dk]):
                        sel = self.owner[dk] == o
                        rec = self._clashes.setdefault((int(o), li), {"nodes": set(), "first": float(self.g[dk[sel][0]]), "later": float(v)})
                        rec["nodes"].update((dk[sel] // self.ncomp).tolist())
            new = ~held
            self.owner[d[new]] = li
            self.fixed[d] = True
            self.g[d[new]] = v                                   # a held DOF keeps its first value
            self.g_curve[d[~keep_first]] = ci

    @property
    def warnings(self) -> list[str]:
        """One text per pair of supports that prescribed different values at the same degrees of freedom."""
        return [f"supports {self.labels[o]!r} and {self.labels[li]!r} prescribe different values ({r['first']:.6g} and "
                f"{r['later']:.6g}) at {len(r['nodes'])} shared node(s) (faces that share an edge): the value of "
                f"{self.labels[o]!r} (the first) is kept; give the shared edge to one support to decide it" for (o, li), r in self._clashes.items()]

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
                if _shared_faces(tris, t):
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
                if _shared_faces(ta, tb):
                    raise DiscretizationError(f"cavity radiation {label!r}: the selections {sa!r} and {sb!r} share faces; "
                                              "every face must be in one selection only")
            for rl, tr, *_ in self.radiations:
                if _shared_faces(ta, tr):
                    raise DiscretizationError(f"cavity radiation {label!r}: faces of {sa!r} are also under the radiation "
                                              f"{rl!r}; a face radiates either to the ambient or in a cavity, not in both")
            for cav in self.cavities:
                for sc, tc, _ in cav["surfaces"]:
                    if _shared_faces(ta, tc):
                        raise DiscretizationError(f"cavity radiation {label!r}: faces of {sa!r} are also in "
                                                  f"{cav['label']!r} ({sc!r})")
        if not settings["closed"] and settings["space_temperature"] + ABS_ZERO < 0.0:
            raise DiscretizationError(f"cavity radiation {label!r}: the space temperature is below absolute zero")
        self.cavities.append({"label": label, "surfaces": [(s, np.asarray(t, np.int64), float(e)) for s, t, e in surfaces],
                              **settings})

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

    def add_probe(self, name: str, nodes: np.ndarray, weights: np.ndarray, meta: dict) -> None:
        """A probe (`feab.post.probes`): the response = sum of weights times the nodal values; structural only."""
        if self.physics != "structural":
            raise DiscretizationError("a probe belongs to a structural analysis")
        if any(p[0] == name for p in self.probes):
            raise DiscretizationError(f"probe name {name!r} used twice")
        self.probes.append((name, np.asarray(nodes, np.int64), np.asarray(weights, float), dict(meta)))

    def add_temperature_change(self, dT: np.ndarray, curve: dict | None = None, follow: tuple | None = None) -> None:
        """Structural: nodal temperature change T - T_ref of the current load case (adds up). The time integrations take
        `curve` = a(t) dT, or `follow` = (times (nt,), dT frames (n, nt)) linear between the frames, end frame after the
        last; `dT` (what the other analyses use) is the change at factor 1 / at the time of the feature."""
        if self.physics != "structural" or self.case < 0:
            raise DiscretizationError("a temperature change belongs to a load case of a structural analysis")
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


def build(project: Project, mesh: Mesh, analysis: Analysis, physics: str = "structural", inputs: dict | None = None,
          settings: dict | None = None, require_support: bool = True, capabilities: frozenset[str] | None = None) -> DiscreteModel:
    """Discretize one analysis. `physics` comes from its analysis type, `inputs` = results of the linked analyses;
    `require_support` False for types that take a free body (natural frequencies); `capabilities` = what the analysis type
    takes from the discretization ("constraints", "probes"; default: those registered for its type in `CAPABILITIES`)."""
    caps = CAPABILITIES.get(analysis.type, frozenset()) if capabilities is None else capabilities
    cases = analysis.cases or []
    mesh, split = _open_contacts(project, mesh, analysis, physics)      # weld roots, contacts: copy nodes first
    ctx = Context(project, mesh, len(cases), physics, inputs)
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
            ld.discretize(ctx)
    for pr in getattr(analysis, "probes", []):          # probes of the response / time-integration analyses
        _check_physics(pr, physics, analysis)
        pr.discretize(ctx)
    mats, mat_of_part = [], []
    for p in mesh.part_names:
        m = project.material_of(p)
        if m.name not in [x.name for x in mats]:
            mats.append(m)
        mat_of_part.append([x.name for x in mats].index(m.name))
    mat_of = np.asarray(mat_of_part, np.int32)[mesh.tet_part]
    sup = {lab: np.nonzero(ctx.owner == i)[0] for i, lab in enumerate(ctx.labels)}
    names = [c.name for c in cases] or ["(no load)"]
    info = {"physics": physics, "type": analysis.type, "settings": dict(settings or {}), "mesh": mesh.summary(),
            "materials": [m.name for m in mats], "volume": float(integrate.tet_volumes(mesh.nodes, mesh.tets).sum()),
            "load_totals": {names[k]: v for k, v in ctx.totals.items()},
            "excitation": {names[k]: v for k, v in ctx.excitation.items()}}
    if ctx.warnings:                                       # reaches the result info (`session.summarize`: "warnings")
        info["warnings"] = ctx.warnings
    arrays: dict[str, np.ndarray] = {}
    F = ctx.F
    if physics == "structural":
        if require_support and not ctx.fixed.any():
            raise DiscretizationError(f"analysis {analysis.name!r} has no support")
        for m in mats:
            if m.E <= 0:
                raise DiscretizationError(f"material {m.name!r} has no Young's modulus")
        Ctab = np.stack([iso_C(m.E, m.nu) for m in mats])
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
        if ctx.constraints is not None:
            _add_constraints(ctx, analysis, caps, names, arrays, info)
        if ctx.probes:
            _add_probes(ctx, analysis, caps, arrays, info)
        if ctx.contacts:
            _add_contacts(ctx, analysis, arrays, info)
    else:
        transient = analysis.type == "transient_heat"
        for m in mats:
            if m.k <= 0:
                raise DiscretizationError(f"material {m.name!r} has no thermal conductivity (k)")
            if transient and (m.cp <= 0 or m.rho <= 0):
                raise DiscretizationError(f"material {m.name!r} needs a density and a specific heat (cp) for a transient analysis")
        Ctab = np.stack([m.k * W_MK * np.eye(3) for m in mats])
        arrays["capacity"] = np.array([m.rho * m.cp * J_KGK for m in mats])[mat_of]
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
        if ctx.curved or "film_curves" in info or ctx.g_curves:
            F = _thermal_histories(ctx, arrays, info, F)
        open_cavity = any(not c["closed"] for c in ctx.cavities)
        if not ctx.fixed.any() and not ctx.films and not rad and not open_cavity:
            raise DiscretizationError(f"analysis {analysis.name!r} has no prescribed temperature, no convection, no radiation and no "
                                      "open cavity: "
                                      "the temperature level is not defined")
    _finalize(ctx, analysis, arrays, info)
    if split is not None:                                  # the extra nodes of the open weld roots (feab.mesh.split)
        arrays.update(split_alias=split["alias"], split_part=split["part"])
        if len(split["share"]):
            arrays["split_share"] = split["share"]
        info["open_root"] = split["info"]
    return DiscreteModel(mesh.nodes, mesh.tets, mat_of, Ctab, ctx.density, ctx.fixed, ctx.g, F, names, sup, info, ctx.ncomp, arrays)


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
    and master faces and `info["contacts"]`; only the analysis type nonlinear_static (CalculiX) takes them."""
    if analysis.type != "nonlinear_static":
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}): contact pairs need the analysis type nonlinear_static")
    from feab.mesh.worker import TET_FACES
    tets = ctx.mesh.tets
    keys = np.sort(tets[:, :4][:, TET_FACES].reshape(-1, 3), axis=1)
    index = {tuple(k): j for j, k in enumerate(keys.tolist())}
    out = []
    for i, c in enumerate(ctx.contacts):
        for side in ("slave", "master"):
            rows = []
            for t in np.sort(c[f"{side}_tris"][:, :3], axis=1).tolist():
                j = index.get(tuple(t))
                if j is None:
                    raise DiscretizationError(f"contact {c['name']!r}: a {side} face is not a face of an element")
                rows.append((j // 4, j % 4 + 1))
            arrays[f"ct{i}_{side[0]}"] = np.asarray(rows, np.int64).reshape(-1, 2)
        arrays[f"ct{i}_n"] = np.unique(c["slave_tris"]).astype(np.int64)      # all slave nodes (corners + mid-sides)
        out.append({k: v for k, v in c.items() if not k.endswith("_tris")})
    info["contacts"] = out


def _add_probes(ctx: Context, analysis: Analysis, caps: frozenset[str], arrays: dict, info: dict) -> None:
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
    """Constraint equations of the features (bolts) -> `arrays` (prefix con_) and `info["constraints"]`; only analysis types
    with the capability "constraints" (CONSTRAINTS = True) eliminate them."""
    from feab.kernel.constraints import ConstraintError
    if "constraints" not in caps:
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}) cannot take constraint equations between "
                                  "nodes (bolts); static, modal, buckling, model_check, the response analyses and the "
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


def _check_physics(f, physics: str, analysis: Analysis) -> None:
    if f.PHYSICS != physics:
        raise DiscretizationError(f"{f.KIND!r} is a {f.PHYSICS} feature; analysis {analysis.name!r} is {physics}")


def _shared_faces(a: np.ndarray, b: np.ndarray) -> bool:
    """True when two face lists (tri connectivity) have a face in common (same sorted corner nodes)."""
    if len(a) == 0 or len(b) == 0:
        return False
    ka = {tuple(r) for r in np.sort(np.asarray(a)[:, :3], axis=1).tolist()}
    return any(tuple(r) in ka for r in np.sort(np.asarray(b)[:, :3], axis=1).tolist())
