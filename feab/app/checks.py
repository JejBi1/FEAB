"""Command `check_setup`: what is wrong or doubtful in the setup of an analysis BEFORE it is solved - the list a window shows
in a dialog (errors block the solve, warnings ask). It reads the project, the cached mesh (or the cached geometry preview)
and the state of the analyses; it never meshes or solves, so it is cheap and may run beside a long command."""
from __future__ import annotations

import numpy as np

from feab import modules
from feab.app.session import CommandError, Session, command
from feab.model import SchemaError, Selection, dump, selection_names

# analyses that need no load (what they compute does not come from the loads)
NO_LOAD_TYPES = frozenset({"modal", "buckling", "model_check", "shell_modal", "twod_modal", "frame_modal"})
EXCITATION_ONLY = frozenset({"random_vibration", "response_spectrum"})      # driven by a base excitation feature only
EXCITATION_OR_LOAD = frozenset({"harmonic"})                    # driven by loads (their amplitudes) or by a base excitation
FREE_BODY_OK = frozenset({"frame_modal"})                      # solved without supports (REQUIRES_SUPPORT is not set there)
NEEDS_DENSITY = frozenset({"modal", "harmonic", "random_vibration", "response_spectrum", "transient", "explicit_dynamics",
                           "model_check", "shell_modal", "twod_modal", "transient_heat", "nonlinear_dynamic"})
SUPPORT_HOLDS = ("fixed", "displacement", "temperature", "shell_support", "shell_displacement", "twod_support", "remote_support",
                 "cylindrical_support", "elastic_support", "compression_only_support")                                                       # supports that hold a face
LOCAL_SUPPORTS = ("remote_support", "cylindrical_support", "elastic_support", "compression_only_support")      # their directions are not global: no mechanism guess
LOAD_ON_FACES = ("force", "pressure", "remote_force", "hydrostatic_pressure", "bearing_load", "shell_force", "shell_moment", "shell_pressure", "twod_pressure", "twod_force", "heat_flux",
                 "heat_flow", "solar_load")            # and the kinds with ON_FACES = True
THERMAL_STRAIN_LOADS = ("uniform_temperature", "temperature_expression", "temperature_field", "twod_temperature",
                        "member_temperature")


FACE_FEATURES = {"shell_pressure"}       # shell / 2D: acts on faces; the other features there take the nodes of a selection
NODE_FEATURES = {"temperature"}          # thermal: takes nodes; the other thermal features act on faces


def _file_changed(project, base) -> bool:
    """The file of the geometry was written over since the face numbers were chosen."""
    from feab.mesh.preview import changed_in_place
    keys = set(project.face_owners().values()) - {""}
    try:
        return any(changed_in_place(k, dump(project.geometry), base) for k in sorted(keys))
    except (SchemaError, OSError):                                   # a missing file has its own row
        return False


def used_selections(project) -> set[str]:
    """Selections used by any analysis feature or by a face refinement of a mesh."""
    out = {fs.selection for n in project.mesh_names() for fs in project.mesh_settings(n).face_sizes}
    for a in project.analyses:
        for f in [*a.supports, *a.connections, *a.probes, *(ld for c in a.cases for ld in c.loads)]:
            out |= set(selection_names(f))
    return out


class Faces:
    """Face numbers of the selections: from the generated mesh, else from the cached preview, else unknown (None). Read only:
    the setup check and the report use it, nothing is meshed."""

    def __init__(self, session: Session, mesh_name: str) -> None:
        from feab.app.preview import cached_preview_of
        self.mesh = session.cached_mesh(mesh_name)
        self.preview = None if self.mesh is not None else cached_preview_of(session)
        self.source = "mesh" if self.mesh is not None else ("geometry" if self.preview is not None else "")
        self._memo: dict[str, set[int] | None] = {}

    @property
    def parts(self) -> list[str] | None:
        if self.mesh is not None:
            return list(self.mesh.part_names)
        return list(self.preview.part_names) if self.preview is not None else None

    @property
    def has_solids(self) -> bool | None:
        return bool(len(self.mesh.elements)) if self.mesh is not None else None

    def curves_points(self, sel: Selection) -> tuple[int, int] | None:
        """(line elements, points) that a selection takes on the mesh; None without a mesh."""
        if self.mesh is None:
            return None
        from feab.discrete import selection_edges, selection_points
        return len(selection_edges(sel, self.mesh)), len(selection_points(sel, self.mesh))

    def surface_nodes(self, sel: Selection) -> int | None:
        """Nodes that a shell or 2D analysis takes for a selection (supports and line loads work on nodes: the nodes of
        the triangles allowed by its faces / parts rules that satisfy its plane / box / sphere rules, plus its curves and
        points, as `feab.analyses._shell` resolves them); None without a mesh."""
        if self.mesh is None:
            return None
        from feab.discrete import point_rules, selection_edges, selection_points, selection_tris
        from feab.mesh import MeshError
        m = self.mesh
        try:
            v = np.unique(m.tris[selection_tris(sel, m, outer=False, rules=False)])
        except MeshError:                                       # a part the mesh does not know
            return 0
        v = v[point_rules(sel, m.nodes[v])] if len(v) else v
        n = len(v)
        if sel.edges and len(m.edges):
            n += len(selection_edges(sel, m))
        if sel.points and len(m.vertex_node):
            n += len(selection_points(sel, m))
        return n

    def faces(self, sel: Selection) -> set[int] | None:
        """The geometry faces of a selection (empty set = it selects nothing); None when no mesh and no preview exist."""
        if sel.name not in self._memo:
            self._memo[sel.name] = self._resolve(sel)
        return self._memo[sel.name]

    def _resolve(self, sel: Selection) -> set[int] | None:
        from feab.discrete import point_rules, selection_face_ids
        if (sel.edges or sel.points) and not sel.faces:
            return None                                       # a selection of curves or points: no faces (`curves_points`)
        if self.mesh is not None:
            from feab.mesh import MeshError
            try:
                return set(selection_face_ids(sel, self.mesh))
            except MeshError:                                   # a part the mesh does not know
                return set()
        pv = self.preview
        if pv is None:
            return None
        # The preview has no tet10 triangles, only the display triangles of each geometry face: a face is taken when the
        # plane / box rule holds at all its nodes (on the mesh: at all nodes of each triangle, so a face that the rule cuts
        # may be taken in part there and not at all here).
        out = set()
        for f in pv.faces:
            fid = f["id"]
            if not f["outer"] or (sel.faces and fid not in sel.faces) or (sel.parts and not set(sel.parts) & set(f["parts"])):
                continue
            if not sel.has_point_rules or point_rules(sel, pv.nodes[np.unique(pv.tris[pv.tri_face == fid])]).all():
                out.add(fid)
        return out


_FIX = ("make the mesh finer there (set_mesh size, a face_sizes or spheres refinement), let the size follow the curvature "
        "(curvature_elements, e.g. 12), straighten or optimise the mid-side nodes (high_order_optimize = 1, or "
        "second_order_linear), or remove small features (tiny fillets, short edges, sliver faces) from the geometry")


def _mesh_quality(out: "_Items", mesh, name: str) -> None:
    """Inverted elements = an error, a poor Jacobian ratio or many poor shapes = a warning, a few poor shapes = a note. The
    measures are computed once per mesh object (`feab.mesh.quality.mesh_quality_of`): the check runs on every refresh."""
    from feab.mesh import quality as mq
    q = mq.mesh_quality_of(mesh)
    if not q.n:
        return
    item = f"mesh '{name}'"
    bad, jac, shape = int(q.invalid.sum()), int(q.jacobian_poor.sum()), int(q.shape_poor.sum())

    def where(mask) -> str:
        e = int(np.argmin(np.where(mask, q.jacobian_ratio, np.inf)))
        return f"worst element {e} at ({', '.join(f'{c:.4g}' for c in q.centroid[e])}), Jacobian ratio {q.jacobian_ratio[e]:.3g}"
    if bad:
        out.error("mesh_inverted", item, f"{bad} of {q.n} elements are inverted or folded (det J <= 0; {where(q.invalid)}): the "
                                         f"solver stops or gives wrong stresses. Fix: {_FIX}; command mesh_quality lists them")
    if jac:
        out.warn("mesh_distorted", item, f"{jac} of {q.n} elements have a Jacobian ratio below {mq.JACOBIAN_POOR} ({where(q.jacobian_poor)}): "
                                         f"curved or shifted mid-side nodes, wrong stresses there. Fix: {_FIX}")
    flat = q.degenerate
    n_flat = int(flat.sum())
    if n_flat:
        idx = np.flatnonzero(flat)
        names = list(mesh.part_names)
        in_parts = "the mesh"
        if names:
            ids, cnt = np.unique(mesh.tet_part[idx], return_counts=True)
            in_parts = ", ".join(f"'{names[i] if 0 <= i < len(names) else i}' ({c})" for i, c in zip(ids, cnt))
        e = int(idx[np.argmin(q.radius_ratio[idx])])
        box = q.centroid[idx]
        out.error("mesh_degenerate", item,
                  f"{n_flat} of {q.n} elements are flat (radius ratio < {mq.RADIUS_RATIO_DEGENERATE:g} or a dihedral angle > "
                  f"{mq.DIHEDRAL_MAX_DEGENERATE:g} deg) in {in_parts}; worst element {e} at ({', '.join(f'{c:.4g}' for c in q.centroid[e])}), "
                  f"radius ratio {q.radius_ratio[e]:.2g}; all within x {box[:, 0].min():.4g}..{box[:, 0].max():.4g}, "
                  f"y {box[:, 1].min():.4g}..{box[:, 1].max():.4g}, z {box[:, 2].min():.4g}..{box[:, 2].max():.4g}. The stiffness "
                  "is near-singular there: the equilibrium check fails or the results are wrong. Usual cause: an edge or a face of "
                  "one body lies exactly in a face or an edge of a touching body (coincident edges after the conformal join); "
                  "shift or resize one of the bodies slightly, or split the face. Command mesh_quality lists them")
        shape -= int((flat & q.shape_poor).sum())
    if shape:
        share = shape / q.n
        text = (f"{shape} of {q.n} elements ({100 * share:.2g} %) have a poor shape (radius ratio < {mq.RADIUS_RATIO_POOR} or a dihedral "
                f"angle < {mq.DIHEDRAL_MIN_POOR:g} or > {mq.DIHEDRAL_MAX_POOR:g} deg)")
        if share >= mq.POOR_SHARE_WARN:
            out.warn("mesh_poor_shape", item, f"{text}: the stresses there are unreliable. Fix: {_FIX}")
        else:
            out.info("mesh_poor_shape", item, f"{text}: harmless away from the stress peaks (command mesh_quality, window colouring "
                                              "Mesh quality)")


def _shared_reference(load, support, selection: str) -> list[str] | None:
    """A remote_force and a remote_support on the same selection and point act on one reference node (`Context.rigid_face`
    reuses the pair): the components of the load that go into a held component of the support (F into held
    displacements, M into held rotations, global axes). None = not this case (the general face check applies)."""
    if load.KIND != "remote_force" or support.KIND != "remote_support" or selection not in selection_names(support):
        return None
    if getattr(load, "csys", ""):
        return None
    pl, ps = load.point, support.point
    if (pl is None) != (ps is None) or pl is not None and any(abs(a - b) > 1e-9 for a, b in zip(pl, ps)):
        return None
    held = (support.ux, support.uy, support.uz, support.rx, support.ry, support.rz)
    return [f"{n}{ax}" for n, vec, off in (("F", load.F, 0), ("M", load.M, 3)) for i, (ax, v) in enumerate(zip("xyz", vec))
            if v and held[off + i] is not None]


class _Items:
    def __init__(self) -> None:
        self.rows: list[dict] = []

    def add(self, level: str, code: str, item: str, message: str) -> None:
        self.rows.append({"level": level, "code": code, "item": item, "message": message})

    def error(self, code: str, item: str, message: str) -> None:
        self.add("error", code, item, message)

    def warn(self, code: str, item: str, message: str) -> None:
        self.add("warning", code, item, message)

    def info(self, code: str, item: str, message: str) -> None:
        self.add("info", code, item, message)


def _label(role: str, f, case: str = "") -> str:
    ref = ", ".join(selection_names(f))
    name = getattr(f, "name", "") or getattr(f, "node", "") or ref
    return f"{role} {f.KIND}" + (f" '{name}'" if name else "") + (f" (case '{case}')" if case else "")


class _SetupCheck:
    """One run of `check_setup`: every method checks one part of the setup and adds its rows to `out`. `run` gives the order,
    which the rows of one level keep."""

    def __init__(self, session: Session, analysis: str) -> None:
        from feab.analyses import TYPES, physics_of
        self.session, self.p, self.out = session, session.project, _Items()
        self.a = self.p.analysis(analysis)
        self.mod = TYPES.get(self.a.type)
        self.where = f"analysis '{self.a.name}'"
        self.physics = physics_of(self.p, self.a) if self.mod is not None else ""
        self.names = {x.name for x in self.p.analyses}
        self.sel_by_name = {s.name: s for s in self.p.selections}
        self.faces: Faces | None = None                    # the faces of the selections; None without a usable geometry
        self.shells: list[str] | None = None               # the shell parts of a meshed shell or thermal model

    def run(self) -> list[dict]:
        out, a = self.out, self.a
        for why in self.p.inactive(a):
            out.error("inactive", self.where, why)
        if self.mod is None:
            out.error("unknown_type", self.where, modules.missing_text(f"the analysis type {a.type!r}", self.p.modules.get(a.type, "")))
            return out.rows
        self.settings_and_links()
        self.sources()
        self.geometry_and_mesh()
        self.selections()
        self.supports()
        self.loads()
        self.held_faces()
        self.ambient_curves()
        self.temperature_tables(self.materials())
        self.shell_thickness()
        in_use = used_selections(self.p)
        for s in self.p.selections:
            if s.name not in in_use:
                out.info("selection_unused", f"selection '{s.name}'", f"the selection {s.name!r} is not used by any feature or refinement")
        order = {"error": 0, "warning": 1, "info": 2}
        out.rows.sort(key=lambda r: order[r["level"]])
        return out.rows

    @property
    def parts(self) -> list[str] | None:
        """The parts of the model; None while they are not known."""
        return self.faces.parts if self.faces is not None else None

    # ---- settings and links
    def settings_and_links(self) -> None:
        out, a, mod = self.out, self.a, self.mod
        for k, v in {**getattr(mod, "SETTINGS", {}), **a.settings}.items():
            if v is None:
                out.error("setting_missing", f"setting '{k}'", f"the setting {k!r} is required (command set_settings)")
        roles = getattr(mod, "INPUTS", {})
        optional = getattr(mod, "OPTIONAL_INPUTS", ())
        for r in roles:
            if r not in a.links and r not in optional:
                out.error("link_missing", f"link '{r}'", f"the input {r!r} is not linked to an analysis (needs a {roles[r]} analysis)")
        for role, src in a.links.items():
            if src not in self.names:
                out.error("link_unknown", f"link '{role}'", f"the input {role!r} is linked to {src!r}, which is not an analysis of the project")
                continue
            try:
                self.session._check_link_type(a, role, src)
            except CommandError as e:
                out.error("link_type", f"link '{role}'", str(e))

    def sources(self) -> None:
        """The analyses that this one takes results from (links and features): there, solved, on a mesh that fits."""
        out, a = self.out, self.a
        sources = set(a.links.values())
        for role, case, _, f in a.feature_slots():
            for src in f.sources():
                sources.add(src)
                if src not in self.names:
                    out.error("source_missing", _label(role, f, case), f"{f.KIND} reads the results of the analysis {src!r}, "
                                                                       "which is not in the project (missing link)")
        for src in sorted(sources & self.names):
            st = self.session.state(src)
            if st == "failed":
                out.warn("source_failed", f"analysis '{src}'", f"the analysis {src!r}, which {a.name!r} takes results from, failed "
                                                               f"the last time: {self.session.failure(src)}")
            elif st != "up_to_date":
                out.info("source_unsolved", f"analysis '{src}'", f"{src!r} is {st.replace('_', ' ')}: it is solved first")
            other = self.p.analysis(src)
            if other.mesh != a.mesh and (why := self.session._cross_mesh_refusal(a, src)):
                out.error("cross_mesh", f"analysis '{src}'", f"{src!r} is on the mesh {other.mesh!r}, {a.name!r} on {a.mesh!r}: {why}")

    # ---- the geometry, the mesh, the faces
    def geometry_and_mesh(self) -> None:
        out, p, a, physics = self.out, self.p, self.a, self.physics
        geometry_ok = self._geometry_ok()
        if geometry_ok and not getattr(self.mod, "SOLVES_PROJECT", False):
            faces = self.faces = Faces(self.session, a.mesh)
            if faces.mesh is None:
                out.info("mesh_missing", f"mesh '{a.mesh}'", f"the mesh {a.mesh!r} is not generated yet (it is generated when solving)"
                         + ("" if faces.source else "; the checks of the faces and parts run after meshing"))
            else:
                solids = faces.has_solids
                if solids and physics in ("shell", "twod"):
                    out.error("mesh_kind", f"mesh '{a.mesh}'", f"{a.type} needs surface parts but the geometry is made of solids")
                elif solids is False and physics not in ("shell", "twod", "thermal"):
                    out.error("mesh_kind", f"mesh '{a.mesh}'", f"{a.type} needs solids but the geometry has only surface parts "
                                                               "(use shell_static / shell_modal)")
                _mesh_quality(out, faces.mesh, a.mesh)
                if physics in ("shell", "thermal"):
                    from feab.discrete import shell_part_ids
                    self.shells = [faces.mesh.part_names[i] for i in shell_part_ids(faces.mesh)]
        if geometry_ok and physics != "frame" and _file_changed(p, self.session.base):
            out.warn("geometry_changed", "geometry", "the geometry file changed after the faces of the selections were chosen, so their "
                                                     "numbers may belong to other faces: run replace_geometry with the same file")
        if physics == "frame" and (p.frame is None or not p.frame.members):
            out.error("frame_missing", "frame", "the project has no frame model (nodes, sections, members)")

    def _geometry_ok(self) -> bool:
        g, base = self.p.geometry, self.session.base
        try:
            g.validate()
        except Exception as e:                                           # SchemaError with the text for the user
            self.out.error("geometry", "geometry", str(e))
            return False
        if g.kind in ("step", "mesh") and not (base / g.path).is_file():
            self.out.error("geometry_file", "geometry", f"the geometry file {g.path!r} does not exist (looked in {base})")
            return False
        return True

    # ---- the selections
    def selections(self) -> None:
        """The selections of the features exist and take something; then those of the refinements and of other analyses."""
        out, physics, faces = self.out, self.physics, self.faces
        meshed = faces is not None and faces.mesh is not None
        surface = bool(self.shells) if physics == "thermal" else physics in ("shell", "twod") and meshed   # thermal shells: a temperature takes nodes
        checked: set[tuple[str, bool]] = set()
        for role, case, _, f in self.a.feature_slots():
            on_faces = surface and (f.KIND not in NODE_FEATURES if physics == "thermal" else f.KIND in FACE_FEATURES)
            for s in selection_names(f):
                if s not in self.sel_by_name:
                    out.error("selection_unknown", _label(role, f, case), f"{f.KIND} uses the selection {s!r}, which does not exist")
                elif faces is not None and (s, on_faces) not in checked:
                    checked.add((s, on_faces))
                    self._selection_of_feature(self.sel_by_name[s], _label(role, f, case), surface, on_faces)
        if faces is not None and faces.source:
            self._other_selections({s for s, _ in checked}, surface)

    def _selection_of_feature(self, sel: Selection, user: str, surface: bool, on_faces: bool) -> None:
        """A selection that the feature `user` takes; `surface` = a shell or 2D mesh, `on_faces` = the feature acts on faces there."""
        out, faces, item = self.out, self.faces, f"selection '{sel.name}'"
        cp = faces.curves_points(sel) if (sel.edges or sel.points) else None
        if cp is not None and ((sel.edges and not cp[0]) or (sel.points and not cp[1])):
            out.error("selection_empty", item, f"the selection {sel.name!r} has no curve or point on the mesh "
                                               f"(used by {user}; an older mesh: mesh again)")
        if surface:                                              # shell / 2D: supports and line loads take nodes
            if faces.surface_nodes(sel) == 0:
                out.error("selection_empty", item, f"the selection {sel.name!r} has no node of the surface mesh (used by {user})")
            elif on_faces and not faces.faces(sel):
                out.error("selection_empty", item, f"the selection {sel.name!r} has only nodes of an edge, no face of the "
                                                   f"surface mesh, and {user} acts on faces")
            return
        fs = faces.faces(sel)
        if fs is not None and not fs:
            out.error("selection_empty", item, f"the selection {sel.name!r} has no face on the {faces.source} (used by {user})")

    def _other_selections(self, reported: set[str], surface: bool) -> None:
        """Used selections that no feature of this analysis takes, and picked faces that the geometry does not have."""
        out, faces, in_use = self.out, self.faces, used_selections(self.p)
        for s in self.p.selections:
            if s.name in reported or s.name not in in_use:
                continue
            if surface:
                if faces.surface_nodes(s) == 0:
                    out.warn("selection_empty", f"selection '{s.name}'", f"the selection {s.name!r} has no node of the surface mesh")
                continue
            fs = faces.faces(s)
            if fs is not None and not fs:
                out.warn("selection_empty", f"selection '{s.name}'", f"the selection {s.name!r} has no face on the {faces.source}")
        if faces.source == "geometry":                               # picked face numbers that the geometry does not have
            known = {f["id"] for f in faces.preview.faces}
            for s in self.p.selections:
                gone = sorted(set(s.faces) - known)
                if gone:
                    out.warn("selection_faces", f"selection '{s.name}'", f"the selection {s.name!r} lists the faces "
                                                                         f"{', '.join(map(str, gone))}, which the geometry does not have")

    # ---- supports and loads
    def supports(self) -> None:
        out, a, where = self.out, self.a, self.where
        inherited = getattr(self.mod, "INHERIT_SUPPORTS", None)
        src_a = self.p.analysis(a.links[inherited]) if inherited and a.links.get(inherited) in self.names else None
        supports = a.supports or (src_a.supports if src_a is not None else [])
        requires = getattr(self.mod, "REQUIRES_SUPPORT", True) and a.type not in FREE_BODY_OK
        if requires and not supports and not (inherited and inherited in a.links):
            if self.physics == "thermal":
                out.error("no_support", where, "no prescribed temperature, convection or radiation: the heat has nowhere to go "
                                               "(the thermal problem is singular)")
            else:
                out.error("no_support", where, "no supports: the model is a mechanism (rigid-body motion), the stiffness matrix is singular")
        elif not requires and not supports:
            if a.type in ("modal", "shell_modal", "twod_modal", "frame_modal"):
                out.info("free_free", where, "no supports: a free-free modal analysis (the 6 rigid-body modes come out at 0 Hz)")
            elif a.type == "model_check":
                out.info("free_free", where, "no supports: the checks run on the unconstrained model (as the NASA checks want)")
        local = any(f.KIND in LOCAL_SUPPORTS or getattr(f, "csys", "") for f in a.supports)
        if requires and self.physics == "structural" and a.supports and not local and not any(f.KIND == "fixed" for f in a.supports):
            comp = {c for f in a.supports if f.KIND == "displacement" for c in "xyz" if getattr(f, f"u{c}", None) is not None}
            if len(comp) < 3:
                out.warn("mechanism", where, f"the supports prescribe displacements in {', '.join(sorted(comp)) or 'no direction'} only: "
                                             f"the model may move in {', '.join(sorted(set('xyz') - comp))} as a rigid body (a mechanism) "
                                             "unless a connection or contact holds it")

    def loads(self) -> None:
        out, a, where = self.out, self.a, self.where
        exc = getattr(self.mod, "EXCITATIONS", frozenset())
        if a.type in EXCITATION_ONLY and not any(ld.KIND in exc for c in a.cases for ld in c.loads):
            out.error("no_excitation", where, f"no excitation: {a.type} needs a {' / '.join(sorted(exc))} load in a load case")
        elif a.type in EXCITATION_OR_LOAD and not any(c.loads for c in a.cases):
            out.error("no_excitation", where, f"no excitation: {a.type} needs a load (force, pressure ...) or a "
                                              f"{' / '.join(sorted(exc))} in a load case")
        elif a.type not in NO_LOAD_TYPES and not getattr(self.mod, "NO_LOADS", False):
            if not any(c.loads for c in a.cases):
                out.warn("no_load", where, "no loads: the result of this analysis is zero" if self.physics != "thermal" else
                         "no heat loads: the temperature is the prescribed one everywhere")
            else:
                for c in a.cases:
                    if not c.loads:
                        out.warn("empty_case", f"load case '{c.name}'", f"the load case {c.name!r} has no loads")
        for c in a.cases:
            seen = set()
            for ld in c.loads:
                key = (ld.KIND, tuple(selection_names(ld)))
                if key[1] and key in seen:
                    out.warn("duplicate_load", f"load case '{c.name}'", f"two {ld.KIND} loads on the same selection "
                                                                        f"{', '.join(key[1])!r} in the case {c.name!r}: they add up")
                seen.add(key)

    def held_faces(self) -> None:
        """Two supports on the same faces, and loads on faces that a support holds."""
        out, a, faces = self.out, self.a, self.faces
        if faces is None or not faces.source:
            return

        def of(name: str) -> set[int]:
            return faces.faces(self.sel_by_name[name]) or set() if name in self.sel_by_name else set()
        held = [(f, fs) for f in a.supports if f.KIND in SUPPORT_HOLDS for s in selection_names(f) if (fs := of(s))]
        for i, (f1, a1) in enumerate(held):
            for f2, a2 in held[i + 1:]:
                if a1 & a2:
                    out.warn("support_overlap", _label("support", f2), f"{f2.KIND} and {f1.KIND} hold the same faces "
                                                                       f"({', '.join(map(str, sorted(a1 & a2)))}): over-constrained")
        for role, case, _, f in a.feature_slots():
            if role == "load" and (f.KIND in LOAD_ON_FACES or f.ON_FACES):
                for s in selection_names(f):
                    for sf, sa in held:
                        if common := sa & of(s):
                            self._load_on_support(f, _label(role, f, case), s, sf, common)

    def _load_on_support(self, load, item: str, selection: str, support, common: set[int]) -> None:
        shared = _shared_reference(load, support, selection)
        if shared is None:
            self.out.warn("load_on_support", item,
                          f"the {load.KIND} on {selection!r} acts on faces that are held by {support.KIND} "
                          f"({', '.join(map(str, sorted(common)))}): the load goes straight into the support")
        elif shared:                                       # one reference point: only the held components take the load
            self.out.warn("load_on_support", item,
                          f"the {load.KIND} on {selection!r} and the {support.KIND} share one reference point; "
                          f"{', '.join(shared)} of the load act(s) on held components and go(es) straight "
                          "into the support (the free components carry the rest)")

    def ambient_curves(self) -> None:
        """A curve times a temperature in degC: its zero is 0 degC, not the cold of space."""
        if self.a.type != "transient_heat":
            return
        for role, case, _, f in self.a.feature_slots():
            crv = getattr(f, "curve", None)
            T_amb = {"radiation": "ambient", "cavity_radiation": "space_temperature"}.get(f.KIND)
            if crv is None or T_amb is None or abs(getattr(f, T_amb)) in (0.0, 1.0):       # 1 = the curve holds the temperatures
                continue
            if crv.shape != "table" or any(abs(pt[1]) < 1e-9 for pt in crv.points):
                self.out.warn("ambient_curve", _label(role, f, case), f"the curve multiplies the temperature of the surroundings "
                              f"({getattr(f, T_amb):g} degC): where it is 0 they have 0 degC = 273 K, they are not switched off; for a "
                              "changing temperature give 1 here and the temperatures in degC in the table")

    # ---- parts, materials
    def materials(self) -> list[str]:
        """The materials of the parts and their properties; returns the names of the used ones."""
        if self.physics not in ("structural", "shell", "twod", "thermal"):
            return []
        if not self.p.materials:
            self.out.error("no_material", "materials", "the project has no material")
            return []
        mats = {m.name: m for m in self.p.materials}
        used, of_plies = self._used_materials(set(mats))
        kinds = {f.KIND for _, _, _, f in self.a.feature_slots()}
        for nm in used:
            if self.physics == "thermal":
                self._thermal_material(mats[nm])
            else:
                self._structural_material(mats[nm], nm in of_plies, kinds)
        return used

    def _used_materials(self, known: set[str]) -> tuple[list[str], set[str]]:
        """(the materials of the parts, in order; those of them that are plies of a layup)."""
        out, p, part_names = self.out, self.p, self.parts
        used: dict[str, None] = {}
        of_plies: set[str] = set()
        only = p.materials[0].name if len(p.materials) == 1 else ""
        shell_parts = set(self.shells) if self.shells is not None else set(part_names or []) if self.physics == "shell" else set()
        for pn in part_names or []:
            lay = p.shell_layups.get(pn) if pn in shell_parts else None
            if lay is not None:                    # a laminate: the materials of its plies, none of the part itself
                for nm in dict.fromkeys(ply.material for ply in lay.plies):
                    if nm in known:
                        used[nm] = None
                        of_plies.add(nm)
                    else:
                        out.error("material_unknown", f"part '{pn}'", f"the layup of the part {pn!r} has the material {nm!r}, "
                                                                      "which does not exist")
                continue
            nm = p.assignment.get(pn) or p.default_material or only
            if not nm:
                out.error("part_no_material", f"part '{pn}'", f"the part {pn!r} has no material (assign one or set the default)")
            elif nm not in known:
                out.error("material_unknown", f"part '{pn}'", f"the part {pn!r} has the material {nm!r}, which does not exist")
            else:
                used[nm] = None
        if p.default_material and p.default_material not in known:
            out.error("material_unknown", "materials", f"the default material {p.default_material!r} does not exist")
        if part_names is None:                     # the parts are not known yet: the default and the assigned materials
            if not p.default_material and len(p.materials) > 1 and not p.assignment:
                out.error("no_default_material", "materials", "there is no default material and the project has several: "
                                                              "assign a material to every part")
            used.update((nm, None) for nm in [p.default_material or only, *p.assignment.values()] if nm in known)
        elif part_names:
            for pn in p.assignment:
                if pn not in part_names:
                    out.warn("assignment_stale", f"part '{pn}'", f"a material is assigned to the part {pn!r}, which the model does not have")
        return list(used), of_plies

    def _thermal_material(self, m) -> None:
        item = f"material '{m.name}'"
        if m.k <= 0:
            self.out.error("material_property", item, f"the material {m.name!r} has no thermal conductivity k")
        if self.a.type == "transient_heat" and (m.rho <= 0 or m.cp <= 0):
            self.out.error("material_property", item, f"the material {m.name!r} needs the density and the specific heat cp "
                                                      "for a transient heat analysis")

    def _structural_material(self, m, ply: bool, kinds: set[str]) -> None:
        """`ply` = a material of a layup, `kinds` = the kinds of the features of the analysis."""
        out, a, nm, item = self.out, self.a, m.name, f"material '{m.name}'"
        if m.E <= 0:
            out.error("material_property", item, f"the material {nm!r} has no Young's modulus E")
        if m.rho <= 0 and a.type in NEEDS_DENSITY:
            out.error("material_property", item, f"the material {nm!r} has no density: {a.type} needs the mass")
        elif m.rho <= 0 and "acceleration" in kinds | {"shell_acceleration", "twod_acceleration"}:
            out.warn("material_property", item, f"the material {nm!r} has no density: the acceleration (gravity) load is zero on it")
        expands = (m.alpha != 0 or any(row.alpha is not None for row in m.temperature_table)
                   or ply and m.model == "orthotropic")       # a carbon ply may have 0; a negative one is a value too
        if not expands and kinds & set(THERMAL_STRAIN_LOADS):
            out.error("material_property", item, f"the material {nm!r} has no thermal expansion alpha: the temperature load "
                                                 "has no effect")
        if a.type in ("nonlinear_static", "nonlinear_dynamic") and m.Re <= 0 and not m.plastic_curve:
            out.warn("material_property", item, f"the material {nm!r} has no yield strength Re or plastic curve: it stays elastic")
        if a.type in ("static", "nonlinear_static", "shell_static", "twod_static") and m.Re <= 0 and m.Rm <= 0:
            out.info("material_strength", item, f"the material {nm!r} has no Re and no Rm: the results have no safety factor")

    def temperature_tables(self, used: list[str]) -> None:
        """Temperature-dependent materials that the analysis does not evaluate."""
        p, a = self.p, self.a
        if self.physics == "frame" and p.frame is not None:
            used = [s.material for s in p.frame.sections]
        tabbed = sorted({m.name for m in p.materials if m.temperature_table} & set(used))
        if not tabbed:
            return
        from feab.analyses import temperature_coverage as coverage
        why = coverage(p, a)
        if why:
            self.out.warn("temperature_table", self.where, f"material(s) {', '.join(map(repr, tabbed))} have a temperature table; "
                                                           f"{a.type} uses the constants or the values at T_ref ({why})")

    def shell_thickness(self) -> None:
        p = self.p
        thin = (self.shells or []) if self.physics == "thermal" else (self.parts or []) if self.physics == "shell" else []
        for pn in thin:
            if p.shell_thickness.get(pn, 0.0) <= 0 and pn not in p.shell_layups:    # a layup gives the thickness (sum of plies)
                self.out.error("shell_thickness", f"part '{pn}'", f"the surface part {pn!r} has no shell thickness "
                                                                  "(command set_shell_thickness or set_shell_layup)")


@command(readonly=True)
def check_setup(self: Session, analysis: str) -> list[dict]:
    """Check the setup of an analysis before it is solved. Returns a list of {level: error | warning | info, message, item, code}:
    errors = the solve would fail or is meaningless (no supports of a statics, an unknown or empty selection, a part without a
    material or a needed property, a missing link or setting), warnings = doubtful (no loads, a load on a fixed face, a
    possible rigid-body motion), infos = notes (free-free modal, an unused selection, the mesh is not generated yet, a
    source analysis that is solved first). The face checks use the generated mesh, else the cached geometry preview."""
    return _SetupCheck(self, analysis).run()


def worst_level(items: list[dict]) -> str:
    """"error", "warning", "info" or "" (an empty list) - what a window needs to decide whether to block or ask."""
    for lv in ("error", "warning", "info"):
        if any(i["level"] == lv for i in items):
            return lv
    return ""
