"""Command `check_setup`: what is wrong or doubtful in the setup of an analysis BEFORE it is solved - the list a window shows
in a dialog (errors block the solve, warnings ask). It reads the project, the cached mesh (or the cached geometry preview)
and the state of the analyses; it never meshes or solves, so it is cheap and may run beside a long command."""
from __future__ import annotations


import numpy as np

from feab import modules
from feab.app.session import CommandError, Session, command
from feab.model import SchemaError, Selection, dump, selection_names

# analyses that need no load (what they compute does not come from the loads)
NO_LOAD_TYPES = frozenset({"modal", "buckling", "model_check", "fatigue", "shell_modal", "twod_modal", "frame_modal"})
EXCITATION_ONLY = frozenset({"harmonic", "random_vibration", "response_spectrum"})      # driven by a base excitation feature only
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


def _mesh_refs(project) -> set[str]:
    refs = set()
    for name in project.mesh_names():
        refs |= {fs.selection for fs in project.mesh_settings(name).face_sizes}
    return refs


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
    out = _mesh_refs(project)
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
        parts = getattr(mesh, "tet_part", None)
        names = list(getattr(mesh, "part_names", []) or [])
        in_parts = ""
        if parts is not None and names:
            ids, cnt = np.unique(np.asarray(parts)[idx], return_counts=True)
            in_parts = " in " + ", ".join(f"'{names[i] if 0 <= i < len(names) else i}' ({c})" for i, c in zip(ids, cnt))
        e = int(idx[np.argmin(q.radius_ratio[idx])])
        box = q.centroid[idx]
        out.error("mesh_degenerate", item,
                  f"{n_flat} of {q.n} elements are flat (radius ratio < {mq.RADIUS_RATIO_DEGENERATE:g} or a dihedral angle > "
                  f"{mq.DIHEDRAL_MAX_DEGENERATE:g} deg){in_parts}; worst element {e} at ({', '.join(f'{c:.4g}' for c in q.centroid[e])}), "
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
    out = [f"{n}{ax}" for n, vec, off in (("F", load.F, 0), ("M", load.M, 3)) for i, (ax, v) in enumerate(zip("xyz", vec))
           if v and held[off + i] is not None]
    return out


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


@command(readonly=True)
def check_setup(self: Session, analysis: str) -> list[dict]:
    """Check the setup of an analysis before it is solved. Returns a list of {level: error | warning | info, message, item, code}:
    errors = the solve would fail or is meaningless (no supports of a statics, an unknown or empty selection, a part without a
    material or a needed property, a missing link or setting), warnings = doubtful (no loads, a load on a fixed face, a
    possible rigid-body motion), infos = notes (free-free modal, an unused selection, the mesh is not generated yet, a
    source analysis that is solved first). The face checks use the generated mesh, else the cached geometry preview."""
    from feab.analyses import TYPES, physics_of
    p = self.project
    a = p.analysis(analysis)
    mod = TYPES.get(a.type)
    out = _Items()
    for why in p.inactive(a):
        out.error("inactive", f"analysis '{a.name}'", why)
    if mod is None:
        out.error("unknown_type", f"analysis '{a.name}'", modules.missing_text(f"the analysis type {a.type!r}", p.modules.get(a.type, "")))
        return out.rows
    physics = physics_of(p, a)
    solves_project = bool(getattr(mod, "SOLVES_PROJECT", False))
    needs_mesh = not solves_project
    where = f"analysis '{a.name}'"

    # ---- settings and links
    for k, v in {**getattr(mod, "SETTINGS", {}), **a.settings}.items():
        if v is None:
            out.error("setting_missing", f"setting '{k}'", f"the setting {k!r} is required (command set_settings)")
    roles = getattr(mod, "INPUTS", {})
    optional = getattr(mod, "OPTIONAL_INPUTS", ())
    for r in roles:
        if r not in a.links and r not in optional:
            out.error("link_missing", f"link '{r}'", f"the input {r!r} is not linked to an analysis (needs a {roles[r]} analysis)")
    names = {x.name for x in p.analyses}
    for role, src in a.links.items():
        if src not in names:
            out.error("link_unknown", f"link '{role}'", f"the input {role!r} is linked to {src!r}, which is not an analysis of the project")
            continue
        try:
            self._check_link_type(a, role, src)
        except CommandError as e:
            out.error("link_type", f"link '{role}'", str(e))
    sources = set(a.links.values())
    for role, case, _, f in a.feature_slots():
        for src in f.sources():
            sources.add(src)
            if src not in names:
                out.error("source_missing", _label(role, f, case), f"{f.KIND} reads the results of the analysis {src!r}, "
                                                                   "which is not in the project (missing link)")
    for src in sorted(sources & names):
        st = self.state(src)
        if st == "failed":
            out.warn("source_failed", f"analysis '{src}'", f"the analysis {src!r}, which {a.name!r} takes results from, failed "
                                                           f"the last time: {self.failure(src)}")
        elif st != "up_to_date":
            out.info("source_unsolved", f"analysis '{src}'", f"{src!r} is {st.replace('_', ' ')}: it is solved first")
        other = p.analysis(src)
        if other.mesh != a.mesh and (why := self._cross_mesh_refusal(a, src)):
            out.error("cross_mesh", f"analysis '{src}'", f"{src!r} is on the mesh {other.mesh!r}, {a.name!r} on {a.mesh!r}: {why}")

    # ---- the geometry, the mesh, the faces
    try:
        p.geometry.validate()
        geometry_ok = True
    except Exception as e:                                           # noqa: BLE001 - SchemaError with the text for the user
        out.error("geometry", "geometry", str(e))
        geometry_ok = False
    if geometry_ok and p.geometry.kind in ("step", "mesh") and not (self.base / p.geometry.path).is_file():
        out.error("geometry_file", "geometry", f"the geometry file {p.geometry.path!r} does not exist (looked in {self.base})")
        geometry_ok = False
    faces = Faces(self, a.mesh) if geometry_ok and needs_mesh else None
    if needs_mesh and geometry_ok:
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
    if geometry_ok and physics != "frame" and _file_changed(p, self.base):
        out.warn("geometry_changed", "geometry", "the geometry file changed after the faces of the selections were chosen, so their "
                                                 "numbers may belong to other faces: run replace_geometry with the same file")
    if physics == "frame" and (p.frame is None or not p.frame.members):
        out.error("frame_missing", "frame", "the project has no frame model (nodes, sections, members)")

    # ---- selections of the features
    sel_by_name = {s.name: s for s in p.selections}
    used_all = used_selections(p)
    refs: list[tuple[str, str, object, str]] = []                    # (role, case, feature, selection name)
    for role, case, _, f in a.feature_slots():
        for s in selection_names(f):
            refs.append((role, case, f, s))
    reported, checked = set(), set()
    surface = physics in ("shell", "twod") and faces is not None and faces.mesh is not None
    if physics == "thermal" and faces is not None and faces.mesh is not None:      # shells: a temperature takes nodes
        from feab.discrete import shell_part_ids
        surface = bool(len(shell_part_ids(faces.mesh)))
    for role, case, f, s in refs:
        if s not in sel_by_name:
            out.error("selection_unknown", _label(role, f, case), f"{f.KIND} uses the selection {s!r}, which does not exist")
            continue
        on_faces = surface and (f.KIND not in NODE_FEATURES if physics == "thermal" else f.KIND in FACE_FEATURES)
        if (s, on_faces) in checked or faces is None:
            continue
        checked.add((s, on_faces))
        reported.add(s)
        sel = sel_by_name[s]
        cp = faces.curves_points(sel) if (sel.edges or sel.points) else None
        if cp is not None and ((sel.edges and not cp[0]) or (sel.points and not cp[1])):
            out.error("selection_empty", f"selection '{s}'", f"the selection {s!r} has no curve or point on the mesh "
                                                             f"(used by {_label(role, f, case)}; an older mesh: mesh again)")
        if surface:                                              # shell / 2D: supports and line loads take nodes
            if faces.surface_nodes(sel) == 0:
                out.error("selection_empty", f"selection '{s}'", f"the selection {s!r} has no node of the surface mesh "
                                                                 f"(used by {_label(role, f, case)})")
            elif on_faces and not faces.faces(sel):
                out.error("selection_empty", f"selection '{s}'", f"the selection {s!r} has only nodes of an edge, no face of the "
                                                                 f"surface mesh, and {_label(role, f, case)} acts on faces")
            continue
        fs = faces.faces(sel)
        if fs is not None and not fs:
            out.error("selection_empty", f"selection '{s}'", f"the selection {s!r} has no face on the {faces.source} "
                                                             f"(used by {_label(role, f, case)})")
    if faces is not None and faces.source:
        for s in p.selections:
            if s.name in reported or s.name not in used_all:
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
            for s in p.selections:
                gone = sorted(set(s.faces) - known)
                if gone:
                    out.warn("selection_faces", f"selection '{s.name}'", f"the selection {s.name!r} lists the faces "
                                                                         f"{', '.join(map(str, gone))}, which the geometry does not have")

    # ---- supports
    inherited = getattr(mod, "INHERIT_SUPPORTS", None)
    src_a = p.analysis(a.links[inherited]) if inherited and a.links.get(inherited) in names else None
    supports = a.supports or (src_a.supports if src_a is not None else [])
    requires = getattr(mod, "REQUIRES_SUPPORT", True) and a.type not in FREE_BODY_OK
    if requires and not supports and not (inherited and inherited in a.links):
        if physics == "thermal":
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
    if requires and physics == "structural" and a.supports and not local and not any(f.KIND == "fixed" for f in a.supports):
        comp = {c for f in a.supports if f.KIND == "displacement" for c in "xyz" if getattr(f, f"u{c}", None) is not None}
        if len(comp) < 3:
            out.warn("mechanism", where, f"the supports prescribe displacements in {', '.join(sorted(comp)) or 'no direction'} only: "
                                         f"the model may move in {', '.join(sorted(set('xyz') - comp))} as a rigid body (a mechanism) "
                                         "unless a connection or contact holds it")

    # ---- loads
    exc = getattr(mod, "EXCITATIONS", frozenset())
    if a.type in EXCITATION_ONLY and not any(ld.KIND in exc for c in a.cases for ld in c.loads):
        out.error("no_excitation", where, f"no excitation: {a.type} needs a {' / '.join(sorted(exc))} load in a load case")
    elif a.type not in NO_LOAD_TYPES and not getattr(mod, "NO_LOADS", False):
        load_count = sum(len(c.loads) for c in a.cases)
        if not a.cases or load_count == 0:
            out.warn("no_load", where, "no loads: the result of this analysis is zero" if physics != "thermal" else
                     "no heat loads: the temperature is the prescribed one everywhere")
        else:
            for c in a.cases:
                if not c.loads:
                    out.warn("empty_case", f"load case '{c.name}'", f"the load case {c.name!r} has no loads")
    for c in a.cases:
        seen = {}
        for ld in c.loads:
            key = (ld.KIND, tuple(selection_names(ld)))
            if selection_names(ld) and key in seen:
                out.warn("duplicate_load", f"load case '{c.name}'", f"two {ld.KIND} loads on the same selection "
                                                                    f"{', '.join(selection_names(ld))!r} in the case {c.name!r}: they add up")
            seen[key] = True

    # ---- load and support on the same faces
    if faces is not None and faces.source:
        held: list[tuple[object, set[int]]] = []
        for f in a.supports:
            if f.KIND in SUPPORT_HOLDS:
                for s in selection_names(f):
                    if s in sel_by_name and (fs := faces.faces(sel_by_name[s])):
                        held.append((f, fs))
        for i, (f1, a1) in enumerate(held):
            for f2, a2 in held[i + 1:]:
                if a1 & a2:
                    out.warn("support_overlap", _label("support", f2), f"{f2.KIND} and {f1.KIND} hold the same faces "
                                                                          f"({', '.join(map(str, sorted(a1 & a2)))}): over-constrained")
        for role, case, _, f in a.feature_slots():
            if role != "load" or not (f.KIND in LOAD_ON_FACES or f.ON_FACES):
                continue
            for s in selection_names(f):
                fs = faces.faces(sel_by_name[s]) if s in sel_by_name else None
                for sf, sa in held:
                    if fs and sa & fs:
                        shared = _shared_reference(f, sf, s)
                        if shared is not None:          # one reference point: only the held components take the load
                            if shared:
                                out.warn("load_on_support", _label(role, f, case),
                                         f"the {f.KIND} on {s!r} and the {sf.KIND} share one reference point; "
                                         f"{', '.join(shared)} of the load act(s) on held components and go(es) straight "
                                         "into the support (the free components carry the rest)")
                            continue
                        out.warn("load_on_support", _label(role, f, case),
                                 f"the {f.KIND} on {s!r} acts on faces that are held by {sf.KIND} "
                                 f"({', '.join(map(str, sorted(sa & fs)))}): the load goes straight into the support")

    # ---- a curve times a temperature in degC: its zero is 0 degC, not the cold of space
    if a.type == "transient_heat":
        for role, case, _, f in a.feature_slots():
            crv = getattr(f, "curve", None)
            T_amb = {"radiation": "ambient", "cavity_radiation": "space_temperature"}.get(f.KIND)
            if crv is None or T_amb is None or abs(getattr(f, T_amb)) in (0.0, 1.0):       # 1 = the curve holds the temperatures
                continue
            if crv.shape != "table" or any(abs(pt[1]) < 1e-9 for pt in crv.points):
                out.warn("ambient_curve", _label(role, f, case), f"the curve multiplies the temperature of the surroundings "
                         f"({getattr(f, T_amb):g} degC): where it is 0 they have 0 degC = 273 K, they are not switched off; for a "
                         "changing temperature give 1 here and the temperatures in degC in the table")

    # ---- parts, materials
    part_names = faces.parts if faces is not None else None
    mats = {m.name: m for m in p.materials}
    kinds = {f.KIND for _, _, _, f in a.feature_slots()}
    if physics in ("structural", "shell", "twod", "thermal"):
        if not p.materials:
            out.error("no_material", "materials", "the project has no material")
        else:
            used: dict[str, list[str]] = {}
            of_plies: set[str] = set()
            shell_parts = set(part_names or []) if physics == "shell" else set()
            if physics in ("shell", "thermal") and faces is not None and faces.mesh is not None:
                from feab.discrete import shell_part_ids
                shell_parts = {faces.mesh.part_names[i] for i in shell_part_ids(faces.mesh)}
            for pn in (part_names if part_names is not None else []):
                lay = p.shell_layups.get(pn) if pn in shell_parts else None
                if lay is not None:                    # a laminate: the materials of its plies, none of the part itself
                    for nm in dict.fromkeys(ply.material for ply in lay.plies):
                        if nm in mats:
                            used.setdefault(nm, []).append(pn)
                            of_plies.add(nm)
                        else:
                            out.error("material_unknown", f"part '{pn}'", f"the layup of the part {pn!r} has the material {nm!r}, "
                                                                          "which does not exist")
                    continue
                nm = p.assignment.get(pn) or p.default_material
                if not nm and len(p.materials) == 1:
                    nm = p.materials[0].name
                if not nm:
                    out.error("part_no_material", f"part '{pn}'", f"the part {pn!r} has no material (assign one or set the default)")
                    continue
                if nm not in mats:
                    out.error("material_unknown", f"part '{pn}'", f"the part {pn!r} has the material {nm!r}, which does not exist")
                    continue
                used.setdefault(nm, []).append(pn)
            if p.default_material and p.default_material not in mats:
                out.error("material_unknown", "materials", f"the default material {p.default_material!r} does not exist")
            if part_names is None:                     # the parts are not known yet: the default and the assigned materials
                if not p.default_material and len(p.materials) > 1 and not p.assignment:
                    out.error("no_default_material", "materials", "there is no default material and the project has several: "
                                                                  "assign a material to every part")
                for nm in [p.default_material or (p.materials[0].name if len(p.materials) == 1 else ""), *p.assignment.values()]:
                    if nm in mats:
                        used.setdefault(nm, [])
            elif part_names:
                for pn, nm in p.assignment.items():
                    if pn not in part_names:
                        out.warn("assignment_stale", f"part '{pn}'", f"a material is assigned to the part {pn!r}, which the model does not have")
            for nm, parts in used.items():
                m, item = mats[nm], f"material '{nm}'"
                if physics == "thermal":
                    if m.k <= 0:
                        out.error("material_property", item, f"the material {nm!r} has no thermal conductivity k")
                    if a.type == "transient_heat" and (m.rho <= 0 or m.cp <= 0):
                        out.error("material_property", item, f"the material {nm!r} needs the density and the specific heat cp "
                                                             "for a transient heat analysis")
                    continue
                if m.E <= 0:
                    out.error("material_property", item, f"the material {nm!r} has no Young's modulus E")
                if m.rho <= 0 and a.type in NEEDS_DENSITY:
                    out.error("material_property", item, f"the material {nm!r} has no density: {a.type} needs the mass")
                elif m.rho <= 0 and "acceleration" in kinds | {"shell_acceleration", "twod_acceleration"}:
                    out.warn("material_property", item, f"the material {nm!r} has no density: the acceleration (gravity) load is zero on it")
                expands = (m.alpha != 0 or any(row.alpha is not None for row in m.temperature_table)
                           or nm in of_plies and m.model == "orthotropic")       # a carbon ply may have 0; a negative one is a value too
                if not expands and kinds & set(THERMAL_STRAIN_LOADS):
                    out.error("material_property", item, f"the material {nm!r} has no thermal expansion alpha: the temperature load "
                                                         "has no effect")
                if a.type in ("nonlinear_static", "nonlinear_dynamic") and m.Re <= 0 and not m.plastic_curve:
                    out.warn("material_property", item, f"the material {nm!r} has no yield strength Re or plastic curve: it stays elastic")
                if a.type in ("static", "nonlinear_static", "shell_static", "twod_static") and m.Re <= 0 and m.Rm <= 0:
                    out.info("material_strength", item, f"the material {nm!r} has no Re and no Rm: the results have no safety factor")
    tabbed = sorted(nm for nm in (used if physics in ("structural", "shell", "twod", "thermal") and p.materials else {})
                    if mats[nm].temperature_table)
    if physics == "frame":
        tabbed = (sorted({m.material for m in getattr(p.frame, "sections", []) or []} & {m.name for m in p.materials if m.temperature_table})
                  if getattr(p, "frame", None) is not None else [])
    if tabbed:                                    # temperature-dependent materials that the analysis does not evaluate
        from feab.analyses import temperature_coverage as coverage
        why = coverage(p, a)
        if why:
            out.warn("temperature_table", where, f"material(s) {', '.join(map(repr, tabbed))} have a temperature table; "
                                                 f"{a.type} uses the constants or the values at T_ref ({why})")
    thin = part_names or [] if physics == "shell" else []
    if physics == "thermal" and faces is not None and faces.mesh is not None:
        from feab.discrete import shell_part_ids
        thin = [faces.mesh.part_names[i] for i in shell_part_ids(faces.mesh)]
    if thin:
        layups = getattr(p, "shell_layups", None) or {}
        for pn in thin:
            if p.shell_thickness.get(pn, 0.0) <= 0 and pn not in layups:    # a layup gives the thickness (sum of plies)
                out.error("shell_thickness", f"part '{pn}'", f"the surface part {pn!r} has no shell thickness "
                                                             "(command set_shell_thickness or set_shell_layup)")

    # ---- selections nobody uses
    for s in p.selections:
        if s.name not in used_all:
            out.info("selection_unused", f"selection '{s.name}'", f"the selection {s.name!r} is not used by any feature or refinement")

    order = {"error": 0, "warning": 1, "info": 2}
    out.rows.sort(key=lambda r: order[r["level"]])
    return out.rows


def worst_level(items: list[dict]) -> str:
    """"error", "warning", "info" or "" (an empty list) - what a window needs to decide whether to block or ask."""
    for lv in ("error", "warning", "info"):
        if any(i["level"] == lv for i in items):
            return lv
    return ""
