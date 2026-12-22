"""Commands of the named meshes: their settings, which analysis uses which, the state of each, the element quality. Registered from this module
(`@command` free functions: the first parameter is the session, named `self` like a method). The cache of the generated meshes and
`Session._put_mesh` stay in `feab.app.session`."""
from __future__ import annotations

from feab.app.session import CommandError, Session, command
from feab.model import DEFAULT_MESH, MeshSettings, Project, SchemaError, dump, load
from feab.model.schema import check_name


def _changed_mesh(project: Project, base: str, name: str, settings: dict, cmd: str) -> MeshSettings:
    try:
        return load(MeshSettings, {**dump(project.mesh_settings(base)), **settings}, f"mesh {name}")
    except SchemaError as e:
        raise CommandError(f"{cmd}: {e}") from None


@command
def set_mesh(self: Session, mesh: str = DEFAULT_MESH, **settings) -> dict:
    """Change the settings of a named mesh (size, min_size, part_sizes, algorithm; local refinement spheres
    [{center, radius, size, transition}] and face_sizes [{selection, size, transition}]; parts = mesh only these parts,
    geometry = its own geometry {kind, path | boxes} for a submodel). Only the analyses on that mesh become out of date."""
    ms = _changed_mesh(self.project, mesh, mesh, settings, "set_mesh")
    self._put_mesh(mesh, ms)
    return dump(ms)


@command
def add_mesh(self: Session, name: str, copy_from: str = DEFAULT_MESH, **settings) -> dict:
    """Add a named mesh: the settings of `copy_from` changed by the given ones. Analyses use it by the command
    set_analysis_mesh (or the setting `mesh` of add_analysis)."""
    if not name or name in self.project.mesh_names():
        raise CommandError(f"add_mesh: the mesh name {name!r} is empty or used")
    try:
        check_name(name, "add_mesh")
    except SchemaError as err:
        raise CommandError(str(err)) from None
    ms = _changed_mesh(self.project, copy_from, name, settings, "add_mesh")
    self.project.meshes[name] = ms
    return dump(ms)


@command
def remove_mesh(self: Session, name: str) -> list[str]:
    """Remove a named mesh; refused for the default mesh and for a mesh that an analysis uses."""
    if name == DEFAULT_MESH:
        raise CommandError("remove_mesh: the default mesh cannot be removed")
    if name not in self.project.meshes:
        raise CommandError(f"remove_mesh: unknown mesh {name!r} (meshes: {', '.join(self.project.mesh_names())})")
    users = [a.name for a in self.project.analyses if a.mesh == name]
    if users:
        raise CommandError(f"remove_mesh: the mesh {name!r} is used by the analyses {', '.join(users)}")
    del self.project.meshes[name]
    self._meshes.pop(name, None)
    return self.project.mesh_names()


@command(readonly=True)
def list_meshes(self: Session) -> dict:
    """The named meshes: settings, the analyses that use each, and the state (up_to_date, needs_update,
    input_missing) with the node and element counts of a generated mesh."""
    out = {}
    for name in self.project.mesh_names():
        ms = self.project.mesh_settings(name)
        row = {"settings": dump(ms), "analyses": [a.name for a in self.project.analyses if a.mesh == name]}
        try:
            key = self._mesh_key(name)
            m = self._meshes.get(name)
            row["state"] = "up_to_date" if m is not None and m.key == key else "needs_update"
            if m is not None and row["state"] == "up_to_date":
                row["summary"] = m.summary()
        except (OSError, SchemaError):
            row["state"] = "input_missing"
        out[name] = row
    return out


@command
def set_analysis_mesh(self: Session, analysis: str, mesh: str = DEFAULT_MESH) -> dict:
    """Let an analysis use a named mesh. A link to an analysis on another mesh then needs a mesh-to-mesh transfer:
    allowed for temperature_field and for base_state of modal / buckling, refused for the others (see links docs)."""
    a = self.project.analysis(analysis)
    try:
        self.project.mesh_settings(mesh)
    except SchemaError as e:
        raise CommandError(f"set_analysis_mesh: {e}") from None
    a.mesh = mesh
    return {"analysis": analysis, "mesh": mesh}


@command(readonly=True)
def mesh_quality(self: Session, mesh: str = "", per_element: bool = False, worst: int = 5) -> dict:
    """Shape quality of the tet10 elements of a generated mesh ('' = the default mesh; it is not meshed here: run mesh first).
    Measures: the Jacobian ratio min det J / max |det J| at the 4 Gauss points and the corners (1 = straight edges, < 0.1 poor,
    <= 0 inverted or folded), the radius ratio 3 r_in / R_circ of the corner tet (1 = regular, < 0.1 a sliver) and the smallest
    / largest dihedral angle (< 5 / > 170 deg poor). Returns the thresholds, the counts below each (all and per part: invalid,
    jacobian_poor, radius_ratio_poor, min_dihedral_poor, max_dihedral_poor, poor), min / mean / max of each measure and the
    `worst` elements of each (0-based element index, part, value, centroid). per_element=true adds the arrays of all elements
    (large: over MCP a long array is shortened to its shape and range). A mesh without tets (hex20) gives elements = 0.
    Computed once per mesh."""
    from feab.mesh.quality import MEASURES, mesh_quality_of, summary
    name = mesh or DEFAULT_MESH
    try:
        self.project.mesh_settings(name)
    except SchemaError as e:
        raise CommandError(f"mesh_quality: {e}") from None
    m = self.cached_mesh(name)
    if m is None:
        raise CommandError(f"mesh_quality: the mesh {name!r} is not generated or out of date (run the command mesh first)")
    q = mesh_quality_of(m)
    out = {"mesh": name, **summary(q, m.tet_part, list(m.part_names), worst)}
    if per_element:
        out["per_element"] = {k: getattr(q, k) for k in MEASURES}
    return out
