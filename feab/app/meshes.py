"""Commands of the named meshes: their settings, which analysis uses which, the state of each. Registered from this module
(`@command` free functions: the first parameter is the session, named `self` like a method). The cache of the generated meshes and
`Session._put_mesh` stay in `feab.app.session`."""
from __future__ import annotations

from feab.app.session import CommandError, Session, command
from feab.model import DEFAULT_MESH, MeshSettings, Project, SchemaError, dump, load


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
