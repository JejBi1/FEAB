"""The faces of the geometry the window shows before the first mesh: which preview belongs to the project, which one has to be read,
and the mesh size it suggests after an import. No Qt here."""
from __future__ import annotations

from feab.app.preview import cached_preview_of, presets_of
from feab.app.session import Session
from feab.mesh.preview import Preview, preview_key, shape_of_key
from feab.model import DEFAULT_MESH, Geometry, MeshSettings, Project, SchemaError, dump

FILLS = ("size", "min_size", "curvature_elements")          # the mesh settings a quality of `mesh_presets` fills in


class ModelPreview:
    """`shown`: the preview the view took last. `failed`: the key of a geometry that could not be read (not tried again)."""

    def __init__(self, session: Session) -> None:
        self.session = session
        self.shown: Preview | None = None
        self.failed = ""

    def _key(self, geometry: Geometry) -> str:
        """Key of the preview of a geometry; '' = its file cannot be read."""
        try:
            return preview_key(dump(geometry), self.session.base)
        except (OSError, SchemaError):
            return ""

    def current(self, geometry: Geometry, exact: bool = False) -> Preview | None:
        """The preview of the geometry of the project when it is ready, else None. While it is drawn in another quality the old
        picture of the same shape stays (`exact` = not that one)."""
        if not (geometry.path or geometry.boxes):
            return None
        ready = cached_preview_of(self.session)
        if ready is not None:
            if self.shown is None or self.shown.key != ready.key:
                self.shown = ready
            return ready
        if exact or self.shown is None or shape_of_key(self.shown.key) != shape_of_key(self._key(geometry)):
            return None
        return self.shown

    def missing(self, geometry: Geometry) -> str:
        """Key of the preview when it has to be read; '' = it is ready, it failed before, or its file is not there."""
        key = "" if self.current(geometry, exact=True) is not None else self._key(geometry)
        return "" if key == self.failed else key


def fitting_mesh(project: Project, preview: Preview | None) -> dict | None:
    """The mesh settings by the shape of the model (quality medium) in place of those of an empty project; None when somebody
    set others, or nothing is known of the shape."""
    if preview is None or project.meshes or dump(project.mesh) != dump(MeshSettings()):
        return None
    fits = presets_of(project, DEFAULT_MESH, preview).get("medium")
    return None if fits is None else {k: fits[k] for k in FILLS}
