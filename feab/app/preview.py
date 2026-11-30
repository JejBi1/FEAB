"""Command `geometry_preview`: the faces of the geometry without a volume mesh (see `feab.mesh.preview`)."""
from __future__ import annotations

from feab.app.session import CommandError, Session, command
from feab.mesh import MeshError
from feab.mesh.preview import Preview, make_preview
from feab.model import SchemaError, dump


def preview_of(self: Session) -> Preview:
    """The Preview object of the geometry of the session (arrays; made or read from the cache). Not a command."""
    try:
        g = self.project.geometry
        g.validate()
        if g.kind == "step" and not (self.base / g.path).is_file():
            raise MeshError(f"STEP file not found: {(self.base / g.path).resolve()}")
        return make_preview(dump(self.project.geometry), self.base, self.workdir, cancel=None)
    except (SchemaError, MeshError, OSError) as e:
        raise CommandError(f"geometry_preview: {e}") from None


@command
def geometry_preview(self: Session) -> dict:
    """Tessellate the surface of the geometry (a STEP file or boxes) in a child process WITHOUT meshing the volume, and return
    the table of its faces: id (the number of the later mesh and of the selections), area [mm^2], centroid, outward normal,
    surface type (Plane, Cylinder, ...), parts, outer (false for the interface between two parts), plus the bounding box and the
    parts. Cached by the hash of the STEP file, so a second call is instant. The viewer draws the triangles and picks faces."""
    return preview_of(self).summary()


def cached_preview_of(self: Session) -> Preview | None:
    """The preview of the geometry when it is in the cache, else None (no child process: a window asks this every redraw)."""
    from feab.mesh.preview import cached_preview
    try:
        return cached_preview(dump(self.project.geometry), self.base, self.workdir)
    except (SchemaError, OSError):
        return None
