"""Commands `geometry_preview` (the faces of the geometry without a volume mesh, see `feab.mesh.preview`) and
`replace_geometry` (a new geometry that keeps the set-up: the face numbers of the selections and imprints follow the faces
by position, normal and area)."""
from __future__ import annotations

import numpy as np

from feab.app.session import CommandError, Session, command
from feab.mesh import MeshError
from feab.mesh.preview import Preview, make_preview, match_faces
from feab.model import Geometry, SchemaError, dump, load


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


@command
def replace_geometry(self: Session, kind: str = "step", path: str = "", boxes: list | None = None) -> dict:
    """Replace the geometry (a changed STEP file or boxes) and keep the set-up: every face number of the selections and
    of the mesh imprints is mapped to the face of the new geometry at the same place (centroid within 5 % of the model
    size, normal within about 25 deg, area within a factor 2, `feab.mesh.preview.match_faces`). Returns the mapping, the
    faces without a match (their selections lose them: check them) and the changed selections. Curve and point numbers
    are not remapped."""
    old = preview_of(self)
    before = dump(self.project.geometry)
    self.set_geometry(kind=kind, path=path, boxes=boxes)
    try:
        new = preview_of(self)
    except CommandError:
        self.project.geometry = load(Geometry, before, "geometry")
        raise
    lo, hi = (np.array(b) for b in new.bbox())
    mapping, lost = match_faces(old.faces, new.faces, float(np.linalg.norm(hi - lo)) or 1.0)
    changed, emptied = [], []
    for sel in self.project.selections:
        if sel.faces:
            faces = [mapping[f] for f in sel.faces if f in mapping]
            if faces != sel.faces:
                changed.append(sel.name)
                if not faces:
                    emptied.append(sel.name)
            sel.faces = faces
    for ms in [self.project.mesh, *self.project.meshes.values()]:
        ms.imprints = [im for im in ms.imprints if im.face in mapping]
        for im in ms.imprints:
            im.face = mapping[im.face]
    out = {"mapping": {str(k): v for k, v in sorted(mapping.items())}, "unmatched_faces": lost,
           "changed_selections": changed, "selections_without_faces": emptied, "faces_old": len(old.faces),
           "faces_new": len(new.faces)}
    if lost:
        out["warning"] = (f"{len(lost)} face(s) of the old geometry have no counterpart: they are removed from the selections; "
                          "check the selections " + ", ".join(repr(n) for n in changed))
    return out
