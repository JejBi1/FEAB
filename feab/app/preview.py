"""Commands `geometry_preview` (the faces of the geometry without a volume mesh, see `feab.mesh.preview`) and
`replace_geometry` (a new geometry that keeps the set-up: the face numbers of the selections and imprints follow the faces
by position, normal and area)."""
from __future__ import annotations

import numpy as np

from feab.app.session import CommandError, Session, command, command_errors
from feab.mesh import MeshError
from feab.mesh.preview import Preview, changed_in_place, faces_key, make_preview, match_faces, preview_by_key
from feab.mesh.sizing import measures, suggested
from feab.model import DEFAULT_MESH, Geometry, Project, SchemaError, dump, load


def preview_of(self: Session, geometry: Geometry | None = None) -> Preview:
    """The Preview object of the geometry of the session, or of the own geometry of a mesh (arrays; made or read from the
    cache). Not a command."""
    with command_errors("geometry_preview", (SchemaError, MeshError, OSError)):
        g = geometry or self.project.geometry
        g.validate()
        if g.kind == "step" and not (self.base / g.path).is_file():
            raise MeshError(f"STEP file not found: {(self.base / g.path).resolve()}")
        return make_preview(dump(g), self.base, self.workdir, store=self.store)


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
        return cached_preview(dump(self.project.geometry), self.base, self.workdir, self.store)
    except (SchemaError, OSError):
        return None


_PRESETS: dict[tuple[str, frozenset], dict] = {}        # (preview, parts) -> their settings: a second for an assembly, asked again and again
MOST_PRESETS = 8


def names_part(name: str, wanted, pv: Preview) -> bool:
    """Whether a list of part names means this part: by its name, or by the one that several parts got a number for (Bolt_2)."""
    base, _, number = name.rpartition("_")
    return name in wanted or (number.isdigit() and base in wanted and base in pv.part_names)


def presets_of(project: Project, mesh: str, pv: Preview) -> dict[str, dict]:
    """The settings of a named mesh for every quality, from the preview of its geometry (`feab.mesh.sizing.suggested`)."""
    want, skip = project.mesh_settings(mesh).parts, set(project.ignored_parts)
    parts = frozenset(n for n in pv.part_names if (not want or names_part(n, want, pv)) and not names_part(n, skip, pv))
    out = pv.presets if parts == set(pv.part_names) else _PRESETS.get((pv.key, parts)) if pv.key else None
    if out is None:
        out = suggested(measures(pv, parts))
        if pv.key:
            _PRESETS[pv.key, parts] = out
            while len(_PRESETS) > MOST_PRESETS:
                _PRESETS.pop(next(iter(_PRESETS)))
    return {quality: dict(values) for quality, values in out.items()}


@command
def mesh_presets(self: Session, mesh: str = DEFAULT_MESH) -> dict:
    """Mesh settings that fit the model, for the qualities coarse, medium, fine and very_fine: `size`, `min_size` [mm] and
    `curvature_elements` for set_mesh, and the rough number of `elements` (within about a factor 2; a model full of tiny shapes has
    more). The size follows the mean wall of the parts (2 x volume / area) and the size of the model; it grows when the mesh would
    have too many elements. Nothing is changed: pass the values of one quality to set_mesh."""
    with command_errors("mesh_presets"):
        ms = self.project.mesh_settings(mesh)
    out = presets_of(self.project, mesh, preview_of(self, ms.geometry))
    if not out:
        raise CommandError("mesh_presets: the geometry has no volume and no surface to take a size from")
    return out


LOST_FACE = 0            # the face number of a selection that lost all its faces: no face has it (an empty list = all outer faces)


@command
def replace_geometry(self: Session, kind: str = "step", path: str = "", boxes: list | None = None) -> dict:
    """Replace the geometry (a changed STEP file or boxes) and keep the set-up: every face number of the selections and
    of the mesh imprints is mapped to the face of the new geometry at the same place (centroid within 5 % of the model
    size, normal within about 25 deg, area within a factor 2, `feab.mesh.preview.match_faces`). Returns the mapping, the
    faces without a match (their selections lose them: check them) and the changed selections. A selection that loses every
    face gets the face number 0 (it selects nothing, the check and the solver report it). A STEP file changed in place is
    compared with its former content. Curve and point numbers are not remapped."""
    before, owners = dump(self.project.geometry), self.project.face_owners()
    olds: dict[str, Preview | None] = {}                      # key of the face numbers -> the faces they belong to
    for key in list(dict.fromkeys(owners.values())) or [""]:
        try:
            former = changed_in_place(key, before, self.base)
        except OSError:
            former = bool(key)                                # the old file is gone: its preview may still be in the cache
        olds[key] = preview_by_key(key.partition(":")[2], self.workdir, self.store) if former else preview_of(self)
    self.set_geometry(kind=kind, path=path, boxes=boxes, **{k: before[k] for k in ("feature_angle", "display_quality", "min_feature")})
    if before["kind"] == kind == "step":                      # another revision: its edges, points and parts in the same order
        self.project.geometry.numbering = before["numbering"]
    try:
        new = preview_of(self)
    except CommandError:
        self.project.geometry = load(Geometry, before, "geometry")
        raise
    now = faces_key(dump(self.project.geometry), self.base)
    self._store_face_keys({o: now for o in owners})
    lo, hi = (np.array(b) for b in new.bbox())
    size = float(np.linalg.norm(hi - lo)) or 1.0
    maps = {k: match_faces(old.faces, new.faces, size) for k, old in olds.items() if old is not None}
    unknown = [o for o, k in owners.items() if k not in maps]            # their numbers stay as they are
    unknown_note = ("the geometry file was changed in place and its former faces are not known any more: the face numbers "
                    "were kept as they are and can now mean other faces; check the selections "
                    + ", ".join(repr(o) for o in unknown if not o.startswith("mesh:")))
    if not maps:
        return {"mapping": {}, "unmatched_faces": [], "changed_selections": [], "selections_without_faces": [], "faces_old": None,
                "faces_new": len(new.faces), "warning": unknown_note}
    changed, emptied = [], []
    for sel in self.project.selections:
        if sel.faces and sel.name not in unknown:
            mapping = maps[owners[sel.name]][0]
            faces = [mapping[f] for f in sel.faces if f in mapping] or [LOST_FACE]
            if faces != sel.faces:
                changed.append(sel.name)
            if faces == [LOST_FACE]:
                emptied.append(sel.name)
            sel.faces = faces
    for name in self.project.mesh_names():
        ms = self.project.mesh_settings(name)
        if not ms.imprints or f"mesh:{name}" in unknown:
            continue
        mapping = maps[owners[f"mesh:{name}"]][0]
        ms.imprints = [im for im in ms.imprints if im.face in mapping]
        for im in ms.imprints:
            im.face = mapping[im.face]
    main = next(iter(maps))                                   # the table of the answer: of the first selection
    (mapping, lost), old = maps[main], olds[main]
    out = {"mapping": {str(k): v for k, v in sorted(mapping.items())}, "unmatched_faces": lost,
           "changed_selections": changed, "selections_without_faces": emptied, "faces_old": len(old.faces),
           "faces_new": len(new.faces)}
    notes = [unknown_note] if unknown else []
    if len(maps) > 1:
        notes.append("the selections were chosen on different versions of the geometry: each was mapped from its own version, "
                     f"the table is of the selection {next(o for o, k in owners.items() if k == main)!r}")
    if lost:
        notes.append(f"{len(lost)} face(s) of the old geometry have no counterpart: they are removed from the selections"
                     + ("; check the selections " + ", ".join(repr(n) for n in changed) if changed else ""))
    if emptied:
        notes.append("no face is left in the selections " + ", ".join(map(repr, emptied)) + ": choose their faces again")
    if curves := [s.name for s in self.project.selections if s.edges or s.points]:
        notes.append("curve and point numbers are not remapped: check the selections " + ", ".join(map(repr, curves)))
    if notes:
        out["warning"] = "; ".join(notes)
    return out
