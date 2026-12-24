"""What a selection takes on a mesh (faces, curves, points) and the shell parts of a mesh."""
from __future__ import annotations

import dataclasses as dc

import numpy as np

from feab.discrete.model import DiscretizationError
from feab.mesh import Mesh
from feab.mesh.rules import satisfies
from feab.model import Project, Selection

SHELL_SIDES = ("top", "bottom", "both")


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
