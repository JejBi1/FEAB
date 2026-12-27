"""The elements of a mesh one by one: which ones hold a node, their faces for a picture, what one element is like (no Qt here).

The numbers are the ones of the result tables: the 0-based index of a node in `mesh.nodes` and of an element in the volume
elements, or in the triangles of a mesh without them (shells, 2D)."""
from __future__ import annotations

import numpy as np

from feab.mesh.transfer import FACES6

# corners of a face (outward) and the mid-side nodes between them (CalculiX order), padded with -1: quad8 / tri6 of `scene.sub_triangles`
FACES_HEX20 = np.array([[0, 3, 2, 1, 11, 10, 9, 8], [4, 5, 6, 7, 12, 13, 14, 15], [0, 1, 5, 4, 8, 17, 12, 16],
                        [1, 2, 6, 5, 9, 18, 13, 17], [2, 3, 7, 6, 10, 19, 14, 18], [3, 0, 4, 7, 11, 16, 15, 19]])
FACES_WEDGE15 = np.array([[0, 2, 1, 8, 7, 6, -1, -1], [3, 4, 5, 9, 10, 11, -1, -1], [0, 1, 4, 3, 6, 13, 9, 12],
                          [1, 2, 5, 4, 7, 14, 10, 13], [2, 0, 3, 5, 8, 12, 11, 14]])


def elements_of(mesh) -> tuple[np.ndarray, np.ndarray]:
    """(elements, their part): the solids (hex cells or tets), else the shell triangles; empty without either."""
    if getattr(mesh, "is_hex", False):
        return mesh.cells, mesh.cell_part
    if len(mesh.tets):
        return mesh.tets, mesh.tet_part
    if len(mesh.tris):
        return mesh.tris, mesh.tri_parts[:, 0]
    return np.zeros((0, 1), np.int64), np.zeros(0, np.int64)


def element_type(mesh, element: int) -> str:
    """'tet10', 'hex20', 'wedge15' or 'tri6' (a shell or 2D element)."""
    E, _ = elements_of(mesh)
    return {10: "tet10", 6: "tri6"}.get(E.shape[1]) or ("wedge15" if E[element, 15] < 0 else "hex20")


def elements_at(mesh, node: int) -> np.ndarray:
    """The numbers of the elements that hold the node, a mid-side node included."""
    E, _ = elements_of(mesh)
    return np.flatnonzero((E == int(node)).any(axis=1)) if node >= 0 else np.zeros(0, np.int64)


def element_with(mesh, nodes, part: int = -1) -> int:
    """The element that holds all these nodes (a face of the surface); of two, on both sides of an interface, the one of `part`.
    -1 when there is none."""
    E, P = elements_of(mesh)
    hit = np.ones(len(E), bool)
    for n in {int(n) for n in nodes}:
        hit &= (E == n).any(axis=1)
    found = np.flatnonzero(hit)
    if not len(found):
        return -1
    own = found[P[found] == part]
    return int(own[0] if len(own) else found[0])


def element_faces(mesh, elements) -> np.ndarray:
    """The faces of these elements: tri6 (k, 6), for a hex mesh quad8 / tri6 padded with -1 (k, 8). Each element brings all of
    its own, so neighbours share some."""
    E, _ = elements_of(mesh)
    e = E[np.asarray(elements, np.int64).reshape(-1)]
    if e.shape[1] == 6:
        return e
    if e.shape[1] != 20:
        return e[:, FACES6].reshape(-1, 6) if e.shape[1] == 10 else np.zeros((0, 6), np.int64)
    wedge = e[:, 15] < 0
    flat = np.where(FACES_WEDGE15 < 0, -1, e[wedge][:, FACES_WEDGE15])
    return np.concatenate([e[~wedge][:, FACES_HEX20].reshape(-1, 8), flat.reshape(-1, 8)])


def corners(mesh, element: int) -> np.ndarray:
    """The corner nodes of an element."""
    E, _ = elements_of(mesh)
    return E[element, :{"tet10": 4, "hex20": 8, "wedge15": 6, "tri6": 3}[element_type(mesh, element)]]


def describe(mesh, element: int) -> dict:
    """What one element is like: {'element', 'type', 'part', 'nodes', 'centroid', 'size' (the mean length of its edges between
    corners, mm)} and for a tet10 the measures of `feab.mesh.quality` ('jacobian_ratio', 'radius_ratio')."""
    E, P = elements_of(mesh)
    e = int(element)
    c = corners(mesh, e)
    faces = element_faces(mesh, [e])
    n = np.where(faces[:, -1] >= 0, 4, 3) if faces.shape[1] == 8 else np.full(len(faces), 3)
    edges = {tuple(sorted((int(f[i]), int(f[(i + 1) % k])))) for f, k in zip(faces, n) for i in range(k)}
    a, b = np.array(sorted(edges)).T
    part = int(P[e])
    out = {"element": e, "type": element_type(mesh, e), "part": mesh.part_names[part] if 0 <= part < len(mesh.part_names) else "",
           "nodes": [int(i) for i in E[e] if i >= 0], "centroid": [float(x) for x in mesh.nodes[c].mean(axis=0)],
           "size": float(np.linalg.norm(mesh.nodes[a] - mesh.nodes[b], axis=1).mean())}
    if out["type"] == "tet10":
        from feab.mesh.quality import tet10_quality
        q = tet10_quality(mesh.nodes, E[e:e + 1], bool(mesh.info.get("cracks")))
        out.update(jacobian_ratio=float(q.jacobian_ratio[0]), radius_ratio=float(q.radius_ratio[0]))
    return out


def worst_shaped(mesh) -> np.ndarray:
    """The numbers of all tet10 elements, the worst shape first: by the smaller of the Jacobian ratio and the radius ratio (both 1
    for a perfect element, below 0.1 poor). Empty for a mesh without tets."""
    from feab.mesh.quality import mesh_quality_of
    q = mesh_quality_of(mesh)
    return np.argsort(np.minimum(q.jacobian_ratio, q.radius_ratio), kind="stable")


def node_normal(mesh, node: int) -> np.ndarray | None:
    """The direction out of the body at a node of its outer surface; None for a node inside."""
    faces, _, parts = mesh.surface
    if not len(faces):
        return None
    outer = parts[:, 1] == -1
    f = faces[outer & (faces == int(node)).any(axis=1)]
    if not len(f):
        return None
    x = mesh.nodes[f[:, :3]]
    n = np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]).sum(axis=0)
    length = float(np.linalg.norm(n))
    return n / length if length > 0 else None
