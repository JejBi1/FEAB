"""Cracks of a tet10 mesh (mesh setting `cracks`): a seam and quarter-point elements at its front.

A crack is the plane strip behind a straight front: from the front (`start` - `end`) over `length` against the direction of
growth. The geometry has faces on the strip (the parts are split there), so the mesh has element faces on it.

Seam: the nodes of the element faces on the strip are doubled; the elements on the side of the normal (tangent x growth) get
the copies. The nodes of the border of the strip that lies inside the body stay single: the front. The faces become outer
faces, twice: both crack faces carry the number of the geometry face.

Quarter points: the mid-side node of every element edge that starts at a front node (and does not lie on the front) moves to
`midside` of the edge length from the front (0.25: the displacements of the element then contain sqrt(r), the strains
1 / sqrt(r); Henshell and Shaw 1975, Barsoum 1976). 0.5 leaves it in the middle. A tetrahedron meets the front with its own
edge or corner, so there are no collapsed faces whose nodes would have to be tied: the front has one node per position.
"""
from __future__ import annotations

import dataclasses as dc

import numpy as np

from feab.mesh import Mesh, MeshError
from feab.mesh.quality import tet10_quality
from feab.mesh.transfer import FACES6, face_keys

EDGES = np.array([[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]])       # mid-side nodes 4..9


def _axes(c: dict) -> tuple[np.ndarray, np.ndarray, float]:
    a, b, d = (np.asarray(c[k], float) for k in ("start", "end", "direction"))
    L = float(np.linalg.norm(b - a))
    if not L > 0:
        raise MeshError("crack: the start and the end of the front are the same point")
    e3 = (b - a) / L
    e1 = d - (d @ e3) * e3
    if not np.linalg.norm(e1) > 1e-6 * max(float(np.linalg.norm(d)), 1e-300):
        raise MeshError("crack: the direction of growth must not be zero or along the front")
    e1 /= np.linalg.norm(e1)
    return a, np.array([e1, np.cross(e3, e1), e3]), L


def open_crack(mesh: Mesh, c: dict) -> Mesh:
    """The mesh with one crack {start, end, direction, length, midside} (a new object; the key stays)."""
    origin, axes, L = _axes(c)
    length, n = float(c["length"]), len(mesh.nodes)
    tol = 1e-4 * min(L, length)
    x = (mesh.nodes - origin) @ axes.T
    on = (np.abs(x[:, 1]) < tol) & (x[:, 0] < tol) & (x[:, 0] > -length - tol) & (x[:, 2] > -tol) & (x[:, 2] < L + tol)
    f6 = mesh.tets[:, FACES6]                                                                # (m, 4, 6)
    hit = on[f6[..., :3]].all(axis=2)
    if not hit.any():
        raise MeshError("crack: no element face lies on the crack plane; the geometry needs faces there (split the body along the crack)")
    up = x[mesh.tets[:, :4], 1].mean(axis=1) > 0
    seam = f6[hit]
    keys, first, count = np.unique(face_keys(seam, n), return_index=True, return_counts=True)
    if (count != 2).any():
        raise MeshError("crack: an element face on the crack plane has an element on one side only (the plane is already a surface)")
    seam = seam[first]
    # the border of the strip inside the body = the front; its nodes stay single
    ends, mid = np.sort(seam[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), seam[:, 3:].ravel()
    _, i, k = np.unique(ends, axis=0, return_index=True, return_counts=True)
    i = i[k == 1]
    outer = mesh.tris[(mesh.tri_parts < 0).any(axis=1)]
    inner = ~np.isin(mid[i], outer[:, 3:])                                                   # a border edge on no outer face
    front = np.unique(np.concatenate([ends[i[inner]].ravel(), mid[i[inner]]]))
    if not len(front):
        raise MeshError("crack: the crack plane cuts the body through, there is no front")
    if np.abs(x[front, 0]).max() > tol:
        raise MeshError("crack: the strip ends inside the body away from its front: give the length of the crack up to the free "
                        "surface where it starts")
    # seam: copies of the nodes for the elements, outer faces and curves on the upper side
    split = np.setdiff1d(np.unique(seam), front)
    new = np.arange(n, dtype=np.int64)
    new[split] = n + np.arange(len(split))
    tets, tris, edges = mesh.tets.copy(), mesh.tris.copy(), mesh.edges.copy()
    tets[up] = new[tets[up]]
    old = np.isin(face_keys(tris, n), keys) if len(tris) else np.zeros(0, bool)
    above = x[tris[:, :3], 1].mean(axis=1) > tol if len(tris) else old
    tris[above] = new[tris[above]]
    if len(edges):
        e_up = x[edges, 1].mean(axis=1) > tol
        edges[e_up] = new[edges[e_up]]
    face = dict(zip(face_keys(mesh.tris[old], n).tolist(), mesh.tri_face[old].tolist())) if old.any() else {}
    own = int(mesh.tri_face.max(initial=0)) + 1                                              # a face that the geometry does not number
    el, lf = np.nonzero(hit)
    a6 = mesh.tets[el[:, None], FACES6[lf]]
    opp = mesh.nodes[mesh.tets[el, :4]].mean(axis=1)
    p = mesh.nodes[a6[:, :3]]
    flip = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), opp - p[:, 0]) > 0      # outward
    num = np.array([face.get(int(q), own) for q in face_keys(a6, n)], mesh.tri_face.dtype)
    a6[flip] = a6[flip][:, [0, 2, 1, 5, 4, 3]]
    a6[up[el]] = new[a6[up[el]]]
    parts = np.stack([mesh.tet_part[el], np.full(len(el), -1)], axis=1).astype(mesh.tri_parts.dtype)
    nodes = np.concatenate([mesh.nodes, mesh.nodes[split]])
    # quarter points at the front (after the split: the mid-side nodes of both crack faces)
    is_front = np.zeros(len(nodes), bool)
    is_front[front] = True
    t = float(c.get("midside", 0.25))
    for k_, (i0, i1) in enumerate(EDGES):
        for i, j in ((i0, i1), (i1, i0)):
            q = tets[is_front[tets[:, i]] & ~is_front[tets[:, j]]]
            nodes[q[:, 4 + k_]] = (1 - t) * nodes[q[:, i]] + t * nodes[q[:, j]]
    q = tet10_quality(nodes, tets[is_front[tets[:, :4]].any(axis=1)], quarter_points=True)
    if q.invalid.any():
        raise MeshError(f"crack: {int(q.invalid.sum())} elements at the front are inverted after their mid-side nodes moved (a "
                        "coarse mesh on curved faces): make the elements at the front smaller")
    info = {"nodes_doubled": int(len(split)), "front_nodes": int(len(front)), "faces": int(len(seam)), "midside": t}
    out = dc.replace(mesh, nodes=nodes, tets=tets, tris=np.concatenate([tris[~old], a6]),
                     tri_face=np.concatenate([mesh.tri_face[~old], num]), tri_parts=np.concatenate([mesh.tri_parts[~old], parts]),
                     edges=edges, info={**mesh.info, "cracks": [*mesh.info.get("cracks", []), info]})
    out.check()
    return out


def open_cracks(mesh: Mesh, cracks: list[dict]) -> Mesh:
    """The mesh with all the cracks of the mesh settings."""
    if cracks:
        mesh.require_tet10("a crack")
    for c in cracks:
        mesh = open_crack(mesh, c)
    return mesh
