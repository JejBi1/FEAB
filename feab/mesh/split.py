"""Node duplication: open a part of a contact of two conforming parts without a new mesh.

`duplicate(mesh, pieces)` gives the elements of a part new copies of some of its nodes (appended after the nodes of the
mesh), so the part no longer shares these nodes with its neighbours. The node coordinates do not change. The mesh of
Gmsh (and its cache) stays as it is: the split is made at the discretization, and the same `(alias, part, share)` arrays
make the same split mesh again (`apply`), for example for the post-processing of results that have the extra nodes.

- `alias[i]` = the original node of the new node `n + i` (n = nodes of the unsplit mesh), `part[i]` = the part whose
  elements use it; `share` (rows (i, q)) = further parts q whose elements use the same copy i (a part bonded to the
  copied side, `feab_plugins/contact.py`);
- the tetrahedra of these parts and their outer faces (`tri_parts[:, 1] < 0`) get the new numbers. A face between two
  parts gets them when both parts use the same nodes on it (a bonded face that follows the copy); the other interface
  faces keep the original nodes (they are not selected: `resolve_selection` takes outer faces only);
- `part_map` = the node that the elements of one part use for every node of the unsplit mesh;
- `node_alias(n, alias)` = the original node of every node of the split mesh (identity for the old nodes), for the
  display and the probes of results on the split mesh.
"""
from __future__ import annotations

import dataclasses as dc
import hashlib

import numpy as np

from feab.mesh import Mesh, MeshError

NO_SHARE = np.zeros((0, 2), np.int64)


def duplicate(mesh: Mesh, pieces: list) -> tuple[Mesh, np.ndarray, np.ndarray, np.ndarray]:
    """(split mesh, alias, part, share) for pieces [(part index, or a tuple of part indices that share the copies,
    nodes to copy for the elements of these parts)]."""
    alias, part, share, k = [], [], [], 0
    in_part: dict[int, np.ndarray] = {}                 # part -> (n,) bool: a node of its elements (once per part)
    for ips, nodes in pieces:
        ips = tuple(int(i) for i in np.atleast_1d(ips))
        nodes = np.unique(np.asarray(nodes, np.int64))
        if not len(nodes):
            continue
        for ip in ips:
            if ip not in in_part:
                in_part[ip] = np.zeros(len(mesh.nodes), bool)
                in_part[ip][mesh.tets[mesh.tet_part == ip]] = True
            if nodes.min() < 0 or nodes.max() >= len(mesh.nodes) or not in_part[ip][nodes].all():
                raise MeshError(f"split: a node to copy is not a node of part {mesh.part_names[ip]!r}")
        alias.append(nodes)
        part.append(np.full(len(nodes), ips[0], np.int32))
        share += [np.stack([k + np.arange(len(nodes)), np.full(len(nodes), q)], axis=1) for q in ips[1:]]
        k += len(nodes)
    if not alias:
        return mesh, np.zeros(0, np.int64), np.zeros(0, np.int32), NO_SHARE
    a, p = np.concatenate(alias), np.concatenate(part)
    s = np.concatenate(share).astype(np.int64) if share else NO_SHARE
    key = np.concatenate([np.stack([p.astype(np.int64), a], axis=1), np.stack([s[:, 1], a[s[:, 0]]], axis=1)])
    if len(np.unique(key, axis=0)) != len(key):
        raise MeshError("split: a node is copied twice for the same part")
    return apply(mesh, a, p, s), a, p, s


def part_map(n: int, alias: np.ndarray, part: np.ndarray, share: np.ndarray | None, ip: int) -> np.ndarray:
    """Node of the split mesh that the elements of part ip use, for every node of the unsplit mesh (n nodes)."""
    sel = np.nonzero(np.asarray(part) == ip)[0]
    if share is not None and len(share):
        share = np.asarray(share, np.int64).reshape(-1, 2)
        sel = np.concatenate([sel, share[share[:, 1] == ip, 0]])
    m = np.arange(n, dtype=np.int64)
    m[np.asarray(alias, np.int64)[sel]] = n + sel
    return m


def apply(mesh: Mesh, alias: np.ndarray, part: np.ndarray, share: np.ndarray | None = None) -> Mesh:
    """The split mesh of `duplicate` again from its arrays (deterministic)."""
    alias, part = np.asarray(alias, np.int64), np.asarray(part, np.int32)
    share = NO_SHARE if share is None else np.asarray(share, np.int64).reshape(-1, 2)
    if not len(alias):
        return mesh
    n = len(mesh.nodes)
    if alias.min() < 0 or alias.max() >= n:
        raise MeshError("split: a copied node is not in the mesh")
    tets, tris, tp = mesh.tets.copy(), mesh.tris.copy(), mesh.tri_parts
    used = np.unique(np.concatenate([part, share[:, 1]]))
    maps = {int(ip): part_map(n, alias, part, share, ip) for ip in used}
    for ip, m in maps.items():
        et = mesh.tet_part == ip
        tets[et] = m[tets[et]]
    ident = np.arange(n, dtype=np.int64)
    touch = np.isin(tp, used).any(axis=1)
    for p, q in np.unique(tp[touch], axis=0):            # outer faces, and the faces whose two parts use the same nodes
        s = np.nonzero(touch & (tp[:, 0] == p) & (tp[:, 1] == q))[0]
        a = maps.get(int(p), ident)[tris[s]]
        same = np.ones(len(s), bool) if q < 0 else (a == maps.get(int(q), ident)[tris[s]]).all(axis=1)
        tris[s[same]] = a[same]
    raw = np.ascontiguousarray(alias).tobytes() + np.ascontiguousarray(part).tobytes()
    h = hashlib.sha256(raw + (np.ascontiguousarray(share).tobytes() if len(share) else b"")).hexdigest()[:12]
    out = dc.replace(mesh, nodes=np.concatenate([mesh.nodes, mesh.nodes[alias]]), tets=tets, tris=tris,
                     key=f"{mesh.key}+split{h}")
    out.check()
    return out


def node_alias(n: int, alias: np.ndarray) -> np.ndarray:
    """Original node of every node of the split mesh (n = nodes of the unsplit mesh)."""
    return np.concatenate([np.arange(n, dtype=np.int64), np.asarray(alias, np.int64)])


def model_mesh(mesh: Mesh, dm) -> Mesh:
    """The mesh that belongs to a discrete model: the split mesh when `build` copied nodes (arrays split_alias /
    split_part / split_share), else the mesh itself. A mesh that is already split (same node count) is returned as it is."""
    alias = dm.arrays.get("split_alias") if hasattr(dm, "arrays") else None
    if alias is None or not len(alias) or len(mesh.nodes) == len(dm.nodes):
        return mesh
    out = apply(mesh, alias, dm.arrays["split_part"], dm.arrays.get("split_share"))
    if len(out.nodes) != len(dm.nodes):
        raise MeshError("split: the discrete model belongs to another mesh")
    return out
