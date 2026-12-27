"""Mesh settings from a wanted quality (coarse, medium, fine, very fine): the element size that fits the walls of the model and a
bearable number of elements, a smallest size and elements around holes and fillets that go with it.

The mean wall of a solid is 2 V / A (exact for a thin plate, a third of the edge for a cube); the size is a share of it, never
larger than a share of the whole model, and larger again when the mesh would have too many elements. It is a start, not a proof:
how good the result is says the convergence study or the error estimate."""
from __future__ import annotations

import bisect
import dataclasses as dc
import math

import numpy as np

QUALITIES = ("coarse", "medium", "fine", "very_fine")
# quality -> (element size / mean wall, least elements along the diagonal, elements around a full circle, size / smallest size,
#             most elements)
_RULES = {"coarse": (1.0, 12, 8, 3.0, 30_000), "medium": (0.6, 20, 12, 4.0, 100_000),
          "fine": (0.4, 32, 18, 5.0, 300_000), "very_fine": (0.25, 50, 24, 6.0, 900_000)}
WIDEST = 3.0                    # ... but no element wider than this x the mean wall: a flat one bends badly
TET = 0.1179                    # volume of a regular tetrahedron / edge^3
TRI = 0.433                     # area of a regular triangle / edge^2
GROWTH = 0.5                    # how fast the elements grow from a fine surface into the solid (size per distance)
SHARES = (0.45, 0.85, 0.55)     # elements per surface triangle, of the growing layer, of the inside at full size (fitted to real meshes)


@dc.dataclass
class Measures:
    """What the sizes come from: the volume of the solids [mm^3], the diagonal of the model [mm] and its surface as triangles: the
    area of each (a face between two solids counts twice), how much the shape turns there [1/mm], at its corners and inside, and
    the length of the shortest edge of the geometry through its corners [mm] (there an element is no larger)."""

    volume: float
    diagonal: float
    areas: np.ndarray                                   # (k,)
    corner_turn: np.ndarray                             # (k, 3)
    turn: np.ndarray                                    # (k,)
    corner_edge: np.ndarray                             # (k, 3), inf = none

    @property
    def area(self) -> float:
        return float(self.areas.sum())

    @property
    def wall(self) -> float:
        """Mean wall thickness of the solids [mm]; 0 for surface parts."""
        return 2.0 * self.volume / self.area if self.volume > 0 and self.area > 0 else 0.0


def measures(pv, parts: set[str] | None = None) -> Measures:
    """Of the faces of a `feab.mesh.preview.Preview`; `parts` = only these (None = all)."""
    use = set(pv.part_names) if parts is None else set(parts)
    volumes = dict(zip(pv.part_names, pv.volumes or [0.0] * len(pv.part_names)))
    volume = sum(volumes[n] for n in use if n in volumes)
    counted = {n for n in use if volumes.get(n, 0.0) > 0} if volume > 0 else use
    sides = np.zeros(max([f["id"] for f in pv.faces], default=0) + 1)
    for f in pv.faces:
        sides[f["id"]] = len(counted.intersection(f["parts"]))
    times = sides[pv.tri_face]
    keep = times > 0
    tris, face = pv.tris[keep], pv.tri_face[keep]
    x = pv.nodes[tris]
    n = np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])
    size = np.linalg.norm(n, axis=1)
    turn = _surface_turn(tris, face, x, n / np.maximum(size, 1e-300)[:, None], size)
    curve = pv.edge_curve if len(pv.edge_curve) == len(pv.edges) else np.zeros(len(pv.edges), int)
    node = _curve_turn(pv.nodes, pv.edges, curve)
    np.maximum.at(node, tris.ravel(), np.repeat(turn, 3))
    p = pv.nodes[np.unique(tris)]
    diagonal = float(np.linalg.norm(p.max(axis=0) - p.min(axis=0))) if len(p) else 0.0
    return Measures(volume, diagonal, 0.5 * size * times[keep], node[tris], turn, _shortest_edge(pv.nodes, pv.edges, curve)[tris])


def _shortest_edge(nodes, edges, curve) -> np.ndarray:
    """Per node the length of the shortest geometry curve through it: no element there is larger."""
    out = np.full(len(nodes), np.inf)
    if len(edges):
        _, which = np.unique(curve, return_inverse=True)
        length = np.bincount(which.reshape(-1), np.linalg.norm(nodes[edges[:, 1]] - nodes[edges[:, 0]], axis=1))[which.reshape(-1)]
        np.minimum.at(out, edges.ravel(), np.repeat(length, 2))
    return out


def _surface_turn(tris, face, x, normal, size) -> np.ndarray:
    """Per triangle the largest curvature towards a neighbour of the same face: the angle between them over their distance."""
    k = len(tris)
    out = np.zeros(k)
    if not k:
        return out
    e = np.sort(np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1)
    owner = np.tile(np.arange(k), 3)
    length = np.concatenate([np.linalg.norm(x[:, j] - x[:, i], axis=1) for i, j in ((0, 1), (1, 2), (2, 0))])
    height = size[owner] / np.maximum(length, 1e-300)                       # of the triangle over this edge
    order = np.lexsort((e[:, 1], e[:, 0], face[owner]))
    i, j = order[:-1], order[1:]
    pair = (e[i] == e[j]).all(axis=1) & (face[owner[i]] == face[owner[j]])
    i, j = i[pair], j[pair]
    angle = np.arccos(np.clip((normal[owner[i]] * normal[owner[j]]).sum(axis=1), -1.0, 1.0))
    value = np.where(angle > 1e-3, angle / np.maximum(0.5 * (height[i] + height[j]), 1e-300), 0.0)
    np.maximum.at(out, owner[i], value)
    np.maximum.at(out, owner[j], value)
    return out


def _curve_turn(nodes, edges, curve) -> np.ndarray:
    """Per node the curvature of the geometry curves through it: the angle between two segments over their length."""
    out = np.zeros(len(nodes))
    if not len(edges):
        return out
    d = nodes[edges[:, 1]] - nodes[edges[:, 0]]
    length = np.linalg.norm(d, axis=1)
    at, seg = edges.T.ravel(), np.tile(np.arange(len(edges)), 2)
    away = np.concatenate([d, -d]) / np.maximum(length, 1e-300)[seg][:, None]          # from the node along the segment
    order = np.lexsort((at, curve[seg]))
    i, j = order[:-1], order[1:]
    pair = (at[i] == at[j]) & (curve[seg[i]] == curve[seg[j]])
    i, j = i[pair], j[pair]
    angle = np.pi - np.arccos(np.clip((away[i] * away[j]).sum(axis=1), -1.0, 1.0))
    value = np.where(angle > 1e-3, angle / np.maximum(0.5 * (length[seg[i]] + length[seg[j]]), 1e-300), 0.0)
    np.maximum.at(out, at[i], value)
    ends = np.maximum(out[edges[:, 0]], out[edges[:, 1]])                              # the ends of a curve turn as its next node
    np.maximum.at(out, edges.ravel(), np.repeat(ends, 2))
    return out


def elements(m: Measures, size: float, min_size: float = 0.0, circle: int = 0) -> float:
    """The rough number of elements of a mesh with these settings (`circle` = curvature_elements): on the surface they are as
    small as the curvature asks, between two fine edges of a flat face too, and they grow into the solid."""
    def local(turn):
        if not circle:
            return np.full(np.shape(turn), size)
        return np.clip(2 * np.pi / (circle * np.maximum(turn, 1e-12)), min(min_size, size), size)
    corner = local(m.corner_turn)
    corner = np.minimum(corner, np.sqrt(m.corner_edge * corner))            # around a short edge the elements grow at once
    h = np.minimum(corner.mean(axis=1), local(m.turn))
    if m.volume <= 0:
        return float((m.areas / (TRI * h ** 2)).sum())
    depth = 0.5 * m.wall
    reach = np.minimum((size - h) / GROWTH, depth)                          # where the full size is reached
    end = h + GROWTH * reach
    skin, layer, inside = SHARES
    return float((m.areas * (skin / (TRI * h ** 2) + (layer * (1 / h ** 2 - 1 / end ** 2) / (2 * GROWTH) + inside * (depth - reach) / size ** 3)
                             / TET)).sum())


def _rounded(x: float) -> float:
    """Two digits: a size that somebody would type."""
    return float(f"{x:.2g}")


def suggested(m: Measures) -> dict[str, dict]:
    """quality -> the mesh settings `size`, `min_size` [mm], `curvature_elements` and the rough number of `elements`; {} when the
    model has no measures."""
    if m.diagonal <= 0 or not len(m.areas):
        return {}
    out = {}
    for q in QUALITIES:
        share, along, circle, least, most = _RULES[q]
        size, widest = m.diagonal / along, m.diagonal
        if m.wall > 0:
            size, widest = min(size, share * m.wall), WIDEST * m.wall
        sizes = [size]
        while sizes[-1] * 1.1 <= widest:
            sizes.append(sizes[-1] * 1.1)
        enough = max(most, 1.25 * elements(m, sizes[-1], sizes[-1] / least, circle))      # small shapes keep the number up: a
        size = _rounded(sizes[bisect.bisect_left(sizes, True, key=lambda x: elements(m, x, x / least, circle) <= enough)])   # larger
        least_size = _rounded(size / least)
        n = elements(m, size, least_size, circle)
        out[q] = {"size": size, "min_size": least_size, "curvature_elements": circle, "elements": int(float(f"{math.ceil(n):.2g}"))}
    return out
