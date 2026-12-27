"""Triangles of a flat face with many holes (a perforated plate). The triangulation of the CAD kernel takes a time that grows with
the square of its edge points: seconds for a face with a thousand holes. This one takes a fraction of a second."""
from __future__ import annotations

import numpy as np

ROUNDS = 12              # how often a segment may be halved
GROWTH = 3               # times more points than given, at most: sides close together need too many


def _inside(at: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """(m,) bool: the points `at` that lie inside the segments a-b, which bound an area with holes: a ray to the right crosses an
    odd number of them."""
    order = np.argsort(at[:, 1])
    x, y = at[order].T
    low, high = np.minimum(a[:, 1], b[:, 1]), np.maximum(a[:, 1], b[:, 1])
    first = np.searchsorted(y, low)                           # the rays at the height of a segment: low <= y < high
    count = np.searchsorted(y, high) - first
    s = np.repeat(np.arange(len(a)), count)
    ray = np.arange(len(s)) - np.repeat(np.cumsum(count) - count, count) + np.repeat(first, count)
    hit = a[s, 0] + (y[ray] - a[s, 1]) * (b[s, 0] - a[s, 0]) / (b[s, 1] - a[s, 1]) > x[ray]
    out = np.zeros(len(at), bool)
    out[order] = np.bincount(ray[hit], minlength=len(at)) % 2 == 1
    return out


def fill_plane(xy: np.ndarray, segments: np.ndarray) -> tuple[np.ndarray, np.ndarray] | None:
    """(points, triangles counter-clockwise) of the area that the `segments` (rows of two points of `xy`) bound, holes left out:
    the Delaunay triangles of the points inside. A segment that is no side of a triangle gets a point in its middle, so new points
    can stand after the given ones. None when no such triangles come out."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import Delaunay, QhullError
    seg = np.unique(np.sort(np.asarray(segments, np.int64), axis=1), axis=0)
    seg = seg[seg[:, 0] != seg[:, 1]]
    if len(seg) < 3:
        return None
    given = len(xy)
    for _ in range(ROUNDS):
        try:
            made = Delaunay(xy)
        except QhullError:                                    # all the points on one line
            return None
        tri, n = made.simplices.astype(np.int64), len(xy)
        sides = np.sort(tri[:, [[1, 2], [2, 0], [0, 1]]], axis=2)          # the side opposite to a corner, as `neighbors`
        sides, wanted = sides[..., 0] * n + sides[..., 1], seg[:, 0] * n + seg[:, 1]
        cut = ~np.isin(wanted, sides)
        if not cut.any():
            break
        new = np.arange(n, n + int(cut.sum()), dtype=np.int64)
        if n + len(new) > GROWTH * given:
            return None
        xy = np.concatenate([xy, xy[seg[cut]].mean(axis=1)])
        seg = np.concatenate([seg[~cut], np.column_stack([seg[cut, 0], new]), np.column_stack([seg[cut, 1], new])])
    else:
        return None
    # the triangles that no segment divides are inside or outside together: the largest of each group tells which
    i, side = np.nonzero((made.neighbors >= 0) & ~np.isin(sides, wanted))
    links = coo_matrix((np.ones(len(i), np.int8), (i, made.neighbors[i, side])), shape=(len(tri), len(tri)))
    count, group = connected_components(links, directed=False)
    p = xy[tri]
    twice = (p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 1, 1] - p[:, 0, 1]) * (p[:, 2, 0] - p[:, 0, 0])
    order = np.lexsort((np.abs(twice), group))
    largest = order[np.searchsorted(group[order], np.arange(count), side="right") - 1]
    keep = _inside(p[largest].mean(axis=1), xy[seg[:, 0]], xy[seg[:, 1]])[group] & (twice != 0)
    tri[twice < 0] = tri[twice < 0][:, [0, 2, 1]]
    return xy, tri[keep]
