"""Mesh-to-mesh transfer of nodal fields: the value at a target point = the tet10 interpolation of the source mesh there.

`locate(nodes, tets, points)` finds for every point the source element that contains it and its local coordinates
(r, s, t), so `Transfer.apply(values)` is sum_j N_j(r, s, t) values[tets[e, j]]. The tet10 shape functions reproduce
every quadratic polynomial of (r, s, t); on an element with straight edges (mid-side nodes at the middle) the map
x(r, s, t) is linear, so a field that is quadratic in x is transferred exactly.

Search: a KD-tree on the element centroids gives the nearest candidates (8, then 32, 128, 512 for the points not yet
found). Local coordinates by Newton on the curved element map x(r, s, t) = sum N_j x_j, started at the linear solution
of the corner tetrahedron. A point is inside when its smallest barycentric coordinate is >= -INSIDE_TOL. A point that
no candidate contains is outside the source mesh: it takes the value at the nearest point of the nearest candidate
element (barycentric coordinates projected onto the simplex) and is counted in the report. Farther than FAR_REL times
the size of that element = TransferError (the meshes are not of the same geometry).

`Locator` is the one point-in-tet10 search of the program (mesh transfer, probes, the parts along a bolt axis, the
elements of the weld toe points): `part_mask` restricts it to the elements of one part, `project=False` only tells
whether a point lies in an element (no nearest-point search), `far=None` accepts any distance outside.
"""
from __future__ import annotations

import dataclasses as dc

import numpy as np

INSIDE_TOL = 1e-9         # smallest barycentric coordinate of a point inside an element (rounding)
ROUND_REL = 1e-9          # a projected point closer than ROUND_REL x the size of the source mesh is not reported
FAR_REL = 0.5             # refused: a point farther than FAR_REL x the size of its nearest element
ROUNDS = (8, 32, 128, 512)
CHUNK = 20000             # points per vectorized Newton batch
NEWTON_ITERS = 25


TET_FACES = np.array([[0, 1, 2], [0, 1, 3], [1, 2, 3], [0, 2, 3]])       # corners of the 4 faces of a tet (= feab.mesh.worker)
TET_OPPOSITE = np.array([3, 2, 0, 1])                                        # corner opposite each face
FACES6 = np.array([[0, 1, 2, 4, 5, 6], [0, 1, 3, 4, 8, 7], [1, 2, 3, 5, 9, 8], [0, 2, 3, 6, 9, 7]])   # tet10 -> tri6 nodes


class TransferError(ValueError):
    pass


def face_keys(tri: np.ndarray, n: int) -> np.ndarray:
    """One int64 per triangle (corner order ignored) for n nodes."""
    s = np.sort(tri[:, :3], axis=1).astype(np.int64)
    return (s[:, 0] * n + s[:, 1]) * n + s[:, 2]


def shape(xi: np.ndarray) -> np.ndarray:
    """(k, 10) tet10 shape functions at local coordinates xi (k, 3); C3D10 node order."""
    r, s, t = xi[:, 0], xi[:, 1], xi[:, 2]
    u = 1 - r - s - t
    return np.stack([u * (2 * u - 1), r * (2 * r - 1), s * (2 * s - 1), t * (2 * t - 1),
                     4 * u * r, 4 * r * s, 4 * s * u, 4 * u * t, 4 * r * t, 4 * s * t], axis=1)


def dshape(xi: np.ndarray) -> np.ndarray:
    """(k, 3, 10) derivatives of the shape functions by r, s, t."""
    r, s, t = xi[:, 0], xi[:, 1], xi[:, 2]
    u = 1 - r - s - t
    a, z = -(4 * u - 1), np.zeros_like(r)
    return np.stack([
        np.stack([a, 4 * r - 1, z, z, 4 * (u - r), 4 * s, -4 * s, -4 * t, 4 * t, z], axis=1),
        np.stack([a, z, 4 * s - 1, z, -4 * r, 4 * r, 4 * (u - s), -4 * t, z, 4 * t], axis=1),
        np.stack([a, z, z, 4 * t - 1, -4 * r, z, -4 * s, 4 * (u - t), 4 * r, 4 * s], axis=1)], axis=1)


def local_coordinates(X: np.ndarray, p: np.ndarray) -> np.ndarray:
    """Local coordinates (k, 3) of points p (k, 3) in the elements with nodes X (k, 10, 3) by Newton; NaN = no solution."""
    A = np.transpose(X[:, 1:4] - X[:, :1], (0, 2, 1))           # columns x1 - x0, x2 - x0, x3 - x0
    det = np.linalg.det(A)
    ok = np.abs(det) > 0
    xi = np.full((len(p), 3), np.nan)
    if not ok.any():
        return xi
    xi[ok] = np.linalg.solve(A[ok], (p - X[:, 0])[ok][..., None])[..., 0]
    scale = np.abs(A).reshape(len(p), -1).max(axis=1) + 1e-300
    act = ok.copy()
    for _ in range(NEWTON_ITERS):
        idx = np.nonzero(act)[0]
        if not len(idx):
            break
        x = np.einsum("kj,kjd->kd", shape(xi[idx]), X[idx])
        r = p[idx] - x
        done = np.linalg.norm(r, axis=1) <= 1e-14 * scale[idx]
        act[idx[done]] = False
        idx, r = idx[~done], r[~done]
        if not len(idx):
            break
        J = np.einsum("kaj,kjd->kad", dshape(xi[idx]), X[idx])  # row a = d x / d xi_a
        Jt = np.transpose(J, (0, 2, 1))
        good = np.abs(np.linalg.det(Jt)) > 1e-300
        d = np.zeros((len(idx), 3))
        if good.any():
            d[good] = np.linalg.solve(Jt[good], r[good][..., None])[..., 0]
        xi[idx] += d
        bad = ~good | ~np.isfinite(xi[idx]).all(axis=1) | (np.abs(xi[idx]).max(axis=1) > 10)
        xi[idx[bad]] = np.nan
        act[idx[bad]] = False
    return xi


def _bary(xi: np.ndarray) -> np.ndarray:
    return np.concatenate([1 - xi.sum(axis=1, keepdims=True), xi], axis=1)


_TET_TRIS = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
_TET_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def closest_on_tet(C: np.ndarray, p: np.ndarray) -> np.ndarray:
    """Barycentric coordinates (k, 4) of the point of the tetrahedra C (k, 4, 3) nearest to the points p (k, 3), for
    points outside them: the nearest of the 4 vertices, the 6 edges (clamped) and the 4 faces (projection inside)."""
    k = len(p)
    best_d = np.full(k, np.inf)
    best_b = np.zeros((k, 4))

    def take(b4):
        nonlocal best_d, best_b
        x = np.einsum("kj,kjd->kd", b4, C)
        d = np.linalg.norm(x - p, axis=1)
        better = d < best_d
        best_d = np.where(better, d, best_d)
        best_b = np.where(better[:, None], b4, best_b)

    for i in range(4):
        b4 = np.zeros((k, 4))
        b4[:, i] = 1.0
        take(b4)
    for i, j in _TET_EDGES:
        e = C[:, j] - C[:, i]
        t = np.clip(np.einsum("kd,kd->k", p - C[:, i], e) / np.maximum(np.einsum("kd,kd->k", e, e), 1e-300), 0.0, 1.0)
        b4 = np.zeros((k, 4))
        b4[:, i], b4[:, j] = 1 - t, t
        take(b4)
    for i, j, m in _TET_TRIS:
        a, u, v = C[:, i], C[:, j] - C[:, i], C[:, m] - C[:, i]
        G = np.stack([np.stack([np.einsum("kd,kd->k", u, u), np.einsum("kd,kd->k", u, v)], 1),
                      np.stack([np.einsum("kd,kd->k", u, v), np.einsum("kd,kd->k", v, v)], 1)], 1)
        rhs = np.stack([np.einsum("kd,kd->k", p - a, u), np.einsum("kd,kd->k", p - a, v)], 1)
        ok = np.abs(np.linalg.det(G)) > 0
        st = np.full((k, 2), -1.0)
        if ok.any():
            st[ok] = np.linalg.solve(G[ok], rhs[ok][..., None])[..., 0]
        inside = (st[:, 0] >= 0) & (st[:, 1] >= 0) & (st.sum(axis=1) <= 1)
        b4 = np.zeros((k, 4))
        b4[:, i], b4[:, j], b4[:, m] = 1 - st.sum(axis=1), st[:, 0], st[:, 1]
        take(np.where(inside[:, None], b4, best_b))
    return best_b


@dc.dataclass
class Transfer:
    """Where every target point lies in the source mesh: element, shape function values, distance outside the mesh."""

    tets: np.ndarray              # (m, 10) source elements
    n_source: int                 # source nodes
    elem: np.ndarray              # (k,) source element of each point (-1: not found inside, with project=False)
    N: np.ndarray                 # (k, 10) shape functions there
    distance: np.ndarray          # (k,) distance from the point to the place it takes the value from (0 inside)
    outside: np.ndarray           # (k,) bool: projected onto the nearest element
    info: dict = dc.field(default_factory=dict)
    xi: np.ndarray | None = None  # (k, 3) local coordinates of the point in `elem` (projected for a point outside)
    inside: np.ndarray | None = None   # (k,) bool: an element contains the point (smallest barycentric >= -INSIDE_TOL)

    def apply(self, values: np.ndarray) -> np.ndarray:
        """Nodal values of the source mesh (n_source, ...) -> values at the target points (k, ...)."""
        v = np.asarray(values)
        if v.shape[0] != self.n_source:
            raise TransferError(f"the field has {v.shape[0]} rows; the source mesh has {self.n_source} nodes")
        flat = v.reshape(self.n_source, -1)
        out = np.einsum("kj,kjc->kc", self.N, flat[self.tets[self.elem]])
        return out.reshape((len(self.elem),) + v.shape[1:])


class Locator:
    """Search structure of the elements of a tet10 mesh (those of `part_mask` only): a KD-tree on the corner centroids."""

    def __init__(self, nodes: np.ndarray, tets: np.ndarray, part_mask: np.ndarray | None = None):
        from scipy.spatial import cKDTree
        self.nodes, self.tets = np.asarray(nodes, float), np.asarray(tets, np.int64)
        self.sub = None if part_mask is None else np.nonzero(part_mask)[0]       # searched elements, numbering of tets
        self.T = self.tets if self.sub is None else self.tets[self.sub]
        if not len(self.T):
            raise TransferError("the source mesh has no element")
        self.tree = cKDTree(self.nodes[self.T[:, :4]].mean(axis=1))
        self.diag = float(np.linalg.norm(self.nodes.max(axis=0) - self.nodes.min(axis=0))) or 1.0

    def _glob(self, e: np.ndarray) -> np.ndarray:
        return e if self.sub is None else self.sub[e]

    def size(self, e: np.ndarray) -> np.ndarray:
        """Longest corner edge of the elements e (numbering of tets)."""
        c = self.nodes[self.tets[e, :4]]
        return np.linalg.norm(c[:, :, None, :] - c[:, None, :, :], axis=-1).max(axis=(1, 2))

    def _inside(self, points: np.ndarray, elem: np.ndarray, xi_of: np.ndarray) -> np.ndarray:
        """Set elem / xi_of (numbering of the searched elements) of the points that lie in an element; returns the rest."""
        m = len(self.T)
        todo = np.arange(len(points))
        for kk in ROUNDS:
            kk = min(kk, m)
            if not len(todo):
                break
            for c0 in range(0, len(todo), max(CHUNK // kk, 1)):
                pts = todo[c0:c0 + max(CHUNK // kk, 1)]
                _, cand = self.tree.query(points[pts], k=kk)
                cand = np.asarray(cand).reshape(len(pts), kk)
                P = np.repeat(points[pts], kk, axis=0)
                E = cand.reshape(-1)
                xi = local_coordinates(self.nodes[self.T[E]], P)
                score = _bary(np.nan_to_num(xi, nan=-1e9)).min(axis=1).reshape(len(pts), kk)
                j = np.argmax(score, axis=1)
                sc = score[np.arange(len(pts)), j]
                inside = sc >= -INSIDE_TOL
                ii = pts[inside]
                elem[ii] = cand[np.arange(len(pts)), j][inside]
                xi_of[ii] = xi.reshape(len(pts), kk, 3)[np.arange(len(pts)), j][inside]
            todo = np.nonzero(elem < 0)[0]
            if kk == m:
                break
        return todo

    def locate(self, points: np.ndarray, far: float | None = FAR_REL, project: bool = True) -> Transfer:
        """Locate target points (k, 3); see the module text. `far`: refuse a point farther than far x the size of its
        nearest element (None = never); `project` False: a point that lies in no element gets elem -1, no projection."""
        points = np.asarray(points, float)
        k, m = len(points), len(self.T)
        elem = np.full(k, -1, np.int64)
        xi_of = np.full((k, 3), np.nan)
        todo = self._inside(points, elem, xi_of)
        inside = elem >= 0
        distance = np.zeros(k)
        outside = np.zeros(k, bool)
        if len(todo) and project:                            # outside: the nearest point of the nearest candidate elements
            kk = min(32, m)
            _, cand = self.tree.query(points[todo], k=kk)
            cand = np.asarray(cand).reshape(len(todo), kk)
            P = np.repeat(points[todo], kk, axis=0)
            E = cand.reshape(-1)
            X = self.nodes[self.T[E]]
            b = closest_on_tet(X[:, :4], P)                  # nearest point of the corner tetrahedron
            xq = np.einsum("kj,kjd->kd", shape(b[:, 1:]), X)     # the same local point on the (curved) element
            dist = np.linalg.norm(xq - P, axis=1).reshape(len(todo), kk)
            j = np.argmin(dist, axis=1)
            elem[todo] = cand[np.arange(len(todo)), j]
            xi_of[todo] = b[:, 1:].reshape(len(todo), kk, 3)[np.arange(len(todo)), j]
            distance[todo] = dist[np.arange(len(todo)), j]
            if far is not None:
                hs = self.size(self._glob(elem[todo]))
                bad = distance[todo] > far * hs
                if bad.any():
                    w = np.argmax(np.where(bad, distance[todo], -np.inf))
                    raise TransferError(f"{int(bad.sum())} target node(s) lie far outside the source mesh (worst "
                                        f"{distance[todo][w]:.4g} mm at {[round(float(x), 4) for x in points[todo[w]]]}, "
                                        f"element size {hs[w]:.4g} mm): the two meshes do not describe the same geometry")
            outside[todo] = distance[todo] > ROUND_REL * self.diag
        gl = np.where(elem >= 0, self._glob(np.maximum(elem, 0)), -1)
        info = {"method": "tet10 shape functions of the source mesh", "target_nodes": int(k),
                "source_nodes": int(len(self.nodes)), "outside_nodes": int(outside.sum()),
                "max_outside_distance_mm": float(distance.max(initial=0.0))}
        if outside.any():
            info["warning"] = (f"{int(outside.sum())} target node(s) lie outside the source mesh (at most "
                               f"{info['max_outside_distance_mm']:.3g} mm): they take the value at the nearest point of the "
                               "nearest source element")
        return Transfer(self.tets, len(self.nodes), gl, shape(xi_of), distance, outside, info, xi_of, inside)


def locate(nodes: np.ndarray, tets: np.ndarray, points: np.ndarray, part_mask: np.ndarray | None = None,
           far: float | None = FAR_REL, project: bool = True) -> Transfer:
    """Locate target points (k, 3) in the source tet10 mesh (nodes, tets; the elements of `part_mask` only); see the
    module text and `Locator.locate`."""
    return Locator(nodes, tets, part_mask).locate(points, far, project)
