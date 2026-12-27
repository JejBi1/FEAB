"""Origin and axes of a coordinate system from the shape of the model: the faces, edges and points picked in the view.

    axes = attached_axes(surface, faces=[3], edges=[12])
    axes["origin"], axes["z"], axes["x"]                  # global coordinates [mm], unit vectors, x normal to z
    axes["from"]                                          # {"origin": "centre of the face", "z": ..., "x": ...}

The shapes are recognized from the nodes, which lie on the geometry, so it works on a mesh, on the preview of a STEP file before
meshing and on boxes alike (`feab.ui.scene.surface_triangles`, `Preview.surface`): a plane, a surface of revolution (cylinder, cone,
torus) with its axis, a sphere, a circular and a straight edge.

The rule of the axes: the first face (else edge) gives z, the next one gives x. A point is the origin; without one the
origin is where a picked axis meets a picked plane, the corner of three planes, or the middle of the shape.
"""
from __future__ import annotations

import dataclasses as dc
import math

import numpy as np

FLAT = 1e-5             # largest distance from the plane / straight line, in lengths of the shape
ROUND = 2e-4            # the same for a cylinder, cone, torus, sphere and circle (a CAD system may write them as splines)
PARALLEL = 1e-3         # sine of the angle of two directions taken as parallel
CLEAN = 1e-6            # a smaller component of a unit vector is noise of the fit
FIT_POINTS = 400        # nodes of a face used in the fit
LONG_EDGE = 0.5         # the x axis follows only edges at least this long, in lengths of the longest edge of the face


class AttachError(ValueError):
    """The picked shapes give no axes; the message says which one and what can be picked."""


@dc.dataclass
class Shape:
    kind: str                       # plane | axis | sphere | circle | line
    at: np.ndarray                  # centre
    dir: np.ndarray | None          # normal or axis (unit vector); None for a sphere
    size: float                     # length of the shape
    weight: float = 1.0             # area (length) for the common centre of two parts of one shape
    nodes: np.ndarray | None = None     # node numbers of a plane


def _unit(v: np.ndarray) -> np.ndarray:
    return v / np.linalg.norm(v)


def _normal_part(v: np.ndarray, z: np.ndarray) -> np.ndarray | None:
    """The unit vector of the part of v normal to z; None when v is parallel to z (or zero)."""
    n = float(np.linalg.norm(v))
    if not n > 0:
        return None
    p = v / n - (v / n @ z) * z
    return _unit(p) if np.linalg.norm(p) > PARALLEL else None


def _forward(d: np.ndarray) -> np.ndarray:
    """An axis has no direction of its own: its largest component points along the global axis."""
    k = int(np.argmax(np.abs(d) > np.abs(d).max() - 1e-6))
    return d if d[k] > 0 else -d


def _frame(a: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Two unit vectors normal to the unit vector a and to each other."""
    u = _unit(np.cross(a, np.eye(3)[int(np.argmin(np.abs(a)))]))
    return u, np.cross(a, u)


def _size(P: np.ndarray) -> float:
    return float(np.linalg.norm(P.max(axis=0) - P.min(axis=0)))


def _circle(q: np.ndarray) -> tuple[np.ndarray, float]:
    """(centre, radius) of the circle through points of a plane (n, 2), least squares."""
    m = q.mean(axis=0)
    d = q - m
    s = np.linalg.lstsq(np.column_stack([2 * d, np.ones(len(d))]), (d * d).sum(axis=1), rcond=None)[0]
    return m + s[:2], math.sqrt(max(s[2] + s[0] ** 2 + s[1] ** 2, 0.0))


def _meeting(n: np.ndarray, q: np.ndarray) -> np.ndarray:
    """The point of a plane where the lines through q along n meet, least squares: seen along the axis of a surface of revolution all its
    normals point to the axis."""
    rows = np.column_stack([-n[:, 1], n[:, 0]])
    return np.linalg.lstsq(rows, (rows * q).sum(axis=1), rcond=None)[0]


def _axis_met_by(normals: np.ndarray, centres: np.ndarray) -> tuple[np.ndarray, np.ndarray] | None:
    """(direction, point) of the line that the normals of a surface of revolution meet: normal . (axis moment) + (centre x normal) .
    direction = 0 for each of them (linear, so it needs no guess)."""
    rows = np.hstack([np.cross(centres, normals), normals])
    a = np.linalg.svd(rows, full_matrices=False)[2][-1]
    n = np.linalg.norm(a[:3])
    return None if n < 1e-6 else (a[:3] / n, np.cross(a[:3], a[3:]) / n ** 2)


def _revolution(P: np.ndarray, normals: np.ndarray, areas: np.ndarray, centres: np.ndarray,
                models: tuple[str, ...]) -> np.ndarray | None:
    """(point, direction) of the axis of a cylinder, cone or torus (`models`, tried in this order) through the points P; None when it
    is none of them. `normals`, `areas`, `centres` = of its triangles, they give the first guess of the axis."""
    from scipy.optimize import least_squares
    c, L = P.mean(axis=0), _size(P)
    Q = (P[np.linspace(0, len(P) - 1, FIT_POINTS).astype(int)] if len(P) > FIT_POINTS else P) - c
    Q = Q / L
    w = areas / areas.sum()
    nm = normals - w @ normals
    starts = [(a, None) for a in (np.linalg.eigh((normals * w[:, None]).T @ normals)[1][:, 0], *np.linalg.eigh((nm * w[:, None]).T @ nm)[1].T)]
    N, M = normals * np.sqrt(w)[:, None], (centres - c) / L
    if (met := _axis_met_by(normals, M)) is not None:
        starts.append(met)
    if "torus" in models:                                           # a small piece tells little about its axis: along the axes, diagonals
        starts += [(_unit(np.array(d) - 1.0), None) for d in np.ndindex(3, 3, 3) if d > (1, 1, 1)]
    shapes = {                                                      # residual from (distance to the axis, height, shape)
        "cylinder": (lambda rho, h, s: rho - s[0], lambda rho, h: [rho.mean()]),
        "cone": (lambda rho, h, s: (rho - s[0] - s[1] * h) / math.hypot(1.0, s[1]), lambda rho, h: np.polyfit(h, rho, 1)[::-1]),
        "torus": (lambda rho, h, s: np.hypot(rho - s[0], h - s[1]) - s[2], lambda rho, h: [*(t := _circle(np.column_stack([rho, h])))[0], t[1]]),
    }
    for residual, guess in (shapes[m] for m in models):
        tries = []
        for a, at in starts:
            u, v = _frame(a)
            c0 = _meeting(N @ np.column_stack([u, v]), M @ np.column_stack([u, v])) if at is None else np.array([at @ u, at @ v])
            if not np.abs(c0).max() < 1e3:                          # (nearly) straight in this direction
                continue

            def turned(p, a=a, u=u, v=v):
                return p[0] * u + p[1] * v, _unit(a + p[2] * u + p[3] * v)

            def distances(p):
                o, d = turned(p)
                h = (Q - o) @ d
                return np.linalg.norm(Q - o - h[:, None] * d, axis=1), h

            p0 = np.array([*c0, 0.0, 0.0])
            s0 = np.asarray(guess(*distances(p0)), float)
            if not np.isfinite(s0).all():
                continue

            def miss(p, residual=residual, distances=distances):
                return residual(*distances(p), p[4:])
            p0 = np.concatenate([p0, s0])
            tries.append((float(np.abs(miss(p0)).mean()), len(tries), miss, turned, p0))
        for *_, miss, turned, p0 in sorted(tries, key=lambda t: t[:2]):      # the best guess first: it is nearly always the axis
            fit = least_squares(miss, p0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=40)
            if np.abs(fit.fun).max() <= ROUND:
                o, d = turned(fit.x)
                h = (P - c) @ d
                return np.array([c + L * (o - (o @ d) * d) + 0.5 * (h.min() + h.max()) * d, _forward(d)])
    return None


def _sphere(P: np.ndarray) -> np.ndarray | None:
    """The centre of a sphere through the points; None when they are not on one."""
    m, L = P.mean(axis=0), _size(P)
    d = (P - m) / L
    s = np.linalg.lstsq(np.column_stack([2 * d, np.ones(len(d))]), (d * d).sum(axis=1), rcond=None)[0]
    r = np.linalg.norm(d - s[:3], axis=1)
    return m + L * s[:3] if len(P) > 4 and np.abs(r - np.median(r)).max() <= ROUND else None


def on_chords(mesh) -> np.ndarray:
    """(n,) the nodes in the middle of a straight element edge: on a round face they need not lie on the geometry (the mesher
    straightens an edge that would invert an element, `feab.mesh.quality.straighten`)."""
    out = np.zeros(len(mesh.nodes), bool)
    for conn, sides in ((mesh.tris, ((0, 1, 3), (1, 2, 4), (2, 0, 5))), (mesh.edges, ((0, 1, 2),))):
        for a, b, m in sides if len(conn) else ():
            A, B, M = (mesh.nodes[conn[:, k]] for k in (a, b, m))
            out[conn[np.linalg.norm(M - 0.5 * (A + B), axis=1) <= 1e-9 * np.linalg.norm(B - A, axis=1), m]] = True
    return out


def _nodes_of(surface: dict, cells: np.ndarray, least: int) -> np.ndarray:
    """The nodes of triangles or segments that lie on the geometry for sure (`on_chords`), all of them when these are few."""
    nodes = np.unique(cells)
    chords = surface.get("chords")
    sure = nodes if chords is None else nodes[~chords[nodes]]
    return sure if len(sure) >= least else nodes


def face_shape(surface: dict, face: int, known: dict | None = None) -> Shape:
    """The shape of a face. `known` = its row in the face table of the preview: the exact centre, and the type in the CAD file (a round
    face may be so small that it is drawn flat)."""
    tris = surface["triangles"][surface["face_id"] == face]
    if not len(tris):
        raise AttachError(f"face {face} is not in the picture")
    P = surface["nodes"][_nodes_of(surface, tris, 6)]
    X = surface["nodes"][tris]
    n = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
    area = np.linalg.norm(n, axis=1)
    keep = area > 1e-12 * area.max()
    X, n, area = X[keep], n[keep] / area[keep][:, None], area[keep]
    L = _size(P)
    centre = (area[:, None] * X.mean(axis=1)).sum(axis=0) / area.sum()
    normal = np.linalg.svd(P - P.mean(axis=0), full_matrices=False)[2][2]
    if np.abs((P - P.mean(axis=0)) @ normal).max() <= FLAT * L:
        if known and known["type"] in ("Cylinder", "Cone", "Sphere", "Torus"):
            raise AttachError(f"face {face} is round but too small for this picture: mesh the model with smaller elements, or pick a larger face")
        outward = (area[:, None] * n).sum(axis=0)
        if known:
            centre = np.asarray(known["centroid"], float)
        return Shape("plane", centre, normal if normal @ outward > 0 else -normal, L, float(area.sum()), np.unique(tris))
    # a low cylinder or cone has nodes only on its two circles, and a sphere goes through any two of them: the sphere comes later
    for models in (() if known and known["type"] == "Sphere" else ("cylinder", "cone"), ("sphere",), ("torus",)):
        if models == ("sphere",):
            if (c := _sphere(P)) is not None:
                return Shape("sphere", c, None, L, float(area.sum()))
        elif models and (axis := _revolution(P, n, area, X.mean(axis=1), models)) is not None:
            return Shape("axis", axis[0], axis[1], L, float(area.sum()))
    raise AttachError(f"face {face} is neither flat nor round: pick a flat face, a hole, a shaft, an edge or a point")


def edge_shape(surface: dict, edge: int, known: str = "") -> Shape:
    """The shape of a geometry edge: a straight line (its middle and direction) or a circle / arc (its centre and axis)."""
    nodes = _nodes_of(surface, surface["curve_segments"][surface["curve_id"] == edge], 2)
    if len(nodes) < 2:
        raise AttachError(f"edge {edge} is not in the picture")
    P = surface["nodes"][nodes]
    L, m = _size(P), P.mean(axis=0)
    V = np.linalg.svd(P - m, full_matrices=False)[2]
    along = (P - m) @ V[0]
    if len(P) == 2 or np.linalg.norm(P - m - along[:, None] * V[0], axis=1).max() <= FLAT * L:
        if known in ("Circle", "Ellipse"):
            raise AttachError(f"edge {edge} is an arc but too small for this picture: mesh the model with smaller elements, or pick a larger edge")
        return Shape("line", m + 0.5 * (along.min() + along.max()) * V[0], _forward(V[0]), L, float(np.ptp(along)))
    q = (P - m) @ V[:2].T
    c, r = _circle(q)
    if (len(P) == 3 or np.abs((P - m) @ V[2]).max() <= FLAT * L) and known not in ("Ellipse", "BSpline", "Bezier") \
            and np.abs(np.linalg.norm(q - c, axis=1) - r).max() <= ROUND * min(L, r):
        return Shape("circle", m + c @ V[:2], _forward(np.cross(V[0], V[1])), L, L)
    raise AttachError(f"edge {edge} is neither straight nor circular: pick a straight edge, the edge of a hole, a face or a point")


def _joined(shapes: list[Shape]) -> list[Shape]:
    """The shapes in their order, the parts of one shape together (the two halves of a hole, two faces in one plane)."""
    out: list[Shape] = []
    for s in shapes:
        for i, o in enumerate(out):
            if o.kind != s.kind or o.dir is None or np.linalg.norm(np.cross(o.dir, s.dir)) > PARALLEL:
                continue
            gap = s.at - o.at
            along = gap @ o.dir
            apart = {"plane": abs(along), "circle": np.linalg.norm(gap)}.get(o.kind, np.linalg.norm(gap - along * o.dir))
            if apart <= 1e-4 * max(o.size, s.size) and (o.kind != "plane" or o.dir @ s.dir > 0):
                w = o.weight + s.weight
                nodes = None if o.nodes is None or s.nodes is None else np.union1d(o.nodes, s.nodes)
                out[i] = Shape(o.kind, (o.weight * o.at + s.weight * s.at) / w, o.dir, max(o.size, s.size), w, nodes)
                break
        else:
            out.append(s)
    return out


def _edge_direction(surface: dict, plane: Shape) -> np.ndarray | None:
    """The direction of a long straight edge of a flat face, the one nearest to the global x axis (then y); None = no straight edge."""
    seg, cid = surface["curve_segments"], surface["curve_id"]
    if not len(seg):
        return None
    inside = np.isin(seg, plane.nodes).all(axis=1)
    lines = []
    for c in np.setdiff1d(cid[inside], cid[~inside]):
        try:
            s = edge_shape(surface, int(c))
        except AttachError:
            continue
        if s.kind == "line":
            lines.append(s)
    longest = max((s.size for s in lines), default=0.0)
    best = [_forward(s.dir) for s in lines if s.size >= LONG_EDGE * longest]
    return max(best, key=lambda d: (round(abs(d[0]), 6), round(abs(d[1]), 6)), default=None)


def _clean(v: np.ndarray) -> list[float]:
    v = _unit(np.where(np.abs(v) < CLEAN, 0.0, v))
    return [float(round(c, 12)) + 0.0 for c in v]


def attached_axes(surface: dict, faces=(), edges=(), points=(), *, face_table=(), edge_types: dict | None = None,
                  z=(0.0, 0.0, 1.0), x=(1.0, 0.0, 0.0)) -> dict:
    """Origin and axes from the picked `faces`, `edges`, `points` (geometry numbers in the order of picking) of a `surface` (arrays
    nodes, triangles, face_id, curve_segments, curve_id, vertex_node, vertex_id; `chords` of a mesh = `on_chords`). What the shapes do
    not give stays as it is now (`z`, `x`). `face_table`, `edge_types` = `Preview.faces`, `Preview.curve_types` when there is one."""
    table = {int(t["id"]): t for t in face_table}
    f = _joined([face_shape(surface, int(i), table.get(int(i))) for i in faces])
    e = _joined([edge_shape(surface, int(i), (edge_types or {}).get(int(i), "")) for i in edges])
    where = {int(i): surface["nodes"][n] for i, n in zip(surface["vertex_id"], surface["vertex_node"])}
    if gone := [int(i) for i in points if int(i) not in where]:
        raise AttachError(f"point {gone[0]} is not in the picture")
    pts = [where[int(i)] for i in points]
    if not (f or e or pts):
        raise AttachError("nothing is picked in the model")
    planes, axes = [s for s in f if s.kind == "plane"], [s for s in (*f, *e) if s.kind in ("axis", "circle")]
    source = {}

    # -- origin
    crossing = next((a.at + (p.at - a.at) @ p.dir / (a.dir @ p.dir) * a.dir for a in axes for p in planes
                     if abs(a.dir @ p.dir) > PARALLEL), None)
    corner = None
    if len(planes) >= 3 and abs(np.linalg.det(N := np.array([p.dir for p in planes[:3]]))) > PARALLEL:
        corner = np.linalg.solve(N, np.array([p.at @ p.dir for p in planes[:3]]))
    middle = next((s for k in ("circle", "axis", "sphere", "plane", "line") for s in (*f, *e) if s.kind == k), None)
    if pts:
        o, source["origin"] = pts[0], "the picked point"
    elif crossing is not None:
        o, source["origin"] = crossing, "where the axis meets the flat face"
    elif corner is not None:
        o, source["origin"] = corner, "the corner of the three faces"
    else:
        o, source["origin"] = middle.at, {"circle": "centre of the circle", "axis": "middle of the axis", "sphere": "centre of the sphere",
                                          "plane": "centre of the face", "line": "middle of the edge"}[middle.kind]

    # -- z: the first shape with a direction, else the plane of three points
    now_z, now_x = np.asarray(z, float), np.asarray(x, float)
    first = next((s for s in (*f, *e) if s.dir is not None), None)
    if first is not None:
        ez, source["z"] = first.dir, {"plane": "normal to the face", "axis": "axis of the round face", "circle": "axis of the circle",
                                      "line": "along the edge"}[first.kind]
    elif len(pts) >= 3 and _normal_part(pts[2] - pts[0], _unit(pts[1] - pts[0])) is not None:
        ez, source["z"] = _unit(np.cross(pts[1] - pts[0], pts[2] - pts[0])), "normal to the plane of the three points"
    else:
        ez, source["z"] = (_unit(now_z) if np.linalg.norm(now_z) > 0 else np.array([0.0, 0.0, 1.0])), "unchanged"

    # -- x: the next direction that is not parallel to z, else a direction to the next point or centre
    ways = [(s.dir, {"plane": "normal to the other face", "axis": "axis of the other round face", "circle": "axis of the other circle",
                     "line": "along the edge"}[s.kind]) for s in (*f, *e) if s is not first and s.dir is not None]
    ways += [(p - o, "towards the other point") for p in pts[1:]]
    ways += [(s.at - o, "towards the other centre") for s in (*f, *e) if s is not first and s.kind in ("axis", "circle", "sphere")
             and np.linalg.norm((s.at - o) - (s.at - o) @ ez * ez) > 1e-6 * max(s.size, 1e-300)]
    if first is not None and first.kind == "plane" and (d := _edge_direction(surface, first)) is not None:
        ways.append((d, "along an edge of the face"))
    if first is None and source["z"] == "unchanged":
        ways.append((now_x, "unchanged"))
    ways += [(np.eye(3)[k], f"nearest to the global {'xyz'[k]} axis") for k in ((0, 1, 2) if abs(ez[0]) < 0.9 else (1, 2, 0))]
    ex, source["x"] = next((p, text) for v, text in ways if (p := _normal_part(np.asarray(v, float), ez)) is not None)
    size = max(_size(surface["nodes"]), 1e-300)
    o = np.round(o, max(0, 8 - math.ceil(math.log10(size)))) + 0.0
    return {"origin": [float(c) for c in o], "z": _clean(ez), "x": _clean(ex), "from": source}
