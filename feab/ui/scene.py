"""Pure NumPy preparation of surface meshes, frame lines, and nodal result fields for the 3D viewer."""
from __future__ import annotations

import numpy as np

from feab import modules
from feab.app.results_api import extrema
from feab.model import selection_names

# Each quadratic tri6 (corners 0, 1, 2; mid-sides 01=3, 12=4, 20=5) splits into 4 linear triangles and 1 perimeter loop.
_SUB_TRIS = np.array([[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]], dtype=np.int64)
_EDGE_LOOP = np.array([0, 3, 1, 4, 2, 5, 0], dtype=np.int64)
# The faces of a hex mesh (k, 8): a quad8 (corners 0-3, mid-sides 01=4, 12=5, 23=6, 30=7) splits into 6 triangles, a
# tri6 row (padded with -1) into its 4 and 2 empty ones (all at node 0), so every face gives 6 and a loop of 9 points.
_QUAD_TRIS = np.array([[0, 4, 7], [4, 1, 5], [5, 2, 6], [6, 3, 7], [4, 5, 7], [5, 6, 7]], dtype=np.int64)
_QUAD_LOOP = np.array([0, 4, 1, 5, 2, 6, 3, 7, 0], dtype=np.int64)
_PAD_TRIS = np.vstack([_SUB_TRIS, np.zeros((2, 3), np.int64)])
_PAD_LOOP = np.array([0, 3, 1, 4, 2, 5, 0, 0, 0], dtype=np.int64)


def sub_triangles(faces: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    """(linear triangles (k q, 3), perimeter loops (k, l), q) of tri6 faces (q = 4) or the padded quad8 / tri6 faces of a
    hex mesh (q = 6)."""
    if faces.shape[1] == 6:
        return faces[:, _SUB_TRIS].reshape(-1, 3), faces[:, _EDGE_LOOP], 4
    quad = (faces[:, 7] >= 0)[:, None, None]
    tri = np.where(quad, faces[:, _QUAD_TRIS], faces[:, _PAD_TRIS])
    return tri.reshape(-1, 3), np.where(quad[:, :, 0], faces[:, _QUAD_LOOP], faces[:, _PAD_LOOP]), 6


def surface_triangles(mesh, hidden=()) -> dict:
    """Extract outer (solid) or all (shell/2D) tri6 faces subdivided into 4 linear triangles with element perimeter edges
    (the quad8 faces of a hex mesh into 6, `sub_triangles`); the faces of the `hidden` parts (names) are left out."""
    tris, tri_face, tri_parts = mesh.surface
    if not len(tris):
        return {"nodes": mesh.nodes, "triangles": np.zeros((0, 3), np.int64), "edges": np.zeros((0, 7), np.int64),
                "face_id": np.zeros(0, np.int32), "part_id": np.zeros(0, np.int32), "part_names": list(mesh.part_names),
                **_curves_and_points(mesh, None)}
    mask = (tri_parts[:, 1] == -1) if len(mesh.elements) else np.ones(len(tris), dtype=bool)
    hide = [i for i, nm in enumerate(mesh.part_names) if nm in set(hidden)]
    if hide:
        mask &= ~np.isin(tri_parts[:, 0], hide)
    vis = tris[mask]
    triangles, loops, q = sub_triangles(vis)
    return {
        "nodes": mesh.nodes,
        "triangles": triangles,
        "edges": loops,
        "face_id": np.repeat(tri_face[mask], q).astype(np.int32),
        "part_id": np.repeat(tri_parts[mask, 0], q).astype(np.int32),
        "part_names": list(mesh.part_names),
        **_curves_and_points(mesh, vis[vis >= 0]),
    }


def _curves_and_points(mesh, vis) -> dict:
    """The geometry curves (two segments per line3: end - middle - end) and points of a mesh for edge and point picking;
    with the shown faces `vis` only those whose nodes are on them (a hidden part keeps its curves out of the view)."""
    e = np.asarray(mesh.edges, np.int64).reshape(-1, 3)
    seg = np.concatenate([e[:, [0, 2]], e[:, [2, 1]]]) if len(e) else np.zeros((0, 2), np.int64)
    cid = np.concatenate([mesh.edge_id, mesh.edge_id]).astype(np.int32) if len(e) else np.zeros(0, np.int32)
    vn, vid = np.asarray(mesh.vertex_node, np.int64), np.asarray(mesh.vertex_id, np.int32)
    if vis is not None and len(seg) + len(vn):
        shown = np.zeros(len(mesh.nodes), bool)
        shown[np.asarray(vis, np.int64).ravel()] = True
        keep = shown[seg].all(axis=1)
        seg, cid = seg[keep], cid[keep]
        keep = shown[vn]
        vn, vid = vn[keep], vid[keep]
    return {"curve_segments": seg, "curve_id": cid, "vertex_node": vn, "vertex_id": vid}


# what the beams of a frame can be coloured with: the code of the field and its key in the diagrams of a member
FRAME_FIELDS = {"sigma [MPa]": "sigma", "|U| [mm]": "u", "force_N [N]": "N", "force_Vy [N]": "Vy", "force_Vz [N]": "Vz",
                "moment_T [N mm]": "T", "moment_My [N mm]": "My", "moment_Mz [N mm]": "Mz"}


def frame_fields(res) -> list[str]:
    """The fields of a result of beams (the first one is shown first); [] for any other result."""
    if hasattr(res, "diagrams"):
        return list(FRAME_FIELDS)
    return ["|phi|"] if hasattr(res, "shapes") and hasattr(res, "node_names") else []


def frame_lines(frame, res=None, case: int = 0, scale: float = 0.0, field: str = "") -> dict:
    """Segments and optional nodal scalars for a Frame model or FrameResults / FrameModeResults. The beams are deformed by `scale` x the
    automatic factor (`auto_scale`) and coloured with `field` (one of `frame_fields`, by default the largest stress); 'scale' of the
    result = the factor drawn."""
    empty = {"points": np.zeros((0, 3)), "segments": np.zeros((0, 2), np.int64), "values": None, "field": "", "scale": 0.0}
    if frame is None or not frame.members:
        return empty
    if hasattr(res, "diagrams"):
        k = min(max(int(case), 0), len(res.diagrams) - 1)
        field = field if field in FRAME_FIELDS else "sigma [MPa]"
        pts, disp, segs, vals, off = [], [], [], [], 0
        for m in frame.members:
            d = res.diagrams[k].get(m.name)
            if d is None or len(d["x"]) < 2:
                continue
            pts.append(d["x"])
            disp.append(d["u"])
            n = len(d["x"])
            segs.append(np.column_stack([np.arange(off, off + n - 1), np.arange(off + 1, off + n)]))
            v = np.asarray(d[FRAME_FIELDS[field]], float)
            vals.append(np.linalg.norm(v, axis=1) if v.ndim == 2 else v)
            off += n
        if not pts:
            return empty
        xyz, u = np.vstack(pts), np.vstack(disp)
        f = scale * auto_scale(xyz, u)
        return {"points": xyz + f * u, "segments": np.vstack(segs), "values": np.concatenate(vals), "field": field, "scale": f}
    if hasattr(res, "shapes") and hasattr(res, "node_names"):
        k = min(max(int(case), 0), res.shapes.shape[2] - 1)
        idx = {nm: i for i, nm in enumerate(res.node_names)}
        if all(m.start in idx and m.end in idx for m in frame.members):
            u = res.shapes[:, :3, k]
            f = scale * auto_scale(res.xyz, u)
            pts = res.xyz + f * u
            segs = np.array([[idx[m.start], idx[m.end]] for m in frame.members], dtype=np.int64)
            return {"points": pts, "segments": segs, "values": np.linalg.norm(u, axis=1), "field": "|phi|", "scale": f}
    idx = {n.name: i for i, n in enumerate(frame.nodes)}
    pts = np.array([n.xyz for n in frame.nodes], dtype=float)
    segs = np.array([[idx[m.start], idx[m.end]] for m in frame.members], dtype=np.int64)
    return {"points": pts, "segments": segs, "values": None, "field": "", "scale": 0.0}


def auto_scale(nodes: np.ndarray, disp: np.ndarray | None) -> float:
    """Deformation scale factor so max displacement is 10 % of the model bounding-box diagonal."""
    if disp is None or not len(nodes) or not len(disp):
        return 0.0
    diag = float(np.linalg.norm(nodes.max(axis=0) - nodes.min(axis=0)))
    umax = float(np.linalg.norm(disp, axis=1).max())
    return (0.1 * diag / umax) if diag > 0 and umax > 0 else 0.0


def selection_faces(mesh, sel) -> list[int]:
    """Geometry face numbers to highlight for a selection. A selection of listed faces only shows exactly those faces (also one
    that is not an outer face, so the user sees what was picked); any other rule shows what the solver takes."""
    if not len(mesh.surface[0]):
        return []
    if sel.faces and not sel.parts and not sel.has_point_rules:
        return sorted({int(f) for f in sel.faces})
    from feab.discrete import selection_face_ids
    return selection_face_ids(sel, mesh)


# ------------------------------------------------------------------------------------------------ legend, extrema, probe
def value_extrema(values: np.ndarray) -> dict | None:
    """{'min': (node, value), 'max': (node, value)} of the finite values (`results_api.extrema`), None without any."""
    lo, i, hi, j = extrema(values)
    return None if i < 0 else {"min": (i, lo), "max": (j, hi)}


def surface_nodes(triangles: np.ndarray, n: int) -> np.ndarray:
    """(n,) bool: the nodes that a surface triangle uses."""
    keep = np.zeros(n, bool)
    keep[np.asarray(triangles, np.int64).ravel()] = True
    return keep


def on_surface(values: np.ndarray, triangles: np.ndarray, keep: np.ndarray | None = None) -> np.ndarray:
    """The values with NaN at the nodes that no surface triangle uses (interior nodes): the legend range and the min / max
    markers of what can be seen. `keep` = `surface_nodes` of the triangles when the caller has it already."""
    v = np.asarray(values, float)
    if keep is None or len(keep) != len(v):
        keep = surface_nodes(triangles, len(v))
    return np.where(keep, v, np.nan)


def value_filter(values: np.ndarray, triangles: np.ndarray, lo: float, hi: float) -> np.ndarray:
    """(m,) bool: the triangles that reach into [lo, hi] (some of their node values above lo and some below hi); the rest
    is hidden by the value filter of the view."""
    v, tri = np.asarray(values, float), np.asarray(triangles, np.int64)
    a, b, c = v[tri[:, 0]], v[tri[:, 1]], v[tri[:, 2]]                 # fmax / fmin skip NaN like nanmax, ~3x faster
    return (np.fmax(np.fmax(a, b), c) >= lo) & (np.fmin(np.fmin(a, b), c) <= hi)


def legend_range(values: np.ndarray, manual: tuple[float, float] | None = None, symmetric: bool = False,
                 clip: float = 0.0) -> tuple[float, float]:
    """The (lo, hi) of the colour scale: the manual range (swapped / widened when degenerate) or the finite data range;
    `clip` (a percentile, e.g. 99.5; 0 = off) cuts the peaks of singularities off the data range: hi = that percentile,
    and lo = the lower percentile when the field has negative values (a signed field has peaks at both ends);
    `symmetric` makes the data range (-m, m) with m the largest magnitude (signed fields: 0 in the middle of the scale;
    a manual range is kept as it is)."""
    if manual is not None:
        lo, hi = float(min(manual)), float(max(manual))
    else:
        f = np.asarray(values, float)
        f = f[np.isfinite(f)]
        lo, hi = (float(f.min()), float(f.max())) if len(f) else (0.0, 1.0)
        if len(f) and 50.0 < clip < 100.0:
            plo, phi = np.percentile(f, (100.0 - clip, clip))
            lo, hi = (float(plo) if lo < 0 else lo), float(phi)
        if symmetric:
            m = max(abs(lo), abs(hi))
            lo, hi = -m, m
    return (lo, hi if hi > lo else lo + max(abs(lo) * 1e-9, 1e-12))


def legend_ticks(lo: float, hi: float, bands: int, most: int = 13) -> tuple[np.ndarray, str]:
    """The labels of the legend: values at band edges (every k-th edge so that at most `most` labels stand; 6 for a smooth
    scale) and one printf format for all of them - fixed decimals enough for 4 significant digits of the largest magnitude
    and to tell neighbours apart, the exponent form for magnitudes from 1e5 or below 1e-3."""
    most = max(most, 2)
    n = min(5, most - 1)
    if bands >= 2:
        n = next(bands // k for k in range(1, bands + 1) if bands % k == 0 and bands // k < most)
    vals = np.linspace(lo, hi, n + 1)
    big, step = max(abs(lo), abs(hi)), (hi - lo) / n
    if big >= 1e5 or 0 < big < 1e-3:
        return vals, "%.3e"
    dec = max(3 - int(np.floor(np.log10(big))) if big > 0 else 0, 1 - int(np.floor(np.log10(step))) if step > 0 else 0)
    return vals, f"%.{min(max(dec, 0), 6)}f"


def barycentric(p: np.ndarray, a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
    """Barycentric coordinates (3,) of the point of the triangle plane nearest to p (least squares), they sum to 1."""
    v0, v1, v2 = b - a, c - a, np.asarray(p, float) - a
    d00, d01, d11, d20, d21 = v0 @ v0, v0 @ v1, v1 @ v1, v2 @ v0, v2 @ v1
    den = d00 * d11 - d01 * d01
    if abs(den) < 1e-300:
        return np.array([1.0, 0.0, 0.0])
    v, w = (d11 * d20 - d01 * d21) / den, (d00 * d21 - d01 * d20) / den
    return np.array([1.0 - v - w, v, w])


def reference_point(p: np.ndarray, tri_shown: np.ndarray, tri_ref: np.ndarray) -> np.ndarray:
    """The point p on a displayed (deformed) triangle (3, 3) mapped to the same place on the undeformed one."""
    w = barycentric(p, tri_shown[0], tri_shown[1], tri_shown[2])
    return w @ np.asarray(tri_ref, float)


# ------------------------------------------------------------------------------------------------ setup markers
# kind -> (legend label, RGB 0..1); unknown kinds get GREY
STYLES: dict[str, tuple[str, tuple[float, float, float]]] = {
    "fixed": ("Fixed support", (0.20, 0.45, 0.95)),
    "shell_support": ("Shell support", (0.20, 0.45, 0.95)),
    "twod_support": ("2D support", (0.20, 0.45, 0.95)),
    "frame_support": ("Frame support", (0.20, 0.45, 0.95)),
    "displacement": ("Prescribed displacement", (0.15, 0.80, 0.85)),
    "shell_displacement": ("Prescribed displacement", (0.15, 0.80, 0.85)),
    "temperature": ("Temperature", (0.95, 0.50, 0.15)),
    "convection": ("Convection", (0.25, 0.85, 0.55)),
    "radiation": ("Radiation", (0.80, 0.35, 0.65)),
    "cavity_radiation": ("Cavity radiation", (0.80, 0.35, 0.65)),
    "solar_load": ("Sunlight", (0.98, 0.75, 0.10)),
    "force": ("Force", (0.92, 0.22, 0.20)),
    "shell_force": ("Force", (0.92, 0.22, 0.20)),
    "twod_force": ("Force", (0.92, 0.22, 0.20)),
    "node_load": ("Node load", (0.92, 0.22, 0.20)),
    "shell_moment": ("Moment", (0.75, 0.25, 0.85)),
    "pressure": ("Pressure", (0.98, 0.78, 0.10)),
    "shell_pressure": ("Pressure", (0.98, 0.78, 0.10)),
    "twod_pressure": ("Pressure", (0.98, 0.78, 0.10)),
    "heat_flux": ("Heat flux", (0.95, 0.40, 0.35)),
    "heat_flow": ("Heat flow", (0.95, 0.40, 0.35)),
    "acceleration": ("Acceleration", (0.35, 0.80, 0.30)),
    "shell_acceleration": ("Acceleration", (0.35, 0.80, 0.30)),
    "twod_acceleration": ("Acceleration", (0.35, 0.80, 0.30)),
    "sine_base": ("Base excitation", (0.45, 0.85, 0.30)),
    "random_base": ("Base excitation", (0.45, 0.85, 0.30)),
    "shock_base": ("Base excitation", (0.45, 0.85, 0.30)),
    "base_acceleration_history": ("Base excitation", (0.45, 0.85, 0.30)),
    "bolt": ("Bolt", (0.65, 0.45, 0.95)),
    "weld": ("Weld", (0.95, 0.60, 0.20)),
    "contact": ("Contact", (0.55, 0.55, 0.95)),
    "probe": ("Probe", (1.00, 1.00, 1.00)),
    "elastic_support": ("Elastic support", (0.30, 0.65, 0.95)),
    "compression_only_support": ("Compression-only support", (0.20, 0.45, 0.80)),
    "point_mass": ("Point mass", (0.85, 0.85, 0.30)),
    "surface_mass": ("Surface mass", (0.85, 0.85, 0.30)),
    "rotation": ("Rotation", (0.35, 0.80, 0.30)),
    "hydrostatic_pressure": ("Hydrostatic pressure", (0.98, 0.78, 0.10)),
    "bearing_load": ("Bearing load", (0.92, 0.22, 0.20)),
}
GREY = (0.62, 0.62, 0.66)
_FORCE_KINDS = ("force", "shell_force", "twod_force", "remote_force")
_PRESSURE_KINDS = {"pressure": "value", "shell_pressure": "value", "twod_pressure": "value", "heat_flux": "q", "heat_flow": "P"}
_ACCEL_KINDS = {"acceleration": "a", "shell_acceleration": "a", "twod_acceleration": "a"}
_BASE_KINDS = ("sine_base", "random_base", "shock_base", "base_acceleration_history")
_FACE_ARROW_KINDS = (*_FORCE_KINDS, *_PRESSURE_KINDS, "displacement", "shell_displacement")
MAX_PRESSURE_ARROWS = 9


def tri_normals(mesh, idx: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(centroids (k, 3), outward unit normals (k, 3), areas (k,)) of the faces idx (rows of `Mesh.surface`, corner triangle;
    a quad8 of a hex mesh: its corners 0, 1, 2 - the arrows need a direction, not the exact area)."""
    x = mesh.nodes[mesh.surface[0][idx][:, :3]]
    n = np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])
    a = 0.5 * np.linalg.norm(n, axis=1)
    return x.mean(axis=1), n / np.maximum(2 * a, 1e-300)[:, None], a


def arrow_mesh(tails: np.ndarray, tips: np.ndarray, sides: int = 8) -> tuple[np.ndarray, np.ndarray]:
    """Triangle geometry of arrows (points (m, 3), triangles (k, 3)): a shaft from the tail to 70 % of the length and a
    cone head to the tip. Pure NumPy, one block of 3 * sides + 1 points per arrow (the tip is the last of the block)."""
    tails, tips = np.asarray(tails, float).reshape(-1, 3), np.asarray(tips, float).reshape(-1, 3)
    na = len(tails)
    if not na:
        return np.zeros((0, 3)), np.zeros((0, 3), np.int64)
    d = tips - tails
    ln = np.linalg.norm(d, axis=1)
    e = np.where((ln > 0)[:, None], d / np.where(ln > 0, ln, 1.0)[:, None], np.array([[0.0, 0.0, 1.0]]))   # no length: along z
    ln = np.where(ln > 0, ln, 1.0)
    helper = np.where(np.abs(e[:, [2]]) < 0.9, np.array([[0.0, 0.0, 1.0]]), np.array([[1.0, 0.0, 0.0]]))
    u = np.cross(e, helper)
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    v = np.cross(e, u)
    ang = np.linspace(0.0, 2 * np.pi, sides, endpoint=False)
    ring = np.cos(ang)[None, :, None] * u[:, None, :] + np.sin(ang)[None, :, None] * v[:, None, :]    # (na, sides, 3)
    neck = tails + 0.7 * d
    r = ln[:, None, None]
    pts = np.concatenate([tails[:, None, :] + 0.025 * r * ring,                         # shaft start
                          neck[:, None, :] + 0.025 * r * ring,                          # shaft end
                          neck[:, None, :] + 0.085 * r * ring,                          # head base
                          tips[:, None, :]], axis=1).reshape(-1, 3)
    k = np.arange(sides)
    k1 = (k + 1) % sides
    s0, s1, s2 = 0, sides, 2 * sides
    t = np.concatenate([np.stack([s0 + k, s0 + k1, s1 + k1], 1), np.stack([s0 + k, s1 + k1, s1 + k], 1),            # shaft
                        np.stack([s1 + k, s1 + k1, s2 + k1], 1), np.stack([s1 + k, s2 + k1, s2 + k], 1),            # step
                        np.stack([s2 + k, s2 + k1, np.full(sides, 3 * sides)], 1)])                                  # cone
    allt = (t[None, :, :] + (np.arange(na) * (3 * sides + 1))[:, None, None]).reshape(-1, 3)
    return pts, allt.astype(np.int64)


def axes_arrows(values: dict | None, length: float) -> tuple[np.ndarray, np.ndarray, tuple[str, str, str]] | None:
    """(tails (3, 3), tips (3, 3), names) of the axes x, y, z of a coordinate system given by its values (kind, origin, z, x); None
    when the values give no axes (being typed). The font of the view has no theta: t = the tangential direction."""
    try:
        o, z, x = (np.asarray(values[k], float) for k in ("origin", "z", "x"))
    except (KeyError, TypeError, ValueError):
        return None
    y = np.cross(z, x)
    if not np.linalg.norm(y) > 1e-9 * np.linalg.norm(z) * np.linalg.norm(x) or not np.isfinite([o, z, x]).all():
        return None
    d = np.array([np.cross(y, z), y, z])
    tips = o + length * d / np.linalg.norm(d, axis=1, keepdims=True)
    return np.tile(o, (3, 1)), tips, (("r", "t", "z") if values.get("kind") == "cylindrical" else ("x", "y", "z"))


class _Marks:
    """Selections of a project resolved on a mesh and the size of the arrows."""

    def __init__(self, project, mesh):
        self.project, self.mesh = project, mesh
        n = mesh.nodes
        self._lo, self._hi = (n.min(axis=0), n.max(axis=0)) if len(n) else (np.zeros(3), np.zeros(3))   # once per mesh
        self.diag = float(np.linalg.norm(self._hi - self._lo)) if len(n) else 1.0
        self.length = 0.16 * (self.diag or 1.0)
        self._cache: dict[str, np.ndarray | None] = {}

    def faces(self, name: str) -> np.ndarray | None:
        if name not in self._cache:
            from feab.discrete import DiscretizationError, resolve_selection
            from feab.model import SchemaError
            try:
                self._cache[name] = resolve_selection(self.project.selection(name), self.mesh) if len(self.mesh.surface[0]) else None
            except (DiscretizationError, SchemaError):
                self._cache[name] = None
        return self._cache[name]

    def centre(self) -> np.ndarray:
        return 0.5 * (self._hi + self._lo)

    def arrow(self, point, vec, anchor: str = "tail") -> dict:
        d = np.asarray(vec, float)
        nrm = float(np.linalg.norm(d))
        v = d / nrm * self.length if nrm > 0 else np.zeros(3)
        p = np.asarray(point, float)
        tail, tip = (p - v, p) if anchor == "tip" else (p, p + v)
        return {"tail": tail, "tip": tip}


def _marker(f, role: str) -> dict:
    label, color = STYLES.get(f.KIND) or modules.styles().get(f.KIND, (getattr(f, "TITLE", "") or f.KIND, GREY))
    return {"kind": f.KIND, "role": role, "label": label, "color": color, "selection": "",
            "triangles": np.zeros((0, 3), np.int64), "arrows": [], "points": np.zeros((0, 3)), "lines": []}


def _feature_arrows(f, m: dict, ctx: _Marks, idx: np.ndarray | None) -> None:
    """Arrows of one feature: force along F, pressure / heat flux into the body, acceleration and base motion at the middle
    of the model, prescribed displacement along its components."""
    kind = f.KIND
    if idx is not None and len(idx):
        cen, nrm, area = tri_normals(ctx.mesh, idx)
        w = area / max(float(area.sum()), 1e-300)
        mean_c, mean_n = (cen * w[:, None]).sum(axis=0), (nrm * w[:, None]).sum(axis=0)
    else:
        cen = nrm = np.zeros((0, 3))
        mean_c, mean_n = ctx.centre(), np.zeros(3)
    if kind in _PRESSURE_KINDS:
        if idx is None or not len(idx):
            return
        val = float(getattr(f, _PRESSURE_KINDS[kind], 0.0) or 0.0)
        sign = 1.0 if val >= 0 else -1.0                         # positive = into the body
        for i in np.unique(np.linspace(0, len(idx) - 1, min(len(idx), MAX_PRESSURE_ARROWS)).round().astype(int)):
            m["arrows"].append(ctx.arrow(cen[i], -sign * nrm[i], "tip" if sign > 0 else "tail"))
        return
    vec = None
    if kind in _FORCE_KINDS:
        vec = f.F
    elif kind == "node_load":
        vec = f.force
    elif kind in _ACCEL_KINDS:
        vec = getattr(f, _ACCEL_KINDS[kind], None)
    elif kind in _BASE_KINDS:
        vec = getattr(f, "direction", None)
    elif kind in ("displacement", "shell_displacement"):
        vec = [getattr(f, c, None) or 0.0 for c in ("ux", "uy", "uz")]
    if vec is None or not np.linalg.norm(np.asarray(vec, float)) > 0:
        return
    vec = np.asarray(vec, float)
    into = bool(np.linalg.norm(mean_n) > 0 and float(vec @ mean_n) < 0)
    m["arrows"].append(ctx.arrow(mean_c, vec, "tip" if (into and kind in _FORCE_KINDS) else "tail"))


def setup_markers(project, mesh, analysis: str, case: str | None = None) -> list[dict]:
    """Markers of the supports, loads, connections and probes of an analysis on a mesh (pure NumPy, no GL).

    One dict per feature: kind, role (support | load | connection | tool), label, color (RGB 0..1), selection (names),
    triangles (m, 3) node ids of the linear sub-triangles of its faces (the same triangles as `surface_triangles`),
    arrows [{tail, tip}] (a force along its vector, pressure and heat flux into the body, acceleration and base excitation
    at the middle of the model), points (k, 3) (frame nodes, probes, bolt faces), lines [(a, b)] (bolt axis, weld lines).
    case = a load case name (None = the loads of all cases). A selection without a face in the mesh gives no faces."""
    a = project.analysis(analysis)
    ctx = _Marks(project, mesh)
    supports = list(a.supports)
    if not supports and a.links.get("basis"):                      # response analyses use the supports of their modal basis
        try:
            supports = list(project.analysis(a.links["basis"]).supports)
        except Exception:
            supports = []
    items = [(f, "support") for f in supports] + [(f, "connection") for f in a.connections]
    items += [(ld, "load") for lc in a.cases if case in (None, "", lc.name) for ld in lc.loads]
    items += [(f, "tool") for f in a.probes]
    frame = {n.name: np.asarray(n.xyz, float) for n in project.frame.nodes} if getattr(project, "frame", None) else {}
    out = []
    for f, role in items:
        m = _marker(f, role)
        names = selection_names(f, edges=False)
        m["selection"] = ", ".join(names)
        idxs = [i for i in (ctx.faces(nm) for nm in names) if i is not None]
        idx = np.unique(np.concatenate(idxs)) if idxs else None
        if idx is not None and len(idx):
            m["triangles"] = sub_triangles(mesh.surface[0][idx])[0]
        _feature_arrows(f, m, ctx, idx if f.KIND in _FACE_ARROW_KINDS else None)
        node = getattr(f, "node", None)
        if node in frame:
            m["points"] = frame[node][None, :]
        if f.KIND == "probe" and getattr(f, "point", None) is not None:
            m["points"] = np.asarray(f.point, float)[None, :]
        if f.KIND == "bolt" and len(idxs) == 2:
            c = [tri_normals(mesh, i)[0].mean(axis=0) for i in idxs]
            m["points"], m["lines"] = np.array(c), [(c[0], c[1])]
        if f.KIND in ("remote_force", "remote_support") and idx is not None and len(idx):
            cen, _, area = tri_normals(mesh, idx)              # the reference point and its line to the area centroid
            c = (cen * area[:, None]).sum(axis=0) / max(float(area.sum()), 1e-300)
            pt = np.asarray(f.point, float) if getattr(f, "point", None) is not None else c
            m["points"], m["lines"] = pt[None, :], ([(pt, c)] if np.linalg.norm(pt - c) > 0 else [])
        if f.KIND == "weld":
            for line in getattr(f, "lines", []) or []:
                pts = np.asarray(line, float)
                m["lines"] += [(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]
        out.append(m)
    return out


def legend_entries(markers: list[dict]) -> list[tuple[str, tuple[float, float, float]]]:
    """Unique (label, color) of the markers in order of appearance, for the small legend."""
    seen: dict[str, tuple] = {}
    for m in markers:
        seen.setdefault(m["label"], tuple(m["color"]))
    return list(seen.items())


def probe_text(out: dict, limit: int = 4) -> str:
    """One line for the view from a `probe_point` result: the point and the first `limit` fields of the first case (all
    cases are in the dict; the line names the case when there are several)."""
    if not out.get("values"):
        return ""
    case, vals = next(iter(out["values"].items()))
    units = out.get("units", {})
    head = ", ".join(f"{v:.4g}" for v in out["point"])
    from feab.ui.result_names import case_text, legend_text
    parts = [f"{legend_text(name)} = {val:.4g}" + (f" {units[name]}" if units.get(name) and "[" not in name else "")
             for name, val in list(vals.items())[:limit]]
    t = out.get("time_s")
    side = out.get("located") or {}
    if side.get("stresses") and side.get("part"):          # the picture draws one value per node: the mean of the parts there
        from feab.ui.i18n import tr
        parts.append(tr("stresses of {part} alone, the picture shows the mean at the interface", part=side["part"]))
    return (f"({head}) " + "; ".join(parts) + (f" [{case_text(case)}]" if len(out["values"]) > 1 else "")
            + (f" t={t:.4g} s" if t is not None else ""))
