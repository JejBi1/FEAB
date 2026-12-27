"""Surface preview of the geometry: the faces of a STEP file (or boxes) tessellated WITHOUT meshing the volume, with a table
of the faces (id, area, centroid, normal, surface type, parts). The face ids are the geometry face numbers of the meshing
(`Mesh.tri_face`): the same Gmsh import and the same fragmentation of touching parts run in both, so a face picked in the
preview is the face of the later mesh.

The triangles come from the CAD kernel (OpenCASCADE, `importStl`), as smooth as `Geometry.display_quality` asks: seconds even for a big
assembly. A shape that the kernel has no triangles for (made from a mesh file) is meshed by Gmsh instead.

Like the mesher it runs in a child process (`python -m feab.mesh.preview job.json`, Gmsh never lives in the session). It is
cached by the hash of the STEP file under the work folder of the session, and between the runs in `feab.mesh.store`.
"""
from __future__ import annotations

import dataclasses as dc
import json
import re
import sys
import threading
import zipfile
from pathlib import Path

import numpy as np

from feab.mesh import GMSH_ARGV, NpzArrays, child_failed, mesh_key, resolved_geometry, run_child
from feab.mesh.store import Store
from feab.modules import replace_file

VERSION = 2             # part of the cache key: a change of the face table (its numbers) makes a new preview

# detail -> (largest distance of a triangle from the shape / size of the model, largest turn between two triangles [rad])
DETAILS = {"coarse": (4e-3, 0.6), "medium": (1e-3, 0.26), "fine": (3e-4, 0.13), "very_fine": (1e-4, 0.065)}


@dc.dataclass
class Preview:
    nodes: np.ndarray            # (n, 3) float64
    tris: np.ndarray             # (k, 3) int64 linear triangles of the faces
    tri_face: np.ndarray         # (k,) int32 geometry face number
    tri_part: np.ndarray         # (k,) int32 first part of the face (index into part_names), -1 for a loose surface
    edges: np.ndarray            # (m, 2) int64 segments of the face boundaries (the geometry edges)
    part_names: list[str]
    faces: list[dict]            # per face: id, area [mm^2], centroid, normal (outward), type, parts, outer
    key: str = ""
    edge_curve: np.ndarray = None    # (m,) int32 geometry curve number of every segment of `edges` (edge picking)
    vertex_node: np.ndarray = None   # (p,) int64 node of every geometry point (point picking)
    vertex_id: np.ndarray = None     # (p,) int32 geometry point number
    curve_types: dict = dc.field(default_factory=dict)    # geometry curve number -> its type in the CAD file (Line, Circle ...)
    volumes: list[float] | None = None                    # volume of every part [mm^3], 0 for a surface part
    presets: dict | None = None                           # the mesh settings that fit all the parts (`feab.mesh.sizing.suggested`)

    def __post_init__(self):
        self.edge_curve = np.zeros(0, np.int32) if self.edge_curve is None else np.asarray(self.edge_curve, np.int32)
        self.vertex_node = np.zeros(0, np.int64) if self.vertex_node is None else np.asarray(self.vertex_node, np.int64)
        self.vertex_id = np.zeros(0, np.int32) if self.vertex_id is None else np.asarray(self.vertex_id, np.int32)

    def face(self, face_id: int) -> dict | None:
        return next((f for f in self.faces if f["id"] == int(face_id)), None)

    def bbox(self) -> list[list[float]]:
        return [self.nodes.min(axis=0).tolist(), self.nodes.max(axis=0).tolist()] if len(self.nodes) else [[0.0] * 3, [0.0] * 3]

    def summary(self) -> dict:
        """The JSON-friendly description (no arrays): bounding box, parts, the face table."""
        return {"key": self.key, "bbox": self.bbox(), "parts": list(self.part_names), "triangles": int(len(self.tris)),
                "faces": self.faces}

    def surface(self) -> dict:
        """The outer faces in the layout of `feab.ui.scene.surface_triangles` (for the viewer): nodes, triangles, edges
        (segments), face_id, part_id, part_names. Interfaces between two parts are not drawn (as in a mesh)."""
        outer = {f["id"] for f in self.faces if f["outer"]}
        keep = np.isin(self.tri_face, np.fromiter(outer, np.int32, len(outer))) if len(self.tris) else np.zeros(0, bool)
        curves = len(self.edge_curve) == len(self.edges)
        return {"nodes": self.nodes, "triangles": self.tris[keep], "edges": self.edges, "face_id": self.tri_face[keep],
                "part_id": self.tri_part[keep], "part_names": list(self.part_names),
                "curve_segments": self.edges if curves else np.zeros((0, 2), np.int64),
                "curve_id": self.edge_curve if curves else np.zeros(0, np.int32),
                "vertex_node": self.vertex_node, "vertex_id": self.vertex_id}

    def save(self, path: str | Path) -> None:
        np.savez(path, nodes=self.nodes, tris=self.tris.astype(np.int32), tri_face=self.tri_face, tri_part=self.tri_part,
                 edges=self.edges.astype(np.int32), edge_curve=self.edge_curve, vertex_node=self.vertex_node.astype(np.int32),
                 vertex_id=self.vertex_id, meta=np.array(json.dumps({"parts": self.part_names, "faces": self.faces,
                                                                     "curves": self.curve_types, "volumes": self.volumes,
                                                                     "presets": self.presets})))

    @classmethod
    def load(cls, path: str | Path) -> "Preview":
        with NpzArrays(path) as z:
            meta = json.loads(str(z["meta"]))
            return cls(z["nodes"].astype(np.float64), z["tris"].astype(np.int64), z["tri_face"].astype(np.int32),
                       z["tri_part"].astype(np.int32), z["edges"].astype(np.int64), list(meta["parts"]), list(meta["faces"]),
                       "", z["edge_curve"], z["vertex_node"], z["vertex_id"],
                       {int(k): v for k, v in meta["curves"].items()}, meta["volumes"], meta["presets"])


MATCH_REL = 0.05        # replace_geometry: a face moves by at most 5 % of the model size (centroid)
MATCH_DOT = 0.9         # ... and turns by at most about 25 deg (normal)
MATCH_AREA = 2.0        # ... and changes its area by at most a factor 2


def match_faces(old: list[dict], new: list[dict], size: float) -> tuple[dict[int, int], list[int]]:
    """Old face id -> new face id by the face tables of two previews: the new face of the same outer / interface kind
    whose centroid is nearest (within MATCH_REL x size), with a normal within MATCH_DOT and an area within a factor
    MATCH_AREA; a new face claimed by two old ones goes to the nearer. Returns (mapping, the old ids without a match)."""
    cand = []
    for f in old:
        c0, n0, a0 = np.asarray(f["centroid"], float), np.asarray(f["normal"], float), float(f["area"])
        for g in new:
            if bool(g.get("outer", True)) != bool(f.get("outer", True)):
                continue
            d = float(np.linalg.norm(np.asarray(g["centroid"], float) - c0))
            ratio = float(g["area"]) / a0 if a0 > 0 else np.inf
            if d <= MATCH_REL * size and float(np.asarray(g["normal"], float) @ n0) >= MATCH_DOT                     and 1 / MATCH_AREA <= ratio <= MATCH_AREA:
                cand.append((d + size * abs(np.log(ratio)) * 1e-3, int(f["id"]), int(g["id"])))
    mapping, used = {}, set()
    for _, a, b in sorted(cand):
        if a not in mapping and b not in used:
            mapping[a] = b
            used.add(b)
    return mapping, [int(f["id"]) for f in old if int(f["id"]) not in mapping]


def _shape_key(geometry: dict, base: Path) -> str:
    """Hash of the shape (the content of a STEP file included), whatever its detail."""
    return mesh_key(geometry, {"preview": VERSION}, base)


def _drawn(key: str, detail: str) -> str:
    return key if detail == "medium" else f"{key}-{detail}"


def shape_of_key(key: str) -> str:
    """The shape of a preview key, without the quality it is drawn in."""
    return key.partition("-")[0]


def preview_key(geometry: dict, base: Path) -> str:
    """Key of the preview: the shape and the detail; the preview is made again when one of them changes."""
    return _drawn(_shape_key(geometry, base), geometry.get("display_quality") or "medium")


def faces_key(geometry: dict, base: Path) -> str:
    """`Project.faces_key` of a geometry: the version of the face table and the hash of the shape."""
    return f"{VERSION}:{_shape_key(geometry, base)}"


def changed_in_place(noted: str, geometry: dict, base: Path) -> bool:
    """The file of the geometry is not the one the face numbers were taken from (`noted` = `Project.faces_key`)."""
    return noted.startswith(f"{VERSION}:") and noted != faces_key(geometry, base)


_MAKING = threading.Lock()                       # one child process at a time: two would write the same folder
_MEMORY: dict[str, Preview] = {}                 # key -> preview, the last few used (a preview is small, reading it is not free)


def _remember(key: str, pv: Preview) -> Preview:
    pv.key = key
    while len(_MEMORY) >= 4:
        _MEMORY.pop(next(iter(_MEMORY)))
    _MEMORY[key] = pv
    return pv


def cached_preview(geometry: dict, base: Path, workdir: Path, store: Store | None = None) -> Preview | None:
    """The preview of a geometry when it is in the cache (memory, `workdir/preview_<key>`, `store`), else None: no child process."""
    return _cached(preview_key(geometry, base), workdir, store)


def preview_by_key(key: str, workdir: Path, store: Store | None = None) -> Preview | None:
    """The cached preview of a shape (the hash in `faces_key`) in any detail, also of a file that no longer has that content. The
    hash comes from the project file: anything else is no name of a file."""
    if not re.fullmatch("[0-9a-f]{20}", key):
        return None
    return next((pv for d in ("medium", *DETAILS) if (pv := _cached(_drawn(key, d), workdir, store)) is not None), None)


def _cached(key: str, workdir: Path, store: Store | None) -> Preview | None:
    pv = _MEMORY.get(key)
    if pv is not None:
        return pv
    made = workdir / f"preview_{key}" / "preview.npz"
    if made.is_file():
        try:
            pv = Preview.load(made)
        except (OSError, ValueError, KeyError, EOFError, zipfile.BadZipFile):      # cut off, or of an older FEAB
            pv = None
    if pv is None and store is not None:
        pv = store.load("preview", key, Preview.load)
    return None if pv is None else _remember(key, pv)


def make_preview(geometry: dict, base: Path, workdir: Path, cancel=None, store: Store | None = None) -> Preview:
    """The preview of a geometry: from the cache or made in a child process. `base` = folder of the project file (relative
    STEP paths); `cancel` as in `feab.mesh.run_child`; a new one goes into the `store`. A second caller waits and gets the same
    one."""
    with _MAKING:
        pv = cached_preview(geometry, base, workdir, store)
        if pv is None:
            key = preview_key(geometry, base)
            folder = Path(workdir).resolve() / f"preview_{key}"  # the child works there (`run_child`): its paths are absolute
            g = resolved_geometry(geometry, base)
            folder.mkdir(parents=True, exist_ok=True)
            out, made = folder / "making.npz", folder / "preview.npz"        # `_cached` reads the second at any time
            for f in (out, made):
                f.unlink(missing_ok=True)
            job = folder / "preview_job.json"
            job.write_text(json.dumps({"geometry": g, "out": str(out)}), encoding="utf-8")
            rc = run_child("feab.mesh.preview", job, folder, folder / "preview.log", cancel, "preview cancelled")
            if rc != 0 or not out.is_file():
                raise child_failed(folder / "preview.log", rc, "geometry preview")
            pv = _remember(key, Preview.load(out))
            replace_file(out, made)
            if store is not None:
                store.save("preview", key, pv.save)
    return pv


# ------------------------------------------------------------------------------------------------ the child process

def _area_centroid(xyz: np.ndarray, tris: np.ndarray) -> tuple[list[float], float]:
    """Centroid and area of a triangulated face."""
    p = xyz[tris]
    a = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    if not a.sum():
        return [0.0, 0.0, 0.0], 0.0
    return list((a[:, None] * p.mean(axis=1)).sum(axis=0) / a.sum()), float(a.sum())


def _with_holes(gmsh) -> list[int]:
    """The flat faces with so many edges that the CAD kernel would triangulate them for seconds (`feab.mesh.fill`)."""
    return [t for _, t in gmsh.model.getEntities(2)
            if len(gmsh.model.getAdjacencies(2, t)[1]) > MANY_EDGES and gmsh.model.getType(2, t) == "Plane"]


def _triangulate(gmsh, diag: float, detail: str, but: list[int]) -> None:
    """Triangles on every face and segments on every edge of the model, `but` for these faces: their edges get the segments of the
    faces beside them. A sliver of a face can stay without triangles: it is drawn finer then, and when that does not help either,
    the picture goes without it."""
    faces = [e for e in gmsh.model.getEntities(2) if e[1] not in but]
    at = list(DETAILS).index(detail)
    levels = list(DETAILS.values())[at:]
    if len(faces) > LARGE:                                           # its many small roundings with fewer triangles
        levels.insert(0, (levels[0][0], list(DETAILS.values())[max(at - 1, 0)][1]))
    try:
        gmsh.option.setNumber("Mesh.StlLinearDeflectionRelative", 0)
        for lin, ang in levels:
            gmsh.model.mesh.clear()
            gmsh.option.setNumber("Mesh.StlLinearDeflection", lin * diag)
            gmsh.option.setNumber("Mesh.StlAngularDeflection", ang)
            if but:                                                  # out of the model for the time of the triangulation
                gmsh.model.removeEntities(gmsh.model.getEntities(3))
                gmsh.model.removeEntities([(2, t) for t in but])
            gmsh.model.mesh.importStl()
            if but:
                gmsh.model.occ.synchronize()
            empty = [t for _, t in faces if not len(gmsh.model.mesh.getElementsByType(2, t)[0])]
            if not empty:
                return
            print(f"faces without triangles at the deflection {lin:g}: {empty[:20]}", flush=True)
        if len(empty) <= FEW * len(faces):
            return
    except Exception as e:                                           # a Gmsh without these options
        print(f"no triangles from the CAD kernel: {e}", flush=True)
    gmsh.model.mesh.clear()                                          # a shape made from a mesh file: no CAD face under it
    k = 0.26 / DETAILS[detail][1]                                    # finer or coarser than medium
    gmsh.option.setNumber("Mesh.MeshSizeMax", diag / 8 / min(k, 2.0))
    gmsh.option.setNumber("Mesh.MeshSizeMin", diag / 400)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", round(24 * min(k, 2.0)))   # elements per full circle: round faces look round
    gmsh.option.setNumber("Mesh.ElementOrder", 1)
    gmsh.model.mesh.generate(2)


MANY_EDGES = 200        # edges of a flat face that is not left to the CAD kernel
LARGE = 4000            # faces of a model that is drawn with the roundness of the next coarser quality (in a third of the time)
SAME_AREA = 0.1         # largest difference of the area of a filled face from the exact one (its round holes are polygons)
FEW = 0.02              # share of the faces that may stay without triangles (slivers of a poor CAD file)
WELD = 1e-7             # nodes of the picture nearer than this x size of the model are one node


def _welded(xyz: np.ndarray, tol: float) -> tuple[np.ndarray, np.ndarray]:
    """The nodes without doubles and the new number of every old one: the CAD kernel draws each face with nodes of its own, while the
    faces and edges of a picture meet in common ones (as in a mesh: `feab.mesh.attach` looks for them)."""
    from scipy.sparse import coo_matrix                               # here: the window imports this module, and SciPy takes a while
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    pairs = cKDTree(xyz).query_pairs(tol, output_type="ndarray")
    n = len(xyz)
    _, group = connected_components(coo_matrix((np.ones(len(pairs), np.int8), (pairs[:, 0], pairs[:, 1])), shape=(n, n)), directed=False)
    _, first, same = np.unique(group, return_index=True, return_inverse=True)
    return xyz[first], same.reshape(-1).astype(np.int64)


def _filled(gmsh, t: int, xyz: np.ndarray, segments: np.ndarray) -> tuple[np.ndarray, np.ndarray] | None:
    """(new points, triangles) of a flat face between the `segments` of its edges (rows of two nodes `xyz`), a new point has a number
    after the last node; None when they do not cover the face."""
    from feab.mesh.fill import fill_plane
    used, seg = np.unique(segments, return_inverse=True)
    p = xyz[used]
    if len(p) < 3:
        return None
    n = np.asarray(gmsh.model.getNormal(t, gmsh.model.getParametrization(2, t, p[0]))[:3])
    u = np.cross(n, np.eye(3)[np.argmin(np.abs(n))])
    u /= np.linalg.norm(u)
    axes, origin = np.column_stack([u, np.cross(n, u)]), p.mean(axis=0)
    made = fill_plane((p - origin) @ axes, seg.reshape(-1, 2))
    if made is None:
        return None
    q, tri = made
    a, b = (q[tri[:, k]] - q[tri[:, 0]] for k in (1, 2))
    area = 0.5 * float((a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]).sum())
    if abs(area / gmsh.model.occ.getMass(2, t) - 1) > SAME_AREA:
        return None
    new = q[len(p):] @ axes.T + origin
    return new, np.concatenate([used, np.arange(len(xyz), len(xyz) + len(new))])[tri]


def _picture(gmsh, diag: float, detail: str) -> tuple[np.ndarray, np.ndarray, dict[int, np.ndarray]]:
    """The nodes of the picture, the node of every Gmsh tag, and the triangles of every face."""
    mesh = gmsh.model.mesh
    for apart in (_with_holes(gmsh), []):
        _triangulate(gmsh, diag, detail, apart)
        tags, xyz, _ = mesh.getNodes()
        if apart and not len(tags):                                  # a sheet of such faces alone: no other face has drawn their edges
            continue
        xyz, same = _welded(xyz.reshape(-1, 3), WELD * diag)
        lut = np.full(int(tags.max()) + 1, -1, np.int64)
        lut[tags.astype(np.int64)] = same
        tris = {}
        for _, t in gmsh.model.getEntities(2):
            if t in apart:
                lines = [mesh.getElementsByType(1, abs(int(e)))[1] for e in gmsh.model.getAdjacencies(2, t)[1]]
                made = _filled(gmsh, t, xyz, lut[np.concatenate(lines).astype(np.int64)].reshape(-1, 2)) if all(map(len, lines)) else None
                if made is None:
                    print(f"face {t} with many edges is left to the CAD kernel", flush=True)
                    break
                xyz = np.concatenate([xyz, made[0]])
                tris[t] = made[1]
            else:
                c = lut[mesh.getElementsByType(2, t)[1].astype(np.int64)].reshape(-1, 3)
                tris[t] = c[(c[:, 0] != c[:, 1]) & (c[:, 1] != c[:, 2]) & (c[:, 2] != c[:, 0])]
        else:
            break
    return xyz, lut, tris


def _volume(gmsh, v: int, xyz: np.ndarray, tris: dict[int, np.ndarray]) -> float:
    """Volume of a solid; of one made from a mesh file, which has no CAD shape, from the triangles of its faces: 0 when they do not
    close it."""
    try:
        return float(gmsh.model.occ.getMass(3, v))
    except Exception:
        t = np.concatenate([tris[abs(f)] for _, f in gmsh.model.getBoundary([(3, v)], oriented=False)])
    ways = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]) @ [len(xyz), 1]        # every edge there and back
    back = np.concatenate([t[:, [1, 0]], t[:, [2, 1]], t[:, [0, 2]]]) @ [len(xyz), 1]
    if not np.array_equal(np.sort(ways), np.sort(back)):
        return 0.0
    a, b, c = (xyz[t[:, k]] - xyz[t[0, 0]] for k in range(3))
    return abs(float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum())) / 6


def _tessellate(gmsh, g: dict, out: str) -> int:
    from scipy.spatial import cKDTree

    from feab.mesh.sizing import measures, suggested
    from feab.mesh.worker import curves_and_points, import_geometry, name_surfaces, solid_parts
    gmsh.model.add("feab")
    print("stage: reading the file", flush=True)
    import_geometry(gmsh, g)
    print("stage: joining the parts that touch", flush=True)
    numbering = int(g.get("numbering", 1))
    vols = gmsh.model.getEntities(3)
    loose = [e for e in gmsh.model.getEntities(2) if not len(gmsh.model.getAdjacencies(*e)[0])]
    if vols:                                                          # solids (with shells): as the mesher cuts and names them
        _, part_names, vol_part, _, surf_part = solid_parts(gmsh, vols, loose, numbering)
    elif loose:                                                       # surface parts: the same naming as the shell mesh
        _, part_names, surf_part = name_surfaces(gmsh, numbering)
        vol_part: dict = {}
    else:
        print("no solid and no surface in the geometry", flush=True)
        return 2
    lo, hi = np.array([1e300] * 3), np.array([-1e300] * 3)
    for d, t in gmsh.model.getEntities(2):
        b = gmsh.model.getBoundingBox(d, t)
        lo, hi = np.minimum(lo, b[:3]), np.maximum(hi, b[3:])
    diag = float(np.linalg.norm(hi - lo)) or 1.0
    print("stage: drawing the faces", flush=True)
    xyz, lut, tris = _picture(gmsh, diag, g.get("display_quality") or "medium")

    print("stage: table of the faces", flush=True)
    part_of, faces = {}, []
    for t, mine in tris.items():
        up, _ = gmsh.model.getAdjacencies(2, t)
        owners = [int(v) for v in up if int(v) in vol_part]
        pidx = [vol_part[v] for v in owners] if owners else ([surf_part[t]] if t in surf_part else [])
        part_of[t] = pidx[0] if pidx else -1
        try:                                                         # the exact values of a CAD face
            c, area = gmsh.model.occ.getCenterOfMass(2, t), float(gmsh.model.occ.getMass(2, t))
        except Exception:                                            # a face made from a mesh: its triangles
            c, area = _area_centroid(xyz, mine)
        try:
            _, par = gmsh.model.getClosestPoint(2, t, list(c))
            nrm = [float(x) for x in gmsh.model.getNormal(t, par)[:3]]
        except Exception:                                            # a face without a usable parametrization
            nrm = [0.0, 0.0, 0.0]
        faces.append({"id": int(t), "area": area, "centroid": [float(x) for x in c],
                      "normal": nrm, "type": gmsh.model.getType(2, t), "parts": sorted({part_names[i] for i in pidx}),
                      "outer": len(owners) < 2})
    edges, edge_curve, _, _ = curves_and_points(gmsh, line_type=1)          # the geometry curves and points (edge / point picking)
    edges = lut[edges]
    vtx_id = np.array([t for _, t in gmsh.model.getEntities(0)], np.int32)
    at = np.array([gmsh.model.getValue(0, int(t), []) for t in vtx_id], float).reshape(-1, 3)
    vtx = cKDTree(xyz).query(at)[1] if len(at) else np.zeros(0, np.int64)
    curves = {int(t): gmsh.model.getType(1, t) for _, t in gmsh.model.getEntities(1)}
    volumes = [0.0] * len(part_names)
    for v, i in vol_part.items():
        volumes[i] += _volume(gmsh, v, xyz, tris)
    counts = [len(c) for c in tris.values()]
    pv = Preview(xyz, np.concatenate([np.zeros((0, 3), np.int64), *tris.values()]), np.repeat(np.array([*tris], np.int32), counts),
                 np.repeat(np.array([*part_of.values()], np.int32), counts), edges, part_names, faces, "", edge_curve, vtx, vtx_id,
                 curves, volumes)
    pv.presets = suggested(measures(pv))                              # here: a second for an assembly, and the window asks for them
    pv.save(out)
    print(f"preview: {len(faces)} faces, {len(pv.tris)} triangles, {len(part_names)} parts", flush=True)
    return 0


def main(job_path: str) -> int:
    import gmsh
    job = json.loads(open(job_path, encoding="utf-8").read())
    gmsh.initialize(GMSH_ARGV, readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.option.setNumber("General.NumThreads", 1)
        return _tessellate(gmsh, job["geometry"], job["out"])
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
