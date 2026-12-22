"""Surface preview of the geometry: the faces of a STEP file (or boxes) tessellated WITHOUT meshing the volume, with a table
of the faces (id, area, centroid, normal, surface type, parts). The face ids are the geometry face numbers of the meshing
(`Mesh.tri_face`): the same Gmsh import and the same fragmentation of touching parts run in both, so a face picked in the
preview is the face of the later mesh.

Like the mesher it runs in a child process (`python -m feab.mesh.preview job.json`, Gmsh never lives in the session) and
is cached by the hash of the STEP file under the work folder of the session.
"""
from __future__ import annotations

import dataclasses as dc
import json
import sys
from pathlib import Path

import numpy as np

from feab.mesh import child_failed, mesh_key, resolved_geometry, run_child

VERSION = 2             # part of the cache key: a change of the tessellation or of the face table makes a new preview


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

    def save(self, folder: Path) -> None:
        folder.mkdir(parents=True, exist_ok=True)
        np.savez(folder / "preview.npz", nodes=self.nodes, tris=self.tris.astype(np.int32), tri_face=self.tri_face,
                 tri_part=self.tri_part, edges=self.edges.astype(np.int32), edge_curve=self.edge_curve,
                 vertex_node=self.vertex_node.astype(np.int32), vertex_id=self.vertex_id)
        (folder / "faces.json").write_text(json.dumps({"parts": self.part_names, "faces": self.faces, "key": self.key}),
                                           encoding="utf-8")

    @classmethod
    def load(cls, folder: Path) -> "Preview":
        meta = json.loads((folder / "faces.json").read_text(encoding="utf-8"))
        with np.load(folder / "preview.npz", allow_pickle=False) as z:
            return cls(z["nodes"].astype(np.float64), z["tris"].astype(np.int64), z["tri_face"].astype(np.int32),
                       z["tri_part"].astype(np.int32), z["edges"].astype(np.int64), list(meta["parts"]), list(meta["faces"]),
                       meta.get("key", ""), *(z[k] if k in z else None for k in ("edge_curve", "vertex_node", "vertex_id")))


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


def preview_key(geometry: dict, base: Path) -> str:
    """Hash of the geometry (the content of a STEP file included): the preview is made again when it changes."""
    return mesh_key(geometry, {"preview": VERSION}, base)


def faces_key(geometry: dict, base: Path) -> str:
    """`Project.faces_key` of a geometry: the version of the face table and its hash."""
    return f"{VERSION}:{preview_key(geometry, base)}"


def changed_in_place(noted: str, geometry: dict, base: Path) -> bool:
    """The file of the geometry is not the one the face numbers were taken from (`noted` = `Project.faces_key`)."""
    return noted.startswith(f"{VERSION}:") and noted != faces_key(geometry, base)


_MEMORY: dict[str, Preview] = {}                 # key -> preview, the last few used (a preview is small, reading it is not free)


def _remember(key: str, pv: Preview) -> Preview:
    pv.key = key
    while len(_MEMORY) >= 4:
        _MEMORY.pop(next(iter(_MEMORY)))
    _MEMORY[key] = pv
    return pv


def cached_preview(geometry: dict, base: Path, workdir: Path) -> Preview | None:
    """The preview of a geometry when it is in the cache (memory, then `workdir/preview_<key>`), else None: no child process."""
    return preview_by_key(preview_key(geometry, base), workdir)


def preview_by_key(key: str, workdir: Path) -> Preview | None:
    """The cached preview of a key (`preview_key`), also of a file that no longer has that content."""
    hit = _MEMORY.get(key)
    if hit is not None:
        return hit
    folder = workdir / f"preview_{key}"
    if (folder / "faces.json").is_file() and (folder / "preview.npz").is_file():
        try:
            return _remember(key, Preview.load(folder))
        except (OSError, ValueError, KeyError):
            return None
    return None


def make_preview(geometry: dict, base: Path, workdir: Path, cancel=None) -> Preview:
    """The preview of a geometry: from the cache or made in a child process. `base` = folder of the project file (relative
    STEP paths); `cancel` as in `feab.mesh.generate`."""
    pv = cached_preview(geometry, base, workdir)
    if pv is None:
        key = preview_key(geometry, base)
        folder = Path(workdir).resolve() / f"preview_{key}"  # the child works there (`run_child`): its paths are absolute
        g = resolved_geometry(geometry, base)
        folder.mkdir(parents=True, exist_ok=True)
        out = folder / "preview.npz"
        out.unlink(missing_ok=True)
        job = folder / "preview_job.json"
        job.write_text(json.dumps({"geometry": g, "out": str(out), "faces": str(folder / "faces.json")}), encoding="utf-8")
        rc = run_child("feab.mesh.preview", job, folder, folder / "preview.log", cancel, "preview cancelled")
        if rc != 0 or not out.is_file():
            raise child_failed(folder / "preview.log", rc, "geometry preview")
        pv = _remember(key, Preview.load(folder))
        pv.save(folder)
    return pv


# ------------------------------------------------------------------------------------------------ the child process

def _area_centroid(xyz: np.ndarray, tris: np.ndarray) -> tuple[list[float], float]:
    """Centroid and area of a triangulated face."""
    p = xyz[tris]
    a = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    if not a.sum():
        return [0.0, 0.0, 0.0], 0.0
    return list((a[:, None] * p.mean(axis=1)).sum(axis=0) / a.sum()), float(a.sum())


def _tessellate(gmsh, g: dict, out: str, faces_path: str) -> int:
    from feab.mesh.worker import fragment_mixed, import_geometry, name_surfaces, name_volumes
    gmsh.model.add("feab")
    import_geometry(gmsh, g)
    vols = gmsh.model.getEntities(3)
    loose = [e for e in gmsh.model.getEntities(2) if not len(gmsh.model.getAdjacencies(*e)[0])]
    if vols and loose:                                              # solids with shells: as the mesher cuts and names them
        shell_names = fragment_mixed(gmsh, vols, loose)
        vols, part_names, vol_part, _ = name_volumes(gmsh, gmsh.model.getEntities(3), fragment=False)
        surf_part = {}
        for _, t in gmsh.model.getEntities(2):
            if not len(gmsh.model.getAdjacencies(2, t)[0]):
                nm = shell_names.get(t) or f"Shell{t}"
                if nm not in part_names:
                    part_names.append(nm)
                surf_part[t] = part_names.index(nm)
    elif loose:                                                       # surface parts: the same naming as the shell mesh
        _, part_names, surf_part = name_surfaces(gmsh)
        vol_part: dict = {}
    elif vols:
        vols, part_names, vol_part, _ = name_volumes(gmsh, vols)
        surf_part = {}
    else:
        print("no solid and no surface in the geometry", flush=True)
        return 2
    lo, hi = np.array([1e300] * 3), np.array([-1e300] * 3)
    for d, t in gmsh.model.getEntities(2):
        b = gmsh.model.getBoundingBox(d, t)
        lo, hi = np.minimum(lo, b[:3]), np.maximum(hi, b[3:])
    diag = float(np.linalg.norm(hi - lo)) or 1.0
    gmsh.option.setNumber("Mesh.MeshSizeMax", diag / 8)
    gmsh.option.setNumber("Mesh.MeshSizeMin", diag / 400)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 24)          # elements per full circle: round faces look round
    gmsh.option.setNumber("Mesh.ElementOrder", 1)
    gmsh.model.mesh.generate(2)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    lut = np.full(int(tags.max()) + 1, -1, np.int64)
    lut[tags.astype(np.int64)] = np.arange(len(tags))
    xyz = xyz.reshape(-1, 3)

    tris, tri_face, tri_part, faces = [], [], [], []
    for _, t in gmsh.model.getEntities(2):
        types, _, conn = gmsh.model.mesh.getElements(2, t)
        mine = [lut[np.asarray(c, np.int64)].reshape(-1, 3) for ty, c in zip(types, conn) if ty == 2]
        tris += mine
        n_t = sum(len(c) for c in mine)
        up, _ = gmsh.model.getAdjacencies(2, t)
        owners = [int(v) for v in up if int(v) in vol_part]
        pidx = [vol_part[v] for v in owners] if owners else ([surf_part[t]] if t in surf_part else [])
        tri_face.append(np.full(n_t, t, np.int32))
        tri_part.append(np.full(n_t, pidx[0] if pidx else -1, np.int32))
        try:                                                         # the exact values of a CAD face
            c, area = gmsh.model.occ.getCenterOfMass(2, t), float(gmsh.model.occ.getMass(2, t))
        except Exception:                                            # noqa: BLE001 - a face made from a mesh: its triangles
            c, area = _area_centroid(xyz, np.concatenate(mine) if mine else np.zeros((0, 3), np.int64))
        try:
            _, par = gmsh.model.getClosestPoint(2, t, list(c))
            nrm = [float(x) for x in gmsh.model.getNormal(t, par)[:3]]
        except Exception:                                            # noqa: BLE001 - a face without a usable parametrization
            nrm = [0.0, 0.0, 0.0]
        faces.append({"id": int(t), "area": area, "centroid": [float(x) for x in c],
                      "normal": nrm, "type": gmsh.model.getType(2, t), "parts": sorted({part_names[i] for i in pidx}),
                      "outer": len(owners) < 2})
    edges, edge_curve = [], []
    for _, t in gmsh.model.getEntities(1):
        types, _, conn = gmsh.model.mesh.getElements(1, t)
        for ty, c in zip(types, conn):
            if ty == 1:
                edges.append(lut[np.asarray(c, np.int64)].reshape(-1, 2))
                edge_curve.append(np.full(len(edges[-1]), t, np.int32))
    vtx, vtx_id = [], []
    for _, t in gmsh.model.getEntities(0):                       # the geometry points (the numbers of point selections)
        types, _, conn = gmsh.model.mesh.getElements(0, t)
        for ty, c in zip(types, conn):
            if ty == 15 and len(c):
                vtx.append(int(lut[int(c[0])]))
                vtx_id.append(t)
    tris = np.concatenate(tris) if tris else np.zeros((0, 3), np.int64)
    edges = np.concatenate(edges) if edges else np.zeros((0, 2), np.int64)
    np.savez(out, nodes=xyz, tris=tris.astype(np.int32), tri_face=np.concatenate(tri_face) if tri_face else np.zeros(0, np.int32),
             tri_part=np.concatenate(tri_part) if tri_part else np.zeros(0, np.int32), edges=edges.astype(np.int32),
             edge_curve=np.concatenate(edge_curve) if edge_curve else np.zeros(0, np.int32),
             vertex_node=np.asarray(vtx, np.int32), vertex_id=np.asarray(vtx_id, np.int32))
    Path(faces_path).write_text(json.dumps({"parts": part_names, "faces": faces}), encoding="utf-8")
    print(f"preview: {len(faces)} faces, {len(tris)} triangles, {len(part_names)} parts", flush=True)
    return 0


def main(job_path: str) -> int:
    import gmsh
    job = json.loads(open(job_path, encoding="utf-8").read())
    from feab.mesh import GMSH_ARGV
    gmsh.initialize(GMSH_ARGV, readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.option.setNumber("General.NumThreads", 1)
        return _tessellate(gmsh, job["geometry"], job["out"], job["faces"])
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
