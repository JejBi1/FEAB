"""Gmsh meshing process: `python -m feab.mesh.worker job.json` writes mesh.npz.

Imports only numpy and gmsh (no OCP: Gmsh carries its own OpenCASCADE). Several volumes are fragmented together,
so touching parts share nodes (conforming assembly mesh).
"""
from __future__ import annotations

import json
import sys

import numpy as np

# Gmsh tet10 -> CalculiX C3D10: Gmsh mid-sides 8 = (2,3), 9 = (1,3); C3D10 8 = (1,3), 9 = (2,3)
GMSH_TO_CCX = np.array([0, 1, 2, 3, 4, 5, 6, 7, 9, 8])
TET_FACES = np.array([[0, 1, 2], [0, 1, 3], [1, 2, 3], [0, 2, 3]])
TET_OPPOSITE = np.array([3, 2, 0, 1])


def _face_keys(tri: np.ndarray, n: int) -> np.ndarray:
    s = np.sort(tri, axis=1).astype(np.int64)
    return (s[:, 0] * n + s[:, 1]) * n + s[:, 2]


def orient(nodes: np.ndarray, tets: np.ndarray, tet_part: np.ndarray, tris: np.ndarray):
    """Orient tri6 faces outward of their first owning element; part on each side (-1 = outside)."""
    n = len(nodes)
    if n >= 2_000_000:
        raise RuntimeError("more than 2 million nodes: face keys would overflow")
    tf = tets[:, TET_FACES].reshape(-1, 3)
    keys = _face_keys(tf, n)
    order = np.argsort(keys, kind="stable")
    sk = keys[order]
    tk = _face_keys(tris[:, :3], n)
    lo = np.searchsorted(sk, tk, side="left")
    hi = np.searchsorted(sk, tk, side="right")
    if np.any(hi == lo):
        raise RuntimeError("a surface triangle does not belong to any tetrahedron")
    first = order[lo]
    tet = first // 4
    opp = tets[tet, TET_OPPOSITE[first % 4]]
    x0, x1, x2 = (nodes[tris[:, i]] for i in range(3))
    nrm = np.cross(x1 - x0, x2 - x0)
    flip = np.einsum("ij,ij->i", nrm, nodes[opp] - x0) > 0
    out = tris.copy()
    out[flip] = tris[flip][:, [0, 2, 1, 5, 4, 3]]
    parts = np.full((len(tris), 2), -1, np.int32)
    parts[:, 0] = tet_part[tet]
    two = (hi - lo) > 1
    parts[two, 1] = tet_part[order[lo[two] + 1] // 4]
    return out, parts


GROWTH = 0.4          # default transition of a refinement: the size grows by 0.4 mm per mm up to the global size


def _transition(item: dict, size: float) -> float:
    t = float(item.get("transition") or 0.0)
    return t if t > 0 else max(size - float(item["size"]), 0.0) / GROWTH


def _surfaces_of_rule(gmsh, rule: dict, vol_part: dict, part_names: list) -> list[int]:
    """Geometry surfaces of a selection rule (the rules of `feab.discrete.resolve_selection`): outer surfaces only; a
    plane or box rule holds for a surface when every node of its surface mesh satisfies it."""
    out = []
    want_faces = set(rule.get("faces") or [])
    want_parts = set(rule.get("parts") or [])
    plane, box = rule.get("plane"), rule.get("box")
    for _, t in gmsh.model.getEntities(2):
        up, _ = gmsh.model.getAdjacencies(2, t)
        vols = [int(v) for v in up if int(v) in vol_part]
        if len(vols) != 1:                                 # an interface between two parts, or a loose face
            continue
        if want_faces and t not in want_faces:
            continue
        if want_parts and part_names[vol_part[vols[0]]] not in want_parts:
            continue
        if plane is not None or box is not None:
            _, xyz, _ = gmsh.model.mesh.getNodes(2, t, includeBoundary=True)
            X = np.asarray(xyz).reshape(-1, 3)
            if not len(X):
                continue
            if plane is not None:
                n = np.asarray(plane["normal"], float)
                n /= np.linalg.norm(n)
                if not (np.abs((X - np.asarray(plane["point"], float)) @ n) <= float(plane.get("tol", 1e-3))).all():
                    continue
            if box is not None:
                lo, hi = np.asarray(box["lo"], float), np.asarray(box["hi"], float)
                if not ((X >= lo) & (X <= hi)).all():
                    continue
        out.append(int(t))
    return out


def refinement_fields(gmsh, s: dict, vol_part: dict, part_names: list) -> dict:
    """Background size field of the local refinements (Gmsh fields Ball, Distance + Threshold, Min). Returns a report
    {sphere count, surfaces per face refinement}; no field is made without refinements (the mesh stays as before)."""
    size = float(s.get("size", 5.0))
    spheres, faces = list(s.get("spheres") or []), list(s.get("face_sizes") or [])
    report: dict = {"spheres": len(spheres), "face_sizes": []}
    if not spheres and not faces:
        return report
    fl = []
    for sp in spheres:
        f = gmsh.model.mesh.field.add("Ball")
        cx, cy, cz = (float(x) for x in sp["center"])
        gmsh.model.mesh.field.setNumber(f, "XCenter", cx)
        gmsh.model.mesh.field.setNumber(f, "YCenter", cy)
        gmsh.model.mesh.field.setNumber(f, "ZCenter", cz)
        gmsh.model.mesh.field.setNumber(f, "Radius", float(sp["radius"]))
        gmsh.model.mesh.field.setNumber(f, "Thickness", _transition(sp, size))
        gmsh.model.mesh.field.setNumber(f, "VIn", float(sp["size"]))
        gmsh.model.mesh.field.setNumber(f, "VOut", size)
        fl.append(f)
    if faces:
        if any(fs["rule"].get("plane") is not None or fs["rule"].get("box") is not None for fs in faces):
            gmsh.model.mesh.generate(2)                    # surface mesh at the global size: nodes to test the rules on
            found = [_surfaces_of_rule(gmsh, fs["rule"], vol_part, part_names) for fs in faces]
            gmsh.model.mesh.clear()
        else:                                              # face numbers and parts alone need no mesh
            found = [_surfaces_of_rule(gmsh, fs["rule"], vol_part, part_names) for fs in faces]
        for fs, surf in zip(faces, found):
            report["face_sizes"].append({"selection": fs["selection"], "surfaces": surf})
            if not surf:
                raise RuntimeError(f"face refinement: the selection {fs['selection']!r} has no geometry face")
            h = float(fs["size"])
            d = gmsh.model.mesh.field.add("Distance")
            gmsh.model.mesh.field.setNumbers(d, "SurfacesList", surf)
            gmsh.model.mesh.field.setNumber(d, "Sampling", 100)
            th = gmsh.model.mesh.field.add("Threshold")
            gmsh.model.mesh.field.setNumber(th, "InField", d)
            gmsh.model.mesh.field.setNumber(th, "SizeMin", h)
            gmsh.model.mesh.field.setNumber(th, "SizeMax", size)
            gmsh.model.mesh.field.setNumber(th, "DistMin", 0.0)
            gmsh.model.mesh.field.setNumber(th, "DistMax", max(_transition(fs, size), 1e-9))
            fl.append(th)
    mn = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(mn, "FieldsList", fl)
    gmsh.model.mesh.field.setAsBackgroundMesh(mn)
    return report


def name_surfaces(gmsh) -> tuple[list, list[str], dict]:
    """Surface parts: fragment the surfaces together (shared edges -> shared nodes); one part per surface name (unnamed
    surface t: 'Part<t>'). Returns the surfaces after the fragmentation, the part names and surface tag -> part index."""
    occ = gmsh.model.occ
    surfs = gmsh.model.getEntities(2)
    names0 = {t: (gmsh.model.getEntityName(2, t) or "").split("/")[-1] for _, t in surfs}
    names = {}
    if len(surfs) > 1:
        _, mp = occ.fragment(surfs, [])
        occ.synchronize()
        for (_, t0), ch in zip(surfs, mp):
            for _, t1 in ch:
                names.setdefault(t1, names0.get(t0) or f"Part{t0}")
    surfs = gmsh.model.getEntities(2)
    part_names: list[str] = []
    surf_part = {}
    for _, t in surfs:
        nm = names.get(t) or names0.get(t) or f"Part{t}"
        if nm not in part_names:
            part_names.append(nm)
        surf_part[t] = part_names.index(nm)
    return surfs, part_names, surf_part


def name_volumes(gmsh, vols: list) -> tuple[list, list[str], dict, dict]:
    """Solid parts: several volumes are fragmented together (touching parts share their faces); every volume becomes a
    part named by its STEP name ('Part<t>' when unnamed, '_2', '_3' for a repeated name). Returns the volumes after the
    fragmentation, the part names, volume tag -> part index and volume tag -> the name before it was numbered."""
    occ = gmsh.model.occ
    names0 = {}
    for d, t in vols:
        nm = gmsh.model.getEntityName(d, t)
        names0[t] = nm.split("/")[-1] if nm else ""
    if len(vols) > 1:
        _, mp = occ.fragment(vols, [])
        occ.synchronize()
        names = {}
        for (d, t0), children in zip(vols, mp):
            for d1, t1 in children:
                names.setdefault(t1, names0.get(t0) or f"Part{t0}")
    else:
        names = {vols[0][1]: names0.get(vols[0][1]) or f"Part{vols[0][1]}"}
    vols = gmsh.model.getEntities(3)
    part_names, vol_part, vol_base = [], {}, {}
    for _, t in vols:
        nm = names.get(t) or f"Part{t}"
        base, k = nm, 2
        while nm in part_names:
            nm, k = f"{base}_{k}", k + 1
        vol_part[t] = len(part_names)
        vol_base[t] = base                                # the name of the part before its volumes were numbered
        part_names.append(nm)
    return vols, part_names, vol_part, vol_base


def import_geometry(gmsh, g: dict) -> None:
    """The geometry of a job in the Gmsh model (a STEP file, all dimensions: faces beside solids are refused by the caller)."""
    occ = gmsh.model.occ
    if g["kind"] == "step":
        occ.importShapes(g["path"], highestDimOnly=False)
    else:
        for b in g["boxes"]:
            occ.addBox(*b)
    occ.synchronize()


def shell_mesh(gmsh, s: dict, out: str) -> int:
    """Surface parts only: fragment the surfaces together (shared edges -> shared nodes), mesh in 2D with tri6, one part
    per surface name (unnamed surface t: 'Part<t>'); no tet10. tri_face = surface, tri_parts = (part, -1)."""
    surfs, part_names, surf_part = name_surfaces(gmsh)
    if s.get("face_sizes"):
        print("face refinements (face_sizes) belong to solids; use spheres or part_sizes for shells", flush=True)
        return 2
    gmsh.option.setNumber("Mesh.MeshSizeMax", float(s.get("size", 5.0)))
    if s.get("min_size"):
        gmsh.option.setNumber("Mesh.MeshSizeMin", float(s["min_size"]))
    gmsh.option.setNumber("Mesh.ElementOrder", 2)
    gmsh.option.setNumber("Mesh.SecondOrderLinear", 0)
    for part, h in (s.get("part_sizes") or {}).items():
        ts = [(2, t) for t, i in surf_part.items() if part_names[i] == part]
        if ts:
            gmsh.model.mesh.setSize(gmsh.model.getBoundary(ts, recursive=True), float(h))
    refine = refinement_fields(gmsh, {**s, "face_sizes": []}, {}, part_names)
    gmsh.model.mesh.generate(2)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    tris, tri_face = [], []
    for _, t in surfs:
        types, _, conn = gmsh.model.mesh.getElements(2, t)
        for ty, c in zip(types, conn):
            if ty != 9:
                print(f"unexpected element type {ty} on surface {t}", flush=True)
                return 3
            tris.append(c.reshape(-1, 6))
            tri_face.append(np.full(len(tris[-1]), t, np.int32))
    tris, tri_face = np.concatenate(tris), np.concatenate(tri_face)
    lut = np.full(int(tags.max()) + 1, -1, np.int64)
    lut[tags.astype(np.int64)] = np.arange(len(tags))
    used = np.unique(tris)
    new = np.full(int(tags.max()) + 1, -1, np.int64)
    new[used] = np.arange(len(used))
    tri_parts = np.full((len(tris), 2), -1, np.int32)
    tri_parts[:, 0] = [surf_part[int(t)] for t in tri_face]
    np.savez(out, nodes=xyz.reshape(-1, 3)[lut[used]], tets=np.zeros((0, 10), np.int32), tet_part=np.zeros(0, np.int32),
             tris=new[tris].astype(np.int32), tri_face=tri_face, tri_parts=tri_parts,
             meta=np.array(json.dumps({"parts": part_names, "refinement": refine})))
    print(f"mesh: {len(used)} nodes, {len(tris)} tri6 shell elements, {len(part_names)} parts", flush=True)
    return 0


def main(job_path: str) -> int:
    import gmsh

    job = json.loads(open(job_path, encoding="utf-8").read())
    g, s = job["geometry"], job["settings"]
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.option.setNumber("General.NumThreads", 1)       # one thread = the same mesh every time
        gmsh.model.add("feab")
        import_geometry(gmsh, g)
        vols = gmsh.model.getEntities(3)
        loose = [e for e in gmsh.model.getEntities(2) if not len(gmsh.model.getAdjacencies(*e)[0])]
        if vols and loose:
            print("the geometry mixes solids and surface parts (faces without a solid, shells): one project meshes either "
                  "solids (tet10) or shells (tri6); put them in separate projects", flush=True)
            return 2
        if loose:
            return shell_mesh(gmsh, s, job["out"])
        if not vols:
            print("no solid in the geometry", flush=True)
            return 2
        vols, part_names, vol_part, vol_base = name_volumes(gmsh, vols)

        size = float(s.get("size", 5.0))
        gmsh.option.setNumber("Mesh.MeshSizeMax", size)
        if s.get("min_size"):
            gmsh.option.setNumber("Mesh.MeshSizeMin", float(s["min_size"]))
        gmsh.option.setNumber("Mesh.ElementOrder", 2)
        gmsh.option.setNumber("Mesh.SecondOrderLinear", 0)
        gmsh.option.setNumber("Mesh.HighOrderOptimize", 0)
        gmsh.option.setNumber("Mesh.Algorithm3D", int(s.get("algorithm", 10)))
        for part, h in (s.get("part_sizes") or {}).items():   # a part cut into several volumes (Part, Part_2, ...) by the
            ts = [(3, t) for t, i in vol_part.items() if part in (part_names[i], vol_base[t])]    # fragmentation: all of them
            if ts:                                            # combined=False: the common face of two volumes keeps its points
                gmsh.model.mesh.setSize(gmsh.model.getBoundary(ts, combined=False, recursive=True), float(h))
        refine = refinement_fields(gmsh, s, vol_part, part_names)
        try:
            gmsh.model.mesh.generate(3)
        except Exception as e:                                # HXT can fail on difficult shapes: Delaunay as the fallback
            print(f"3D algorithm {s.get('algorithm', 10)} failed ({e}); Delaunay", flush=True)
            gmsh.model.mesh.clear()
            gmsh.option.setNumber("Mesh.Algorithm3D", 1)
            gmsh.model.mesh.generate(3)

        tags, xyz, _ = gmsh.model.mesh.getNodes()
        xyz = xyz.reshape(-1, 3)
        tets, tet_part = [], []
        for _, t in vols:
            types, _, conn = gmsh.model.mesh.getElements(3, t)
            for ty, c in zip(types, conn):
                if ty != 11:
                    print(f"unexpected element type {ty} in volume {t}", flush=True)
                    return 3
                c = c.reshape(-1, 10)
                tets.append(c)
                tet_part.append(np.full(len(c), vol_part[t], np.int32))
        tets = np.concatenate(tets)[:, GMSH_TO_CCX]
        tet_part = np.concatenate(tet_part)
        if s.get("parts"):                                    # only these parts: the others are meshed and dropped
            want = set(s["parts"])
            keep_p = [i for i, nm in enumerate(part_names) if nm in want
                      or any(vol_base[t] in want for t, j in vol_part.items() if j == i)]
            if not keep_p:
                print(f"none of the parts {sorted(want)} is in the geometry (parts: {', '.join(part_names)})", flush=True)
                return 2
            sel = np.isin(tet_part, keep_p)
            remap = np.full(len(part_names), -1, np.int32)
            remap[keep_p] = np.arange(len(keep_p))
            tets, tet_part = tets[sel], remap[tet_part[sel]]
            part_names = [part_names[i] for i in keep_p]
        tris, tri_face = [], []
        for _, t in gmsh.model.getEntities(2):
            types, _, conn = gmsh.model.mesh.getElements(2, t)
            for ty, c in zip(types, conn):
                if ty == 9:
                    c = c.reshape(-1, 6)
                    tris.append(c)
                    tri_face.append(np.full(len(c), t, np.int32))
        tris = np.concatenate(tris) if tris else np.zeros((0, 6), np.int64)
        tri_face = np.concatenate(tri_face) if tri_face else np.zeros(0, np.int32)
        edges, edge_id, vtx, vtx_id = curves_and_points(gmsh)

        used = np.unique(tets)
        lut = np.full(int(tags.max()) + 1, -1, np.int64)
        lut[tags.astype(np.int64)] = np.arange(len(tags))
        coord = xyz[lut[used]]
        new = np.full(int(tags.max()) + 1, -1, np.int64)
        new[used] = np.arange(len(used))
        tets = new[tets]
        tris = new[tris]
        if (tris < 0).any():
            keep = (tris >= 0).all(axis=1)
            tris, tri_face = tris[keep], tri_face[keep]
        if s.get("parts") and len(tris):                      # faces of the dropped parts whose nodes stay
            known = np.isin(_face_keys(tris[:, :3], len(coord)), _face_keys(tets[:, TET_FACES].reshape(-1, 3), len(coord)))
            tris, tri_face = tris[known], tri_face[known]
        tris, tri_parts = orient(coord, tets, tet_part, tris)
        edges, vtx = new[edges], new[vtx]
        keep = (edges >= 0).all(axis=1)
        edges, edge_id = edges[keep], edge_id[keep]
        keep = vtx >= 0
        vtx, vtx_id = vtx[keep], vtx_id[keep]
        np.savez(job["out"], nodes=coord, tets=tets.astype(np.int32), tet_part=tet_part, tris=tris.astype(np.int32),
                 tri_face=tri_face, tri_parts=tri_parts, edges=edges.astype(np.int32), edge_id=edge_id,
                 vertex_node=vtx.astype(np.int32), vertex_id=vtx_id,
                 meta=np.array(json.dumps({"parts": part_names, "refinement": refine})))
        print(f"mesh: {len(coord)} nodes, {len(tets)} tet10, {len(part_names)} parts", flush=True)
        return 0
    finally:
        gmsh.finalize()


def curves_and_points(gmsh) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """(line3 elements (k, 3) as Gmsh node tags: end, end, middle; their curve numbers (k,); the node tag of every geometry
    point (p,); the point numbers (p,)): the edges and vertices that edge and point selections refer to."""
    edges, edge_id = [], []
    for _, t in gmsh.model.getEntities(1):
        types, _, conn = gmsh.model.mesh.getElements(1, t)
        for ty, c in zip(types, conn):
            if ty == 8:                                       # 3-node second-order line
                c = c.reshape(-1, 3)
                edges.append(c)
                edge_id.append(np.full(len(c), t, np.int32))
    vtx, vtx_id = [], []
    for _, t in gmsh.model.getEntities(0):
        types, _, conn = gmsh.model.mesh.getElements(0, t)
        for ty, c in zip(types, conn):
            if ty == 15 and len(c):
                vtx.append(int(c[0]))
                vtx_id.append(t)
    return (np.concatenate(edges).astype(np.int64) if edges else np.zeros((0, 3), np.int64),
            np.concatenate(edge_id) if edge_id else np.zeros(0, np.int32),
            np.asarray(vtx, np.int64), np.asarray(vtx_id, np.int32))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
