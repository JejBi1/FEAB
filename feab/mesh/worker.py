"""Gmsh meshing process: `python -m feab.mesh.worker job.json` writes mesh.npz.

Imports only numpy, gmsh (no OCP: Gmsh carries its own OpenCASCADE) and the numpy rules of `feab.mesh.rules`. Several volumes are fragmented together,
so touching parts share nodes (conforming assembly mesh). A geometry of solids and faces without a solid (shells) is a
mixed mesh: the volumes and the loose faces are fragmented together (a shell edge on a solid face is imprinted into it:
shared nodes), the solids get tet10, the loose faces tri6 shell elements; the shell parts follow the solid parts in
`parts` and have no tet10 (tri_parts = (shell part, -1)).

Setting element = "hex20": structured meshing (`structure`): every volume needs 6 four-sided faces (hex20) or 2 three-sided
and 3 four-sided faces (wedge15); the mesh has `cells` (hex20, wedge15 padded with -1) and `quads` (quad8 faces, the tri6
ends of the wedges padded with -1) instead of tets and tris (`hex_mesh`).
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

from feab.mesh.rules import satisfies

# Gmsh tet10 -> CalculiX C3D10: Gmsh mid-sides 8 = (2,3), 9 = (1,3); C3D10 8 = (1,3), 9 = (2,3)
GMSH_TO_CCX = np.array([0, 1, 2, 3, 4, 5, 6, 7, 9, 8])
TET_FACES = np.array([[0, 1, 2], [0, 1, 3], [1, 2, 3], [0, 2, 3]])
TET_OPPOSITE = np.array([3, 2, 0, 1])
# Gmsh hex20 / prism15 -> CalculiX C3D20 / C3D15 (corners equal; the mid-side nodes in another order)
GMSH_TO_CCX_HEX = np.array([0, 1, 2, 3, 4, 5, 6, 7, 8, 11, 13, 9, 16, 18, 19, 17, 10, 12, 14, 15])
GMSH_TO_CCX_WEDGE = np.array([0, 1, 2, 3, 4, 5, 6, 9, 7, 12, 14, 13, 8, 10, 11])
HEX_FACES = np.array([[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]])
WEDGE_FACES = [[0, 2, 1], [3, 4, 5], [0, 1, 4, 3], [1, 2, 5, 4], [2, 0, 3, 5]]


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
    plane, box or sphere rule holds for a surface when every node of its surface mesh satisfies it (`feab.mesh.rules`)."""
    out = []
    want_faces = set(rule.get("faces") or [])
    want_parts = set(rule.get("parts") or [])
    geo = (rule.get("plane"), rule.get("box"), rule.get("sphere"))
    for _, t in gmsh.model.getEntities(2):
        up, _ = gmsh.model.getAdjacencies(2, t)
        vols = [int(v) for v in up if int(v) in vol_part]
        if len(vols) != 1:                                 # an interface between two parts, or a loose face
            continue
        if want_faces and t not in want_faces:
            continue
        if want_parts and part_names[vol_part[vols[0]]] not in want_parts:
            continue
        if any(r is not None for r in geo):
            _, xyz, _ = gmsh.model.mesh.getNodes(2, t, includeBoundary=True)
            X = np.asarray(xyz).reshape(-1, 3)
            if not len(X) or not satisfies(X, *geo).all():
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
        if any(fs["rule"].get(k) is not None for fs in faces for k in ("plane", "box", "sphere")):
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


def imprint_curves(gmsh, imprints: list[dict]) -> bool:
    """Embed the curves of the imprints in their faces (the surface mesh follows them, no face is split, so the face
    numbers stay). A circle: about the face normal at its centre; a rectangle: four lines lo -> hi in the plane of the
    two coordinates that differ. True = an error (printed)."""
    faces = {t for _, t in gmsh.model.getEntities(2)}
    made = []
    for im in imprints:
        f = int(im["face"])
        if f not in faces:
            print(f"imprint: no face {f} in the geometry", flush=True)
            return True
        if im["shape"] == "circle":
            c = [float(v) for v in im["center"]]
            uv = gmsh.model.getParametrization(2, f, c)
            n = [float(v) for v in gmsh.model.getNormal(f, uv)]
            made.append((f, [gmsh.model.occ.addCircle(*c, float(im["radius"]), zAxis=n)]))
        else:
            lo, hi = [float(v) for v in im["lo"]], [float(v) for v in im["hi"]]
            a, b = [i for i in range(3) if lo[i] != hi[i]]
            corners = []
            for ua, ub in ((lo[a], lo[b]), (hi[a], lo[b]), (hi[a], hi[b]), (lo[a], hi[b])):
                p = list(lo)
                p[a], p[b] = ua, ub
                corners.append(gmsh.model.occ.addPoint(*p))
            made.append((f, [gmsh.model.occ.addLine(corners[i], corners[(i + 1) % 4]) for i in range(4)]))
    gmsh.model.occ.synchronize()
    for f, curves in made:
        gmsh.model.mesh.embed(1, curves, 2, f)
    return False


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


def name_volumes(gmsh, vols: list, fragment: bool = True) -> tuple[list, list[str], dict, dict]:
    """Solid parts: several volumes are fragmented together (touching parts share their faces); every volume becomes a
    part named by its STEP name ('Part<t>' when unnamed, '_2', '_3' for a repeated name). Returns the volumes after the
    fragmentation, the part names, volume tag -> part index and volume tag -> the name before it was numbered."""
    occ = gmsh.model.occ
    names0 = {}
    for d, t in vols:
        nm = gmsh.model.getEntityName(d, t)
        names0[t] = nm.split("/")[-1] if nm else ""
    if len(vols) > 1 and fragment:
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


def fragment_mixed(gmsh, vols: list, loose: list) -> dict:
    """Fragment the volumes and the loose faces together (touching parts share nodes, a shell edge on a solid face is
    imprinted into the face); returns the name of every loose face after the fragmentation (surface tag -> STEP name,
    'Shell<t>' when unnamed). The volumes keep their STEP names (`name_volumes` reads them again)."""
    occ = gmsh.model.occ
    names0 = {t: (gmsh.model.getEntityName(2, t) or "").split("/")[-1] for _, t in loose}
    vnames = {t: gmsh.model.getEntityName(3, t) for _, t in vols}
    _, mp = occ.fragment(list(vols) + list(loose), [])
    occ.synchronize()
    out = {}
    for (d, t0), ch in zip(list(vols) + list(loose), mp):
        for d1, t1 in ch:
            if d == 3 and d1 == 3 and vnames.get(t0):
                gmsh.model.setEntityName(3, t1, vnames[t0])
            if d == 2 and d1 == 2:
                out.setdefault(t1, names0.get(t0) or f"Shell{t0}")
    return out


def structure(gmsh, size: float, part_sizes: dict, vol_part: dict, vol_base: dict, part_names: list) -> list[int]:
    """Transfinite constraints for a structured mesh of every volume: 6 four-sided faces -> hexahedra, 2 three-sided and 3
    four-sided faces -> wedges. Opposite curves of a four-sided face, and the two curves at the collapsed corner of a
    triangle, get the same number of nodes (the largest that the element size of the curve asks for). Returns the
    volumes that cannot be structured (nothing is set then)."""
    m = gmsh.model
    vols = [t for _, t in m.getEntities(3)]
    faces = {v: [abs(t) for _, t in m.getBoundary([(3, v)], oriented=False, combined=False)] for v in vols}
    loops = {s: [abs(t) for _, t in m.getBoundary([(2, s)], oriented=False, combined=False)] for _, s in m.getEntities(2)}
    ends = {c: [abs(t) for _, t in m.getBoundary([(1, c)], oriented=False)] for _, c in m.getEntities(1)}
    bad = [v for v in vols if sorted(len(loops[f]) for f in faces[v]) not in ([4] * 6, [3, 3, 4, 4, 4])]
    if bad:
        return bad
    group = {c: c for c in ends}                              # union-find: curves with the same number of nodes

    def find(c):
        while group[c] != c:
            group[c] = c = group[group[c]]
        return c
    for cs in loops.values():
        if len(cs) == 4:
            for a in cs:
                for b in cs:
                    if not set(ends[a]) & set(ends[b]):
                        group[find(a)] = find(b)
    corner, prism = {}, {}                                  # triangle -> its collapsed corner; wedge volume -> 6 corners
    for v in vols:
        tri = [f for f in faces[v] if len(loops[f]) == 3]
        if not tri:
            continue
        a, b = tri
        pa = {p for c in loops[a] for p in ends[c]}
        up = {}                                             # corner of a -> the corner of b on its side curve
        for c in {c for f in faces[v] for c in loops[f]} - set(loops[a]) - set(loops[b]):
            p, q = ends[c]
            up[p if p in pa else q] = q if p in pa else p
        if a in corner:
            p0 = corner[a]
        elif b in corner:
            p0 = next(p for p in pa if up[p] == corner[b])
        else:
            p0 = min(pa)
        corner[a], corner[b] = p0, up[p0]
        rest = sorted(pa - {p0})
        prism[v] = [p0, *rest, up[p0], *(up[p] for p in rest)]
        for f, c0 in ((a, p0), (b, up[p0])):
            c1, c2 = [c for c in loops[f] if c0 in ends[c]]
            group[find(c1)] = find(c2)
    h = {}                                                  # element size of every curve: the smallest of its volumes
    for v in vols:
        hv = min([float(part_sizes[k]) for k in (part_names[vol_part[v]], vol_base[v]) if k in part_sizes] or [size])
        for f in faces[v]:
            for c in loops[f]:
                h[c] = min(h.get(c, hv), hv)
    count: dict[int, int] = {}
    for c in ends:
        n = max(2, int(np.ceil(m.occ.getMass(1, c) / h.get(c, size) - 1e-9)) + 1)
        count[find(c)] = max(count.get(find(c), 2), n)
    for c in ends:
        m.mesh.setTransfiniteCurve(c, count[find(c)])
    for f, cs in loops.items():
        if len(cs) == 4:
            m.mesh.setTransfiniteSurface(f)
            m.mesh.setRecombine(2, f)
        elif f in corner:
            m.mesh.setTransfiniteSurface(f, cornerTags=[corner[f], *sorted({p for c in cs for p in ends[c]} - {corner[f]})])
    for v in vols:
        m.mesh.setTransfiniteVolume(v, cornerTags=prism.get(v, []))
    return []


def _corner_key(faces: np.ndarray) -> np.ndarray:
    """(k, 3) the three smallest corner nodes of quad8 / padded tri6 faces: one key per face of a hex mesh."""
    return np.where((faces[:, 7] >= 0)[:, None], np.sort(faces[:, :4], axis=1)[:, :3], np.sort(faces[:, :3], axis=1))


def orient_cells(nodes: np.ndarray, cells: np.ndarray, cell_part: np.ndarray, faces: np.ndarray):
    """Orient quad8 / tri6 faces (tri6 padded with -1) outward of their first owning hex20 / wedge15; part on each side."""
    n = len(nodes)
    if n >= 2_000_000:
        raise RuntimeError("more than 2 million nodes: face keys would overflow")
    wedge = cells[:, 15] < 0
    ef, owner = [], []
    for rows, flist in ((np.nonzero(~wedge)[0], HEX_FACES), (np.nonzero(wedge)[0], WEDGE_FACES)):
        for f in flist:
            ef.append(np.sort(cells[rows][:, f], axis=1)[:, :3])
            owner.append(rows)
    keys = _face_keys(np.concatenate(ef), n)
    owner = np.concatenate(owner)
    order = np.argsort(keys, kind="stable")
    sk = keys[order]
    quad = faces[:, 7] >= 0
    corners = np.where(quad[:, None], faces[:, :4], faces[:, [0, 1, 2, 2]])
    fk = _face_keys(_corner_key(faces), n)
    lo, hi = np.searchsorted(sk, fk, "left"), np.searchsorted(sk, fk, "right")
    if np.any(hi == lo):
        raise RuntimeError("a surface face does not belong to any element")
    el = owner[order[lo]]
    x = nodes[corners]
    nrm = np.where(quad[:, None], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 1]), np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]))
    cen = np.where(wedge[el, None], nodes[cells[el, :6]].mean(axis=1), nodes[cells[el, :8]].mean(axis=1))
    flip = np.einsum("ij,ij->i", nrm, cen - x[:, 0]) > 0
    out = faces.copy()
    out[flip & quad] = faces[flip & quad][:, [0, 3, 2, 1, 7, 6, 5, 4]]
    out[flip & ~quad] = faces[flip & ~quad][:, [0, 2, 1, 5, 4, 3, 6, 7]]
    parts = np.full((len(faces), 2), -1, np.int32)
    parts[:, 0] = cell_part[el]
    two = (hi - lo) > 1
    parts[two, 1] = cell_part[owner[order[lo[two] + 1]]]
    return out, parts


def hex_mesh(gmsh, s: dict, out: str, vols: list, part_names: list, vol_part: dict, vol_base: dict) -> int:
    """Structured hex20 / wedge15 mesh of the volumes (`structure`), written like the tet10 mesh with `cells` and
    `quads` in place of `tets` and `tris`."""
    for key, what in (("spheres", "refinement spheres"), ("face_sizes", "face refinements"), ("imprints", "imprints")):
        if s.get(key):
            print(f"a hex20 mesh is structured: {what} are not used; remove them or use element tet10", flush=True)
            return 2
    size = float(s.get("size", 5.0))
    bad = structure(gmsh, size, s.get("part_sizes") or {}, vol_part, vol_base, part_names)
    if bad:
        names = ", ".join(f"volume {v} (part {part_names[vol_part[v]]})" for v in bad)
        print(f"hex20 cannot structure {names}: every volume needs 6 four-sided faces (hexahedra) or 2 three-sided and 3 "
              "four-sided faces (wedges); split the part into such blocks or use element tet10", flush=True)
        return 2
    gmsh.option.setNumber("Mesh.ElementOrder", 2)
    gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1)
    gmsh.option.setNumber("Mesh.SecondOrderLinear", 1 if s.get("second_order_linear") else 0)
    gmsh.model.mesh.generate(3)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    cells, cell_part = [], []
    for _, t in vols:
        for ty, c in zip(*gmsh.model.mesh.getElements(3, t)[::2]):
            if ty == 17:
                c = c.reshape(-1, 20)[:, GMSH_TO_CCX_HEX]
            elif ty == 18:
                c = np.hstack([c.reshape(-1, 15)[:, GMSH_TO_CCX_WEDGE], np.full((len(c) // 15, 5), -1)])
            else:
                print(f"hex20: volume {t} (part {part_names[vol_part[t]]}) got element type {ty}, not hexahedra or wedges; "
                      "split the part into blocks or use element tet10", flush=True)
                return 2
            cells.append(c.astype(np.int64))
            cell_part.append(np.full(len(c), vol_part[t], np.int32))
    cells, cell_part = np.concatenate(cells), np.concatenate(cell_part)
    faces, face_id = [], []
    for _, t in gmsh.model.getEntities(2):
        for ty, c in zip(*gmsh.model.mesh.getElements(2, t)[::2]):
            c = c.reshape(-1, 8) if ty == 16 else np.hstack([c.reshape(-1, 6), np.full((len(c) // 6, 2), -1)])
            faces.append(c.astype(np.int64))
            face_id.append(np.full(len(c), t, np.int32))
    faces, face_id = np.concatenate(faces), np.concatenate(face_id)
    want, skip = set(s.get("parts") or []), set(s.get("ignore_parts") or [])
    if want or skip:                                      # only these parts / not the ignored ones
        def named(i, names):
            return part_names[i] in names or any(vol_base[t] in names for t, j in vol_part.items() if j == i)
        keep_p = [i for i in range(len(part_names)) if (not want or named(i, want)) and not named(i, skip)]
        if not keep_p:
            print(f"no part left to mesh (parts {sorted(want) or 'all'}, ignored {sorted(skip)}; geometry: "
                  f"{', '.join(part_names)})", flush=True)
            return 2
        remap = np.full(len(part_names), -1, np.int32)
        remap[keep_p] = np.arange(len(keep_p))
        sel = np.isin(cell_part, keep_p)
        cells, cell_part, part_names = cells[sel], remap[cell_part[sel]], [part_names[i] for i in keep_p]
    edges, edge_id, vtx, vtx_id = curves_and_points(gmsh)
    used = np.unique(cells[cells >= 0])
    lut = np.full(int(tags.max()) + 1, -1, np.int64)
    lut[tags.astype(np.int64)] = np.arange(len(tags))
    coord = xyz.reshape(-1, 3)[lut[used]]
    new = np.full(int(tags.max()) + 2, -1, np.int64)      # the last entry: -1 (padding) stays -1
    new[used] = np.arange(len(used))
    cells, faces, edges, vtx = new[cells], new[faces], new[edges], new[vtx]
    keep = (faces[:, :6] >= 0).all(axis=1)                # faces of dropped parts out
    faces, face_id = faces[keep], face_id[keep]
    if want or skip:                                      # also a face whose nodes stay but whose element went
        ek = [np.sort(cells[r][:, f], axis=1)[:, :3] for r, fl in ((cells[:, 15] >= 0, HEX_FACES), (cells[:, 15] < 0, WEDGE_FACES))
              for f in fl]
        known = np.isin(_face_keys(_corner_key(faces), len(coord)), _face_keys(np.concatenate(ek), len(coord)))
        faces, face_id = faces[known], face_id[known]
    faces, face_parts = orient_cells(coord, cells, cell_part, faces)
    keep = (edges >= 0).all(axis=1)
    edges, edge_id = edges[keep], edge_id[keep]
    keep = vtx >= 0
    vtx, vtx_id = vtx[keep], vtx_id[keep]
    np.savez(out, nodes=coord, tets=np.zeros((0, 10), np.int32), tet_part=np.zeros(0, np.int32), tris=np.zeros((0, 6), np.int32),
             tri_face=np.zeros(0, np.int32), tri_parts=np.zeros((0, 2), np.int32), cells=cells.astype(np.int32),
             cell_part=cell_part, quads=faces.astype(np.int32), quad_face=face_id, quad_parts=face_parts,
             edges=edges.astype(np.int32), edge_id=edge_id, vertex_node=vtx.astype(np.int32), vertex_id=vtx_id,
             meta=np.array(json.dumps({"parts": part_names, "refinement": {"spheres": 0, "face_sizes": []}})))
    nw = int((cells[:, 15] < 0).sum())
    print(f"mesh: {len(coord)} nodes, {len(cells) - nw} hex20, {nw} wedge15, {len(part_names)} parts", flush=True)
    return 0


def import_geometry(gmsh, g: dict) -> None:
    """The geometry of a job in the Gmsh model: a CAD file (STEP, IGES, BREP; all dimensions: faces beside solids are
    refused by the caller), the solid of a mesh file (`from_mesh`) or boxes."""
    occ = gmsh.model.occ
    if g["kind"] == "mesh":
        from feab.mesh.from_mesh import solid_from_mesh
        return solid_from_mesh(gmsh, g["path"], float(g.get("feature_angle", 40.0)))
    if g["kind"] == "step":
        from feab.model.project import CAD_FORMATS
        if os.path.splitext(g["path"])[1].lower() not in CAD_FORMATS:     # OCC readers only, never a Gmsh script
            raise ValueError(f"{g['path']}: a CAD file must be {', '.join(CAD_FORMATS)}")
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
    edges, edge_id, vtx, vtx_id = curves_and_points(gmsh)          # the curves and points of edge / point selections
    edges, vtx = new[edges], new[vtx]
    keep = (edges >= 0).all(axis=1)
    edges, edge_id = edges[keep], edge_id[keep]
    keep = vtx >= 0
    vtx, vtx_id = vtx[keep], vtx_id[keep]
    np.savez(out, nodes=xyz.reshape(-1, 3)[lut[used]], tets=np.zeros((0, 10), np.int32), tet_part=np.zeros(0, np.int32),
             tris=new[tris].astype(np.int32), tri_face=tri_face, tri_parts=tri_parts, edges=edges.astype(np.int32),
             edge_id=edge_id, vertex_node=vtx.astype(np.int32), vertex_id=vtx_id,
             meta=np.array(json.dumps({"parts": part_names, "refinement": refine})))
    print(f"mesh: {len(used)} nodes, {len(tris)} tri6 shell elements, {len(part_names)} parts", flush=True)
    return 0


def main(job_path: str) -> int:
    import gmsh

    job = json.loads(open(job_path, encoding="utf-8").read())
    g, s = job["geometry"], job["settings"]
    from feab.mesh import GMSH_ARGV
    gmsh.initialize(GMSH_ARGV, readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.option.setNumber("General.NumThreads", max(1, int(s.get("threads", 1))))
        gmsh.model.add("feab")
        import_geometry(gmsh, g)
        vols = gmsh.model.getEntities(3)
        loose = [e for e in gmsh.model.getEntities(2) if not len(gmsh.model.getAdjacencies(*e)[0])]
        if loose and not vols:
            return shell_mesh(gmsh, s, job["out"])
        if not vols:
            print("no solid in the geometry", flush=True)
            return 2
        if s.get("element", "tet10") == "hex20":
            if loose:
                print("hex20: the geometry has faces without a solid (shells); use element tet10 for solids with shells", flush=True)
                return 2
            return hex_mesh(gmsh, s, job["out"], *name_volumes(gmsh, vols))
        shell_names = {}
        if loose:                                             # mixed: the loose faces join the fragmentation of the solids
            shell_names = fragment_mixed(gmsh, vols, loose)
            vols = gmsh.model.getEntities(3)
        vols, part_names, vol_part, vol_base = name_volumes(gmsh, vols, fragment=not loose)
        shell_surfs = [t for _, t in gmsh.model.getEntities(2) if not len(gmsh.model.getAdjacencies(2, t)[0])]
        shell_part = {}
        for t in shell_surfs:
            nm = shell_names.get(t) or f"Shell{t}"
            if nm not in part_names:
                part_names.append(nm)
            shell_part[t] = part_names.index(nm)

        size = float(s.get("size", 5.0))
        gmsh.option.setNumber("Mesh.MeshSizeMax", size)
        if s.get("min_size"):
            gmsh.option.setNumber("Mesh.MeshSizeMin", float(s["min_size"]))
        gmsh.option.setNumber("Mesh.ElementOrder", 2)
        gmsh.option.setNumber("Mesh.SecondOrderLinear", 1 if s.get("second_order_linear") else 0)
        gmsh.option.setNumber("Mesh.HighOrderOptimize", int(s.get("high_order_optimize", 0)))
        gmsh.option.setNumber("Mesh.Algorithm", int(s.get("algorithm_2d", 6)))
        gmsh.option.setNumber("Mesh.Algorithm3D", int(s.get("algorithm", 10)))
        curv = int(s.get("curvature_elements", 0) or 0)
        if curv > 0:
            gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", curv)
        for part, h in (s.get("part_sizes") or {}).items():   # a part cut into several volumes (Part, Part_2, ...) by the
            ts = [(3, t) for t, i in vol_part.items() if part in (part_names[i], vol_base[t])]    # fragmentation: all of them
            if ts:                                            # combined=False: the common face of two volumes keeps its points
                gmsh.model.mesh.setSize(gmsh.model.getBoundary(ts, combined=False, recursive=True), float(h))
        refine = refinement_fields(gmsh, s, vol_part, part_names)
        if s.get("imprints") and imprint_curves(gmsh, s["imprints"]):
            return 2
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
        if s.get("parts") or s.get("ignore_parts"):         # only these parts / not the ignored ones: meshed and dropped
            def named(i, names):
                return part_names[i] in names or any(vol_base[t] in names for t, j in vol_part.items() if j == i)
            want, skip = set(s.get("parts") or []), set(s.get("ignore_parts") or [])
            shells = set(shell_part.values())               # the shell parts: dropped with their faces below
            keep_p = [i for i in range(len(part_names))
                      if i in shells or ((not want or named(i, want)) and not named(i, skip))]
            if not keep_p:
                print(f"no part left to mesh (parts {sorted(want) or 'all'}, ignored {sorted(skip)}; geometry: "
                      f"{', '.join(part_names)})", flush=True)
                return 2
            sel = np.isin(tet_part, keep_p)
            remap = np.full(len(part_names), -1, np.int32)
            remap[keep_p] = np.arange(len(keep_p))
            tets, tet_part = tets[sel], remap[tet_part[sel]]
            part_names = [part_names[i] for i in keep_p]
            shell_part = {t: int(remap[i]) for t, i in shell_part.items()}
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
        is_shell = np.isin(tri_face, list(shell_part))
        skip = set(s.get("ignore_parts") or [])
        want = set(s.get("parts") or [])
        drop = [t for t in shell_part if part_names[shell_part[t]] in skip or (want and part_names[shell_part[t]] not in want)]
        if drop:                                              # ignored shell parts: their faces leave the mesh
            keep = ~np.isin(tri_face, drop)
            tris, tri_face, is_shell = tris[keep], tri_face[keep], is_shell[keep]

        used = np.unique(np.concatenate([tets.ravel(), tris[is_shell].ravel()]))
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
        if (s.get("parts") or s.get("ignore_parts")) and len(tris):   # faces of the dropped parts whose nodes stay
            known = np.isin(_face_keys(tris[:, :3], len(coord)), _face_keys(tets[:, TET_FACES].reshape(-1, 3), len(coord)))
            known |= np.isin(tri_face, list(shell_part))
            tris, tri_face = tris[known], tri_face[known]
        is_shell = np.isin(tri_face, list(shell_part))
        solid_tris, tri_parts = orient(coord, tets, tet_part, tris[~is_shell])
        shell_tris = tris[is_shell]
        shell_parts = np.full((len(shell_tris), 2), -1, np.int32)
        shell_parts[:, 0] = [shell_part[int(t)] for t in tri_face[is_shell]]
        tris = np.concatenate([solid_tris, shell_tris])
        tri_parts = np.concatenate([tri_parts, shell_parts])
        tri_face = np.concatenate([tri_face[~is_shell], tri_face[is_shell]])
        if shell_part:                                        # parts without a shell element left (all ignored)
            alive = set(np.unique(tet_part)) | set(np.unique(shell_parts[:, 0]))
            remap = np.full(len(part_names), -1, np.int32)
            kept = [i for i in range(len(part_names)) if i in alive]
            remap[kept] = np.arange(len(kept))
            tet_part = remap[tet_part]
            tri_parts = np.where(tri_parts >= 0, remap[np.maximum(tri_parts, 0)], -1).astype(np.int32)
            part_names = [part_names[i] for i in kept]
        edges, vtx = new[edges], new[vtx]
        keep = (edges >= 0).all(axis=1)
        edges, edge_id = edges[keep], edge_id[keep]
        keep = vtx >= 0
        vtx, vtx_id = vtx[keep], vtx_id[keep]
        np.savez(job["out"], nodes=coord, tets=tets.astype(np.int32), tet_part=tet_part, tris=tris.astype(np.int32),
                 tri_face=tri_face, tri_parts=tri_parts, edges=edges.astype(np.int32), edge_id=edge_id,
                 vertex_node=vtx.astype(np.int32), vertex_id=vtx_id,
                 meta=np.array(json.dumps({"parts": part_names, "refinement": refine})))
        n_shell = int((tri_parts[:, 0] >= 0).sum() - len(solid_tris)) if shell_part else 0
        print(f"mesh: {len(coord)} nodes, {len(tets)} tet10" + (f", {n_shell} tri6 shell elements" if n_shell else "")
              + f", {len(part_names)} parts", flush=True)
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
