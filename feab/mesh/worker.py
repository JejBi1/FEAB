"""Gmsh meshing process: `python -m feab.mesh.worker job.json` writes mesh.npz.

Imports only numpy, gmsh (no OCP: Gmsh carries its own OpenCASCADE) and the numpy code of `feab.mesh`. Several volumes are
fragmented together, so touching parts share nodes (conforming assembly mesh).
A geometry of solids and faces without a solid (shells) is a mixed mesh: the volumes and the loose faces are fragmented
together (a shell edge on a solid face is imprinted into it: shared nodes), the solids get tet10, the loose faces tri6
shell elements; the shell parts follow the solid parts in `parts` and have no tet10 (tri_parts = (shell part, -1)).

Setting element = "hex20": structured meshing (`structure`): every volume needs 6 four-sided faces (hex20) or 2 three-sided
and 3 four-sided faces (wedge15); the mesh has `cells` (hex20, wedge15 padded with -1) and `quads` (quad8 faces, the tri6
ends of the wedges padded with -1) instead of tets and tris (`hex_mesh`).
"""
from __future__ import annotations

import json
import math
import os
import re
import sys
from collections import Counter

import numpy as np

from feab.mesh import CRASHED, GMSH_ARGV
from feab.mesh.elements import FACES_HEX20, FACES_WEDGE15
from feab.mesh.quality import straighten
from feab.mesh.rules import satisfies
from feab.mesh.transfer import TET_FACES, TET_OPPOSITE, face_keys

# Gmsh tet10 -> CalculiX C3D10: Gmsh mid-sides 8 = (2,3), 9 = (1,3); C3D10 8 = (1,3), 9 = (2,3)
GMSH_TO_CCX = np.array([0, 1, 2, 3, 4, 5, 6, 7, 9, 8])
# Gmsh hex20 / prism15 -> CalculiX C3D20 / C3D15 (corners equal; the mid-side nodes in another order)
GMSH_TO_CCX_HEX = np.array([0, 1, 2, 3, 4, 5, 6, 7, 8, 11, 13, 9, 16, 18, 19, 17, 10, 12, 14, 15])
GMSH_TO_CCX_WEDGE = np.array([0, 1, 2, 3, 4, 5, 6, 9, 7, 12, 14, 13, 8, 10, 11])
HEX_FACES = FACES_HEX20[:, :4]                                  # the corners of the faces, outward
WEDGE_FACES = [f[:3 if f[-1] < 0 else 4].tolist() for f in FACES_WEDGE15]


def orient(nodes: np.ndarray, tets: np.ndarray, tet_part: np.ndarray, tris: np.ndarray):
    """Orient tri6 faces outward of their first owning element; part on each side (-1 = outside)."""
    n = len(nodes)
    if n >= 2_000_000:
        raise RuntimeError("more than 2 million nodes: face keys would overflow")
    tf = tets[:, TET_FACES].reshape(-1, 3)
    keys = face_keys(tf, n)
    order = np.argsort(keys, kind="stable")
    sk = keys[order]
    tk = face_keys(tris[:, :3], n)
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


def refinement_fields(gmsh, s: dict, vol_part: dict, part_names: list, finer: dict[int, float] | None = None) -> dict:
    """Background size field of the local refinements (Gmsh fields Ball, Distance + Threshold, Min). `finer` = surface ->
    element size of the faces that a failed attempt named (`main`). Returns a report {sphere count, surfaces per face
    refinement, finer faces}; no field is made without refinements (the mesh stays as before)."""
    size = float(s.get("size", 5.0))
    spheres, faces = list(s.get("spheres") or []), list(s.get("face_sizes") or [])
    report: dict = {"spheres": len(spheres), "face_sizes": []}
    if not spheres and not faces and not finer:
        return report
    fl = []
    if finer:
        for f, h in finer.items():                         # points as dense as the elements: 100 x 100 on every face are slow
            box = gmsh.model.getBoundingBox(2, f)
            n = int(np.clip(np.linalg.norm(np.subtract(box[3:], box[:3])) / h, 10, 100))
            fl.append(_near_faces(gmsh, [f], h, size, max(size - h, 0.0) / GROWTH, n))
        report["finer_faces"] = {str(f): h for f, h in finer.items()}
    for sp in spheres:
        cx, cy, cz = (float(x) for x in sp["center"])
        fl.append(_field(gmsh, "Ball", XCenter=cx, YCenter=cy, ZCenter=cz, Radius=float(sp["radius"]),
                         Thickness=_transition(sp, size), VIn=float(sp["size"]), VOut=size))
    if faces:
        on_nodes = any(fs["rule"].get(k) is not None for fs in faces for k in ("plane", "box", "sphere"))
        if on_nodes:                                       # face numbers and parts alone need no mesh
            gmsh.model.mesh.generate(2)                    # surface mesh at the global size: nodes to test the rules on
        found = [_surfaces_of_rule(gmsh, fs["rule"], vol_part, part_names) for fs in faces]
        if on_nodes:
            gmsh.model.mesh.clear()
        for fs, surf in zip(faces, found):
            report["face_sizes"].append({"selection": fs["selection"], "surfaces": surf})
            if not surf:
                raise RuntimeError(f"face refinement: the selection {fs['selection']!r} has no geometry face")
            fl.append(_near_faces(gmsh, surf, float(fs["size"]), size, _transition(fs, size)))
    gmsh.model.mesh.field.setAsBackgroundMesh(_field(gmsh, "Min", FieldsList=fl))
    return report


def below_min_size(gmsh, lowest: float, finer: dict[int, float]) -> None:
    """Let the faces that a failed attempt named have elements below the smallest size of the settings: it holds on every other
    face. (Gmsh has one smallest size for the whole model, so the rest is held by a callback.)"""
    free = {(2, f) for f in finer}
    free |= {(d, abs(t)) for d, t in gmsh.model.getBoundary(sorted(free), combined=False, oriented=False, recursive=False)}
    free |= {(d, abs(t)) for d, t in gmsh.model.getBoundary(sorted(free), combined=False, oriented=False, recursive=True)}
    gmsh.option.setNumber("Mesh.MeshSizeMin", min(finer.values()))
    gmsh.model.mesh.setSizeCallback(lambda dim, tag, _x, _y, _z, h: h if dim == 3 or (dim, tag) in free else max(h, lowest))


def _near_faces(gmsh, surfaces: list[int], h: float, size: float, transition: float, sampling: int = 100) -> int:
    """A size field: `h` on the surfaces, growing to `size` over the distance `transition` (from sampling x sampling points
    of a surface)."""
    d = _field(gmsh, "Distance", SurfacesList=surfaces, Sampling=sampling)
    return _field(gmsh, "Threshold", InField=d, SizeMin=h, SizeMax=size, DistMin=0.0, DistMax=max(transition, 1e-9))


def _field(gmsh, kind: str, **values) -> int:
    """A Gmsh size field of a kind with its numbers (a list: setNumbers)."""
    f = gmsh.model.mesh.field.add(kind)
    for k, v in values.items():
        (gmsh.model.mesh.field.setNumbers if isinstance(v, list) else gmsh.model.mesh.field.setNumber)(f, k, v)
    return f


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


def join(gmsh, shapes: list, numbering: int = 1) -> list[list]:
    """Fragment the shapes together: touching parts share their faces, edges and points. Returns the pieces of every shape.

    numbering 1: Gmsh takes every shape that changed apart and counts its faces anew, one search of the whole model for each
    of them (minutes for an assembly of 7000 faces). numbering 2: the untouched shapes stay, so their faces keep the numbers
    of the file and only the changed ones are taken away; the faces are the same, their numbers are not (`Geometry.numbering`)."""
    model, occ = gmsh.model, gmsh.model.occ

    def with_boundaries(entities) -> set:
        found = todo = set(entities)
        while todo:
            todo = {(d - 1, int(t)) for d, e in todo if d for t in model.getAdjacencies(d, e)[1]} - found
            found = found | todo
        return found
    volumes = [occ.getMass(3, t) if d == 3 else 0.0 for d, t in shapes]
    before = set() if numbering < 2 else with_boundaries(shapes)
    if numbering < 2:
        _, pieces = occ.fragment(shapes, [])
    else:
        gmsh.option.setNumber("Geometry.OCCParallel", 1)
        _, pieces = occ.fragment(shapes, [], removeObject=False, removeTool=False)
    occ.synchronize()
    false = {t for piece, volume in zip(pieces, volumes) for t in false_solids(gmsh, piece, volume)}
    if false:
        print(f"{len(false)} false solids of the join left out", flush=True)
        before |= with_boundaries((3, t) for t in false)
        pieces = [[(d, t) for d, t in piece if d < 3 or t not in false] for piece in pieces]
    if gone := before - with_boundaries((d, t) for piece in pieces for d, t in piece):
        gmsh.option.setNumber("Geometry.OCCFastUnbind", 1)      # nothing that stays needs them: no search for it
        occ.remove(sorted(gone, reverse=True))
        gmsh.option.setNumber("Geometry.OCCFastUnbind", 0)
        model.removeEntities(model.getEntities())               # made again: a face knows two neighbours at most, and one of
        occ.synchronize()                                       # them could be a shape that is gone
    return pieces


def false_solids(gmsh, pieces: list, volume: float) -> list[int]:
    """The pieces of a solid that are no part of it. Where the round faces of two solids meet and both are cut open along the
    same line (a nut on a bolt of the same diameter), OpenCASCADE makes one solid more, with a face without an area; the
    pieces without it make up the whole `volume` of the solid."""
    solids = [t for d, t in pieces if d == 3]
    if len(solids) < 2:
        return []
    occ = gmsh.model.occ
    broken = [t for t in solids if any(occ.getMass(2, f) <= 0 for _, f in gmsh.model.getBoundary([(3, t)], oriented=False))]
    whole = sum(occ.getMass(3, t) for t in solids if t not in broken)
    return broken if abs(whole - volume) <= 1e-6 * abs(volume) else []


def name_surfaces(gmsh, numbering: int = 1) -> tuple[list, list[str], dict]:
    """Surface parts: fragment the surfaces together (shared edges -> shared nodes); one part per surface name (unnamed
    surface t: 'Part<t>'). Returns the surfaces after the fragmentation, the part names and surface tag -> part index."""
    surfs = gmsh.model.getEntities(2)
    names0 = {t: (gmsh.model.getEntityName(2, t) or "").split("/")[-1] for _, t in surfs}
    names = {}
    if len(surfs) > 1:
        for (_, t0), ch in zip(surfs, join(gmsh, surfs, numbering)):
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


def name_volumes(gmsh, vols: list, fragment: bool = True, numbering: int = 1, order: dict[int, int] | None = None) -> tuple[list, list[str], dict, dict]:
    """Solid parts: several volumes are fragmented together (touching parts share their faces); every volume becomes a
    part named by its STEP name ('Part<t>' when unnamed, '_2', '_3' for a repeated name). Returns the volumes after the
    fragmentation, the part names, volume tag -> part index and volume tag -> the name before it was numbered. `order` = the place
    of the volumes in the file when they are fragmented already."""
    names0, order = {}, order or {}
    for d, t in vols:
        nm = gmsh.model.getEntityName(d, t)
        names0[t] = nm.split("/")[-1] if nm else ""
    if len(vols) > 1 and fragment:
        mp = join(gmsh, vols, numbering)
        names = {}
        for (d, t0), children in zip(vols, mp):
            for d1, t1 in children:
                names.setdefault(t1, names0.get(t0) or f"Part{t0}")
        if numbering > 1:                                 # the parts in the order of the file, whatever number a changed one got
            order = {t: i for i, t in enumerate(names)}
    else:                                                 # numbering 1: beside a shell the first solid only has a name
        names = {t: names0[t] or f"Part{t}" for _, t in (vols if numbering > 1 else vols[:1])}
    vols = sorted(gmsh.model.getEntities(3), key=lambda v: order.get(v[1], len(order)))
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


def fragment_mixed(gmsh, vols: list, loose: list, numbering: int = 1) -> tuple[dict, dict]:
    """Fragment the volumes and the loose faces together (touching parts share nodes, a shell edge on a solid face is
    imprinted into the face); returns the name of every loose face after the fragmentation (surface tag -> STEP name,
    'Shell<t>' when unnamed) and the place of every volume in the file (none with numbering 1: they come in the order of
    their new tags). The volumes keep their STEP names (`name_volumes` reads them again)."""
    names0 = {t: (gmsh.model.getEntityName(2, t) or "").split("/")[-1] for _, t in loose}
    vnames = {t: gmsh.model.getEntityName(3, t) for _, t in vols}
    mp = join(gmsh, list(vols) + list(loose), numbering)
    out, order = {}, {}
    for (d, t0), ch in zip(list(vols) + list(loose), mp):
        for d1, t1 in ch:
            if d == 3 and d1 == 3 and (vnames.get(t0) or numbering > 1):
                gmsh.model.setEntityName(3, t1, vnames[t0] or f"Part{t0}")
                if numbering > 1:
                    order[t1] = len(order)
            if d == 2 and d1 == 2:
                out.setdefault(t1, names0.get(t0) or f"Shell{t0}")
    return out, order


def solid_parts(gmsh, vols: list, loose: list, numbering: int = 1) -> tuple[list, list[str], dict, dict, dict]:
    """Fragment and name the volumes (with the loose faces: `fragment_mixed`); the shell parts (the STEP name of a loose
    face, 'Shell<t>' when unnamed) follow the solid parts. Returns the volumes, the part names, volume tag -> part index,
    volume tag -> the name before it was numbered and loose face tag -> part index."""
    shell_names, order = fragment_mixed(gmsh, vols, loose, numbering) if loose else ({}, {})
    vols, part_names, vol_part, vol_base = name_volumes(gmsh, gmsh.model.getEntities(3), not loose, numbering, order)
    shell_part = {}
    for _, t in gmsh.model.getEntities(2):
        if not len(gmsh.model.getAdjacencies(2, t)[0]):
            nm = shell_names.get(t) or f"Shell{t}"
            if nm not in part_names:
                part_names.append(nm)
            shell_part[t] = part_names.index(nm)
    return vols, part_names, vol_part, vol_base, shell_part


def wanted_parts(s: dict, part_names: list[str], vol_part: dict, vol_base: dict) -> list[int]:
    """The parts to keep of the settings `parts` (none = all) and `ignore_parts`, by their name or the one before numbering. An empty
    list: none is left, the reason is printed."""
    want, skip = set(s.get("parts") or []), set(s.get("ignore_parts") or [])
    names = [{name} for name in part_names]
    for t, i in vol_part.items():
        names[i].add(vol_base[t])
    keep = [i for i, n in enumerate(names) if (not want or n & want) and not n & skip]
    if not keep:
        print(f"reason: no part left to mesh (parts {sorted(want) or 'all'}, ignored {sorted(skip)}; geometry: "
              f"{', '.join(part_names)})", flush=True)
    return keep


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
    keys = face_keys(np.concatenate(ef), n)
    owner = np.concatenate(owner)
    order = np.argsort(keys, kind="stable")
    sk = keys[order]
    quad = faces[:, 7] >= 0
    corners = np.where(quad[:, None], faces[:, :4], faces[:, [0, 1, 2, 2]])
    fk = face_keys(_corner_key(faces), n)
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
    some = bool(s.get("parts") or s.get("ignore_parts"))  # only these parts / not the ignored ones
    if some:
        keep_p = wanted_parts(s, part_names, vol_part, vol_base)
        if not keep_p:
            return 2
        remap = np.full(len(part_names), -1, np.int32)
        remap[keep_p] = np.arange(len(keep_p))
        sel = np.isin(cell_part, keep_p)
        cells, cell_part, part_names = cells[sel], remap[cell_part[sel]], [part_names[i] for i in keep_p]
    used = np.unique(cells[cells >= 0])
    lut = np.full(int(tags.max()) + 1, -1, np.int64)
    lut[tags.astype(np.int64)] = np.arange(len(tags))
    coord = xyz.reshape(-1, 3)[lut[used]]
    new = np.full(int(tags.max()) + 2, -1, np.int64)      # the last entry: -1 (padding) stays -1
    new[used] = np.arange(len(used))
    cells, faces = new[cells], new[faces]
    keep = (faces[:, :6] >= 0).all(axis=1)                # faces of dropped parts out
    faces, face_id = faces[keep], face_id[keep]
    if some:                                              # also a face whose nodes stay but whose element went
        ek = [np.sort(cells[r][:, f], axis=1)[:, :3] for r, fl in ((cells[:, 15] >= 0, HEX_FACES), (cells[:, 15] < 0, WEDGE_FACES))
              for f in fl]
        known = np.isin(face_keys(_corner_key(faces), len(coord)), face_keys(np.concatenate(ek), len(coord)))
        faces, face_id = faces[known], face_id[known]
    faces, face_parts = orient_cells(coord, cells, cell_part, faces)
    edges, edge_id, vtx, vtx_id = _renumbered(new, *curves_and_points(gmsh))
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
        if g.get("min_feature"):
            remove_small(gmsh, float(g["min_feature"]))
    else:
        for b in g["boxes"]:
            occ.addBox(*b)
    occ.synchronize()


SAME_SHAPE = 0.005          # the repair may change the volume of a part (the area of the surface parts) by 0.5 % at most
NO_LENGTH = 1e-7           # mm: an edge that is a point (the pole of a sphere, the tip of a cone)


def remove_small(gmsh, size: float) -> None:
    """Take edges and faces below `size` out of the imported shapes (OpenCASCADE ShapeFix), one solid after another. The repair can
    spoil a shape without a word: a solid must stay one closed solid of the same volume, else the import stops with a reason and
    nothing is meshed. The parts keep their names and their order."""
    occ, model = gmsh.model.occ, gmsh.model

    def outside() -> list:                                # the faces of no solid
        return [e for e in model.getEntities(2) if not len(model.getAdjacencies(*e)[0])]

    def place(e) -> tuple:
        return occ.getCenterOfMass(*e), occ.getMass(*e)
    occ.synchronize()
    solids, loose = model.getEntities(3), outside()
    names = [(model.getEntityName(*e) or "").split("/")[-1] or f"Part{e[1]}" for e in solids]
    shells = [((model.getEntityName(*e) or "").split("/")[-1], *place(e)) for e in loose]
    small = [i for i, e in enumerate(solids) if has_small(gmsh, [e], size)]
    small_shells = bool(loose) and has_small(gmsh, loose, size)
    for i in small:                                       # Gmsh numbers the whole model anew each time, in the same order
        volumes = [occ.getMass(*e) for e in solids]
        _heal(gmsh, [solids[i]], size, names[i], sew=True)
        occ.synchronize()
        solids = model.getEntities(3)
        now = [occ.getMass(*e) for e in solids]
        rest = len(now) == len(volumes) and all(k == i or math.isclose(v, w, rel_tol=1e-9) for k, (v, w) in enumerate(zip(now, volumes)))
        _same(size, names[i], rest and not open_edges(gmsh, solids[i][1]), volumes[i], now[i] if rest else 0.0)
    if small:
        for e, name in zip(solids, names):
            model.setEntityName(*e, name)
        found = {e: place(e) for e in outside()}          # the shells, and the faces that a solid had before its repair
        loose = []
        for _, c, area in shells:
            loose.append(min(found, key=lambda e: math.dist(found[e][0], c) + abs(found[e][1] - area) ** 0.5))
            del found[loose[-1]]
        occ.remove([*found], recursive=True)
        occ.synchronize()
        for e, (name, *_) in zip(loose, shells):
            model.setEntityName(*e, name)
    if small_shells:                                      # together; the mesher joins the common edges of neighbours again
        _heal(gmsh, loose, size, "", sew=False)
        occ.synchronize()
        now = outside()
        _same(size, "", bool(now), sum(area for *_, area in shells), sum(occ.getMass(*e) for e in now))
        for e, name in zip(model.getEntities(3), names):
            model.setEntityName(*e, name)
        for e in now:                                     # the name of the face that was there
            c = occ.getCenterOfMass(*e)
            model.setEntityName(*e, min(shells, key=lambda s: math.dist(c, s[1]))[0])


def has_small(gmsh, entities: list, size: float) -> bool:
    """Whether one of the solids or faces has an edge shorter than `size` or a face narrower than that."""
    model, mass = gmsh.model, gmsh.model.occ.getMass
    faces = {abs(t) for _, t in model.getBoundary(entities, combined=False, oriented=False)} if entities[0][0] == 3 else {t for _, t in entities}
    for f in faces:
        lengths = [mass(1, abs(int(c))) for c in model.getAdjacencies(2, f)[1]]
        if any(NO_LENGTH < x < size for x in lengths) or 2 * mass(2, f) < size * sum(lengths):
            return True
    return False


def open_edges(gmsh, v: int) -> int:
    """The edges of a solid where an odd number of its faces meet: a closed solid has none."""
    faces = [abs(t) for _, t in gmsh.model.getBoundary([(3, v)], combined=False, oriented=False)]
    meet = Counter(abs(c) for f in faces for _, c in gmsh.model.getBoundary([(2, f)], combined=False, oriented=False))
    return sum(n % 2 for c, n in meet.items() if gmsh.model.occ.getMass(1, c) > NO_LENGTH)


def _heal(gmsh, entities: list, size: float, part: str, sew: bool) -> None:
    """The repair itself; `sew` closes the gaps that the removed faces leave and makes a solid of the result."""
    try:
        gmsh.model.occ.healShapes(entities, size, True, True, True, sew, sew)
    except Exception as e:
        raise _not_repaired(size, part, f"Gmsh: {e}") from None


def _same(size: float, part: str, whole: bool, before: float, after: float) -> None:
    if not whole:
        raise _not_repaired(size, part, "no closed solid is left" if part else "nothing is left")
    if abs(after - before) > SAME_SHAPE * abs(before):
        raise _not_repaired(size, part, f"{100 * abs(after / before - 1):.2g} % of the {'volume' if part else 'area'} would change")


def _not_repaired(size: float, part: str, why: str) -> ValueError:
    whose = f"part {part}" if part else "the surface parts"
    print(f"reason: edges and faces below {size:g} mm cannot be removed from {whose} ({why}); choose a smaller size or 0 (no repair)",
          flush=True)
    return ValueError("the repair changed the model")


def shell_mesh(gmsh, s: dict, out: str, numbering: int = 1) -> int:
    """Surface parts only: fragment the surfaces together (shared edges -> shared nodes), mesh in 2D with tri6, one part
    per surface name (unnamed surface t: 'Part<t>'); no tet10. tri_face = surface, tri_parts = (part, -1)."""
    surfs, part_names, surf_part = name_surfaces(gmsh, numbering)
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
    edges, edge_id, vtx, vtx_id = _renumbered(new, *curves_and_points(gmsh))   # the curves and points of edge / point selections
    np.savez(out, nodes=xyz.reshape(-1, 3)[lut[used]], tets=np.zeros((0, 10), np.int32), tet_part=np.zeros(0, np.int32),
             tris=new[tris].astype(np.int32), tri_face=tri_face, tri_parts=tri_parts, edges=edges.astype(np.int32),
             edge_id=edge_id, vertex_node=vtx.astype(np.int32), vertex_id=vtx_id,
             meta=np.array(json.dumps({"parts": part_names, "refinement": refine})))
    print(f"mesh: {len(used)} nodes, {len(tris)} tri6 shell elements, {len(part_names)} parts", flush=True)
    return 0


class NotMeshed(Exception):
    """Gmsh made no volume mesh. `faces` = the surfaces it could not mesh through (a finer mesh there can help), `defect` = what
    is wrong with the geometry itself, no setting helps: "gap" (the surface of the part is open) or "broken" (faces without an
    area), `place` = "x, y, z" in mm, `widths` = surface -> its mean width in mm."""

    def __init__(self, part: str, detail: str, faces: list[int] | None = None, place: str = "", defect: str = "",
                 widths: dict[int, float] | None = None):
        super().__init__(detail)
        self.part, self.detail, self.faces, self.place, self.defect = part, detail, faces or [], place, defect
        self.widths = widths or {}

    def reason(self, size: float) -> str:
        """The sentence for the user (`feab.mesh.child_failed` shows it alone); `size` = the smallest element size tried."""
        faces, repair = ", ".join(map(str, self.faces)), "repair the geometry in the CAD program"
        if self.defect == "broken":
            return (f"face {faces} of part {self.part} near ({self.place}) mm is broken: solids that overlap leave such faces when "
                    "they are joined; let the solids only touch each other in the CAD program and export them again")
        if self.defect:
            return (f"part {self.part} is not a closed solid: its surface has a gap at face {faces} near ({self.place}) mm; "
                    f"{repair} and export it again")
        if self.faces:
            return (f"the surface mesh of part {self.part} crosses itself at face {faces} near ({self.place}) mm, also with "
                    f"elements of {size:g} mm there; set a smaller element size or {repair}")
        return f"no volume elements in part {self.part} ({self.detail}); set a smaller element size or {repair}"


HALVINGS = 5          # how many times one face gets half the element size before the meshing is given up
ATTEMPTS = 12         # how many times the job is meshed at most
MANY = 10             # more faces than this without a triangle: the surface meshing stopped, they are not the cause
ON_SURFACE = re.compile("surface ([0-9]+)")                   # how Gmsh names the place of an error
CROSSES_AT = re.compile("intersection [(]([^()]+)[)]")


def _xyz(point) -> str:
    return ", ".join(f"{float(x):.4g}" for x in point)


def surface_gap(gmsh, volume: int) -> tuple[list[int], str] | None:
    """(surfaces, "x, y, z") where the surface mesh of a volume is open: an edge with a triangle on one side only. None =
    closed, or no surface mesh."""
    tris, face = [], []
    for _, f in gmsh.model.getBoundary([(3, volume)], combined=False, oriented=False):
        for ty, c in zip(*gmsh.model.mesh.getElements(2, f)[::2]):
            if ty in (2, 9):                                  # 3-node or 6-node triangle: its corners
                tris.append(c.reshape(-1, 3 if ty == 2 else 6)[:, :3].astype(np.int64))
                face.append(np.full(len(tris[-1]), f))
    if not tris:
        return None
    T, F = np.concatenate(tris), np.concatenate(face)
    edges = np.sort(T[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    _, first, count = np.unique(edges, axis=0, return_index=True, return_counts=True)
    alone = first[count == 1]
    if not len(alone):
        return None
    return sorted({int(f) for f in F[alone // 3]}), _xyz(gmsh.model.mesh.getNode(int(edges[alone[0], 0]))[0])


def face_width(gmsh, face: int) -> float:
    """The mean width of a surface: 2 area / perimeter (the width of a long strip, a half of the side of a square)."""
    occ = gmsh.model.occ
    around = sum(occ.getMass(1, abs(c)) for _, c in gmsh.model.getBoundary([(2, face)], combined=False, oriented=False))
    return 2.0 * occ.getMass(2, face) / around if around > 0 else 0.0


EDGE_THREADS = 8        # cores for the division of the edges


def divide_edges(gmsh) -> None:
    """The mesh of the edges on several cores. The mesh is the same as on one: every edge is divided alone, and Gmsh numbers the
    nodes anew when `generate` ends, so the faces, on the cores of the settings, start from the same numbers."""
    threads = int(gmsh.option.getNumber("General.NumThreads"))
    for dim in (2, 3):                                        # a step left at 0 would take the number of the edges
        gmsh.option.setNumber(f"Mesh.MaxNumThreads{dim}D", threads)
    gmsh.option.setNumber("Mesh.MaxNumThreads1D", max(threads, min(os.cpu_count() or 1, EDGE_THREADS)))
    order = gmsh.option.getNumber("Mesh.ElementOrder")
    gmsh.option.setNumber("Mesh.ElementOrder", 1)             # the mid-side nodes come at the end, as in one run
    gmsh.model.mesh.generate(1)
    gmsh.option.setNumber("Mesh.ElementOrder", order)


def mesh_volumes(gmsh, vols: list, vol_part: dict, part_names: list, algorithm: int) -> None:
    """The volume mesh; NotMeshed when Gmsh reports an error or leaves a volume without elements. It does the second without
    any error, for example for a solid that is not closed, and the project would lose a part."""
    abort = gmsh.option.getNumber("General.AbortOnError")
    gmsh.option.setNumber("General.AbortOnError", 1)          # stop at an error, but name the face first (2: an exception at once)
    gmsh.logger.start()
    failed = ""
    try:
        divide_edges(gmsh)
        gmsh.model.mesh.generate(3)
    except OSError as e:                                      # Windows: an access violation inside Gmsh; elsewhere the process dies
        print(f"3D algorithm {algorithm}: Gmsh crashed ({e})", flush=True)
        os._exit(CRASHED)
    except Exception as e:
        failed = str(e)
    log = list(gmsh.logger.get())
    gmsh.logger.stop()
    gmsh.option.setNumber("General.AbortOnError", abort)
    errors = [x.partition(":")[2].strip() for x in log if x.startswith("Error")]
    empty = [t for _, t in vols if not sum(len(x) for x in gmsh.model.mesh.getElements(3, t)[1])]
    if not empty and not failed and (algorithm == 4 or not errors):      # the frontal mesher prints errors that it then repairs
        return
    detail = failed or (errors[-1] if errors else "Gmsh gives no reason")
    text = " ".join(errors)
    surfaces = [t for _, t in gmsh.model.getEntities(2)]
    named = {int(t) for d, t in gmsh.model.mesh.getLastEntityError() if d == 2} | {int(x) for x in ON_SURFACE.findall(text)}
    named = sorted(named.intersection(surfaces))
    if not named:
        bare = [t for t in surfaces if not len(gmsh.model.mesh.getElements(2, t)[0])]
        named = bare if len(bare) <= MANY else []
        for v in [] if bare else empty:
            if gap := surface_gap(gmsh, v):
                raise NotMeshed(part_names[vol_part[v]], detail, *gap, defect="gap")
    if not named:
        raise NotMeshed(", ".join(part_names[vol_part[v]] for v in empty) or "?", detail)
    broken = [f for f in named if gmsh.model.occ.getMass(2, f) <= 0]           # a cylinder of no area, a face turned inside out
    named = broken or named
    at, nodes = CROSSES_AT.findall(text), gmsh.model.mesh.getLastNodeError()
    if at:
        place = _xyz(at[-1].split(","))
    elif len(nodes):
        place = _xyz(gmsh.model.mesh.getNode(int(nodes[0]))[0])
    else:                                                     # the middle of the face
        box = gmsh.model.getBoundingBox(2, named[-1])
        place = _xyz((box[i] + box[i + 3]) / 2 for i in range(3))
    owner = [part_names[vol_part[int(v)]] for v in gmsh.model.getAdjacencies(2, named[-1])[0] if int(v) in vol_part]
    raise NotMeshed(owner[0] if owner else "?", detail, named, place, "broken" if broken else "",
                    {f: face_width(gmsh, f) for f in named})


def main(job_path: str) -> int:
    """Mesh the job. When no volume mesh comes out: the Delaunay algorithm, then again with half the element size on the faces
    where Gmsh says that the surface mesh crosses itself (thin walls and small roundings with large elements)."""
    import gmsh

    job = json.loads(open(job_path, encoding="utf-8").read())
    s = job["settings"]
    size = float(s.get("size", 5.0))
    algorithm, finer = int(s.get("algorithm", 10)), {}
    for attempt in range(1, ATTEMPTS + 1):                    # a new Gmsh every time: after an error it only answers "I'm busy"
        gmsh.initialize(GMSH_ARGV, readConfigFiles=False)
        try:
            return mesh_job(gmsh, job, algorithm, finer)
        except NotMeshed as e:
            trouble = e
        finally:
            gmsh.finalize()
        print(f"3D algorithm {algorithm} failed: {trouble.detail}", flush=True)
        if trouble.defect:
            break
        if algorithm != 1:                                    # HXT can fail on difficult shapes, and it names no face
            algorithm = 1
            print("meshing again with the Delaunay algorithm", flush=True)
            continue
        start = min(size, float((s.get("part_sizes") or {}).get(trouble.part) or size))
        half = {}
        for f in trouble.faces:                               # a narrow face: at once down to its width, at most to 1/8
            h = finer.get(f, start) / 2
            half[f] = float(f"{h if f in finer else min(h, max(trouble.widths[f], h / 4)):.3g}")
        if not half or attempt == ATTEMPTS or min(half.values()) < start / 2 ** HALVINGS:
            break
        finer.update(half)
        print("meshing again with smaller elements on face " + ", ".join(f"{f} ({h:g} mm)" for f, h in half.items()), flush=True)
    print("reason: " + trouble.reason(min((finer.get(f, size) for f in trouble.faces), default=size)), flush=True)
    return 2


def mesh_job(gmsh, job: dict, algorithm: int, finer: dict[int, float]) -> int:
    """One attempt: the mesh of the job with a 3D algorithm and smaller elements on the `finer` surfaces, written to job["out"].
    Returns the exit code; NotMeshed when Gmsh makes no volume elements."""
    g, s = job["geometry"], job["settings"]
    gmsh.option.setNumber("General.Terminal", 1)
    gmsh.option.setNumber("General.NumThreads", max(1, int(s.get("threads", 1))))
    gmsh.model.add("feab")
    import_geometry(gmsh, g)
    numbering = int(g.get("numbering", 1))
    vols = gmsh.model.getEntities(3)
    loose = [e for e in gmsh.model.getEntities(2) if not len(gmsh.model.getAdjacencies(*e)[0])]
    if loose and not vols:
        return shell_mesh(gmsh, s, job["out"], numbering)
    if not vols:
        print("no solid in the geometry", flush=True)
        return 2
    if s.get("element", "tet10") == "hex20":
        if loose:
            print("hex20: the geometry has faces without a solid (shells); use element tet10 for solids with shells", flush=True)
            return 2
        return hex_mesh(gmsh, s, job["out"], *name_volumes(gmsh, vols, numbering=numbering))
    vols, part_names, vol_part, vol_base, shell_part = solid_parts(gmsh, vols, loose, numbering)      # loose faces: mixed mesh

    size = float(s.get("size", 5.0))
    gmsh.option.setNumber("Mesh.MeshSizeMax", size)
    if s.get("min_size"):
        gmsh.option.setNumber("Mesh.MeshSizeMin", float(s["min_size"]))
    gmsh.option.setNumber("Mesh.ElementOrder", 2)
    gmsh.option.setNumber("Mesh.SecondOrderLinear", 1 if s.get("second_order_linear") else 0)
    gmsh.option.setNumber("Mesh.HighOrderOptimize", int(s.get("high_order_optimize", 0)))
    gmsh.option.setNumber("Mesh.Algorithm", int(s.get("algorithm_2d", 6)))
    gmsh.option.setNumber("Mesh.Algorithm3D", algorithm)
    curv = int(s.get("curvature_elements", 0) or 0)
    if curv > 0:
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", curv)
    for part, h in (s.get("part_sizes") or {}).items():   # a part cut into several volumes (Part, Part_2, ...) by the
        ts = [(3, t) for t, i in vol_part.items() if part in (part_names[i], vol_base[t])]    # fragmentation: all of them
        if ts:                                            # combined=False: the common face of two volumes keeps its points
            gmsh.model.mesh.setSize(gmsh.model.getBoundary(ts, combined=False, recursive=True), float(h))
    refine = refinement_fields(gmsh, s, vol_part, part_names, finer)
    if finer and min(finer.values()) < float(s.get("min_size") or 0.0):
        below_min_size(gmsh, float(s["min_size"]), finer)
    if s.get("imprints") and imprint_curves(gmsh, s["imprints"]):
        return 2
    if s.get("parts") or s.get("ignore_parts"):
        keep = wanted_parts(s, part_names, vol_part, vol_base)
        if not keep:
            return 2
        vols, part_names, vol_part, shell_part = leave_out(gmsh, keep, vols, part_names, vol_part, shell_part)
    mesh_volumes(gmsh, vols, vol_part, part_names, algorithm)
    return write_tets(gmsh, job["out"], refine, vols, part_names, vol_part, shell_part)


def leave_out(gmsh, keep: list[int], vols: list, part_names: list, vol_part: dict, shell_part: dict) -> tuple[list, list[str], dict, dict]:
    """Take the parts that are not in `keep` out of the model before it is meshed (one that cannot be meshed must not stop the
    others), with the faces that no other part has. Returns the volumes, the part names, volume tag -> part index and loose face
    tag -> part index of the rest."""
    model, new = gmsh.model, {i: k for k, i in enumerate(keep)}
    stay = {t for t, i in vol_part.items() if i in new}
    beside = {t: [int(v) for v in model.getAdjacencies(2, t)[0]] for _, t in model.getEntities(2)}
    model.removeEntities([(3, t) for _, t in vols if t not in stay])
    model.removeEntities([(2, t) for t, up in beside.items() if (not stay.intersection(up) if up else shell_part.get(t) not in new)])
    return ([v for v in vols if v[1] in stay], [part_names[i] for i in keep], {t: new[i] for t, i in vol_part.items() if i in new},
            {t: new[i] for t, i in shell_part.items() if i in new})


def write_tets(gmsh, out: str, refine: dict, vols: list, part_names: list, vol_part: dict, shell_part: dict) -> int:
    """The tet10 mesh of Gmsh with the outer triangles and the shell parts (`solid_parts`), written to `out`. Returns the exit code."""
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    xyz = xyz.reshape(-1, 3)
    tets, tet_part = [np.zeros((0, 10), np.uint64)], [np.zeros(0, np.int32)]         # none: every solid is left out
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
    is_shell = np.isin(tri_face, list(shell_part))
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
    is_shell = np.isin(tri_face, list(shell_part))
    solid_tris, tri_parts = orient(coord, tets, tet_part, tris[~is_shell])
    shell_tris = tris[is_shell]
    shell_parts = np.full((len(shell_tris), 2), -1, np.int32)
    shell_parts[:, 0] = [shell_part[int(t)] for t in tri_face[is_shell]]
    tris = np.concatenate([solid_tris, shell_tris])
    tri_parts = np.concatenate([tri_parts, shell_parts])
    tri_face = np.concatenate([tri_face[~is_shell], tri_face[is_shell]])
    coord, straight = straighten(coord, tets)
    if straight:
        print(f"straight edges for {straight} elements that their curved edges would fold", flush=True)
    edges, edge_id, vtx, vtx_id = _renumbered(new, *curves_and_points(gmsh))
    np.savez(out, nodes=coord, tets=tets.astype(np.int32), tet_part=tet_part, tris=tris.astype(np.int32),
             tri_face=tri_face, tri_parts=tri_parts, edges=edges.astype(np.int32), edge_id=edge_id,
             vertex_node=vtx.astype(np.int32), vertex_id=vtx_id,
             meta=np.array(json.dumps({"parts": part_names, "refinement": refine, "straightened": straight})))
    n_shell = int((tri_parts[:, 0] >= 0).sum() - len(solid_tris)) if shell_part else 0
    print(f"mesh: {len(coord)} nodes, {len(tets)} tet10" + (f", {n_shell} tri6 shell elements" if n_shell else "")
          + f", {len(part_names)} parts", flush=True)
    return 0


def curves_and_points(gmsh, line_type: int = 8) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """(line3 elements (k, 3) as Gmsh node tags: end, end, middle; their curve numbers (k,); the node tag of every geometry
    point (p,); the point numbers (p,)): the edges and vertices that edge and point selections refer to. line_type=1:
    the linear segments (k, 2) of a first-order mesh (the preview)."""
    width = 3 if line_type == 8 else 2                        # 8: 3-node second-order line
    edges, edge_id = [], []
    for _, t in gmsh.model.getEntities(1):
        types, _, conn = gmsh.model.mesh.getElements(1, t)
        for ty, c in zip(types, conn):
            if ty == line_type:
                c = c.reshape(-1, width)
                edges.append(c)
                edge_id.append(np.full(len(c), t, np.int32))
    vtx, vtx_id = [], []
    for _, t in gmsh.model.getEntities(0):
        types, _, conn = gmsh.model.mesh.getElements(0, t)
        for ty, c in zip(types, conn):
            if ty == 15 and len(c):
                vtx.append(int(c[0]))
                vtx_id.append(t)
    return (np.concatenate(edges).astype(np.int64) if edges else np.zeros((0, width), np.int64),
            np.concatenate(edge_id) if edge_id else np.zeros(0, np.int32),
            np.asarray(vtx, np.int64), np.asarray(vtx_id, np.int32))


def _renumbered(new: np.ndarray, edges, edge_id, vtx, vtx_id):
    """The curves and points renumbered by `new` (Gmsh tag -> node, -1 = dropped), without those that touch a dropped node."""
    edges, vtx = new[edges], new[vtx]
    keep, kv = (edges >= 0).all(axis=1), vtx >= 0
    return edges[keep], edge_id[keep], vtx[kv], vtx_id[kv]


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
