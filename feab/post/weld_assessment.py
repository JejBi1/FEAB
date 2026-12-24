"""FE weld = a line with a throat thickness a on the contact of two parts (no weld body, no weld mesh).

Model (the owner's decision for FEAB; FEA Studio `fea_core/joints/evaluate.py` meshed weld bodies instead):
- the welded parts A (the attached part) and B (the base part) are meshed conforming: they share the nodes of their
  contact face. Open root (`open_root`, default): at the discretization the contact stays bonded only in a strip along
  each weld line (`open_root_pieces`, `ROOT_RULE`); the other contact nodes get copies for the elements of A
  (`feab.mesh.split`). `open_root` False: the contact stays bonded over its whole area;
- weld lines lie on the boundary of the contact face (a fillet weld at the edge of the attached part, a butt weld along
  the joint). Every node of the contact goes to the nearest weld line of all welds of the same part pair (equal
  distances share the node equally). This is the "weld cell" of the line: the force that the bonded contact carries
  there is the force of the weld. Bonded root: optional `width` = only the nodes within this distance of the line;
- force through the weld = the internal nodal forces of the elements of part A at the cell nodes (the force of B on A),
  summed per segment of the line;
- weld axes per segment: e (along the line), n (normal of the contact, out of A into B), o (in the contact plane,
  perpendicular to the line, from the inside of the contact towards the line, i.e. to the side of a fillet);
  line forces f = F_segment / L_segment, f_n = f . n, f_o = f . o, f_l = f . e [N/mm];
- fillet weld, equal legs, throat at 45 deg (the convention of `feab.analytic.welds.throat` with x = n and the weld on
  the side o): sigma_perp = (f_n + f_o) / (sqrt 2 a), tau_perp = (f_n - f_o) / (sqrt 2 a), tau_par = f_l / a;
- butt weld (full penetration, a = the thickness): sigma_perp = f_n / a, tau_perp = f_o / a, tau_par = f_l / a;
- bending of the throat: the nodal forces of a cell also have a moment about its centre line, m = sum((x - c) x F) . e / L
  [N mm / mm], c = the area centroid of the cell of the segment; sigma_bend = 6 |m| / a^2 (elastic). It counts for a butt
  weld and for a joint with ONE open fillet line (nothing else carries the moment; EN 1993-1-8 4.12 asks to avoid it): the
  checks take |sigma_perp| + sigma_bend, a stress range |d sigma_perp| + |d sigma_bend|. Several fillet lines of a part
  pair carry the moment of the joint as a couple of their f_n; the small rest in each strip is only listed (m_N_mm_mm);
- checks: EN 1993-1-8:2005 4.5.3.2 (directional method, beta_w of table 4.1, sigma_perp <= 0.9 f_u / gamma_M2) for
  fillet welds, 4.7.1 (a full-penetration butt weld has the resistance of the weaker part: von Mises <= f_y / gamma_M0)
  for butt welds, and optional S-N fatigue (EN 1993-1-9 or IIW) with the stresses of a case as the stress range;
- fatigue from pairs of cases (`fatigue.pairs` or the command argument `pairs` = [(case_a, case_b, cycles)]): the range
  per segment = the throat stresses of case_a - those of case_b (case_b '' = zero), Miner sum over the pairs;
- structural hot-spot stress at the toes of a fillet weld (`fatigue.hot_spot`, IIW type "a", Hobbacher IIW-1823-07
  3.3.3): toe = the weld line moved by the leg (sqrt 2 a) along the plate surface, perpendicular to the line (on B along
  o, on A along -n); plate thickness t by a ray through the part (or given); reference points 0.4 t / 1.0 t (or 0.5 t /
  1.5 t when the element size h > 0.6 t) 1e-3 t below the surface; surface stress u . sigma . u of the nodal stresses of
  that part (averaged over its elements only) by the tet10 shape functions; sigma_hs = 1.67 s(0.4 t) - 0.67 s(1.0 t)
  (1.5 / -0.5); FAT 90 / 100 times (25 / t)^n for t > 25 mm (n = 0.3 IIW, 0.2 EN); damage per segment and plate.
  Assumption: the free face of A at the weld is normal to the contact (T-, cruciform and similar joints).

Limitation (written in every result): the force of a weld is the force of its cell of the bonded strips (open root) or
of the bonded contact (bonded root). The resultant through all the welds of a part pair is exact (statics); the strip is
a model of the weld, not the weld body (the stiffness of the weld profile is not modelled).
"""
from __future__ import annotations

import math

import numpy as np

from feab.analytic import welds
from feab.analytic.checks import Row, check_item, governing
from feab.analytic.registry import jsonable
from feab.discrete import Context, DiscretizationError
from feab.kernel import elements, integrate
from feab.mesh.transfer import TET_FACES, Locator

SAMPLES = 8                       # interior points per span of a weld line in the on-the-contact check
TIE = 1e-9                        # relative distance difference below which two lines share a node
METHOD = ("FE weld as a line with a throat a: force of the bonded contact cell of each line (internal nodal forces of "
          "the elements of part A at the cell nodes) per segment -> line forces -> throat stresses -> EN 1993-1-8 4.5.3.2 "
          "/ 4.7.1, optional EN 1993-1-9 / IIW fatigue")
LIMITATION = ("open root: the contact is bonded only in a strip along each weld line (width = the leg sqrt 2 a of a fillet "
              "weld or the given width); the force of a weld is the force of its cell of the strips. The resultant through "
              "all welds of a part pair is exact; the strip is a model of the weld, not a weld body. The bending moment of the "
              "throat counts for butt welds and for a joint with one open fillet line only. A linear analysis has no "
              "contact on the open root: its faces may pass through each other in compression, so the strips carry all of "
              "the compression (conservative); the CalculiX nonlinear_static analysis models the root contact (root_contact)")
LIMITATION_BONDED = ("bonded root (open_root False): the force of a weld is the force of its cell of the bonded contact "
                     "face. The resultant through all welds of a part pair is exact; the distribution along the line and "
                     "the split between the welds are those of the bonded contact (the weld root is not opened)")


class WeldError(ValueError):
    pass


# ------------------------------------------------------------------------------------------------ geometry
def boundary_nodes(tris: np.ndarray) -> np.ndarray:
    """Corner and mid-side nodes of the sides used by one face only (the boundary of the contact)."""
    sides = np.concatenate([tris[:, [0, 1, 3]], tris[:, [1, 2, 4]], tris[:, [2, 0, 5]]])
    key = np.sort(sides[:, :2], axis=1)
    _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    return np.unique(sides[cnt[inv.ravel()] == 1])


def edge_line(nodes: np.ndarray, tris_a: np.ndarray, tris_b: np.ndarray, name: str) -> np.ndarray:
    """The common edge of two face sets as a polyline through its corner and mid-side nodes (open or closed)."""
    common = np.intersect1d(np.unique(tris_a), np.unique(tris_b))
    if len(common) < 3:
        raise WeldError(f"{name}: the two faces have no common edge")
    on = np.zeros(len(nodes), bool)
    on[common] = True
    adj: dict[int, dict[int, int]] = {}
    for t in tris_a:
        for c0, c1, m in ((t[0], t[1], t[3]), (t[1], t[2], t[4]), (t[2], t[0], t[5])):
            if on[c0] and on[c1] and on[m]:
                adj.setdefault(int(c0), {})[int(c1)] = int(m)
                adj.setdefault(int(c1), {})[int(c0)] = int(m)
    if not adj:
        raise WeldError(f"{name}: the two faces have no common edge")
    if any(len(v) > 2 for v in adj.values()):
        raise WeldError(f"{name}: the common edge of the two faces branches; give the weld line as points")
    ends = [k for k, v in adj.items() if len(v) == 1]
    start = ends[0] if ends else min(adj)
    path, seen, prev, cur = [start], {start}, -1, start
    while True:
        nxt = [k for k in adj[cur] if k != prev]
        if not nxt:
            break                                              # the other end of an open edge
        k = nxt[0]
        path += [adj[cur][k], k]
        if k in seen:
            break                                              # a closed edge is back at its start
        seen.add(k)
        prev, cur = cur, k
    if len(seen) != len(adj):
        raise WeldError(f"{name}: the common edge of the two faces has more than one piece; give one weld per piece")
    return nodes[np.asarray(path)]


def project_on_line(P: np.ndarray, V: np.ndarray):
    """Nearest point of the polyline V (k, 3) for every point P (m, 3): (distance, arc length s, span index)."""
    best = np.full(len(P), np.inf)
    s = np.zeros(len(P))
    span = np.zeros(len(P), np.int64)
    cum = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(V, axis=0), axis=1))])
    for i in range(len(V) - 1):
        d = V[i + 1] - V[i]
        ll = float(d @ d)
        t = np.clip((P - V[i]) @ d / ll, 0.0, 1.0) if ll > 0 else np.zeros(len(P))
        dist = np.linalg.norm(P - (V[i] + t[:, None] * d), axis=1)
        better = dist < best
        best[better], s[better], span[better] = dist[better], cum[i] + t[better] * math.sqrt(ll), i
    return best, s, span


def point_at(V: np.ndarray, s: float) -> tuple[np.ndarray, np.ndarray]:
    """Point and unit tangent of the polyline at the arc length s."""
    seg = np.diff(V, axis=0)
    ln = np.linalg.norm(seg, axis=1)
    cum = np.concatenate([[0.0], np.cumsum(ln)])
    i = int(np.clip(np.searchsorted(cum, s, side="right") - 1, 0, len(seg) - 1))
    while ln[i] <= 0 and i > 0:
        i -= 1
    t = (s - cum[i]) / ln[i] if ln[i] > 0 else 0.0
    return V[i] + t * seg[i], seg[i] / ln[i]


def weld_lines(ctx: Context, w, name: str) -> list[np.ndarray]:
    lines = [np.asarray(ln, float) for ln in w.lines]
    for sa, sb in w.edges:
        try:
            lines.append(edge_line(ctx.mesh.nodes, ctx.faces(sa), ctx.faces(sb), f"{name}, edge {sa} / {sb}"))
        except DiscretizationError as e:
            raise WeldError(f"{name}: {e}") from None
    for i, V in enumerate(lines):
        if len(V) < 2 or float(np.linalg.norm(np.diff(V, axis=0), axis=1).sum()) <= 0:
            raise WeldError(f"{name}: line {i + 1} needs at least two different points")
    return lines


def weld_geometry(ctx: Context, w, name: str) -> dict:
    """The contact of the two parts and the lines of one weld, checked: every line lies on the boundary of the contact."""
    mesh = ctx.mesh
    try:
        ia, ib = mesh.part_index(w.parts[0]), mesh.part_index(w.parts[1])
    except Exception as e:
        raise WeldError(f"{name}: {e}") from None
    tris = mesh.interface_faces(ia, ib)
    if not len(tris):
        raise WeldError(f"{name}: the parts {w.parts[0]!r} and {w.parts[1]!r} have no common face in the mesh (a weld needs "
                        "a conforming mesh of the two touching parts)")
    x = mesh.nodes
    lines = weld_lines(ctx, w, name)
    h = float(np.mean(np.linalg.norm(x[tris[:, [1, 2, 0]]] - x[tris[:, [0, 1, 2]]], axis=2)))
    tol = 0.5 * h if w.tolerance is None else float(w.tolerance)
    bnd = boundary_nodes(tris)
    from scipy.spatial import cKDTree
    tree = cKDTree(x[bnd])
    for i, V in enumerate(lines):
        t = np.linspace(0.0, 1.0, SAMPLES + 2)
        P = np.concatenate([V[j] + t[:, None] * (V[j + 1] - V[j]) for j in range(len(V) - 1)])
        d, _ = tree.query(P)
        if d.max() > tol:
            k = int(np.argmax(d))
            raise WeldError(f"{name}: line {i + 1} is not on the edge of the contact of {w.parts[0]!r} and {w.parts[1]!r} "
                            f"(point {np.round(P[k], 6).tolist()} is {d[k]:.4g} mm from it, tolerance {tol:.4g} mm)")
    return {"ia": ia, "ib": ib, "tris": tris, "lines": lines, "h": h, "tol": tol}


# ------------------------------------------------------------------------------------------------ open weld root
ROOT_RULE = ("bonded = the contact faces whose centroid is within the strip width of a weld line of the pair, or that "
             "have a side on the line; the nodes of the bonded faces stay shared (also on the edge of the strip, the "
             "root line); every other contact node gets a copy for the elements of part A (also on the perimeter of the "
             "contact and beyond the ends of the strips), except a node that a third part uses")


def strip_width(w) -> float | None:
    """Width of the bonded strip of a weld with an open root: `width`, else the leg sqrt 2 a of a fillet weld; None =
    the whole contact (a butt weld without `width`)."""
    if w.width is not None:
        return float(w.width)
    return math.sqrt(2.0) * float(w.a) if w.type == "fillet" else None


def open_root_pieces(ctx: Context, feats: list, names: list[str] | None = None) -> tuple[list, list[dict]]:
    """Nodes to copy for the welds with an open root: [(part A index, nodes)] and one info record per part pair. The
    contact of the two parts stays bonded only in the strips of the weld lines (rule `ROOT_RULE`)."""
    mesh = ctx.mesh
    names = names or [f.name or f"Weld {i + 1}" for i, f in enumerate(feats)]
    geo = [weld_geometry(ctx, f, nm) for f, nm in zip(feats, names)]
    pairs: dict[tuple[int, int], list[int]] = {}
    for i, g in enumerate(geo):
        pairs.setdefault((min(g["ia"], g["ib"]), max(g["ia"], g["ib"])), []).append(i)
    x = mesh.nodes
    pieces, info = [], []
    for idx in pairs.values():
        flags = {bool(feats[i].open_root) for i in idx}
        if len(flags) > 1:
            raise WeldError(f"welds {', '.join(names[i] for i in idx)}: open_root must be the same for all the welds of one "
                            "part pair")
        if not flags.pop():
            continue
        ia, ib = geo[idx[0]]["ia"], geo[idx[0]]["ib"]
        if any(geo[i]["ia"] != ia for i in idx):
            raise WeldError(f"welds {', '.join(names[i] for i in idx)}: give the parts of the same joint in the same order "
                            "(attached part, base part)")
        tris = geo[idx[0]]["tris"]
        rec = {"parts": [mesh.part_names[ia], mesh.part_names[ib]], "welds": [names[i] for i in idx],
               "contact_faces": int(len(tris))}
        widths = [strip_width(feats[i]) for i in idx]
        corner = np.linalg.norm(np.cross(x[tris[:, 1]] - x[tris[:, 0]], x[tris[:, 2]] - x[tris[:, 0]]), axis=1) / 2
        rec["contact_area_mm2"] = float(corner.sum())
        if any(wd is None for wd in widths):
            info.append({**rec, "bonded_faces": int(len(tris)), "bonded_area_mm2": rec["contact_area_mm2"],
                         "duplicated_nodes": 0, "note": "a butt weld without width bonds the whole contact"})
            continue
        cen = x[tris[:, :3]].mean(axis=1)
        bonded = np.zeros(len(tris), bool)
        for i, wd in zip(idx, widths):
            tol = geo[i]["tol"]
            for V in geo[i]["lines"]:
                d_c = project_on_line(cen, V)[0]
                dk = np.stack([project_on_line(x[tris[:, k]], V)[0] for k in range(3)], axis=1)
                bonded |= (d_c <= wd) | ((dk <= tol).sum(axis=1) >= 2)
        if not bonded.any():
            raise WeldError(f"welds {', '.join(rec['welds'])}: no contact face is in the strips of the weld lines")
        kept = np.unique(tris[bonded])
        opened = np.setdiff1d(np.unique(tris), kept)
        third = (mesh.tet_part != ia) & (mesh.tet_part != ib)
        if third.any():
            opened = np.setdiff1d(opened, np.unique(mesh.tets[third]))
        pieces.append((ia, opened))
        info.append({**rec, "bonded_faces": int(bonded.sum()), "bonded_area_mm2": float(corner[bonded].sum()),
                     "strip_width_mm": [float(wd) for wd in widths], "duplicated_nodes": int(len(opened))})
    return pieces, info


# ------------------------------------------------------------------------------------------------ cells and segments
def cells(nodes: np.ndarray, cnodes: np.ndarray, lines: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Weights W (m, nl) of the contact nodes on the lines (nearest line, ties shared), distances D and arc lengths S."""
    P = nodes[cnodes]
    D = np.empty((len(P), len(lines)))
    S = np.empty_like(D)
    for j, V in enumerate(lines):
        D[:, j], S[:, j], _ = project_on_line(P, V)
    size = float(np.ptp(P, axis=0).max()) if len(P) else 1.0
    near = D <= D.min(axis=1, keepdims=True) * (1 + TIE) + TIE * size
    W = near / near.sum(axis=1, keepdims=True)
    return W, D, S


def segment_shares(tris: np.ndarray, area: np.ndarray, s: np.ndarray, L: float, ns: int, closed: bool) -> np.ndarray:
    """Shares (m, ns) of the contact nodes in ns equal segments of a line of the length L (sum 1 per node): the force of a
    node belongs to the contact faces around it, so it is spread evenly over their extent along the line (a node on the
    border of two segments goes to both, a segment shorter than an element is not empty). `tris` (nf, 6) in indices of the
    contact nodes, `area` (nf,), `s` (m,) arc lengths of the nodes on the line."""
    lo, hi = s[tris[:, :3]].min(axis=1), s[tris[:, :3]].max(axis=1)
    if closed:                                             # a face across the seam of a closed line
        seam = hi - lo > 0.5 * L
        sw = s[tris[seam, :3]]
        sw = np.where(sw < 0.5 * L, sw + L, sw)
        lo[seam], hi[seam] = sw.min(axis=1), sw.max(axis=1)
    h = L / ns
    q = np.arange(-ns if closed else 0, 2 * ns if closed else ns)
    part = np.clip(np.minimum(hi[:, None], (q + 1) * h) - np.maximum(lo[:, None], q * h), 0.0, None)
    point = hi - lo <= 1e-9 * L                             # a face normal to the line or beyond its end
    part[point] = q == np.clip((lo[point] / h).astype(np.int64), 0, ns - 1)[:, None]
    if closed:
        part = part.reshape(len(part), 3, ns).sum(axis=1)
    part *= (area / part.sum(axis=1))[:, None]
    out = np.stack([np.bincount(tris.ravel(), np.repeat(part[:, k], 6), minlength=len(s)) for k in range(ns)], axis=1)
    return out / out.sum(axis=1, keepdims=True)


def segments_of(nodes, tris, cnodes, W, D, S, lines, own, w, name) -> list[dict]:
    """Per line of the weld (indices `own` in the lines of the part pair) its segments: node weights, axes, length, the area
    centroid c of the cell and whether the bending of the throat counts (`bending`)."""
    _, a = integrate.face_geometry(nodes, tris)
    av = np.zeros((len(nodes), 3))
    at = a.sum(axis=1)                                     # area vector of each face, out of part A
    for c in range(3):
        av[:, c] = np.bincount(tris.ravel(), np.repeat(at[:, c], 6), minlength=len(nodes))
    av = av[cnodes]
    Pc = nodes[cnodes]
    local = np.searchsorted(cnodes, tris)
    out = []
    for li, j in enumerate(own):
        V = lines[j]
        Lj = float(np.linalg.norm(np.diff(V, axis=0), axis=1).sum())
        wj = W[:, j].copy()
        if w.width is not None and not getattr(w, "open_root", False):   # open root: the mesh holds only the strips
            wj[D[:, j] > w.width] = 0.0
        if not wj.any():
            raise WeldError(f"{name}: no contact node belongs to line {li + 1} (another weld line is nearer everywhere)")
        ns = int(w.segments)
        closed = float(np.linalg.norm(V[0] - V[-1])) <= 1e-9 * Lj
        share = segment_shares(local, np.linalg.norm(at, axis=1), S[:, j], Lj, ns, closed)
        bending = w.type == "butt" or (len(lines) == 1 and not closed)
        cell = W[:, j]                                       # the whole cell (a strip of nodes on the line has no side)
        cent_all = (cell[:, None] * Pc).sum(axis=0) / cell.sum()
        segs = []
        for q in range(ns):
            wq = wj * share[:, q]
            s0, s1 = q * Lj / ns, (q + 1) * Lj / ns
            p, e = point_at(V, 0.5 * (s0 + s1))
            nv = (wq[:, None] * av).sum(axis=0) if wq.any() else (wj[:, None] * av).sum(axis=0)
            nv = nv - (nv @ e) * e
            nrm = float(np.linalg.norm(nv))
            if nrm <= 0:
                raise WeldError(f"{name}: line {li + 1} is normal to the contact face")
            nv /= nrm
            c = (wq[:, None] * Pc).sum(axis=0) / wq.sum() if wq.any() else cent_all
            o = p - c
            o = o - (o @ e) * e - (o @ nv) * nv
            if np.linalg.norm(o) <= 1e-9 * Lj:
                o = p - cent_all
                o = o - (o @ e) * e - (o @ nv) * nv
            if np.linalg.norm(o) <= 1e-9 * Lj:
                if w.type == "fillet":
                    raise WeldError(f"{name}: line {li + 1}: the contact does not lie on one side of the line, so the side "
                                    "of the fillet is not known")
                o = np.cross(nv, e)
            o /= np.linalg.norm(o)
            wa = wq * (av @ nv)                            # the area of the cell: its centroid is the neutral line
            centre = (wa[:, None] * Pc).sum(axis=0) / wa.sum() if wa.sum() > 0 else c
            segs.append({"s0": s0, "s1": s1, "L": s1 - s0, "point": p, "e": e, "n": nv, "o": o, "w": wq,
                         "arm": np.cross(e, Pc - centre), "bending": bending,
                         "nodes": int(np.count_nonzero(wq))})
        out.append({"length": Lj, "segments": segs, "weights": wj})
    return out


# ------------------------------------------------------------------------------------------------ stresses and checks
def throat_stresses(f_n: float, f_o: float, f_l: float, a: float, kind: str) -> tuple[float, float, float]:
    """(sigma_perp, tau_perp, tau_par) from the line forces [N/mm]; fillet = the 45 deg throat of equal legs."""
    if kind == "butt":
        return f_n / a, f_o / a, f_l / a
    r = math.sqrt(2.0) * a
    return (f_n + f_o) / r, (f_n - f_o) / r, f_l / a


def strengths(project, w, name: str, T: np.ndarray | None = None) -> tuple[float, float, list[str]]:
    """(f_u, f_y, warnings): of the weld, else the smaller Rm, Re of the two parts; temperature-dependent materials with the
    node temperatures T of the weld lines (all assessed cases): the smallest Rm(T), Re(T) there (one strength per weld)."""
    from feab.kernel.temperature import property_at
    warns = []
    mats = [project.material_of(p) for p in w.parts]
    hot = T is not None and len(T) and any(m.temperature_table for m in mats) and (w.fu is None or w.fy is None)

    def least(m, prop, c):
        return float(np.min(property_at(m.temperature_table, prop, c, T))) if hot and m.temperature_table else c
    fu = w.fu if w.fu is not None else min(least(m, "Rm", m.Rm) for m in mats)
    fy = w.fy if w.fy is not None else min(least(m, "Re", m.Re) for m in mats)
    if hot:
        warns.append(f"temperature-dependent materials: f_u, f_y of the parts are the smallest Rm(T), Re(T) on the weld lines "
                     f"(T = {float(np.min(T)):.4g} .. {float(np.max(T)):.4g} degC over the assessed cases)"
                     + ("; the filler strength is the constant of the filler class" if w.filler else ""))
    if fu <= 0 or fy <= 0:
        raise WeldError(f"{name}: no strength: give fu and fy in the weld, or Rm and Re of the materials of "
                        f"{w.parts[0]!r} and {w.parts[1]!r}")
    if w.filler:
        try:
            fu, warn = welds.filler_strength(w.filler, fu, fy)
        except ValueError as ex:
            raise WeldError(f"{name}: {ex}") from None
        if warn:
            warns.append(warn)
    return fu, fy, warns


def _rows(sp, tp, tl, w, r, fy, steel) -> list[Row]:
    """`sp` with the bending of the throat (`_with_bending`)."""
    eq = welds.directional(sp, tp, tl)
    if w.type == "butt":
        lim = fy / w.gamma_M0
        return [Row("butt", "sqrt(s_perp^2 + 3 (t_perp^2 + t_par^2)) <= f_y / gamma_M0 (EN 1993-1-8 4.7.1: the weaker part)",
                    eq, lim, "MPa", steel)]
    return welds.directional_rows(eq, sp, r, steel)


def _with_bending(sp: float, sb: float) -> float:
    """The normal stress of the throat at its worse face: sigma_perp +- sigma_bend."""
    return sp + math.copysign(sb, sp) if sb else sp


def _sn_throat(fat, ds: list, dt: list, cycles: list, what: str) -> dict:
    """`FatigueSettings.sn_throat` with the WeldError of the assessment."""
    try:
        return fat.sn_throat(ds, dt, cycles, what)
    except ValueError as ex:
        raise WeldError(str(ex)) from None


def _fatigue(fat, sp, tp, tl) -> tuple[list[Row], dict]:
    """S-N rows of one segment: the stresses of the case are the stress range (x the spectrum fractions)."""
    ds, dt = math.hypot(sp, tp), abs(tl)
    frac, cyc = [abs(s) for s, _ in fat.spectrum], [n for _, n in fat.spectrum]
    r = _sn_throat(fat, [f * ds for f in frac], [f * dt for f in frac], cyc, "spectrum entry")
    val, lim = r.pop("value"), r.pop("limit")
    if "CV" in r:
        R_s, R_t = r.pop("R_d")
        return ([Row("fatigue", f"(Ds_S,d / Ds_R,d)^2 + (Dt_S,d / Dt_R,d)^2 <= CV = {lim:g} (IIW eq. (4.2))", val, lim, "-")],
                {"d_sigma_w": ds, "d_tau_w": dt, "CV": val, "d_sigma_R_d": R_s, "d_tau_R_d": R_t})
    return [Row("fatigue", f"D_sigma + D_tau <= {lim:g} ({fat.curve})", val, lim, "-")], {"d_sigma_w": ds, "d_tau_w": dt, **r}


def pair_root_fatigue(fat, deltas, cycles) -> dict:
    """Fatigue of the throat from case pairs: deltas = [(d sigma_perp, d tau_perp, d tau_par)] per pair, cycles = [n].
    Miner D_sigma + D_tau on the FAT curves; IIW constant amplitude (one pair only) = the CV check of eq. (4.2)."""
    ds = [math.hypot(a, b) for a, b, _ in deltas]
    dt = [abs(c) for _, _, c in deltas]
    r = _sn_throat(fat, ds, dt, cycles, "pair")
    lim = r["limit"]
    if r.pop("R_d", None) is not None:
        return {"value": r["value"], "limit": lim, "d_sigma_w": ds, "d_tau_w": dt, "CV": r["CV"],
                "title": f"(Ds_S,d / Ds_R,d)^2 + (Dt_S,d / Dt_R,d)^2 <= CV = {lim:g} (IIW eq. (4.2), one pair)"}
    return {"value": r["value"], "limit": lim, "d_sigma_w": ds, "d_tau_w": dt, "D_sigma": r["D_sigma"], "D_tau": r["D_tau"],
            "D": r["D"], "title": f"D_sigma + D_tau over the case pairs <= {lim:g} ({fat.curve})"}


# ------------------------------------------------------------------------------------------------ hot-spot at the toe
HS_FAT = {"load_carrying": 90.0, "non_load_carrying": 100.0}   # IIW-1823-07 table {3.3}-1 (fillet welds at the toe)
HS_EXPONENT = {"IIW": 0.3, "EN 1993-1-9": 0.2}                 # thickness correction (25 / t)^n for t > 25 mm
HS_FINE_RATIO = 0.6                                            # auto: fine points when h <= 0.6 t (FEA Studio rule)
HS_DEPTH = 1e-3                                                # reference points 1e-3 t below the plate surface
HS_SOURCE = ("Hobbacher A.: IIW-1823-07 (December 2008), 3.3.3 structural hot-spot stress (type 'a': surface points "
             "0.4 t / 1.0 t, sigma_hs = 1.67 sigma_0.4t - 0.67 sigma_1.0t; coarse 0.5 t / 1.5 t, 1.5 / -0.5), table {3.3}-1 "
             "FAT 90 load-carrying / 100 non-load-carrying fillet welds, 3.5 thickness correction (section and table "
             "numbers not verified against the text); Niemi E., Fricke W., Maddox S. J.: Fatigue Analysis of Welded "
             "Components - Designer's Guide to the Structural Hot-Spot Stress Approach, IIW / Woodhead 2006, 2nd ed. "
             "Springer 2018 (not verified)")


def thickness_factor(t: float, n: float) -> float:
    """f(t) = (25 / t)^n for t > 25 mm, else 1 (the reference thickness 25 mm of IIW-1823-07 3.5 / EN 1993-1-9)."""
    return (25.0 / t) ** n if t > 25.0 else 1.0


def part_boundary(mesh, ip: int) -> np.ndarray:
    """Corner triangles of the boundary of one part, its contact faces with other parts included."""
    T = mesh.tets[mesh.tet_part == ip][:, :4]
    f = T[:, TET_FACES].reshape(-1, 3)
    _, inv, cnt = np.unique(np.sort(f, axis=1), axis=0, return_inverse=True, return_counts=True)
    return f[cnt[inv.ravel()] == 1]


def ray_hit(X: np.ndarray, tri: np.ndarray, o: np.ndarray, d: np.ndarray, eps: float) -> float:
    """Nearest intersection t > eps of the ray o + t d with the triangles (Moeller-Trumbore); inf = no hit."""
    A, B, C = X[tri[:, 0]], X[tri[:, 1]], X[tri[:, 2]]
    e1, e2 = B - A, C - A
    p = np.cross(d, e2)
    det = (e1 * p).sum(axis=1)
    ok = np.abs(det) > 1e-300
    inv = np.where(ok, 1.0 / np.where(ok, det, 1.0), 0.0)
    s = o - A
    u = (s * p).sum(axis=1) * inv
    q = np.cross(s, e1)
    v = (q * d).sum(axis=1) * inv
    t = (e2 * q).sum(axis=1) * inv
    hit = ok & (u >= -1e-9) & (v >= -1e-9) & (u + v <= 1 + 1e-9) & (t > eps)
    return float(t[hit].min()) if hit.any() else math.inf


class PartLocator:
    """Element of one part that contains a point and its natural coordinates (`feab.mesh.transfer.Locator` on the part)."""

    def __init__(self, mesh, ip: int):
        self.mesh = mesh
        mask = mesh.tet_part == ip
        self.X4 = mesh.nodes[mesh.tets[mask, :4]]
        self.loc = Locator(mesh.nodes, mesh.tets, mask)

    def locate(self, P: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(elements (k,), natural coordinates (k, 3), err (k,)) of points P (k, 3): err = how far a point is outside its
        element in the sizes of the element (0 = inside)."""
        tr = self.loc.locate(np.asarray(P, float), far=None)
        return tr.elem, tr.xi, tr.distance / self.loc.size(tr.elem)


def surface_stress(S: np.ndarray, tet: np.ndarray, xi: np.ndarray, u: np.ndarray) -> np.ndarray:
    """u . sigma . u (nc,) at the natural coordinates xi of the element with the nodes tet; S (n, 6, nc) Voigt
    xx yy zz xy xz yz (nodal stresses of the part, interpolated by the tet10 shape functions)."""
    s = np.einsum("i,ijk->jk", elements.tet10_N(*xi), S[tet])
    return (u[0] ** 2 * s[0] + u[1] ** 2 * s[1] + u[2] ** 2 * s[2]
            + 2 * (u[0] * u[1] * s[3] + u[0] * u[2] * s[4] + u[1] * u[2] * s[5]))


def toe_geometry(loc: PartLocator, btri: np.ndarray, p: np.ndarray, u: np.ndarray, inward: np.ndarray, leg: float,
                 t_given: float | None, points: str) -> dict:
    """Toe of one plate at the line point p: toe = p + leg u (u along the plate surface, away from the weld), the plate
    thickness t (given, or a ray from the surface along `inward` to the other side of the part), the reference points of
    the IIW type 'a' extrapolation at 0.4 t / 1.0 t (or 0.5 t / 1.5 t) and their elements."""
    X = loc.mesh.nodes
    toe = p + leg * u
    size = float(np.linalg.norm(np.ptp(loc.X4.reshape(-1, 3), axis=0)))
    if t_given:
        t, t_src = float(t_given), "given"
    else:
        off = 1e-6 * size
        t = ray_hit(X, btri, toe + 0.25 * leg * u - off * inward, inward, 10 * off) - off
        t_src = "ray through the part"
    rec = {"toe": toe, "u": u, "inward": inward, "t": t, "t_source": t_src, "leg": leg, "ok": bool(np.isfinite(t))}
    if not rec["ok"]:
        rec["reason"] = "no plate thickness: the ray from the toe does not leave the part"
        return rec
    for scheme in (("fine", "coarse") if points == "auto" else (points,)):
        a1, a2, w1, w2 = welds.HOTSPOT[scheme]
        pts = [toe + a * t * u + HS_DEPTH * t * inward for a in (a1, a2)]
        els, xis, err = loc.locate(np.array(pts))
        h = float(np.mean([np.mean(np.linalg.norm(np.diff(X[loc.mesh.tets[el, [0, 1, 2, 3, 0]]], axis=0), axis=1))
                           for el in els]))
        rec.update(scheme=scheme, points=pts, elements=[int(el) for el in els], xi=list(xis), weights=(w1, w2),
                   h=h, ok=bool((err <= 1e-6).all()))
        if points != "auto" or h <= HS_FINE_RATIO * t:
            break
    if not rec["ok"]:
        rec["reason"] = "a reference point is outside the part (the plate is shorter than the extrapolation points)"
    return rec


def hot_spot_values(rec: dict, S: np.ndarray, tets: np.ndarray) -> tuple[np.ndarray, list[np.ndarray]]:
    """(sigma_hs (nc,), [sigma at the two points]) of a toe record."""
    sig = [surface_stress(S, tets[el], xi, rec["u"]) for el, xi in zip(rec["elements"], rec["xi"])]
    w1, w2 = rec["weights"]
    return w1 * sig[0] + w2 * sig[1], sig


def _toe_public(item: dict) -> dict:
    rec = item["rec"]
    out = {k: rec[k] for k in ("toe", "u", "inward", "t", "t_source", "leg", "ok", "scheme", "points", "weights", "h",
                               "elements", "reason") if k in rec}
    if "fat" in item:
        out["fat"] = item["fat"]
    return out


def _hot_spot_case(items: list[dict], ci: int, fat, lim: float) -> tuple[list[dict], list[Row]]:
    """Hot-spot values of one segment in the case ci and, with a spectrum, the damage row (range = the case - zero)."""
    out, D_max, gov = [], None, None
    g = fat.gamma_Ff * fat.gamma_Mf
    for it in items:
        rec = it["rec"]
        e = {"plate": it["plate"], "part": it["part"], "ok": rec["ok"]}
        if rec["ok"]:
            s = float(it["sigma_hs"][ci])
            e.update(sigma_hs=s, sigma_points=[float(x[ci]) for x in it["sigma_points"]], scheme=rec["scheme"],
                     t=rec["t"], h=rec["h"], fat=it["fat"])
            if fat.spectrum:
                D = welds.damage([abs(x) * abs(s) for x, _ in fat.spectrum], [n for _, n in fat.spectrum], it["fat"], False,
                                 fat.curve, g, fat.amplitude)
                e["D"] = D
                if D_max is None or D > D_max:
                    D_max, gov = D, e
        out.append(e)
    rows = []
    if D_max is not None:
        rows.append(Row("hot_spot_fatigue", f"D_hs <= {lim:g} (structural hot-spot stress at the toe, {fat.curve}, FAT "
                        f"{gov['fat']:.4g}, {gov['plate']} plate)", D_max, lim, "-"))
    return out, rows


def _pair_fatigue(pairs, lsegs, state, toes, sel, fat, lim) -> dict:
    """Miner fatigue of every segment over the case pairs: the throat stress differences and, with hot-spot, the toe
    hot-spot stress differences; the governing segment."""
    cyc = [n for _, _, n in pairs]
    g = fat.gamma_Ff * fat.gamma_Mf
    segs, gov = [], None
    for li, lw in enumerate(lsegs):
        for q, sg in enumerate(lw["segments"]):
            zero = (0.0, 0.0, 0.0, 0.0)
            diffs = [tuple(x - y for x, y in zip(state[(li, q, a)], state[(li, q, b)] if b else zero)) for a, b, _ in pairs]
            deltas = [(_with_bending(dp, abs(db)), dq, dl) for dp, dq, dl, db in diffs]
            root = pair_root_fatigue(fat, deltas, cyc)
            root["deltas"] = [list(d) for d in deltas]
            root["utilization"] = root["value"] / root["limit"] if root["limit"] else math.inf
            ent = {"line": li + 1, "segment": q + 1, "s0_mm": sg["s0"], "s1_mm": sg["s1"], "root": root, "toes": [],
                   "utilization": root["utilization"], "governing": "fatigue_pairs"}
            for it in toes.get((li, q), []):
                if not it["rec"]["ok"]:
                    continue
                s = it["sigma_hs"]
                ds = [abs(float(s[sel.index(a)]) - (float(s[sel.index(b)]) if b else 0.0)) for a, b, _ in pairs]
                D = welds.damage(ds, cyc, it["fat"], False, fat.curve, g, fat.amplitude)
                t = {"plate": it["plate"], "part": it["part"], "ranges": ds, "fat": it["fat"], "D": D,
                     "utilization": D / lim if lim else math.inf}
                ent["toes"].append(t)
                if t["utilization"] > ent["utilization"]:
                    ent["utilization"], ent["governing"] = t["utilization"], "hot_spot_fatigue_pairs"
            segs.append(ent)
            if gov is None or ent["utilization"] > gov["utilization"]:
                gov = ent
    return {"pairs": [{"case_a": a, "case_b": b or None, "cycles": n} for a, b, n in pairs], "segments": segs,
            "governing": gov, "utilization": gov["utilization"] if gov else 0.0, "limit_toe": lim,
            "convention": "range = stresses of case_a - stresses of case_b (case_b empty = zero); Miner sum over the pairs"}


# ------------------------------------------------------------------------------------------------ the assessment
def weld_features(analysis) -> list:
    return [f for f in getattr(analysis, "connections", []) if getattr(f, "KIND", "") == "weld"]


def _contact_state(mesh, st, fixed: np.ndarray, ia: int, ib: int, tris: np.ndarray, lines: list) -> dict:
    """Weld cells and forces at the contact nodes of the part pair (ia, ib): the force of B on A there (nodes, 3, nc), the
    force through the whole contact and the equilibrium of part A (contact + loads and reactions on the rest of A, checked
    only when A touches no other part, else the other contacts carry a part of it)."""
    n = len(mesh.nodes)
    Fext = st.Fext.reshape(n, 3, -1)
    cnodes = np.unique(tris)
    W, D, S = cells(mesh.nodes, cnodes, lines)
    mA = mesh.tet_part == ia
    FAc = st.forces_at(cnodes, ia)                                       # (m, 3, nc) force of B on A at the contact nodes
    F_contact = FAc.sum(axis=0)                                          # (3, nc)
    face_area = np.linalg.norm(integrate.face_geometry(mesh.nodes, tris)[1].sum(axis=1), axis=1)
    node_area = np.bincount(tris[:, 3:].ravel(), np.repeat(face_area / 3, 3), minlength=n)[cnodes]    # tri6: the mid-side nodes
    from feab.post.bolt_assessment import interface_nodes
    a_nodes = np.unique(mesh.tets[mA])
    alone = not len(interface_nodes(mesh, mA, ~mA & (mesh.tet_part != ib)))          # A touches no part but B
    rest = np.setdiff1d(a_nodes, cnodes)
    rf = rest[fixed[rest].any(axis=1)]                                   # reactions R = F_int - F_ext on the fixed dofs only
    FR = Fext[rest]
    FR[np.searchsorted(rest, rf)] += np.where(fixed[rf][:, :, None], st.forces_at(rf) - Fext[rf], 0.0)
    F_rest = FR.sum(axis=0)
    scale_pair = np.maximum(np.abs(F_rest).sum(axis=0) + np.abs(F_contact).sum(axis=0), 1.0)
    return {"tris": tris, "cnodes": cnodes, "W": W, "D": D, "S": S, "FAc": FAc, "F_contact": F_contact, "alone": alone,
            "F_rest": F_rest, "scale_pair": scale_pair, "node_area": node_area}


def _weld_pairs(f, name: str, cmd_pairs, own_pairs: list, sel: list[str], wwarn: list[str]) -> list:
    """The case pairs of the fatigue of one weld: the command pairs, else those of the weld (the unassessed cases dropped)."""
    fat_s = f.fatigue
    if fat_s is None:
        if cmd_pairs:
            wwarn.append("no fatigue settings: the pairs are not assessed for this weld")
        return []
    w_pairs = cmd_pairs if cmd_pairs is not None else own_pairs
    outside = sorted({c for a_, b_, _ in w_pairs for c in (a_, b_) if c and c not in sel})
    if outside:
        wwarn.append(f"fatigue pairs not assessed: the case(s) {', '.join(outside)} are not assessed")
        return []
    if not fat_s.spectrum and not w_pairs:
        raise WeldError(f"{name}: fatigue: give the spectrum [(fraction, cycles)] or the pairs [(case_a, case_b, cycles)]")
    return w_pairs


def _hot_spot_toes(mesh, st, f, ia: int, ib: int, lsegs: list[dict], wwarn: list[str]) -> tuple[dict, dict | None]:
    """Toes of the hot-spot stress (fillet welds), per line and segment: {(line, segment): [{plate, part, rec, fat,
    sigma_hs, sigma_points}]} and the parameters of the extrapolation (None without hot-spot)."""
    fat_s = f.fatigue
    hs = fat_s.hot_spot if fat_s is not None else None
    if hs is not None and f.type != "fillet":
        wwarn.append("hot-spot stress: only for fillet welds; not assessed")
        hs = None
    toes: dict[tuple[int, int], list[dict]] = {}
    if hs is None:
        return toes, None
    hp = {"hs": hs, "exp": hs.thickness_exponent if hs.thickness_exponent is not None else HS_EXPONENT[fat_s.curve],
          "fat": hs.fat if hs.fat is not None else HS_FAT[hs.detail],
          "leg": hs.leg if hs.leg is not None else math.sqrt(2.0) * f.a}
    plates = [("base", ib, hs.t_base), ("attached", ia, hs.t_attached)]
    plates = [x for x in plates if hs.plates in ("both", x[0])]
    locs = {ip: (PartLocator(mesh, ip), part_boundary(mesh, ip)) for _, ip, _ in plates}
    for li, lw in enumerate(lsegs):
        for q, sg in enumerate(lw["segments"]):
            lst = []
            for plate, ip, t_given in plates:
                u, inward = (sg["o"], sg["n"]) if plate == "base" else (-sg["n"], -sg["o"])
                rec = toe_geometry(*locs[ip], np.asarray(sg["point"]), u, inward, hp["leg"], t_given, hs.points)
                item = {"plate": plate, "part": mesh.part_names[ip], "rec": rec}
                if rec["ok"]:
                    item["fat"] = hp["fat"] * thickness_factor(rec["t"], hp["exp"])
                    item["sigma_hs"], item["sigma_points"] = hot_spot_values(rec, st.part(ip)[0], mesh.tets)   # stresses of the part alone
                else:
                    wwarn.append(f"hot-spot, line {li + 1} segment {q + 1}, {plate} plate: {rec['reason']}")
                lst.append(item)
            toes[(li, q)] = lst
    return toes, hp


def _case_segments(ci: int, cn: str, lsegs: list[dict], FAc: np.ndarray, f, r: dict, fy: float, steel: bool, toes: dict,
                   hs_lim: float, state: dict) -> tuple[list[dict], dict | None, np.ndarray]:
    """The segment rows of the case ci, the governing row and the sum of the segment forces; the throat stresses of the
    segments go to `state` for the fatigue of the case pairs."""
    fat_s = f.fatigue
    rows_out, gov = [], None
    seg_sum = np.zeros(3)
    for li, lw in enumerate(lsegs):
        for q, sg in enumerate(lw["segments"]):
            Fs = (sg["w"][:, None] * FAc[:, :, ci]).sum(axis=0)
            seg_sum += Fs
            f_n, f_o, f_l = (float(Fs @ sg[k]) / sg["L"] for k in ("n", "o", "e"))
            sp, tp, tl = throat_stresses(f_n, f_o, f_l, f.a, f.type)
            m = float((sg["w"][:, None] * sg["arm"] * FAc[:, :, ci]).sum()) / sg["L"]      # e . ((x - c) x F)
            sb = 6.0 * m / f.a ** 2 if sg["bending"] else 0.0                               # signed, for the ranges
            state[(li, q, cn)] = (sp, tp, tl, sb)
            sw = _with_bending(sp, abs(sb))
            rows = _rows(sw, tp, tl, f, r, fy, steel)
            fat = None
            if fat_s is not None and fat_s.spectrum:
                fr, fat = _fatigue(fat_s, sw, tp, tl)
                rows += fr
            hs_out = None
            if (li, q) in toes:
                hs_out, hs_rows = _hot_spot_case(toes[(li, q)], ci, fat_s, hs_lim)
                rows += hs_rows
            gr = governing(rows)
            row = {"line": li + 1, "segment": q + 1, "s0_mm": sg["s0"], "s1_mm": sg["s1"], "point": sg["point"],
                   "nodes": sg["nodes"], "F_N": Fs, "f_n_N_mm": f_n, "f_o_N_mm": f_o, "f_l_N_mm": f_l,
                   "m_N_mm_mm": m, "sigma_perp": sp, "sigma_bend": abs(sb), "tau_perp": tp, "tau_par": tl,
                   "sigma_eq": welds.directional(sw, tp, tl),
                   "utilization": gr.utilization if gr else 0.0, "governing": gr.key if gr else None,
                   "checks": [x.to_dict() for x in rows]}
            if fat is not None:
                row["fatigue"] = fat
            if hs_out is not None:
                row["hot_spot"] = hs_out
            rows_out.append(row)
            if gov is None or row["utilization"] > gov["utilization"]:
                gov = row
    return rows_out, gov, seg_sum


def _case_entry(ci: int, f, rows_out: list[dict], gov: dict | None, seg_sum: np.ndarray, F_weld: np.ndarray, cs: dict,
                single: bool) -> dict:
    """Result of one case of a weld: segments, governing segment, the checks of the sums of the forces and of the
    equilibrium of part A, and the share of the weld in the force through the contact."""
    F_contact, scale_pair = cs["F_contact"], cs["scale_pair"]
    Fw = F_weld[:, ci]
    sc = float(scale_pair[ci])
    checks = [check_item("sum of the segment forces - force of the weld cells [N]",
                         float(np.linalg.norm(seg_sum - Fw)), 1e-9 * sc)]
    if single and (f.width is None or f.open_root):
        checks.append(check_item("force of the weld - force through the whole contact [N]",
                                 float(np.linalg.norm(Fw - F_contact[:, ci])), 1e-9 * sc))
    cw = []
    if cs["alone"]:
        checks.append(check_item(f"equilibrium of {f.parts[0]}: contact + loads and reactions on the rest [N]",
                                 float(np.linalg.norm(F_contact[:, ci] + cs["F_rest"][:, ci])), 1e-6 * sc))
    else:
        cw.append(f"{f.parts[0]} touches other parts too: its equilibrium is not checked against the weld")
    share = float(np.linalg.norm(Fw)) / max(float(np.linalg.norm(F_contact[:, ci])), 1e-300)
    if (f.width is not None and not f.open_root and float(np.linalg.norm(F_contact[:, ci])) > 1e-9 * sc
            and share < 0.99):
        cw.append(f"the strip of width {f.width:g} mm carries {100 * share:.3g} % of the force through the "
                  "bonded contact: the rest goes through the contact outside the strip, so the weld stresses are "
                  "too low")
    return {"segments": rows_out, "governing": gov, "utilization": gov["utilization"] if gov else 0.0,
            "F_weld_N": Fw, "F_contact_N": F_contact[:, ci], "share_of_contact": share,
            "self_check": checks, "ok": all(c["ok"] for c in checks), "warnings": cw}


def _hot_spot_info(hp: dict, toes: dict, hs_lim: float, wwarn: list[str]) -> dict:
    """The hot-spot part of a weld result; adds the limitation of the line weld to the warnings."""
    wwarn.append("hot-spot stress from a line weld without a weld body: the stiffening of the weld profile is "
                 "not modelled, so the structural hot-spot stress can be lower than with a modelled weld "
                 "(non-conservative); check critical toes with a weld-body model or a local reference")
    hs = hp["hs"]
    return {"detail": hs.detail, "fat": hp["fat"], "thickness_exponent": hp["exp"], "limit": hs_lim,
            "points": hs.points, "leg_mm": hp["leg"], "source": HS_SOURCE,
            "toes": [{"line": li + 1, "segment": q + 1, "plate": it["plate"], "part": it["part"], **_toe_public(it)}
                     for (li, q), lst in toes.items() for it in lst]}


def _assess_weld(project, mesh, st, sel: list[str], f, name: str, g: dict, lsegs: list[dict], cs: dict, ia: int, ib: int,
                 single: bool, cmd_pairs, own_pairs: list, T: np.ndarray | None = None) -> tuple[dict, list[dict], list[str]]:
    """(result of one weld, rows of the table, warnings): strengths and resistances, fatigue pairs, toes, every case
    and the fatigue of the case pairs."""
    from feab.post.bolt_assessment import worst_case
    Tw = None if T is None else T[np.unique(np.concatenate([cs["cnodes"][lw["weights"] != 0] for lw in lsegs]))].ravel()
    fu, fy, wwarn = strengths(project, f, name, Tw)
    steel = f.base_material == "steel"
    if not steel:
        wwarn.append("not steel: EN 1993-1-8 does not apply; rows informative")
    if f.type == "fillet" and f.a < 3.0:
        wwarn.append("a < 3 mm (EN 1993-1-8, 4.5.2)")
    # beta_w of table 4.1 belongs to the grade of the steel: the yield strength at 20 degC, not Re(T)
    grade = f.fy if f.fy is not None else min(project.material_of(p).Re for p in f.parts)
    r = welds.resistances(fu, grade, f.gamma_M2, f.beta_w)
    if f.type == "fillet" and any(sg["bending"] for lw in lsegs for sg in lw["segments"]):
        wwarn.append("one fillet line carries the joint alone: the bending of its throat (root in tension) counts as "
                     "sigma_bend; EN 1993-1-8, 4.12 asks to avoid such an eccentric one-sided weld")
    if f.type == "butt":
        area = sum(float((lw["weights"] * cs["node_area"]).sum()) for lw in lsegs)
        throat = f.a * sum(lw["length"] for lw in lsegs)
        if throat > 1.1 * area:
            wwarn.append(f"the throat area a L = {throat:.4g} mm^2 is larger than the contact that belongs to the weld "
                         f"({area:.4g} mm^2): a is too large (two lines of one butt weld share the thickness), the stresses are "
                         "too low")
    FAc = cs["FAc"]
    F_weld = sum((lw["weights"][:, None, None] * FAc).sum(axis=0) for lw in lsegs)
    fat_s = f.fatigue
    w_pairs = _weld_pairs(f, name, cmd_pairs, own_pairs, sel, wwarn)
    toes, hp = _hot_spot_toes(mesh, st, f, ia, ib, lsegs, wwarn)
    hs_lim = fat_s.damage_limit() if fat_s is not None else 1.0
    state: dict[tuple[int, int, str], tuple[float, float, float]] = {}
    per_case, table = {}, []
    for ci, cn in enumerate(sel):
        rows_out, gov, seg_sum = _case_segments(ci, cn, lsegs, FAc, f, r, fy, steel, toes, hs_lim, state)
        per_case[cn] = _case_entry(ci, f, rows_out, gov, seg_sum, F_weld, cs, single)
        table.append({"weld": name, "case": cn, "utilization": per_case[cn]["utilization"],
                      "governing": gov["governing"] if gov else None,
                      "line": gov["line"] if gov else None, "segment": gov["segment"] if gov else None,
                      "s0_mm": gov["s0_mm"] if gov else None})
    worst = worst_case(per_case)
    fp = None
    if w_pairs:
        fp = _pair_fatigue(w_pairs, lsegs, state, toes, sel, fat_s, hs_lim)
        if fp["utilization"] > worst[1]:
            worst = ("fatigue pairs", fp["utilization"])
        gp = fp["governing"]
        table.append({"weld": name, "case": "fatigue pairs", "utilization": fp["utilization"],
                      "governing": gp["governing"] if gp else None, "line": gp["line"] if gp else None,
                      "segment": gp["segment"] if gp else None, "s0_mm": gp["s0_mm"] if gp else None})
    hs_info = _hot_spot_info(hp, toes, hs_lim, wwarn) if toes else None
    entry = {"parts": list(f.parts), "type": f.type, "a_mm": f.a, "f_u": fu, "f_y": fy, **r,
             "root": "open" if f.open_root else "bonded",
             "strip_width_mm": strip_width(f) if f.open_root else None,
             "lines": [{"length_mm": lw["length"], "points": g["lines"][k],
                        "cell_nodes": int(np.count_nonzero(lw["weights"]))} for k, lw in enumerate(lsegs)],
             "tolerance_mm": g["tol"], "cases": per_case, "fatigue_pairs": fp, "hot_spot": hs_info,
             "warnings": wwarn, "utilization": worst[1], "governing_case": worst[0]}
    return entry, table, wwarn


def assess(project, mesh, analysis, dm, results, cases: list[str] | None = None, pairs=None) -> dict:
    """Assessment of every weld of a solved static analysis; see the module text. `pairs` = [(case_a, case_b, cycles)]
    replaces `fatigue.pairs` of every weld with fatigue settings."""
    from feab.post.bolt_assessment import CaseState, check_pairs, select_cases
    feats = weld_features(analysis)
    if not feats:
        raise WeldError(f"analysis {analysis.name!r} has no weld (connection 'weld')")
    names = list(results.case_names)
    sel, kc = select_cases(names, cases, WeldError)
    wnames = [f.name or f"Weld {i + 1}" for i, f in enumerate(feats)]
    try:
        cmd_pairs = check_pairs(pairs, sel, "pairs") if pairs else None
        weld_pairs = [check_pairs(f.fatigue.pairs, names, f"{nm}: fatigue.pairs") if f.fatigue is not None else []
                      for f, nm in zip(feats, wnames)]
    except ValueError as ex:
        raise WeldError(str(ex)) from None
    from feab.mesh import MeshError, split
    try:
        mesh = split.model_mesh(mesh, dm)                       # the mesh with the copied nodes of the open weld roots
    except MeshError as e:
        raise WeldError(str(e)) from None
    if len(results.U) != len(mesh.nodes):
        raise WeldError("the results belong to another mesh")
    ctx = Context(project, mesh, 0)
    nodes, n = mesh.nodes, len(mesh.nodes)
    geo = [weld_geometry(ctx, f, nm) for f, nm in zip(feats, wnames)]
    # ---- the part pairs: the contact cells are shared by all lines of all welds of a pair
    by_pair: dict[tuple[int, int], list[int]] = {}
    for i, g in enumerate(geo):
        by_pair.setdefault((g["ia"], g["ib"]), []).append(i)
    for (ia, ib), idx in by_pair.items():
        if (ib, ia) in by_pair:
            raise WeldError(f"welds {', '.join(wnames[i] for i in idx + by_pair[(ib, ia)])}: give the parts of the same joint "
                            "in the same order (attached part, base part)")
    st = CaseState(mesh, dm, results, kc, WeldError)
    from feab.kernel.temperature import result_temperatures
    Tn = result_temperatures(results.info, getattr(results, "dT", None), n, len(names))   # temperature-dependent materials
    Tn = None if Tn is None else Tn[:, kc]
    fixed = np.asarray(dm.fixed[:3 * n], bool).reshape(n, 3)
    out, table, warnings = {}, [], []
    for (ia, ib), idx in by_pair.items():
        tris = geo[idx[0]]["tris"]
        lines, owner = [], []
        for i in idx:
            lines += geo[i]["lines"]
            owner += [i] * len(geo[i]["lines"])
        cs = _contact_state(mesh, st, fixed, ia, ib, tris, lines)
        for i in idx:
            f, name = feats[i], wnames[i]
            own = [j for j, o in enumerate(owner) if o == i]
            lsegs = segments_of(nodes, tris, cs["cnodes"], cs["W"], cs["D"], cs["S"], lines, own, f, name)
            out[name], rows, wwarn = _assess_weld(project, mesh, st, sel, f, name, geo[i], lsegs, cs, ia, ib, len(idx) == 1,
                                                  cmd_pairs, weld_pairs[i], Tn)
            table += rows
            warnings += [f"{name}: {x}" for x in wwarn]
    roots = {bool(f.open_root) for f in feats}
    lim_text = " / ".join(([LIMITATION] if True in roots else []) + ([LIMITATION_BONDED] if False in roots else []))
    return jsonable({"analysis": analysis.name, "cases": sel, "method": METHOD, "limitation": lim_text,
                      "open_root": {k: v for k, v in (dm.info.get("open_root") or {}).items() if k != "original_of_extra"}
                      or None,
                      "convention": "F = force of the base part B on the attached part A through the weld; n out of A into "
                                    "B, o in the contact plane towards the side of the fillet, e along the line; line "
                                    "forces in N/mm, stresses in MPa",
                      "welds": out, "table": table, "warnings": warnings})
