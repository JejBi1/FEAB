"""Mesh convergence: Richardson extrapolation, observed order of accuracy and the grid convergence index (GCI).

The procedure of Celik et al. (2008), after Roache (1994, 1997), on the three finest meshes of a series:
- representative element size h = (V / N)^(1/3) (V volume, N elements), h1 < h2 < h3 (1 = finest), r21 = h2 / h1,
  r32 = h3 / h2;
- eps21 = phi2 - phi1, eps32 = phi3 - phi2, convergence ratio R = eps21 / eps32 (0 < R < 1 monotone convergence,
  -1 < R < 0 oscillatory convergence, R >= 1 monotone divergence, R <= -1 oscillatory divergence);
- observed order p from p = |ln|eps32 / eps21| + q(p)| / ln r21, q(p) = ln((r21^p - s) / (r32^p - s)),
  s = sign(eps32 / eps21), solved by fixed-point iteration (q = 0 for a constant ratio);
- extrapolated value phi_ext = (r21^p phi1 - phi2) / (r21^p - 1), approximate relative error e_a = |(phi1 - phi2) / phi1|,
  GCI_fine = Fs e_a / (r21^p - 1) with the safety factor Fs = 1.25 (three meshes or more);
- two meshes only: p = the theoretical order of the quantity (assumed, not observed) and Fs = 3.0.
The asymptotic range is accepted when the convergence is monotone and the observed p is within ASYMPTOTIC_REL of the
theoretical order; Roache's check GCI32 = r21^p GCI21 is reported as `asymptotic_ratio` (it is near 1 by construction
when p is observed from the same three meshes, so FEAB does not use it alone).
"""
from __future__ import annotations

import math

import numpy as np

FS_THREE = 1.25
FS_TWO = 3.0
ASYMPTOTIC_REL = 0.25      # observed order within 25 % of the theoretical order
SINGULAR_P = 0.5           # an observed order below 0.5 = no convergence (a singularity)
# theoretical order of the error of quadratic tetrahedra (tet10) on a smooth solution (Strang and Fix 1973)
THEORETICAL_ORDER = {"displacement": 3.0, "stress": 2.0, "frequency": 4.0}


def observed_order(h: tuple[float, float, float], phi: tuple[float, float, float]) -> dict:
    """p, R and the class of the convergence of three values (finest first)."""
    h1, h2, h3 = h
    p1, p2, p3 = phi
    e21, e32 = p2 - p1, p3 - p2
    scale = max(abs(p1), abs(p2), abs(p3), 1e-300)
    if abs(e21) <= 1e-14 * scale and abs(e32) <= 1e-14 * scale:
        return {"R": 0.0, "class": "converged", "p": math.inf}
    if abs(e32) <= 1e-14 * scale:
        return {"R": math.inf, "class": "monotone_divergence", "p": None}
    R = e21 / e32
    if abs(e21) <= 1e-14 * scale:
        return {"R": 0.0, "class": "converged", "p": math.inf}
    kind = ("monotone_convergence" if 0 < R < 1 else "oscillatory_convergence" if -1 < R < 0 else
            "monotone_divergence" if R >= 1 else "oscillatory_divergence")
    r21, r32 = h2 / h1, h3 / h2
    s = 1.0 if e32 / e21 > 0 else -1.0
    q, p = 0.0, 1.0
    for _ in range(200):
        p_new = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)
        try:
            q = math.log((r21 ** p_new - s) / (r32 ** p_new - s))
        except (ValueError, ZeroDivisionError, OverflowError):
            break
        if abs(p_new - p) <= 1e-12 * max(1.0, p_new):
            p = p_new
            break
        p = p_new
    if kind.endswith("divergence"):                     # the formula of p holds for a convergence only
        p = -abs(math.log(abs(e32 / e21))) / math.log(r21) if r21 > 1 else None
    return {"R": R, "class": kind, "p": p}


def gci(h: list[float], phi: list[float], theoretical: float) -> dict:
    """Richardson extrapolation and GCI of a series (h, phi in any order of h; at least two values)."""
    order = sorted(range(len(h)), key=lambda i: h[i])
    hs, ps = [h[i] for i in order], [phi[i] for i in order]
    out: dict = {"theoretical_order": theoretical, "warnings": []}
    if len(hs) < 2:
        raise ValueError("a convergence check needs at least two meshes")
    if any(b / a < 1.0 + 1e-6 for a, b in zip(hs, hs[1:])):
        raise ValueError(f"two meshes of the series have the same representative element size (h = {hs}): the mesher "
                         "did not refine (the size is limited by the geometry); start from a smaller size")
    r21 = hs[1] / hs[0]
    out["r21"] = r21
    if r21 < 1.3:
        out["warnings"].append(f"the refinement ratio r21 = {r21:.3g} is below 1.3 (Celik et al. 2008 recommend > 1.3)")
    if len(hs) == 2:
        p, fs = theoretical, FS_TWO
        out.update(p=p, p_assumed=True, safety_factor=fs, convergence="unknown (two meshes)", asymptotic=None)
    else:
        oo = observed_order((hs[0], hs[1], hs[2]), (ps[0], ps[1], ps[2]))
        fs = FS_THREE
        out.update(p=oo["p"], p_assumed=False, safety_factor=fs, convergence=oo["class"], R=oo["R"], r32=hs[2] / hs[1])
        if len(hs) > 3:                                    # the order of every further triplet, coarser ones last
            out["p_triplets"] = [observed_order((hs[i], hs[i + 1], hs[i + 2]), (ps[i], ps[i + 1], ps[i + 2]))["p"]
                                 for i in range(len(hs) - 2)]
        p = oo["p"]
        if oo["class"] == "converged":
            out.update(extrapolated=ps[0], gci_fine=0.0, error_extrapolated=0.0, asymptotic=True)
            out["values_finest_first"], out["h_finest_first"] = ps, hs
            return out
        if oo["class"].endswith("divergence") or p is None or p < SINGULAR_P:
            out["asymptotic"] = False
            out["singular"] = True
            out["warnings"].append(f"no convergence ({oo['class']}, observed order {p if p is None else round(p, 3)}): "
                                   "the value grows with the refinement - a singularity (support edge, point load, sharp "
                                   "re-entrant edge) or a mesh far from the asymptotic range")
            out["values_finest_first"], out["h_finest_first"] = ps, hs
            return out
        if oo["class"] == "oscillatory_convergence":
            out["warnings"].append("oscillatory convergence: the extrapolation and the GCI are uncertain")
        out["asymptotic"] = oo["class"] == "monotone_convergence" and abs(p - theoretical) <= ASYMPTOTIC_REL * theoretical
        if not out["asymptotic"]:
            out["warnings"].append(f"the observed order {p:.3g} is not within {ASYMPTOTIC_REL:.0%} of the theoretical order "
                                   f"{theoretical:g}: the meshes are not in the asymptotic range")
    rp = r21 ** p
    ext = (rp * ps[0] - ps[1]) / (rp - 1)
    ea = abs((ps[0] - ps[1]) / ps[0]) if ps[0] else math.inf
    g21 = fs * ea / (rp - 1)
    out.update(extrapolated=ext, error_approximate=ea, error_extrapolated=abs((ext - ps[0]) / ext) if ext else math.inf,
               gci_fine=g21, band=[ps[0] - abs(ps[0]) * g21, ps[0] + abs(ps[0]) * g21])
    if len(hs) >= 3:
        r32 = hs[2] / hs[1]
        ea32 = abs((ps[1] - ps[2]) / ps[1]) if ps[1] else math.inf
        g32 = fs * ea32 / (r32 ** p - 1)
        out["gci_32"] = g32
        out["asymptotic_ratio"] = g32 / (rp * g21) if g21 > 0 else None
    out["values_finest_first"], out["h_finest_first"] = ps, hs
    return out


# ------------------------------------------------------------------------------------------------ the quantities of a series
class ConvergenceError(ValueError):
    """The quantity cannot be taken from the result (the text is the message of the session command)."""


def result_points(res, mesh) -> np.ndarray:
    """Coordinates of the rows of a nodal result: the mesh nodes, then the copied nodes of an opened contact (their
    original nodes, `info.open_root.original_of_extra`)."""
    n = len(mesh.nodes)
    rows = getattr(res, "vm", getattr(res, "U", None))
    m = n if rows is None else rows.shape[0]
    if m == n:
        return mesh.nodes
    extra = (res.info.get("open_root") or {}).get("original_of_extra") or []
    if len(extra) != m - n:
        raise ConvergenceError("the result has more rows than its mesh and no record of the copied nodes")
    return np.concatenate([mesh.nodes, mesh.nodes[np.asarray(extra, np.int64)]])


def case_index(res, case: str) -> int:
    """Index of the load case `case` of a result ('' = the only one)."""
    names = list(res.case_names)
    if case:
        if case not in names:
            raise ConvergenceError(f"no load case {case!r} (cases: {', '.join(names)})")
        return names.index(case)
    if len(names) != 1:
        raise ConvergenceError(f"the result has {len(names)} load cases: choose one with case ({', '.join(names)})")
    return 0


def pick_peaks(values: np.ndarray, X: np.ndarray, count: int, radius: float, largest: bool = True) -> list[int]:
    """Indices of the `count` largest (smallest) finite values, best first, whose points X are at least `radius` apart
    (greedy; the points near a pick are struck off with a k-d tree)."""
    from scipy.spatial import cKDTree
    v = np.where(np.isfinite(values), values, -np.inf if largest else np.inf)
    tree = cKDTree(X)
    taken = np.zeros(len(v), bool)
    out: list[int] = []
    for i in np.argsort(-v if largest else v, kind="stable"):
        if taken[i] or not np.isfinite(v[i]):
            continue
        out.append(int(i))
        if len(out) >= count:
            break
        if radius > 0:
            taken[tree.query_ball_point(X[i], radius * (1.0 - 1e-12))] = True     # a point exactly radius away stays
    return out


def scale_mesh_settings(d: dict, f: float, refine: str) -> dict:
    """The mesh settings `d` (dumped, changed in place) with the sizes of the refinement spheres and face sizes divided by
    f; refine 'global': also the global size, the minimum size and the part sizes."""
    for sp in d["spheres"]:
        sp["size"] /= f
    for fs in d["face_sizes"]:
        fs["size"] /= f
    if refine == "global":
        d["size"] /= f
        d["min_size"] /= f
        d["part_sizes"] = {k: v / f for k, v in d["part_sizes"].items()}
    return d


def element_sizes(mesh) -> tuple[np.ndarray, np.ndarray]:
    """(centroids (m, 3), sizes (m,)) of the tets of a mesh: the size of an element = the mean length of its 6 corner edges."""
    X = mesh.nodes[mesh.tets[:, :4]]
    return X.mean(axis=1), np.linalg.norm(X[:, [1, 2, 3, 2, 3, 3]] - X[:, [0, 0, 0, 1, 1, 2]], axis=2).mean(axis=1)


def element_size(mesh) -> float:
    """Representative element size h = (V / N)^(1/3) of a tet mesh (V the volume, N the number of elements)."""
    X = mesh.nodes[mesh.tets[:, :4]]
    vol = float(np.abs(np.einsum("ij,ij->i", np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), X[:, 3] - X[:, 0])).sum() / 6)
    return (vol / len(mesh.tets)) ** (1 / 3)


def quantity(res, mesh, a, name: str, case: str, part: str, selection: str, point, component: str, mode: int,
             selection_of) -> tuple[float, list | None]:
    """(value, location) of the convergence quantity `name` of the result `res` of the analysis `a` on `mesh`;
    `selection_of(name)` gives a selection of the project."""
    from feab.mesh.transfer import TransferError, locate
    if name == "frequency":
        if not hasattr(res, "frequencies"):
            raise ConvergenceError(f"convergence: the quantity frequency needs a modal analysis, {a.name!r} is {a.type}")
        f = np.asarray(res.frequencies)[~np.asarray(res.rigid, bool)]
        if not 1 <= mode <= len(f):
            raise ConvergenceError(f"convergence: mode {mode} is not among the {len(f)} elastic modes")
        return float(f[mode - 1]), None
    if not (hasattr(res, "U") and hasattr(res, "vm")):
        raise ConvergenceError(f"convergence: the quantity {name} needs a static result, {a.name!r} is {a.type}")
    k = case_index(res, case)
    n = len(mesh.nodes)
    if name == "max_von_mises":
        X = result_points(res, mesh)
        rows = np.arange(len(X))
        if part or selection:
            from feab.discrete import resolve_selection
            keep = np.zeros(n, bool)
            if part:
                keep[np.unique(mesh.tets[mesh.tet_part == mesh.part_index(part)])] = True
            if selection:
                sel = np.zeros(n, bool)
                sel[np.unique(mesh.tris[resolve_selection(selection_of(selection), mesh)])] = True
                keep = sel if not part else keep & sel
            rows = np.nonzero(keep)[0]
        i = int(rows[np.argmax(res.vm[rows, k])])
        return float(res.vm[i, k]), [float(x) for x in X[i]]
    if point is None:
        raise ConvergenceError(f"convergence: the quantity {name} needs a point")
    try:
        tr = locate(mesh.nodes, mesh.tets, np.asarray([point], float))
    except TransferError as e:
        raise ConvergenceError(f"convergence: {e}") from None
    if name == "displacement_at":
        u = tr.apply(res.U[:n, :, k])[0]
        comps = {"x": 0, "y": 1, "z": 2}
        if component == "magnitude":
            return float(np.linalg.norm(u)), [float(x) for x in point]
        if component not in comps:
            raise ConvergenceError("convergence: component is x, y, z or magnitude")
        return float(u[comps[component]]), [float(x) for x in point]
    if name == "von_mises_at":
        from feab.kernel.recovery import von_mises
        S = tr.apply(res.S[:n, :, k])
        return float(von_mises(S[:, :, None])[0, 0]), [float(x) for x in point]
    raise ConvergenceError(f"convergence: unknown quantity {name!r} (max_von_mises, von_mises_at, displacement_at, frequency)")


def near_support(a, mesh, x, dist: float, selection_of) -> str:
    """Name of a support selection of the analysis `a` with a node within `dist` of x ('' = none)."""
    from feab.discrete import DiscretizationError, resolve_selection
    from feab.model import SchemaError
    for f in a.supports:
        sel = getattr(f, "selection", "")
        if not sel:
            continue
        try:
            nodes = np.unique(mesh.tris[resolve_selection(selection_of(sel), mesh)])
        except (DiscretizationError, SchemaError):
            continue
        if len(nodes) and float(np.linalg.norm(mesh.nodes[nodes] - x, axis=1).min()) <= dist:
            return sel
    return ""


def assess(rows: list[dict], name: str, theoretical: float) -> dict:
    """Richardson extrapolation and GCI of the rows of a series (h, value, location, level, at_support) with the warnings
    of the maximum that moves between the levels and of the maximum at a support; sets `moved_mm` of the rows."""
    try:
        out = gci([r["h"] for r in rows], [r["value"] for r in rows], theoretical)
    except ValueError as e:
        raise ConvergenceError(f"convergence: {e}") from None
    warn = list(out.pop("warnings"))
    for r0, r1 in zip(rows, rows[1:]):
        if r0["location"] is not None and name == "max_von_mises":
            dist = float(np.linalg.norm(np.subtract(r1["location"], r0["location"])))
            r1["moved_mm"] = dist
            if dist > 2 * r1["h"]:
                warn.append(f"level {r1['level']}: the maximum moved {dist:.3g} mm (more than 2 elements) from the level "
                            "before - the quantity is not one location")
    if name == "max_von_mises" and rows[-1].get("at_support"):
        warn.append(f"the maximum lies at the support {rows[-1]['at_support']!r} (within 1.5 elements): a support edge is "
                    "a singularity, the peak there does not converge")
    return {**out, "warnings": warn}
