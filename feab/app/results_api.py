"""The results of a solved analysis for the viewer, the result panel and the commands of the session.

`describe(res, n_nodes)` is the one place that knows what every result type holds (static, thermal, transient, modal,
buckling, response, fatigue, model check): a `ResultView` with the cases, the nodal scalar fields as getters
`field(name, case, step)`, the displacement getter and, for time-dependent results, the output times. `feab.ui.scene.
extract_fields` is built on it. Commands (all read-only):

- `result_fields(analysis)`: fields per case (mode) with min / max, their nodes and, for time results, per output time.
- `result_overview(analysis)`: tables for the result panel (extremes, reactions and the equilibrium check, warnings,
  safety against Re / Rm per part, modal table).
- `probe_point(analysis, point, ...)`: the value of the fields at a point (tet10 interpolation in the element that contains
  it), optionally the history over the output times.
- `hotspots(analysis, case, field, n)`: the n largest (or smallest) local extrema of a field.
- `export_results(analysis, path, format)`: CSV of the nodal values or VTU (quadratic tetrahedra) for ParaView (writes a
  file, so it is not marked read-only).
"""
from __future__ import annotations

import base64
import dataclasses as dc
import re
from pathlib import Path
from typing import Callable

import numpy as np

from feab.app.session import NODAL_RESULTS, CommandError, command

STRESS_3D = ("Sxx [MPa]", "Syy [MPa]", "Szz [MPa]", "Sxy [MPa]", "Sxz [MPa]", "Syz [MPa]")   # FEAB order (kernel, CalculiX C3D10)
STRESS_AXI = ("sigma_r [MPa]", "sigma_z [MPa]", "sigma_theta [MPa]", "tau_rz [MPa]")
EQUILIBRIUM_OK = 1e-4          # an imbalance above this is shown as "check" in the panel (the solvers refuse 1e-6 / 1e-4 themselves)


# ------------------------------------------------------------------------------------------------ the view of a result
@dc.dataclass
class ResultView:
    """What the viewer can show of a result: cases (modes), scalar fields, displacements, output times."""

    kind: str = "none"                 # static | thermal | transient | modal | buckling | response | fatigue | check | none
    cases: list[str] = dc.field(default_factory=list)
    fields: dict[str, Callable[[int, int], np.ndarray]] = dc.field(default_factory=dict)   # name -> f(case, step) -> (n,)
    disp: Callable[[int, int], np.ndarray] | None = None                                    # f(case, step) -> (n, 3)
    default_field: str = ""
    times: np.ndarray | None = None    # output times [s] of a time-dependent result (the steps of the getters), else None
    path: list[dict] | None = None     # the cases are the states of one load path (arc length, nonlinear steps): a row per case

    @property
    def n_steps(self) -> int:
        return 1 if self.times is None else len(self.times)

    @property
    def animation(self) -> str | None:
        """How the result can be animated: mode (sine cycle of a shape), time (the output times), sequence (the states of a
        load path one after another: the cases), static (ramp of the deformation), pulse (breathing of an amplitude field:
        response analyses keep envelopes, no phase) or None."""
        if not self.cases:
            return None
        if self.kind == "static" and self.path and len(self.cases) > 1:
            return "sequence"
        return {"modal": "mode", "buckling": "mode", "transient": "time", "thermal": "time" if self.times is not None else None,
                "static": "static", "check": "static", "response": "pulse"}.get(self.kind)

    def step_index(self, step: int) -> int:
        n = self.n_steps
        return int(step) % n if -n <= int(step) < n else n - 1

    def field(self, name: str, case: int = 0, step: int = -1) -> np.ndarray:
        return np.asarray(self.fields[name](int(case), self.step_index(step)), dtype=float)

    def displacement(self, case: int = 0, step: int = -1) -> np.ndarray | None:
        return None if self.disp is None else np.asarray(self.disp(int(case), self.step_index(step)), dtype=float)

    def value_range(self, name: str, case: int = 0, all_steps: bool = True) -> tuple[float, float]:
        """(min, max) of a field of a case, over all output times when the result has them."""
        steps = range(self.n_steps) if (all_steps and self.times is not None) else (self.n_steps - 1,)
        lo, hi = np.inf, -np.inf
        for j in steps:
            a = self.field(name, case, j)
            a = a[np.isfinite(a)]
            if len(a):
                lo, hi = min(lo, float(a.min())), max(hi, float(a.max()))
        return (lo, hi) if lo <= hi else (0.0, 0.0)


def stress_tensors(S6: np.ndarray) -> np.ndarray:
    """(n, 3, 3) symmetric tensors of stresses in the FEAB order Sxx Syy Szz Sxy Sxz Syz (n, 6)."""
    S6 = np.asarray(S6, float)
    T = np.empty((len(S6), 3, 3))
    for c, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))):
        T[:, i, j] = T[:, j, i] = S6[:, c]
    return T


def principal_stresses(S6: np.ndarray) -> np.ndarray:
    """(n, 3) principal stresses S1 >= S2 >= S3 of stresses (n, 6) in the FEAB order."""
    return np.linalg.eigvalsh(stress_tensors(S6))[:, ::-1]


def _principal_fields(f: dict, S6_of) -> None:
    """S1, S2, S3 and Tresca (S1 - S3) of a stress getter S6_of(case, step) -> (n, 6); the eigenvalues of the last case /
    step asked for are kept (the four fields of one picture are one eigen solution)."""
    memo: dict = {}

    def ps(k: int, j: int) -> np.ndarray:
        if memo.get("key") != (k, j):
            memo.update(key=(k, j), val=principal_stresses(S6_of(k, j)))
        return memo["val"]
    for c, name in enumerate(("S1 [MPa]", "S2 [MPa]", "S3 [MPa]")):
        f[name] = lambda k, j, c=c: ps(k, j)[:, c]
    f["Tresca [MPa]"] = lambda k, j: ps(k, j)[:, 0] - ps(k, j)[:, 2]


def with_csys(view: ResultView, nodes: np.ndarray, cs) -> ResultView:
    """The view with the displacements and stresses also in the axes of a coordinate system (`feab.model.CoordinateSystem`):
    cylindrical r, t (theta), z or rectangular 1, 2, 3 at every node, as the fields 'Ur [mm] (name)' ... and
    'Srr [MPa] (name)' ... (Srt = the shear r-theta). The global fields stay; the getters rotate on demand."""
    from feab.kernel.csys import local_axes
    A, _ = local_axes(cs, np.asarray(nodes, float)[:, :3])
    ax = ("r", "t", "z") if cs.kind == "cylindrical" else ("1", "2", "3")
    f = dict(view.fields)
    if view.disp is not None:
        for c in range(3):
            f[f"U{ax[c]} [mm] ({cs.name})"] = lambda k, j, c=c: np.einsum("ni,ni->n", A[:, c], view.disp(k, j))
    if all(n in view.fields for n in STRESS_3D):
        memo: dict = {}

        def local(k: int, j: int) -> np.ndarray:
            if memo.get("key") != (k, j):
                S = stress_tensors(np.stack([view.fields[n](k, j) for n in STRESS_3D], axis=1))
                memo.update(key=(k, j), val=np.einsum("nai,nij,nbj->nab", A, S, A))
            return memo["val"]
        for a, b in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)):
            f[f"S{ax[a]}{ax[b]} [MPa] ({cs.name})"] = lambda k, j, a=a, b=b: local(k, j)[:, a, b]
    return dc.replace(view, fields=f)


def _vec(fields: dict, prefix: str, unit: str, getter) -> None:
    suf = f" [{unit}]" if unit else ""
    fields[f"|{prefix}|{suf}"] = lambda k, j, g=getter: np.linalg.norm(g(k, j), axis=1)
    for c, ax in enumerate("xyz"):
        fields[f"{prefix}{ax}{suf}"] = lambda k, j, c=c, g=getter: g(k, j)[:, c]


def describe(res, n_nodes: int | None = None) -> ResultView:
    """The `ResultView` of any FEAB result object; the arrays are cut to the first `n_nodes` rows (nodes of the mesh)."""
    from feab.post import (BucklingResults, FatigueResults, ModalResults, ModelCheckResults, ResponseResults, StaticResults,
                           ThermalResults, TransientResults)
    n = slice(None) if n_nodes is None else slice(0, int(n_nodes))
    f: dict[str, Callable[[int, int], np.ndarray]] = {}

    if isinstance(res, StaticResults):
        f["von Mises [MPa]"] = lambda k, j: res.vm[n, k]
        _vec(f, "U", "mm", lambda k, j: res.U[n, :, k])
        names = STRESS_AXI if (getattr(res, "info", None) or {}).get("kind") == "axisymmetric" else STRESS_3D
        for c, name in enumerate(names):
            f[name] = lambda k, j, c=c: res.S[n, c, k]
        if names is STRESS_3D:
            _principal_fields(f, lambda k, j: res.S[n, :, k])
        if getattr(res, "dT", None) is not None:
            f["dT [K]"] = lambda k, j: res.dT[n, k]
        if getattr(res, "peeq", None) is not None:
            f["PEEQ [-]"] = lambda k, j: res.peeq[n, k]
        if getattr(res, "density", None) is not None:              # topology optimization
            f["density [-]"] = lambda k, j: res.density[n]
        for cname, arr in (getattr(res, "contact", None) or {}).items():
            f[cname] = lambda k, j, arr=arr: arr[n, k]
        return ResultView("static", list(res.case_names), f, lambda k, j: res.U[n, :, k], "von Mises [MPa]",
                          path=load_path_rows(res))

    if isinstance(res, ModalResults):
        cases = [f"Mode {i + 1} ({v:.4g} Hz)" for i, v in enumerate(res.frequencies)]
        _vec(f, "phi", "", lambda k, j: res.shapes[n, :, k])
        return ResultView("modal", cases, f, lambda k, j: res.shapes[n, :, k], "|phi|")

    if isinstance(res, BucklingResults):
        cases = [f"Mode {i + 1} (x{v:.4g})" for i, v in enumerate(res.load_factors)]
        _vec(f, "phi", "", lambda k, j: res.shapes[n, :, k])
        return ResultView("buckling", cases, f, lambda k, j: res.shapes[n, :, k], "|phi|")

    if isinstance(res, ThermalResults):
        times = np.asarray(res.times, float) if len(res.times) > 1 else None
        f["T [degC]"] = lambda k, j: res.T[n, j, k]
        f["|q| [W/m^2]"] = lambda k, j: np.linalg.norm(res.q[n, :, k], axis=1)      # heat flux at the last time only
        return ResultView("thermal", list(res.case_names), f, None, "T [degC]", times)

    if isinstance(res, TransientResults):
        f["von Mises [MPa]"] = lambda k, j: res.vm[n, j, k]
        _vec(f, "U", "mm", lambda k, j: res.U[n, :, j, k])
        if getattr(res, "accel_g", None) is not None:
            f["|a| [g]"] = lambda k, j: np.linalg.norm(res.accel_g[n, :, j, k], axis=1)
        return ResultView("transient", list(res.case_names), f, lambda k, j: res.U[n, :, j, k], "von Mises [MPa]",
                          np.asarray(res.times, float))

    if isinstance(res, (ResponseResults, FatigueResults)):
        for name, arr in res.fields.items():
            f[name] = lambda k, j, arr=arr: arr[n, k]
        default = "safety" if "safety" in f else next(iter(f), "")
        return ResultView("response" if isinstance(res, ResponseResults) else "fatigue", list(res.case_names), f, None, default)

    if isinstance(res, ModelCheckResults) and getattr(res.U_1g, "size", 0):
        _vec(f, "U", "mm", lambda k, j: res.U_1g[n, :, k])
        return ResultView("check", list(res.case_names), f, lambda k, j: res.U_1g[n, :, k], "|U| [mm]")

    return ResultView()


def load_path_rows(res) -> list[dict] | None:
    """The cases of a static result that are the states of one load path, a row per case in their order, or None:

    - arc length (`path` of the converged steps, `info.arc_length.saved_steps` = the step of every case): step, load factor,
      largest |u|, negative pivots of the tangent, limit point (maximum / minimum of the load factor) or '';
    - nonlinear statics (`info.steps` = the CalculiX steps, `info.increments` their convergence): load case, load factor,
      converged increments, Newton iterations, cutbacks, largest |u| of the end of the step."""
    names = list(getattr(res, "case_names", []))
    info = getattr(res, "info", None) or {}
    path, al = getattr(res, "path", None), info.get("arc_length")
    if isinstance(path, dict) and isinstance(al, dict) and len(al.get("saved_steps", [])) == len(names):
        lf, um, neg = (np.asarray(path[k]) for k in ("load_factor", "max_u_mm", "negative_pivots"))
        limits = {int(d["step"]): d["kind"] for d in al.get("limit_points", [])}
        return [{"case": nm, "step": int(i), "load_factor": float(lf[i]), "max_u_mm": float(um[i]),
                 "negative_pivots": int(neg[i]), "limit": limits.get(int(i), "")} for nm, i in zip(names, al["saved_steps"])]
    steps = info.get("steps")
    if isinstance(steps, list) and len(steps) == len(names) and steps and all(isinstance(d, dict) for d in steps):
        inc = info.get("increments") or []
        U = np.asarray(res.U)
        rows = []
        for k, d in enumerate(steps):
            st = inc[k] if k < len(inc) and isinstance(inc[k], dict) else {}
            rows.append({"case": names[k], "load_case": d.get("case", ""), "load_factor": float(d.get("factor", 0.0)),
                         "increments": st.get("increments"), "iterations": st.get("iterations"), "cutbacks": st.get("cutbacks"),
                         "max_u_mm": float(np.linalg.norm(U[:, :, k], axis=1).max()) if U.size else 0.0})
        return rows
    return None


def unit_of(field: str) -> str:
    """The unit in the brackets of a field name ('von Mises [MPa]' -> 'MPa'), '' without one."""
    m = re.search(r"\[([^\]]*)\]\s*$", field)
    return m.group(1) if m else ""


# ------------------------------------------------------------------------------------------------ access in a session
def _mesh_of(session, analysis: str):
    a = session.project.analysis(analysis)
    mesh = session.cached_mesh(a.mesh)
    return mesh if mesh is not None else session.mesh_object(a.mesh)


def view_and_mesh(session, analysis: str, nodal: bool = True):
    """(ResultView, Mesh, results object) of a solved analysis. A result without nodal fields on a mesh (frame results)
    is a CommandError, or with nodal=False the view is empty and the mesh None."""
    res = session.results(analysis)
    if describe(res).kind == "none":
        if nodal:
            raise CommandError(f"analysis {analysis!r} has no nodal fields on a mesh ({type(res).__name__})")
        return describe(res), None, res
    mesh = _mesh_of(session, analysis)
    return describe(res, mesh.n_nodes), mesh, res


def _case_index(view: ResultView, case) -> int | None:
    """Index of a case given by name, by its text number or as int; '' / None = None (all cases)."""
    if case in ("", None):
        return None
    if isinstance(case, (int, np.integer)):
        k = int(case)
    elif case in view.cases:
        return view.cases.index(case)
    elif str(case).strip().lstrip("-").isdigit():
        k = int(case)
    else:
        raise CommandError(f"no case {case!r} (cases: {', '.join(view.cases) or 'none'})")
    if not -len(view.cases) <= k < len(view.cases):
        raise CommandError(f"case {k} is out of range (0..{len(view.cases) - 1})")
    return k % len(view.cases)


def _field_name(view: ResultView, field: str) -> str:
    if not field:
        return view.default_field
    if field in view.fields:
        return field
    low = [n for n in view.fields if n.lower() == field.lower() or n.lower().startswith(field.lower())]
    if len(low) == 1:
        return low[0]
    raise CommandError(f"no field {field!r} (fields: {', '.join(view.fields) or 'none'})")


def _extrema(a: np.ndarray) -> tuple[float, int, float, int]:
    ok = np.isfinite(a)
    if not ok.any():
        return float("nan"), -1, float("nan"), -1
    lo, hi = np.where(ok, a, np.inf), np.where(ok, a, -np.inf)
    i, j = int(np.argmin(lo)), int(np.argmax(hi))
    return float(a[i]), i, float(a[j]), j


def field_table(view: ResultView) -> dict:
    """{field: [per case {case, min, max, min_node, max_node, (min_by_time, max_by_time)}]} of every field of a view."""
    out: dict = {}
    for name in view.fields:
        rows = []
        for k, cname in enumerate(view.cases):
            if view.times is None:
                lo, ilo, hi, ihi = _extrema(view.field(name, k, -1))
                rows.append({"case": cname, "min": lo, "max": hi, "min_node": ilo, "max_node": ihi})
                continue
            per = [_extrema(view.field(name, k, j)) for j in range(view.n_steps)]
            lo_t, hi_t = [p[0] for p in per], [p[2] for p in per]
            jl, jh = int(np.nanargmin(lo_t)), int(np.nanargmax(hi_t))
            rows.append({"case": cname, "min": lo_t[jl], "max": hi_t[jh], "min_node": per[jl][1], "max_node": per[jh][3],
                         "min_step": jl, "max_step": jh, "min_time_s": float(view.times[jl]), "max_time_s": float(view.times[jh]),
                         "min_by_time": lo_t, "max_by_time": hi_t})
        out[name] = rows
    return out


@command(readonly=True)
def result_fields(self, analysis: str) -> dict:
    """The fields of a solved analysis: per field and case (mode) the minimum and maximum with their nodes; a
    time-dependent result (transient, transient_heat, explicit_dynamics) also over its output times (times, min_by_time,
    max_by_time). Also the default field, the animation kind and the nodal unit of every field."""
    view, mesh, _ = view_and_mesh(self, analysis)
    return {"analysis": analysis, "kind": view.kind, "n_nodes": mesh.n_nodes, "cases": list(view.cases),
            "times": None if view.times is None else [float(t) for t in view.times], "default_field": view.default_field,
            "animation": view.animation, "has_displacement": view.disp is not None,
            "fields": {k: {"unit": unit_of(k), "cases": v} for k, v in field_table(view).items()}}


# ------------------------------------------------------------------------------------------------ the point probe
def locate_point(mesh, point, tolerance: float = 0.0) -> tuple[np.ndarray, np.ndarray, dict]:
    """Nodes (m,), weights (m,) and a description of a point in the mesh: the tet10 shape functions in the element that
    contains it (`feab.mesh.transfer.Locator`; a point just outside the mesh within `tolerance` mm, 0 = 5 % of the
    element size, is moved onto the nearest element). A mesh without solids (shell, 2D): the nearest node. A point farther
    outside = CommandError."""
    p = np.asarray(point, float)
    if p.shape != (3,) or not np.isfinite(p).all():
        raise CommandError("point: three finite coordinates (x, y, z) are required")
    if not len(mesh.tets):
        d = np.linalg.norm(mesh.nodes - p, axis=1)
        i = int(np.argmin(d))
        return np.array([i]), np.array([1.0]), {"method": "node", "node": i, "distance_mm": float(d[i]), "inside": False}
    loc = mesh.locator()                                  # kept on the mesh: a probe click does not rebuild the KD-tree
    tr = loc.locate(p[None], far=None)
    e = int(tr.elem[0])
    dist = float(tr.distance[0])
    inside = bool(tr.inside[0]) if tr.inside is not None else dist == 0.0
    tol = float(tolerance) if tolerance > 0 else 0.05 * float(loc.size(np.array([e]))[0])
    if not inside and dist > tol:
        raise CommandError(f"point {[round(float(x), 4) for x in p]} is outside the mesh ({dist:.4g} mm from the nearest "
                           f"element, tolerance {tol:.4g} mm)")
    meta = {"method": "interpolated", "element": e, "distance_mm": dist, "inside": inside,
            "local": [float(x) for x in tr.xi[0]], "part": mesh.part_names[int(mesh.tet_part[e])]}
    return mesh.tets[e].copy(), tr.N[0].copy(), meta


@command(readonly=True, results=NODAL_RESULTS)
def probe_point(self, analysis: str, point: list[float], case: str = "", field: str = "", history: bool = False,
                step: int = -1, tolerance: float = 0.0) -> dict:
    """Values of the nodal fields of a solved analysis at a point (x, y, z in mm): interpolated with the tet10 shape
    functions in the element that contains the point (a shell / 2D mesh: the nearest node). case: a case or mode (name or
    index, empty = all), field: one field (empty = all), step: the output time of a time result (-1 = last). history=True
    adds the values over all output times of a time-dependent result (transient, transient_heat, explicit_dynamics).
    Nodal stresses are averaged at the nodes, so a probe at a stress concentration is the interpolation of those."""
    view, mesh, _ = view_and_mesh(self, analysis)
    nodes, w, meta = locate_point(mesh, point, tolerance)
    ks = [_case_index(view, case)]
    ks = list(range(len(view.cases))) if ks == [None] else ks
    names = [_field_name(view, field)] if field else list(view.fields)
    j = view.step_index(step)
    values = {view.cases[k]: {nm: float(w @ view.field(nm, k, j)[nodes]) for nm in names} for k in ks}
    out = {"analysis": analysis, "point": [float(x) for x in point], "located": meta, "step": j,
           "time_s": None if view.times is None else float(view.times[j]), "values": values,
           "units": {nm: unit_of(nm) for nm in names}}
    if history and view.times is not None:
        out["times"] = [float(t) for t in view.times]
        out["history"] = {view.cases[k]: {nm: [float(w @ view.field(nm, k, s)[nodes]) for s in range(view.n_steps)] for nm in names}
                          for k in ks}
    return out


# ------------------------------------------------------------------------------------------------ hotspots
def _part_of_nodes(mesh) -> np.ndarray:
    part = np.full(mesh.n_nodes, -1, np.int64)
    if len(mesh.tets):
        for p in range(len(mesh.part_names)):
            part[mesh.tets[mesh.tet_part == p].ravel()] = p
    elif len(mesh.tris):
        for p in range(len(mesh.part_names)):
            part[mesh.tris[mesh.tri_parts[:, 0] == p].ravel()] = p
    return part


def pick_hotspots(values: np.ndarray, xyz: np.ndarray, n: int, radius: float, largest: bool = True) -> list[int]:
    """Nodes of the n largest (smallest) values at least `radius` apart from each other (greedy, best first)."""
    v = np.where(np.isfinite(values), values, -np.inf if largest else np.inf)
    order = np.argsort(-v if largest else v, kind="stable")
    from scipy.spatial import cKDTree
    tree = cKDTree(xyz)
    taken = np.zeros(len(v), bool)
    out: list[int] = []
    for i in order:
        if taken[i] or not np.isfinite(v[i]):
            continue
        out.append(int(i))
        if len(out) >= n:
            break
        taken[tree.query_ball_point(xyz[i], radius)] = True
    return out


@command(readonly=True, results=NODAL_RESULTS)
def hotspots(self, analysis: str, case: str = "", field: str = "", n: int = 5, radius: float = 0.0, largest: bool = True,
             step: int = -1) -> dict:
    """The n largest (largest=False: smallest) local extrema of a nodal field: nodes at least `radius` mm apart (0 = 5 % of
    the model diagonal), best first, with position, value, share of the extreme and part. case empty = the case that holds
    the global extreme, field empty = the default field, step = output time of a time result (-1 = last). Stress maxima at
    supports, sharp corners and point loads are singularities: they grow with the mesh refinement."""
    view, mesh, _ = view_and_mesh(self, analysis)
    if not view.cases:
        raise CommandError(f"analysis {analysis!r} has no nodal fields")
    name = _field_name(view, field)
    k = _case_index(view, case)
    j = view.step_index(step)
    if k is None:
        ext = [_extrema(view.field(name, c, j)) for c in range(len(view.cases))]
        k = int(np.nanargmax([e[2] for e in ext]) if largest else np.nanargmin([e[0] for e in ext]))
    vals = view.field(name, k, j)
    xyz = mesh.nodes[:len(vals)]
    diag = float(np.linalg.norm(xyz.max(axis=0) - xyz.min(axis=0))) or 1.0
    r = float(radius) if radius > 0 else 0.05 * diag
    ids = pick_hotspots(vals, xyz, max(int(n), 1), r, largest)
    part = _part_of_nodes(mesh)
    ref = vals[ids[0]] if ids else 0.0
    spots = [{"rank": i + 1, "node": nd, "xyz": [float(x) for x in xyz[nd]], "value": float(vals[nd]),
              "share_of_extreme": float(vals[nd] / ref) if ref else None,
              "part": mesh.part_names[part[nd]] if 0 <= part[nd] < len(mesh.part_names) else ""} for i, nd in enumerate(ids)]
    return {"analysis": analysis, "case": view.cases[k], "field": name, "unit": unit_of(name), "step": j,
            "time_s": None if view.times is None else float(view.times[j]), "radius_mm": r, "spots": spots}


# ------------------------------------------------------------------------------------------------ export
def _vtk_array(name: str, a: np.ndarray, ncomp: int = 1, dtype: str = "Float64") -> str:
    a = np.ascontiguousarray(a, dtype={"Float64": "<f8", "Int64": "<i8", "UInt8": "u1"}[dtype])
    raw = a.tobytes()
    head = np.array([len(raw)], "<u4").tobytes()
    return (f'<DataArray type="{dtype}" Name="{name}" NumberOfComponents="{ncomp}" format="binary">'
            f'{base64.b64encode(head).decode()}{base64.b64encode(raw).decode()}</DataArray>')


def write_vtu(path: str | Path, nodes: np.ndarray, cells: np.ndarray, point_data: dict[str, np.ndarray],
              cell_data: dict[str, np.ndarray] | None = None) -> None:
    """Write a VTU file (XML, binary, uncompressed) of quadratic tetrahedra (cells (m, 10) = VTK_QUADRATIC_TETRA 24, the
    FEAB tet10 node order is the VTK one) or quadratic triangles (cells (m, 6) = VTK_QUADRATIC_TRIANGLE 22). point_data:
    name -> (n,) or (n, 3)."""
    nodes, cells = np.asarray(nodes, float), np.asarray(cells, np.int64)
    ctype = {10: 24, 6: 22}[cells.shape[1]] if len(cells) else 24
    pd = []
    for name, a in point_data.items():
        a = np.asarray(a, float)
        pd.append(_vtk_array(_xml(name), a, 1 if a.ndim == 1 else a.shape[1]))
    cd = [_vtk_array(_xml(name), np.asarray(a, float)) for name, a in (cell_data or {}).items()]
    parts = ['<?xml version="1.0"?>', '<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt32">',
             f'<UnstructuredGrid><Piece NumberOfPoints="{len(nodes)}" NumberOfCells="{len(cells)}">',
             f"<PointData>{''.join(pd)}</PointData>", f"<CellData>{''.join(cd)}</CellData>",
             f"<Points>{_vtk_array('Points', nodes, 3)}</Points>",
             "<Cells>", _vtk_array("connectivity", cells.ravel(), 1, "Int64"),
             _vtk_array("offsets", np.arange(1, len(cells) + 1) * cells.shape[1], 1, "Int64"),
             _vtk_array("types", np.full(len(cells), ctype), 1, "UInt8"), "</Cells></Piece></UnstructuredGrid></VTKFile>"]
    Path(path).write_text("\n".join(parts), encoding="utf-8")


def _xml(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")


def export_columns(view: ResultView, case, step: int) -> tuple[list[str], list[np.ndarray]]:
    """Names and (n,) columns of every field of the selected case(s): 'field' for one case, 'field | case' for several."""
    k = _case_index(view, case)
    ks = list(range(len(view.cases))) if k is None else [k]
    names, cols = [], []
    for c in ks:
        for nm in view.fields:
            names.append(nm if len(ks) == 1 else f"{nm} | {view.cases[c]}")
            cols.append(view.field(nm, c, step))
    return names, cols


@command(results=NODAL_RESULTS)
def export_results(self, analysis: str, path: str, format: str = "", case: str = "", step: int = -1) -> dict:
    """Write the nodal values of a solved analysis to a file: format csv (node, x, y, z and one column per field and
    case) or vtu (quadratic tetrahedra / triangles with the fields as point data and the displacement vector, for
    ParaView; use Warp By Vector with the array 'displacement'). Empty format = from the file extension. case: one case
    or mode (empty = all), step: the output time of a time result (-1 = last). Returns the path and the counts."""
    view, mesh, _ = view_and_mesh(self, analysis)
    if not view.cases:
        raise CommandError(f"analysis {analysis!r} has no nodal fields to export")
    fmt = (format or Path(path).suffix.lstrip(".")).lower()
    if fmt not in ("csv", "vtu"):
        raise CommandError(f"export_results: format csv or vtu (got {fmt!r})")
    names, cols = export_columns(view, case, step)
    n = len(cols[0])
    xyz = mesh.nodes[:n]
    k = _case_index(view, case)
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    if fmt == "csv":
        table = np.column_stack([np.arange(n), xyz, *cols])
        header = ",".join(["node", "x", "y", "z", *(f'"{c}"' for c in names)])
        np.savetxt(p, table, delimiter=",", header=header, comments="", fmt=["%d"] + ["%.9g"] * (3 + len(cols)))
    else:
        data = dict(zip(names, cols))
        if view.disp is not None:
            for c in (range(len(view.cases)) if k is None else [k]):
                data["displacement" if k is not None else f"displacement | {view.cases[c]}"] = view.displacement(c, step)
        cells = mesh.tets if len(mesh.tets) else mesh.tris
        if not len(cells):
            raise CommandError("export_results: the mesh has no elements")
        write_vtu(p, mesh.nodes[:n], cells, data, {"part": (mesh.tet_part if len(mesh.tets) else mesh.tri_parts[:, 0]).astype(float)})
    return {"path": str(p), "format": fmt, "nodes": int(n), "columns": names, "bytes": p.stat().st_size}


# ------------------------------------------------------------------------------------------------ panel tables
def modal_rows(res) -> list[dict]:
    """Rows of the modal / buckling table: mode, frequency [Hz] or load factor, rigid, effective mass ratios (x y z) and
    their running sums."""
    s = res.summary().get("modes") if hasattr(res, "summary") else None
    rows = [dict(r) for r in (s or [])]
    cum = {d: 0.0 for d in "xyz"}
    for r in rows:
        em = r.get("effective_mass_ratio")
        if em:
            for d in "xyz":
                cum[d] += em[d]
            r["cumulative"] = dict(cum)
    return rows


def _nodes_of_part(mesh, part: int) -> np.ndarray:
    """Nodes of the elements of a part (solids, else shell triangles); a node on the interface of two parts belongs to both."""
    if len(mesh.tets):
        return np.unique(mesh.tets[mesh.tet_part == part])
    if len(mesh.tris):
        return np.unique(mesh.tris[mesh.tri_parts[:, 0] == part])
    return np.empty(0, np.int64)


def safety_rows(res, mesh, project) -> list[dict]:
    """Per case and part: largest von Mises stress (of a transient result: over all output times) and the safety factors
    against Re and Rm of the material. The one implementation: the result panel, the MCP tool and the report show these rows."""
    vm = getattr(res, "vm", None)
    if vm is None or vm.ndim not in (2, 3) or mesh is None:
        return []
    parts = []
    for p, pname in enumerate(mesh.part_names):
        idx = _nodes_of_part(mesh, p)
        idx = idx[idx < vm.shape[0]]
        if not len(idx):
            continue
        try:
            parts.append((pname, project.material_of(pname), idx))
        except Exception:                                              # noqa: BLE001 - a part without a material has no strength
            continue
    rows = []
    for k, cname in enumerate(res.case_names):
        for pname, mat, idx in parts:
            m = float(vm[idx][..., k].max())
            rows.append({"case": cname, "part": pname, "material": mat.name, "Re": mat.Re, "Rm": mat.Rm, "max_von_mises_MPa": m,
                         "safety_Re": (mat.Re / m) if mat.Re > 0 and m > 0 else None,
                         "safety_Rm": (mat.Rm / m) if mat.Rm > 0 and m > 0 else None})
    return rows


@command(readonly=True)
def result_overview(self, analysis: str) -> dict:
    """The tables of the result panel of a solved analysis: extremes (min / max of every field per case), reactions with
    the equilibrium check (sum of the reactions and the imbalance), warnings of the solver, safety factors against Re and
    Rm per part (static results with a material strength), the modal / buckling table and the load path (the states of an
    arc-length or nonlinear static analysis: `load_path_rows`). Frame results give reactions, the equilibrium check and
    (modal / buckling) the modes."""
    view, mesh, res = view_and_mesh(self, analysis, nodal=False)
    extremes = [{"field": f, "unit": unit_of(f), **row} for f, rows in field_table(view).items() for row in rows]
    reactions, balance = [], []
    rx = getattr(res, "reactions", None)
    eq = getattr(res, "equilibrium", None) or {}
    if isinstance(rx, dict):
        for case, sup in rx.items():
            tot = None
            for label, vec in (sup or {}).items():
                comps = ("Fx", "Fy", "Fz", "Mx", "My", "Mz")[:len(vec)]
                reactions.append({"case": case, "support": label, "components": list(comps), "values": [float(v) for v in vec]})
                tot = np.asarray(vec, float) if tot is None else tot + np.asarray(vec, float)
            imb = eq.get(case)
            imb = imb.get("imbalance") if isinstance(imb, dict) else imb              # frame results: a dict per case
            balance.append({"case": case, "sum": None if tot is None else [float(v) for v in tot], "imbalance": imb,
                            "ok": None if not isinstance(imb, (int, float)) else bool(imb <= EQUILIBRIUM_OK)})
    heat = getattr(res, "heat", None)
    if isinstance(heat, dict):
        bal = getattr(res, "balance", None) or {}
        for case, conds in heat.items():
            for label, q in (conds or {}).items():
                reactions.append({"case": case, "support": label, "components": ["Q [W]"], "values": [float(q)]})
            imb = bal.get(case)
            balance.append({"case": case, "sum": [float(sum((conds or {}).values()))], "imbalance": imb,
                            "ok": None if not isinstance(imb, (int, float)) else bool(imb <= EQUILIBRIUM_OK)})
    info = getattr(res, "info", None) or {}
    warnings = [str(w) for w in info.get("warnings", [])]
    if isinstance(info.get("sturm"), dict) and not info["sturm"].get("complete", True):
        warnings.append("the eigenvalue list is not complete (Sturm check): a mode may be missing")
    from feab.post import FrameModeResults
    kind = view.kind if view.kind != "none" else ("frame_" + res.kind if isinstance(res, FrameModeResults) else "frame"
                                                     if hasattr(res, "diagrams") else "none")
    modes = isinstance(res, FrameModeResults) or view.kind in ("modal", "buckling")
    return {"analysis": analysis, "kind": kind, "cases": list(view.cases) or list(getattr(res, "case_names", [])),
            "extremes": extremes, "reactions": reactions, "balance": balance, "warnings": warnings,
            "safety": safety_rows(res, mesh, self.project), "modes": modal_rows(res) if modes else [],
            "times": None if view.times is None else [float(t) for t in view.times], "path": view.path or []}


# ------------------------------------------------------------------------------------------------ curves of probes and bolts
@command(readonly=True)
def probe_curves(self, analysis: str, probe: str, quantity: str = "", case: str = "") -> dict:
    """Curves of a probe of a solved analysis: over frequency (harmonic: magnitude and phase in degrees; random:
    one-sided PSD), over every time step (transient, explicit_dynamics) or the peak values (response_spectrum).
    quantity: a quantity (displacement, acceleration, von_mises, stress) or a key (u_mm, acc_g, transmissibility ...);
    empty = all. case: one load case (empty = all). Values have 6 significant digits."""
    res = self.results(analysis)
    if not hasattr(res, "probe_curves"):
        raise CommandError(f"analysis {analysis!r} has no probes")
    try:
        return res.probe_curves(probe, quantity, case)
    except KeyError as e:
        raise CommandError(f"probe_curves: {e.args[0]}") from None


@command(readonly=True)
def bolt_curves(self, analysis: str, bolt: str, case: str = "") -> dict:
    """Section forces of an FE bolt in a solved response or time-integration analysis: N, Vy, Vz, T, the bending
    moments at the head and the nut end and F_clamp (clamp force of the joint interface nearest to the head, > 0 =
    compression; 0 without a joint plane) over frequency (harmonic: magnitude and phase in degrees; random: one-sided
    PSD), over every time step (transient, explicit_dynamics: totals with the preload) or the peaks
    (response_spectrum). case: one load case (empty = all). Values have 6 significant digits. The static clamp
    force of every joint plane is in the static summary (info.bolts.clamp)."""
    res = self.results(analysis)
    if not getattr(res, "bolts", None):
        raise CommandError(f"analysis {analysis!r} has no bolt section forces")
    try:
        return res.bolt_curves(bolt, case)
    except KeyError as e:
        raise CommandError(f"bolt_curves: {e.args[0]}") from None
