"""The results of a solved analysis for the viewer, the result panel and the commands of the session.

`describe(res, n_nodes)` is the one place that knows what every result type holds (static, thermal, transient, modal,
buckling, response, fatigue, model check): a `ResultView` with the cases, the nodal scalar fields as getters
`field(name, case, step)`, the displacement getter and, for time-dependent results, the output times. Commands (all read-only):

- `result_fields(analysis)`: fields per case (mode) with min / max, their nodes and, for time results, per output time.
- `result_overview(analysis)`: tables for the result panel (extremes, reactions and the equilibrium check, warnings,
  safety against Re / Rm per part, modal table).
- `probe_point(analysis, point, ...)`: the value of the fields at a point (interpolation with the shape functions of the
  tet10, hex20 / wedge15 or tri6 element that contains it), optionally the history over the output times.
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

from feab.app.session import NODAL_RESULTS, CommandError, command, command_errors
from feab.mesh.elements import elements_of

STRESS_3D = ("Sxx [MPa]", "Syy [MPa]", "Szz [MPa]", "Sxy [MPa]", "Sxz [MPa]", "Syz [MPa]")   # FEAB order (kernel, CalculiX C3D10)
STRESS_AXI = ("sigma_r [MPa]", "sigma_z [MPa]", "sigma_theta [MPa]", "tau_rz [MPa]")
SHELL_FACES = ("top", "bottom")          # the faces of a shell: 'Sxx top [MPa]'; top = the side of the surface normal
EQUILIBRIUM_OK = 1e-4          # an imbalance above this is shown as "check" in the panel (the solvers refuse 1e-6 / 1e-4 themselves)


# ------------------------------------------------------------------------------------------------ the view of a result
def step_of(step: int, n: int) -> int:
    """The index 0..n-1 of a step (-1 = the last one, also for a step that is not there)."""
    return int(step) % n if -n <= int(step) < n else n - 1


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
        return step_of(step, self.n_steps)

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


PRINCIPAL_NEAR_DOUBLE = 1e-6   # |r| above 1 - this in the closed form: two principal stresses (nearly) equal, LAPACK instead
PRINCIPAL_TINY = 1e-140        # a deviator below this [MPa] (its square underflows): LAPACK unless the stress is zero


def principal_stresses(S6: np.ndarray) -> np.ndarray:
    """(n, 3) principal stresses S1 >= S2 >= S3 of stresses (n, 6) in the FEAB order.

    Closed form of the cubic (trigonometric, Smith 1961), vectorized: ~15 times faster than `eigvalsh`. Where two principal stresses are (nearly) equal the acos loses digits
    (its slope grows as 1 / sqrt(1 - r^2)); those rows are solved by `eigvalsh`, so every row is exact to ~1e-13 of the
    stress magnitude."""
    S6 = np.asarray(S6, float)
    sx, sy, sz, txy, txz, tyz = (S6[:, c] for c in range(6))
    q = (sx + sy + sz) / 3.0
    a, b, c = sx - q, sy - q, sz - q
    p = np.sqrt((a * a + b * b + c * c + 2.0 * (txy * txy + txz * txz + tyz * tyz)) / 6.0)
    det = a * (b * c - tyz * tyz) - txy * (txy * c - tyz * txz) + txz * (txy * tyz - b * txz)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(p > 0.0, det / (2.0 * p * p * p), 0.0)
    near = np.abs(r) > 1.0 - PRINCIPAL_NEAR_DOUBLE
    tiny = np.flatnonzero(p < PRINCIPAL_TINY)                 # p^2 may underflow: the deviator is lost unless it is zero
    near[tiny[(S6[tiny] != 0.0).any(axis=1)]] = True
    phi = np.arccos(np.clip(r, -1.0, 1.0)) / 3.0
    out = np.empty((len(S6), 3))
    out[:, 0] = q + 2.0 * p * np.cos(phi)
    out[:, 2] = q + 2.0 * p * np.cos(phi + 2.0 * np.pi / 3.0)
    out[:, 1] = np.clip(3.0 * q - out[:, 0] - out[:, 2], out[:, 2], out[:, 0])   # the order kept within rounding too
    if near.any():
        out[near] = np.linalg.eigvalsh(stress_tensors(S6[near]))[:, ::-1]
    return out


def _at_face(name: str, at: str) -> str:
    """The field of a face of a shell: 'Sxx [MPa]', 'top' -> 'Sxx top [MPa]'."""
    return name.replace(" [", f" {at} [", 1) if at else name


def _principal_fields(f: dict, S6_of, at: str = "") -> None:
    """S1, S2, S3 and Tresca (S1 - S3) of a stress getter S6_of(case, step) -> (n, 6); the eigenvalues of the last case /
    step asked for are kept (the four fields of one picture are one eigen solution). `at`: the face of a shell in the names
    (" top"), with S1 and S3 only."""
    memo: dict = {}

    def ps(k: int, j: int) -> np.ndarray:
        if memo.get("key") != (k, j):
            memo.update(key=(k, j), val=principal_stresses(S6_of(k, j)))
        return memo["val"]
    for c in (0, 2) if at else (0, 1, 2):
        f[f"S{c + 1}{at} [MPa]"] = lambda k, j, c=c: ps(k, j)[:, c]
    if at:
        return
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
    for at in ("", *SHELL_FACES):
        names = [_at_face(n, at) for n in STRESS_3D]
        if not all(n in view.fields for n in names):
            continue
        memo: dict = {}

        def local(k: int, j: int, names=names, memo=memo) -> np.ndarray:
            if memo.get("key") != (k, j):
                S = stress_tensors(np.stack([view.fields[n](k, j) for n in names], axis=1))
                memo.update(key=(k, j), val=A @ S @ np.swapaxes(A, -1, -2))      # A S A^T per node (matmul: ~3x einsum)
            return memo["val"]
        for a, b in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)):
            f[_at_face(f"S{ax[a]}{ax[b]} [MPa] ({cs.name})", at)] = lambda k, j, a=a, b=b, local=local: local(k, j)[:, a, b]
    return dc.replace(view, fields=f)


def _vec(fields: dict, prefix: str, unit: str, getter) -> None:
    suf = f" [{unit}]" if unit else ""
    fields[f"|{prefix}|{suf}"] = lambda k, j, g=getter: np.linalg.norm(g(k, j), axis=1)
    for c, ax in enumerate("xyz"):
        fields[f"{prefix}{ax}{suf}"] = lambda k, j, c=c, g=getter: g(k, j)[:, c]


def describe(res, n_nodes: int | None = None, rows: np.ndarray | None = None) -> ResultView:
    """The `ResultView` of any FEAB result object; the arrays are cut to the first `n_nodes` rows (nodes of the mesh), or
    to the nodes `rows` (the fields at those nodes only: a probe)."""
    from feab.kernel.recovery import von_mises
    from feab.post import (BucklingResults, FatigueResults, ModalResults, ModelCheckResults, ResponseResults, StaticResults,
                           ThermalResults, TransientResults)
    n = np.asarray(rows, np.int64) if rows is not None else slice(None) if n_nodes is None else slice(0, int(n_nodes))
    f: dict[str, Callable[[int, int], np.ndarray]] = {}

    if isinstance(res, StaticResults):
        f["von Mises [MPa]"] = lambda k, j: res.vm[n, k]
        _vec(f, "U", "mm", lambda k, j: res.U[n, :, k])
        names = STRESS_AXI if (getattr(res, "info", None) or {}).get("kind") == "axisymmetric" else STRESS_3D
        for c, name in enumerate(names):
            f[name] = lambda k, j, c=c: res.S[n, c, k]
        if names is STRESS_3D:
            _principal_fields(f, lambda k, j: res.S[n, :, k])
        for at, S in zip(SHELL_FACES, (getattr(res, "S_top", None), getattr(res, "S_bot", None))):
            if S is not None:                                      # a shell: S above is the middle of its thickness (0 in pure bending)
                f[_at_face("von Mises [MPa]", at)] = lambda k, j, S=S: von_mises(S[n, :, k])
                for c, name in enumerate(STRESS_3D):
                    f[_at_face(name, at)] = lambda k, j, c=c, S=S: S[n, c, k]
                _principal_fields(f, lambda k, j, S=S: S[n, :, k], f" {at}")
        if getattr(res, "dT", None) is not None:
            f["dT [K]"] = lambda k, j: res.dT[n, k]
        for key, name in (("peeq", "PEEQ [-]"), ("ceeq", "CEEQ [-]")):        # plastic and creep equivalent strains
            if getattr(res, key, None) is not None:
                f[name] = lambda k, j, a=getattr(res, key): a[n, k]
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
        if getattr(res, "V", None) is not None:                     # nonlinear dynamics (CalculiX): velocities, stresses
            _vec(f, "V", "mm/s", lambda k, j: res.V[n, :, j, k])
        if getattr(res, "S", None) is not None:
            for c, name in enumerate(STRESS_3D):
                f[name] = lambda k, j, c=c: res.S[n, c, j, k]
            _principal_fields(f, lambda k, j: res.S[n, :, j, k])
        if getattr(res, "peeq", None) is not None:
            f["PEEQ [-]"] = lambda k, j: res.peeq[n, j, k]
        for cname, arr in (getattr(res, "contact", None) or {}).items():
            f[cname] = lambda k, j, arr=arr: arr[n, j, k]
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
def view_and_mesh(session, analysis: str, nodal: bool = True):
    """(ResultView, Mesh, results object) of a solved analysis. A result without nodal fields on a mesh (frame results)
    is a CommandError, or with nodal=False the view is empty and the mesh None."""
    res = session.results(analysis)
    if describe(res).kind == "none":
        if nodal:
            raise CommandError(f"analysis {analysis!r} has no nodal fields on a mesh ({type(res).__name__})")
        return describe(res), None, res
    mesh = session.mesh_object(session.project.analysis(analysis).mesh)
    return describe(res, mesh.n_nodes), mesh, res


def case_index(view: ResultView, case) -> int | None:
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
    low = [n for n in view.fields if field.lower() in (n.lower(), n.lower().split(" [")[0])] or \
          [n for n in view.fields if n.lower().startswith(field.lower())]
    if len(low) == 1:
        return low[0]
    raise CommandError(f"no field {field!r} (fields: {', '.join(view.fields) or 'none'})")


def extrema(a: np.ndarray) -> tuple[float, int, float, int]:
    """(min, its node, max, its node) of the finite values; (nan, -1, nan, -1) without any."""
    a = np.asarray(a, float)
    ok = np.isfinite(a)
    if not ok.any():
        return float("nan"), -1, float("nan"), -1
    lo, hi = np.where(ok, a, np.inf), np.where(ok, a, -np.inf)
    i, j = int(np.argmin(lo)), int(np.argmax(hi))
    return float(a[i]), i, float(a[j]), j


def _extrema_sides(vals, sides, name, k, j):
    """`extrema` of the values with the per-part values of the shared nodes appended (`sides` = [(nodes, view of the part
    at those nodes only)]), mapped back to their nodes."""
    extra = [(nd, vp.field(name, k, j)) for nd, vp in sides or () if name in vp.fields]
    if not extra:
        return extrema(vals)
    lo, i, hi, h = extrema(np.concatenate([vals, *(v for _, v in extra)]))
    at = np.concatenate([np.arange(len(vals)), *(nd for nd, _ in extra)])
    return (lo, i, hi, h) if i < 0 else (lo, int(at[i]), hi, int(at[h]))


def result_sides(res, mesh) -> list:
    """[(the shared nodes of a part, the view of that part)] of a static result with per-part stresses (else [])."""
    if getattr(res, "side_node", None) is None or mesh is None:
        return []
    from feab.kernel.recovery import von_mises
    out = []
    for p in np.unique(res.side_part):
        if 0 <= p < len(mesh.part_names):            # a view of the shared nodes only: the derived fields (S1 ... Tresca)
            rows = res.side_part == p                 # are computed for them, not again for every node of the model
            nd = res.side_node[rows]
            S = res.side_S[rows]
            sub = dc.replace(res, U=res.U[nd], S=S, vm=von_mises(S), dT=None if res.dT is None else res.dT[nd],
                             side_node=None, side_part=None, side_S=None)
            out.append((nd, describe(sub, len(nd))))
    return out


def field_table(view: ResultView, sides=None) -> dict:
    """{field: [per case {case, min, max, min_node, max_node, (min_by_time, max_by_time)}]} of every field of a view;
    with `sides` (`result_sides`) the values of every part at the nodes it shares with others count too."""
    out: dict = {name: [] for name in view.fields}
    steps = [-1] if view.times is None else range(view.n_steps)
    for k, cname in enumerate(view.cases):
        per: dict = {name: [] for name in view.fields}
        for j in steps:                # every field of one state before the next: the getters keep one state's eigen
            for name in view.fields:   # solution (S1 S2 S3 Tresca) and rotation (csys components)
                per[name].append(_extrema_sides(view.field(name, k, j), sides, name, k, view.step_index(j)))
        for name, p in per.items():
            if view.times is None:
                lo, ilo, hi, ihi = p[0]
                out[name].append({"case": cname, "min": lo, "max": hi, "min_node": ilo, "max_node": ihi})
                continue
            lo_t, hi_t = [x[0] for x in p], [x[2] for x in p]
            jl, jh = int(np.nanargmin(lo_t)), int(np.nanargmax(hi_t))
            out[name].append({"case": cname, "min": lo_t[jl], "max": hi_t[jh], "min_node": p[jl][1], "max_node": p[jh][3],
                              "min_step": jl, "max_step": jh, "min_time_s": float(view.times[jl]),
                              "max_time_s": float(view.times[jh]), "min_by_time": lo_t, "max_by_time": hi_t})
    return out


@command(readonly=True)
def result_fields(self, analysis: str) -> dict:
    """The fields of a solved analysis: per field and case (mode) the minimum and maximum with their nodes; a
    time-dependent result (transient, transient_heat, explicit_dynamics) also over its output times (times, min_by_time,
    max_by_time). Also the default field, the animation kind and the nodal unit of every field."""
    view, mesh, res = view_and_mesh(self, analysis)
    sides = result_sides(res, mesh)
    return {"analysis": analysis, "kind": view.kind, "n_nodes": mesh.n_nodes, "cases": list(view.cases),
            "times": None if view.times is None else [float(t) for t in view.times], "default_field": view.default_field,
            "animation": view.animation, "has_displacement": view.disp is not None,
            **({"part_stresses": "at the nodes shared by parts the stresses of each part count (averaged over its own "
                                 "elements)"} if sides else {}),
            "fields": {k: {"unit": unit_of(k), "cases": v} for k, v in field_table(view, sides).items()}}


# ------------------------------------------------------------------------------------------------ the point probe
def _elem_index(mesh, kind: str, rows_of: Callable[[], tuple[np.ndarray, np.ndarray, np.ndarray]]) -> dict:
    """Bounding boxes, sizes (largest box edge), a KD-tree of the box centres and the elements of the probe search, made
    once per mesh object; `rows_of()` = (rows in the full element array, elements, parts), called only then."""
    from scipy.spatial import cKDTree
    key = f"_probe_{kind}"
    idx = mesh.__dict__.get(key)
    if idx is None:
        rows, elems, parts = rows_of()
        safe = np.where(elems >= 0, elems, elems[:, :1])                  # the -1 padding of a wedge15 row
        X = mesh.nodes[safe]
        lo, hi = X.min(axis=1), X.max(axis=1)
        size, half = (hi - lo).max(axis=1), 0.5 * np.linalg.norm(hi - lo, axis=1)
        centre = 0.5 * (lo + hi)
        idx = mesh.__dict__[key] = {"rows": rows, "elems": elems, "parts": parts, "lo": lo, "hi": hi, "size": size,
                                    "centre": centre, "tree": cKDTree(centre), "half": float(half.max()),
                                    "reach": float((half + np.sqrt(3.0) * 0.05 * size).max())}
    return idx


def _shape(kind: str, xi: np.ndarray, deriv: bool = True) -> tuple[np.ndarray, np.ndarray | None]:
    """(N (w,), dN (d, w)) of a tri6 (r, s), hex20 (xi, eta, zeta) or wedge15 (r, s, zeta) at the local point xi; dN None
    with deriv=False."""
    from feab.kernel import elements as el
    if kind == "tri6":
        return el.tri6_N(*xi), (el.tri6_dN(*xi) if deriv else None)
    fn = (lambda x: el.serendipity_N(x, el.HEX20_XI)) if kind == "hex20" else el.wedge15_N
    x = np.asarray(xi, float)
    h = 1e-30                                                            # the complex step of el.complex_step, the 3
    return fn(x[None])[0], (fn(x + 1j * h * np.eye(len(x))).imag / h if deriv else None)      # directions in one call


def _clamp(kind: str, xi: np.ndarray) -> np.ndarray:
    """The local point moved into the reference element (the nearest point of a point outside, roughly)."""
    xi = xi.copy()
    if kind == "hex20":
        return np.clip(xi, -1.0, 1.0)
    xi[:2] = np.maximum(xi[:2], 0.0)
    if xi[:2].sum() > 1.0:
        xi[:2] /= xi[:2].sum()
    if kind == "wedge15":
        xi[2] = np.clip(xi[2], -1.0, 1.0)
    return xi


def _inside(kind: str, xi: np.ndarray, eps: float = 1e-7) -> bool:
    if kind == "hex20":
        return bool(np.all(np.abs(xi) <= 1 + eps))
    ok = xi[0] >= -eps and xi[1] >= -eps and xi[0] + xi[1] <= 1 + eps
    return bool(ok and (kind == "tri6" or abs(xi[2]) <= 1 + eps))


def _local(kind: str, Xe: np.ndarray, p: np.ndarray) -> np.ndarray:
    """Local coordinates of the point p in the element of the node coordinates Xe (w, 3): Newton on the (curved) map; a
    tri6 in 3D (a shell) by Gauss-Newton, i.e. the foot of the point on the curved surface."""
    xi = np.array([1 / 3, 1 / 3]) if kind == "tri6" else (np.zeros(3) if kind == "hex20" else np.array([1 / 3, 1 / 3, 0.0]))
    for _ in range(25):
        N, dN = _shape(kind, xi)
        J = (dN @ Xe).T                                                  # (3, d)
        step = np.linalg.lstsq(J, p - N @ Xe, rcond=None)[0]
        xi = xi + step
        if kind != "hex20":
            xi = np.clip(xi, -0.5, 1.5)                                  # keep a far candidate from running away
        if np.abs(step).max() < 1e-12:
            break
    return xi


def _locate_in(mesh, key: str, rows_of, p: np.ndarray, tolerance: float):
    """Nodes, weights and meta of the point p in the elements of `rows_of` (see `_elem_index`: tri6, or hex20 / wedge15 by
    row; `key` = the kind and the part filter of the cached search index), or None; `element` = the row in the full array."""
    kind = "tri6" if key.startswith("tri6") else "hex20"
    idx = _elem_index(mesh, key, rows_of)
    elems, parts = idx["elems"], idx["parts"]
    # the boxes within reach of p (centre distance <= half diagonal + sqrt(3) pad), then the exact box test on those
    r = max(idx["reach"], idx["half"] + np.sqrt(3.0) * float(tolerance))
    near = np.sort(np.asarray(idx["tree"].query_ball_point(p, r * (1 + 1e-9) + 1e-12), np.int64))
    pad = np.maximum(idx["size"][near] * 0.05, tolerance)
    cand = near[np.all((p >= idx["lo"][near] - pad[:, None]) & (p <= idx["hi"][near] + pad[:, None]), axis=1)]
    cand = cand[np.argsort(np.linalg.norm(idx["centre"][cand] - p, axis=1))][:64]
    best = None
    for e in cand:
        row = elems[e]
        k = "wedge15" if kind == "hex20" and (row < 0).any() else kind
        nodes = row[row >= 0]
        Xe = mesh.nodes[nodes]
        xi = _local(k, Xe, p)
        inside = _inside(k, xi)
        xc = xi if inside else _clamp(k, xi)
        N = _shape(k, xc, deriv=False)[0]
        dist = float(np.linalg.norm(N @ Xe - p))
        tol = float(tolerance) if tolerance > 0 else 0.05 * float(idx["size"][e])
        ok = dist <= tol
        if ok and (best is None or (inside, -dist) > (best[0], -best[1])):
            best = (inside, dist, e, k, nodes, N, xc)
            if inside and dist <= 1e-9 * max(float(idx["size"][e]), 1.0):
                break
    if best is None:
        return None
    inside, dist, e, k, nodes, N, xc = best
    meta = {"method": "interpolated", "element": int(idx["rows"][e]), "element_type": k, "distance_mm": dist, "inside": inside,
            "local": [float(x) for x in xc], "part": mesh.part_names[int(parts[e])] if 0 <= int(parts[e]) < len(mesh.part_names) else ""}
    return nodes.copy(), N.copy(), meta


def _shell_tris(mesh) -> np.ndarray:
    """Indices of the faces of the shell (and 2D) parts: the parts without a volume element."""
    vol = set(np.unique(mesh.element_part).tolist()) if len(mesh.elements) else set()
    return np.flatnonzero(~np.isin(mesh.tri_parts[:, 0], list(vol))) if vol else np.arange(len(mesh.tris))


def locate_point(mesh, point, tolerance: float = 0.0, part: str = "") -> tuple[np.ndarray, np.ndarray, dict]:
    """Nodes (m,), weights (m,) and a description of a point in the mesh: the shape functions of the element that contains
    it - tet10 (`feab.mesh.transfer.Locator`), hex20 / wedge15 of a structured mesh, tri6 of a 2D section or of a shell
    (the foot of the point on the curved mid-surface; `distance_mm` = its distance from it). A point just outside within
    `tolerance` mm (0 = 5 % of the element size) is moved onto the nearest element; a point farther outside =
    CommandError. A mixed mesh (solids and shells): the solid elements first, then the shell faces. `part` = only the
    elements of that part (a point on an interface between parts: that part's side)."""
    p = np.asarray(point, float)
    if p.shape != (3,) or not np.isfinite(p).all():
        raise CommandError("point: three finite coordinates (x, y, z) are required")
    where = f"point {[round(float(x), 4) for x in p]}"
    pi = -1
    if part:
        if part not in mesh.part_names:
            raise CommandError(f"no part {part!r} (parts: {', '.join(mesh.part_names)})")
        pi = mesh.part_names.index(part)
        where += f" (part {part})"
    if mesh.is_hex:
        cells = mesh.__dict__.get(f"_probe_cells{pi}")      # the cells of the part filter, kept on the mesh
        if cells is None:
            cells = mesh.__dict__[f"_probe_cells{pi}"] = (np.flatnonzero(mesh.cell_part == pi) if pi >= 0
                                                          else np.arange(len(mesh.cells)))
        got = _locate_in(mesh, f"hex20{pi}", lambda: (cells, mesh.cells[cells], mesh.cell_part[cells]), p,
                         tolerance) if len(cells) else None
        if got is None:
            raise CommandError(f"{where} is outside the mesh (no hex20 / wedge15 element within the tolerance)")
        return got
    shells = mesh.__dict__.get(f"_probe_shells{pi}")       # the shell faces of the part filter, kept on the mesh
    if shells is None:
        shells = _shell_tris(mesh) if len(mesh.tris) else np.zeros(0, np.int64)
        if pi >= 0:
            shells = shells[mesh.tri_parts[shells, 0] == pi]
        mesh.__dict__[f"_probe_shells{pi}"] = shells
    tri_rows = lambda: (shells, mesh.tris[shells], mesh.tri_parts[shells, 0])
    if not len(mesh.tets) or (pi >= 0 and not (mesh.tet_part == pi).any()):
        got = _locate_in(mesh, f"tri6{pi}", tri_rows, p, tolerance) if len(shells) else None
        if got is None:
            raise CommandError(f"{where} is outside the mesh (no tri6 element within the tolerance)")
        return got
    if pi >= 0:                                           # the tets of one part: a locator of their own, kept on the mesh
        own = np.flatnonzero(mesh.tet_part == pi)
        loc = mesh.__dict__.get(f"_locator_part{pi}")
        if loc is None:
            from feab.mesh.transfer import Locator
            loc = mesh.__dict__[f"_locator_part{pi}"] = Locator(mesh.nodes, mesh.tets[own])
    else:
        own = None
        loc = mesh.locator()                              # kept on the mesh: a probe click does not rebuild the KD-tree
    tr = loc.locate(p[None], far=None)
    el = int(tr.elem[0])                                  # in the numbering of the locator
    e = el if own is None else int(own[el])
    dist = float(tr.distance[0])
    inside = bool(tr.inside[0]) if tr.inside is not None else dist == 0.0
    tol = float(tolerance) if tolerance > 0 else 0.05 * float(loc.size(np.array([el]))[0])
    if not inside and dist > tol:
        if len(shells):                                   # a mixed mesh: the point may be on a shell
            got = _locate_in(mesh, f"tri6{pi}", tri_rows, p, tolerance)
            if got is not None:
                return got
        raise CommandError(f"{where} is outside the mesh ({dist:.4g} mm from the nearest element, tolerance {tol:.4g} mm)")
    meta = {"method": "interpolated", "element": e, "element_type": "tet10", "distance_mm": dist, "inside": inside,
            "local": [float(x) for x in tr.xi[0]], "part": mesh.part_names[int(mesh.tet_part[e])]}
    return mesh.tets[e].copy(), tr.N[0].copy(), meta


def part_view(res, mesh, part: str, rows: np.ndarray | None = None) -> ResultView | None:
    """The view of a static result as part `part` sees it (`StaticResults.part_stress`: at the nodes it shares with other
    parts the stresses averaged over its own elements); None when the result has no per-part stresses. `rows`: see
    `describe`."""
    if getattr(res, "side_node", None) is None or part not in mesh.part_names:
        return None
    from feab.kernel.recovery import von_mises
    S = res.part_stress(mesh.part_names.index(part))
    return describe(dc.replace(res, S=S, vm=von_mises(S)), mesh.n_nodes, rows)


@command(readonly=True, results=NODAL_RESULTS)
def probe_point(self, analysis: str, point: list[float], case: str = "", field: str = "", history: bool = False,
                step: int = -1, tolerance: float = 0.0, part: str = "") -> dict:
    """Values of the nodal fields of a solved analysis at a point (x, y, z in mm): interpolated with the shape functions
    of the element that contains the point (tet10, hex20 / wedge15, tri6 of a 2D section or a shell). case: a case or mode (name or
    index, empty = all), field: one field (empty = all), step: the output time of a time result (-1 = last). history=True
    adds the values over all output times of a time-dependent result (transient, transient_heat, explicit_dynamics).
    Nodal stresses are averaged at the nodes, so a probe at a stress concentration is the interpolation of those; at the
    nodes shared by several parts per part: the probe takes the stresses of the part of its element (part = only the
    elements of that part, the side of an interface; empty = the element that holds the point)."""
    view, mesh, res = view_and_mesh(self, analysis)
    nodes, w, meta = locate_point(mesh, point, tolerance, part)
    pv = part_view(res, mesh, meta.get("part", ""), nodes)
    if pv is not None:
        meta["stresses"] = "averaged over the elements of this part"
    view = pv if pv is not None else describe(res, mesh.n_nodes, nodes)     # the fields at the element's nodes only
    ks = [case_index(view, case)]
    ks = list(range(len(view.cases))) if ks == [None] else ks
    names = [_field_name(view, field)] if field else list(view.fields)
    j = view.step_index(step)
    values = {view.cases[k]: {nm: float(w @ view.field(nm, k, j)) for nm in names} for k in ks}
    out = {"analysis": analysis, "point": [float(x) for x in point], "located": meta, "step": j,
           "time_s": None if view.times is None else float(view.times[j]), "values": values,
           "units": {nm: unit_of(nm) for nm in names}}
    if history and view.times is not None:
        out["times"] = [float(t) for t in view.times]
        out["history"] = {view.cases[k]: {nm: [float(w @ view.field(nm, k, s)) for s in range(view.n_steps)] for nm in names}
                          for k in ks}
    return out


# ------------------------------------------------------------------------------------------------ hotspots
def part_of_nodes(mesh) -> np.ndarray:
    part = np.full(mesh.n_nodes, -1, np.int64)
    E, P = elements_of(mesh)
    for p in range(len(mesh.part_names)):
        e = E[P == p]
        part[e[e >= 0]] = p
    return part


def nodes_of_parts(mesh, parts: list[int]) -> np.ndarray:
    """Mask of the nodes of the elements of these parts, a node shared with another part included."""
    keep = np.zeros(mesh.n_nodes, bool)
    E, P = elements_of(mesh)
    e = E[np.isin(P, parts)]
    keep[e[e >= 0]] = True
    return keep


@command(readonly=True, results=NODAL_RESULTS)
def hotspots(self, analysis: str, case: str = "", field: str = "", n: int = 5, radius: float = 0.0, largest: bool = True,
             step: int = -1, parts: str = "", exclude: str = "", exclude_distance: float = 0.0) -> dict:
    """The n largest (largest=False: smallest) local extrema of a nodal field: nodes at least `radius` mm apart (0 = 5 % of
    the model diagonal), best first, with position, value, share of the extreme and part. case empty = the case that holds
    the global extreme, field empty = the default field, step = output time of a time result (-1 = last). Stress maxima at
    supports, sharp corners and point loads are singularities: they grow with the mesh refinement. Filters: `parts` =
    only the nodes of these parts (names separated by commas); `exclude` = selections (separated by commas) whose faces
    and the band of `exclude_distance` mm around them (0 = radius) are left out: the interface with a rigid part or a
    support, where the peaks are singular. A node shared by two parts belongs to both."""
    view, mesh, _ = view_and_mesh(self, analysis)
    if not view.cases:
        raise CommandError(f"analysis {analysis!r} has no nodal fields")
    name = _field_name(view, field)
    k = case_index(view, case)
    j = view.step_index(step)
    if k is None:
        ext = [extrema(view.field(name, c, j)) for c in range(len(view.cases))]
        k = int(np.nanargmax([e[2] for e in ext]) if largest else np.nanargmin([e[0] for e in ext]))
    vals = np.array(view.field(name, k, j), float)
    xyz = mesh.nodes[:len(vals)]
    diag = float(np.linalg.norm(xyz.max(axis=0) - xyz.min(axis=0))) or 1.0
    r = float(radius) if radius > 0 else 0.05 * diag
    from feab.post.convergence import pick_peaks           # not at the top: the MCP start imports no solver
    part = part_of_nodes(mesh)
    filters = {}
    names = [x.strip() for x in parts.split(",") if x.strip()]
    if names:
        unknown = [x for x in names if x not in mesh.part_names]
        if unknown:
            raise CommandError(f"hotspots: no part {', '.join(map(repr, unknown))} (parts: {', '.join(mesh.part_names)})")
        keep = nodes_of_parts(mesh, [mesh.part_names.index(x) for x in names])[:len(vals)]
        vals[~keep] = np.nan
        filters["parts"] = names
    sels = [x.strip() for x in exclude.split(",") if x.strip()]
    if sels:
        from scipy.spatial import cKDTree
        from feab.discrete import resolve_selection
        band = float(exclude_distance) if exclude_distance > 0 else r
        with command_errors("hotspots: exclude", (Exception,)):
            nodes = np.unique(np.concatenate([mesh.tris[resolve_selection(self.project.selection(s), mesh)].ravel()
                                              for s in sels]))
        near = cKDTree(mesh.nodes[nodes]).query(xyz, distance_upper_bound=band)[0] <= band
        vals[near] = np.nan
        filters.update(exclude=sels, exclude_distance_mm=band, excluded_nodes=int(near.sum()))
    ids = pick_peaks(vals, xyz, max(int(n), 1), r, largest)
    ref = vals[ids[0]] if ids else 0.0
    spots = [{"rank": i + 1, "node": nd, "xyz": [float(x) for x in xyz[nd]], "value": float(vals[nd]),
              "share_of_extreme": float(vals[nd] / ref) if ref else None,
              "part": mesh.part_names[part[nd]] if 0 <= part[nd] < len(mesh.part_names) else ""} for i, nd in enumerate(ids)]
    return {"analysis": analysis, "case": view.cases[k], "field": name, "unit": unit_of(name), "step": j,
            "time_s": None if view.times is None else float(view.times[j]), "radius_mm": r, "spots": spots,
            **({"filters": filters} if filters else {})}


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
    FEAB tet10 node order is the VTK one), quadratic triangles (cells (m, 6) = VTK_QUADRATIC_TRIANGLE 22) or the cells of a
    hex mesh ((m, 20): VTK_QUADRATIC_HEXAHEDRON 25, a row padded with -1 = VTK_QUADRATIC_WEDGE 26; CalculiX = VTK order).
    point_data: name -> (n,) or (n, 3)."""
    nodes, cells = np.asarray(nodes, float), np.asarray(cells, np.int64)
    ctype = np.full(len(cells), {10: 24, 6: 22, 20: 25}[cells.shape[1]] if len(cells) else 24)
    count = (cells >= 0).sum(axis=1)
    ctype[count == 15] = 26
    pd = []
    for name, a in point_data.items():
        a = np.asarray(a, float)
        pd.append(_vtk_array(_xml(name), a, 1 if a.ndim == 1 else a.shape[1]))
    cd = [_vtk_array(_xml(name), np.asarray(a, float)) for name, a in (cell_data or {}).items()]
    parts = ['<?xml version="1.0"?>', '<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt32">',
             f'<UnstructuredGrid><Piece NumberOfPoints="{len(nodes)}" NumberOfCells="{len(cells)}">',
             f"<PointData>{''.join(pd)}</PointData>", f"<CellData>{''.join(cd)}</CellData>",
             f"<Points>{_vtk_array('Points', nodes, 3)}</Points>",
             "<Cells>", _vtk_array("connectivity", cells[cells >= 0], 1, "Int64"),
             _vtk_array("offsets", np.cumsum(count), 1, "Int64"),
             _vtk_array("types", ctype, 1, "UInt8"), "</Cells></Piece></UnstructuredGrid></VTKFile>"]
    Path(path).write_text("\n".join(parts), encoding="utf-8")


def _xml(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")


def export_columns(view: ResultView, case, step: int) -> tuple[list[str], list[np.ndarray]]:
    """Names and (n,) columns of every field of the selected case(s): 'field' for one case, 'field | case' for several."""
    k = case_index(view, case)
    ks = list(range(len(view.cases))) if k is None else [k]
    names, cols = [], []
    for c in ks:
        for nm in view.fields:
            names.append(nm if len(ks) == 1 else f"{nm} | {view.cases[c]}")
            cols.append(view.field(nm, c, step))
    return names, cols


_CONTROL = re.compile(r"[\x00-\x1f\x7f-\x9f\u2028\u2029]")


def csv_text(s: str) -> str:
    """A name as one quoted CSV field on one line: quotes doubled, line breaks and other control characters made blanks, and
    a leading = + - @ made text (a spreadsheet would take the cell for a formula)."""
    s = _CONTROL.sub(" ", str(s)).replace('"', '""')
    return '"' + ("'" + s if s[:1] in ("=", "+", "-", "@") else s) + '"'


def csv_cell(v: object) -> object:
    """A cell for the csv module (which quotes): a text with its control characters made blanks and a leading = + - @
    made text, as in `csv_text`; a number as it is."""
    if not isinstance(v, str):
        return v
    s = _CONTROL.sub(" ", v)
    return "'" + s if s[:1] in ("=", "+", "-", "@") else s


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
    k = case_index(view, case)
    p = self.output_path(path, (f".{fmt}",), "export_results")
    p.parent.mkdir(parents=True, exist_ok=True)
    if fmt == "csv":
        table = np.column_stack([np.arange(n), xyz, *cols])
        header = ",".join(["node", "x", "y", "z", *map(csv_text, names)])
        np.savetxt(p, table, delimiter=",", header=header, comments="", fmt=["%d"] + ["%.9g"] * (3 + len(cols)),
                   encoding="utf-8-sig")                       # with the mark Excel reads the names of the user right
    else:
        data = dict(zip(names, cols))
        if view.disp is not None:
            for c in (range(len(view.cases)) if k is None else [k]):
                data["displacement" if k is not None else f"displacement | {view.cases[c]}"] = view.displacement(c, step)
        cells = mesh.elements if len(mesh.elements) else mesh.tris
        if not len(cells):
            raise CommandError("export_results: the mesh has no elements")
        write_vtu(p, mesh.nodes[:n], cells, data, {"part": (mesh.element_part if len(mesh.elements) else mesh.tri_parts[:, 0]).astype(float)})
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
    E, P = elements_of(mesh)
    e = E[P == part]
    return np.unique(e[e >= 0])


class PartNodes:
    """The nodes of the parts one after the other: a node on the interface of parts once per part, each time with the
    stresses of that part alone (`StaticResults.part_stress`; a result without them: the averaged ones in every part)."""

    def __init__(self, res, mesh):
        idx = [i[i < mesh.n_nodes] for i in (_nodes_of_part(mesh, p) for p in range(len(mesh.part_names)))]
        self.res, self.node = res, np.concatenate([*idx, np.zeros(0, np.int64)]).astype(np.int64)
        self.part = np.repeat(np.arange(len(idx)), [len(i) for i in idx])
        self.at, self.rows = np.zeros(0, np.int64), np.zeros(0, np.int64)
        if getattr(res, "side_node", None) is not None:
            start = np.r_[0, np.cumsum([len(i) for i in idx])]
            at = [start[p] + np.searchsorted(idx[p], n) for n, p in zip(res.side_node, res.side_part)]
            ok = np.array([a < start[p + 1] and self.node[a] == n for a, n, p in zip(at, res.side_node, res.side_part)], bool)
            self.at, self.rows = np.asarray(at, np.int64)[ok], np.flatnonzero(ok)

    def stress(self, k: int) -> np.ndarray:
        """(entries, 6) of the case k."""
        S = self.res.S[self.node, :, k]
        if len(self.at):
            S[self.at] = self.res.side_S[self.rows, :, k]
        return S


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
            mat = project.material_of(pname)
        except Exception:                                              # a part without a material has no strength
            continue
        vi = vm[idx]                                                   # the values at the nodes of the part (a copy)
        if getattr(res, "side_node", None) is not None and vm.ndim == 2:   # its own stresses at the nodes shared with others
            from feab.kernel.recovery import von_mises
            rows = np.flatnonzero(res.side_part == p)
            sn = res.side_node[rows]
            at = np.minimum(np.searchsorted(idx, sn), len(idx) - 1)    # idx is sorted (np.unique)
            mine = idx[at] == sn
            vi[at[mine]] = von_mises(res.side_S[rows[mine]])
        parts.append((pname, mat, vi.reshape(len(idx), -1, vm.shape[-1]).max(axis=(0, 1)), idx, vi))   # peak per case
    T = node_temperatures(res)
    if T is not None:
        from feab.kernel import temperature as kt
    rows = []
    for k, cname in enumerate(res.case_names):
        for pname, mat, peak, idx, vi in parts:
            m = float(peak[k])
            row = {"case": cname, "part": pname, "material": mat.name, "Re": mat.Re, "Rm": mat.Rm, "max_von_mises_MPa": m,
                   "safety_Re": (mat.Re / m) if mat.Re > 0 and m > 0 else None,
                   "safety_Rm": (mat.Rm / m) if mat.Rm > 0 and m > 0 else None}
            if T is not None and vm.ndim == 2 and any(kt.given(mat.temperature_table, x) for x in ("Re", "Rm")):
                row.update(_safety_at_temperature(mat, vi[:, k], T[idx, k]))
            rows.append(row)
    return rows


def node_temperatures(res) -> np.ndarray | None:
    """(n, nc) nodal temperatures of a static result with temperature-dependent materials (T_ref + dT, or the uniform
    material temperature of a shell / 2D analysis), else None (the strengths are the constants: no temperature is known)."""
    from feab.kernel.temperature import result_temperatures
    U = getattr(res, "U", None)
    if U is None:
        return None
    return result_temperatures(getattr(res, "info", None), getattr(res, "dT", None), U.shape[0], len(res.case_names))


def _safety_at_temperature(mat, vm: np.ndarray, T: np.ndarray) -> dict:
    """Safety factors with Re(T), Rm(T) at every node of a part: the smallest Re(T) / vm and Rm(T) / vm, with the strength
    and the temperature at the node that governs (Re first)."""
    from feab.kernel import temperature as kt
    out: dict = {}
    for name, const in (("Rm", mat.Rm), ("Re", mat.Re)):
        R = kt.property_at(mat.temperature_table, name, const, T)
        with np.errstate(divide="ignore", invalid="ignore"):
            f = np.where((vm > 0) & (R > 0), R / np.where(vm > 0, vm, 1.0), np.inf)
        i = int(np.argmin(f))
        if np.isfinite(f[i]):
            out.update({f"safety_{name}": float(f[i]), name: float(R[i]), "T_degC": float(T[i])})
    return out


@command(readonly=True)
def result_overview(self, analysis: str) -> dict:
    """The tables of the result panel of a solved analysis: extremes (min / max of every field per case), reactions with
    the equilibrium check (sum of the reactions and the imbalance), warnings of the solver, safety factors against Re and
    Rm per part (static results with a material strength), the modal / buckling table and the load path (the states of an
    arc-length or nonlinear static analysis: `load_path_rows`) and the plies of layered shells (`ply_rows`). Frame results give reactions, the equilibrium check and
    (modal / buckling) the modes."""
    view, mesh, res = view_and_mesh(self, analysis, nodal=False)
    extremes = [{"field": f, "unit": unit_of(f), **row}
                for f, rows in field_table(view, result_sides(res, mesh)).items() for row in rows]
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
            "times": None if view.times is None else [float(t) for t in view.times], "path": view.path or [],
            "plies": ply_rows(info)}


def ply_rows(info: dict) -> list[dict]:
    """The plies of the layered shells of a static result (`info.laminate`), a row per case, part and ply: its material and
    angle, the largest |stress| along and across the fibre and in shear, the smallest reserve factor R of the failure
    criterion (None: the material has no strengths of a ply)."""
    lam = info.get("laminate") or {}
    return [{"case": case, "part": part, "ply": p["ply"], "material": p["material"], "angle": p["angle"], "criterion": lam["criterion"],
             **dict(zip(("sigma_1_MPa", "sigma_2_MPa", "tau_12_MPa"), p["max_abs_stress_MPa"])), "reserve": p["min_reserve_factor"]}
            for case, c in lam.get("cases", {}).items() for part, rec in c["parts"].items() for p in rec["plies"]]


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
