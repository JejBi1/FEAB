"""Commands that evaluate a solved analysis: `path_results` (fields on a line, stress linearization), `section_force`,
`error_estimate` (Zienkiewicz-Zhu), `plasticity_assessment` (Neuber / Glinka), `margins` (ECSS margins of safety),
`sine_assessment` (resonances, limit, notching), `steel_check` (EN 1993-1-1 members of a frame).
The numerics are in `feab.post` (path, section, error_estimate, plasticity, margins, sine, steel_check); these commands find the result, the
mesh and the materials."""
from __future__ import annotations

import dataclasses as dc

import numpy as np

from feab.app.results_api import STRESS_3D, _case_index, _field_name, unit_of, view_and_mesh
from feab.app.session import NODAL_RESULTS, STATIC_RESULTS, CommandError, Session, command


@command(readonly=True, results=NODAL_RESULTS)
def path_results(self: Session, analysis: str, start: list[float], end: list[float], points: int = 41, case: str = "",
                 fields: list[str] | None = None, step: int = -1, linearize: bool = True, tolerance: float = 0.0) -> dict:
    """The nodal fields of a solved analysis on the straight path from `start` to `end` (mm), `points` equally spaced
    points (odd: Simpson), interpolated with the tet10 shape functions; `fields` = names (empty = all). With a stress
    tensor (static) and `linearize`: membrane, bending and peak stresses along the path as a stress classification line
    (ASME VIII-2 Annex 5-A), their von Mises and Tresca equivalents at both ends. A point farther than `tolerance`
    (0 = 5 % of the element size) outside the mesh is an error."""
    from feab.post.path import PathError, linearize as lin, points as pts
    view, mesh, _ = view_and_mesh(self, analysis)
    if not len(mesh.tets):
        raise CommandError(f"analysis {analysis!r}: a path needs a solid (tet10) mesh")
    try:
        X, s = pts(start, end, int(points))
    except PathError as e:
        raise CommandError(str(e)) from None
    loc = mesh.locator()
    tr = loc.locate(X, far=None)
    tol = float(tolerance) if tolerance > 0 else 0.05 * float(loc.size(tr.elem).max())
    inside = tr.inside if tr.inside is not None else tr.distance == 0.0
    bad = np.nonzero(~inside & (tr.distance > tol))[0]
    if len(bad):
        i = int(bad[0])
        raise CommandError(f"path point {[round(float(x), 4) for x in X[i]]} (s = {s[i]:.4g} mm) is outside the mesh "
                           f"({tr.distance[i]:.4g} mm from it; tolerance {tol:.4g} mm): {len(bad)} point(s) outside")
    conn = mesh.tets[tr.elem]                                   # (n, 10)
    k = _case_index(view, case)
    k = 0 if k is None else k
    j = view.step_index(step)
    names = [_field_name(view, f) for f in fields] if fields else list(view.fields)

    def sample(name):
        return np.einsum("pi,pi->p", tr.N, view.field(name, k, j)[conn])
    out = {"analysis": analysis, "case": view.cases[k], "start": [float(x) for x in X[0]], "end": [float(x) for x in X[-1]],
           "s_mm": [float(x) for x in s], "values": {nm: [float(v) for v in sample(nm)] for nm in names},
           "units": {nm: unit_of(nm) for nm in names}}
    if linearize and all(nm in view.fields for nm in STRESS_3D):
        S = np.stack([sample(nm) for nm in STRESS_3D], axis=1)
        out["linearization"] = lin(s, S)
    return out


@command(readonly=True, results=STATIC_RESULTS)
def section_force(self: Session, analysis: str, point: list[float], normal: list[float] | None = None,
                  parts: list[str] | None = None, cases: str = "") -> dict:
    """Force and moment through a cut of a solved static analysis: the plane through `point` with the `normal` (the
    positive side = the elements whose centroid lies on the normal side), limited to `parts`; without a normal, the
    interface between `parts` (positive side) and the rest. Returns per case the force and the moment (about `point`) that
    the negative side exerts on the positive one, the normal force N (> 0 tension), shear, torsion and bending moment.
    Surface springs, rigid faces and FE bolts across the cut are not counted (their forces are not element forces)."""
    from feab.post.section import SectionError, section_forces
    a, mesh, dm, names = self._static_assessment(analysis, "section_force", cases)
    res = self.results(analysis)
    allc = list(res.case_names)
    unknown = [c for c in names if c not in allc]
    if unknown:
        raise CommandError(f"section_force: unknown case(s) {', '.join(unknown)} (cases: {', '.join(allc)})")
    kc = [allc.index(c) for c in names] if names else list(range(len(allc)))
    if normal is None and not parts:
        raise CommandError("section_force: give a normal (a plane cut) or parts (an interface)")
    try:
        pidx = [mesh.part_index(p) for p in parts or []]
        return {"analysis": analysis, **section_forces(mesh, dm, res, kc, point, normal, pidx)}
    except (SectionError, ValueError) as e:
        raise CommandError(f"section_force: {e}") from None


@command(readonly=True, results=STATIC_RESULTS)
def error_estimate(self: Session, analysis: str, cases: str = "", top: int = 10) -> dict:
    """Zienkiewicz-Zhu estimate of the discretization error of a solved static analysis (energy norm): per case the
    global relative error eta (sqrt of error energy / (strain energy + error energy)) and the `top` elements with the
    largest indicator eta_e (1 = an even share of the error; refine where eta_e >> 1), their centroid and part. A local
    peak at a singularity (re-entrant corner, point load, support edge) does not go away with refinement."""
    from feab.post.error_estimate import estimate
    a, mesh, dm, names = self._static_assessment(analysis, "error_estimate", cases)
    res = self.results(analysis)
    allc = list(res.case_names)
    unknown = [c for c in names if c not in allc]
    if unknown:
        raise CommandError(f"error_estimate: unknown case(s) {', '.join(unknown)} (cases: {', '.join(allc)})")
    n = len(mesh.nodes)
    alpha = dm.arrays.get("alpha")
    out = {}
    for name in names or allc:
        k = allc.index(name)
        dT = res.dT[:n, k] if getattr(res, "dT", None) is not None else None
        r = estimate(mesh.nodes, mesh.tets, dm.mat_of, dm.Ctab, np.ascontiguousarray(res.U[:n, :, k]).ravel(), res.S[:n, :, k],
                     alpha, dT)
        order = np.argsort(-r["element_eta"])[:max(int(top), 0)]
        cen = mesh.nodes[mesh.tets[order, :4]].mean(axis=1)
        out[name] = {"eta": r["eta"], "error_norm_sq_Nmm": r["error_energy"], "solution_norm_sq_Nmm": r["strain_energy"],
                     "elements_above_2": int((r["element_eta"] > 2.0).sum()),
                     "worst": [{"element": int(e), "eta_e": float(r["element_eta"][e]), "centroid": [float(x) for x in c],
                                "part": mesh.part_names[int(mesh.tet_part[e])]} for e, c in zip(order, cen)]}
    return {"analysis": analysis, "elements": int(len(mesh.tets)), "cases": out}


@command(readonly=True, results=STATIC_RESULTS)
def plasticity_assessment(self: Session, analysis: str, case: str = "", n: int = 5, radius: float = 0.0,
                          strain_limit: float = 0.0, plastic_zone_limit: float = 0.05) -> dict:
    """Local elastic-plastic stress and strain at the von Mises peaks of a linear static result above the yield: the
    Neuber and the Glinka (ESED) rule on the monotonic curve of the material of each part (Re and plastic_Et, or
    plastic_curve). `n` peaks at least `radius` mm apart (0 = 5 % of the model size) per case ('' = all cases);
    `strain_limit` > 0 = the allowed total strain (pass / fail with the Neuber strain, the larger one). A part whose share
    of nodes above the yield exceeds `plastic_zone_limit` is reported: the rules hold for a local plastic zone only."""
    from feab.app.results_api import _part_of_nodes, pick_hotspots
    from feab.post.plasticity import assess
    view, mesh, _ = view_and_mesh(self, analysis)
    if view.kind != "static":
        raise CommandError(f"analysis {analysis!r}: the plasticity assessment needs a static result")
    k0 = _case_index(view, case)
    part = _part_of_nodes(mesh)
    mats = [self.project.material_of(pn) for pn in mesh.part_names]
    xyz = mesh.nodes[:mesh.n_nodes]
    r = float(radius) if radius > 0 else 0.05 * (float(np.linalg.norm(xyz.max(axis=0) - xyz.min(axis=0))) or 1.0)
    out, warn = {}, []
    for k in (range(len(view.cases)) if k0 is None else [k0]):
        vm = view.field("von Mises [MPa]", k)
        rows, zones = assess(vm, part[:len(vm)], mats, lambda v: pick_hotspots(v, xyz, max(int(n), 1), r), strain_limit,
                             plastic_zone_limit)
        for row in rows:
            row["part"] = mesh.part_names[row["part"]]
            if "error" not in row:
                row["xyz"] = [float(x) for x in xyz[row["node"]]]
        warn += [f"{view.cases[k]}: {100 * sh:.1f} % of the nodes of part {mesh.part_names[p]!r} are above the yield: not a "
                 "local plastic zone, the notch rules do not apply (use nonlinear_static)" for p, sh in zones.items()]
        out[view.cases[k]] = rows
    return {"analysis": analysis, "radius_mm": r, "cases": out, "warnings": warn}


@command(readonly=True, results=STATIC_RESULTS)
def margins(self: Session, analysis: str, cases: str = "", FOSY: float = 1.1, FOSU: float = 1.25, KM: float = 1.0,
            KP: float = 1.0, KQ: float = 1.0, unit_cases: dict | None = None, axial_g: float = 0.0, lateral_g: float = 0.0,
            axis: str = "z", directions: int = 8, exclude: list[str] | None = None, exclude_radius: float = 0.0,
            parts: list[str] | None = None) -> dict:
    """Margins of safety in the form of ECSS-E-ST-32-10 for a solved static analysis: per part and limit load case
    MoS_yield = Re / (FOSY x KM x KP x KQ x sigma_vM) - 1 and MoS_ultimate = Rm / (FOSU x ...) - 1 at the largest von
    Mises stress of the part (Re, Rm of its material), the governing case of every part and the smallest margin.
    Limit load cases: `cases` (comma separated, '' = all cases and combinations), or quasi-static loads: `unit_cases` =
    {"x": case, "y": case, "z": case} of 1 g along +x, +y, +z, superposed for axial +-`axial_g` along `axis` with
    `lateral_g` in `directions` lateral directions. `exclude` = selections whose nodes (and the nodes within
    `exclude_radius` mm of them) do not count: stress singularities at supports and point loads."""
    from feab.discrete import resolve_selection
    from feab.kernel.recovery import von_mises
    from feab.post.margins import Factors, MarginError, governing, part_margins, qsl_vectors, superpose
    from scipy.spatial import cKDTree
    from feab.app.results_api import _part_of_nodes
    view, mesh, _ = view_and_mesh(self, analysis)
    if view.kind != "static" or not all(nm in view.fields for nm in STRESS_3D):
        raise CommandError(f"analysis {analysis!r}: margins need a static result with stresses")
    f = Factors(FOSY, FOSU, KM, KP, KQ)
    n = mesh.n_nodes
    xyz = mesh.nodes[:n]
    part = _part_of_nodes(mesh)
    keep = np.ones(n, bool)
    for s in exclude or []:
        try:
            nodes = np.unique(mesh.tris[resolve_selection(self.project.selection(s), mesh)])
        except Exception as e:
            raise CommandError(f"margins: exclude {s!r}: {e}") from None
        nodes = nodes[nodes < n]
        keep[nodes] = False
        if exclude_radius > 0:
            near = cKDTree(xyz[nodes]).query_ball_point(xyz, float(exclude_radius))
            keep &= ~np.array([bool(x) for x in near])
    if parts:
        try:
            want = [mesh.part_index(p) for p in parts]
        except Exception as e:
            raise CommandError(f"margins: {e}") from None
        keep &= np.isin(part, want)
    mats = [self.project.material_of(pn) for pn in mesh.part_names]
    Re, Rm = [m.Re for m in mats], [m.Rm for m in mats]

    def stress(k):
        return np.stack([view.field(nm, k) for nm in STRESS_3D], axis=1)
    loads: list[tuple[str, np.ndarray]] = []
    if unit_cases:
        if set(unit_cases) != set("xyz"):
            raise CommandError("margins: unit_cases must name the 1 g cases of x, y and z")
        S1 = np.stack([stress(_case_index(view, unit_cases[c])) for c in "xyz"], axis=2)
        try:
            loads = [(name, superpose(S1, g)) for name, g in qsl_vectors(axial_g, lateral_g, axis, directions)]
        except MarginError as e:
            raise CommandError(f"margins: {e}") from None
        if not loads:
            raise CommandError("margins: give axial_g and / or lateral_g with unit_cases")
    else:
        names = [c.strip() for c in cases.split(",") if c.strip()] or list(view.cases)
        loads = [(nm, stress(_case_index(view, nm))) for nm in names]
    table = {}
    try:
        for name, S in loads:
            rows = part_margins(von_mises(S), part, Re, Rm, f, keep)
            for r in rows:
                r["xyz"] = [float(x) for x in xyz[r["node"]]]
            table[name] = rows
    except MarginError as e:
        raise CommandError(f"margins: {e}") from None
    gov = governing(table)
    notes = [f"part {mesh.part_names[p]!r}: material {mats[p].name!r} has no " + " and no ".join(
        w for w, v in (("Re", Re[p]), ("Rm", Rm[p])) if not v > 0) for p in range(len(mats)) if not (Re[p] > 0 and Rm[p] > 0)]

    def named(r):
        return {**r, "part": mesh.part_names[r["part"]]}
    worst = min(gov.values(), key=lambda r: r["MoS_min"]) if gov else None
    return {"analysis": analysis, "factors": dc.asdict(f), "design_load_factor": f.load, "load_cases": len(table),
            "parts": {mesh.part_names[p]: named(r) for p, r in sorted(gov.items())},
            "minimum": named(worst) if worst else None, "pass": bool(worst is None or worst["MoS_min"] >= 0.0),
            "cases": {c: [named(r) for r in rows] for c, rows in table.items()}, "notes": notes,
            "nodes_not_counted": int((~keep).sum())}


@command(readonly=True, results=("response",))
def sine_assessment(self: Session, analysis: str, probe: str, case: str = "", key: str = "acc_g", component: str = "",
                    limit: float | list | None = None, min_amplification: float = 1.5, max_peaks: int = 10) -> dict:
    """Sine vibration at a probe of a solved harmonic analysis (sine base input): the resonance search on the probe
    response per unit input (frequency, amplification, Q from the half-power points), and with a `limit` (a number or a
    table [[Hz, value], ...] log-log interpolated; the qualification level of the unit at the probe, an allowable stress
    ...) the margin 20 log10(limit / response) dB and the primary notching of the input (input x min(1, limit / response):
    the notched input profile and the notch bands). `key` = the probe quantity (acc_g, u_mm, von_mises_MPa, S_MPa),
    `component` = x | y | z (stress: xx ...) or '' = the magnitude of the resultant."""
    from feab.post.probes import KEYS
    from feab.post.sine import SineError, loglog, magnitude, notch, resonances
    res = self.results(analysis)
    if not getattr(res, "probes", None) or res.info.get("probe_kind", "harmonic") != "harmonic" or not len(res.frequencies):
        raise CommandError(f"analysis {analysis!r}: the sine assessment needs a harmonic result with probes")
    if probe not in res.probes:
        raise CommandError(f"sine_assessment: no probe {probe!r} (probes: {', '.join(res.probes)})")
    d = res.probes[probe]
    if key not in d:
        raise CommandError(f"sine_assessment: probe {probe!r} has no {key!r} (keys: {', '.join(d)})")
    names = list(res.case_names)
    if case and case not in names:
        raise CommandError(f"sine_assessment: no case {case!r} (cases: {', '.join(names)})")
    k = names.index(case) if case else 0
    f = np.asarray(res.frequencies, float)
    x = np.abs(d["input_g"][:, k]) if "input_g" in d else np.ones_like(f)
    try:
        r = magnitude(d[key][..., k], component, KEYS.get(key, ("", None))[1])
        per_input = np.where(x > 0, r / np.where(x > 0, x, 1.0), 0.0)
        peaks = resonances(f, per_input, min_amplification, max_peaks)
        out = {"analysis": analysis, "probe": probe, "case": names[k], "key": key, "component": component or "magnitude",
               "unit": KEYS.get(key, ("",))[0], "per_unit_input": "input_g" in d, "resonances": peaks,
               "peak_response": float(r.max()), "peak_at_Hz": float(f[int(np.argmax(r))])}
        if limit is not None:
            lim = np.full_like(f, float(limit)) if np.isscalar(limit) else loglog(limit, f)
            n = notch(f, x, r, lim)
            out.update({"limit": limit, "min_margin_dB": n["min_margin_dB"], "min_margin_at_Hz": n["min_margin_at_Hz"],
                        "notched": n["notched"], "notch_bands": n["bands"],
                        "notched_input": [[float(a), float(b)] for a, b in zip(f, n["notched_input"])]})
    except (SineError, ValueError) as e:
        raise CommandError(f"sine_assessment: {e}") from None
    return out


@command(readonly=True, results=("frame",))
def steel_check(self: Session, analysis: str, cases: str = "", members: list[str] | None = None,
                buckling: dict | None = None, restrained: list[str] | None = None, gamma_M0: float = 1.0,
                gamma_M1: float = 1.0) -> dict:
    """Member checks of a solved frame_static analysis in the form of EN 1993-1-1 (feab/post/steel_check.py): per member
    and case the section class (Table 5.2), the cross-section check (6.2), flexural buckling (6.3.1), lateral-torsional
    buckling of I sections (6.3.2, M_cr with C1 of the end moments) and the interaction (6.3.3, Annex B); fy = Re of the
    section material. `buckling` = {member: {ky, kz, k_LT}} effective length factors (default 1), `restrained` = members
    with a continuous lateral restraint (no LTB). Returns the governing check of every member and the largest
    utilization."""
    from feab.analytic.frame import section_of
    from feab.post.steel_check import SteelCheckError, check_member
    res = self.results(analysis)
    frame = self.project.frame
    if not hasattr(res, "diagrams") or frame is None:
        raise CommandError(f"analysis {analysis!r}: the steel check needs a solved frame_static analysis")
    names = [c.strip() for c in cases.split(",") if c.strip()] or list(res.case_names)
    nodes = {n.name: n.xyz for n in frame.nodes}
    secs = {s.name: s for s in frame.sections}
    out, worst = {}, None
    for m in frame.members:
        if members and m.name not in members:
            continue
        if m.through is not None:
            out[m.name] = {"note": "a curved member is not checked (straight members only)"}
            continue
        fs = secs[m.section]
        sec = section_of(fs)
        mat = self.project.material(fs.material)
        L = float(np.linalg.norm(np.subtract(nodes[m.end], nodes[m.start])))
        bk = (buckling or {}).get(m.name, {})
        rows = {}
        for cn in names:
            d = res.member(m.name, cn)
            N = max(-float(np.min(d["N"])), 0.0)
            ends = lambda q: (float(q[0]), float(q[-1]), float(q[int(np.argmax(np.abs(q)))]))   # noqa: E731
            V = float(np.max(np.hypot(d["Vy"], d["Vz"])))
            try:
                rows[cn] = check_member(sec, float(mat.Re), mat.E, mat.E / (2 * (1 + mat.nu)), L, N, ends(np.asarray(d["My"])),
                                        ends(np.asarray(d["Mz"])), V, ky=float(bk.get("ky", 1.0)), kz=float(bk.get("kz", 1.0)),
                                        k_lt=float(bk.get("k_LT", 1.0)), restrained=m.name in (restrained or []),
                                        gamma_M0=gamma_M0, gamma_M1=gamma_M1)
            except SteelCheckError as e:
                raise CommandError(f"steel_check: member {m.name!r}: {e}") from None
        gc = max(rows, key=lambda c: rows[c]["max_utilization"])
        out[m.name] = {"section": sec.name, "length_mm": L, "fy": float(mat.Re), "cases": rows, "governing_case": gc,
                       "max_utilization": rows[gc]["max_utilization"], "governing": rows[gc]["governing"],
                       "ok": all(r["ok"] for r in rows.values())}
        if worst is None or rows[gc]["max_utilization"] > worst[1]:
            worst = (m.name, rows[gc]["max_utilization"])
    return {"analysis": analysis, "gamma_M0": gamma_M0, "gamma_M1": gamma_M1, "members": out,
            "max_utilization": None if worst is None else {"member": worst[0], "value": worst[1]},
            "ok": all(v.get("ok", True) for v in out.values())}
