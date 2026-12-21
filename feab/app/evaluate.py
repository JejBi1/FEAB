"""Commands that evaluate a solved analysis: `path_results` (fields on a line, stress linearization), `section_force`,
`error_estimate` (Zienkiewicz-Zhu), `plasticity_assessment` (Neuber / Glinka), `margins` (ECSS margins of safety),
`sine_assessment` (resonances, limit, notching), `steel_check` (EN 1993-1-1 members of a frame), `crack_assessment`
(BS 7910 FAD and Paris growth on a stress classification line).
The numerics are in `feab.post` (path, section, error_estimate, plasticity, margins, sine, steel_check, fracture);
these commands find the result, the mesh and the materials."""
from __future__ import annotations

import dataclasses as dc

import numpy as np

from feab.app.results_api import STRESS_3D, _case_index, _field_name, unit_of, view_and_mesh
from feab.app.session import NODAL_RESULTS, STATIC_RESULTS, CommandError, Session, command


@command(readonly=True, results=NODAL_RESULTS, tet10=True)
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


@command(readonly=True, results=STATIC_RESULTS, tet10=True)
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


@command(readonly=True, results=STATIC_RESULTS, tet10=True)
def error_estimate(self: Session, analysis: str, cases: str = "", top: int = 10) -> dict:
    """Zienkiewicz-Zhu estimate of the discretization error of a solved static analysis (energy norm): per case the
    global relative error eta (sqrt of error energy / (strain energy + error energy)) and the `top` elements with the
    largest indicator eta_e (1 = an even share of the error; refine where eta_e >> 1), their centroid and part. A local
    peak at a singularity (re-entrant corner, point load, support edge) does not go away with refinement."""
    mesh, per_case = zz_estimates(self, analysis, cases, "error_estimate")
    out = {}
    for name, r in per_case.items():
        order = np.argsort(-r["element_eta"])[:max(int(top), 0)]
        cen = mesh.nodes[mesh.tets[order, :4]].mean(axis=1)
        out[name] = {"eta": r["eta"], "error_norm_sq_Nmm": r["error_energy"], "solution_norm_sq_Nmm": r["strain_energy"],
                     "elements_above_2": int((r["element_eta"] > 2.0).sum()),
                     "worst": [{"element": int(e), "eta_e": float(r["element_eta"][e]), "centroid": [float(x) for x in c],
                                "part": mesh.part_names[int(mesh.tet_part[e])]} for e, c in zip(order, cen)]}
    return {"analysis": analysis, "elements": int(len(mesh.tets)), "cases": out}


def zz_estimates(self: Session, analysis: str, cases, cmd: str) -> tuple:
    """(mesh, {case: `feab.post.error_estimate.estimate` result}) of a static analysis (solved first when needed); `cases`
    = names (comma separated) or empty for all."""
    from feab.post.error_estimate import estimate_cases
    _a, mesh, dm, names = self._static_assessment(analysis, cmd, cases)
    res = self.results(analysis)
    allc = list(res.case_names)
    unknown = [c for c in names if c not in allc]
    if unknown:
        raise CommandError(f"{cmd}: unknown case(s) {', '.join(unknown)} (cases: {', '.join(allc)})")
    n, alpha = len(mesh.nodes), dm.arrays.get("alpha")
    chosen = names or allc
    dT = getattr(res, "dT", None)
    cases = [(np.ascontiguousarray(res.U[:n, :, k]).ravel(), res.S[:n, :, k], None if dT is None else dT[:n, k])
             for k in map(allc.index, chosen)]
    if (res.info or {}).get("temperature_dependent"):   # E(T), nu(T), alpha(T) of the solution, per case (its field)
        from feab.kernel.temperature import result_elasticity
        out = {}
        for c, x in zip(chosen, cases):
            mo, C, al = result_elasticity(res.info, x[2], mesh.tets, dm.Ctab, dm.mat_of, alpha)
            out[c] = estimate_cases(mesh.nodes, mesh.tets, mo, C, [x], al)[0]
        return mesh, out
    return mesh, dict(zip(chosen, estimate_cases(mesh.nodes, mesh.tets, dm.mat_of, dm.Ctab, cases, alpha)))


@command(readonly=True, results=STATIC_RESULTS)
def plasticity_assessment(self: Session, analysis: str, case: str = "", n: int = 5, radius: float = 0.0,
                          strain_limit: float = 0.0, plastic_zone_limit: float = 0.05) -> dict:
    """Local elastic-plastic stress and strain at the von Mises peaks of a linear static result above the yield: the
    Neuber and the Glinka (ESED) rule on the monotonic curve of the material of each part (Re and plastic_Et, or
    plastic_curve). `n` peaks at least `radius` mm apart (0 = 5 % of the model size) per case ('' = all cases);
    `strain_limit` > 0 = the allowed total strain (pass / fail with the Neuber strain, the larger one). A part whose share
    of nodes above the yield exceeds `plastic_zone_limit` is reported: the rules hold for a local plastic zone only."""
    from feab.app.results_api import PartNodes, node_temperatures
    from feab.kernel.recovery import von_mises
    from feab.post.convergence import pick_peaks
    from feab.post.plasticity import assess
    view, mesh, res = view_and_mesh(self, analysis)
    if view.kind != "static":
        raise CommandError(f"analysis {analysis!r}: the plasticity assessment needs a static result")
    k0 = _case_index(view, case)
    pn_ = PartNodes(res, mesh)                         # a node of an interface once per part, with the stresses of the part
    part = pn_.part
    mats = [self.project.material_of(pn) for pn in mesh.part_names]
    xyz = mesh.nodes[:mesh.n_nodes]
    r = float(radius) if radius > 0 else 0.05 * (float(np.linalg.norm(xyz.max(axis=0) - xyz.min(axis=0))) or 1.0)
    out, warn = {}, []
    Tn = node_temperatures(res)                        # temperature-dependent materials: Re(T), E(T) at the nodes
    for k in (range(len(view.cases)) if k0 is None else [k0]):
        vm = von_mises(pn_.stress(k))
        rows, zones = assess(vm, part, mats, lambda v: pick_peaks(v, xyz[pn_.node], max(int(n), 1), r), strain_limit,
                             plastic_zone_limit, None if Tn is None or k >= Tn.shape[1] else Tn[pn_.node, k])
        for row in rows:
            row["node"] = int(pn_.node[row["node"]])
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
            axis: str = "z", directions: int = 36, exclude: list[str] | None = None, exclude_radius: float = 0.0,
            parts: list[str] | None = None) -> dict:
    """Margins of safety in the form of ECSS-E-ST-32-10 for a solved static analysis: per part and limit load case
    MoS_yield = Re / (FOSY x KM x KP x KQ x sigma_vM) - 1 and MoS_ultimate = Rm / (FOSU x ...) - 1 at the largest von
    Mises stress of the part (Re, Rm of its material), the governing case of every part and the smallest margin.
    Limit load cases: `cases` (comma separated, '' = all cases and combinations), or quasi-static loads: `unit_cases` =
    {"x": case, "y": case, "z": case} of 1 g along +x, +y, +z, superposed for axial +-`axial_g` along `axis` with
    `lateral_g` in `directions` lateral directions. `exclude` = selections whose nodes (and the nodes within
    `exclude_radius` mm of them) do not count: stress singularities at supports and point loads. Temperature-dependent
    materials (a result with node temperatures): Re(T), Rm(T) of every node, the row at the node of the smallest margin."""
    from feab.discrete import resolve_selection
    from feab.kernel.recovery import von_mises
    from feab.post.margins import Factors, MarginError, governing, part_margins, qsl_vectors, superpose
    from scipy.spatial import cKDTree
    from feab.app.results_api import PartNodes, node_temperatures
    view, mesh, res = view_and_mesh(self, analysis)
    if view.kind != "static" or not all(nm in view.fields for nm in STRESS_3D):
        raise CommandError(f"analysis {analysis!r}: margins need a static result with stresses")
    f = Factors(FOSY, FOSU, KM, KP, KQ)
    pn_ = PartNodes(res, mesh)                         # a node of an interface once per part, with the stresses of the part
    n = mesh.n_nodes
    xyz = mesh.nodes[:n]
    keep = np.ones(n, bool)
    for s in exclude or []:
        try:
            nodes = np.unique(mesh.tris[resolve_selection(self.project.selection(s), mesh)])
        except Exception as e:
            raise CommandError(f"margins: exclude {s!r}: {e}") from None
        nodes = nodes[nodes < n]
        keep[nodes] = False
        if exclude_radius > 0:
            keep &= cKDTree(xyz[nodes]).query_ball_point(xyz, float(exclude_radius), return_length=True) == 0
    part, xyz, keep = pn_.part, xyz[pn_.node], keep[pn_.node]
    if parts:
        try:
            want = [mesh.part_index(p) for p in parts]
        except Exception as e:
            raise CommandError(f"margins: {e}") from None
        keep &= np.isin(part, want)
    mats = [self.project.material_of(pn) for pn in mesh.part_names]
    Re, Rm = [m.Re for m in mats], [m.Rm for m in mats]

    def stress(k):
        return pn_.stress(k)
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
    Tn = node_temperatures(res)                        # temperature-dependent materials: Re(T), Rm(T) at the nodes
    hot = Tn is not None and any(m.temperature_table for m in mats)
    if hot:
        from feab.kernel.temperature import property_at
        def node_T(names):                             # superposed cases / a combination: the hottest of a node over them
            ks = [k for k in (_case_index(view, nm) for nm in names) if k < Tn.shape[1]]
            return (Tn[:, ks] if ks else Tn)[pn_.node].max(axis=1)
        Rn = np.zeros((2, len(part)))
        for p, m in enumerate(mats):
            Rn[:, part == p] = [[m.Re], [m.Rm]]
    table = {}
    try:
        for name, S in loads:
            at = None
            if hot:
                T = node_T([unit_cases[c] for c in "xyz"] if unit_cases else [name])
                for p, m in enumerate(mats):
                    if m.temperature_table:
                        sel = part == p
                        Rn[0, sel], Rn[1, sel] = (property_at(m.temperature_table, x, c, T[sel]) for x, c in (("Re", m.Re), ("Rm", m.Rm)))
                at = (Rn[0], Rn[1], T)
            rows = part_margins(von_mises(S), part, Re, Rm, f, keep, at)
            for r in rows:
                r["xyz"] = [float(x) for x in xyz[r["node"]]]
                r["node"] = int(pn_.node[r["node"]])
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
            N, N_t = max(-float(np.min(d["N"])), 0.0), max(float(np.max(d["N"])), 0.0)
            ends = lambda q: (float(q[0]), float(q[-1]), float(q[int(np.argmax(np.abs(q)))]))   # noqa: E731
            V = float(np.max(np.abs(d["Vy"]))), float(np.max(np.abs(d["Vz"])))
            try:
                rows[cn] = check_member(sec, float(mat.Re), mat.E, mat.E / (2 * (1 + mat.nu)), L, N, ends(np.asarray(d["My"])),
                                        ends(np.asarray(d["Mz"])), V, N_t=N_t, ky=float(bk.get("ky", 1.0)), kz=float(bk.get("kz", 1.0)),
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


@command(readonly=True, results=STATIC_RESULTS, tet10=True)
def crack_assessment(self: Session, analysis: str, start: list[float], end: list[float], K_mat: float, a: float = 2.0,
                     c: float = 10.0, crack: str = "surface", width: float = 0.0, case: str = "", case_min: str = "",
                     range_factor: float = 1.0, Re: float = 0.0, Rm: float = 0.0, C: float = 1.65e-8, m: float = 3.0,
                     dK_th: float = 2.0, cycles_per_block: float = 1.0, design_blocks: float = 0.0,
                     normal: list[float] | None = None, points: int = 41, geometry: str = "plate",
                     location: str = "inside", orientation: str = "axial", Ri: float = 0.0, D: float = 0.0,
                     hole_radius: float = 0.0, cracks: int = 1, d: float = 0.0, bending_restrained: bool = False,
                     weld_toe: bool = False, weld_L: float = 0.0) -> dict:
    """Crack assessment (BS 7910 / API 579-1 Part 9 style) on the stress classification line from `start` (the surface
    where the crack starts) to `end` (the opposite surface): membrane and bending of the opening stress (normal to the
    crack plane: `normal`, default the largest principal direction across the path) from `path_results`. The cracked body
    `geometry` and the crack `crack` (feab.post.fracture_solutions, table in docs/methods/en/results.md):
    'plate': 'surface' (semi-elliptical, depth a, half length c, Newman-Raju), 'embedded' (half height a, centre at depth
    `d` below `start`, 0 = mid-wall), 'corner' (a deep, c along the surface), 'through' (length 2c) or 'edge' (depth a;
    reference stress free to bend unless `bending_restrained`), plate `width` (0 = wide); 'cylinder' of inner radius `Ri`:
    'surface' on the `location` 'inside' / 'outside' surface (= `start`) or 'through' (length 2c), `orientation` 'axial' /
    'circumferential' (the crack plane along / across the axis); 'bar' of diameter `D` (0 = the path length): 'surface'
    (semi-elliptical) or 'circumferential' (all round, depth a); 'hole' of radius `hole_radius` in a plate of `width`:
    'through' crack(s) of length c from the bore, `cracks` = 1 or 2. `weld_toe` multiplies a plate or cylinder surface
    crack by M_k of Bowness & Lee (attachment footprint `weld_L` mm). Option 1 FAD with the reference stress of the
    geometry (K_mat MPa sqrt(m); Re, Rm of the part material when 0): K_r, L_r, the load factor to the FAD line, the
    critical size; Paris growth da/dN = C dK^m (mm/cycle, MPa sqrt(m), threshold dK_th; a and c from the two crack-front
    points) under the range `case` - `case_min` (or `range_factor` x `case`) until the limit size of the geometry (a =
    0.8 t of a surface crack), its validity range or the FAD line: the life in cycles and blocks (`cycles_per_block`),
    the history {'x': N, 'a', 'c'}; `design_blocks` > 0 is checked against the life. All stresses primary."""
    from feab.analytic.checks import Row, governing
    from feab.post.fracture import GEOMETRIES, Flaw, FractureError, assess, critical_size, grow
    from feab.post.path import VOIGT
    if geometry not in GEOMETRIES:
        raise CommandError(f"crack_assessment: geometry must be one of {', '.join(GEOMETRIES)}")
    if crack not in GEOMETRIES[geometry]:
        raise CommandError(f"crack_assessment: crack of a {geometry} must be one of {', '.join(GEOMETRIES[geometry])}")
    if location not in ("inside", "outside") or orientation not in ("axial", "circumferential") or cracks not in (1, 2):
        raise CommandError("crack_assessment: location is 'inside' / 'outside', orientation 'axial' / 'circumferential', "
                           "cracks 1 / 2")
    if not (K_mat > 0 and a > 0 and c > 0 and C > 0 and m > 0):
        raise CommandError("crack_assessment: K_mat, a, c, C and m must be > 0")
    if geometry == "cylinder" and not Ri > 0:
        raise CommandError("crack_assessment: a cylinder needs its inner radius Ri > 0")
    if geometry == "hole" and not hole_radius > 0:
        raise CommandError("crack_assessment: a hole needs hole_radius > 0")
    if weld_toe and not (weld_L > 0 and geometry in ("plate", "cylinder") and crack == "surface"):
        raise CommandError("crack_assessment: weld_toe applies to a surface crack in a plate or cylinder and needs weld_L > 0")

    def tensors(cs):
        lin = path_results(self, analysis, start, end, points, cs, ["von Mises"]).get("linearization")
        if lin is None:
            raise CommandError(f"crack_assessment: analysis {analysis!r} has no stress tensor to linearize")
        T = np.zeros((2, 3, 3))
        for q, part in enumerate(("membrane", "bending")):
            v = [lin[part][k] for k in VOIGT]
            T[q] = [[v[0], v[3], v[4]], [v[3], v[1], v[5]], [v[4], v[5], v[2]]]
        return T, lin["thickness_mm"]
    T, t = tensors(case)
    e = np.subtract(end, start, dtype=float)
    e /= np.linalg.norm(e)
    if normal is None:
        P = np.eye(3) - np.outer(e, e)
        n = np.linalg.eigh(P @ (T[0] + T[1]) @ P)[1][:, -1]
    else:
        n = np.asarray(normal, float) - np.dot(normal, e) * e
        if not np.linalg.norm(n) > 1e-9:
            raise CommandError("crack_assessment: the normal must not be along the path")
        n /= np.linalg.norm(n)
    sm, sb = (float(n @ X @ n) for X in T)
    dT = T - tensors(case_min)[0] if case_min else range_factor * T
    dsm, dsb = (float(n @ X @ n) for X in dT)
    _v, mesh, _ = view_and_mesh(self, analysis)
    pname = mesh.part_names[int(mesh.tet_part[mesh.locator().locate(np.array([start], float), far=None).elem[0]])]
    mat = self.project.material_of(pname)
    Re, Rm = float(Re or mat.Re), float(Rm or mat.Rm)
    if not (Re > 0 and Rm >= Re):
        raise CommandError(f"crack_assessment: give Re and Rm >= Re (material {mat.name!r} of part {pname!r})")
    W = float(width)
    t = float(D) if geometry == "bar" and D > 0 else t
    flaw = Flaw(crack, t, W, geometry, float(Ri), location, orientation, float(hole_radius), int(cracks), float(d),
                bool(bending_restrained), float(weld_L) if weld_toe else 0.0)
    E = float(mat.E) if mat.E > 0 else None                  # the FAD line (mu, N) of the part material, not steel's E
    kw = {"E": E} if E else {}
    try:
        r = assess(flaw, a, c, sm=sm, sb=sb, K_mat=K_mat, Re=Re, Rm=Rm, **kw)
        s_crit = critical_size(flaw, a, c, sm=sm, sb=sb, K_mat=K_mat, Re=Re, Rm=Rm, **kw)
        g = grow(flaw, a, c, dsm=dsm, dsb=dsb, C=C, m=m, dK_th=dK_th, sm=sm, sb=sb, K_mat=K_mat, Re=Re, Rm=Rm, **kw)
    except FractureError as ex:
        raise CommandError(f"crack_assessment: {ex}") from None
    blocks = g["life"] / cycles_per_block if cycles_per_block > 0 else g["life"]
    rows = [Row("fad", "K_r <= f(L_r) (BS 7910 Option 1 FAD)", r["K_r"], r["f_L_r"]),
            Row("collapse", "L_r <= L_r,max", r["L_r"], r["L_r_max"]),
            Row("load_factor", "1 <= load factor to the FAD line", 1.0, r["load_factor"], counts=False)]
    if design_blocks > 0:
        rows.append(Row("life", "design blocks <= life in blocks (Paris)", design_blocks, blocks, "blocks"))
    gr = governing(rows)
    sol = flaw.solution
    return {"analysis": analysis, "case": case, "case_min": case_min, "part": pname, "geometry": geometry, "crack": crack,
            "a_mm": a, "c_mm": c, "thickness_mm": t, "width_mm": W, "source": sol.source, "points": list(sol.points),
            "flaw": {k: v for k, v in vars(flaw).items() if k not in ("crack", "t", "W")},
            "notes": ["edge crack: reference stress with the section free to bend (the default; it was restrained before), "
                      "bending_restrained=true gives the BS 7910 Annex P value"] if crack == "edge" and not bending_restrained else [], "normal": n.tolist(), "sigma_m": sm, "sigma_b": sb,
            "delta_sigma_m": dsm, "delta_sigma_b": dsb, "K_mat": K_mat, "Re": Re, "Rm": Rm, **r,
            "critical": None if s_crit is None else {"a_mm": s_crit * a, "c_mm": s_crit * c},
            "life_cycles": g["life"], "life_blocks": blocks, "end": g["end"],
            "growth": {"x": g["N"], "a": g["a"], "c": g["c"]},
            "checks": [x.to_dict() for x in rows], "utilization": gr.utilization if gr else 0.0,
            "pass": all(x.utilization <= 1.0 for x in rows if x.counts)}
