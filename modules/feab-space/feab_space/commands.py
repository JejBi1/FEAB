"""Session commands of the space module: `gmat_orbit` (what a report of GMAT holds), `import_gmat` (the report -> an
`orbit_load`), `margins` (ECSS-E-ST-32-10 margins of safety) and `bolt_margins` (ECSS-E-HB-32-23 margins of the FE bolts).
FEAB loads this module through the entry point group `feab.modules` when the package feab-space is installed; the numerics
are imported inside the commands, so the start of FEAB stays light."""
from __future__ import annotations

import dataclasses as dc
import math
from pathlib import Path

import numpy as np

from feab.app.session import STATIC_RESULTS, CommandError, Session, command, on_snapshot

THERMAL = ("heat", "transient_heat")


def _orbit(self: Session, cmd: str, path: str, spacecraft: str, planet: str, frame: str, start: float, duration: float):
    """(orbit, length [s], whole revolution)."""
    from feab_space.gmat_orbit import Orbit
    from feab_space.gmat_reader import GmatError, read_report
    if not (math.isfinite(start) and math.isfinite(duration) and start >= 0 and duration >= 0):
        raise CommandError(f"{cmd}: start and duration must be >= 0 s")
    p = Path(path)
    try:
        orbit = Orbit(read_report(p if p.is_absolute() else self.base / p, spacecraft), planet, frame)
        if start + duration > orbit.end + 1e-6 or start >= orbit.end:
            raise GmatError(f"the report ends at {orbit.end:g} s")
        length = duration or orbit.revolution(start)
        if length is None:
            raise GmatError("the report holds less than one revolution from the start: propagate longer, or give the duration")
    except GmatError as e:
        raise CommandError(f"{cmd}: {e}") from None
    return orbit, length, not duration


@command(readonly=True)
def gmat_orbit(self: Session, path: str, spacecraft: str = "", planet: str = "Earth", frame: str = "", start: float = 0.0,
               duration: float = 0.0) -> dict:
    """What a report file of GMAT holds for a thermal analysis: spacecraft, coordinate systems, whether it has an attitude,
    and for the window from `start` [s] (duration 0 = one revolution) the period, the altitudes, the angle beta between the
    Sun and the orbit plane, the part of the time in the eclipse and the solar flux. Use it to choose the hot and the cold
    case before `import_gmat`."""
    orbit, length, whole = _orbit(self, "gmat_orbit", path, spacecraft, planet, frame, start, duration)
    r = orbit.report
    return {"spacecraft": r.spacecraft, "rows": len(r.time), "end_s": orbit.end, "frames": list(r.states), "frame": orbit.frame,
            "planet": planet, "attitude": r.quaternion is not None, "sun": "report" if r.sun_frame else "formula",
            ("period_s" if whole else "duration_s"): length, **orbit.summary(start, length)}


@command
def import_gmat(self: Session, analysis: str, case: str, path: str, selections: list[str], absorptivity: list[float],
                emissivity: list[float], attitude: str = "file", pointing_axis: list[float] | None = None,
                velocity_axis: list[float] | None = None, spacecraft: str = "", planet: str = "Earth", frame: str = "",
                start: float = 0.0, duration: float = 0.0, samples: int = 36, albedo: float | None = None,
                planet_infrared: float | None = None, planet_infrared_day: float | None = None, flux: float = 0.0,
                sides: list[str] | None = None, shadows: bool = True, replace: bool = False) -> dict:
    """Read a report file of GMAT (ReportFile with headers: time and date, position in EarthMJ2000Eq, optionally the attitude
    Q1 ... Q4) and add the heat of the orbit as an `orbit_load` to a case of a heat or transient_heat analysis: sunlight with
    the eclipse, albedo and infrared of the planet on `selections` (the outer faces; absorptivity = solar, emissivity =
    infrared; one value or one per selection). attitude: file (the model axes are the body axes of GMAT) | nadir | sun
    (`pointing_axis` of the model, default -z, looks at the planet or the Sun, `velocity_axis`, default +x, near the
    velocity). duration 0 = one revolution from `start` [s], repeated; otherwise that time once. samples = equal steps of the
    table; the edges of the eclipse are added. planet Earth | Moon with their usual albedo and infrared unless given; flux 0 =
    from the distance to the Sun. replace = remove the orbit loads that the case has. transient_heat follows the orbit, heat
    takes its mean. The emission of the faces is a separate support (radiation to about -270 degC). The numbers are copied
    into the project; the file is not needed later."""
    from feab_space.gmat_orbit import BODIES
    from feab_space.gmat_reader import GmatError
    a = self.project.analysis(analysis)
    if a.type not in THERMAL:
        raise CommandError(f"import_gmat: {analysis!r} is a {a.type} analysis ({' or '.join(THERMAL)} is required)")
    if not 4 <= int(samples) <= 360:
        raise CommandError("import_gmat: samples must be 4 to 360")
    lc = next((c for c in a.cases if c.name == case), None)
    old = [x for x in (lc.loads if lc else []) if x.KIND == "orbit_load"]
    if old and not replace:
        raise CommandError(f"import_gmat: the case {case!r} has an orbit load already; replace = true takes the new one")
    orbit, length, whole = _orbit(self, "import_gmat", path, spacecraft, planet, frame, start, duration)
    try:
        points = orbit.points(start, length, int(samples), attitude, pointing_axis or [0.0, 0.0, -1.0], velocity_axis or [1.0, 0.0, 0.0])
        summary = orbit.summary(start, length)
    except GmatError as e:
        raise CommandError(f"import_gmat: {e}") from None
    radius, *usual = BODIES[planet]
    env = [u if v is None else v for v, u in zip((albedo, planet_infrared, planet_infrared_day), usual)]
    turn = math.degrees(max(math.acos(max(-1.0, min(1.0, sum(p * q for p, q in zip(points[0][k], points[-1][k])))))
                            for k in ("to_sun", "to_planet")))
    self.add_load(analysis, case, "orbit_load", selections=selections, absorptivity=absorptivity, emissivity=emissivity,
                  points=points, period=points[-1]["time"] if whole else 0.0, flux=flux or orbit.flux(start), planet_radius=radius,
                  albedo=env[0], planet_infrared=env[1], planet_infrared_day=env[2], sides=sides or [], shadows=shadows)
    if old:
        lc.loads[:] = [x for x in lc.loads if not any(x is o for o in old)]
    warnings = []
    if whole and turn > 5.0:
        warnings.append(f"the attitude after one revolution differs by {turn:.0f} deg from the start, but the table repeats: "
                        "give the duration of the whole run instead")
    return {"analysis": analysis, "case": case, "points": len(points), ("period_s" if whole else "duration_s"): length, **summary,
            "attitude": attitude, "replaced": len(old), "warnings": warnings}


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
    from scipy.spatial import cKDTree

    from feab.app.results_api import STRESS_3D, PartNodes, case_index, node_temperatures, view_and_mesh
    from feab.discrete import resolve_selection
    from feab.kernel.recovery import von_mises
    from feab_space.margins import Factors, MarginError, governing, part_margins, qsl_vectors, superpose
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
        S1 = np.stack([stress(case_index(view, unit_cases[c])) for c in "xyz"], axis=2)
        try:
            loads = [(name, superpose(S1, g)) for name, g in qsl_vectors(axial_g, lateral_g, axis, directions)]
        except MarginError as e:
            raise CommandError(f"margins: {e}") from None
        if not loads:
            raise CommandError("margins: give axial_g and / or lateral_g with unit_cases")
    else:
        names = [c.strip() for c in cases.split(",") if c.strip()] or list(view.cases)
        loads = [(nm, stress(case_index(view, nm))) for nm in names]
    Tn = node_temperatures(res)                        # temperature-dependent materials: Re(T), Rm(T) at the nodes
    hot = Tn is not None and any(m.temperature_table for m in mats)
    if hot:
        from feab.kernel.temperature import property_at
        def node_T(names):                             # superposed cases / a combination: the hottest of a node over them
            ks = [k for k in (case_index(view, nm) for nm in names) if k < Tn.shape[1]]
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


@command(results=STATIC_RESULTS, tet10=True)
@on_snapshot
def bolt_margins(self: Session, analysis: str, cases: str = "", scatter: float = 0.25, F_Z: float | None = None,
                 dF_th: float = 0.0, FOSY: float = 1.1, FOSU: float = 1.25, FOS_sep: float = 1.2, FOS_slip: float = 1.1,
                 KM: float = 1.0, KP: float = 1.0, KQ: float = 1.0, mu: float = 0.0, q_F: float = 1.0,
                 preload_meaning: str = "after_settlement") -> dict:
    """Margins of safety of every FE bolt of a static analysis in the form of ECSS-E-HB-32-23 (feab_space/bolt_margins.py):
    separation (gapping), bolt yield and ultimate, slip (with `mu` > 0), per case from the FE force split of
    assess_bolts (F_SA, F_PA, F_Q through the joint plane, bending M_b). Without `mu`, or when the joint slips, the bolt
    carries F_Q in shear (yield and ultimate of tension with bending and shear). The FE preload is the nominal one: F_V,min = (1 - scatter)
    F_V - F_Z - dF_th, F_V,max = (1 + scatter) F_V (F_Z: the VDI 2230 embedding loss unless given). Returns per bolt
    and case the margins and the governing one, the smallest margin of every bolt and pass / fail."""
    from feab.analytic import fasteners as fs
    from feab.post.bolt_assessment import BoltAssessmentError, assess
    from feab_space.bolt_margins import BoltFactors, BoltMarginError, case_margins
    a, mesh, dm, names = self.static_assessment(analysis, "bolt_margins", cases)
    f = BoltFactors(scatter, FOSY, FOSU, FOS_sep, FOS_slip, KM, KP, KQ)
    try:
        from feab.mesh.split import model_mesh
        ar = assess(self.project, model_mesh(mesh, dm), a, dm, self.results(analysis), names, {}, None, preload_meaning)
    except BoltAssessmentError as e:
        raise CommandError(f"bolt_margins: {e}") from None
    meta = {(m.get("name") or f"Bolt {i + 1}"): m for i, m in enumerate(dm.info.get("constraints", {}).get("beams", []))}
    out, worst = {}, None
    try:
        for name, b in ar["bolts"].items():
            m = meta[name]
            mat = fs.strength_class(m["bolt_class"], m["d"])
            F_V = float(m.get("preload_N") or 0.0)
            if not F_V > 0:
                raise BoltMarginError(f"bolt {name!r} has no preload")
            rows = {}
            for cn, c in b["cases"].items():
                fe = c.get("fe") or {}
                fz = float(F_Z) if F_Z is not None else float(c.get("result", {}).get("results", {}).get("F_Z", 0.0) or 0.0)
                rows[cn] = case_margins(F_V, float(fe.get("F_SA", 0.0) or 0.0), float(fe.get("F_PA", 0.0) or 0.0),
                                        float(fe.get("F_Q", 0.0) or 0.0), float(m["A_s_mm2"]), mat.Rp02, mat.Rm, f, fz,
                                        dF_th, mu, q_F, float(fe.get("M_b", 0.0) or 0.0))
            gc = min(rows, key=lambda k: rows[k]["MoS_min"])
            out[name] = {"F_V_N": F_V, "class": m["bolt_class"], "d_mm": m["d"], "A_s_mm2": m["A_s_mm2"], "cases": rows,
                         "governing_case": gc, "MoS_min": rows[gc]["MoS_min"], "governing": rows[gc]["governing"]}
            if worst is None or rows[gc]["MoS_min"] < worst[1]:
                worst = (name, rows[gc]["MoS_min"])
    except BoltMarginError as e:
        raise CommandError(f"bolt_margins: {e}") from None
    return {"analysis": analysis, "factors": dc.asdict(f), "design_load_factor": f.load, "bolts": out,
            "minimum": {"bolt": worst[0], "MoS_min": worst[1]} if worst else None,
            "pass": worst is None or worst[1] >= 0.0}
