"""Session commands of the fracture module: `stress_intensity` (J and K of a meshed crack) and `crack_assessment` (BS 7910 FAD
and Paris growth of a crack that is not meshed, on a stress classification line). FEAB loads this module through `MODULE` of the
package; the numerics are imported inside the commands, so the start of FEAB stays light."""
from __future__ import annotations

import math

import numpy as np

from feab.app.evaluate import path_results
from feab.app.results_api import view_and_mesh
from feab.app.session import STATIC_RESULTS, CommandError, Session, command

SQRT_M = 1.0 / math.sqrt(1000.0)              # MPa sqrt(mm) -> MPa sqrt(m)
SPREAD = 0.05                                 # a larger difference of J between the contours is reported


@command(readonly=True, results=STATIC_RESULTS, tet10=True)
def stress_intensity(self: Session, analysis: str, start: list[float], end: list[float], direction: list[float],
                     case: str = "", points: int = 11, radius: float = 0.0, contours: int = 5) -> dict:
    """J-integral and stress intensity factors K_I, K_II, K_III along a straight crack front that is part of the mesh of a
    solved static analysis (domain integral and interaction integral, linear elastic, plane strain at the front). `start`,
    `end` = the two ends of the front (an edge of the geometry: the tip of a seam or of a thin slit, or the border of the ligament in a
    half model cut at the symmetry plane, which is recognized), `direction` = the direction of crack growth. `points` =
    positions along the front, `radius` = the outermost contour in mm (0 = 5 element lengths at the front), `contours` =
    contours between half the radius and the radius. Returns per position J [N/mm], K_I, K_II, K_III and K_J = sqrt(E' J)
    [MPa sqrt(m)] as means of the contours and the spread of J between them, the largest values, and warnings. A crack that
    is not meshed: `crack_assessment`."""
    from feab_fracture.domain import DomainError, find_front, integrate
    if not 2 <= int(points) <= 201 or not 1 <= int(contours) <= 20:
        raise CommandError("stress_intensity: points must be 2 to 201 and contours 1 to 20")
    if not (math.isfinite(radius) and radius >= 0):
        raise CommandError("stress_intensity: the radius must be >= 0 mm")
    _, mesh, dm, _ = self.static_assessment(analysis, "stress_intensity", "")
    res = self.results(analysis)
    try:
        k = res.case(case)
    except ValueError as e:
        raise CommandError(f"stress_intensity: {e.args[0]}") from None
    if res.dT is not None and np.any(res.dT[:, k]):
        raise CommandError("stress_intensity: the case has thermal strains, which the domain integral does not contain yet")
    try:
        front = find_front(mesh, start, end, direction)
        R = float(radius) or 5.0 * front.size
        front.check_surfaces(mesh, R)
        s = np.linspace(0.0, front.length, int(points))
        v = integrate(front, mesh, res.U[:, :, k], dm.mat_of, dm.Ctab, R, s, int(contours))
    except DomainError as e:
        raise CommandError(f"stress_intensity: {e}") from None
    J, K = v["J"].mean(axis=0), v["K"].mean(axis=0) * SQRT_M
    spread = np.ptp(v["J"], axis=0) / np.maximum(np.abs(J), 1e-300)
    KJ = np.sqrt(np.maximum(J, 0.0) * v["E"] / (1 - v["nu"] ** 2)) * SQRT_M
    warnings = []
    F = np.abs(dm.F[:, k]).reshape(-1, 3).max(axis=1) if k < dm.F.shape[1] else np.zeros(len(mesh.nodes))
    if F[v["inside"]].max(initial=0.0) > 1e-9 * F.max(initial=0.0):
        warnings.append("a load acts inside the domain (pressure on the crack faces, body force); its work is not in the integral")
    if spread.max() > SPREAD:
        warnings.append(f"J differs by up to {100 * spread.max():.1f} % between the contours: refine the mesh at the front or change the radius")
    if K[:, 0].min() < 0:
        warnings.append("K_I < 0: the crack faces close; the model has no contact between them")
    rows = [{"s_mm": float(s[i]), "xyz": [float(q) for q in front.origin + s[i] * front.axes[2]], "J_N_mm": float(J[i]),
             "K_I": float(K[i, 0]), "K_II": float(K[i, 1]), "K_III": float(K[i, 2]), "K_J": float(KJ[i]),
             "J_spread": float(spread[i])} for i in range(len(s))]
    top = int(np.argmax(K[:, 0]))
    return {"analysis": analysis, "case": res.case_names[k], "K_unit": "MPa sqrt(m)", "front": rows,
            "K_I_max": rows[top]["K_I"], "K_I_max_at_s_mm": rows[top]["s_mm"],
            "K_II_max_abs": float(np.abs(K[:, 1]).max()), "K_III_max_abs": float(np.abs(K[:, 2]).max()),
            "J_max_N_mm": float(J.max()), "half_model": v["half_model"], "growth": [float(q) for q in front.axes[0]],
            "normal": [float(q) for q in front.axes[1]], "radius_mm": R, "contours": int(contours),
            "front_element_mm": front.size, "elements": v["elements"], "E": v["E"], "nu": v["nu"], "warnings": warnings}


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
    `geometry` and the crack `crack` (feab_fracture.solutions, table in docs/assessment_en.md):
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
    from feab_fracture.assessment import GEOMETRIES, Flaw, FractureError, assess, critical_size, grow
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
