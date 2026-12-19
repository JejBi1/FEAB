"""Session command of the meshed crack: `stress_intensity`. FEAB loads this module through the entry point group `feab.modules`
when the package feab-fracture is installed; the numerics are imported inside the command, so the start of FEAB stays light."""
from __future__ import annotations

import math

import numpy as np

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
    _, mesh, dm, _ = self._static_assessment(analysis, "stress_intensity", "")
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
