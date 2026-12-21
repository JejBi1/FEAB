"""Session commands of the GMAT data: `gmat_orbit` (what a report holds) and `import_gmat` (the report -> an `orbit_load`).
FEAB loads this module through the entry point group `feab.modules` when the package feab-gmat is installed; the numerics
are imported inside the commands, so the start of FEAB stays light."""
from __future__ import annotations

import math
from pathlib import Path

from feab.app.session import CommandError, Session, command

THERMAL = ("heat", "transient_heat")


def _orbit(self: Session, cmd: str, path: str, spacecraft: str, planet: str, frame: str, start: float, duration: float):
    """(orbit, length [s], whole revolution)."""
    from feab_gmat.orbit import Orbit
    from feab_gmat.reader import GmatError, read_report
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
    from feab_gmat.orbit import BODIES
    from feab_gmat.reader import GmatError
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
