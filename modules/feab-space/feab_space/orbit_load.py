"""Heat from the surroundings of a spacecraft on an orbit: sunlight with the eclipse, albedo and infrared radiation of the
planet (the feature `orbit_load`; FEAB registers it through the entry point group `feab.features` when the package
feab-space is installed). The orbit is a table in the axes of the model; where it comes from (`import_gmat`, another
program, a hand calculation) is not a matter of this feature. A project with an orbit load needs this module."""
from __future__ import annotations

import dataclasses as dc

import numpy as np

from feab.discrete import W, W_M2, Context
from feab.model.schema import Feature, SchemaError, Vec3, feature, field
from feab_plugins.common import Curve, curve_json
from feab_plugins.thermal import SIDES_HELP, absorbing_faces, check_sides


@dc.dataclass
class OrbitPoint:
    """One time of the orbit, in the axes of the model."""

    time: float = field(0.0, unit="s", min=0.0, help="Time from the start of the analysis")
    to_sun: Vec3 = field((1.0, 0.0, 0.0), help="Direction from the model to the Sun")
    to_planet: Vec3 = field((0.0, 0.0, -1.0), help="Direction from the model to the centre of the planet")
    distance: float = field(6878.0, unit="km", min=0.0, help="Distance from the centre of the planet")
    sunlit: float = field(1.0, unit="-", min=0.0, max=1.0, help="Visible part of the Sun (0 = eclipse)")


@feature("orbit_load", "load", "Orbital heating (Sun, albedo, planet)", physics="thermal")
class OrbitLoad(Feature):
    """Heat absorbed on an orbit: sunlight (0 in the eclipse), sunlight reflected by the planet (albedo) and the infrared
    radiation of the planet, with the shadows of the model. transient_heat follows the table (linear between its times); the
    steady heat analysis takes the mean over the table. The emission of the faces is a boundary condition of its own
    (radiation or cavity_radiation to space)."""

    selections: list[str] = field(help="Selections of the outer faces")
    absorptivity: list[float] = field(unit="-", help="Solar absorptivity alpha per selection (one value = all)")
    emissivity: list[float] = field(unit="-", help="Infrared emissivity (= absorptivity of the planet infrared) per selection (one value = all)")
    points: list[OrbitPoint] = field(help="The orbit: time, directions to the Sun and the planet, distance, sunlit part")
    period: float = field(0.0, unit="s", min=0.0, help="Repeat the table with this period (0 = no repetition; the last point holds)")
    flux: float = field(1361.0, unit="W/m^2", min=0.0, help="Solar flux at the distance from the Sun (1361 = mean at the Earth)")
    planet_radius: float = field(6378.137, unit="km", min=0.0, help="Radius of the planet (6378.137 = Earth)")
    albedo: float = field(0.3, unit="-", min=0.0, max=1.0, help="Albedo of the planet (0.3 = mean of the Earth)")
    planet_infrared: float = field(237.0, unit="W/m^2", min=0.0, help="Uniform infrared emission of the surface (237 = mean of the Earth)")
    planet_infrared_day: float = field(0.0, unit="W/m^2", min=0.0,
                                       help="Additional emission under the Sun, times the cosine of the zenith angle (a body without heat storage: the Moon)")
    sides: list[str] = field(default_factory=list, help=SIDES_HELP)
    shadows: bool = field(True, help="True: the outer faces of the model shade each other")
    divisions: int = field(2, min=1, max=16, help="Shadow test points: 6 n^2 per face")
    rings: int = field(3, min=1, max=16, help="Rays over the disc of the planet: rings, each of 12 rays")

    def validate(self) -> None:
        check_sides("orbit_load", self.sides, self.selections)
        if not self.selections or len(set(self.selections)) != len(self.selections):
            raise SchemaError("orbit_load: give at least one selection, each one once")
        for name in ("absorptivity", "emissivity"):
            v = getattr(self, name)
            if len(v) not in (1, len(self.selections)):
                raise SchemaError(f"orbit_load: give one {name} or one per selection")
            if any(not 0.0 <= x <= 1.0 for x in v):
                raise SchemaError(f"orbit_load: the {name} must be between 0 and 1")
        if not self.points:
            raise SchemaError("orbit_load: the orbit needs at least one point")
        t = [p.time for p in self.points]
        if any(b <= a for a, b in zip(t, t[1:])):
            raise SchemaError("orbit_load: the times of the points must increase")
        if self.period and (len(t) < 2 or t[0] != 0.0 or abs(t[-1] - self.period) > 1e-6 * self.period):
            raise SchemaError("orbit_load: a repeated table goes from time 0 to the period")
        if not self.planet_radius > 0:
            raise SchemaError("orbit_load: the radius of the planet must be positive")
        for p in self.points:
            if not any(p.to_sun) or not any(p.to_planet):
                raise SchemaError(f"orbit_load: a direction at t = {p.time:g} s is zero")
            if p.distance <= self.planet_radius:
                raise SchemaError(f"orbit_load: the distance at t = {p.time:g} s is inside the planet (it is from the centre, in km)")

    def discretize(self, ctx: Context) -> None:
        from feab.kernel import solar
        from feab_space import orbit_heat as orbit
        nodes, mesh = ctx.mesh.nodes, ctx.mesh
        tris, _, alpha, eps = absorbing_faces(ctx, "orbit_load", self.selections, self.sides, self.absorptivity, self.emissivity)
        beams = solar.Beams(nodes, tris, mesh.tris[mesh.tri_parts[:, 1] < 0] if self.shadows else None, self.divisions)
        view = orbit.PlanetView(beams, self.rings)
        S = self.flux * W_M2
        weights, tables = orbit.hat_tables(np.array([p.time for p in self.points]))
        power = np.zeros((len(self.points), 3))
        for j, p in enumerate(self.points):
            sun, planet = (np.asarray(v, float) / np.linalg.norm(v) for v in (p.to_sun, p.to_planet))
            direct = beams.direct(sun)[0] if p.sunlit > 0 else np.zeros(tris.shape)
            reflected, infrared = view.irradiation(planet, self.planet_radius / p.distance, sun, self.albedo * S,
                                                   self.planet_infrared * W_M2, self.planet_infrared_day * W_M2)
            parts = [(alpha * S * p.sunlit)[:, None] * direct, alpha[:, None] * reflected, eps[:, None] * infrared]
            power[j] = [q.sum() / W for q in parts]
            f = np.bincount(tris.ravel(), sum(parts).ravel(), minlength=len(nodes))
            ctx.add_load(weights[j] * f, "orbit " + ", ".join(self.selections),
                         curve=curve_json(Curve(points=tables[j], period=self.period)) if tables else None)
        ctx.reports.setdefault("orbit", []).append(
            {"case": ctx.case + 1, "time_s": [p.time for p in self.points],
             **{f"{k}_W": power[:, i].tolist() for i, k in enumerate(("sun", "albedo", "planet_infrared"))},
             "mean_W": dict(zip(("sun", "albedo", "planet_infrared"), (weights @ power).tolist()))})
