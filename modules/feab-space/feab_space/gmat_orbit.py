"""From the states of a report to the orbit in the axes of the model: Sun, eclipse, period, attitude, choice of the times.

All vectors in the inertial axes MJ2000Eq. Sun: the columns of the report, or the low-precision formula of the Astronomical
Almanac (0.01 deg between 1950 and 2050; mean equinox of date, turned back to J2000 by the precession in longitude), as
seen from the Earth (also used at the Moon: 0.15 deg). Eclipse: the overlap of the discs of the Sun and of the planet
(umbra, penumbra, annular), a spherical planet without atmosphere.
Attitude of the report: C(q) = (q4^2 - q.q) 1 + 2 q q^T - 2 q4 [q x] turns inertial components into body components
(`Attitude::ToCosineMatrix` and `CSFixed::ComputeCosineMatrixAndAngularVelocity` in the source code of GMAT)."""
from __future__ import annotations

import dataclasses as dc
import re

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.spatial.transform import Rotation, Slerp

from feab_space.gmat_reader import DEFAULT_FRAME, GmatError, Report

AU = 149597870.7                              # km
SUN_RADIUS = 695700.0                         # km
SOLAR_CONSTANT = 1361.0                       # W/m^2 at 1 AU
# radius [km], albedo, uniform infrared [W/m^2], additional infrared under the Sun [W/m^2]
BODIES = {"Earth": (6378.137, 0.30, 237.0, 0.0), "Moon": (1737.4, 0.12, 5.0, 1190.0)}
ATTITUDES = ("file", "nadir", "sun")
SUN_TOL = 1.0                                 # deg between the Sun of the report and the Sun of its date
MAX_STEP = 30.0                               # deg between two rows: more is too coarse for the interpolation


def sun_vector(jd) -> np.ndarray:
    """(n, 3) Earth -> Sun [km], axes MJ2000Eq."""
    n = np.atleast_1d(np.asarray(jd, float)) - 2451545.0
    g = np.radians(357.528 + 0.9856003 * n)
    lam = np.radians(280.460 + 0.9856474 * n + 1.915 * np.sin(g) + 0.020 * np.sin(2 * g) - 1.396971 * n / 36525.0)
    eps = np.radians(23.439291)
    r = AU * (1.00014 - 0.01671 * np.cos(g) - 0.00014 * np.cos(2 * g))
    return r[:, None] * np.column_stack([np.cos(lam), np.cos(eps) * np.sin(lam), np.sin(eps) * np.sin(lam)])


def sunlit(to_sun: np.ndarray, to_planet: np.ndarray, radius: float) -> np.ndarray:
    """(n,) visible part of the disc of the Sun from the vectors [km] of the spacecraft to the Sun and to the planet."""
    ds, dp = np.linalg.norm(to_sun, axis=1), np.linalg.norm(to_planet, axis=1)
    a, b = np.arcsin(np.minimum(SUN_RADIUS / ds, 1.0)), np.arcsin(np.minimum(radius / dp, 1.0))
    c = np.arctan2(np.linalg.norm(np.cross(to_sun, to_planet), axis=1), np.einsum("ij,ij->i", to_sun, to_planet))
    out = np.ones(len(a))
    out[c <= b - a] = 0.0
    ring = c <= a - b
    out[ring] = 1.0 - (b[ring] / a[ring]) ** 2
    part = (c < a + b) & (c > np.abs(a - b))
    a, b, c = a[part], b[part], c[part]
    x = (c ** 2 + a ** 2 - b ** 2) / (2 * c)
    y = np.sqrt(np.maximum(a ** 2 - x ** 2, 0.0))
    area = a ** 2 * np.arccos(np.clip(x / a, -1, 1)) + b ** 2 * np.arccos(np.clip((c - x) / b, -1, 1)) - c * y
    out[part] = np.clip(1.0 - area / (np.pi * a ** 2), 0.0, 1.0)
    return out


def inertial_to_body(q: np.ndarray) -> np.ndarray:
    """(n, 3, 3) the matrices of GMAT quaternions (n, 4), v_body = C v_inertial."""
    q = q / np.linalg.norm(q, axis=1, keepdims=True)
    v, s = q[:, :3], q[:, 3]
    x, y, z = v.T
    o = np.zeros(len(q))
    cross = np.stack([o, -z, y, z, o, -x, -y, x, o], axis=1).reshape(-1, 3, 3)
    return ((s ** 2 - (v ** 2).sum(axis=1))[:, None, None] * np.eye(3) + 2 * v[:, :, None] * v[:, None, :]
            - 2 * s[:, None, None] * cross)


def _triad(first: np.ndarray, second: np.ndarray, what: str) -> np.ndarray:
    """(n, 3, 3) right-handed axes in columns: along `first`, then the part of `second` normal to it."""
    a = first / np.linalg.norm(first, axis=1, keepdims=True)
    b = second - np.einsum("ij,ij->i", second, a)[:, None] * a
    size = np.linalg.norm(b, axis=1)
    if (size < 1e-3 * np.linalg.norm(second, axis=1)).any():
        raise GmatError(f"{what} are parallel: they do not give an orientation")
    b = b / size[:, None]
    return np.stack([a, b, np.cross(a, b)], axis=2)


@dc.dataclass
class Orbit:
    """The states of a report as functions of time [s]."""

    report: Report
    planet: str = "Earth"
    frame: str = ""

    def __post_init__(self):
        r = self.report
        if self.planet not in BODIES:
            raise GmatError(f"unknown planet {self.planet!r} (known: {', '.join(BODIES)})")
        if not self.frame:
            wanted = {"Earth": (DEFAULT_FRAME,), "Moon": ("LunaMJ2000Eq", "MoonMJ2000Eq")}[self.planet]
            self.frame = next((f for f in wanted if f in r.states), "")
        if self.frame not in r.states:
            raise GmatError(f"the report has no position X, Y, Z relative to the {self.planet} in MJ2000Eq axes; it has the "
                            f"frames {', '.join(r.states) or '(none)'}: give the frame, or add the columns in GMAT")
        if re.search(r"fixed|ec$|ecliptic", self.frame, re.I):
            raise GmatError(f"the frame {self.frame} does not have the axes MJ2000Eq: report the position in {DEFAULT_FRAME}")
        x = r.states[self.frame]
        self.radius = BODIES[self.planet][0]
        if (np.linalg.norm(x[:, :3], axis=1) <= self.radius).any():
            raise GmatError(f"a position of the frame {self.frame} is inside the {self.planet}: another central body?")
        u = x[:, :3] / np.linalg.norm(x[:, :3], axis=1, keepdims=True)
        self.angle = np.degrees(np.arctan2(np.linalg.norm(np.cross(u[:-1], u[1:]), axis=1), np.einsum("ij,ij->i", u[:-1], u[1:])))
        if self.angle.max() > MAX_STEP:
            raise GmatError(f"the rows are up to {self.angle.max():.0f} deg of the orbit apart (at most {MAX_STEP:g}): report "
                            "with a shorter step")
        if len(x) < 4:
            raise GmatError("the report needs at least four rows")
        self.position = CubicSpline(r.time, x[:, :3])
        self.velocity = CubicSpline(r.time, x[:, 3:]) if x.shape[1] == 6 else self.position.derivative()
        self.end = float(r.time[-1])
        if r.sun_frame:
            sun = -r.states[r.sun_frame][:, :3]
            if r.jd is not None:                              # the date tells where the Sun is: other axes show here
                s = sun_vector(r.jd + r.time / 86400.0)
                off = np.degrees(np.arctan2(np.linalg.norm(np.cross(sun, s), axis=1), np.einsum("ij,ij->i", sun, s)))
                if off.max() > SUN_TOL:
                    raise GmatError(f"the Sun of the frame {r.sun_frame} is up to {off.max():.1f} deg from its place at the date of "
                                    "the report: the coordinate system at the Sun must have the axes MJ2000Eq")
            elif not re.search("mj2000eq|icrf", r.sun_frame, re.I):
                raise GmatError(f"the axes of the frame {r.sun_frame} are not known: name the coordinate system SunMJ2000Eq (axes "
                                f"MJ2000Eq), or add {r.spacecraft}.UTCGregorian so they can be checked")
            self._sun = CubicSpline(r.time, sun)
        elif r.jd is None:
            raise GmatError(f"the report has no date: add {r.spacecraft}.UTCGregorian (or a coordinate system at the Sun)")
        else:
            self._sun = None
        if r.quaternion is not None:                          # body -> inertial, a smooth way between the rows
            self._body = Slerp(r.time, Rotation.from_matrix(np.swapaxes(inertial_to_body(r.quaternion), 1, 2)))

    def to_sun(self, t: np.ndarray) -> np.ndarray:
        return self._sun(t) if self._sun is not None else sun_vector(self.report.jd + np.asarray(t) / 86400.0) - self.position(t)

    def lit(self, t: np.ndarray) -> np.ndarray:
        return sunlit(self.to_sun(t), -self.position(t), self.radius)

    def revolution(self, start: float) -> float | None:
        """Time of one turn about the planet from `start` (None: the report ends before)."""
        turn = CubicSpline(self.report.time, np.r_[0.0, np.cumsum(self.angle)])
        goal = float(turn(start)) + 360.0
        if goal > turn(self.end):
            return None
        a, b = start, self.end
        for _ in range(60):
            m = 0.5 * (a + b)
            a, b = (m, b) if turn(m) < goal else (a, m)
        return b - start

    def edges(self, start: float, length: float) -> list[float]:
        """Times where the eclipse and its half-shadow begin and end."""
        t = start + np.linspace(0.0, length, max(int(length / 20.0), 200) + 1)
        lit, out = self.lit(t), []
        for test in (lambda v: v > 0.0, lambda v: v < 1.0):
            state = test(lit)
            for i in np.nonzero(state[:-1] != state[1:])[0]:
                a, b = t[i], t[i + 1]
                for _ in range(40):
                    m = 0.5 * (a + b)
                    a, b = (m, b) if test(self.lit(np.array([m]))[0]) == state[i] else (a, m)
                out.append(float(0.5 * (a + b)))
        return sorted(out)

    def model_axes(self, t: np.ndarray, attitude: str, pointing_axis, velocity_axis) -> np.ndarray:
        """(n, 3, 3) inertial -> model. file: the model axes are the body axes of GMAT; nadir / sun: `pointing_axis` of the
        model looks at the planet / the Sun, `velocity_axis` as near to the velocity as it can."""
        if attitude == "file":
            if self.report.quaternion is None:
                raise GmatError(f"the report has no attitude: add {self.report.spacecraft}.Q1 ... Q4, or use the attitude "
                                "'nadir' or 'sun'")
            return np.swapaxes(self._body(t).as_matrix(), 1, 2)
        if attitude not in ATTITUDES:
            raise GmatError(f"unknown attitude {attitude!r} (known: {', '.join(ATTITUDES)})")
        axes = [np.asarray(v, float) for v in (pointing_axis, velocity_axis)]
        if any(v.shape != (3,) or not v.any() for v in axes):
            raise GmatError("pointing_axis and velocity_axis are vectors of three numbers, not zero")
        M = _triad(axes[0][None], axes[1][None], "pointing_axis and velocity_axis")[0]
        look = -self.position(t) if attitude == "nadir" else self.to_sun(t)
        return M @ np.swapaxes(_triad(look, self.velocity(t), "the pointing direction and the velocity"), 1, 2)

    def points(self, start: float, length: float, samples: int, attitude: str, pointing_axis, velocity_axis) -> list[dict]:
        """The table of `orbit_load`: `samples` equal steps and the edges of the eclipse."""
        t = np.linspace(start, start + length, samples + 1)
        edge = self.edges(start, length)
        near = 1e-3 * length / samples
        t = np.array([t[0], *(x for x in t[1:-1] if all(abs(x - e) > near for e in edge)), t[-1]])
        t = np.sort(np.r_[t, [e for e in edge if start + near < e < start + length - near]])
        R = self.model_axes(t, attitude, pointing_axis, velocity_axis)
        s, p = self.to_sun(t), -self.position(t)
        d = np.linalg.norm(p, axis=1)
        s, p = (np.einsum("nij,nj->ni", R, v / np.linalg.norm(v, axis=1, keepdims=True)) for v in (s, p))
        lit = self.lit(t)
        return [{"time": float(a - start), "to_sun": b.tolist(), "to_planet": c.tolist(), "distance": float(e), "sunlit": float(f)}
                for a, b, c, e, f in zip(t, np.round(s, 9), np.round(p, 9), d, lit)]

    def summary(self, start: float, length: float) -> dict:
        t = np.linspace(start, start + length, 2001)
        h = np.linalg.norm(self.position(t), axis=1) - self.radius
        x, v, s = self.position(start), self.velocity(start), self.to_sun(np.array([start]))[0]
        n = np.cross(x, v)
        lit = self.lit(t)
        return {"altitude_km": [float(h.min()), float(h.max())],
                "beta_deg": float(np.degrees(np.arcsin(n @ s / np.linalg.norm(n) / np.linalg.norm(s)))),
                "eclipse_fraction": float((1.0 - 0.5 * (lit[1:] + lit[:-1])).mean()), "sun_flux_W_m2": self.flux(start)}

    def flux(self, t: float) -> float:
        return float(SOLAR_CONSTANT * (AU / np.linalg.norm(self.to_sun(np.array([t]))[0])) ** 2)
