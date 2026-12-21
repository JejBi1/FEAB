"""Heat on the faces of a body near a planet: sunlight reflected by the planet (albedo) and its own infrared radiation.

The planet is a sphere with a diffuse surface. A face sees it as a cap of the sky of the half angle asin(R / d); the cap is
divided into rays, each one a parallel beam (`feab.kernel.solar.Beams` of FEAB, so the shadows of the model hold). The rays are
Gauss points in sin^2 of the angle from the centre line and equal steps around it: a flat face that sees the whole cap gets
the exact view factor (R / d)^2 cos(lambda) with any number of rays.

Radiance along a ray that meets the surface where the Sun stands at the zenith angle zeta (mu = max(cos zeta, 0)):
solar band  a S mu / pi (a = albedo), infrared (q + q_day mu) / pi (q = the uniform emission; q_day = the emission under the
Sun of a body without heat storage, for example the Moon).
"""
from __future__ import annotations

import numpy as np

from feab.kernel import solar

SAME_CAP = np.cos(np.radians(0.25))      # a planet direction within this angle takes the rays of a former sample


def cap_rays(axis: np.ndarray, ratio: float, rings: int, sectors: int):
    """Rays over the disc of a planet in the unit direction `axis`, ratio = R / d -> (unit directions (m, 3), solid angles
    (m,), surface normals of the planet where the rays meet it (m, 3))."""
    x, w = np.polynomial.legendre.leggauss(rings)
    s2, ws = 0.5 * (x + 1.0) * ratio ** 2, 0.5 * w * ratio ** 2          # sin^2 theta, its weights
    phi = 2 * np.pi * (np.arange(sectors) + 0.5) / sectors
    e1 = np.cross(axis, np.eye(3)[np.argmin(np.abs(axis))])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    s, c = np.sqrt(s2), np.sqrt(1.0 - s2)
    around = np.cos(phi)[:, None] * e1 + np.sin(phi)[:, None] * e2       # (sectors, 3)
    u = (c[:, None, None] * axis + s[:, None, None] * around).reshape(-1, 3)
    omega = np.repeat(ws / (2.0 * c) * 2 * np.pi / sectors, sectors)     # d omega = d(sin^2) d phi / (2 cos theta)
    dist = np.repeat(c - np.sqrt(np.maximum(ratio ** 2 - s2, 0.0)), sectors)       # to the surface, in units of d
    return u, omega, (dist[:, None] * u - axis) / ratio


class PlanetView:
    """The rays of the planet on a set of faces. Only the last direction is kept (rays x faces x 6 numbers): a model that
    keeps its attitude to the planet needs the shadow tests once."""

    def __init__(self, beams: solar.Beams, rings: int = 3, sectors: int = 12):
        self.beams, self.rings, self.sectors = beams, rings, sectors
        self.last: tuple[np.ndarray, float, np.ndarray, np.ndarray] | None = None    # (axis, ratio, normals, fe x omega)

    def _cap(self, axis: np.ndarray, ratio: float):
        if self.last is not None:
            a, r, nrm, fe = self.last
            if a @ axis >= SAME_CAP and abs(ratio / r - 1.0) < 0.005:
                return nrm, fe * (ratio / r) ** 2
        u, om, nrm = cap_rays(axis, ratio, self.rings, self.sectors)
        fe = np.stack([o * self.beams.direct(d)[0] for d, o in zip(u, om)])
        self.last = (axis.copy(), ratio, nrm, fe)
        return nrm, fe

    def irradiation(self, axis: np.ndarray, ratio: float, to_sun: np.ndarray, albedo_flux: float, infrared: float,
                    infrared_day: float) -> tuple[np.ndarray, np.ndarray]:
        """(solar band, infrared) nodal irradiation of every face (k, 6): int N_i E dA. `albedo_flux` = a S."""
        nrm, fe = self._cap(axis, ratio)
        mu = np.maximum(nrm @ to_sun, 0.0)
        return (np.einsum("r,rki->ki", albedo_flux * mu / np.pi, fe),
                np.einsum("r,rki->ki", (infrared + infrared_day * mu) / np.pi, fe))


def hat_tables(times: np.ndarray) -> tuple[np.ndarray, list[list[tuple[float, float]]]]:
    """A quantity known at `times`, linear between them, as a sum of loads with time factors: load j = weights[j] f_j, table j
    of (time, factor) = hat_j(t) / weights[j]. The weights are those of the time mean, so the sum of the loads at factor 1
    (what a steady analysis uses) is the mean over the times. One time: no table."""
    t = np.asarray(times, float)
    if len(t) == 1:
        return np.ones(1), []
    dt = np.diff(t)
    w = 0.5 * (np.r_[dt, 0.0] + np.r_[0.0, dt]) / (t[-1] - t[0])
    tables = []
    for j in range(len(t)):
        near = range(max(j - 1, 0), min(j + 2, len(t)))
        tables.append([(float(t[i]), float(1.0 / w[j]) if i == j else 0.0) for i in near])
    return w, tables
