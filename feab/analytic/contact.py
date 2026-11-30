"""Hertz contact of two elastic bodies: point contact (circular or elliptical, complete elliptic integrals) and line contact of
parallel cylinders. Semi-axes a >= b, maximum pressure p_max, approach delta, maximum subsurface shear stress and its depth.
Units mm, N, MPa. Radii: > 0 convex, < 0 concave (groove, bore), None = flat.

Elliptical contact (Johnson, Contact Mechanics, 1985, sec. 4.2): with e^2 = 1 - (b/a)^2, K(e), E(e)
A = p0 b / (E* a^2) (K - E) / e^2,  B = p0 b / (E* a^2) ((a/b)^2 E - K) / e^2,  delta = p0 b K / E*,  F = 2/3 pi a b p0,
A, B = the relative curvatures (1/2)(1/R') and (1/2)(1/R'') of the gap h = A x^2 + B y^2, 1 / E* = sum (1 - nu^2) / E.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipe, ellipk

from feab.analytic.checks import NeedsFields, check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield


def e_star(E1, nu1, E2, nu2) -> float:
    return 1.0 / ((1 - nu1 ** 2) / E1 + (1 - nu2 ** 2) / E2)


def _curv(R):
    return 0.0 if R is None or R == 0 else 1.0 / R


def relative_curvatures(R1x, R1y, R2x, R2y) -> tuple[float, float]:
    """(A, B), A <= B, for principal planes of both bodies aligned (x of body 1 = x of body 2)."""
    s = 0.5 * (_curv(R1x) + _curv(R1y) + _curv(R2x) + _curv(R2y))
    dif = 0.5 * abs(_curv(R1x) - _curv(R1y) + _curv(R2x) - _curv(R2y))
    A, B = 0.5 * (s - dif), 0.5 * (s + dif)
    if A <= 0:
        raise SchemaError("the relative curvature must be positive in both directions (the bodies do not conform to a point)")
    return A, B


def _golden_max(f, lo: float, hi: float, iters: int) -> float:
    """Point of the maximum of a unimodal f on [lo, hi] by golden-section search (`iters` steps)."""
    for _ in range(iters):
        m1, m2 = lo + 0.382 * (hi - lo), lo + 0.618 * (hi - lo)
        if f(m1) > f(m2):
            hi = m2
        else:
            lo = m1
    return 0.5 * (lo + hi)


_GL_X, _GL_W = np.polynomial.legendre.leggauss(64)
_GL_T = 0.25 * math.pi * (_GL_X + 1)                # Gauss-Legendre points on 0 .. pi/2
_GL_W = 0.25 * math.pi * _GL_W


def _ke(m):
    """(K, E, (K - E) / m, (E / k^2 - K) / m) for m = 1 - k^2 without cancellation near m = 0:
    K - E = m int sin^2 / sqrt(1 - m sin^2), E / (1 - m) - K = m / (1 - m) int cos^2 / sqrt(1 - m sin^2)."""
    if m < 0.1:                                       # smooth integrands: 64-point Gauss-Legendre is exact to round-off
        s2 = np.sin(_GL_T) ** 2
        root = np.sqrt(1 - m * s2)
        K = float(np.sum(_GL_W / root))
        E = float(np.sum(_GL_W * root))
        return K, E, float(np.sum(_GL_W * s2 / root)), float(np.sum(_GL_W * (1 - s2) / root)) / (1 - m)
    K, E = float(ellipk(m)), float(ellipe(m))
    return K, E, (K - E) / m, (E / (1 - m) - K) / m


def _ratio(k):
    """B / A for the ellipticity k = b / a in (0, 1)."""
    _, _, kme, ekk = _ke(1 - k * k)
    return ekk / kme


def point_contact(F: float, A: float, B: float, Es: float) -> dict:
    """Hertz point contact for gap h = A x^2 + B y^2 (A <= B). a lies along x (smaller curvature)."""
    if B / A - 1 < 1e-9:
        R = 1.0 / (A + B)                       # equivalent radius (A = B = 1 / 2R)
        a = (3 * F * R / (4 * Es)) ** (1 / 3)
        return {"a": a, "b": a, "p_max": 3 * F / (2 * math.pi * a * a), "delta": a * a / R, "k": 1.0, "R_e": R}
    k = brentq(lambda k: _ratio(k) - B / A, 1e-8, 1 - 1e-12, xtol=1e-15, rtol=1e-14)
    m = 1 - k * k
    K, E, kme, _ = _ke(m)
    a = (3 * F * kme / (2 * math.pi * Es * A)) ** (1 / 3)
    b = k * a
    p0 = 3 * F / (2 * math.pi * a * b)
    return {"a": a, "b": b, "p_max": p0, "delta": p0 * b * K / Es, "k": k, "R_e": 1.0 / (2 * math.sqrt(A * B))}


def _gauss_ellipse(a, b, n_r=48, n_t=96):
    """Points and weights on the ellipse x = a s cos t, y = b s sin t for integrands with sqrt(1 - s^2)."""
    u, wu = np.polynomial.legendre.leggauss(n_r)
    s = 0.5 * (u + 1)
    ws = 0.5 * wu
    t = 2 * math.pi * (np.arange(n_t) + 0.5) / n_t
    S, Tt = np.meshgrid(s, t, indexing="ij")
    W = np.outer(ws, np.full(n_t, 2 * math.pi / n_t)) * a * b * S
    return a * S * np.cos(Tt), b * S * np.sin(Tt), W, S


def pressure_integral(a, b, p0) -> float:
    x, y, W, S = _gauss_ellipse(a, b, 200, 64)
    return float(np.sum(p0 * np.sqrt(np.clip(1 - S ** 2, 0, None)) * W))


def axis_stress(a, b, p0, nu, z) -> np.ndarray:
    """Stress tensor (sxx, syy, szz) on the z axis below the centre (no shear there by symmetry) by integration of the
    Boussinesq point-load solution over the Hertz pressure (compression negative)."""
    x, y, W, S = _gauss_ellipse(a, b)
    P = p0 * np.sqrt(np.clip(1 - S ** 2, 0, None)) * W          # point forces (pressing)
    r2 = x * x + y * y
    rho = np.sqrt(r2 + z * z)
    c2 = np.where(r2 > 0, x * x / np.where(r2 > 0, r2, 1), 1.0)
    s2 = 1 - c2
    # Boussinesq (Johnson eq. 3.20, point load P into the half-space), radial and hoop at the field point
    g = np.where(r2 > 1e-30 * z * z, (1 - z / rho) / np.where(r2 > 0, r2, 1), 0.5 / (z * z))
    sr = P / (2 * math.pi) * ((1 - 2 * nu) * g - 3 * z * r2 / rho ** 5)
    st = -P / (2 * math.pi) * (1 - 2 * nu) * (g - z / rho ** 3)
    sz = -3 * P * z ** 3 / (2 * math.pi * rho ** 5)
    return np.array([np.sum(sr * c2 + st * s2), np.sum(sr * s2 + st * c2), np.sum(sz)])


def max_shear_point(a, b, p0, nu) -> tuple[float, float]:
    """Maximum of (s1 - s3) / 2 on the axis and its depth z."""
    def tau(z):
        s = axis_stress(a, b, p0, nu, z)
        return 0.5 * (s.max() - s.min())
    zs = np.linspace(0.05, 2.0, 40) * b
    i = int(np.argmax([tau(z) for z in zs]))
    z = _golden_max(tau, zs[max(i - 1, 0)], zs[min(i + 1, len(zs) - 1)], 40)
    return tau(z), z


def sphere_axis_tau(a, p0, nu, z) -> float:
    """Closed form on the axis of a circular contact (Johnson eq. 3.45)."""
    zz = z / a
    sz = -p0 / (1 + zz * zz)
    sr = -p0 * ((1 + nu) * (1 - zz * math.atan(1 / zz)) - 0.5 / (1 + zz * zz))
    return 0.5 * abs(sr - sz)


def line_contact(Fl: float, R: float, Es: float) -> dict:
    """Parallel cylinders, load per length Fl, equivalent radius R: b half width, p0, tau_max = 0.300 p0 at z = 0.786 b."""
    b = math.sqrt(4 * Fl * R / (math.pi * Es))
    p0 = 2 * Fl / (math.pi * b)

    def tau(z):
        zz = z / b
        sz = -p0 / math.sqrt(1 + zz * zz)
        sx = -p0 * ((1 + 2 * zz * zz) / math.sqrt(1 + zz * zz) - 2 * zz)
        return 0.5 * (sx - sz)
    z = _golden_max(tau, 0.1 * b, 2 * b, 80)
    return {"b": b, "p_max": p0, "tau_max": tau(z), "z_tau_max": z}


UNITS = {"a": "mm", "b": "mm", "p_max": "MPa", "p_mean": "MPa", "delta": "mm", "tau_max": "MPa", "z_tau_max": "mm",
         "E_star": "MPa", "R_e": "mm", "k": "-", "stiffness": "N/mm", "A": "1/mm", "B": "1/mm"}


@calculator("hertz_contact", "Hertz contact (point and line contact)")
class HertzContactCalc(NeedsFields):
    """Hertz contact: sphere on sphere, plane or in a groove, crossed or general bodies with principal radii (elliptical
    contact with complete elliptic integrals), parallel cylinders (line contact). Semi-axes, maximum pressure, approach,
    maximum subsurface shear stress and its depth."""
    case: str = sfield(choices=("sphere_sphere", "sphere_plane", "sphere_groove", "cylinders_parallel", "cylinders_crossed",
                                "general"))
    F: float = sfield(unit="N", min=0.0, help="normal force")
    E1: float = sfield(unit="MPa", min=0.0)
    nu1: float = sfield(0.3, min=-1.0, max=0.5)
    E2: float | None = sfield(None, unit="MPa", min=0.0, help="body 2; empty = as body 1")
    nu2: float | None = sfield(None, min=-1.0, max=0.5)
    R1: float | None = sfield(None, unit="mm", help="radius of body 1 (sphere / cylinder)")
    R2: float | None = sfield(None, unit="mm", help="radius of body 2; < 0 = concave; groove: groove radius (enter > 0)")
    L: float | None = sfield(None, unit="mm", min=0.0, help="parallel cylinders: contact length")
    R1x: float | None = sfield(None, unit="mm", help="general: principal radius of body 1 in plane x (< 0 concave, empty flat)")
    R1y: float | None = sfield(None, unit="mm")
    R2x: float | None = sfield(None, unit="mm")
    R2y: float | None = sfield(None, unit="mm")

    def run(self) -> dict:
        E2 = self.E1 if self.E2 is None else self.E2
        nu2 = self.nu1 if self.nu2 is None else self.nu2
        Es = e_star(self.E1, self.nu1, E2, nu2)
        nu = 0.5 * (self.nu1 + nu2)
        warns, items = [], []
        if abs(self.nu1 - nu2) > 1e-12 or abs(self.E1 - E2) > 1e-9 * self.E1:
            warns.append("dissimilar materials: the subsurface stress uses body 1 elasticity (nu1); "
                         "interface friction from the mismatch is not included")
            nu = self.nu1
        c = self.case
        if c == "cylinders_parallel":
            if self.R1 is None or self.L is None:
                raise SchemaError("cylinders_parallel: give R1, L (and R2; empty = plane)")
            R = 1.0 / (_curv(self.R1) + _curv(self.R2))
            if R <= 0:
                raise SchemaError("the bodies conform (1/R1 + 1/R2 <= 0)")
            r = line_contact(self.F / self.L, R, Es)
            r.update({"E_star": Es, "R_e": R, "p_mean": self.F / (2 * r["b"] * self.L)})
            Fl = self.F / self.L
            items.append(check_item("int p dx / (F/L) - 1 (= pi b p0 / 2)", math.pi * r["b"] * r["p_max"] / 2 / Fl - 1, 1e-12))
            items.append(check_item("tau_max / p0 - 0.300 (Johnson, plane strain)", r["tau_max"] / r["p_max"] - 0.3005, 5e-4))
            warns.append("line contact: the approach depends on the body size and is not given; end effects of finite "
                         "cylinders are not included")
            method = ["b = sqrt(4 F' R / (pi E*)), p0 = 2 F' / (pi b), F' = F / L, 1/R = 1/R1 + 1/R2",
                      "subsurface stress on the axis (McEwen, plane strain); tau_max = max (sigma_x - sigma_z)/2"]
            return {"results": r, "units": UNITS, "method": method, "validity": self._validity(), "warnings": warns,
                    "self_check": items}
        if c == "sphere_sphere":
            self._need("R1", "R2")
            R1x = R1y = self.R1
            R2x = R2y = self.R2
        elif c == "sphere_plane":
            self._need("R1")
            R1x = R1y = self.R1
            R2x = R2y = None
        elif c == "sphere_groove":
            self._need("R1", "R2")
            if abs(self.R2) <= self.R1:
                raise SchemaError("sphere_groove: the groove radius must be larger than the ball radius")
            R1x = R1y = self.R1
            R2x, R2y = None, -abs(self.R2)       # x along the groove (straight), y across (concave)
        elif c == "cylinders_crossed":
            self._need("R1", "R2")
            R1x, R1y, R2x, R2y = self.R1, None, None, self.R2
        else:
            R1x, R1y, R2x, R2y = self.R1x, self.R1y, self.R2x, self.R2y
        A, B = relative_curvatures(R1x, R1y, R2x, R2y)
        r = point_contact(self.F, A, B, Es)
        tau, z = max_shear_point(r["a"], r["b"], r["p_max"], nu)
        r.update({"tau_max": tau, "z_tau_max": z, "E_star": Es, "A": A, "B": B,
                  "p_mean": self.F / (math.pi * r["a"] * r["b"]), "stiffness": 1.5 * self.F / r["delta"]})
        Fi = pressure_integral(r["a"], r["b"], r["p_max"])
        items.append(check_item("int p dA / F - 1 (quadrature)", Fi / self.F - 1, 1e-6))
        r2 = point_contact(2 * self.F, A, B, Es)
        items.append(check_item("F ~ delta^1.5: delta(2F) / delta(F) / 2^(2/3) - 1", r2["delta"] / r["delta"] / 2 ** (2 / 3) - 1, 1e-9))
        Rq = 1.0 / (A + B)
        a_c = (3 * self.F * Rq / (4 * Es)) ** (1 / 3)
        z_c = np.linspace(0.3, 0.7, 41) * a_c
        tau_c = max(sphere_axis_tau(a_c, 3 * self.F / (2 * math.pi * a_c ** 2), nu, zz) for zz in z_c)
        sq = max_shear_point(a_c, a_c, 3 * self.F / (2 * math.pi * a_c ** 2), nu)[0]
        items.append(check_item("Boussinesq quadrature against the closed form on the axis (circular, same force)", sq / tau_c - 1, 2e-3))
        method = ["gap h = A x^2 + B y^2 from the principal curvatures; B / A = ((a/b)^2 E(e) - K(e)) / (K(e) - E(e)) gives b / a",
                  "a^3 = 3 F (K - E) / (2 pi E* A e^2), p0 = 3 F / (2 pi a b), delta = p0 b K(e) / E* (Johnson sec. 4.2)",
                  "circular: a = (3 F R / 4 E*)^(1/3), delta = a^2 / R",
                  "tau_max: Boussinesq solution integrated over the pressure on the axis, maximum over the depth"]
        if c == "sphere_groove" and r["a"] > 0.3 * abs(self.R2):
            warns.append("contact size not small against the groove radius: Hertz assumption a << R is weak")
        return {"results": r, "units": UNITS, "method": method, "validity": self._validity(), "warnings": warns,
                "self_check": items}

    def _validity(self):
        return {"theory": "Hertz: frictionless, linear elastic, contact size small against the radii, smooth surfaces",
                "axes": "principal planes of both bodies aligned (general case)"}
