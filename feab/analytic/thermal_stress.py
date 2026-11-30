"""Thermal stresses of restrained expansion: the calculator `thermal_mismatch`.

Cases: a bar (one or more segments in series) between walls with an optional gap and wall stiffness; an element held in
one, two or three directions; a layered strip (bimetal and more layers, beam theory, Timoshenko 1925 for two layers);
a plate with a linear temperature change through the thickness (free, clamped, fully held).
Units mm, N, MPa, K; tension > 0; dT > 0 = heating.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from feab.analytic.checks import check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError, field

CASES = ("restrained_bar", "restrained_element", "layered_strip", "plate_gradient")


@dataclass
class BarSegment:
    L: float = field(unit="mm", min=0.0)
    A: float = field(unit="mm^2", min=0.0)
    E: float = field(unit="MPa", min=0.0)
    alpha: float = field(unit="1/K")
    dT: float | None = field(None, unit="K", help="temperature change of this segment (None = the top-level dT)")


@dataclass
class Layer:
    t: float = field(unit="mm", min=0.0, help="thickness")
    E: float = field(unit="MPa", min=0.0)
    alpha: float = field(unit="1/K")
    nu: float = field(0.3, min=0.0, max=0.5, help="for a wide strip (E / (1 - nu))")
    dT: float | None = field(None, unit="K", help="temperature change of this layer (None = the common dT)")


def layered_strip(layers: list[tuple[float, float, float, float]], b: float = 1.0):
    """Beam theory of a free layered strip: eps(z) = eps0 + kappa z; layer i: sigma = E_i (eps - alpha_i dT_i).
    `layers` = [(t, E, alpha dT, ...)] from the bottom (z = 0) upwards. Returns eps0, kappa, the layer bounds."""
    z = np.concatenate([[0.0], np.cumsum([L[0] for L in layers])])
    S = np.zeros((2, 2))
    f = np.zeros(2)
    for (t, E, th), z0, z1 in zip(((L[0], L[1], L[2]) for L in layers), z[:-1], z[1:]):
        m0, m1, m2 = z1 - z0, (z1 ** 2 - z0 ** 2) / 2, (z1 ** 3 - z0 ** 3) / 3
        S += E * b * np.array([[m0, m1], [m1, m2]])
        f += E * b * th * np.array([m0, m1])
    eps0, kappa = np.linalg.solve(S, f)
    return float(eps0), float(kappa), z


def timoshenko_bimetal(t1, t2, E1, E2, da):
    """Timoshenko 1925: 1/rho = 6 (alpha2 - alpha1) dT (1 + m)^2 / (h (3 (1 + m)^2 + (1 + m n)(m^2 + 1 / (m n)))),
    m = t1 / t2, n = E1 / E2, h = t1 + t2; layer 1 at the bottom, da = (alpha2 - alpha1) dT."""
    m, n, h = t1 / t2, E1 / E2, t1 + t2
    return 6 * da * (1 + m) ** 2 / (h * (3 * (1 + m) ** 2 + (1 + m * n) * (m ** 2 + 1 / (m * n))))


@calculator("thermal_mismatch", "Thermal stress of restrained expansion")
class ThermalMismatchCalc:
    """Thermal stress: a bar of segments between walls (gap, wall stiffness), an element held in 1 / 2 / 3 directions, a
    layered strip (bimetal, Timoshenko 1925) or a plate with a linear temperature gradient through the thickness
    (free, clamped, fully held)."""
    case: str = field(choices=CASES)
    # restrained_bar
    segments: list[BarSegment] = field(default_factory=list, help="restrained_bar: segments in series")
    gap: float = field(0.0, unit="mm", min=0.0, help="restrained_bar: free gap before the walls are touched")
    k_wall: float | None = field(None, unit="N/mm", min=0.0, help="restrained_bar: stiffness of the walls (None = rigid)")
    # restrained_element, plate_gradient
    E: float | None = field(None, unit="MPa", min=0.0)
    nu: float = field(0.3, min=0.0, max=0.5)
    alpha: float | None = field(None, unit="1/K")
    dT: float = field(0.0, unit="K", help="uniform (mean) temperature change")
    held: int = field(1, min=1, max=3, help="restrained_element: number of held directions")
    # layered_strip
    layers: list[Layer] = field(default_factory=list, help="layered_strip: layers from the bottom up")
    wide: bool = field(False, help="layered_strip: a wide strip or plate (E / (1 - nu), equal curvature in both directions)")
    length: float | None = field(None, unit="mm", min=0.0, help="layered_strip / plate_gradient: span for the deflection")
    # plate_gradient
    t: float | None = field(None, unit="mm", min=0.0, help="plate_gradient: thickness")
    dT_gradient: float = field(0.0, unit="K", help="plate_gradient: T_top - T_bottom")
    edges: str = field("free", choices=("free", "clamped", "held"),
                       help="plate_gradient: free, clamped (rotation held, in-plane free), held (rotation and in-plane held)")

    def run(self) -> dict:
        return getattr(self, "_" + self.case)()

    def _need(self, *names):
        for n in names:
            if getattr(self, n) is None:
                raise SchemaError(f"{self.case}: give {n}")

    @staticmethod
    def _out(res, units, method, validity, warns, checks):
        return {"results": res, "units": units, "method": method, "validity": validity, "warnings": warns, "self_check": checks}

    # ------------------------------------------------------------------ bar between walls
    def _restrained_bar(self):
        if not self.segments:
            raise SchemaError("restrained_bar: give at least one segment")
        if self.k_wall == 0:
            raise SchemaError("k_wall = 0: the walls do not restrain the bar")
        dTs = [self.dT if s.dT is None else s.dT for s in self.segments]
        free = sum(s.alpha * d * s.L for s, d in zip(self.segments, dTs))
        flex = sum(s.L / (s.E * s.A) for s in self.segments) + (1 / self.k_wall if self.k_wall else 0.0)
        warns = []
        if free > self.gap:                                                    # heating closes the gap
            N, contact = -(free - self.gap) / flex, True
        elif free < 0 and self.gap == 0:                                       # cooling: the bar pulls on the walls
            N, contact = -free / flex, True
            warns.append("cooling: the bar pulls on the walls; this assumes that the bar is fixed to them")
        else:
            N, contact = 0.0, False
        segs = []
        u = 0.0
        for s, d in zip(self.segments, dTs):
            du = s.alpha * d * s.L + N * s.L / (s.E * s.A)
            segs.append({"sigma": N / s.A, "strain_mechanical": N / (s.E * s.A), "elongation": du, "x_end_displacement": u + du})
            u += du
        wall = -N / self.k_wall if self.k_wall else 0.0                        # how much the walls give way
        res = {"N": N, "free_elongation": free, "in_contact": contact, "segments": segs, "wall_displacement": wall,
               "sigma_max": max((g["sigma"] for g in segs), key=abs)}
        total = sum(g["elongation"] for g in segs)
        target = (self.gap if N < 0 else 0.0) + wall if contact else free
        checks = [check_item("(total elongation - room between the walls) / free elongation", (total - target) / max(abs(free), 1e-30), 1e-12)]
        if len(self.segments) == 1 and not self.gap and not self.k_wall:
            s = self.segments[0]
            checks.append(check_item("sigma / (-E alpha dT) - 1 (rigid walls)", segs[0]["sigma"] / (-s.E * s.alpha * dTs[0]) - 1
                                     if s.alpha * dTs[0] else 0.0, 1e-12))
        return self._out(res, {"N": "N", "sigma*": "MPa", "*elongation": "mm", "*displacement": "mm", "strain_*": "-"},
                         ["free elongation sum alpha_i dT_i L_i; N = -(free - gap) / (sum L_i / (E_i A_i) + 1 / k_wall)",
                          "sigma_i = N / A_i"],
                         {"theory": "linear elastic, uniaxial, no buckling of the bar (check the column calculator for N < 0)"},
                         warns, checks)

    # ------------------------------------------------------------------ element held in 1, 2 or 3 directions
    def _restrained_element(self):
        self._need("E", "alpha")
        E, nu, th = self.E, self.nu, self.alpha * self.dT
        f = {1: 1.0, 2: 1 / (1 - nu), 3: 1 / (1 - 2 * nu)}[self.held]
        sig = -E * th * f
        # Hooke's law back: the strain in every held direction must be zero
        s = [sig] * self.held + [0.0] * (3 - self.held)
        eps = [(s[i] - nu * (sum(s) - s[i])) / E + th for i in range(3)]
        checks = [check_item("max strain in the held directions / (alpha dT)", max(abs(e) for e in eps[:self.held]) / max(abs(th), 1e-30), 1e-12)]
        res = {"sigma": sig, "factor": f, "free_strain": th, "strain_free_directions": eps[self.held:]}
        warns = ["nu = 0.5 with three held directions: infinite stress"] if self.held == 3 and nu >= 0.5 else []
        return self._out(res, {"sigma": "MPa", "factor": "-", "*strain*": "-"},
                         ["sigma = -E alpha dT (1 held), -E alpha dT / (1 - nu) (2 held), -E alpha dT / (1 - 2 nu) (3 held)"],
                         {"theory": "linear elastic, isotropic, uniform dT, the held directions are fully held"}, warns, checks)

    # ------------------------------------------------------------------ layered strip (bimetal)
    def _layered_strip(self):
        if len(self.layers) < 2:
            raise SchemaError("layered_strip: give at least two layers")
        Le = [(L.t, L.E / (1 - L.nu) if self.wide else L.E, L.alpha * (self.dT if L.dT is None else L.dT)) for L in self.layers]
        eps0, kappa, z = layered_strip(Le)
        h = z[-1]
        lay = []
        for (t, E, th), z0, z1 in zip(Le, z[:-1], z[1:]):
            sb, st = E * (eps0 + kappa * z0 - th), E * (eps0 + kappa * z1 - th)
            lay.append({"z_bottom": z0, "z_top": z1, "sigma_bottom": sb, "sigma_top": st, "N_per_width": 0.5 * (sb + st) * t})
        smax = max((v for g in lay for v in (g["sigma_bottom"], g["sigma_top"])), key=abs)
        res = {"kappa": kappa, "radius": (1 / kappa if kappa else math.inf), "eps_mid_plane": eps0 + kappa * h / 2,
               "layers": lay, "sigma_max": smax, "interface_force_per_width": lay[0]["N_per_width"]}
        if self.length:
            L = self.length
            res["deflection_cantilever"] = kappa * L ** 2 / 2
            res["deflection_midspan"] = kappa * L ** 2 / 8
        # checks: force and moment equilibrium (exact integrals of the linear stress), Timoshenko 1925 for two layers
        Ftot = sum(g["N_per_width"] for g in lay)
        Mtot = sum((g["sigma_bottom"] * (2 * g["z_bottom"] + g["z_top"]) + g["sigma_top"] * (g["z_bottom"] + 2 * g["z_top"])) *
                   (g["z_top"] - g["z_bottom"]) / 6 for g in lay)
        sc = max(abs(smax), max(E * abs(th) for _, E, th in Le), 1e-30)       # the stress of a fully held layer
        checks = [check_item("sum N / (sigma_ref h)", Ftot / (sc * h), 1e-12),
                  check_item("sum M / (sigma_ref h^2)", Mtot / (sc * h ** 2), 1e-12)]
        warns = ["the stresses are beam-theory values away from the free ends; the interface shear and peel stresses at the "
                 "ends are not computed"]
        if len(self.layers) == 2:
            (t1, E1, a1), (t2, E2, a2) = Le
            k_t = timoshenko_bimetal(t1, t2, E1, E2, a2 - a1)
            checks.append(check_item("kappa - Timoshenko 1925 (relative)", (kappa - k_t) / max(abs(k_t), abs(kappa), 1e-30)
                                     if k_t or kappa else 0.0, 1e-10))
            res["kappa_timoshenko"] = k_t
        if len({round(g[2], 15) for g in Le}) == 1:
            checks.append(check_item("equal alpha dT: sigma_max", smax, 1e-9))
        return self._out(res, {"kappa": "1/mm", "radius": "mm", "eps_*": "-", "z_*": "mm", "sigma*": "MPa", "*per_width": "N/mm",
                               "deflection_*": "mm"},
                         ["eps(z) = eps0 + kappa z; sigma_i = E_i (eps - alpha_i dT_i); int sigma dz = 0, int sigma z dz = 0",
                          "two layers: Timoshenko 1925 curvature formula as a check", "wide strip: E_i / (1 - nu_i)"],
                         {"theory": "linear elastic beam / plate bending, perfect bond, plane sections, small deflection"},
                         warns, checks)

    # ------------------------------------------------------------------ plate with a linear gradient
    def _plate_gradient(self):
        self._need("E", "alpha", "t")
        E, nu, a, t = self.E, self.nu, self.alpha, self.t
        g, m = self.dT_gradient, self.dT
        kfree = a * g / t                                        # free curvature (positive: convex on the hot top)
        res = {"kappa_free": kfree}
        if self.edges == "free":
            s_top = s_bot = 0.0
            res.update(kappa=kfree, M_edge=0.0, N_edge=0.0)
            if self.length:
                res["bow_over_span"] = kfree * self.length ** 2 / 8
        else:
            sb = E * a * g / (2 * (1 - nu))
            sm = -E * a * m / (1 - nu) if self.edges == "held" else 0.0
            s_top, s_bot = sm - sb, sm + sb
            res.update(kappa=0.0, M_edge=E * a * g * t ** 2 / (12 * (1 - nu)), N_edge=sm * t)
        res.update(sigma_top=s_top, sigma_bottom=s_bot, sigma_max=max(s_top, s_bot, key=abs))
        # check: the held plate stress integrated through the thickness gives the edge force and moment
        zz, ww = np.polynomial.legendre.leggauss(8)
        z = zz * t / 2
        sig = (res["sigma_top"] + res["sigma_bottom"]) / 2 + (res["sigma_top"] - res["sigma_bottom"]) * z / t
        N = float(np.dot(ww, sig) * t / 2)
        M = float(np.dot(ww, sig * z) * t / 2)
        sc = max(abs(res["sigma_max"]) * t, 1e-30)
        checks = [check_item("(int sigma dz - N_edge) / (sigma_max t)", (N - res["N_edge"]) / sc, 1e-12),
                  check_item("(int sigma z dz + M_edge) / (sigma_max t^2)", (M + res["M_edge"]) / (sc * t), 1e-12)]
        if self.edges != "free":
            # Hooke: strain of the clamped plate = alpha T(z) - (1 - nu) / E sigma(z) must have no linear part (kappa = 0)
            eps_top = a * (m + g / 2) + (1 - nu) / E * s_top
            eps_bot = a * (m - g / 2) + (1 - nu) / E * s_bot
            ref = max(abs(a * g), abs(a * m), 1e-30)
            checks.append(check_item("(eps_top - eps_bottom) / (alpha dT): no curvature", (eps_top - eps_bot) / ref, 1e-12))
            if self.edges == "held":
                checks.append(check_item("eps_mid / (alpha dT): no in-plane strain", (eps_top + eps_bot) / 2 / ref, 1e-12))
        return self._out(res, {"kappa*": "1/mm", "sigma*": "MPa", "M_edge": "N mm / mm", "N_edge": "N/mm", "bow_over_span": "mm"},
                         ["free: kappa = alpha dT_gradient / t, no stress", "clamped: sigma = -/+ E alpha dT_gradient / "
                          "(2 (1 - nu)) at top / bottom", "held: plus -E alpha dT / (1 - nu)"],
                         {"theory": "linear elastic thin plate, linear T(z), edges far away (no edge zone)"}, [], checks)
