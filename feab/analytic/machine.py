"""Machine-element calculators: snap-fit hook, friction (inclined plane, power screw, belt), damping conversions and
Rayleigh coefficients, drop shock. Units mm, N, t, s, MPa, degrees for angles.

Snap-fit (cantilever hook of a rectangular section, Bayer "Snap-Fit Joints for Plastics"): the allowed deflection of a
constant section y = 2/3 eps L^2 / h, of a section tapered to h/2 at the tip y = 1.09 eps L^2 / h (the same root strain
with more deflection); the deflection force P = b h^2 E_s eps / (6 L) (E_s = secant modulus at the strain); the mating
force W = P (mu + tan alpha) / (1 - mu tan alpha), the release force with the return angle.
Friction: inclined plane with Coulomb friction (rho = atan mu): the force along the plane to push a weight up
G (sin a + mu cos a), down G (mu cos a - sin a), self-locking when tan a <= mu; power screw (Roloff/Matek, Shigley):
T_raise = F d2 / 2 tan(phi + rho'), T_lower = F d2 / 2 tan(rho' - phi), rho' = atan(mu / cos(beta / 2)), phi = the
lead angle, efficiency tan phi / tan(phi + rho'); belt (Euler-Eytelwein): T1 / T2 = e^(mu' theta), mu' = mu / sin(gamma/2)
for a V-belt.
Damping: zeta = eta / 2 = 1 / (2 Q), the half-power bandwidth zeta = (f2 - f1) / (2 f_n) (small damping), logarithmic
decrement delta = 2 pi zeta / sqrt(1 - zeta^2); Rayleigh zeta(w) = alpha / (2 w) + beta w / 2 through two points.
Drop: v = sqrt(2 g h); a linear cushion of stiffness k: the half-sine shock of `impact.linear_impact` (no gravity):
peak a = v omega, duration pi / omega; a stopping distance d with constant deceleration: a = v^2 / (2 d); with the
rebound coefficient e the velocity change is (1 + e) v; the equivalent static load = m a_peak.
"""
from __future__ import annotations

import math

from feab.analytic.checks import Row, check_item
from feab.analytic.impact import G_ACC, linear_impact
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield

SNAP_TAPER = {"constant": 2 / 3, "half_at_tip": 1.09}           # y = c eps L^2 / h (Bayer)


@calculator("snap_fit", "Snap-fit hook (cantilever, Bayer)")
class SnapFitCalc:
    """Cantilever snap-fit hook of a rectangular section: the root strain of the undercut deflection against the allowed
    strain of the plastic, the deflection force and the mating and release forces of the entry and return angles."""
    L: float = sfield(unit="mm", min=0.0, help="length of the arm")
    h: float = sfield(unit="mm", min=0.0, help="thickness at the root")
    b: float = sfield(unit="mm", min=0.0, help="width")
    y: float = sfield(unit="mm", min=0.0, help="deflection = the undercut")
    E_s: float = sfield(unit="MPa", min=0.0, help="secant modulus of the plastic at the strain")
    taper: str = sfield("constant", choices=tuple(SNAP_TAPER), help="constant section or thickness h/2 at the tip")
    eps_allow: float | None = sfield(None, min=0.0, help="allowed strain (e.g. 0.02 PC once, 0.01 repeated; None = no check)")
    alpha: float = sfield(30.0, unit="deg", min=0.0, max=89.0, help="entry angle")
    alpha_release: float = sfield(90.0, unit="deg", min=0.0, max=90.0, help="return angle (90 = not releasable)")
    mu: float = sfield(0.3, min=0.0, help="friction coefficient")

    def run(self) -> dict:
        c = SNAP_TAPER[self.taper]
        eps = self.y * self.h / (c * self.L ** 2)
        P = self.b * self.h ** 2 * self.E_s * eps / (6 * self.L)

        def push(angle_deg):
            t = math.tan(math.radians(angle_deg))
            den = 1 - self.mu * t
            return math.inf if den <= 0 else P * (self.mu + t) / den
        W, W_rel = push(self.alpha), push(self.alpha_release)
        res = {"strain": eps, "P_deflection": P, "W_mating": W, "W_release": W_rel, "self_locking_release": math.isinf(W_rel)}
        rows = [] if self.eps_allow is None else [Row("strain", "root strain <= allowed strain", eps, self.eps_allow).to_dict()]
        checks = []
        if self.taper == "constant":                            # beam theory: P = 3 E I y / L^3, eps = 6 M / (E b h^2)
            I = self.b * self.h ** 3 / 12
            checks += [check_item("P / (3 E I y / L^3) - 1", P / (3 * self.E_s * I * self.y / self.L ** 3) - 1, 1e-12),
                       check_item("eps / (P L h / (2 E I)) - 1", eps / (P * self.L * self.h / (2 * self.E_s * I)) - 1, 1e-12)]
        return {"results": res, "units": {"strain": "-", "P_deflection": "N", "W_mating": "N", "W_release": "N"},
                "method": [f"y = {c:.3g} eps L^2 / h ({self.taper})", "P = b h^2 E_s eps / (6 L)",
                           "W = P (mu + tan alpha) / (1 - mu tan alpha)"],
                "validity": {"theory": "linear beam with the secant modulus, small deflection, rigid mating part"},
                "warnings": ["the strain is the root strain of a linear beam; a sharp root corner raises it (fillet "
                             "r >= h / 2 recommended)"], "checks": rows, "self_check": checks}


@calculator("friction", "Friction (inclined plane, power screw, belt)")
class FrictionCalc:
    """Coulomb friction: a weight on an inclined plane (forces along the plane up and down, self-locking), a power screw
    (raising and lowering torque, efficiency, self-locking) or a belt on a pulley (Euler-Eytelwein, V-belt)."""
    case: str = sfield(choices=("inclined_plane", "screw", "belt"))
    mu: float = sfield(min=0.0, help="friction coefficient")
    G: float | None = sfield(None, unit="N", min=0.0, help="inclined plane: weight")
    angle: float | None = sfield(None, unit="deg", min=0.0, max=89.0, help="inclined plane: slope")
    F: float | None = sfield(None, unit="N", min=0.0, help="screw: axial force")
    d2: float | None = sfield(None, unit="mm", min=0.0, help="screw: pitch diameter")
    lead: float | None = sfield(None, unit="mm", min=0.0, help="screw: lead (= pitch for one start)")
    thread_angle: float = sfield(60.0, unit="deg", min=0.0, max=120.0, help="screw: thread angle (60 metric, 30 trapezoidal)")
    T_tight: float | None = sfield(None, unit="N", min=0.0, help="belt: tension of the tight side (or give T_slack)")
    T_slack: float | None = sfield(None, unit="N", min=0.0, help="belt: tension of the slack side")
    wrap: float = sfield(180.0, unit="deg", min=0.0, help="belt: wrap angle")
    groove_angle: float = sfield(0.0, unit="deg", min=0.0, max=120.0, help="belt: V-groove angle (0 = flat belt)")

    def run(self) -> dict:
        return getattr(self, f"_{self.case}")()

    def _need(self, *names):
        miss = [n for n in names if getattr(self, n) is None]
        if miss:
            raise SchemaError(f"{self.case}: give {', '.join(miss)}")

    def _inclined_plane(self):
        self._need("G", "angle")
        a = math.radians(self.angle)
        up = self.G * (math.sin(a) + self.mu * math.cos(a))
        down = self.G * (self.mu * math.cos(a) - math.sin(a))
        res = {"F_up": up, "F_down": down, "self_locking": math.tan(a) <= self.mu, "rho_deg": math.degrees(math.atan(self.mu))}
        checks = [check_item("F_up - G sin(a + rho) / cos rho", up - self.G * math.sin(a + math.atan(self.mu)) / math.cos(math.atan(self.mu)),
                             1e-9 * self.G)]
        return {"results": res, "units": {"F_up": "N", "F_down": "N (< 0: it slides down by itself)", "rho_deg": "deg"},
                "method": ["F_up = G (sin a + mu cos a), F_down = G (mu cos a - sin a), self-locking tan a <= mu"],
                "validity": {"theory": "Coulomb friction, force along the plane"}, "self_check": checks}

    def _screw(self):
        self._need("F", "d2", "lead")
        phi = math.atan(self.lead / (math.pi * self.d2))
        rho = math.atan(self.mu / math.cos(math.radians(self.thread_angle) / 2))
        T_up = self.F * self.d2 / 2 * math.tan(phi + rho)
        T_down = self.F * self.d2 / 2 * math.tan(rho - phi)
        eta = math.tan(phi) / math.tan(phi + rho)
        res = {"T_raise": T_up, "T_lower": T_down, "efficiency": eta, "self_locking": phi <= rho,
               "lead_angle_deg": math.degrees(phi), "rho_prime_deg": math.degrees(rho)}
        checks = [check_item("efficiency - F lead / (2 pi T_raise)", eta - self.F * self.lead / (2 * math.pi * T_up), 1e-12)]
        return {"results": res, "units": {"T_raise": "N mm", "T_lower": "N mm (< 0: it turns back by itself)",
                                          "lead_angle_deg": "deg", "rho_prime_deg": "deg"},
                "method": ["T = F d2 / 2 tan(phi +- rho'), phi = atan(lead / (pi d2)), rho' = atan(mu / cos(beta / 2))",
                           "efficiency = tan phi / tan(phi + rho')"],
                "validity": {"theory": "thread friction only (no collar / head friction)"}, "self_check": checks}

    def _belt(self):
        if (self.T_tight is None) == (self.T_slack is None):
            raise SchemaError("belt: give T_tight or T_slack")
        mu_e = self.mu / math.sin(math.radians(self.groove_angle) / 2) if self.groove_angle else self.mu
        ratio = math.exp(mu_e * math.radians(self.wrap))
        T1 = self.T_tight if self.T_tight is not None else self.T_slack * ratio
        T2 = T1 / ratio
        res = {"T_tight": T1, "T_slack": T2, "ratio": ratio, "F_circumferential": T1 - T2, "mu_effective": mu_e}
        checks = [check_item("ln(T1 / T2) / (mu' theta) - 1", math.log(T1 / T2) / (mu_e * math.radians(self.wrap)) - 1
                             if self.wrap else 0.0, 1e-12)]
        return {"results": res, "units": {"T_tight": "N", "T_slack": "N", "F_circumferential": "N"},
                "method": ["T1 / T2 = exp(mu' theta), mu' = mu / sin(gamma / 2) (V-belt), F = T1 - T2"],
                "validity": {"theory": "slipping limit, no centrifugal force, no belt bending"}, "self_check": checks}


@calculator("damping", "Damping (ratio, loss factor, Q, bandwidth, Rayleigh)")
class DampingCalc:
    """Conversions of a damping value given as one of zeta, eta, Q, the half-power bandwidth or the logarithmic
    decrement, and the Rayleigh coefficients alpha, beta of two (frequency, zeta) points."""
    zeta: float | None = sfield(None, min=0.0, help="damping ratio")
    eta: float | None = sfield(None, min=0.0, help="loss factor")
    Q: float | None = sfield(None, min=0.0, help="amplification at resonance")
    f_n: float | None = sfield(None, unit="Hz", min=0.0, help="bandwidth: natural frequency")
    f1: float | None = sfield(None, unit="Hz", min=0.0, help="bandwidth: lower half-power frequency / Rayleigh: f1")
    f2: float | None = sfield(None, unit="Hz", min=0.0, help="bandwidth: upper half-power frequency / Rayleigh: f2")
    log_decrement: float | None = sfield(None, min=0.0, help="logarithmic decrement")
    zeta1: float | None = sfield(None, min=0.0, help="Rayleigh: damping ratio at f1")
    zeta2: float | None = sfield(None, min=0.0, help="Rayleigh: damping ratio at f2")

    def run(self) -> dict:
        out, method, checks = {}, [], []
        if self.zeta1 is not None or self.zeta2 is not None:
            if None in (self.f1, self.f2, self.zeta1, self.zeta2) or self.f1 == self.f2:
                raise SchemaError("Rayleigh: give f1 != f2 and zeta1, zeta2")
            w1, w2 = 2 * math.pi * self.f1, 2 * math.pi * self.f2
            beta = 2 * (self.zeta2 * w2 - self.zeta1 * w1) / (w2 * w2 - w1 * w1)
            alpha = 2 * self.zeta1 * w1 - beta * w1 * w1
            out.update({"rayleigh_alpha": alpha, "rayleigh_beta": beta})
            method.append("zeta(w) = alpha / (2 w) + beta w / 2 through (f1, zeta1), (f2, zeta2)")
            for w, z in ((w1, self.zeta1), (w2, self.zeta2)):
                checks.append(check_item("alpha / (2 w) + beta w / 2 - zeta", alpha / (2 * w) + beta * w / 2 - z, 1e-12))
            return {"results": out, "units": {"rayleigh_alpha": "1/s", "rayleigh_beta": "s"}, "method": method,
                    "validity": {"theory": "Rayleigh damping C = alpha M + beta K"}, "self_check": checks}
        given = {k: v for k, v in (("zeta", self.zeta), ("eta", self.eta), ("Q", self.Q), ("log_decrement", self.log_decrement))
                 if v is not None}
        if self.f_n is not None and self.f1 is not None and self.f2 is not None:
            given["bandwidth"] = (self.f2 - self.f1) / (2 * self.f_n)
        if len(given) != 1:
            raise SchemaError("give exactly one of zeta, eta, Q, log_decrement or the bandwidth (f_n, f1, f2)")
        key, v = next(iter(given.items()))
        z = {"zeta": v, "eta": v / 2, "Q": 1 / (2 * v) if v else math.inf, "bandwidth": v,
             "log_decrement": v / math.sqrt(4 * math.pi ** 2 + v * v)}[key]
        if not 0 <= z < 1:
            raise SchemaError(f"the damping ratio {z:g} is not below 1 (an oscillation needs zeta < 1)")
        out = {"zeta": z, "eta": 2 * z, "Q": 1 / (2 * z) if z else math.inf,
               "log_decrement": 2 * math.pi * z / math.sqrt(1 - z * z), "percent_critical": 100 * z}
        checks.append(check_item("log decrement back to zeta", out["log_decrement"] / math.sqrt(4 * math.pi ** 2 + out["log_decrement"] ** 2) - z, 1e-12))
        return {"results": out, "units": {"zeta": "-", "eta": "-", "Q": "-", "log_decrement": "-", "percent_critical": "%"},
                "method": ["zeta = eta / 2 = 1 / (2 Q) = (f2 - f1) / (2 f_n), delta = 2 pi zeta / sqrt(1 - zeta^2)"],
                "validity": {"theory": "viscous single-mode damping; eta = 2 zeta and the bandwidth hold at resonance for "
                                       "small damping"}, "self_check": checks}


@calculator("drop", "Drop shock (impact velocity, half-sine pulse, equivalent static load)")
class DropCalc:
    """A packed or mounted mass dropped from a height: impact velocity and energy, and the shock on a linear cushion
    (half-sine pulse: peak acceleration, duration) or over a stopping distance (constant deceleration), the velocity
    change with rebound and the equivalent static load."""
    m: float = sfield(unit="t", min=0.0, help="mass")
    h: float = sfield(unit="mm", min=0.0, help="drop height")
    k: float | None = sfield(None, unit="N/mm", min=0.0, help="stiffness of the cushion / mount (half-sine pulse)")
    d: float | None = sfield(None, unit="mm", min=0.0, help="or: stopping distance (constant deceleration)")
    e: float = sfield(0.0, min=0.0, max=1.0, help="stopping distance: rebound coefficient (0 = none, 1 = elastic)")

    def run(self) -> dict:
        if (self.k is None) == (self.d is None):
            raise SchemaError("give k (a linear cushion) or d (a stopping distance)")
        v = math.sqrt(2 * G_ACC * self.h)
        dv = (2.0 if self.k is not None else 1 + self.e) * v         # a linear cushion returns the energy: e = 1
        res = {"v_impact": v, "energy": 0.5 * self.m * v * v, "delta_v": dv}
        checks, warns = [], []
        if self.k is not None and self.e != 0.0:
            warns.append("a linear cushion is elastic: the rebound coefficient is 1 (e is used with d only)")
        if self.k is not None:
            r = linear_impact(self.m, self.k, self.h, gravity=False)           # the same model as `impact` (no gravity)
            T = r["t_contact"]
            a = v * r["omega"]
            res.update({"a_peak": a, "duration": T, "pulse": "half-sine", "deflection": r["delta_max"]})
            checks.append(check_item("half-sine: delta_v / (2 a T / pi) - 1 (e = 1)", 2 * v / (2 * a * T / math.pi) - 1, 1e-12))
        else:
            a = v * v / (2 * self.d)
            res.update({"a_peak": a, "duration": 2 * self.d / v, "pulse": "rectangular"})
            checks.append(check_item("energy: m a d / (m v^2 / 2) - 1", a * self.d / (0.5 * v * v) - 1, 1e-12))
        res["g_peak"] = res["a_peak"] / G_ACC
        res["F_equivalent"] = self.m * res["a_peak"]
        return {"results": res, "units": {"v_impact": "mm/s", "energy": "N mm", "delta_v": "mm/s", "a_peak": "mm/s^2",
                                          "duration": "s", "deflection": "mm", "g_peak": "g", "F_equivalent": "N"},
                "method": ["v = sqrt(2 g h), delta_v = (1 + e) v", "linear cushion: a = v sqrt(k / m), T = pi sqrt(m / k)",
                           "stopping distance: a = v^2 / (2 d)", "F_equivalent = m a_peak (rigid body on the cushion)"],
                "validity": {"theory": "rigid body on a massless cushion; the structure's own response to the pulse "
                                       "(shock response spectrum) is not included"}, "warnings": warns, "self_check": checks}
