"""Buckling of thin isotropic shells: circular cylinder under axial compression, bending and external pressure
(NASA/SP-8007-2020/REV 2, section 4.1.1) and a sphere or spherical cap under external pressure (NASA SP-8032, 1969,
section 4.2.1.1). Classical value (knock-down gamma = 1), knock-down factor, design value, interaction, margin of safety.
Units mm, N, MPa.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

from scipy.optimize import minimize_scalar

from feab.analytic.checks import Row, check_item
from feab.analytic.plate_buckling import eta_cylinder, inelastic
from feab.analytic.plates import rigidity
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield

GAMMA_PRESSURE_MODERATE = 0.5625    # SP-8007-2020 eq. 28: sqrt(gamma) = 0.75, used inside Z (eq. 20, 22)
GAMMA_PRESSURE_LONG = 0.90          # SP-8007-2020 eq. 29: long cylinders (oval mode n = 2), eq. 27


def batdorf_Z(L: float, r: float, t: float, nu: float) -> float:
    """Curvature parameter Z = L^2 / (r t) sqrt(1 - nu^2) (SP-8007-2020 eq. 4)."""
    return L * L / (r * t) * math.sqrt(1.0 - nu * nu)


def gamma_axial(r: float, t: float) -> float:
    """SP-8007-2020 eq. 9, 10: gamma = 1 - 0.901 (1 - exp(-phi)), phi = sqrt(r/t) / 16."""
    return 1.0 - 0.901 * (1.0 - math.exp(-math.sqrt(r / t) / 16.0))


def gamma_bending(r: float, t: float) -> float:
    """SP-8007-2020 eq. 14, 15: gamma = 1 - 0.731 (1 - exp(-phi))."""
    return 1.0 - 0.731 * (1.0 - math.exp(-math.sqrt(r / t) / 16.0))


def k_x(gZ: float) -> float:
    """Minimum over m and beta of eq. 2: k_x = m^2 (1 + beta^2)^2 + 12 (gamma Z)^2 / (pi^4 m^2 (1 + beta^2)^2).
    With u = m^2 (1 + beta^2)^2 >= 1: k = u + c / u, c = 12 (gamma Z)^2 / pi^4; minimum 2 sqrt(c) when sqrt(c) >= 1, else 1 + c."""
    c = 12.0 * gZ * gZ / math.pi ** 4
    return 2.0 * math.sqrt(c) if c >= 1.0 else 1.0 + c


def sigma_axial(r: float, t: float, L: float, E: float, nu: float, gamma: float) -> float:
    """Critical axial (or bending peak) stress N_x / t = k_x pi^2 D / (L^2 t) (eq. 1, 2, 13)."""
    return k_x(gamma * batdorf_Z(L, r, t, nu)) * math.pi ** 2 * rigidity(E, t, nu) / (L * L * t)


def k_pressure(gZ: float, hydrostatic: bool) -> tuple[float, float]:
    """Minimum over beta > 0 of eq. 20 (lateral) or eq. 22 (hydrostatic); returns (k, beta)."""
    def k(lb):
        b2 = math.exp(2 * lb)
        q = (1 + b2) ** 2
        return ((q + 12.0 * gZ * gZ / (math.pi ** 4 * q)) / ((b2 + 0.5) if hydrostatic else b2))
    o = minimize_scalar(k, bounds=(-12.0, 12.0), method="bounded", options={"xatol": 1e-12})
    return float(o.fun), float(math.exp(o.x))


def p_moderate(r: float, t: float, L: float, E: float, nu: float, gamma: float, hydrostatic: bool) -> tuple[float, float]:
    """p = k pi^2 D / (r L^2) (eq. 19, 21 with N_y = p r); returns (p, beta)."""
    k, beta = k_pressure(gamma * batdorf_Z(L, r, t, nu), hydrostatic)
    return k * math.pi ** 2 * rigidity(E, t, nu) / (r * L * L), beta


def p_long(r: float, t: float, E: float, nu: float, gamma: float = 1.0) -> float:
    """Oval mode n = 2 of a long cylinder, eq. 27: p = gamma E / (4 (1 - nu^2)) (t / r)^3."""
    return gamma * E / (4.0 * (1.0 - nu * nu)) * (t / r) ** 3


def p_sphere_classical(R: float, t: float, E: float, nu: float) -> float:
    """Zoelly, SP-8032 eq. 2: p_cl = 2 E / sqrt(3 (1 - nu^2)) (t / R)^2."""
    return 2.0 * E / math.sqrt(3.0 * (1.0 - nu * nu)) * (t / R) ** 2


def sphere_lambda(R: float, t: float, nu: float, half_angle_deg: float) -> float:
    """SP-8032 eq. 3: lambda = [12 (1 - nu^2)]^(1/4) (R/t)^(1/2) 2 sin(phi/2)."""
    return (12.0 * (1.0 - nu * nu)) ** 0.25 * math.sqrt(R / t) * 2.0 * math.sin(math.radians(half_angle_deg) / 2.0)


def gamma_sphere(lam: float) -> float:
    """SP-8032 eq. 4: p_cr / p_cl = 0.14 + 3.2 / lambda^2 (lambda > 2; clamped caps, lower bound of tests)."""
    return min(1.0, 0.14 + 3.2 / (lam * lam))


@dataclass
class ShellResult:
    results: dict = field(default_factory=dict)
    rows: list = field(default_factory=list)
    validity: dict = field(default_factory=dict)
    warnings: list = field(default_factory=list)
    checks: list = field(default_factory=list)
    method: list = field(default_factory=list)


SHELL_UNITS = {"sigma_*": "MPa", "p_*": "MPa", "gamma_*": "-", "Z": "-", "lambda": "-", "R_*": "-", "interaction_index": "-",
               "load_factor": "-", "MS": "-", "eta": "-", "beta_pressure": "-", "P_cr_design": "N", "M_cr_design": "N mm",
               "mode_pressure": "-"}


@calculator("shell_buckling", "Shell buckling (cylinder, sphere)")
class ShellBucklingCalc:
    """Buckling of a thin isotropic circular cylinder (axial force, bending moment, external pressure; NASA SP-8007-2020)
    or a sphere / spherical cap under external pressure (NASA SP-8032): classical value, knock-down factor gamma, design
    value, linear interaction and margin of safety."""
    R: float = sfield(unit="mm", min=0.0, help="radius of the mid-surface")
    t: float = sfield(unit="mm", min=0.0)
    E: float = sfield(unit="MPa", min=0.0)
    nu: float = sfield(0.3, min=0.0, max=0.5)
    shape: str = sfield("cylinder", choices=("cylinder", "sphere"))
    L: float | None = sfield(None, unit="mm", min=0.0, help="cylinder length between supports (simply supported ends)")
    axial_force: float = sfield(0.0, unit="N", help="compression positive (cylinder)")
    moment: float = sfield(0.0, unit="N mm", help="bending moment (cylinder)")
    pressure: float = sfield(0.0, unit="MPa", help="external pressure, positive inwards")
    pressure_kind: str = sfield("lateral", choices=("lateral", "hydrostatic"), help="hydrostatic = also on the ends")
    cap_half_angle: float = sfield(90.0, unit="deg", min=0.0, max=180.0, help="sphere: half angle of the cap (90 = hemisphere)")
    gamma_axial: float | None = sfield(None, min=0.0, max=1.0, help="override the knock-down factor (None = NASA value)")
    gamma_bending: float | None = sfield(None, min=0.0, max=1.0)
    gamma_pressure: float | None = sfield(None, min=0.0, max=1.0, help="cylinder: factor on p_cl; sphere: on p_cl")
    sigma_02: float | None = sfield(None, unit="MPa", min=0.0, help="Ramberg-Osgood 0.2 % proof stress (axial / bending plasticity)")
    n_ro: float | None = sfield(None, min=1.0, help="Ramberg-Osgood exponent n")
    factor_of_safety: float = sfield(1.0, min=0.0)

    def run(self) -> dict:
        if (self.sigma_02 is None) != (self.n_ro is None):
            raise SchemaError("give both 'sigma_02' and 'n_ro', or neither")
        s = self._cylinder() if self.shape == "cylinder" else self._sphere()
        R = s.results
        idx = sum(R.get(k, 0.0) for k in ("R_c", "R_b", "R_p"))
        lf = 1.0 / idx if idx > 0 else math.inf
        R.update(interaction_index=idx, load_factor=lf, MS=lf / self.factor_of_safety - 1.0 if math.isfinite(lf) else None)
        if idx > 0:
            s.rows.append(Row("shell_buckling", "FoS x sum of the load ratios <= 1 (linear interaction)",
                              self.factor_of_safety * idx, 1.0, "-"))
        else:
            s.warnings.append("no compressive load: the shell does not buckle")
        return {"results": R, "units": SHELL_UNITS, "method": s.method, "validity": s.validity, "warnings": s.warnings,
                "checks": s.rows, "self_check": s.checks}

    # ------------------------------------------------------------------------------------------------ cylinder
    def _cylinder(self) -> ShellResult:
        if self.L is None:
            raise SchemaError("cylinder: give the length L")
        r, t, L, E, nu = self.R, self.t, self.L, self.E, self.nu
        s = ShellResult()
        Z = batdorf_Z(L, r, t, nu)
        ga = self.gamma_axial if self.gamma_axial is not None else gamma_axial(r, t)
        gb = self.gamma_bending if self.gamma_bending is not None else gamma_bending(r, t)
        s_cl = sigma_axial(r, t, L, E, nu, 1.0)
        sa, sb = sigma_axial(r, t, L, E, nu, ga), sigma_axial(r, t, L, E, nu, gb)
        eta = 1.0
        if self.sigma_02 is not None:
            sa_p, eta_a = inelastic(sa, E, self.sigma_02, self.n_ro, eta_cylinder)
            sb_p, _ = inelastic(sb, E, self.sigma_02, self.n_ro, eta_cylinder)
            sa, sb, eta = sa_p, sb_p, eta_a
            s.validity["plasticity"] = "eta = sqrt(Es Et) / E (SP-8007-2020 eq. 11), Ramberg-Osgood moduli; not for pressure"
        hyd = self.pressure_kind == "hydrostatic"
        pm_cl, beta = p_moderate(r, t, L, E, nu, 1.0, hyd)
        pl_cl = p_long(r, t, E, nu)
        long_mode = pl_cl > pm_cl
        p_cl = max(pm_cl, pl_cl)
        if self.gamma_pressure is not None:
            p_d, gp = self.gamma_pressure * p_cl, self.gamma_pressure
        elif long_mode:
            p_d, gp = p_long(r, t, E, nu, GAMMA_PRESSURE_LONG), GAMMA_PRESSURE_LONG
        else:
            p_d = p_moderate(r, t, L, E, nu, GAMMA_PRESSURE_MODERATE, hyd)[0]
            gp = p_d / p_cl
        sig_c = self.axial_force / (2 * math.pi * r * t)
        sig_b = abs(self.moment) / (math.pi * r * r * t)
        Rc = max(sig_c, 0.0) / sa
        Rb = sig_b / sb
        Rp = max(self.pressure, 0.0) / p_d
        s.results = {"Z": Z, "sigma_classical": s_cl, "sigma_classical_0605": E * t / (r * math.sqrt(3 * (1 - nu * nu))),
                     "gamma_axial": ga, "gamma_bending": gb, "sigma_cr_axial_design": sa, "sigma_cr_bending_design": sb,
                     "P_cr_design": sa * 2 * math.pi * r * t, "M_cr_design": sb * math.pi * r * r * t,
                     "p_classical": p_cl, "p_classical_moderate": pm_cl, "p_classical_long": pl_cl, "beta_pressure": beta,
                     "mode_pressure": "long (oval, n = 2)" if long_mode else "moderate length", "gamma_pressure": gp,
                     "p_cr_design": p_d, "sigma_axial": sig_c, "sigma_bending": sig_b, "R_c": Rc, "R_b": Rb, "R_p": Rp,
                     "eta": eta}
        s.method = ["SP-8007-2020 eq. 1-4: N_x = k_x pi^2 D / L^2, k_x = min over m, beta of eq. 2 with gamma Z "
                    "(long: sigma = gamma E t / (r sqrt(3 (1 - nu^2))) = 0.605 gamma E t / r, eq. 7, 8)",
                    "gamma_axial = 1 - 0.901 (1 - e^-phi), gamma_bending = 1 - 0.731 (1 - e^-phi), phi = sqrt(r/t) / 16 "
                    "(eq. 9, 10, 14, 15); bending: M_cr = pi r^2 N_x (eq. 13)",
                    "pressure: k_y (eq. 20, lateral) or k_p (eq. 22, hydrostatic) minimised over beta, p = k pi^2 D / (r L^2); "
                    "long cylinders p = gamma E / (4 (1 - nu^2)) (t/r)^3 (eq. 27); gamma 0.5625 inside Z (eq. 28) or 0.90 (eq. 29)",
                    "interaction R_c + R_b + R_p = 1 (eq. 41, 44, linear); MS = 1 / (FoS sum R) - 1"]
        s.validity = {"theory": "Donnell shell theory, simply supported ends, isotropic unstiffened thin cylinder", **s.validity,
                      "knock_down": "empirical lower bound of tests 1930-1960 (SP-8007-2020)"}
        if r / t > 1500:
            s.warnings.append(f"r/t = {r / t:.4g} > 1500: the knock-down factors are outside the test data (SP-8007-2020)")
        if L / r > 5:
            s.warnings.append(f"L/r = {L / r:.3g} > 5: gamma is not verified by tests; check column buckling of the tube too")
        if r / t < 10:
            s.warnings.append(f"r/t = {r / t:.3g} < 10: not a thin shell")
        if self.pressure < 0:
            s.warnings.append("internal pressure (p < 0) is not credited (SP-8007-2020 4.1.1.5.4 not applied)")
        if hyd and long_mode:
            s.warnings.append("hydrostatic pressure on a long cylinder: the oval-mode value eq. 27 is used (same as lateral)")
        if self.sigma_02 is None:
            s.validity["plasticity"] = "not included: valid while the design stresses stay below the proportional limit"
        D = rigidity(E, t, nu)
        ratio = s_cl / s.results["sigma_classical_0605"] - 1
        long_axial = Z >= math.pi ** 2 / math.sqrt(12.0)
        s.checks = [check_item("sigma_classical / (E t / (r sqrt(3 (1 - nu^2)))) - 1 (= 0 for Z > 2.85, > 0 for shorter)",
                               ratio if long_axial else min(ratio, 0.0), 1e-12),
                    check_item("knock-down factors outside (0, 1]", 0.0 if all(0 < g <= 1 for g in (ga, gb, gp)) else 1.0, 0.0),
                    check_item("p_classical / (3 D / r^3) - 1 >= 0 (a finite cylinder is not weaker than the ring)",
                               min(p_cl / (3 * D / r ** 3) - 1, 0.0), 1e-12)]
        if self.sigma_02 is not None:
            s.checks.append(check_item("eta - 1 <= 0", eta - 1, 1e-12, signed=True))
        return s

    # ------------------------------------------------------------------------------------------------ sphere
    def _sphere(self) -> ShellResult:
        R, t, E, nu = self.R, self.t, self.E, self.nu
        s = ShellResult()
        if self.axial_force or self.moment:
            raise SchemaError("sphere: only external pressure")
        p_cl = p_sphere_classical(R, t, E, nu)
        lam = sphere_lambda(R, t, nu, self.cap_half_angle)
        g = self.gamma_pressure if self.gamma_pressure is not None else gamma_sphere(lam)
        p_d = g * p_cl
        Rp = max(self.pressure, 0.0) / p_d
        s.results = {"p_classical": p_cl, "lambda": lam, "gamma_pressure": g, "p_cr_design": p_d,
                     "sigma_membrane": self.pressure * R / (2 * t), "sigma_classical": p_cl * R / (2 * t), "R_p": Rp}
        s.method = ["p_cl = 2 E / sqrt(3 (1 - nu^2)) (t/R)^2 (Zoelly; SP-8032 eq. 2)",
                    "lambda = [12 (1 - nu^2)]^(1/4) sqrt(R/t) 2 sin(phi/2) (eq. 3), gamma = 0.14 + 3.2 / lambda^2 (eq. 4)",
                    "MS = 1 / (FoS p / p_design) - 1"]
        s.validity = {"theory": "thin isotropic sphere or spherical cap, uniform external pressure",
                      "knock_down": "SP-8032 eq. 4: lower bound of tests on clamped caps, lambda > 2"}
        if lam <= 2:
            s.warnings.append(f"lambda = {lam:.3g} <= 2: SP-8032 eq. 4 is outside its range (shallow cap)")
        if R / t < 10:
            s.warnings.append(f"R/t = {R / t:.3g} < 10: not a thin shell")
        if self.sigma_02 is not None:
            s.warnings.append("plasticity is not applied to the sphere")
        c = 2 / math.sqrt(3 * (1 - nu * nu))
        s.checks = [check_item("p_classical / (c E (t/R)^2) - 1 with c = 2/sqrt(3(1-nu^2))", p_cl / (c * E * (t / R) ** 2) - 1, 1e-12),
                    check_item("membrane stress at p_cl / (E t / (R sqrt(3 (1 - nu^2)))) - 1 (equals the cylinder value)",
                               s.results["sigma_classical"] / (E * t / (R * math.sqrt(3 * (1 - nu * nu)))) - 1, 1e-12)]
        return s
