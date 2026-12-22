"""Axisymmetric elastic solutions of thick cylinders (Lame) and the calculator press_fit.

Core: `Annulus` = the plane solution sigma_r = A - B / r^2 - c_r w r^2, sigma_theta = A + B / r^2 - c_t w r^2 of a ring
r_i <= r <= r_o under the edge pressures p_i, p_o and the body force rho omega^2 r (w = rho omega^2,
c_r = (3 + nu) / 8, c_t = (1 + 3 nu) / 8). The same constants A, B serve the cylinder (any axial condition) and the
rotating hub and shaft of a press fit (plane stress). Signs: tension > 0, pressures > 0 compress the surface they act on, u_r > 0 outwards.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from feab.analytic.checks import Row, check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError, field

ENDS = ("open", "closed", "plane_strain")
STRESS_UNITS = {"sigma_*": "MPa", "u_*": "mm", "r*": "mm", "p*": "MPa"}


@dataclass
class Annulus:
    """Ring r_i <= r <= r_o (r_i = 0: solid disc) under p_i, p_o and the body force of rho omega^2 (w)."""
    r_i: float
    r_o: float
    p_i: float = 0.0
    p_o: float = 0.0
    w: float = 0.0               # rho omega^2 [N/mm^4]
    nu: float = 0.3

    def __post_init__(self):
        if not 0 <= self.r_i < self.r_o:
            raise SchemaError(f"radii: need 0 <= r_i < r_o, got r_i = {self.r_i}, r_o = {self.r_o}")
        cr = (3 + self.nu) / 8
        self.c_r, self.c_t = cr * self.w, (1 + 3 * self.nu) / 8 * self.w
        ri2, ro2 = self.r_i ** 2, self.r_o ** 2
        if self.r_i == 0.0:
            if self.p_i:
                raise SchemaError("a solid disc (r_i = 0) has no bore pressure")
            self.B = 0.0
            self.A = -self.p_o + self.c_r * ro2
        else:
            # sigma_r(r_i) = -p_i, sigma_r(r_o) = -p_o
            self.A = (self.p_i * ri2 - self.p_o * ro2) / (ro2 - ri2) + self.c_r * (ro2 + ri2)
            self.B = (self.p_i - self.p_o) * ri2 * ro2 / (ro2 - ri2) + self.c_r * ri2 * ro2

    def sr(self, r):
        r = np.asarray(r, float)
        return self.A - (self.B / r ** 2 if self.B else 0.0) - self.c_r * r ** 2

    def st(self, r):
        r = np.asarray(r, float)
        return self.A + (self.B / r ** 2 if self.B else 0.0) - self.c_t * r ** 2


def von_mises(s1, s2, s3):
    return np.sqrt(0.5 * ((s1 - s2) ** 2 + (s2 - s3) ** 2 + (s3 - s1) ** 2))


# ------------------------------------------------------------------------------------------------ cylinder

def cylinder(r_i, r_o, p_i, p_o, E, nu, ends="closed", alpha=0.0, dT=0.0, axial_force=0.0):
    """Thick cylinder (Lame): sigma_r, sigma_theta and sigma_z with u_r for the end condition `ends`."""
    a = Annulus(r_i, r_o, p_i, p_o, 0.0, nu)
    area = math.pi * (r_o ** 2 - r_i ** 2)
    if ends == "open":
        sz, eps_z = axial_force / area, None
    elif ends == "closed":
        sz, eps_z = (p_i * math.pi * r_i ** 2 - p_o * math.pi * r_o ** 2 + axial_force) / area, None
    else:                                                     # eps_z = 0: sigma_z = nu (sr + st) - E alpha dT = 2 nu A - E a dT
        sz, eps_z = 2 * nu * a.A - E * alpha * dT, 0.0

    def u(r):
        r = np.asarray(r, float)
        return r * ((a.st(r) - nu * (a.sr(r) + sz)) / E + alpha * dT)

    eps = (sz - 2 * nu * a.A) / E + alpha * dT if eps_z is None else 0.0
    return a, sz, u, eps


@dataclass
class FitPart:
    E: float = field(unit="MPa", min=0.0)
    nu: float = field(0.3, min=0.0, max=0.5)
    alpha: float = field(0.0, unit="1/K")
    rho: float = field(7.85e-9, unit="t/mm^3", min=0.0, help="density (loss speed)")
    Re: float | None = field(None, unit="MPa", min=0.0, help="yield strength for the von Mises row")


def fit_compliance(D_F, D_i, D_a, shaft: FitPart, hub: FitPart) -> float:
    """Radial-displacement compliance: (u_hub(r_F) - u_shaft(r_F)) per unit contact pressure [mm/MPa], plane stress."""
    Qa, Qi = D_F / D_a, D_i / D_F
    return D_F / 2 * ((1 + Qa ** 2) / (1 - Qa ** 2) + hub.nu) / hub.E + D_F / 2 * ((1 + Qi ** 2) / (1 - Qi ** 2) - shaft.nu) / shaft.E


def rotation_growth(r_in: float, r_out: float, at: float, part: FitPart, omega: float) -> float:
    """Free radial growth u_r(at) of a rotating plane-stress ring (no edge pressure)."""
    a = Annulus(r_in, r_out, 0.0, 0.0, part.rho * omega ** 2, part.nu)
    return float(at * (a.st(at) - part.nu * a.sr(at)) / part.E)


def fit_growth(D_F, D_i, D_a, shaft: FitPart, hub: FitPart, omega: float) -> float:
    """Free radial growth of the hub bore minus that of the shaft surface at the joint, rotating at omega."""
    return rotation_growth(D_F / 2, D_a / 2, D_F / 2, hub, omega) - rotation_growth(D_i / 2, D_F / 2, D_F / 2, shaft, omega)


def loss_speed(D_F, D_i, D_a, U, shaft: FitPart, hub: FitPart) -> float:
    """omega [rad/s] at which the differential growth of hub bore and shaft surface takes up the radial interference U/2."""
    du = fit_growth(D_F, D_i, D_a, shaft, hub, 1.0)
    if U <= 0:
        return 0.0
    return math.sqrt(U / 2 / du) if du > 0 else math.inf


@calculator("press_fit", "Interference fit (Lame, DIN 7190-1 style)")
class PressFitCalc:
    """Cylindrical interference fit of a shaft (solid or hollow) in a hub of the same length: contact pressure from Lame,
    smoothing of the roughness, change with temperature, transmissible axial force and torque with mu, shaft and hub
    stresses, the press-in force, the joining temperature of a shrink fit and the speed at which rotation releases the
    fit."""
    D_F: float = field(unit="mm", min=0.0, help="joint diameter")
    D_a: float = field(unit="mm", min=0.0, help="outer diameter of the hub")
    L: float = field(unit="mm", min=0.0, help="length of the joint")
    U_max: float = field(unit="mm", min=0.0, help="largest diametral interference (from the tolerances)")
    shaft: FitPart
    hub: FitPart
    U_min: float | None = field(None, unit="mm", min=0.0, help="smallest diametral interference (None = U_max)")
    D_i: float = field(0.0, unit="mm", min=0.0, help="bore of a hollow shaft (0 = solid)")
    Rz_shaft: float = field(0.0, unit="mm", min=0.0, help="mean roughness depth of the shaft (smoothing)")
    Rz_hub: float = field(0.0, unit="mm", min=0.0, help="mean roughness depth of the hub bore")
    mu: float = field(0.15, min=0.0, help="friction coefficient in the joint (slip)")
    T_ref: float = field(20.0, unit="degC", help="temperature at which U is given")
    T_shaft: float | None = field(None, unit="degC", help="operating temperature of the shaft (None = T_ref)")
    T_hub: float | None = field(None, unit="degC", help="operating temperature of the hub (None = T_shaft)")
    F_ax: float = field(0.0, unit="N", help="axial force to transmit")
    torque: float = field(0.0, unit="N mm", help="torque to transmit")
    speed_rpm: float = field(0.0, unit="1/min", min=0.0, help="operating speed (reduces the pressure)")
    joining_clearance: float | None = field(None, unit="mm", min=0.0, help="clearance for the shrink fit (None = 0.001 D_F)")
    mu_press: float | None = field(None, min=0.0, help="friction coefficient of pressing in (None = mu)")

    def run(self) -> dict:
        DF, Da, Di = self.D_F, self.D_a, self.D_i
        if not 0 <= Di < DF < Da:
            raise SchemaError(f"diameters: need 0 <= D_i < D_F < D_a, got {Di}, {DF}, {Da}")
        U_min = self.U_max if self.U_min is None else self.U_min
        if U_min > self.U_max:
            raise SchemaError("U_min > U_max")
        sh, hb, warns = self.shaft, self.hub, []
        smooth = 0.8 * (self.Rz_shaft + self.Rz_hub)
        T_s = self.T_ref if self.T_shaft is None else self.T_shaft
        T_h = T_s if self.T_hub is None else self.T_hub
        dU_th = DF * (sh.alpha * (T_s - self.T_ref) - hb.alpha * (T_h - self.T_ref))
        C = fit_compliance(DF, Di, Da, sh, hb)
        omega = self.speed_rpm * 2 * math.pi / 60
        du_rot = fit_growth(DF, Di, Da, sh, hb, omega) if omega else 0.0
        states = {}
        for name, U, dth, rot in (("assembly_min", U_min, 0.0, 0.0), ("assembly_max", self.U_max, 0.0, 0.0),
                                  ("operation_min", U_min, dU_th, du_rot), ("operation_max", self.U_max, dU_th, du_rot)):
            U_eff = U - smooth + dth - 2 * rot
            p = max(U_eff, 0.0) / 2 / C
            states[name] = {"U_eff": U_eff, "p": p, **self._stresses(p)}
        p_min = min(states["assembly_min"]["p"], states["operation_min"]["p"])
        F_t = self.mu * p_min * math.pi * DF * self.L
        T_t = F_t * DF / 2
        demand = math.hypot(self.F_ax, 2 * self.torque / DF)
        rows = [Row("slip", "sqrt(F_ax^2 + (2 T / D_F)^2) <= mu p_min pi D_F L", demand, F_t, "N").to_dict()]
        worst = max(states.values(), key=lambda s: s["p"])
        if hb.Re:
            rows.append(Row("hub_yield", "hub sigma_vM at the bore <= Re", worst["hub_vm"], hb.Re, "MPa").to_dict())
        if sh.Re:
            rows.append(Row("shaft_yield", "shaft sigma_vM,max <= Re", worst["shaft_vm"], sh.Re, "MPa").to_dict())
        s_j = 0.001 * DF if self.joining_clearance is None else self.joining_clearance
        T_join = self.T_ref + (self.U_max + s_j) / (hb.alpha * DF) if hb.alpha > 0 else None
        if T_join is None:
            warns.append("hub alpha = 0: no joining temperature")
        res = {"states": states, "p_min": p_min, "p_max": worst["p"], "F_axial_transmissible": F_t,
               "torque_transmissible": T_t, "smoothing": smooth, "dU_thermal": dU_th, "compliance": C,
               "T_joining_hub": T_join, "joining_clearance": s_j,
               "F_press_in_max": (self.mu if self.mu_press is None else self.mu_press) * states["assembly_max"]["p"] * math.pi * DF * self.L,
               "loss_speed_rpm": loss_speed(DF, Di, Da, U_min - smooth + dU_th, sh, hb) * 60 / (2 * math.pi)}
        if states["operation_min"]["U_eff"] <= 0:
            warns.append("the smallest effective interference is not positive in operation: the fit is loose")
        if self.L / DF > 1.5:
            warns.append("L / D_F > 1.5: the pressure is not uniform along the joint (DIN 7190-1 recommends L / D_F <= 1.5)")
        if omega:
            warns.append("rotation: the pressure includes the differential free growth of the rotating shaft and hub; "
                         "the stresses of the rotation itself are not added")
        # independent checks: radial gap closed by the Lame displacements of the two bodies; equal materials closed form
        p = states["assembly_max"]["p"]
        u_hub = float(cylinder(DF / 2, Da / 2, p, 0.0, hb.E, hb.nu, "open")[2](DF / 2))
        if Di > 0:
            u_sh = float(cylinder(Di / 2, DF / 2, 0.0, p, sh.E, sh.nu, "open")[2](DF / 2))
        else:
            u_sh = -p * (1 - sh.nu) * DF / 2 / sh.E
        checks = [check_item("(u_hub - u_shaft) / (U_eff / 2) - 1 (Lame displacements)",
                             (u_hub - u_sh) / (max(states["assembly_max"]["U_eff"], 1e-30) / 2) - 1 if p > 0 else 0.0, 1e-10)]
        if Di == 0 and sh.E == hb.E and sh.nu == hb.nu and p > 0:
            Qa = DF / Da
            checks.append(check_item("p / (E U_eff (1 - Q_a^2) / (2 D_F)) - 1 (equal materials, solid shaft)",
                                     p / (hb.E * states["assembly_max"]["U_eff"] * (1 - Qa ** 2) / (2 * DF)) - 1, 1e-12))
        if sh.alpha == hb.alpha and T_s == T_h:
            checks.append(check_item("dU_thermal / (D_F alpha dT) (equal alpha and temperature: no change)",
                                     dU_th / max(DF * max(sh.alpha, 1e-30), 1e-30), 1e-9))
        units = {"p*": "MPa", "U*": "mm", "F_*": "N", "torque_*": "N mm", "*_vm": "MPa", "sigma_*": "MPa", "dU_thermal": "mm",
                 "smoothing": "mm", "compliance": "mm/MPa", "T_joining_hub": "degC", "loss_speed_rpm": "1/min"}
        return {"results": res, "units": units,
                "method": ["p = U_eff / (D_F [((1 + Q_a^2) / (1 - Q_a^2) + nu_a) / E_a + ((1 + Q_i^2) / (1 - Q_i^2) - nu_i) / E_i]), "
                           "Q_a = D_F / D_a, Q_i = D_i / D_F (Lame, plane stress, open ends)",
                           "U_eff = U - 0.8 (Rz_shaft + Rz_hub) + D_F (alpha_i dT_i - alpha_a dT_a) - 2 du_rotation",
                           "F = mu p pi D_F L, T = F D_F / 2", "F_press_in_max = mu_press p_max pi D_F L (pressing in)",
                           "T_joining = T_ref + (U_max + s) / (alpha_a D_F)",
                           "loss speed: free rotation growth of hub bore minus shaft = U_eff / 2"],
                "validity": {"theory": "linear elastic, plane stress, hub and shaft of the same length, uniform pressure; "
                                       "no edge peaks at the hub ends", "smoothing": "0.8 (Rz_i + Rz_a) (not verified)"},
                "warnings": warns, "checks": rows, "self_check": checks}

    def _stresses(self, p: float) -> dict:
        DF, Da, Di = self.D_F, self.D_a, self.D_i
        Qa, Qi = DF / Da, Di / DF
        hub_t = p * (1 + Qa ** 2) / (1 - Qa ** 2)
        hub_vm = float(von_mises(-p, hub_t, 0.0))
        if Di > 0:
            sh_t_out = -p * (1 + Qi ** 2) / (1 - Qi ** 2)
            sh_t_in = -2 * p / (1 - Qi ** 2)
            sh_vm = max(float(von_mises(-p, sh_t_out, 0.0)), abs(sh_t_in))
        else:
            sh_t_out = sh_t_in = -p
            sh_vm = p
        return {"hub_sigma_theta_bore": hub_t, "hub_sigma_theta_outer": 2 * p * Qa ** 2 / (1 - Qa ** 2), "hub_vm": hub_vm,
                "shaft_sigma_theta_surface": sh_t_out, "shaft_sigma_theta_bore": sh_t_in, "shaft_vm": sh_vm}

