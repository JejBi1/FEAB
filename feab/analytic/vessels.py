"""Axisymmetric elastic solutions of thick cylinders, spheres and discs (Lame) and their calculators:
pressure_cylinder, press_fit, rotating_disc.

Core: `Annulus` = the plane solution sigma_r = A - B / r^2 - c_r w r^2, sigma_theta = A + B / r^2 - c_t w r^2 of a ring
r_i <= r <= r_o under the edge pressures p_i, p_o and the body force rho omega^2 r (w = rho omega^2,
c_r = (3 + nu) / 8, c_t = (1 + 3 nu) / 8). The same constants A, B serve the cylinder (any axial condition) and the
rotating disc (plane stress). Signs: tension > 0, pressures > 0 compress the surface they act on, u_r > 0 outwards.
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


def _gauss(f, a: float, b: float, n: int = 64) -> float:
    """Gauss-Legendre integral of f on [a, b] (independent of the closed forms it checks)."""
    x, w = np.polynomial.legendre.leggauss(n)
    r = 0.5 * (b - a) * x + 0.5 * (a + b)
    return float(0.5 * (b - a) * np.dot(w, f(r)))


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


# ------------------------------------------------------------------------------------------------ cylinder and sphere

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


def sphere(r_i, r_o, p_i, p_o, E, nu, alpha=0.0, dT=0.0):
    """Thick sphere: sigma_r = C - D / r^3, sigma_t = C + D / (2 r^3)."""
    if not 0 < r_i < r_o:
        raise SchemaError(f"radii: need 0 < r_i < r_o, got {r_i}, {r_o}")
    k = r_o ** 3 - r_i ** 3
    C = (p_i * r_i ** 3 - p_o * r_o ** 3) / k
    D = (p_i - p_o) * r_i ** 3 * r_o ** 3 / k

    def sr(r):
        return C - D / np.asarray(r, float) ** 3

    def st(r):
        return C + D / (2 * np.asarray(r, float) ** 3)

    def u(r):
        r = np.asarray(r, float)
        return r * (((1 - nu) * st(r) - nu * sr(r)) / E + alpha * dT)

    return sr, st, u


@calculator("pressure_cylinder", "Pressure vessel: thick cylinder or sphere (Lame)")
class PressureCylinderCalc:
    """Thick-walled cylinder or sphere under internal and external pressure (Lame): sigma_r, sigma_theta, sigma_z(r),
    u_r, von Mises, Tresca and the thin-wall values; open or closed ends or plane strain; optional uniform dT."""
    r_i: float = field(unit="mm", min=0.0, help="inner radius")
    r_o: float = field(unit="mm", min=0.0, help="outer radius")
    E: float = field(unit="MPa", min=0.0)
    nu: float = field(0.3, min=0.0, max=0.5)
    p_i: float = field(0.0, unit="MPa", help="internal pressure")
    p_o: float = field(0.0, unit="MPa", help="external pressure")
    shape: str = field("cylinder", choices=("cylinder", "sphere"))
    ends: str = field("closed", choices=ENDS, help="cylinder: open (sigma_z = F/A), closed (end caps carry the pressure), "
                                                   "plane_strain (eps_z = 0)")
    axial_force: float = field(0.0, unit="N", help="extra axial force on the cylinder (open / closed)")
    alpha: float = field(0.0, unit="1/K")
    dT: float = field(0.0, unit="K", help="uniform temperature change (stress only with plane_strain)")
    Re: float | None = field(None, unit="MPa", min=0.0, help="yield strength for the von Mises row")
    points: int = field(41, min=2, help="radii in the returned profile")

    def run(self) -> dict:
        if not 0 < self.r_i < self.r_o:
            raise SchemaError(f"radii: need 0 < r_i < r_o, got r_i = {self.r_i}, r_o = {self.r_o}")
        ri, ro, t = self.r_i, self.r_o, self.r_o - self.r_i
        r = np.linspace(ri, ro, max(self.points, 2))
        warns, checks = [], []
        if self.shape == "cylinder":
            a, sz, u, eps_z = cylinder(ri, ro, self.p_i, self.p_o, self.E, self.nu, self.ends, self.alpha, self.dT,
                                       self.axial_force)
            sr, st = a.sr, a.st
            szf = (lambda x: np.full_like(np.asarray(x, float), sz))
            thin = {"sigma_theta_thin": (self.p_i - self.p_o) * (ri + ro) / 2 / t,
                    "sigma_z_thin": (self.p_i - self.p_o) * (ri + ro) / 4 / t if self.ends == "closed" else None}
            checks.append(check_item("int sigma_theta dr - (p_i r_i - p_o r_o) (half-cylinder equilibrium)",
                                     (_gauss(st, ri, ro) - (self.p_i * ri - self.p_o * ro)) / max(abs(self.p_i) * ri + abs(self.p_o) * ro, 1e-30), 1e-10))
            if self.ends == "closed":
                Fz = _gauss(lambda x: szf(x) * 2 * np.pi * x, ri, ro)
                checks.append(check_item("int sigma_z 2 pi r dr - end-cap force",
                                         (Fz - (self.p_i * math.pi * ri ** 2 - self.p_o * math.pi * ro ** 2 + self.axial_force))
                                         / max(abs(self.p_i) * ri ** 2 + abs(self.p_o) * ro ** 2, 1e-30) / math.pi, 1e-10))
            # compatibility eps_r = d(r eps_theta)/dr = du/dr, checked by central differences
            h = 1e-4 * t
            rr = np.linspace(ri + 2 * h, ro - 2 * h, 7)
            eps_r = (sr(rr) - self.nu * (st(rr) + szf(rr))) / self.E + self.alpha * self.dT
            dudr = (u(rr + h) - u(rr - h)) / (2 * h)
            checks.append(check_item("compatibility max|du/dr - eps_r| / max|eps_r|", float(np.abs(dudr - eps_r).max()
                                     / max(np.abs(eps_r).max(), 1e-30)), 1e-6))
            res = {"sigma_r": sr(r), "sigma_theta": st(r), "sigma_z": szf(r), "eps_z": eps_z}
        else:
            sr, st, u = sphere(ri, ro, self.p_i, self.p_o, self.E, self.nu, self.alpha, self.dT)
            szf = st
            thin = {"sigma_theta_thin": (self.p_i - self.p_o) * (ri + ro) / 4 / t}
            checks.append(check_item("int sigma_theta 2 pi r dr - (p_i pi r_i^2 - p_o pi r_o^2) (half-sphere equilibrium)",
                                     (_gauss(lambda x: st(x) * 2 * np.pi * x, ri, ro) - math.pi * (self.p_i * ri ** 2 - self.p_o * ro ** 2))
                                     / max(math.pi * (abs(self.p_i) * ri ** 2 + abs(self.p_o) * ro ** 2), 1e-30), 1e-10))
            res = {"sigma_r": sr(r), "sigma_theta": st(r), "sigma_phi": st(r)}
            if self.ends != "closed":
                warns.append("ends: not used for a sphere")
        for k_, (p, x) in {"p_i": (self.p_i, ri), "p_o": (self.p_o, ro)}.items():
            checks.append(check_item(f"sigma_r({k_[2]}) + {k_}", float(sr(x) + p), 1e-9 * max(abs(self.p_i), abs(self.p_o), 1.0)))
        vm = von_mises(sr(r), st(r), szf(r))
        tr = np.max(np.abs(np.stack([sr(r) - st(r), st(r) - szf(r), szf(r) - sr(r)])), axis=0)
        i = int(np.argmax(vm))
        res.update({"r": r, "u_r": u(r), "u_r_inner": float(u(ri)), "u_r_outer": float(u(ro)),
                    "sigma_theta_inner": float(st(ri)), "sigma_theta_outer": float(st(ro)), "sigma_vm": vm,
                    "sigma_vm_max": float(vm[i]), "r_vm_max": float(r[i]), "sigma_tresca_max": float(tr.max()),
                    "sigma_theta_mean": float(_gauss(st, ri, ro) / t), **thin})
        if t / ri < 0.1:
            warns.append("t / r_i < 0.1: thin wall, the thin-wall formulas agree within about 5 %")
        if self.dT and self.shape == "cylinder" and self.ends != "plane_strain":
            warns.append("uniform dT with free ends gives no stress; only u_r changes")
        rows = [Row("yield_vm", "sigma_vM,max <= Re", float(vm[i]), self.Re, "MPa").to_dict()] if self.Re else []
        method = ["Lame: sigma_r = A - B / r^2, sigma_theta = A + B / r^2, A = (p_i r_i^2 - p_o r_o^2) / (r_o^2 - r_i^2), "
                  "B = (p_i - p_o) r_i^2 r_o^2 / (r_o^2 - r_i^2)" if self.shape == "cylinder" else
                  "sphere: sigma_r = C - D / r^3, sigma_t = C + D / (2 r^3), C = (p_i r_i^3 - p_o r_o^3) / (r_o^3 - r_i^3), "
                  "D = (p_i - p_o) r_i^3 r_o^3 / (r_o^3 - r_i^3)", "u_r = r eps_theta from Hooke's law",
                  "thin wall with the mean radius: sigma_theta = dp r_m / t (cylinder), dp r_m / (2 t) (sphere)"]
        units = {**STRESS_UNITS, "r": "mm", "eps_z": "-"}
        return {"results": res, "units": units, "method": method,
                "validity": {"theory": "linear elastic, isotropic, axisymmetric; far from the end caps (Saint-Venant)"},
                "warnings": warns, "checks": rows, "self_check": checks}


# ------------------------------------------------------------------------------------------------ press fit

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
                         "the stresses of the rotation itself are not added (use rotating_disc)")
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


# ------------------------------------------------------------------------------------------------ rotating disc

@calculator("rotating_disc", "Rotating disc (solid or with a bore)")
class RotatingDiscCalc:
    """Thin disc of constant thickness rotating at omega (plane stress): sigma_r(r), sigma_theta(r), u_r, maxima and von
    Mises; optional pressure at the bore and at the rim; optional loss speed of an interference fit on a shaft."""
    r_o: float = field(unit="mm", min=0.0, help="outer radius")
    E: float = field(unit="MPa", min=0.0)
    rho: float = field(7.85e-9, unit="t/mm^3", min=0.0)
    nu: float = field(0.3, min=0.0, max=0.5)
    r_i: float = field(0.0, unit="mm", min=0.0, help="bore radius (0 = solid disc)")
    omega: float | None = field(None, unit="rad/s", min=0.0, help="angular speed (or give rpm)")
    rpm: float | None = field(None, unit="1/min", min=0.0)
    p_i: float = field(0.0, unit="MPa", help="pressure at the bore (for example from a fit)")
    p_o: float = field(0.0, unit="MPa", help="pressure at the rim (negative = rim tension from blades)")
    interference: float | None = field(None, unit="mm", min=0.0, help="diametral interference on a shaft (loss speed)")
    shaft_E: float | None = field(None, unit="MPa", min=0.0, help="shaft (None = the disc material)")
    shaft_nu: float | None = field(None, min=0.0, max=0.5)
    shaft_rho: float | None = field(None, unit="t/mm^3", min=0.0)
    shaft_bore: float = field(0.0, unit="mm", min=0.0, help="bore radius of a hollow shaft")
    Re: float | None = field(None, unit="MPa", min=0.0)
    points: int = field(41, min=2)

    def run(self) -> dict:
        if (self.omega is None) == (self.rpm is None):
            raise SchemaError("give exactly one of 'omega' or 'rpm'")
        om = self.omega if self.omega is not None else self.rpm * 2 * math.pi / 60
        w = self.rho * om ** 2
        a = Annulus(self.r_i, self.r_o, self.p_i, self.p_o, w, self.nu)
        r = np.linspace(self.r_i, self.r_o, self.points)
        sr, st = a.sr(r), a.st(r)
        u = r * (st - self.nu * sr) / self.E
        vm = von_mises(sr, st, 0.0)
        i, j, k = int(np.argmax(np.abs(st))), int(np.argmax(np.abs(sr))), int(np.argmax(vm))
        res = {"omega": om, "rpm": om * 60 / (2 * math.pi), "r": r, "sigma_r": sr, "sigma_theta": st, "u_r": u, "sigma_vm": vm,
               "sigma_theta_max": float(st[i]), "r_sigma_theta_max": float(r[i]), "sigma_r_max": float(sr[j]),
               "r_sigma_r_max": float(r[j]), "sigma_vm_max": float(vm[k]), "r_vm_max": float(r[k]),
               "u_r_inner": float(u[0]), "u_r_outer": float(u[-1])}
        if self.r_i > 0 and not (self.p_i or self.p_o):           # exact maximum of sigma_r at sqrt(r_i r_o)
            rm = math.sqrt(self.r_i * self.r_o)
            res["sigma_r_max"], res["r_sigma_r_max"] = float(a.sr(rm)), rm
        checks, warns = [], []
        scale = max(w * self.r_o ** 2, abs(self.p_i), abs(self.p_o), 1e-30)
        checks.append(check_item("sigma_r(r_o) + p_o", float(a.sr(self.r_o) + self.p_o) / scale, 1e-12))
        if self.r_i > 0:
            checks.append(check_item("sigma_r(r_i) + p_i", float(a.sr(self.r_i) + self.p_i) / scale, 1e-12))
        elif w > 0 and not self.p_o:
            c = (3 + self.nu) / 8 * w * self.r_o ** 2
            checks += [check_item("sigma_r(0) / ((3 + nu)/8 rho omega^2 r_o^2) - 1", float(a.sr(0.0)) / c - 1, 1e-12),
                       check_item("sigma_theta(0) / ((3 + nu)/8 rho omega^2 r_o^2) - 1", float(a.st(0.0)) / c - 1, 1e-12)]
        rr = np.linspace(self.r_i, self.r_o, 11)[1:-1]
        h = 1e-5 * rr
        eq = ((rr + h) * a.sr(rr + h) - (rr - h) * a.sr(rr - h)) / (2 * h) - a.st(rr) + w * rr ** 2
        checks.append(check_item("radial equilibrium max|d(r sigma_r)/dr - sigma_theta + rho omega^2 r^2| / scale",
                                 float(np.abs(eq).max() / scale), 1e-6))
        if self.interference is not None:
            if self.r_i <= 0:
                raise SchemaError("interference needs a disc with a bore (r_i > 0)")
            hub = FitPart(self.E, self.nu, 0.0, self.rho)
            sh = FitPart(self.shaft_E or self.E, self.nu if self.shaft_nu is None else self.shaft_nu, 0.0,
                         self.rho if self.shaft_rho is None else self.shaft_rho)
            D_F, D_i = 2 * self.r_i, 2 * self.shaft_bore
            om_lo = loss_speed(D_F, D_i, 2 * self.r_o, self.interference, sh, hub)
            C = fit_compliance(D_F, D_i, 2 * self.r_o, sh, hub)
            p0 = self.interference / 2 / C
            res.update({"fit_pressure_at_rest": p0, "loss_speed_rpm": om_lo * 60 / (2 * math.pi),
                        "fit_pressure_at_speed": max(p0 * (1 - (om / om_lo) ** 2), 0.0) if math.isfinite(om_lo) else p0})
            if self.p_i:
                warns.append("p_i is given as well as the interference: p_i is used for the stresses; "
                             "fit_pressure_at_speed is the pressure of the interference")
            if math.isfinite(om_lo) and om_lo:
                du = fit_growth(D_F, D_i, 2 * self.r_o, sh, hub, om_lo)
                checks.append(check_item("differential growth at the loss speed / (U / 2) - 1", du / (self.interference / 2) - 1, 1e-10))
        rows = [Row("yield_vm", "sigma_vM,max <= Re", res["sigma_vm_max"], self.Re, "MPa").to_dict()] if self.Re else []
        return {"results": res, "units": {**STRESS_UNITS, "omega": "rad/s", "rpm": "1/min", "loss_speed_rpm": "1/min",
                                          "fit_pressure_*": "MPa"},
                "method": ["sigma_r = A - B / r^2 - (3 + nu)/8 rho omega^2 r^2, sigma_theta = A + B / r^2 - (1 + 3 nu)/8 rho omega^2 r^2",
                           "A, B from sigma_r(r_i) = -p_i, sigma_r(r_o) = -p_o (B = 0 for a solid disc)",
                           "u_r = r (sigma_theta - nu sigma_r) / E", "loss speed: the free rotation growth of the bore minus "
                           "that of the shaft equals U / 2; p(omega) = p_0 (1 - omega^2 / omega_lo^2)"],
                "validity": {"theory": "linear elastic, plane stress (thin disc, constant thickness), no thermal gradient"},
                "warnings": warns, "checks": rows, "self_check": checks}
