"""Impact of a falling mass on an elastic target (energy method): linear spring, beam (stiffness at the impact point) or a
Hertz sphere-on-flat contact. Peak deflection, peak force, dynamic factor and contact duration. Target mass neglected.
Units mm, N, t, s (g = 9810 mm/s^2).

Linear target with gravity: delta_st = m g / k, delta_max = delta_st (1 + sqrt(1 + 2 h / delta_st)) (Timoshenko & Gere;
Roark ch. 16), contact time t = (pi + 2 arcsin(delta_st / A)) / omega, A = sqrt(delta_st^2 + (v0 / omega)^2).
Hertz (Johnson, Contact Mechanics, sec. 11.4): delta_max = (15 m v^2 / (16 E* sqrt(R)))^(2/5),
F_max = 4/3 E* sqrt(R) delta_max^1.5, t_c = 2.94 delta_max / v.
"""
from __future__ import annotations

import math

import numpy as np

from feab.analytic.checks import check_item
from feab.analytic.contact import e_star
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield
from feab.model.units import G as G_ACC

BEAMS = {"simply_supported_centre": (48.0, 0.25), "cantilever_tip": (3.0, 1.0), "fixed_fixed_centre": (192.0, 0.125)}


def linear_impact(m: float, k: float, h: float, gravity: bool = True, v0: float | None = None) -> dict:
    v = math.sqrt(2 * G_ACC * h) if v0 is None else v0
    w = math.sqrt(k / m)
    if gravity:
        dst = m * G_ACC / k
        hh = v * v / (2 * G_ACC)
        dmax = dst * (1 + math.sqrt(1 + 2 * hh / dst))
        A = math.sqrt(dst * dst + (v / w) ** 2)
        t = (math.pi + 2 * math.asin(dst / A)) / w
        return {"delta_st": dst, "delta_max": dmax, "F_max": k * dmax, "dynamic_factor": dmax / dst, "t_contact": t,
                "v0": v, "omega": w}
    dmax = v / w
    return {"delta_max": dmax, "F_max": k * dmax, "t_contact": math.pi / w, "v0": v, "omega": w}


def hertz_time_constant() -> float:
    """2 int_0^1 dx / sqrt(1 - x^2.5) by Gauss-Legendre after x = 1 - u^2 (regular integrand)."""
    u, wu = np.polynomial.legendre.leggauss(200)
    u = 0.5 * (u + 1)
    return float(2 * np.sum(0.5 * wu * 2 * u / np.sqrt(1 - (1 - u * u) ** 2.5)))


UNITS = {"delta_st": "mm", "delta_max": "mm", "F_max": "N", "F_static": "N", "dynamic_factor": "-", "t_contact": "s",
         "v0": "mm/s", "omega": "rad/s", "k": "N/mm", "M_max": "N mm", "sigma_max": "MPa", "E_star": "MPa",
         "a_max": "mm", "p_max": "MPa", "energy": "N mm"}


@calculator("impact", "Impact of a falling mass (energy method)")
class ImpactCalc:
    """Mass falling from a height (or hitting with a speed) on a linear spring, a beam (simply supported centre,
    cantilever tip, fixed-fixed centre) or a flat surface through a Hertz sphere: peak deflection, peak force, dynamic
    factor 1 + sqrt(1 + 2h/delta_st), contact duration. The mass of the target is neglected."""
    target: str = sfield(choices=("spring", "beam", "hertz"))
    m: float = sfield(unit="t", min=0.0, help="falling mass")
    h: float = sfield(0.0, unit="mm", min=0.0, help="drop height (from first contact)")
    v0: float | None = sfield(None, unit="mm/s", min=0.0, help="impact speed instead of h")
    gravity: bool = sfield(True, help="gravity acts during the contact (vertical drop); hertz: always neglected")
    k: float | None = sfield(None, unit="N/mm", min=0.0, help="spring: stiffness")
    support: str = sfield("simply_supported_centre", choices=tuple(BEAMS))
    E: float | None = sfield(None, unit="MPa", min=0.0, help="beam / hertz: Young's modulus (hertz: body 1)")
    I: float | None = sfield(None, unit="mm^4", min=0.0, help="beam: second moment of area")
    L: float | None = sfield(None, unit="mm", min=0.0, help="beam: span")
    W: float | None = sfield(None, unit="mm^3", min=0.0, help="beam: section modulus (for the stress)")
    R: float | None = sfield(None, unit="mm", min=0.0, help="hertz: sphere radius")
    nu: float = sfield(0.3, min=-1.0, max=0.5)
    E2: float | None = sfield(None, unit="MPa", min=0.0, help="hertz: modulus of the flat (empty = E)")
    nu2: float | None = sfield(None, min=-1.0, max=0.5)

    def run(self) -> dict:
        warns, items, method = ["the mass of the target and energy losses are neglected (conservative peak)"], [], []
        if self.target == "hertz":
            return self._hertz(warns, items)
        if self.target == "spring":
            if self.k is None:
                raise SchemaError("spring: give k")
            k = self.k
        else:
            if None in (self.E, self.I, self.L):
                raise SchemaError("beam: give E, I and L")
            c, _ = BEAMS[self.support]
            k = c * self.E * self.I / self.L ** 3
            method.append(f"beam stiffness k = {c:g} E I / L^3 ({self.support})")
        r = linear_impact(self.m, k, self.h, self.gravity, self.v0)
        r["k"] = k
        r["energy"] = 0.5 * self.m * r["v0"] ** 2
        if self.gravity:
            r["F_static"] = self.m * G_ACC
            r0 = linear_impact(self.m, k, 0.0, True, 0.0)
            items.append(check_item("h = 0: dynamic factor - 2", r0["dynamic_factor"] - 2, 1e-12))
            items.append(check_item("energy: (k delta_max^2 / 2) / (m g (h + delta_max) ) - 1 with h = v0^2 / 2g",
                                    0.5 * k * r["delta_max"] ** 2 / (self.m * G_ACC * (r["v0"] ** 2 / (2 * G_ACC) + r["delta_max"])) - 1, 1e-12))
            method += ["delta_st = m g / k, delta_max = delta_st (1 + sqrt(1 + 2 h / delta_st)), F_max = k delta_max",
                       "contact time (pi + 2 arcsin(delta_st / A)) / omega, A = sqrt(delta_st^2 + (v0/omega)^2)"]
        else:
            items.append(check_item("energy: (k delta_max^2 / 2) / (m v0^2 / 2) - 1",
                                    0.5 * k * r["delta_max"] ** 2 / r["energy"] - 1 if r["energy"] else 0.0, 1e-12))
            method += ["delta_max = v0 sqrt(m / k), contact time pi sqrt(m / k)"]
        if self.target == "beam":
            _, cm = BEAMS[self.support]
            r["M_max"] = cm * r["F_max"] * self.L
            if self.W is not None:
                r["sigma_max"] = r["M_max"] / self.W
            method.append("M_max = F_max L x (1/4, 1, 1/8) as for a static force at the impact point")
            warns.append("beam: the first mode alone (static deflection shape); a heavy beam against a light mass gives less")
        return {"results": r, "units": UNITS, "method": method, "validity": {"theory": "energy method, elastic target"},
                "warnings": warns, "self_check": items}

    def _hertz(self, warns, items):
        if self.E is None or self.R is None:
            raise SchemaError("hertz: give E and R")
        Es = e_star(self.E, self.nu, self.E if self.E2 is None else self.E2, self.nu if self.nu2 is None else self.nu2)
        v = math.sqrt(2 * G_ACC * self.h) if self.v0 is None else self.v0
        if v <= 0:
            raise SchemaError("hertz: the impact speed must be > 0")
        dm = (15 * self.m * v * v / (16 * Es * math.sqrt(self.R))) ** 0.4
        Fm = 4 / 3 * Es * math.sqrt(self.R) * dm ** 1.5
        cT = hertz_time_constant()
        a = math.sqrt(self.R * dm)
        r = {"v0": v, "E_star": Es, "delta_max": dm, "F_max": Fm, "t_contact": cT * dm / v, "a_max": a,
             "p_max": 3 * Fm / (2 * math.pi * a * a), "energy": 0.5 * self.m * v * v}
        items.append(check_item("energy: 8/15 E* sqrt(R) delta_max^2.5 / (m v^2 / 2) - 1",
                                8 / 15 * Es * math.sqrt(self.R) * dm ** 2.5 / r["energy"] - 1, 1e-12))
        items.append(check_item("time constant 2 int dx / sqrt(1 - x^2.5) / 2.9432 - 1", cT / 2.9432 - 1, 1e-4))
        warns.append("hertz: gravity during the contact is neglected; quasi-static (the contact time must be long against "
                     "the elastic wave transit time), no plasticity - check p_max against the material")
        return {"results": r, "units": UNITS,
                "method": ["delta_max = (15 m v^2 / (16 E* sqrt(R)))^(2/5), F_max = 4/3 E* sqrt(R) delta_max^1.5",
                           "t_c = 2 delta_max / v int_0^1 dx / sqrt(1 - x^(5/2)) = 2.94 delta_max / v (Johnson sec. 11.4)"],
                "validity": {"theory": "quasi-static Hertz impact of a sphere on a flat half-space"}, "warnings": warns,
                "self_check": items}
