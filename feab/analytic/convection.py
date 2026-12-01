"""Convection film coefficient h [W/(m^2 K)] of standard cases from Nusselt correlations (Incropera, Fundamentals of Heat
and Mass Transfer): the input of the `convection` boundary condition of the heat analyses.

Fluid: air at 1 atm from Incropera Table A.4 (linear in T between 250 and 500 K), or the properties k, nu, Pr (and beta
for natural convection, ideal gas 1 / T_film without it). Properties at the film temperature (T_surface + T_fluid) / 2.
- flat plate, forced (mean over L): laminar Nu = 0.664 Re^1/2 Pr^1/3 (Re < 5e5), mixed Nu = (0.037 Re^4/5 - 871) Pr^1/3;
- cylinder in cross flow (Churchill-Bernstein): Nu = 0.3 + 0.62 Re^1/2 Pr^1/3 / (1 + (0.4 / Pr)^2/3)^1/4
  (1 + (Re / 282000)^5/8)^4/5;
- pipe inside, fully developed: laminar Nu = 3.66 (constant wall temperature), turbulent Dittus-Boelter Nu = 0.023 Re^4/5
  Pr^n (n = 0.4 heating the fluid, 0.3 cooling);
- vertical plate, natural (Churchill-Chu): Nu = (0.825 + 0.387 Ra^1/6 / (1 + (0.492 / Pr)^9/16)^8/27)^2;
- horizontal cylinder, natural (Churchill-Chu): Nu = (0.60 + 0.387 Ra^1/6 / (1 + (0.559 / Pr)^9/16)^8/27)^2.
h = Nu k / L_char (L = plate length or height, D = diameter).
"""
from __future__ import annotations


import numpy as np

from feab.analytic.checks import check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield

G_SI = 9.81
# Incropera Table A.4, air at 1 atm: T [K], nu [1e-6 m^2/s], k [W/(m K)], Pr
AIR = np.array([[250.0, 11.44, 0.0223, 0.720], [300.0, 15.89, 0.0263, 0.707], [350.0, 20.92, 0.0300, 0.700],
                [400.0, 26.41, 0.0338, 0.690], [450.0, 32.39, 0.0373, 0.686], [500.0, 38.79, 0.0407, 0.684]])
CASES = ("plate_forced", "cylinder_crossflow", "pipe_inside", "vertical_plate_natural", "horizontal_cylinder_natural")


def air(T_c: float) -> dict:
    """nu [m^2/s], k [W/(m K)], Pr of air at T [degC] (Table A.4, 250 ... 500 K)."""
    T = T_c + 273.15
    if not AIR[0, 0] <= T <= AIR[-1, 0]:
        raise SchemaError(f"air: the film temperature {T_c:.1f} degC is outside -23 ... 227 degC (Table A.4); give the properties")
    return {"nu": float(np.interp(T, AIR[:, 0], AIR[:, 1])) * 1e-6, "k": float(np.interp(T, AIR[:, 0], AIR[:, 2])),
            "Pr": float(np.interp(T, AIR[:, 0], AIR[:, 3]))}


def nusselt(case: str, Re: float, Ra: float, Pr: float, heating: bool = True) -> tuple[float, str]:
    """(Nu, the correlation used)."""
    if case == "plate_forced":
        if Re < 5e5:
            return 0.664 * Re ** 0.5 * Pr ** (1 / 3), "laminar plate 0.664 Re^1/2 Pr^1/3"
        return (0.037 * Re ** 0.8 - 871) * Pr ** (1 / 3), "mixed plate (0.037 Re^4/5 - 871) Pr^1/3"
    if case == "cylinder_crossflow":
        return (0.3 + 0.62 * Re ** 0.5 * Pr ** (1 / 3) / (1 + (0.4 / Pr) ** (2 / 3)) ** 0.25
                * (1 + (Re / 282000) ** 0.625) ** 0.8), "Churchill-Bernstein"
    if case == "pipe_inside":
        if Re < 2300:
            return 3.66, "laminar, constant wall temperature 3.66"
        return 0.023 * Re ** 0.8 * Pr ** (0.4 if heating else 0.3), "Dittus-Boelter"
    if case == "vertical_plate_natural":
        return (0.825 + 0.387 * Ra ** (1 / 6) / (1 + (0.492 / Pr) ** (9 / 16)) ** (8 / 27)) ** 2, "Churchill-Chu vertical plate"
    return (0.60 + 0.387 * Ra ** (1 / 6) / (1 + (0.559 / Pr) ** (9 / 16)) ** (8 / 27)) ** 2, "Churchill-Chu horizontal cylinder"


@calculator("convection", "Convection film coefficient (Nusselt correlations)")
class ConvectionCalc:
    """Film coefficient h of a flat plate or a cylinder in a flow, a pipe inside, a vertical plate or a horizontal cylinder
    in still fluid, for the `convection` condition of the heat analyses; air from a table or the fluid properties."""
    case: str = sfield(choices=CASES)
    L: float = sfield(unit="mm", min=0.0, help="plate length along the flow / plate height / diameter")
    T_surface: float = sfield(unit="degC", help="surface temperature")
    T_fluid: float = sfield(20.0, unit="degC", help="fluid temperature (far field / bulk)")
    velocity: float = sfield(0.0, unit="m/s", min=0.0, help="forced cases: flow velocity (pipe: mean velocity)")
    fluid: str = sfield("air", choices=("air", "custom"), help="air at 1 atm (Table A.4) or the properties below")
    k: float | None = sfield(None, unit="W/(m K)", min=0.0, help="custom: conductivity")
    nu: float | None = sfield(None, unit="m^2/s", min=0.0, help="custom: kinematic viscosity")
    Pr: float | None = sfield(None, min=0.0, help="custom: Prandtl number")
    beta: float | None = sfield(None, unit="1/K", min=0.0, help="natural: expansion coefficient (None = 1 / T_film, ideal gas)")

    def run(self) -> dict:
        Tf = 0.5 * (self.T_surface + self.T_fluid)
        if self.fluid == "air":
            props = air(Tf)
        else:
            if None in (self.k, self.nu, self.Pr):
                raise SchemaError("custom fluid: give k, nu and Pr")
            props = {"k": self.k, "nu": self.nu, "Pr": self.Pr}
        Lm = self.L * 1e-3
        natural = self.case.endswith("natural")
        Re = Ra = 0.0
        if natural:
            beta = self.beta if self.beta is not None else 1 / (Tf + 273.15)
            alpha_th = props["nu"] / props["Pr"]
            Ra = G_SI * beta * abs(self.T_surface - self.T_fluid) * Lm ** 3 / (props["nu"] * alpha_th)
        else:
            if not self.velocity > 0:
                raise SchemaError(f"{self.case}: give the flow velocity")
            Re = self.velocity * Lm / props["nu"]
        Nu, corr = nusselt(self.case, Re, Ra, props["Pr"], heating=self.T_surface > self.T_fluid)
        h = Nu * props["k"] / Lm
        warns = []
        if self.case == "plate_forced" and Re >= 1e7:
            warns.append("Re >= 1e7: beyond the range of the mixed plate correlation")
        if self.case == "pipe_inside" and 2300 <= Re < 1e4:
            warns.append("2300 <= Re < 1e4: transition; Dittus-Boelter is for Re >= 1e4 (Gnielinski is better there)")
        if natural and Ra > 1e12:
            warns.append("Ra > 1e12: beyond the range of the Churchill-Chu correlation")
        res = {"h": h, "Nu": Nu, "Re": Re, "Ra": Ra, "Pr": props["Pr"], "k_fluid": props["k"], "nu_fluid": props["nu"],
               "T_film": Tf, "heat_flux": h * (self.T_surface - self.T_fluid)}
        checks = [check_item("h L / k / Nu - 1", h * Lm / props["k"] / Nu - 1, 1e-12)]
        return {"results": res, "units": {"h": "W/(m^2 K)", "Nu": "-", "Re": "-", "Ra": "-", "Pr": "-", "k_fluid": "W/(m K)",
                                          "nu_fluid": "m^2/s", "T_film": "degC", "heat_flux": "W/m^2"},
                "method": [f"{corr}", "h = Nu k / L", "properties at the film temperature"],
                "validity": {"theory": "empirical correlations, mean coefficient over the surface; radiation not included"},
                "warnings": warns, "self_check": checks}
