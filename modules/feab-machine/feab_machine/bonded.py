"""Bonded lap joints: adhesive shear stress by Volkersen's shear-lag model (single and double lap, unequal adherends) and for
the single lap the Goland-Reissner bending moment factor k with an estimate of the peel stress. Units mm, N, MPa.

Volkersen (one bond line, force P per width): tau'' = lambda^2 tau, lambda^2 = (G_a / t_a) (1 / (E1 t1) + 1 / (E2 t2)),
tau'(0) = -(G_a / t_a) P / (E1 t1), tau'(L) = (G_a / t_a) P / (E2 t2). Equal adherends: tau_max / tau_avg = (lambda L/2) coth(lambda L/2).
Goland-Reissner (1944): k = cosh(u c) / (cosh(u c) + 2 sqrt(2) sinh(u c)), u = (1/t) sqrt(3 (1 - nu^2) sigma / (2 E)), c = L / 2,
end moment M0 = k P t / 2. Peel: adherends as plates on the elastic adhesive (modulus E_a / t_a), semi-infinite overlap,
end moment M0 only: sigma_max = 2 beta^2 M0, beta^4 = E_a / (2 D t_a), D = E t^3 / (12 (1 - nu^2)).
"""
from __future__ import annotations

import math

import numpy as np

from feab.analytic.checks import check_item
from feab.analytic.registry import calculator
from feab.model.schema import field as sfield


def volkersen(P: float, L: float, E1t1: float, E2t2: float, g: float, x: np.ndarray) -> tuple[np.ndarray, float]:
    """Adhesive shear tau(x) for force P per width entering adherend 1 at x = 0 and adherend 2 at x = L; g = G_a / t_a.
    Exponential form tau = A exp(-lambda x) + B exp(-lambda (L - x)): no overflow for a long overlap (lambda L >> 1)."""
    lam = math.sqrt(g * (1 / E1t1 + 1 / E2t2))
    a, b, q = g * P / (lam * E1t1), g * P / (lam * E2t2), math.exp(-lam * L)
    B = (b + q * a) / (1 - q * q)             # tau'(0) = -lambda a, tau'(L) = lambda b
    A = a + q * B
    return A * np.exp(-lam * x) + B * np.exp(-lam * (L - x)), lam


def volkersen_integral(P: float, L: float, E1t1: float, E2t2: float, g: float) -> float:
    """Closed-form integral of tau over the overlap (it must equal P)."""
    lam = math.sqrt(g * (1 / E1t1 + 1 / E2t2))
    a, b, q = g * P / (lam * E1t1), g * P / (lam * E2t2), math.exp(-lam * L)
    B = (b + q * a) / (1 - q * q)
    return (a + q * B + B) * (1 - q) / lam


def goland_reissner_k(P: float, t: float, E: float, nu: float, L: float) -> float:
    u = math.sqrt(3 * (1 - nu * nu) * (P / t) / (2 * E)) / t
    c = u * L / 2
    if c > 300:
        return 1 / (1 + 2 * math.sqrt(2))
    return math.cosh(c) / (math.cosh(c) + 2 * math.sqrt(2) * math.sinh(c))


UNITS = {"tau_max": "MPa", "tau_avg": "MPa", "tau_x0": "MPa", "tau_xL": "MPa", "lambda": "1/mm", "x": "mm", "tau": "MPa",
         "k_GR": "-", "M0": "N mm/mm", "sigma_peel": "MPa", "beta": "1/mm", "P_line": "N/mm", "tau_ratio": "-"}


@calculator("bonded_lap", "Bonded lap joint (Volkersen, Goland-Reissner)")
class BondedLapCalc:
    """Adhesive shear stress distribution of a single or double lap joint by the Volkersen shear-lag model (unequal
    adherends allowed), peak against the mean F/(bL); for the single lap the Goland-Reissner bending moment factor and an
    estimate of the peel stress at the overlap end."""
    joint: str = sfield(choices=("single", "double"), help="Single lap: two sheets overlap. Double lap: a sheet between two others.")
    F: float = sfield(unit="N", help="joint force")
    b: float = sfield(unit="mm", min=0.0, help="overlap width")
    L: float = sfield(unit="mm", min=0.0, help="overlap length")
    E1: float = sfield(unit="MPa", min=0.0, help="adherend 1 (single: loaded at x = 0; double: each outer adherend)")
    t1: float = sfield(unit="mm", min=0.0, help="Thickness of sheet 1 (double lap: of each outer sheet).")
    Ga: float = sfield(unit="MPa", min=0.0, help="adhesive shear modulus")
    ta: float = sfield(unit="mm", min=0.0, help="adhesive thickness")
    E2: float | None = sfield(None, unit="MPa", min=0.0, help="adherend 2 (double: the inner adherend); empty = as 1")
    t2: float | None = sfield(None, unit="mm", min=0.0, help="double: full thickness of the inner adherend")
    nu: float = sfield(0.3, min=0.0, max=0.5, help="adherend Poisson ratio")
    Ea: float | None = sfield(None, unit="MPa", min=0.0, help="adhesive Young's modulus (peel); empty = 2 (1 + 0.4) Ga")
    points: int = sfield(21, min=3, max=2001, help="points of the distribution")

    def run(self) -> dict:
        E2 = self.E1 if self.E2 is None else self.E2
        t2 = self.t1 if self.t2 is None else self.t2
        g = self.Ga / self.ta
        warns, items, method = [], [], []
        if self.joint == "single":
            P = self.F / self.b
            E1t1, E2t2 = self.E1 * self.t1, E2 * t2
        else:
            P = self.F / (2 * self.b)                     # each of the two bond lines
            E1t1, E2t2 = self.E1 * self.t1, E2 * t2 / 2   # outer adherend, half of the inner one
        x = np.linspace(0.0, self.L, self.points)
        tau, lam = volkersen(P, self.L, E1t1, E2t2, g, x)
        tau_avg = P / self.L
        xf = np.linspace(0.0, self.L, 4001)
        tf, _ = volkersen(P, self.L, E1t1, E2t2, g, xf)
        integral = volkersen_integral(P, self.L, E1t1, E2t2, g)
        tmax = float(max(tf[0], tf[-1], tf.max()))
        res = {"P_line": P, "lambda": lam, "tau_avg": tau_avg, "tau_x0": float(tf[0]), "tau_xL": float(tf[-1]),
               "tau_max": tmax, "tau_ratio": tmax / tau_avg, "x": x, "tau": tau}
        items.append(check_item("int tau dx / P - 1 (closed form of the exponential solution)", integral / P - 1, 1e-10))
        items.append(check_item("tau_avg <= tau_max: tau_avg / tau_max - 1", tau_avg / tmax - 1, 1e-12, signed=True))
        if abs(E1t1 / E2t2 - 1) < 1e-12:
            hl = lam * self.L / 2
            items.append(check_item("balanced: tau_max / tau_avg / ((lambda L/2) coth(lambda L/2)) - 1",
                                    tmax / tau_avg / (hl / math.tanh(hl)) - 1, 1e-10))
        method += ["Volkersen: tau'' = lambda^2 tau, lambda^2 = (G_a/t_a)(1/(E1 t1) + 1/(E2 t2)); force gradients of the "
                   "adherends at both overlap ends", "tau_avg = F / (b L) per bond line"]
        if self.joint == "single":
            if abs(E1t1 / E2t2 - 1) > 1e-9:
                warns.append("Goland-Reissner assumes equal adherends: k and the peel use adherend 1")
            k = goland_reissner_k(P, self.t1, self.E1, self.nu, self.L)
            M0 = k * P * self.t1 / 2
            Ea = self.Ea if self.Ea is not None else 2 * 1.4 * self.Ga
            D = self.E1 * self.t1 ** 3 / (12 * (1 - self.nu ** 2))
            beta = (Ea / (2 * D * self.ta)) ** 0.25
            res.update({"k_GR": k, "M0": M0, "beta": beta, "sigma_peel": 2 * beta * beta * M0})
            items.append(check_item("Goland-Reissner k in [1/(1 + 2 sqrt 2), 1]: k (1 + 2 sqrt 2) - 1 >= 0",
                                    -(k * (1 + 2 * math.sqrt(2)) - 1), 1e-12, signed=True))
            method += ["Goland-Reissner k = cosh(uc)/(cosh(uc) + 2 sqrt(2) sinh(uc)), u = (1/t) sqrt(3(1 - nu^2) sigma/(2E)), "
                       "M0 = k P t / 2",
                       "peel estimate: sigma = 2 beta^2 M0, beta^4 = E_a / (2 D t_a) (end moment on plates on an elastic "
                       "adhesive, long overlap)"]
            warns.append("single lap: the Volkersen shear ignores the adherend bending; the peel estimate takes only the "
                         "Goland-Reissner end moment (the end shear force term is left out) - use it as an order of magnitude")
            warns.append("peel sigma = 2 beta^2 M0 is not verified against Goland-Reissner (1944); use it as an upper "
                         "estimate")
        warns.append("linear elastic adhesive; the stress-free fillet / spew and plasticity of the adhesive lower the peaks")
        return {"results": res, "units": UNITS, "method": method,
                "validity": {"theory": "shear-lag (Volkersen), adhesive in pure shear, adherends in tension only"},
                "warnings": warns, "self_check": items}
