"""Buckling of flat rectangular plates under in-plane stresses sigma_x, sigma_y, tau and their combinations.

Plate a (along x) x b (along y), thickness t. sigma_x acts on the edges of length b, sigma_y on the edges of length a.
Compression is positive. Elastic critical stress sigma_cr = k pi^2 E / (12 (1 - nu^2)) (t / w)^2, w = the loaded width.
Optional plasticity reduction by a Ramberg-Osgood curve (Stowell). Units mm, N, MPa.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

from feab.analytic.checks import Row, check_item
from feab.analytic.plates import rigidity
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield

EDGES = ("ss", "clamped", "ss_free", "clamped_free")


def sigma_e(E: float, t: float, w: float, nu: float) -> float:
    """Reference stress pi^2 E / (12 (1 - nu^2)) (t / w)^2: sigma_cr = k sigma_e."""
    return math.pi ** 2 * E / (12.0 * (1.0 - nu * nu)) * (t / w) ** 2


def k_ss_uniaxial(ratio: float, m_max: int | None = None) -> tuple[float, int]:
    """Bryan: k = min_m (m / r + r / m)^2, r = a / b (loaded width b); returns (k, m half-waves)."""
    m_max = m_max or max(10, int(3 * ratio) + 10)
    best = min(((m / ratio + ratio / m) ** 2, m) for m in range(1, m_max + 1))
    return best


def ss_load_factor(a: float, b: float, t: float, E: float, nu: float, sx: float, sy: float) -> tuple[float, int, int]:
    """Exact load factor of a simply supported plate under sigma_x, sigma_y (compression +): mode sin(m pi x/a) sin(n pi y/b),
    lambda = pi^2 D (m^2/a^2 + n^2/b^2)^2 / (t (sx m^2/a^2 + sy n^2/b^2)), minimum over the modes with a positive denominator.
    Returns (lambda, m, n); lambda = inf when no mode is compressed."""
    D = rigidity(E, t, nu)
    M = max(60, int(3 * a / b) + 10)
    N = max(60, int(3 * b / a) + 10)
    best = (math.inf, 0, 0)
    for m in range(1, M + 1):
        for n in range(1, N + 1):
            p, q = (m / a) ** 2, (n / b) ** 2
            den = t * (sx * p + sy * q)
            if den > 0:
                lam = math.pi ** 2 * D * (p + q) ** 2 / den
                if lam < best[0]:
                    best = (lam, m, n)
    return best


def k_ss_psi(psi: float) -> float:
    """k_sigma of an internal compression element with the stress ratio psi (EN 1993-1-5:2006 table 4.1, long plate)."""
    if psi > 1 or psi < -3:
        raise ValueError("psi must lie in [-3, 1]")
    if psi == 1:
        return 4.0
    if psi > 0:
        return 8.2 / (1.05 + psi)
    if psi == 0:
        return 7.81
    if psi > -1:
        return 7.81 - 6.29 * psi + 9.78 * psi * psi
    if psi == -1:
        return 23.9
    return 5.98 * (1 - psi) ** 2


def k_shear(edges: str, a: float, b: float) -> float:
    """Shear buckling coefficient for the shorter side s and the longer side l: SS 5.34 + 4 (s/l)^2 (EN 1993-1-5 A.3),
    clamped 8.98 + 5.6 (s/l)^2; sigma_cr reference width = the shorter side."""
    r = min(a, b) / max(a, b)
    if edges == "ss":
        return 5.34 + 4.0 * r * r
    if edges == "clamped":
        return 8.98 + 5.6 * r * r
    raise ValueError(f"no shear buckling coefficient for edges {edges!r}")


def k_compression(edges: str, a: float, b: float) -> float:
    """sigma_x coefficients of the other edge conditions (lower bounds of long plates where stated)."""
    if edges == "clamped":
        return 6.97                     # all edges clamped: minimum of the long plate (square plate 10.07)
    if edges == "ss_free":
        return 0.425 + (b / a) ** 2     # loaded edges and one side simply supported, the other side free
    if edges == "clamped_free":
        return 1.277                    # one side clamped, the other free: minimum of the long plate
    raise ValueError(edges)


# ------------------------------------------------------------------------------------------------ plasticity

def ramberg_osgood(sigma: float, E: float, s02: float, n: float) -> tuple[float, float]:
    """Secant and tangent moduli of eps = sigma/E + 0.002 (sigma/s02)^n at sigma (> 0)."""
    s = max(sigma, 1e-12)
    eps = s / E + 0.002 * (s / s02) ** n
    Et = 1.0 / (1.0 / E + 0.002 * n * s ** (n - 1) / s02 ** n)
    return s / eps, Et


def eta_plate_compression(Es: float, Et: float, E: float) -> float:
    """Stowell (NACA TN 1556, 1948), as quoted in NASA SP-8007-2020 eq. 30: eta = Es/E (1/2 + 1/2 sqrt(1/4 + 3/4 Et/Es))."""
    return Es / E * (0.5 + 0.5 * math.sqrt(0.25 + 0.75 * Et / Es))


def eta_secant(Es: float, Et: float, E: float) -> float:
    """eta = Es / E (plates in shear)."""
    return Es / E


def eta_cylinder(Es: float, Et: float, E: float) -> float:
    """NASA SP-8007-2020 eq. 11: eta = sqrt(Es Et) / E (moderately long cylinders, axial compression and bending)."""
    return math.sqrt(Es * Et) / E


def inelastic(sigma_el: float, E: float, s02: float, n: float, eta_fn) -> tuple[float, float]:
    """Solve sigma = eta(sigma) sigma_el by bisection (eta from the Ramberg-Osgood moduli at sigma). Returns (sigma, eta)."""
    lo, hi = 0.0, sigma_el
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        Es, Et = ramberg_osgood(mid, E, s02, n)
        if mid - eta_fn(Es, Et, E) * sigma_el < 0:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-14 * sigma_el:
            break
    s = 0.5 * (lo + hi)
    return s, s / sigma_el


@dataclass
class PlateResult:
    k_x: float | None = None
    sigma_cr_x: float | None = None
    m_x: int | None = None
    sigma_cr_y: float | None = None
    k_s: float | None = None
    tau_cr: float | None = None
    R_n: float = 0.0
    R_s: float = 0.0
    lambda_el: float = math.inf
    lambda_cr: float = math.inf
    eta: float = 1.0
    sigma_vm: float = 0.0
    validity: dict = field(default_factory=dict)
    warnings: list = field(default_factory=list)


def plate_buckling(a: float, b: float, t: float, E: float, nu: float, sx: float = 0.0, sy: float = 0.0, tau: float = 0.0,
                   edges: str = "ss", psi: float = 1.0, s02: float | None = None, n_ro: float | None = None) -> PlateResult:
    """Load factor of the plate under the given stresses (compression +). Normal stresses: exact Bryan / Navier series for
    simply supported edges (psi = 1), the EN 1993-1-5 table 4.1 coefficient for psi != 1, fixed coefficients for the other
    edges. Shear by the approximate coefficients. Combination R_n + R_s^2 = 1."""
    if edges not in EDGES:
        raise ValueError(f"unknown edges {edges!r} (known: {', '.join(EDGES)})")
    r = PlateResult()
    se_b = sigma_e(E, t, b, nu)
    # normal stresses
    if sy != 0 and edges != "ss":
        raise ValueError("sigma_y needs edges = 'ss'")
    if psi != 1 and (edges != "ss" or sy != 0):
        raise ValueError("a stress ratio psi != 1 needs edges = 'ss' and sigma_y = 0")
    if edges == "ss":
        if psi == 1:
            r.k_x, r.m_x = k_ss_uniaxial(a / b)
            r.sigma_cr_x = r.k_x * se_b
            r.sigma_cr_y = k_ss_uniaxial(b / a)[0] * sigma_e(E, t, a, nu)
            lam_n = ss_load_factor(a, b, t, E, nu, sx, sy)[0] if (sx > 0 or sy > 0) else math.inf
        else:
            r.k_x = k_ss_psi(psi)
            r.sigma_cr_x = r.k_x * se_b
            lam_n = r.sigma_cr_x / sx if sx > 0 else math.inf
            if a / b < 1:
                r.warnings.append(f"a/b = {a / b:.3g} < 1: the EN 1993-1-5 table 4.1 coefficient is for long plates "
                                  "(conservative for a short plate)")
    else:
        r.k_x = k_compression(edges, a, b)
        r.sigma_cr_x = r.k_x * se_b
        lam_n = r.sigma_cr_x / sx if sx > 0 else math.inf
        if edges in ("clamped", "clamped_free"):
            r.warnings.append(f"edges {edges}: k_x = {r.k_x} is the minimum over the aspect ratio of a long plate "
                              "(a lower bound, conservative for short plates)")
    r.R_n = 0.0 if lam_n == math.inf else 1.0 / lam_n
    if (sx < 0 or sy < 0) and tau != 0:
        r.warnings.append("tension is not credited in the interaction with shear (R_n >= 0)")
    # shear
    if tau != 0:
        if edges not in ("ss", "clamped"):
            raise ValueError(f"no shear buckling coefficient for edges {edges!r}")
        r.k_s = k_shear(edges, a, b)
        r.tau_cr = r.k_s * sigma_e(E, t, min(a, b), nu)
        r.R_s = abs(tau) / r.tau_cr
    # combination: lam R_n + lam^2 R_s^2 = 1
    Rn = max(r.R_n, 0.0)
    if r.R_s > 0:
        Rs2 = r.R_s ** 2
        r.lambda_el = (-Rn + math.sqrt(Rn * Rn + 4 * Rs2)) / (2 * Rs2)
    elif Rn > 0:
        r.lambda_el = 1.0 / Rn
    r.validity = {"theory": "linear elastic bifurcation of a flat, perfect plate (classical plate theory)",
                  "normal": ("exact series (Bryan / Navier)" if edges == "ss" and psi == 1 else "buckling coefficient"),
                  "combination": "R_n + R_s^2 = 1 (parabolic interaction of compression and shear)" if tau else "-"}
    # plasticity
    r.sigma_vm = math.sqrt(sx * sx - sx * sy + sy * sy + 3 * tau * tau)
    r.lambda_cr = r.lambda_el
    if s02 is not None and n_ro is not None and math.isfinite(r.lambda_el) and r.sigma_vm > 0:
        fn = eta_secant if (sx == 0 and sy == 0) else eta_plate_compression
        s_el = r.lambda_el * r.sigma_vm
        s_in, r.eta = inelastic(s_el, E, s02, n_ro, fn)
        r.lambda_cr = s_in / r.sigma_vm
        r.validity["plasticity"] = ("Ramberg-Osgood, eta = Es/E (shear)" if fn is eta_secant else
                                    "Ramberg-Osgood, Stowell eta on the von Mises stress of the combination (approximation)")
    return r


# ------------------------------------------------------------------------------------------------ calculator

PLATE_UNITS = {"k_x": "-", "k_s": "-", "sigma_cr_x": "MPa", "sigma_cr_y": "MPa", "tau_cr": "MPa", "R_n": "-", "R_s": "-",
               "lambda_el": "-", "lambda_cr": "-", "eta": "-", "interaction_index": "-", "MS": "-", "sigma_vm": "MPa",
               "D": "N mm", "m_x": "-"}


@calculator("plate_buckling", "Plate buckling (rectangular plate)")
class PlateBucklingCalc:
    """Elastic buckling of a flat rectangular plate a x b x t under sigma_x, sigma_y (compression positive) and tau:
    buckling coefficients, critical stresses, the interaction R_n + R_s^2 = 1, an optional Ramberg-Osgood plasticity
    reduction and the margin of safety."""
    a: float = sfield(unit="mm", min=0.0, help="length along x (direction of sigma_x)")
    b: float = sfield(unit="mm", min=0.0, help="width along y (sigma_x acts on the edges of length b)")
    t: float = sfield(unit="mm", min=0.0)
    E: float = sfield(unit="MPa", min=0.0)
    nu: float = sfield(0.3, min=0.0, max=0.5)
    sigma_x: float = sfield(0.0, unit="MPa", help="compression positive; with psi < 1 the larger edge stress")
    sigma_y: float = sfield(0.0, unit="MPa", help="compression positive (edges = 'ss' only)")
    tau: float = sfield(0.0, unit="MPa", help="in-plane shear stress")
    edges: str = sfield("ss", choices=EDGES, help="ss = all simply supported; clamped = all clamped; ss_free / clamped_free = "
                                                  "loaded edges simply supported, one side ss / clamped, the other side free")
    psi: float = sfield(1.0, min=-3.0, max=1.0, help="stress ratio of sigma_x across b (1 = uniform, -1 = pure bending)")
    sigma_02: float | None = sfield(None, unit="MPa", min=0.0, help="0.2 % proof stress for the plasticity reduction")
    n_ro: float | None = sfield(None, min=1.0, help="Ramberg-Osgood exponent n (with sigma_02)")
    factor_of_safety: float = sfield(1.0, min=0.0, help="the given stresses times this factor are compared with the critical")

    def run(self) -> dict:
        if (self.sigma_02 is None) != (self.n_ro is None):
            raise SchemaError("give both 'sigma_02' and 'n_ro' for the plasticity reduction, or neither")
        try:
            r = plate_buckling(self.a, self.b, self.t, self.E, self.nu, self.sigma_x, self.sigma_y, self.tau, self.edges,
                               self.psi, self.sigma_02, self.n_ro)
        except ValueError as e:
            raise SchemaError(str(e)) from None
        lam = r.lambda_cr
        index = 1.0 / lam if lam > 0 else math.inf
        res = {"k_x": r.k_x, "m_x": r.m_x, "sigma_cr_x": r.sigma_cr_x, "sigma_cr_y": r.sigma_cr_y, "k_s": r.k_s,
               "tau_cr": r.tau_cr, "R_n": r.R_n, "R_s": r.R_s, "lambda_el": r.lambda_el, "lambda_cr": lam, "eta": r.eta,
               "sigma_vm": r.sigma_vm, "interaction_index": index,
               "MS": lam / self.factor_of_safety - 1.0 if math.isfinite(lam) else None,
               "D": rigidity(self.E, self.t, self.nu)}
        rows = [Row("plate_buckling", "FoS x interaction index <= 1", self.factor_of_safety * index, 1.0, "-")]
        se = sigma_e(self.E, self.t, self.b, self.nu)
        items = [check_item("sigma_cr_x / (k_x pi^2 E / (12 (1 - nu^2)) (t/b)^2) - 1", r.sigma_cr_x / (r.k_x * se) - 1, 1e-12)]
        if self.edges == "ss" and self.psi == 1:
            items.append(check_item("4 - k_x (k >= 4 for simply supported edges)", 4.0 - r.k_x, 1e-12, signed=True))
            if self.sigma_y == 0 and self.sigma_x > 0:
                lam_s = ss_load_factor(self.a, self.b, self.t, self.E, self.nu, self.sigma_x, 0.0)[0]
                items.append(check_item("Navier double series / Bryan single series - 1",
                                        lam_s * self.sigma_x / r.sigma_cr_x - 1, 1e-12))
        if r.R_s > 0 and math.isfinite(r.lambda_el):
            items.append(check_item("lambda R_n + lambda^2 R_s^2 - 1 (interaction)",
                                    r.lambda_el * max(r.R_n, 0) + (r.lambda_el * r.R_s) ** 2 - 1, 1e-12))
        if self.sigma_02 is not None and math.isfinite(r.lambda_el) and r.sigma_vm > 0:
            items.append(check_item("eta - 1 <= 0 (plasticity only reduces)", r.eta - 1, 1e-12, signed=True))
        warns = list(r.warnings)
        if self.sigma_02 is None:
            r.validity["plasticity"] = "not included: valid while lambda_cr sigma_vm stays below the proportional limit"
        elif math.isfinite(lam) and lam * r.sigma_vm > self.sigma_02:
            warns.append(f"lambda_cr sigma_vm = {lam * r.sigma_vm:.4g} MPa > sigma_02: the plate yields near buckling")
        if not math.isfinite(lam):
            warns.append("no compression and no shear: the plate does not buckle")
        method = ["sigma_cr = k pi^2 E / (12 (1 - nu^2)) (t / w)^2, w = loaded width (shear: the shorter side)",
                  "simply supported, psi = 1: k = min_m (m b/a + a/(m b))^2 (Bryan); biaxial: Navier series "
                  "lambda = pi^2 D (m^2/a^2 + n^2/b^2)^2 / (t (sx m^2/a^2 + sy n^2/b^2))",
                  "shear: k = 5.34 + 4 (s/l)^2 (simply supported), 8.98 + 5.6 (s/l)^2 (clamped)",
                  "combination R_n + R_s^2 = 1; MS = lambda / FoS - 1"]
        return {"results": res, "units": PLATE_UNITS, "method": method, "validity": r.validity, "warnings": warns,
                "checks": rows, "self_check": items}
