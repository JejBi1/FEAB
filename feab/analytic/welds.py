"""Fillet welds as lines with a throat thickness a: throat stresses of a weld group, EN 1993-1-8 checks, S-N fatigue.

Weld group: straight lines in the joint plane, coordinates (y, z); x is normal to the plane. Loads at a reference point:
N (along x), V_y, V_z (in the plane), M_x (torsion about x), M_y, M_z (bending). Elastic method on the throat areas
folded into the joint plane: the stress normal to the plane is linear in (y, z) and carries N, M_y, M_z; the in-plane
shear is V / A plus the torsion of a rigid plate about the centroid. The force per length f = a * stress is resolved on
the 45 deg throat of an equal-leg fillet weld: sigma_perp = (f_x + s f_t) / (sqrt 2 a), tau_perp = (f_x - s f_t) /
(sqrt 2 a), tau_par = f_l / a, with e_l along the line, e_t = e_l turned +90 deg about x and s = side of the weld (+1 / -1;
0 = unknown, both evaluated, the worse governs).

Units mm, N, MPa, N mm.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from feab.analytic import fasteners as fs
from feab.analytic.checks import Row
from feab.model.schema import field

EDITION = "EN 1993-1-8:2005, 4.5.3; EN 1993-1-9:2005, table 8.5 and 7.1"
IIW = ("Hobbacher A.: Recommendations for Fatigue Design of Welded Joints and Components, IIW-1823-07 (ex doc. "
       "XIII-2151r4-07 / XV-1254r4-07), December 2008, section 3.2 (knee 1e7 normal / 1e8 shear, m = 22 for very high "
       "cycles at constant amplitude) and section 4.3.1 (m2 = 2 m1 - 1, D = 0.5; D = 0.2 for a strongly varying mean "
       "stress); https://svv.cz/files/IIW182307FatigueRecomm20121017.pdf")
IIW_D = {"steady": 0.5, "varying": 0.2}          # IIW-1823-07, 4.3.1 and table {4.3}-1: Miner sum limit
IIW_CV = 1.0                                     # IIW-1823-07, table {4.3}-1: constant amplitude, proportional stresses
IIW_CONSTANT = ("IIW-1823-07 (December 2008), constant amplitude: section 4.3, eq. (4.2) (Delta sigma_S,d / Delta "
                "sigma_R,d)^2 + (Delta tau_S,d / Delta tau_R,d)^2 <= CV = 1.0 (table {4.3}-1, proportional), the resistance "
                "ranges Delta sigma_R,k at the required cycles on the S-N curve of section 3.2 (m = 3 to the knee at 1e7, "
                "shear m = 5 to 1e8, beyond the knee m = 22 for very high cycles, figure (3.2)-2), Delta sigma_R,d = "
                "Delta sigma_R,k / gamma_Mf; a single range: the damage n / N <= 1 is the same check; "
                "https://svv.cz/files/IIW182307FatigueRecomm20121017.pdf")
HOTSPOT = {"fine": (0.4, 1.0, 1.67, -0.67), "coarse": (0.5, 1.5, 1.5, -0.5)}   # IIW type "a": points / t, weights


def beta_w(fy: float) -> float:
    """Correlation factor of EN 1993-1-8 table 4.1 by the yield strength: S235 0.8, S275 0.85, S355 0.9, S420 / S460 1.0."""
    for lim, b in ((235, 0.8), (275, 0.85), (355, 0.9)):
        if fy <= lim + 1e-6:
            return b
    return 1.0


def hot_spot(s_near: float, s_far: float, mesh: str = "fine") -> float:
    """Structural hot-spot stress, IIW type "a": 1.67 s(0.4 t) - 0.67 s(1.0 t), coarse mesh 1.5 s(0.5 t) - 0.5 s(1.5 t)."""
    _, _, w1, w2 = HOTSPOT[mesh]
    return w1 * s_near + w2 * s_far


# ------------------------------------------------------------------------------------------------ weld group
def _simpson(lines, g):
    """sum over the lines of int a g(y, z) ds for g quadratic along a line (exact)."""
    tot = 0.0
    for p0, p1, a in lines:
        L = float(np.linalg.norm(p1 - p0))
        tot += a * L / 6 * (g(p0) + 4 * g(0.5 * (p0 + p1)) + g(p1))
    return tot


def group(lines, loads: dict, ref=(0.0, 0.0)) -> dict:
    """Elastic stress field of a weld group. lines = [((y0, z0), (y1, z1), a), ...]; loads keys N V_y V_z M_x M_y M_z at
    `ref`. Returns the throat area, centroid, the loads moved to the centroid, and the stress coefficients:
    sigma_x = c0 + c1 y' + c2 z', tau_y = V_y / A - M_x z' / I_p, tau_z = V_z / A + M_x y' / I_p (y', z' from the centroid)."""
    L = [(np.asarray(p0, float), np.asarray(p1, float), float(a)) for p0, p1, a in lines]
    if any(a <= 0 or np.linalg.norm(p1 - p0) <= 0 for p0, p1, a in L):
        raise ValueError("every weld line needs a positive length and throat a")
    A = _simpson(L, lambda p: 1.0)
    c = np.array([_simpson(L, lambda p: p[0]), _simpson(L, lambda p: p[1])]) / A
    Lc = [(p0 - c, p1 - c, a) for p0, p1, a in L]
    d = np.asarray(ref, float) - c
    N, Vy, Vz = (loads.get(k, 0.0) for k in ("N", "V_y", "V_z"))
    m = {"N": N, "V_y": Vy, "V_z": Vz, "M_x": loads.get("M_x", 0.0) + d[0] * Vz - d[1] * Vy,
         "M_y": loads.get("M_y", 0.0) + d[1] * N, "M_z": loads.get("M_z", 0.0) - d[0] * N}
    basis = (lambda p: 1.0, lambda p: p[0], lambda p: p[1])
    rows = (lambda p: 1.0, lambda p: p[1], lambda p: -p[0])           # N, M_y = int z f, M_z = -int y f
    G = np.array([[_simpson(Lc, lambda p, r=r, b=b: r(p) * b(p)) for b in basis] for r in rows])
    coef = np.linalg.lstsq(G, [m["N"], m["M_y"], m["M_z"]], rcond=None)[0]
    Ip = _simpson(Lc, lambda p: p[0] ** 2 + p[1] ** 2)
    if m["M_x"] and Ip <= 0:
        raise ValueError("the weld group cannot carry a torsion moment")
    return {"A": A, "centroid": c, "I_p": Ip, "loads": m, "coef": coef, "lines": Lc}


def stress_at(g: dict, p) -> np.ndarray:
    """(sigma_x, tau_y, tau_z) at a point p (from the centroid)."""
    m, c0 = g["loads"], g["coef"]
    t = m["M_x"] / g["I_p"] if g["I_p"] > 0 else 0.0
    return np.array([c0[0] + c0[1] * p[0] + c0[2] * p[1], m["V_y"] / g["A"] - t * p[1], m["V_z"] / g["A"] + t * p[0]])


def throat(s: np.ndarray, e_l: np.ndarray, side: int) -> tuple[float, float, float]:
    """(sigma_perp, tau_perp, tau_par) on the 45 deg throat from the folded stresses s = (sigma_x, tau_y, tau_z)."""
    e_t = np.array([-e_l[1], e_l[0]])
    w, t, par = s[0], s[1:] @ e_t, s[1:] @ e_l
    return (w + side * t) / math.sqrt(2), (w - side * t) / math.sqrt(2), par


def points(g: dict, sides) -> list[dict]:
    """Throat stresses at both ends of every line (the extremes of a linear field) for the sides to evaluate."""
    out = []
    for i, ((p0, p1, a), side) in enumerate(zip(g["lines"], sides)):
        e = (p1 - p0) / np.linalg.norm(p1 - p0)
        for end, p in (("start", p0), ("end", p1)):
            s = stress_at(g, p)
            for sd in ((1, -1) if side == 0 else (side,)):
                sp, tp, tl = throat(s, e, sd)
                out.append({"line": i, "end": end, "side": sd, "y": p[0] + g["centroid"][0], "z": p[1] + g["centroid"][1],
                            "sigma_perp": sp, "tau_perp": tp, "tau_par": tl, "f": a * float(np.linalg.norm(s))})
    return out


def back_integrate(g: dict, sides) -> dict:
    """Forces and moments about the centroid from the throat stresses (2-point Gauss per line, rebuilt from the
    resolved components): must equal the applied loads."""
    tot = dict.fromkeys(("N", "V_y", "V_z", "M_x", "M_y", "M_z"), 0.0)
    for (p0, p1, a), side in zip(g["lines"], sides):
        L = float(np.linalg.norm(p1 - p0))
        e = (p1 - p0) / L
        e_t = np.array([-e[1], e[0]])
        sd = side or 1
        for xi in (-1 / math.sqrt(3), 1 / math.sqrt(3)):
            p = p0 + (1 + xi) / 2 * (p1 - p0)
            sp, tp, tl = throat(stress_at(g, p), e, sd)
            fx = a * (sp + tp) / math.sqrt(2)                         # rebuild f from the throat components
            fin = a * (sd * (sp - tp) / math.sqrt(2) * e_t + tl * e)
            w = L / 2
            tot["N"] += w * fx
            tot["V_y"] += w * fin[0]
            tot["V_z"] += w * fin[1]
            tot["M_x"] += w * (p[0] * fin[1] - p[1] * fin[0])
            tot["M_y"] += w * p[1] * fx
            tot["M_z"] -= w * p[0] * fx
    return tot


# ------------------------------------------------------------------------------------------------ checks
def directional(sp: float, tp: float, tl: float) -> float:
    """sqrt(sigma_perp^2 + 3 (tau_perp^2 + tau_par^2)) (EN 1993-1-8, 4.5.3.2)."""
    return math.sqrt(sp * sp + 3 * (tp * tp + tl * tl))


def filler_strength(name: str, fu: float, fy: float) -> tuple[float, str | None]:
    """(f_u of the weld metal, warning) for the filler metal `name` and the base metal fu, fy: the weaker filler governs
    (EN 1993-1-8, 4.2). An unknown or ambiguous filler = ValueError."""
    fl = fs.filler(name)
    if fl is None:
        raise ValueError(f"filler {name!r} is not in the table (or not unique)")
    if fl[1] < fu or fl[0] < fy:
        fu = min(fu, fl[1])
        return fu, f"filler {name} is weaker than the base metal (EN 1993-1-8, 4.2): f_u = {fu:g} MPa"
    return fu, None


def directional_rows(eq: float, sigma_perp: float, r: dict, steel: bool) -> list[Row]:
    """The two rows of the directional method of EN 1993-1-8 4.5.3.2 for the resistances r (`resistances`)."""
    return [Row("directional", "sqrt(s_perp^2 + 3 (t_perp^2 + t_par^2)) <= f_u / (beta_w gamma_M2) (4.5.3.2)", eq,
                r["f_eq"], "MPa", steel),
            Row("sigma_perp", "sigma_perp <= 0.9 f_u / gamma_M2 (4.5.3.2)", sigma_perp, r["f_perp"], "MPa", steel)]


def resistances(fu: float, fy: float, gamma_M2: float = 1.25, bw: float | None = None) -> dict:
    """f_u / (beta_w gamma_M2), 0.9 f_u / gamma_M2, simplified f_vw,d = f_u / (sqrt 3 beta_w gamma_M2)."""
    b = beta_w(fy) if bw is None else bw
    return {"beta_w": b, "f_eq": fu / (b * gamma_M2), "f_perp": 0.9 * fu / gamma_M2, "f_vw_d": fu / (math.sqrt(3) * b * gamma_M2)}


def sn_cycles(s: float, fat: float, shear: bool, curve: str, amplitude: str = "variable") -> float:
    """Endurance N at the stress range s on the FAT curve (FAT = range at 2e6 cycles); math.inf below a cut-off.
    EN 1993-1-9: normal m = 3 to 5e6 (0.737 FAT), m = 5 to 1e8 (cut-off 0.405 FAT); shear m = 5 to 1e8 (cut-off 0.457 FAT).
    IIW: normal m = 3 to the knee at 1e7, shear m = 5 to 1e8; beyond the knee m = 22 for constant amplitude (IIW-1823-07,
    3.2, very high cycles), and for a Miner sum of a variable amplitude spectrum m2 = 2 m - 1 (5 normal, 9 shear; 4.3.1)."""
    if s <= 0:
        return math.inf
    if curve == "EN 1993-1-9":
        if shear:
            return 2e6 * (fat / s) ** 5 if s >= 0.457 * fat else math.inf
        sD = 0.737 * fat
        if s >= sD:
            return 2e6 * (fat / s) ** 3
        return 5e6 * (sD / s) ** 5 if s >= 0.549 * sD else math.inf
    m, N_k, s_k, m2 = _iiw_knee(fat, shear, curve, amplitude)
    N = 2e6 * (fat / s) ** m
    return N if N <= N_k else N_k * (s_k / s) ** m2


def _iiw_knee(fat: float, shear: bool, curve: str, amplitude: str) -> tuple[float, float, float, float]:
    """(m, N at the knee, range at the knee, slope beyond the knee) of the IIW curve."""
    if curve != "IIW":
        raise ValueError(f"unknown S-N curve {curve!r} (EN 1993-1-9, IIW)")
    m, N_k = (5.0, 1e8) if shear else (3.0, 1e7)
    return m, N_k, fat * (2e6 / N_k) ** (1 / m), 22.0 if amplitude == "constant" else 2 * m - 1


def sn_range(n: float, fat: float, shear: bool, curve: str, amplitude: str = "variable") -> float:
    """Stress range at the endurance n on the FAT curve: the inverse of `sn_cycles` with the same slopes and knees.
    EN 1993-1-9: for n beyond 1e8 the cut-off range."""
    if n <= 0:
        raise ValueError("the number of cycles must be positive")
    if curve == "EN 1993-1-9":
        if shear:
            return fat * (2e6 / min(n, 1e8)) ** 0.2
        sD = 0.737 * fat
        if n <= 5e6:
            return fat * (2e6 / n) ** (1 / 3)
        return sD * (5e6 / min(n, 1e8)) ** 0.2
    m, N_k, s_k, m2 = _iiw_knee(fat, shear, curve, amplitude)
    return fat * (2e6 / n) ** (1 / m) if n <= N_k else s_k * (N_k / n) ** (1 / m2)


def damage(ranges, counts, fat: float, shear: bool, curve: str, gamma: float = 1.0, amplitude: str = "variable") -> float:
    """Miner damage sum of the stress ranges (scaled by gamma = gamma_Ff gamma_Mf) on the FAT curve."""
    return sum(n / sn_cycles(gamma * s, fat, shear, curve, amplitude) for s, n in zip(ranges, counts))


# ------------------------------------------------------------------------------------------------ fatigue settings
@dataclass
class FatigueSettings:
    """S-N fatigue settings of a weld (the weld calculator and the FE weld): detail categories, curve, safety factors,
    damage limit; `sn_throat` checks throat stress ranges against them."""
    fat_sigma: float = field(36.0, unit="MPa", help="detail category for sigma_w (EN 1993-1-9 table 8.5: 36*)")
    fat_tau: float = field(80.0, unit="MPa", help="detail category for tau_w (80)")
    curve: str = field("EN 1993-1-9", choices=("EN 1993-1-9", "IIW"),
                       help="Standard that gives the S-N curves of the detail categories.")
    amplitude: str = field("variable", choices=("variable", "constant"),
                           help="IIW: constant = one range checked on the S-N curve (m = 22 beyond the knee, CV = 1.0; 4.3, "
                                "3.2), variable = Miner sum (m2 = 2 m - 1, D = 0.5; 4.3.1)")
    gamma_Ff: float = field(1.0, min=0.0, help="Partial factor of the stress range (EN 1993-1-9; 1.0).")
    gamma_Mf: float = field(1.15, min=0.0, help="Partial factor of the fatigue strength (EN 1993-1-9, table 3.1: 1.0 to 1.35).")
    mean_stress: str = field("steady", choices=("steady", "varying"),
                             help="IIW: varying = strongly varying mean stress, D = 0.2 (4.3.1)")
    D_limit: float | None = field(None, min=0.0, help="Damage limit (None = 1.0 for EN, 0.5 or 0.2 for IIW with a "
                                                      "variable stress range; IIW with a constant one has none)")

    def damage_limit(self) -> float:
        """Limit of a Miner sum: D_limit, else IIW 0.5 / 0.2 (variable amplitude) or 1.0 (EN; IIW constant)."""
        if self.D_limit is not None:
            return self.D_limit
        if self.curve == "IIW" and self.amplitude == "variable":
            return IIW_D[self.mean_stress]
        return 1.0

    def sn_throat(self, ds: list, dt: list, cycles: list, what: str = "spectrum entry") -> dict:
        """S-N check of the throat stress ranges ds (sigma_w) and dt (tau_w) [MPa] with the cycles: IIW constant amplitude
        = the CV check of eq. (4.2) on the one range; else the Miner sum D_sigma + D_tau on the FAT curves. Returns the
        demand "value", its "limit" and the parts (a ValueError when a constant amplitude has more than one `what`)."""
        if self.curve == "IIW" and self.amplitude == "constant":
            if len(cycles) != 1:
                raise ValueError(f"fatigue: amplitude 'constant' needs exactly one {what}")
            R_s = sn_range(cycles[0], self.fat_sigma, False, "IIW", "constant") / self.gamma_Mf
            R_t = sn_range(cycles[0], self.fat_tau, True, "IIW", "constant") / self.gamma_Mf
            ds_d, dt_d = self.gamma_Ff * ds[0], self.gamma_Ff * dt[0]
            cv = (ds_d / R_s) ** 2 + (dt_d / R_t) ** 2
            return {"value": cv, "limit": IIW_CV, "CV": cv, "R_d": (R_s, R_t), "S_d": (ds_d, dt_d)}
        g = self.gamma_Ff * self.gamma_Mf
        Ds = damage(ds, cycles, self.fat_sigma, False, self.curve, g, self.amplitude)
        Dt = damage(dt, cycles, self.fat_tau, True, self.curve, g, self.amplitude)
        return {"value": Ds + Dt, "limit": self.damage_limit(), "D_sigma": Ds, "D_tau": Dt, "D": Ds + Dt}
