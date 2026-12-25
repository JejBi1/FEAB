"""Bolt resistances of EN 1993-1-8:2005 (table 3.4, 3.9) and the elastic distribution of forces in a bolt group.

Pure functions, numbers only. Units mm, N, MPa. Steel bolts of EN 1993-1-8 table 3.1 (classes 4.6 ... 10.9)
and stainless bolts A2 / A4 of EN 1993-1-4:2006 (table 2.2; 6.2: the same alpha_v 0.5 / 0.6 in shear, the rest by EN
1993-1-8; no slip resistance without tests, 2.2.2); no prying.
"""
from __future__ import annotations

import math

import numpy as np

EDITION = "EN 1993-1-8:2005"
EDITION_STAINLESS = "EN 1993-1-4:2006"
GAMMA_M2, GAMMA_M3 = 1.25, 1.25
ALPHA_V_06 = ("4.6", "5.6", "8.8")          # alpha_v = 0.6 with the shear plane through the thread; the others 0.5


def shear_resistance(fub: float, A: float, bolt_class: str = "8.8", thread_in_shear: bool = True,
                     gamma_M2: float = GAMMA_M2) -> tuple[float, float]:
    """(F_v,Rd, alpha_v) per shear plane, table 3.4: alpha_v fub A / gamma_M2; A = A_s through the thread (alpha_v 0.6 for
    4.6, 5.6, 8.8, else 0.5) or the shank area (alpha_v 0.6). A fitted bolt: give the shank area, thread_in_shear False."""
    av = 0.6 if not thread_in_shear or bolt_class in ALPHA_V_06 else 0.5
    return av * fub * A / gamma_M2, av


def tension_resistance(fub: float, A_s: float, countersunk: bool = False, gamma_M2: float = GAMMA_M2) -> float:
    """F_t,Rd = k2 fub A_s / gamma_M2, k2 = 0.9 (0.63 countersunk)."""
    return (0.63 if countersunk else 0.9) * fub * A_s / gamma_M2


def combined(F_v_Ed: float, F_v_Rd: float, F_t_Ed: float, F_t_Rd: float) -> float:
    """Utilization F_v,Ed / F_v,Rd + F_t,Ed / (1.4 F_t,Rd) (table 3.4)."""
    return F_v_Ed / F_v_Rd + F_t_Ed / (1.4 * F_t_Rd)


def punching_resistance(d_m: float, t_p: float, fu: float, gamma_M2: float = GAMMA_M2) -> float:
    """B_p,Rd = 0.6 pi d_m t_p fu / gamma_M2; d_m = mean of the across-flats and across-corners widths of the head / nut."""
    return 0.6 * math.pi * d_m * t_p * fu / gamma_M2


def mean_head_width(s: float) -> float:
    """d_m of a hexagon: mean of s and the across-corners width 2 s / sqrt 3."""
    return 0.5 * (s + 2 * s / math.sqrt(3))


def bearing_resistance(d: float, d0: float, t: float, fub: float, fu: float, e1: float | None = None,
                       e2: float | None = None, p1: float | None = None, p2: float | None = None,
                       gamma_M2: float = GAMMA_M2) -> dict:
    """F_b,Rd = k1 alpha_b fu d t / gamma_M2 (table 3.4). alpha_b = min(alpha_d, fub / fu, 1), alpha_d = e1 / 3 d0 (end
    bolt), p1 / 3 d0 - 1/4 (inner bolt), the smaller when both are given; k1 = min(2.8 e2 / d0 - 1.7, 1.4 p2 / d0 - 1.7,
    2.5). None = that distance does not limit (not an end / edge bolt). Spacing below the minima of table 3.3 is warned."""
    ad = min([1.0] + ([e1 / (3 * d0)] if e1 is not None else []) + ([p1 / (3 * d0) - 0.25] if p1 is not None else []))
    k1 = min([2.5] + ([2.8 * e2 / d0 - 1.7] if e2 is not None else []) + ([1.4 * p2 / d0 - 1.7] if p2 is not None else []))
    ab = max(min(ad, fub / fu, 1.0), 0.0)
    k1 = max(k1, 0.0)
    warns = [f"{n} = {v:g} mm < {lim:g} d0 = {lim * d0:g} mm ({EDITION} table 3.3)"
             for n, v, lim in (("e1", e1, 1.2), ("e2", e2, 1.2), ("p1", p1, 2.2), ("p2", p2, 2.4)) if v is not None and v < lim * d0]
    return {"F_b_Rd": k1 * ab * fu * d * t / gamma_M2, "k1": k1, "alpha_b": ab, "alpha_d": ad, "warnings": warns}


def slip_resistance(fub: float, A_s: float, mu: float, n: int = 1, F_t_Ed: float = 0.0, k_s: float = 1.0,
                    gamma_M3: float = GAMMA_M3) -> dict:
    """F_s,Rd = k_s n mu (F_p,C - 0.8 F_t,Ed) / gamma_M3 (3.9.1, 3.9.2), F_p,C = 0.7 fub A_s."""
    Fp = 0.7 * fub * A_s
    return {"F_s_Rd": k_s * n * mu * max(Fp - 0.8 * F_t_Ed, 0.0) / gamma_M3, "F_p_C": Fp}


def group_forces(points, V=(0.0, 0.0), N: float = 0.0, M=(0.0, 0.0, 0.0), centre=None) -> dict:
    """Elastic distribution in a bolt group (rigid plate, equal bolts). Bolts at points (y, z) of the joint plane, x normal
    to it; loads at `centre` (default the centroid of the bolts): in-plane shear V = (V_y, V_z), axial N (along x),
    M = (M_x torsion, M_y, M_z bending). Shear Q_i = V / n + M_x' x r_i / sum r^2 about the centroid; axial F_i linear in
    (y, z), from N, M_y = sum z F, M_z = -sum y F. Returns per-bolt Q (n, 2), |Q|, F (n,), and the back-summed loads."""
    P = np.asarray(points, float).reshape(-1, 2)
    n = len(P)
    c = P.mean(axis=0)
    ref = c if centre is None else np.asarray(centre, float)
    Vy, Vz = V
    Mx, My, Mz = M
    Mx_c = Mx + (ref[0] - c[0]) * Vz - (ref[1] - c[1]) * Vy        # torsion moved to the centroid
    My_c, Mz_c = My + (ref[1] - c[1]) * N, Mz - (ref[0] - c[0]) * N
    r = P - c
    J = float((r * r).sum())
    if Mx_c and J <= 0:
        raise ValueError("a single bolt (or coincident bolts) cannot carry a torsion moment")
    Q = np.tile([Vy / n, Vz / n], (n, 1))
    if J > 0:
        Q += Mx_c / J * np.column_stack([-r[:, 1], r[:, 0]])
    A = np.column_stack([np.ones(n), r])                            # F_i = a + b y_i + c z_i
    G = np.array([A.sum(axis=0), (r[:, 1:2] * A).sum(axis=0), (-r[:, 0:1] * A).sum(axis=0)])
    rhs = np.array([N, My_c, Mz_c])
    coef = np.linalg.lstsq(G, rhs, rcond=None)[0]
    F = A @ coef
    back = {"V_y": Q[:, 0].sum(), "V_z": Q[:, 1].sum(), "N": F.sum(),
            "M_x": float((r[:, 0] * Q[:, 1] - r[:, 1] * Q[:, 0]).sum()), "M_y": float((r[:, 1] * F).sum()),
            "M_z": float(-(r[:, 0] * F).sum())}
    wanted = {"V_y": Vy, "V_z": Vz, "N": N, "M_x": Mx_c, "M_y": My_c, "M_z": Mz_c}
    return {"centroid": c, "Q": Q, "Q_abs": np.hypot(Q[:, 0], Q[:, 1]), "F": F, "back": back, "loads_at_centroid": wanted}
