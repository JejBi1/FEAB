"""Bolted flange joint with a gasket after ASME BPVC Section VIII Division 1, Mandatory Appendix 2 (Taylor-Forge method).

Units mm, N, MPa. Gasket (2-5): b0 = N/2 (flat facing, sketches 1a/1b, or given), b = b0 for b0 <= 6 mm, otherwise
b = 0.5 sqrt(25.4 b0) and G = the gasket contact OD - 2 b (for b0 <= 6 mm G = the mean contact diameter).
Bolt loads: W_m1 = H + H_p = pi/4 G^2 P + 2 b pi G m P, W_m2 = pi b G y, A_m = max(W_m1 / S_b, W_m2 / S_a),
seating design load W = (A_m + A_b) S_a / 2. Flange loads (2-3): H_D = pi/4 B^2 P, H_G = W_m1 - H, H_T = H - H_D with the
lever arms of table 2-6 (integral: R = (C - B)/2 - g1, h_D = R + g1/2, h_T = (R + g1 + h_G)/2; loose: h_D = (C - B)/2,
h_T = (h_D + h_G)/2; h_G = (C - G)/2); M_o = H_D h_D + H_T h_T + H_G h_G (operating), M_o' = W h_G (seating).
Stresses (table 2-7.1): integral S_H = f M_o / (L g1^2 B), S_R = (1.33 t e + 1) M_o / (L t^2 B), S_T = Y M_o / (t^2 B) - Z S_R
with e = F / h0, d = U h0 g0^2 / V, L = (t e + 1)/T + t^3/d, h0 = sqrt(B g0); a loose flange with a hub the same with
F_L, V_L (figures 2-7.4, 2-7.5) and f = 1; a loose ring flange without a hub S_T = Y M_o / (t^2 B), S_H = S_R = 0. K-factors T, U, Y, Z (figure 2-7.1) and F, V, f (table 2-7.6, closed forms of figures
2-7.2, 2-7.3, 2-7.6) are evaluated, not read from the charts. Rigidity (2-14): integral J = 52.14 V M_o / (L E g0^2 K_I h0),
K_I = 0.3; loose with a hub the same with V_L and K_L = 0.2; loose ring J = 109.4 M_o / (E t^3 K_L ln K), K_L = 0.2.
"""
from __future__ import annotations

import math

from feab.analytic.checks import Row, check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield

PSI = 0.00689475729                                     # MPa
GASKETS = {                                             # ASME VIII-1 table 2-5.1: factor m, seating stress y [psi]
    "rubber_below_75A": (0.5, 0), "rubber_75A_or_harder": (1.0, 200), "rubber_with_fabric": (1.25, 400),
    "fibre_3.2mm": (2.0, 1600), "fibre_1.6mm": (2.75, 3700), "fibre_0.8mm": (3.5, 6500),
    "spiral_wound_carbon_steel": (2.5, 10000), "spiral_wound_stainless": (3.0, 10000),
    "jacketed_soft_steel": (3.75, 7600), "jacketed_stainless": (3.75, 9000),
    "flat_aluminium": (4.0, 8800), "flat_copper": (4.75, 13000), "flat_soft_steel": (5.5, 18000),
    "flat_stainless": (6.5, 26000), "ring_joint_soft_steel": (5.5, 18000), "ring_joint_stainless": (6.5, 26000)}
PITCH = {10: 1.5, 12: 1.75, 14: 2, 16: 2, 18: 2.5, 20: 2.5, 22: 2.5, 24: 3, 27: 3, 30: 3.5, 33: 3.5, 36: 4, 39: 4,
         42: 4.5, 45: 4.5, 48: 5, 52: 5, 56: 5.5, 60: 5.5, 64: 6}         # ISO 261 coarse pitch [mm]


def k_factors(K: float) -> tuple[float, float, float, float]:
    """T, U, Y, Z of K = A / B (ASME VIII-1 figure 2-7.1 equations)."""
    k2, lg = K * K, math.log10(K)
    Y = (0.66845 + 5.71690 * k2 * lg / (k2 - 1)) / (K - 1)
    num = k2 * (1 + 8.55246 * lg) - 1
    return num / ((1.04720 + 1.94480 * k2) * (K - 1)), num / (1.36136 * (k2 - 1) * (K - 1)), Y, (k2 + 1) / (k2 - 1)


def fvf_integral(g_ratio: float, h_ratio: float) -> tuple[float, float, float]:
    """F, V, f of an integral flange from g1/g0 and h/h0 (ASME VIII-1 table 2-7.6, = VIII-2 table 4.16.5)."""
    return _taylor(g_ratio, h_ratio)[:3]


def fv_loose(g_ratio: float, h_ratio: float) -> tuple[float, float]:
    """F_L, V_L of a loose flange with a hub from g1/g0 and h/h0 (ASME VIII-1 table 2-7.6, figures 2-7.4, 2-7.5): the
    integral equations with C36 = C37 = 0 (no restraint at the small end of the hub), E1..E3 = C18, C21, C24."""
    return _taylor(g_ratio, h_ratio)[3:]


def _taylor(g_ratio: float, h_ratio: float) -> tuple[float, float, float, float, float]:
    """F, V, f (integral) and F_L, V_L (loose with a hub) of the closed forms of ASME VIII-1 table 2-7.6."""
    A, C = g_ratio - 1, 43.68 * h_ratio ** 4
    c1, c2, c3 = 1 / 3 + A / 12, 5 / 42 + 17 * A / 336, 1 / 210 + A / 360
    c4 = 11 / 360 + 59 * A / 5040 + (1 + 3 * A) / C
    c5 = 1 / 90 + 5 * A / 1008 - (1 + A) ** 3 / C
    c6 = 1 / 120 + 17 * A / 5040 + 1 / C
    c7 = 215 / 2772 + 51 * A / 1232 + (60 / 7 + 225 * A / 14 + 75 * A ** 2 / 7 + 5 * A ** 3 / 2) / C
    c8 = 31 / 6930 + 128 * A / 45045 + (6 / 7 + 15 * A / 7 + 12 * A ** 2 / 7 + 5 * A ** 3 / 11) / C
    c9 = 533 / 30240 + 653 * A / 73920 + (1 / 2 + 33 * A / 14 + 39 * A ** 2 / 28 + 25 * A ** 3 / 84) / C
    c10 = 29 / 3780 + 3 * A / 704 - (1 / 2 + 33 * A / 14 + 81 * A ** 2 / 28 + 13 * A ** 3 / 12) / C
    c11 = 31 / 6048 + 1763 * A / 665280 + (1 / 2 + 6 * A / 7 + 15 * A ** 2 / 28 + 5 * A ** 3 / 42) / C
    c12 = 1 / 2925 + 71 * A / 300300 + (8 / 35 + 18 * A / 35 + 156 * A ** 2 / 385 + 6 * A ** 3 / 55) / C
    c13 = 761 / 831600 + 937 * A / 1663200 + (1 / 35 + 6 * A / 35 + 11 * A ** 2 / 70 + 3 * A ** 3 / 70) / C
    c14 = 197 / 415800 + 103 * A / 332640 - (1 / 35 + 6 * A / 35 + 17 * A ** 2 / 70 + A ** 3 / 10) / C
    c15 = 233 / 831600 + 97 * A / 554400 + (1 / 35 + 3 * A / 35 + A ** 2 / 14 + 2 * A ** 3 / 105) / C
    c16 = c1 * c7 * c12 + 2 * c2 * c8 * c3 - (c3 ** 2 * c7 + c8 ** 2 * c1 + c2 ** 2 * c12)

    def first(a, p, q):                                 # Cramer's rule: C17..C19, C20..C22, C23..C25 of (C4, C9, C13) ...
        return (a * c7 * c12 + c2 * c8 * q + c3 * c8 * p - (q * c7 * c3 + c8 ** 2 * a + c12 * c2 * p)) / c16

    def second(a, p, q):
        return (c1 * p * c12 + a * c8 * c3 + c3 * q * c2 - (c3 ** 2 * p + q * c8 * c1 + c12 * a * c2)) / c16

    def third(a, p, q):
        return (c1 * c7 * q + c2 * p * c3 + a * c8 * c2 - (c3 * c7 * a + c8 * p * c1 + c2 ** 2 * q)) / c16
    c17, c18, c19 = first(c4, c9, c13), first(c5, c10, c14), first(c6, c11, c15)
    c20, c21, c22 = second(c4, c9, c13), second(c5, c10, c14), second(c6, c11, c15)
    c23, c24, c25 = third(c4, c9, c13), third(c5, c10, c14), third(c6, c11, c15)
    c26, c29, c30 = -(C / 4) ** 0.25, -(C / 4) ** 0.5, -(C / 4) ** 0.75
    c27, c28 = c20 - c17 - 5 / 12 + c17 * c26, c22 - c19 - 1 / 12 + c19 * c26
    c31, c32 = 3 * A / 2 - c17 * c30, 1 / 2 - c19 * c30
    c33 = 0.5 * c26 * c32 + c28 * c31 * c29 - (0.5 * c30 * c28 + c32 * c27 * c29)
    c34, c35 = 1 / 12 + c18 - c21 - c18 * c26, -c18 * (C / 4) ** 0.75
    c36 = (c28 * c35 * c29 - c32 * c34 * c29) / c33
    c37 = (0.5 * c26 * c35 + c34 * c31 * c29 - (0.5 * c30 * c34 + c35 * c27 * c29)) / c33
    e1, e2, e3 = c17 * c36 + c18 + c19 * c37, c20 * c36 + c21 + c22 * c37, c23 * c36 + c24 + c25 * c37
    e4 = 1 / 4 + c37 / 12 + c36 / 4 - e3 / 5 - 3 * e2 / 2 - e1
    e5 = e1 * (1 / 2 + A / 6) + e2 * (1 / 4 + 11 * A / 84) + e3 * (1 / 70 + A / 105)
    e6 = e5 - c36 * (7 / 120 + A / 36 + 3 * A / C) - 1 / 40 - A / 72 - c37 * (1 / 60 + A / 120 + 1 / C)
    nF, nV = (C / 2.73) ** 0.25 * (1 + A) ** 3 / C, (2.73 / C) ** 0.25 * (1 + A) ** 3
    FL = -(c18 * (1 / 2 + A / 6) + c21 * (1 / 4 + 11 * A / 84) + c24 * (1 / 70 + A / 105) - (1 / 40 + A / 72)) / nF
    VL = (1 / 4 - c24 / 5 - 3 * c21 / 2 - c18) / nV
    return -e6 / nF, e4 / nV, max(1.0, c36 / (1 + A)), FL, VL


@calculator("flange", "Bolted flange with gasket (ASME VIII-1 Appendix 2)")
class FlangeCalc:
    """Bolted flange joint with a gasket after ASME BPVC Section VIII Division 1, Mandatory Appendix 2 (Taylor-Forge
    method): the gasket seating and operating bolt loads, the required against the actual bolt area, the flange moments
    of gasket seating and operation and the flange stresses (longitudinal hub S_H, radial S_R, tangential S_T) with the
    factors F, V, f, T, U, Y, Z from their closed forms, checked against the allowable stresses, and the rigidity index of
    2-14. An integral weld neck flange, a loose ring flange without a hub or a loose flange with a hub."""
    P: float = sfield(unit="MPa", min=0.0, help="design internal pressure")
    A: float = sfield(unit="mm", min=0.0, help="outside diameter of the flange")
    B: float = sfield(unit="mm", min=0.0, help="inside diameter of the flange")
    C: float = sfield(unit="mm", min=0.0, help="bolt circle diameter")
    t: float = sfield(unit="mm", min=0.0, help="flange thickness")
    G_o: float = sfield(unit="mm", min=0.0, help="outside diameter of the gasket contact face")
    N: float = sfield(unit="mm", min=0.0, help="radial width of the gasket contact face")
    n_bolts: int = sfield(min=1, help="number of bolts")
    bolt_d: float = sfield(unit="mm", min=0.0, help="nominal bolt diameter (ISO metric coarse thread)")
    S_a: float = sfield(unit="MPa", min=0.0, help="allowable bolt stress at ambient temperature")
    S_b: float = sfield(unit="MPa", min=0.0, help="allowable bolt stress at design temperature")
    S_fa: float = sfield(unit="MPa", min=0.0, help="allowable flange stress at ambient temperature (gasket seating)")
    S_fo: float = sfield(unit="MPa", min=0.0, help="allowable flange stress at design temperature (operating)")
    flange_type: str = sfield("integral", choices=("integral", "loose_ring", "loose_hub"),
                              help="integral = weld neck flange with a tapered hub; loose_ring = ring without a hub; "
                                   "loose_hub = loose flange with a hub (lap joint, or a slip-on flange calculated as loose)")
    g0: float | None = sfield(None, unit="mm", min=0.0, help="integral, loose_hub: hub thickness at the small end (pipe wall)")
    g1: float | None = sfield(None, unit="mm", min=0.0, help="integral, loose_hub: hub thickness at the back of the flange")
    h: float | None = sfield(None, unit="mm", min=0.0, help="integral, loose_hub: hub length")
    S_na: float | None = sfield(None, unit="MPa", min=0.0, help="integral: allowable stress of the neck or pipe welded to the hub "
                                                               "at ambient temperature (None = its limit S_H <= 2.5 S_n is not checked)")
    S_no: float | None = sfield(None, unit="MPa", min=0.0, help="integral: allowable stress of the neck or pipe welded to the hub "
                                                               "at design temperature (None = its limit S_H <= 2.5 S_n is not checked)")
    gasket: str = sfield("spiral_wound_stainless", choices=(*GASKETS, "custom"),
                         help="gasket type of ASME table 2-5.1 (custom = give m and y)")
    m: float | None = sfield(None, min=0.0, help="gasket factor (None = from the gasket type)")
    y: float | None = sfield(None, unit="MPa", min=0.0, help="gasket seating stress (None = from the gasket type)")
    b0: float | None = sfield(None, unit="mm", min=0.0, help="basic gasket seating width (None = N/2, flat facing)")
    bolt_area: float | None = sfield(None, unit="mm^2", min=0.0, help="root area of one bolt (None = ISO metric coarse)")
    E_a: float = sfield(2.0e5, unit="MPa", min=0.0, help="flange modulus at ambient temperature (rigidity index)")
    E_o: float | None = sfield(None, unit="MPa", min=0.0, help="flange modulus at design temperature (None = E_a)")

    def _geometry(self):
        G_i = self.G_o - 2 * self.N
        if not (self.B < self.A and self.B <= G_i < self.G_o < self.C < self.A):
            raise SchemaError("give B <= gasket ID (G_o - 2 N) < G_o < C < A")
        if self.flange_type != "loose_ring" and (None in (self.g0, self.g1, self.h) or self.g1 < self.g0
                                                 or self.B + 2 * self.g1 >= self.C):
            raise SchemaError(f"{self.flange_type}: give g0 <= g1 and h, with B + 2 g1 < C")
        if self.bolt_area is None and self.bolt_d not in PITCH:
            raise SchemaError(f"bolt_d: no ISO coarse thread M{self.bolt_d:g} (give bolt_area or one of "
                              f"{', '.join(f'M{d}' for d in PITCH)})")
        if self.gasket == "custom" and (self.m is None or self.y is None):
            raise SchemaError("custom gasket: give m and y")

    def run(self) -> dict:
        self._geometry()
        m0, y0 = GASKETS.get(self.gasket, (None, None))
        m = self.m if self.m is not None else m0
        y = self.y if self.y is not None else y0 * PSI
        b0 = self.b0 if self.b0 is not None else self.N / 2
        b = b0 if b0 <= 6 else 0.5 * math.sqrt(25.4 * b0)
        G = self.G_o - self.N if b0 <= 6 else self.G_o - 2 * b
        P, B, C, t = self.P, self.B, self.C, self.t
        H, Hp = math.pi / 4 * G * G * P, 2 * b * math.pi * G * m * P
        Wm1, Wm2 = H + Hp, math.pi * b * G * y
        Am = max(Wm1 / self.S_b, Wm2 / self.S_a)
        a1 = self.bolt_area or math.pi / 4 * (self.bolt_d - 1.22687 * PITCH[self.bolt_d]) ** 2
        Ab = self.n_bolts * a1
        W = (Am + Ab) * self.S_a / 2
        HD, HG, HT = math.pi / 4 * B * B * P, Wm1 - H, H - math.pi / 4 * B * B * P
        hG = (C - G) / 2
        integral = self.flange_type == "integral"
        hub = self.flange_type != "loose_ring"            # stresses of a hubbed flange (integral or loose_hub)
        if integral:
            R = (C - B) / 2 - self.g1
            hD, hT = R + self.g1 / 2, (R + self.g1 + hG) / 2
        else:
            hD = (C - B) / 2
            hT = (hD + hG) / 2
        Mo, Ms = HD * hD + HT * hT + HG * hG, W * hG
        K = self.A / B
        T, U, Y, Z = k_factors(K)
        res = {"b0": b0, "b": b, "G": G, "m": m, "y": y, "H": H, "H_p": Hp, "W_m1": Wm1, "W_m2": Wm2, "A_m": Am,
               "A_b": Ab, "W": W, "H_D": HD, "H_G": HG, "H_T": HT, "h_D": hD, "h_G": hG, "h_T": hT, "M_o": Mo,
               "M_seating": Ms, "K": K, "T": T, "U": U, "Y": Y, "Z": Z}
        E_o = self.E_o or self.E_a
        rows = [Row("bolt_area", "A_m <= A_b (required bolt area, 2-5)", Am, Ab, "mm^2")]
        if hub:
            g0, g1 = self.g0, self.g1
            h0 = math.sqrt(B * g0)
            if integral:
                F, V, f = fvf_integral(g1 / g0, self.h / h0)
                res.update(F=F, V=V)
            else:                                        # loose with a hub: F_L, V_L, f = 1, K_L = 0.2 (2-7, 2-14)
                F, V = fv_loose(g1 / g0, self.h / h0)
                f = 1.0
                res.update(F_L=F, V_L=V)
            KJ = 0.3 if integral else 0.2
            e, d = F / h0, U * h0 * g0 ** 2 / V
            L = (t * e + 1) / T + t ** 3 / d
            res.update(h0=h0, f=f, e=e, d=d, L=L)

            def stresses(M, E):
                SR = (1.33 * t * e + 1) * M / (L * t * t * B)
                return {"S_H": f * M / (L * g1 * g1 * B), "S_R": SR, "S_T": Y * M / (t * t * B) - Z * SR,
                        "J": 52.14 * V * M / (L * E * g0 ** 2 * KJ * h0)}
        else:
            def stresses(M, E):
                return {"S_H": 0.0, "S_R": 0.0, "S_T": Y * M / (t * t * B), "J": 109.4 * M / (E * t ** 3 * 0.2 * math.log(K))}
        res["operating"], res["seating"] = stresses(Mo, E_o), stresses(Ms, self.E_a)
        open_neck = []                                   # 2-8: S_H <= 2.5 S_n of the neck welded to an integral hub
        for case, Sf, Sn, name in (("operating", self.S_fo, self.S_no, "S_no"), ("seating", self.S_fa, self.S_na, "S_na")):
            s = res[case]
            if hub:
                neck = integral and Sn is not None
                if integral and not neck and s["S_H"] > 0:
                    open_neck.append(f"{name} >= {s['S_H'] / 2.5:.4g} MPa")
                rows += [Row(f"{case}_S_H", f"S_H <= {'min(1.5 S_f, 2.5 S_n)' if neck else '1.5 S_f'} ({case})", s["S_H"],
                             min(1.5 * Sf, 2.5 * Sn) if neck else 1.5 * Sf, "MPa"),
                         Row(f"{case}_S_R", f"S_R <= S_f ({case})", s["S_R"], Sf, "MPa"),
                         Row(f"{case}_S_HR", f"(S_H + S_R) / 2 <= S_f ({case})", (s["S_H"] + s["S_R"]) / 2, Sf, "MPa"),
                         Row(f"{case}_S_HT", f"(S_H + S_T) / 2 <= S_f ({case})", (s["S_H"] + s["S_T"]) / 2, Sf, "MPa")]
            rows += [Row(f"{case}_S_T", f"S_T <= S_f ({case})", s["S_T"], Sf, "MPa"),
                     Row(f"{case}_rigidity", f"J <= 1 (rigidity index 2-14, {case})", s["J"], 1.0, "-")]
        N_min = Ab * self.S_a / (2 * y * math.pi * G) if y else 0.0
        res["N_min"] = N_min
        rows.append(Row("gasket_width", "N_min <= N (gasket not crushed, 2-5 footnote)", N_min, self.N, "mm", counts=False))
        tol = 1e-9 * max(Wm1, Wm2, 1.0)
        checks = [check_item("H_D + H_T + H_G - W_m1", HD + HT + HG - Wm1, tol),
                  check_item("A_m S_b - W_m1 >= 0", Wm1 - Am * self.S_b, tol, signed=True),
                  check_item("A_m S_a - W_m2 >= 0", Wm2 - Am * self.S_a, tol, signed=True)]
        if hub:                                          # the stresses back from the moment: M = S_T t^2 B / Y + Z S_R ...
            s = res["operating"]
            checks.append(check_item("(S_T + Z S_R) t^2 B / (Y M_o) - 1", (s["S_T"] + Z * s["S_R"]) * t * t * B / (Y * Mo) - 1
                                     if Mo else 0.0, 1e-12))
        mpa = {k: "MPa" for k in ("S_H", "S_R", "S_T")} | {"J": "-"}
        units = {"b0": "mm", "b": "mm", "G": "mm", "m": "-", "y": "MPa", "H": "N", "H_p": "N", "W_m1": "N", "W_m2": "N",
                 "A_m": "mm^2", "A_b": "mm^2", "W": "N", "H_D": "N", "H_G": "N", "H_T": "N", "h_D": "mm", "h_G": "mm",
                 "h_T": "mm", "M_o": "N mm", "M_seating": "N mm", "K": "-", "T": "-", "U": "-", "Y": "-", "Z": "-",
                 "h0": "mm", "F": "-", "V": "-", "F_L": "-", "V_L": "-", "f": "-", "e": "1/mm", "d": "mm^3", "L": "-", "N_min": "mm",
                 "operating": mpa, "seating": mpa}
        warns = []
        if open_neck:
            warns.append(f"the limit S_H <= 2.5 S_n of the neck welded to the hub is not checked (give S_na, S_no); it holds for "
                         f"{', '.join(open_neck)}")
        if hub and B < 20 * self.g1:
            warns.append("B < 20 g1: ASME allows B1 = B + g1 in place of B in S_H (not used here, conservative)")
        if self.gasket.startswith("ring_joint") and self.b0 is None:
            warns.append("ring joint: give b0 = w/8 (facing sketch 6); N/2 of a flat facing is used")
        return {"results": res, "units": units, "warnings": warns, "checks": rows, "self_check": checks,
                "method": ["ASME BPVC VIII-1 Mandatory Appendix 2 (Taylor-Forge): W_m1 = pi/4 G^2 P + 2 b pi G m P, "
                           "W_m2 = pi b G y, A_m = max(W_m1 / S_b, W_m2 / S_a), W = (A_m + A_b) S_a / 2",
                           "M_o = H_D h_D + H_T h_T + H_G h_G (operating), M_o' = W h_G (seating)",
                           ("integral" if integral else "loose with a hub (e = F_L / h0, d = U h0 g0^2 / V_L, f = 1)")
                           + ": S_H = f M / (L g1^2 B), S_R = (1.33 t e + 1) M / (L t^2 B), S_T = Y M / (t^2 B) - Z S_R"
                           if hub else "loose ring: S_T = Y M / (t^2 B), S_H = S_R = 0",
                           "T, U, Y, Z (fig. 2-7.1) and F, V, f / F_L, V_L (table 2-7.6) by their closed forms; rigidity J "
                           "of 2-14 (K_I = 0.3, K_L = 0.2)"],
                "validity": {"theory": "ASME VIII-1 Appendix 2: elastic flange ring and hub, internal pressure only "
                                       "(no external moments or axial forces), raised / flat face (b0 = N/2)",
                             "type": {"integral": "integral weld neck flange", "loose_ring": "loose ring flange without a hub",
                                      "loose_hub": "loose flange with a hub"}[self.flange_type]}}
