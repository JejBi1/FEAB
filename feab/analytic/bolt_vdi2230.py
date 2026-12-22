"""Bolted joint by VDI 2230 Part 1 (2015): concentric clamping and loading, a plain joint description (no CAD positions).

Compliances: bolt pieces (head, shank, free and engaged thread, nut or internal thread); clamped parts by the deformation
cone, tan(phi) from the guideline formulas (through-bolt DSV / tapped ESV) with y = D_A / d_W. The cone of the head and
the cone of the nut side (own bearing diameters, the same angle) meet at D_A,Gr; the compliance is integrated exactly layer
by layer (own E per layer, a sleeve where the cone reaches D_A). Equal bearing diameters and one material give the
closed formulas of the guideline (checked in `self_check`). Reference: VDI 2230-1:2015 annex B1 as computed by HEXAGON
SR1+ (tests/test_analytic_bolts.py).

Units mm, N, MPa, N mm (also the tightening torque), 1/K, K.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from functools import cache
from itertools import accumulate
from pathlib import Path

from feab.analytic import fasteners as fs
from feab.analytic.checks import Row, check_item
from feab.model.schema import SchemaError, field

EMBEDDING = {"<10": (3.0, 2.5, 1.5), "10-40": (3.0, 3.0, 2.0), "40-160": (3.0, 4.0, 3.0)}  # um: thread, bearing face, interface (table 5)
# the same with a transverse load on the joint (the column "tension / compression and bending with shear" of the table)
EMBEDDING_SHEAR = {"<10": (3.0, 3.0, 2.0), "10-40": (3.0, 4.5, 2.5), "40-160": (3.0, 6.5, 3.5)}
K_TAU = 0.5                       # reduction of the torsional stress in service (VDI 2230, R8)
N_D = 2e6                         # cycles at the fatigue limit of the bolt
METHOD = "VDI 2230 Part 1:2015, concentric clamping and loading"
N_TABLE = Path(__file__).with_name("data") / "vdi2230_load_introduction.json"
JOINT_TYPES = ("SV1", "SV2", "SV3", "SV4", "SV5", "SV6")
ESV_TYPES = ("SV1", "SV2", "SV4")  # a tapped joint (ESV) is one of these, the threaded part as the lower plate
RM_MAX_FACTOR = 1.2               # R_m,max = 1.2 R_m,min (VDI 2230 convention as computed by HEXAGON; ISO 898-1 gives R_m,min only)
M_ZU_P = 2.0                      # length allowance m_zu = 2 P: m_ges = m_eff + m_zu (VDI 2230-1:2015, eq. (213))
M_ZU_SOURCE = ("m_zu = 2 P: VDI 2230-1:2015, 5.5.5, eq. (213) changed m_zu from 1.2 P to 2 P (errata of F. Ruoss, HEXAGON, "
               "https://www.hexagon.de/rs/vdi2230f.pdf); HEXAGON SR1+ subtracts 2.0 P from the available length (example B1)")
SMALL_N = 0.2
NUT_CLASSES = ("04", "05", "5", "6", "8", "10", "12")   # ISO 898-2:2022 (04, 05 = thin nuts, style 0)
FULL_NUT_CLASSES = (5, 6, 8, 10, 12)                     # regular (style 1) and high (style 2) nuts
NUT_SCOPE_D = (5.0, 39.0)                                # ISO 898-2: nuts M5 ... M39
NUT_SOURCE = ("ISO 898-2:2022, 5.2.1 and clause 6, table 2: a regular (style 1) or high (style 2) nut of class 5, 6, 8, 10, "
              "12 mates with bolts up to 5.8, 6.8, 8.8, 10.9, 12.9; a nut of a higher class can replace one of a lower "
              "class; thin nuts (style 0, classes 04, 05) are not designed to prevent thread stripping. ISO/TR 16224: "
              "design criteria of ISO 898-2 nuts so that stripping is prevented under static tensile overload. "
              "(ISO 898-2:2012 and VDI 2230-1:2015, 5.5.5 not verified)")
NUT_EXEMPT = ("informative: a standard nut of ISO 898-2 (style 1 or 2, coarse thread, class not below the bolt class) is "
              "designed so that the bolt breaks before the thread strips; " + NUT_SOURCE)
CLASSIC = ("n = 1: the working load acts at the head and at the nut, as in the classic method: Cernoch S.: Strojne "
           "technicka prirucka, 12th ed., SNTL 1968, vol. 1, pp. 518-519, and Leinveber J., Vavra P.: Strojnicke tabulky, "
           "6th ed., Albra 2017, p. 403 (F0 = F (psi + c1 / (c1 + c2)))")


@dataclass
class Layer:
    t: float = field(unit="mm", min=0.0, help="thickness (a washer is a layer too)")
    E: float = field(unit="MPa", min=0.0)
    alpha: float = field(0.0, unit="1/K", help="thermal expansion (for the thermal preload change)")


@dataclass
class BoltMaterialInput:
    """A bolt material outside the ISO classes (A286, titanium, Inconel ...)."""
    Rm: float = field(unit="MPa", min=0.0)
    Rp02: float = field(unit="MPa", min=0.0)
    E: float = field(unit="MPa", min=0.0)
    alpha: float = field(unit="1/K")
    tau_ratio: float = field(0.6, min=0.0, max=1.0, help="shear strength / Rm (thread stripping)")
    name: str = "custom"


@dataclass
class LoadIntroductionInput:
    """Data for the load introduction factor n from table 2 of VDI 2230 Part 1:2015 (section 5.2.2.2)."""
    joint_type: str = field(choices=JOINT_TYPES, help="joint type of VDI 2230 picture 22 (tapped joint: SV1, SV2 or SV4)")
    h: float = field(unit="mm", min=0.0, help="height between head and nut, usually l_K; tapped joint: upper plate only; "
                     "no sleeves")
    l_A: float = field(0.0, unit="mm", min=0.0, help="basic solid to the load introduction point (0 = concentric)")
    a_k: float = field(0.0, unit="mm", min=0.0, help="edge of the preloading area to the load introduction point")

    def validate(self):
        if self.h <= 0:
            raise SchemaError("load_introduction_table.h: give the positive height h")


@dataclass
class BoltJointInput:
    """Plain description of one bolted joint for VDI 2230 (concentric); the grip is the list of clamped layers."""
    d: float = field(unit="mm", min=0.0, help="nominal thread diameter")
    layers: list[Layer] = field(default_factory=list, help="clamped layers from the head side; grip l_K = sum of t")
    pitch: float | None = field(None, unit="mm", help="None = ISO 261 coarse")
    bolt_class: str = field("8.8", help="ISO 898-1 / ISO 3506-1 class (ignored with bolt_material)")
    bolt_material: BoltMaterialInput | None = None
    head: str = field("hex", choices=("hex", "socket"))
    connection: str = field("nut", choices=("nut", "tapped"))
    d_W: float | None = field(None, unit="mm", help="bearing diameter of the head (None = table d_w)")
    d_W_nut: float | None = field(None, unit="mm", help="bearing diameter at the nut side (nut: None = table; "
                                  "tapped: None = ESV cone into the threaded part, a value = bearing face as VDI B1)")
    d_h: float | None = field(None, unit="mm", help="hole diameter (None = ISO 273 medium)")
    D_A: float | None = field(None, unit="mm", help="outside diameter of the basic solid (None = wide plate, "
                              "y self-consistent D_A,Gr / d_W)")
    shank: list[tuple[float, float]] = field(default_factory=list, unit="mm",
                                             help="unthreaded pieces inside the grip [(length, diameter)]")
    E_M: float | None = field(None, unit="MPa", help="E of the nut / threaded part (None = E of the bolt)")
    mu_G: float = field(0.12, min=0.0, help="thread friction (minimum)")
    mu_K: float = field(0.12, min=0.0, help="head bearing friction (minimum)")
    mu_T: float = field(0.15, min=0.0, help="interface friction for slip")
    q_F: int = field(1, min=1, help="number of friction interfaces")
    nu: float = field(0.9, min=0.0, max=1.0, help="utilization of Rp0.2 in tightening")
    alpha_A: float = field(1.6, min=1.0, help="tightening factor F_M,max / F_M,min")
    preload: str = field("F_Mzul", choices=("F_Mzul", "force", "torque"), help="F_M,max = F_M,zul, or given")
    preload_value: float = field(0.0, help="F_M,max [N] or the tightening torque M_A [N mm]")
    f_Z: float | None = field(None, unit="mm", help="embedding (None = table by roughness)")
    roughness: str = field("10-40", choices=tuple(EMBEDDING), help="Rz class [um] for the embedding table")
    n: float | None = field(None, min=0.0, max=1.0, help="load introduction factor, given directly (or use the table)")
    load_introduction_table: LoadIntroductionInput | None = field(None, help="n from VDI 2230 table 2 (joint type, h, "
                                                                  "l_A, a_k) instead of n")
    load_introduction: str = field("vdi2230", choices=("vdi2230", "classic"),
                                   help="classic = n 1 (load at head and nut, Cernoch / Strojnicke tabulky)")
    F_A: float = field(0.0, unit="N", help="axial working load, maximum (> 0 opens the joint)")
    F_A_min: float = field(0.0, unit="N", help="axial working load, minimum (fatigue)")
    F_Q: float = field(0.0, unit="N", help="transverse load")
    M_b: float = field(0.0, unit="N mm", help="largest bending moment of the bolt, in phase with F_A: counts in the "
                       "fatigue row; the static bending row is informative")
    F_K_req: float = field(0.0, unit="N", help="required clamp force (sealing etc.)")
    dT: list[tuple[float, float]] = field(default_factory=lambda: [(0.0, 0.0)], unit="K",
                                          help="temperature changes from assembly [(bolt, clamped parts)] per case")
    p_G: float | None = field(None, unit="MPa", help="limiting surface pressure under the head / nut")
    rolled: str = field("before", choices=("before", "after"), help="thread rolled before / after heat treatment")
    m_engaged: float | None = field(None, unit="mm", help="thread engagement length (None = nut height / not assessed); "
                                    "with a nut, a given length makes the stripping rows count")
    Rm_M: float | None = field(None, unit="MPa", help="Rm of the internal thread (None = from the nut class); with a nut, "
                               "a given value makes the stripping rows count")
    nut_class: str | None = field(None, help="ISO 898-2 nut class 04, 05, 5, 6, 8, 10, 12 (None = the class matching the "
                                  "bolt class: 8 for 8.8, 10 for 10.9, 12 for 12.9)")
    nut_style: str = field("regular", choices=("regular", "high", "thin"),
                           help="regular = style 1 (ISO 4032), high = style 2 (ISO 4033), thin = style 0 (ISO 4035)")
    Rm_max: float | None = field(None, unit="MPa", min=0.0, help="upper tensile strength of the bolt for the "
                                 "engagement length (None = 1.2 Rm,min)")
    tau_ratio_M: float = field(0.65, min=0.0, max=1.0, help="shear strength / Rm of the internal thread")
    S_G_min: float = field(1.2, min=0.0, help="slip safety (1.2 static, 1.8 alternating)")
    S_D_min: float = field(1.2, min=0.0, help="fatigue safety")

    def validate(self):
        if not self.layers:
            raise SchemaError("layers: give at least one clamped layer")
        if self.preload != "F_Mzul" and self.preload_value <= 0:
            raise SchemaError("preload_value: a positive force or torque is required")
        given = [k for k, v in (("n", self.n), ("load_introduction_table", self.load_introduction_table)) if v is not None]
        if self.load_introduction == "classic":
            if given:
                raise SchemaError(f"{given[0]}: load_introduction 'classic' sets n = 1; do not give n or the table")
        elif not given:
            raise SchemaError("n: give the load introduction factor n (0 ... 1) or load_introduction_table (joint type "
                              "SV1 ... SV6, h, l_A, a_k), or set load_introduction to 'classic' (n = 1)")
        elif len(given) == 2:
            raise SchemaError("n: give n or load_introduction_table, not both")
        if self.nut_class is not None:
            if self.nut_class not in NUT_CLASSES:
                raise SchemaError(f"nut_class: {self.nut_class!r} is not an ISO 898-2 class ({', '.join(NUT_CLASSES)})")
            if (self.nut_class in ("04", "05")) != (self.nut_style == "thin"):
                raise SchemaError("nut_class: classes 04 and 05 are thin nuts (style 0) and a thin nut has class 04 or 05; "
                                  "set nut_style and nut_class together")
        t = self.load_introduction_table
        if t is not None and self.connection == "tapped" and t.joint_type not in ESV_TYPES:
            raise SchemaError(f"load_introduction_table.joint_type: {t.joint_type} is not a type of a tapped joint "
                              f"(use {', '.join(ESV_TYPES)})")


# ------------------------------------------------------------------------------------------------ pieces
def material(j: BoltJointInput) -> fs.BoltMaterial:
    m = j.bolt_material
    if m is None:
        return fs.strength_class(j.bolt_class, j.d)
    return fs.custom_material(m.Rm, m.Rp02, m.E, m.alpha, m.tau_ratio, m.name)


@cache
def n_table() -> dict:
    return json.loads(N_TABLE.read_text(encoding="utf-8"))


def table_n(joint_type: str, h: float, l_A: float, a_k: float) -> dict:
    """n from VDI 2230-1:2015 table 2: bilinear interpolation in (l_A/h, a_k/h); ratios above the last column ('>= 0.3',
    '>= 0.5') take that column. Negative values and h <= 0 are refused."""
    if not h > 0 or l_A < 0 or a_k < 0:
        raise SchemaError(f"load introduction: need h > 0, l_A >= 0, a_k >= 0 (h = {h:g}, l_A = {l_A:g}, a_k = {a_k:g})")
    t = n_table()
    if joint_type not in t["rows"]:
        raise SchemaError(f"unknown joint type {joint_type!r} ({', '.join(t['rows'])})")
    gx, gy, rows = t["lA_h"], t["ak_h"], t["rows"][joint_type]
    x0, y0 = l_A / h, a_k / h
    x, y = min(x0, gx[-1]), min(y0, gy[-1])

    def cell(g, v):
        i = max(k for k in range(len(g) - 1) if g[k] <= v)
        return i, (v - g[i]) / (g[i + 1] - g[i])

    i, u = cell(gx, x)
    k, w = cell(gy, y)
    c = (rows[i][k], rows[i][k + 1], rows[i + 1][k], rows[i + 1][k + 1])
    n = (1 - u) * (1 - w) * c[0] + (1 - u) * w * c[1] + u * (1 - w) * c[2] + u * w * c[3]
    return {"n": n, "joint_type": joint_type, "h": h, "l_A": l_A, "a_k": a_k, "l_A/h": x0, "a_k/h": y0,
            "clipped": {"l_A/h": x0 > gx[-1], "a_k/h": y0 > gy[-1]},
            "corners": {"l_A/h": (gx[i], gx[i + 1]), "a_k/h": (gy[k], gy[k + 1]), "n": c}}


def load_introduction(j: BoltJointInput, l_K: float) -> tuple[float, dict, list[str]]:
    """(n, its origin, warnings): given n, VDI 2230 table 2, or the classic n = 1."""
    warns = []
    if j.load_introduction == "classic":
        n, src = 1.0, {"source": "classic", "note": CLASSIC}
    elif j.n is not None:
        n, src = j.n, {"source": "input", "note": "n given by the user"}
    else:
        t = j.load_introduction_table
        if t is None:
            raise SchemaError("n: give n or load_introduction_table")
        r = table_n(t.joint_type, t.h, t.l_A, t.a_k)
        n = r.pop("n")
        src = {"source": "table", "table": n_table()["title"], "data_source": n_table()["source"],
               "data_note": n_table()["note"], **r}
        if len({L.E for L in j.layers}) > 1:
            warns.append("load introduction: the clamped layers have different E; table 2 of VDI 2230 is for a "
                         "homogeneous block, n is approximate")
        if any(r["clipped"].values()):
            warns.append("load introduction: a ratio is above the last column of table 2; the last column is used")
    src.update({"n": n, "load_introduction_height": n * l_K})
    if n <= SMALL_N:
        warns.append(f"load introduction factor n = {n:.3g} <= {SMALL_N:g}: the joint can open; the simplified method of "
                     "VDI 2230 can be outside its limits (section 5.2.2.2)")
    if j.M_b:
        warns.append("load introduction: n and Phi_n are for concentric clamping and loading; they are not applied to M_b "
                     "(eccentric loading is not implemented); M_b counts in the fatigue row only")
    return n, src, warns


def bearing(j: BoltJointInput) -> tuple[float, float | None, float]:
    """(d_W head, d_W nut side or None = ESV, d_h)."""
    dWh = j.d_W if j.d_W is not None else fs.head(j.d, j.head)["dw"]
    dWn = j.d_W_nut
    if dWn is None and j.connection == "nut":
        dWn = fs.nut(j.d)["dw"]
    dh = j.d_h if j.d_h is not None else fs.clearance(j.d)
    if dh >= min(dWh, dWn or dWh):
        raise SchemaError(f"d_h = {dh:g} mm must be smaller than the bearing diameters")
    return dWh, dWn, dh


def bolt_compliance(th: fs.Thread, E_S: float, E_M: float, lK: float, l_SK: float, shank, tapped: bool) -> dict:
    """delta_S pieces [mm/N] (VDI 2230, 5.1.1): head l_SK / E A_N, shank pieces, free thread l / E A_d3, engaged thread
    0.5 d / E A_d3, nut 0.4 d (tapped 0.33 d) / E_M A_N."""
    l_free = lK - sum(L for L, _ in shank)
    if l_free < -1e-9:
        raise SchemaError(f"shank pieces ({lK - l_free:g} mm) are longer than the grip l_K = {lK:g} mm")
    p = {"head": l_SK / (E_S * th.AN)}
    for i, (L, dd) in enumerate(shank):
        p[f"shank {i + 1}"] = L / (E_S * math.pi / 4 * dd ** 2)
    p["free thread"] = max(l_free, 0.0) / (E_S * th.Ad3)
    p["engaged thread"] = 0.5 * th.d / (E_S * th.Ad3)
    p["nut / internal thread"] = (0.33 if tapped else 0.4) * th.d / (E_M * th.AN)
    return p


def tan_phi(dW: float, lK: float, y: float, esv: bool) -> float:
    """Cone angle (VDI 2230, 5.1.2.2): DSV 0.362 + 0.032 ln(beta_L / 2) + 0.153 ln y, ESV 0.348 + 0.013 ln beta_L
    + 0.193 ln y; beta_L = l_K / d_W, y = D_A / d_W."""
    b = lK / dW
    return 0.348 + 0.013 * math.log(b) + 0.193 * math.log(y) if esv else 0.362 + 0.032 * math.log(b / 2) + 0.153 * math.log(y)


def cone(dWh: float, dWn: float | None, dh: float, layers, D_A: float | None) -> dict:
    """Compliance of the clamped parts delta_P [mm/N] and the cone data. dWn None = ESV (w = 2, one cone)."""
    lK = sum(L.t for L in layers)
    esv = dWn is None
    dW, w = (dWh, 2.0) if esv else (0.5 * (dWh + dWn), 1.0)
    if D_A is not None:
        y, it = D_A / dW, 0
        t = tan_phi(dW, lK, y, esv)
    else:                                       # wide plate: y = D_A,Gr / d_W, fixed point (contraction, converged)
        y = 2.0
        for it in range(1, 201):
            t = tan_phi(dW, lK, y, esv)
            y_new = (dW + w * lK * t) / dW
            if abs(y_new - y) <= 1e-14 * y:
                break
            y = y_new
        else:
            raise SchemaError("cone angle iteration did not converge")
        y = y_new
        t = tan_phi(dW, lK, y, esv)
    D_Gr = dW + w * lK * t
    DA = math.inf if D_A is None else D_A

    def D(z):
        v = min(dWh + 2 * t * z, DA)
        return v if esv else min(v, dWn + 2 * t * (lK - z))

    cuts = {0.0, lK, (DA - dWh) / (2 * t) if D_A else 0.0}
    if not esv:
        cuts |= {(dWn - dWh + 2 * t * lK) / (4 * t), lK - (DA - dWn) / (2 * t) if D_A else 0.0}
    cuts.update(accumulate(L.t for L in layers))
    zs = sorted(c for c in cuts if 0.0 <= c <= lK)
    E_at = _layer_lookup(layers)
    delta = 0.0
    for a, b in zip(zs[:-1], zs[1:]):
        if b - a <= 1e-12 * lK:
            continue
        Da, Db = D(a), D(b)
        k = (Db - Da) / (b - a)
        E = E_at(0.5 * (a + b))
        if abs(k) < 1e-12:
            delta += 4 * (b - a) / (math.pi * E * (Da * Da - dh * dh))
        else:
            f = lambda x: math.log((x - dh) / (x + dh))  # noqa: E731
            delta += 4 / (math.pi * E * k * 2 * dh) * (f(Db) - f(Da))
    kind = "full cone" if DA >= D_Gr else ("cone + sleeve" if DA > max(dWh, dWn or 0.0) else "sleeve")
    return {"delta_P": delta, "tan_phi": t, "phi_deg": math.degrees(math.atan(t)), "D_A_Gr": D_Gr, "d_W": dW, "w": w,
            "y": y, "iterations": it, "model": kind, "l_K": lK}


def _layer_lookup(layers):
    ends = list(zip(accumulate(L.t for L in layers), (L.E for L in layers)))
    return lambda zz: next(E for zend, E in ends if zz <= zend + 1e-12)


def cone_closed_form(dW: float, dh: float, lK: float, E: float, w: float, t: float, DA: float) -> float:
    """The closed formulas of VDI 2230 (equal bearing diameters, one material): full cone, cone + sleeve."""
    G = dW + w * lK * t
    if DA >= G:
        return 2 * math.log((dW + dh) * (G - dh) / ((dW - dh) * (G + dh))) / (w * E * math.pi * dh * t)
    return (2 / (w * dh * t) * math.log((dW + dh) * (DA - dh) / ((dW - dh) * (DA + dh)))
            + 4 / (DA ** 2 - dh ** 2) * (lK - (DA - dW) / (w * t))) / (E * math.pi)


def embedding(j: BoltJointInput) -> float:
    """f_Z [mm]: given, or the VDI table by roughness (thread + bearing faces + inner interfaces); a transverse load F_Q
    takes the larger values of the table."""
    if j.f_Z is not None:
        return j.f_Z
    thr, bear, itf = (EMBEDDING_SHEAR if j.F_Q else EMBEDDING)[j.roughness]
    tapped = j.connection == "tapped"
    return (thr + (1 if tapped else 2) * bear + (len(j.layers) - 1 + (1 if tapped else 0)) * itf) * 1e-3


def preload_and_torque(th: fs.Thread, Rp02: float, d0: float, A0: float, nu: float, mu_G: float, mu_K: float,
                       D_Km: float) -> tuple[float, float, float]:
    """(F_M,zul, k_thr, torque factor k with M_A = F_M k): F_M,zul = A0 nu Rp / sqrt(1 + 3 [3/2 d2/d0 (P/(pi d2)
    + 1.155 mu_G)]^2), M_A = F_M (0.16 P + 0.58 d2 mu_G + mu_K D_Km / 2)."""
    k_thr = th.P / (math.pi * th.d2) + 1.155 * mu_G
    F_Mzul = A0 * nu * Rp02 / math.sqrt(1 + 3 * (1.5 * th.d2 / d0 * k_thr) ** 2)
    return F_Mzul, k_thr, 0.16 * th.P + 0.58 * th.d2 * mu_G + 0.5 * D_Km * mu_K


def thermal_change(dT_bolt: float, dT_parts: float, alpha_S: float, layers, delta_sum: float) -> float:
    """Thermal preload change dF_Vth [N], > 0 = LOSS: (alpha_S dT_S l_K - sum alpha_i t_i dT_P) / (delta_S + delta_P);
    E independent of the temperature."""
    lK = sum(L.t for L in layers)
    return (alpha_S * dT_bolt * lK - sum(L.alpha * L.t for L in layers) * dT_parts) / delta_sum


def fatigue_limit(d: float) -> float:
    """sigma_ASV = 0.85 (150 / d + 45) [MPa] (thread rolled before heat treatment, VDI 2230 R9)."""
    return 0.85 * (150.0 / d + 45.0)


def fatigue_limit_AS(d: float, rolled: str, F_Smean: float, A_s: float, Rp02: float) -> float:
    """sigma_AS [MPa] at the mean bolt force F_Smean = F_Vmax + mean of F_SA: sigma_ASV for a thread rolled before heat
    treatment, (2 - sigma_Sm / Rp0.2) sigma_ASV (sigma_Sm = F_Smean / A_s) for a thread rolled after it (VDI 2230 R9)."""
    sASV = fatigue_limit(d)
    return sASV if rolled == "before" else (2 - F_Smean / (A_s * Rp02)) * sASV


def fatigue_damage(sigma_a, counts, d: float, k: float = 3.0, k2: float = 5.0, sASV: float | None = None) -> float:
    """Miner damage on the bolt S-N curve: sigma_ASV at N_D = 2e6, slope k above, k2 (Haibach) below. `sASV` = the
    fatigue limit of the knee when it is not fatigue_limit(d) (`fatigue_limit_AS`)."""
    sASV = fatigue_limit(d) if sASV is None else sASV
    return sum(n / (N_D * (sASV / s) ** (k if s >= sASV else k2)) for s, n in zip(sigma_a, counts) if s > 0)


TAN30 = math.tan(math.radians(30.0))


def stripping(d: float, P: float, m_eff: float, Rm_S: float, tau_S: float, Rm_M: float, tau_M: float,
              s_nut: float | None, A_S: float, Rm_S_max: float | None = None) -> dict:
    """Thread stripping (VDI 2230 / Alexander 1977, nominal dimensions): shear areas per length A_SGM = pi d (m/P)
    [P/2 + (d - D2) tan 30], A_SGS = pi D1 (m/P) [P/2 + (d2 - D1) tan 30]; R_S = tau_BM A_SGM / (tau_BS A_SGS);
    C1 (nut dilation, s/d; 1 for a tapped hole), C2 / C3 (thread bending, Alexander polynomials, R_S clipped to
    0.4 ... 2.2); m_eff,min so that the bolt breaks (F_mS = Rm,max A_S, Rm,max = Rm_S_max or Rm_S) before the thread strips;
    m_ges,min = m_eff,min + m_zu with m_zu = 2 P (VDI 2230-1:2015, eq. (213)). The shear strengths and R_S use the
    minimum Rm_S. m_eff is the effective engaged length (given length - m_zu) for the stripping forces F_mGM, F_mGS."""
    th = fs.Thread(d, P)
    aM = math.pi * d / P * (P / 2 + (d - th.d2) * TAN30)
    aS = math.pi * th.d1 / P * (P / 2 + (th.d2 - th.d1) * TAN30)
    tBS, tBM = tau_S * Rm_S, tau_M * Rm_M
    R_S = tBM * aM / (tBS * aS)
    note = ""
    C1 = 1.0
    if s_nut:
        x = s_nut / d
        if x < 1.4:
            note, x = f"s/d = {x:.3g} < 1.4: C1 evaluated at 1.4", 1.4
        C1 = 1.0 if x >= 1.9 else -x ** 2 + 3.8 * x - 2.61
    r = min(max(R_S, 0.4), 2.2)
    C2 = 0.897 if r <= 1.0 else 5.594 - 13.682 * r + 14.107 * r ** 2 - 6.057 * r ** 3 + 0.9353 * r ** 4
    C3 = 0.897 if r >= 1.0 else 0.728 + 1.769 * r - 2.896 * r ** 2 + 1.296 * r ** 3
    fM, fS = tBM * aM * C1 * C3, tBS * aS * C1 * C2
    Rmax = Rm_S if Rm_S_max is None else Rm_S_max
    m_min = Rmax * A_S / min(fM, fS)
    return {"A_SGM": aM * m_eff, "A_SGS": aS * m_eff, "R_S": R_S, "C1": C1, "C2": C2, "C3": C3, "F_mGM": fM * m_eff,
            "F_mGS": fS * m_eff, "F_mS": Rmax * A_S, "Rm_max": Rmax, "m_eff_min": m_min, "m_zu": M_ZU_P * P, "m_ges_min": m_min + M_ZU_P * P,
            "m_zu_source": M_ZU_SOURCE,
            "governs": "internal thread" if fM <= fS else "bolt thread", "note": note}


# ------------------------------------------------------------------------------------------------ the joint
def joint_basics(j: BoltJointInput) -> dict:
    """Load-independent part: material, compliances, cone, embedding, assembly preload and torque."""
    th, mat = fs.thread(j.d, j.pitch), material(j)
    tapped = j.connection == "tapped"
    dWh, dWn, dh = bearing(j)
    lK = sum(L.t for L in j.layers)
    E_M = j.E_M if j.E_M is not None else mat.E
    l_SK = (0.4 if j.head == "socket" else 0.5) * j.d          # substitute head length (VDI 2230)
    pieces = bolt_compliance(th, mat.E, E_M, lK, l_SK, j.shank, tapped)
    dS = sum(pieces.values())
    c = cone(dWh, dWn, dh, j.layers, j.D_A)
    dP = c["delta_P"]
    dM = pieces["nut / internal thread"]
    phi_K = (dP + dM) / (dS + dP) if tapped else dP / (dS + dP)
    f_Z = embedding(j)
    d0 = min([th.ds] + [dd for _, dd in j.shank])
    A0 = math.pi / 4 * d0 ** 2
    F_Mzul, k_thr, k_M = preload_and_torque(th, mat.Rp02, d0, A0, j.nu, j.mu_G, j.mu_K, 0.5 * (dWh + dh))
    F_Mmax = {"F_Mzul": F_Mzul, "force": j.preload_value, "torque": j.preload_value / k_M}[j.preload]
    return {"th": th, "mat": mat, "d_W_head": dWh, "d_W_nut": dWn, "d_h": dh, "l_K": lK, "pieces": pieces, "delta_S": dS,
            "delta_M": dM, "cone": c, "delta_P": dP, "phi_K": phi_K, "f_Z": f_Z, "F_Z": f_Z / (dS + dP), "d0": d0, "A0": A0,
            "F_Mzul": F_Mzul, "k_thr": k_thr, "k_M": k_M, "F_Mmax": F_Mmax, "F_Mmin": F_Mmax / j.alpha_A,
            "M_A": F_Mmax * k_M, "A_p": math.pi / 4 * (min(dWh, dWn or dWh) ** 2 - dh * dh)}


def slip_clamp(F_Q: float, q_F: float, mu_T: float) -> float:
    """F_KQ = F_Q / (q_F mu_T): the clamp force that carries the transverse force by friction (VDI 2230 Part 1 R12)."""
    return F_Q / (q_F * mu_T) if F_Q else 0.0


def reduced_stress(b: dict, F_Smax: float) -> tuple[float, float, float]:
    """(sigma_z, tau, sigma_red,B) of the bolt at the working load F_S,max: the axial stress of the smallest cross section
    A_0, the thread torsion of the assembly preload F_M,max and the von Mises stress with K_TAU (VDI 2230 Part 1 R8)."""
    sig_z = F_Smax / b["A0"]
    tau = b["F_Mmax"] * b["th"].d2 / 2 * b["k_thr"] / (math.pi * b["d0"] ** 3 / 16)
    return sig_z, tau, math.hypot(sig_z, math.sqrt(3) * K_TAU * tau)


def bending_amplitude(M_b: float, A_s: float) -> float:
    """sigma_b,a of a bending moment that goes from zero to M_b (its range): M_b / (2 W_s), W_s = pi d_s^3 / 32 of the
    stress area, d_s = sqrt(4 A_s / pi)."""
    d_s = math.sqrt(4 * A_s / math.pi)
    return abs(M_b) / (2 * math.pi * d_s ** 3 / 32)


def vdi2230(j: BoltJointInput) -> dict:
    """Assessment for the given loads: results, rows, warnings, validity, self_check."""
    b = joint_basics(j)
    th, mat, warns = b["th"], b["mat"], []
    n, n_src, n_warns = load_introduction(j, b["l_K"])
    warns += n_warns
    phi_n = n_src["Phi_n"] = n * b["phi_K"]
    F_SA, F_PA = phi_n * j.F_A, (1 - phi_n) * j.F_A
    dTh = [thermal_change(tb, tp, mat.alpha, j.layers, b["delta_S"] + b["delta_P"]) for tb, tp in j.dT]
    loss, gain = max(max(dTh), 0.0), max(-min(dTh), 0.0)
    F_Kerf = max(j.F_K_req, slip_clamp(j.F_Q, j.q_F, j.mu_T))
    F_Mmin_req = F_Kerf + F_PA + b["F_Z"] + loss
    F_KR = b["F_Mmin"] - F_PA - b["F_Z"] - loss
    F_Smax = b["F_Mmax"] + F_SA + gain
    sig_z, tau, sig_red = reduced_stress(b, F_Smax)
    # the bending moment follows the axial load: its range is M_b (1 - F_A,min / F_A); without F_A it goes from zero to M_b
    dM_b = j.M_b * (1 - j.F_A_min / j.F_A) if j.F_A else j.M_b
    sig_ab = bending_amplitude(dM_b, th.As)
    sig_a = phi_n * abs(j.F_A - j.F_A_min) / (2 * th.As) + sig_ab
    F_Vmax = b["F_Mmax"] - b["F_Z"]
    sAS = fatigue_limit_AS(j.d, j.rolled, F_Vmax + phi_n * (j.F_A + j.F_A_min) / 2, th.As, mat.Rp02)
    p_B = F_Smax / b["A_p"]
    rows = [Row("assembly_preload", "F_M,max <= F_M,zul (R7)", b["F_Mmax"], b["F_Mzul"], "N", counts=j.preload != "F_Mzul"),
            Row("clamp_force", "F_M,min,req = F_Kerf + F_PA + F_Z + dF_Vth <= F_M,min (R1, R12)", max(F_Mmin_req, 0.0), b["F_Mmin"], "N"),
            Row("working_stress", "sigma_red,B <= Rp0.2 (R8)", sig_red, mat.Rp02, "MPa")]
    if j.F_Q:
        rows.append(Row("slip", f"S_G F_Q <= F_KR,min q_F mu_T (R12, S_G = {j.S_G_min:g})", j.S_G_min * j.F_Q,
                        max(F_KR, 0.0) * j.q_F * j.mu_T, "N"))
    if sig_a > 0:
        rows.append(Row("fatigue", f"S_D sigma_a <= sigma_AS (R9, S_D = {j.S_D_min:g})"
                        + (", sigma_a with the bending of M_b" if sig_ab else ""), j.S_D_min * sig_a, sAS, "MPa",
                        counts=mat.is_class and not mat.stainless,
                        note="" if mat.is_class and not mat.stainless else "sigma_AS is for steel bolts of ISO 898-1"))
    if j.p_G is not None:
        rows.append(Row("surface_pressure", "p_B,max <= p_G (R10)", p_B, j.p_G, "MPa"))
    else:
        warns.append("p_G not given: the surface pressure under the head / nut is not assessed")
    if j.M_b:
        sig_b = j.M_b / (math.pi * b["d0"] ** 3 / 32)
        rows.append(Row("bending", "sigma_z + sigma_b <= Rp0.2", sig_z + sig_b, mat.Rp02, "MPa", counts=False,
                        note="eccentric loading of VDI 2230 is not implemented"))
    strip = _stripping_rows(j, b, F_Smax, rows, warns)
    res = {"l_K": b["l_K"], "d_W": b["d_W_head"], "d_W_nut": b["d_W_nut"], "d_h": b["d_h"], "A_s": th.As, "d0": b["d0"],
           "delta_S": b["delta_S"], "delta_S_pieces": b["pieces"], "delta_P": b["delta_P"], "cone": b["cone"],
           "phi_K": b["phi_K"], "n": n, "n_origin": n_src,
           "load_introduction_height": n * b["l_K"], "phi_n": phi_n, "f_Z": b["f_Z"], "F_Z": b["F_Z"], "F_Mzul": b["F_Mzul"],
           "F_Mmax": b["F_Mmax"], "F_Mmin": b["F_Mmin"], "M_A": b["M_A"], "M_A_Nm": b["M_A"] / 1000, "dF_Vth": dTh,
           "F_SA": F_SA, "F_PA": F_PA, "F_Kerf": F_Kerf, "F_Mmin_req": F_Mmin_req, "F_Mmax_req": j.alpha_A * F_Mmin_req,
           "F_KR_min": F_KR, "F_Vmin": b["F_Mmin"] - b["F_Z"], "F_Vmax": F_Vmax, "F_Smax": F_Smax, "sigma_z": sig_z,
           "tau": tau, "sigma_red": sig_red, "S_F": mat.Rp02 / sig_red, "sigma_a": sig_a, "sigma_ab": sig_ab, "sigma_AS": sAS,
           "S_D": sAS / sig_a if sig_a > 0 else math.inf, "p_B": p_B, "stripping": strip}
    if j.preload != "F_Mzul" and b["F_Mmax"] > b["F_Mzul"]:
        warns.append("the given preload exceeds F_M,zul: the bolt yields in tightening")
    if not mat.is_class:
        warns.append(f"custom bolt material {mat.name!r}: the fatigue limit sigma_ASV is for steel bolts (informative)")
    return {"results": res, "rows": rows, "warnings": warns, "validity": _validity(j, b), "self_check": _self_check(j, b, res)}


def _coarse(d: float, P: float) -> bool:
    row = fs.tables()["pitch"]["rows"].get(fs.size_key(d))
    return row is not None and abs(P - float(row)) < 1e-9


def nut_assessment(j: BoltJointInput, mat: fs.BoltMaterial, P: float) -> dict:
    """Nut class and style (ISO 898-2), the default Rm of the nut thread, and whether the stripping rows are exempt
    (informative): steel bolt of ISO 898-1, regular or high nut, coarse thread M5 ... M39, nut class not below the bolt
    class, and neither m_engaged nor Rm_M given."""
    out = {"style": j.nut_style, "source": NUT_SOURCE, "warnings": []}
    bolt_n = int(mat.name.split(".")[0]) if mat.standard == "ISO 898-1" else None
    if j.nut_style == "thin":
        cls = j.nut_class or "05"
        out.update({"class": cls, "Rm_M": 100.0 * int(cls[1]), "Rm_M_source": "100 x second digit of the thin nut class "
                    "(nominal stress under proof load, approximate)", "exempt": False,
                    "reason": "checked: thin nut (style 0), not designed to prevent thread stripping (ISO 898-2, 5.2.2)"})
        return out
    if j.nut_class is not None:
        cls = j.nut_class
    elif bolt_n is not None:
        cls = str(min(c for c in FULL_NUT_CLASSES if c >= bolt_n))
    else:
        cls = None
    out["class"] = cls
    nut_n = int(cls) if cls is not None else None
    lower = bolt_n is not None and nut_n is not None and nut_n < bolt_n
    if lower:
        out["Rm_M"], out["Rm_M_source"] = 100.0 * nut_n, "100 x nut class (nominal Rm of the highest mating bolt, approximate)"
        out["warnings"].append(f"nut class {cls} is below the bolt class {mat.name} (ISO 898-2, table 2): the thread can "
                               "strip before the bolt breaks; the stripping rows count")
    else:
        out["Rm_M"], out["Rm_M_source"] = mat.Rm, "Rm,min of the bolt (nut of the matching class)"
    why = [t for t, bad in (("the bolt is not a steel class of ISO 898-1", bolt_n is None),
                            ("no nut class", nut_n is None), ("the nut class is below the bolt class", lower),
                            ("not a coarse thread", not _coarse(j.d, P)),
                            (f"d outside M{NUT_SCOPE_D[0]:g} ... M{NUT_SCOPE_D[1]:g}",
                             not NUT_SCOPE_D[0] <= j.d <= NUT_SCOPE_D[1]),
                            ("m_engaged given", j.m_engaged is not None), ("Rm_M given", j.Rm_M is not None)) if bad]
    out["exempt"] = not why
    out["reason"] = NUT_EXEMPT if not why else "checked: " + "; ".join(why)
    return out


def _stripping_rows(j: BoltJointInput, b: dict, F_Smax: float, rows: list, warns: list) -> dict | None:
    th, mat = b["th"], b["mat"]
    nut = None
    if j.connection == "nut":
        nut = nut_assessment(j, mat, th.P)
        warns += nut.pop("warnings")
        if j.nut_style == "thin" and j.m_engaged is None:
            raise SchemaError("m_engaged: give the height of the thin nut (ISO 4035 heights are not in the table)")
        nd = fs.nut(j.d)
        if j.nut_style == "high" and j.m_engaged is None and not nut["exempt"]:
            warns.append("high nut (style 2): ISO 4033 heights are not in the table, the ISO 4032 height is used "
                         "(conservative); give m_engaged")
        m, s, Rm_M = j.m_engaged or nd["m"], nd["s"], j.Rm_M or nut["Rm_M"]
    else:
        if j.m_engaged is None or j.Rm_M is None:
            warns.append("thread stripping not assessed: give m_engaged and Rm_M of the tapped part")
            return None
        m, s, Rm_M = j.m_engaged, None, j.Rm_M
    m_eff = m - M_ZU_P * th.P                                    # effective length: allowance m_zu = 2 P subtracted
    if m_eff <= 0:
        raise SchemaError(f"thread engagement {m:g} mm is not longer than the allowance m_zu = 2 P = {M_ZU_P * th.P:g} mm")
    if j.Rm_max is not None:
        if j.Rm_max < mat.Rm:
            raise SchemaError(f"Rm_max = {j.Rm_max:g} MPa is below Rm,min = {mat.Rm:g} MPa of the bolt")
        Rmax, src = j.Rm_max, "given"
    else:
        Rmax = RM_MAX_FACTOR * mat.Rm
        src = ("1.2 Rm,min (VDI 2230 convention as computed by HEXAGON SR1+ and in the errata of F. Ruoss; ISO 898-1 "
               "gives Rm,min only)")
        if not mat.is_class:
            warns.append(f"custom bolt material {mat.name!r}: Rm,max = 1.2 Rm for the engagement length; give Rm_max")
    r = stripping(th.d, th.P, m_eff, mat.Rm, mat.tau_ratio, Rm_M, j.tau_ratio_M, s, th.As, Rmax)
    r["Rm_max_source"] = src
    exempt = nut is not None and nut["exempt"]
    note = nut["reason"] if exempt else ""
    rows.append(Row("thread_stripping", "F_S,max <= F_mG (thread stripping)", F_Smax, min(r["F_mGM"], r["F_mGS"]), "N",
                    counts=not exempt, note=note))
    rows.append(Row("engagement_length", f"m_ges,min <= m (the bolt breaks before the thread strips, Rm,max = "
                    f"{Rmax:g} MPa)", r["m_ges_min"], m, "mm", counts=not exempt, note=note))
    if r["note"]:
        warns.append(f"thread stripping: {r['note']}")
    out = {**r, "m": m, "m_eff": m_eff, "exempt": exempt}
    if nut is not None:
        out["nut"] = nut
    return out


def _validity(j: BoltJointInput, b: dict) -> dict:
    v = {"method": METHOD, "cone": f"{b['cone']['model']}, w = {b['cone']['w']:g}; layers integrated exactly along the cone",
         "thermal": "dF_Vth with E independent of the temperature; l_K as the thermal length of the bolt",
         "fatigue": "sigma_ASV = 0.85 (150/d + 45): steel bolts of ISO 898-1, concentric",
         "stripping": "Alexander C2 / C3 polynomials partly verified (guideline text not available); tau_B / Rm approximate; "
                      "nominal thread dimensions (no tolerances); m_ges = m_eff + 2 P (VDI 2230-1:2015, eq. (213)); "
                      "m_eff,min with Rm,max; with a standard ISO 898-2 nut (style 1 or 2, coarse thread, class "
                      "not below the bolt class) the rows are informative",
         "load_introduction": _n_validity(j),
         "torque": "friction diameter of the head D_Km = (d_W + d_h) / 2; tightening torque in N mm"}
    if j.D_A is None:
        v["D_A"] = "not given: y = D_A,Gr / d_W solved self-consistently (wide plate; not a VDI rule)"
    return v


def _n_validity(j: BoltJointInput) -> str:
    if j.load_introduction == "classic":
        return "n = 1 (classic method: the load acts at the head and at the nut)"
    if j.load_introduction_table is not None:
        return ("VDI 2230-1:2015 table 2, bilinear interpolation; values from the FVA Workbench help, not compared with the "
                "printed standard; concentric clamping and loading")
    return "n given by the user"


def _self_check(j: BoltJointInput, b: dict, res: dict) -> list:
    c = b["cone"]
    out = [check_item("F_SA + F_PA - F_A [N]", res["F_SA"] + res["F_PA"] - j.F_A, 1e-9 * (1 + abs(j.F_A))),
           check_item("D_A,Gr - (d_W + w l_K tan phi) [mm]", c["D_A_Gr"] - (c["d_W"] + c["w"] * c["l_K"] * c["tan_phi"]), 1e-9)]
    if j.D_A is None:
        out.append(check_item("cone fixed point y d_W - D_A,Gr [mm]", c["y"] * c["d_W"] - c["D_A_Gr"], 1e-9))
    one_E = len({L.E for L in j.layers}) == 1
    if one_E and (j.D_A is None or j.D_A > c["d_W"]) and (b["d_W_nut"] is None or abs(b["d_W_nut"] - b["d_W_head"]) < 1e-12):
        ref = cone_closed_form(c["d_W"], b["d_h"], c["l_K"], j.layers[0].E, c["w"], c["tan_phi"], j.D_A or math.inf)
        out.append(check_item("delta_P layered / VDI closed form - 1", b["delta_P"] / ref - 1, 1e-12))
    if j.preload == "torque":
        out.append(check_item("M_A(F_M,max) / given M_A - 1", b["M_A"] / j.preload_value - 1, 1e-12))
    return out
