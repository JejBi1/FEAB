"""Member checks of steel frames in the form of EN 1993-1-1 from the internal forces of a frame result.

Per member and case (the largest values along the member: N_Ed compression, M_y,Ed, M_z,Ed, V_Ed; psi = the ratio of
the end moments, the smaller over the larger with its sign):
- cross-section class (Table 5.2, eps = sqrt(235 / fy)): I sections (flange outstand c = (b - tw - 2 r) / 2 against
  9 / 10 / 14 eps; web c = h - 2 tf - 2 r against 72 / 83 / 124 eps in bending, 33 / 38 / 42 eps when the member is in
  compression), RHS (c = b - 3 t, internal parts, the same limits), CHS / tube (d / t against 50 / 70 / 90 eps^2); other
  shapes: class 3 (elastic) assumed; class 4 (effective sections) is flagged, not covered;
- resistances (6.2): N_Rk = A fy, M_Rk = W_pl fy (class 1, 2) or W_el fy (class 3), V_pl,Rd = A_v fy / sqrt 3 / gamma_M0;
  cross-section check N / N_Rd + M_y / M_y,Rd + M_z / M_z,Rd <= 1 (6.2.1(7), conservative), V / V_pl,Rd <= 1;
- flexural buckling (6.3.1): chi of the curve of Table 6.2 (rolled I: h / b > 1.2: y a, z b (tf > 40: b, c); h / b <= 1.2:
  b, c; welded I: b, c; hollow hot finished a, cold formed c; others c), L_cr = k L;
- lateral-torsional buckling (6.3.2.2, general case) of I sections not restrained: M_cr = C1 pi^2 E I_z / (k_LT L)^2
  sqrt(I_w / I_z + (k_LT L)^2 G I_t / (pi^2 E I_z)), C1 = 1.88 - 1.40 psi + 0.52 psi^2 <= 2.70 (end moments; 1.0 when the
  largest moment lies in the span), curve of Table 6.4 (rolled I: h / b <= 2 a, else b; welded c, d); closed and solid
  sections chi_LT = 1;
- interaction (6.3.3, Annex B, method 2): (6.61) N / (chi_y N_Rk / g1) + k_yy M_y / (chi_LT M_y,Rk / g1) + k_yz M_z /
  (M_z,Rk / g1) <= 1, (6.62) with chi_z, k_zy, k_zz; C_m = 0.6 + 0.4 psi >= 0.4 (Table B.3, end moments; 1.0 with the
  largest moment in the span); k by Table B.1 (not susceptible to torsional deformation: hollow sections or restrained
  members) or B.2 (class 1, 2 and class 3 forms).
"""
from __future__ import annotations

import math

from feab.analytic.buckling import ALPHA, chi_buckling


class SteelCheckError(ValueError):
    pass


def eps(fy: float) -> float:
    return math.sqrt(235.0 / fy)


def section_class(sec, fy: float, compression: bool) -> tuple[int, str]:
    """(class 1 ... 4, the governing part); 3 with 'elastic assumed' for the shapes without a Table 5.2 rule."""
    e = eps(fy)
    d = sec.dims or {}
    web = (33, 38, 42) if compression else (72, 83, 124)
    if sec.shape == "i" and {"h", "b", "tw", "tf"} <= set(d):
        r = float(d.get("r", 0.0))
        parts = [("flange", (d["b"] - d["tw"] - 2 * r) / 2 / d["tf"], (9, 10, 14)),
                 ("web", (d["h"] - 2 * d["tf"] - 2 * r) / d["tw"], web)]
    elif sec.shape == "rhs" and {"h", "b", "t"} <= set(d):
        parts = [("wall b", (d["b"] - 3 * d["t"]) / d["t"], web), ("wall h", (d["h"] - 3 * d["t"]) / d["t"], web)]
    elif sec.shape == "tube" and {"D", "t"} <= set(d):
        parts = [("wall", d["D"] / d["t"], (50 * e, 70 * e, 90 * e))]               # d / t <= 50 eps^2 (limit x eps below)
    else:
        return 3, "elastic assumed (no Table 5.2 rule for this shape)"
    worst, part = 1, ""
    for name, ratio, lim in parts:
        c = next((k + 1 for k, L in enumerate(lim) if ratio <= L * e), 4)
        if c > worst:
            worst, part = c, name
    return worst, part or "all parts class 1"


def buckling_curves(sec) -> tuple[str, str, str | None]:
    """(curve y, curve z, curve LT or None = not susceptible) by Table 6.2 and Table 6.4."""
    d = sec.dims or {}
    if sec.shape == "i" and {"h", "b", "tf"} <= set(d):
        hb, tf = d["h"] / d["b"], d["tf"]
        if sec.fab == "rolled":
            yz = ("a", "b") if hb > 1.2 and tf <= 40 else ("b", "c") if (hb > 1.2 or tf <= 100) else ("d", "d")
            return (*yz, "a" if hb <= 2 else "b")
        return (("b", "c") if tf <= 40 else ("c", "d")) + ("c" if hb <= 2 else "d",)
    if sec.shape in ("rhs", "tube"):
        c = "a" if sec.fab == "hot" else "c"
        return c, c, None
    if sec.shape in ("rect", "circle"):
        return "c", "c", None
    return "c", "c", "d"


def moment_ratio(start: float, end: float, peak: float) -> tuple[float | None, float]:
    """(psi or None when the largest moment lies in the span, the largest |moment|)."""
    big = max(abs(start), abs(end))
    if abs(peak) > 1.01 * big or big == 0:
        return None, abs(peak)
    small = end if abs(start) >= abs(end) else start
    large = start if abs(start) >= abs(end) else end
    return small / large, big


def check_member(sec, fy: float, E: float, G: float, L: float, N: float, My: tuple, Mz: tuple, V: float, *,
                 ky: float = 1.0, kz: float = 1.0, k_lt: float = 1.0, restrained: bool = False,
                 gamma_M0: float = 1.0, gamma_M1: float = 1.0) -> dict:
    """One member in one case. N = the largest compression (> 0) or 0, My / Mz = (start, end, peak with sign), V = the
    largest |V|. Returns the class, resistances, reduction factors, k factors and utilizations."""
    if fy <= 0:
        raise SteelCheckError("the material needs a yield strength Re (fy)")
    cls, part = section_class(sec, fy, N > 0)
    W_y = sec.Wpl_y if cls <= 2 else sec.Wel_y
    W_z = sec.Wpl_z if cls <= 2 else sec.Wel_z
    NRk, MyRk, MzRk = sec.A * fy, W_y * fy, W_z * fy
    cy, cz, clt = buckling_curves(sec)
    Ncr_y, Ncr_z = (math.pi ** 2 * E * I / (k * L) ** 2 for I, k in ((sec.Iy, ky), (sec.Iz, kz)))
    lam_y, lam_z = math.sqrt(NRk / Ncr_y), math.sqrt(NRk / Ncr_z)
    chi_y, chi_z = chi_buckling(lam_y, ALPHA[cy]), chi_buckling(lam_z, ALPHA[cz])
    psi_y, MyEd = moment_ratio(*My)
    psi_z, MzEd = moment_ratio(*Mz)
    lt = clt is not None and not restrained
    chi_lt, Mcr, lam_lt = 1.0, None, None
    if lt and MyEd > 0:
        Lt = k_lt * L
        C1 = 1.0 if psi_y is None else min(1.88 - 1.40 * psi_y + 0.52 * psi_y ** 2, 2.70)
        Mcr = C1 * math.pi ** 2 * E * sec.Iz / Lt ** 2 * math.sqrt(sec.Iw / sec.Iz + Lt ** 2 * G * sec.J / (math.pi ** 2 * E * sec.Iz))
        lam_lt = math.sqrt(MyRk / Mcr)
        chi_lt = chi_buckling(lam_lt, ALPHA[clt])
    cm = lambda psi: 1.0 if psi is None else max(0.6 + 0.4 * psi, 0.4)   # noqa: E731
    Cmy, Cmz, CmLT = cm(psi_y), cm(psi_z), cm(psi_y)
    ny = N / (chi_y * NRk / gamma_M1)
    nz = N / (chi_z * NRk / gamma_M1)
    i_sec = sec.shape == "i"
    if cls <= 2:
        kyy = Cmy * min(1 + (lam_y - 0.2) * ny, 1 + 0.8 * ny)
        kzz = Cmz * (min(1 + (2 * lam_z - 0.6) * nz, 1 + 1.4 * nz) if i_sec else min(1 + (lam_z - 0.2) * nz, 1 + 0.8 * nz))
        kyz = 0.6 * kzz
        kzy = 0.6 * kyy
        if lt:                                                        # Table B.2: susceptible to torsional deformation
            kzy = (max(1 - 0.1 * lam_z * nz / (CmLT - 0.25), 1 - 0.1 * nz / (CmLT - 0.25)) if lam_z >= 0.4
                   else min(0.6 + lam_z, 1 - 0.1 * lam_z * nz / (CmLT - 0.25)))
    else:
        kyy = Cmy * min(1 + 0.6 * lam_y * ny, 1 + 0.6 * ny)
        kzz = Cmz * min(1 + 0.6 * lam_z * nz, 1 + 0.6 * nz)
        kyz = kzz
        kzy = 0.8 * kyy
        if lt:
            kzy = max(1 - 0.05 * lam_z * nz / (CmLT - 0.25), 1 - 0.05 * nz / (CmLT - 0.25))
    mz_term = MzEd / (MzRk / gamma_M1) if MzRk > 0 else 0.0
    my_term = MyEd / (chi_lt * MyRk / gamma_M1) if MyRk > 0 else 0.0
    u61 = ny + kyy * my_term + kyz * mz_term
    u62 = nz + kzy * my_term + kzz * mz_term
    Av = max(sec.Av_z, sec.Av_y) if (sec.Av_z or sec.Av_y) else sec.A
    VRd = Av * fy / math.sqrt(3) / gamma_M0
    u_sec = N / (NRk / gamma_M0) + MyEd / (MyRk / gamma_M0) + (MzEd / (MzRk / gamma_M0) if MzRk else 0.0)
    out = {"class": cls, "class_part": part, "N_Ed": N, "My_Ed": MyEd, "Mz_Ed": MzEd, "V_Ed": V,
           "N_Rk": NRk, "My_Rk": MyRk, "Mz_Rk": MzRk, "V_pl_Rd": VRd, "curves": {"y": cy, "z": cz, "LT": clt if lt else None},
           "lambda_y": lam_y, "lambda_z": lam_z, "chi_y": chi_y, "chi_z": chi_z, "chi_LT": chi_lt, "M_cr": Mcr,
           "lambda_LT": lam_lt, "psi_y": psi_y, "psi_z": psi_z, "k": {"yy": kyy, "yz": kyz, "zy": kzy, "zz": kzz},
           "utilization": {"section": u_sec, "shear": V / VRd, "6.61": u61, "6.62": u62}}
    out["governing"] = max(out["utilization"], key=out["utilization"].get)
    out["max_utilization"] = out["utilization"][out["governing"]]
    out["ok"] = out["max_utilization"] <= 1.0 and cls <= 3
    if cls == 4:
        out["note"] = "class 4: effective section properties (EN 1993-1-5) are not covered; the elastic values are shown"
    return out
