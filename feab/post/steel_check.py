"""Member checks of steel frames in the form of EN 1993-1-1 from the internal forces of a frame result.

Per member and case (the largest values along the member: N_Ed compression, N_t,Ed tension, M_y,Ed, M_z,Ed, V_y,Ed, V_z,Ed; psi = the ratio of
the end moments, the smaller over the larger with its sign):
- cross-section class (Table 5.2, eps = sqrt(235 / fy)): I sections (flange outstand c = (b - tw - 2 r) / 2 against
  9 / 10 / 14 eps; web c = h - 2 tf - 2 r against 72 / 83 / 124 eps in bending, 33 / 38 / 42 eps when the member is in
  compression), RHS (c = b - 3 t, internal parts, the same limits), CHS / tube (d / t against 50 / 70 / 90 eps^2); other
  shapes: class 3 (elastic) assumed; class 4 (effective sections) is flagged, not covered;
- resistances (6.2): N_Rk = A fy, M_Rk = W_pl fy (class 1, 2) or W_el fy (class 3), V_pl,Rd = A_v fy / sqrt 3 / gamma_M0 with
  the shear area of each direction; cross-section check N / N_Rd + M_y / M_y,Rd + M_z / M_z,Rd <= 1 (6.2.1(7), conservative) for
  compression and for tension (A fy), M_Rd x (1 - (2 V / V_pl,Rd - 1)^2) for V > V_pl,Rd / 2 (6.2.8), V / V_pl,Rd <= 1;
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


def _rho_internal(lam_p: float, psi: float) -> float:
    """EN 1993-1-5 4.4(2) reduction factor for internal compression elements."""
    lim = 0.5 + math.sqrt(max(0.085 - 0.055 * psi, 0.0))
    if lam_p <= lim:
        return 1.0
    return min((lam_p - 0.055 * (3.0 + psi)) / lam_p ** 2, 1.0)


def _rho_outstand(lam_p: float) -> float:
    """EN 1993-1-5 4.4(2) reduction factor for outstand compression elements."""
    if lam_p <= 0.748:
        return 1.0
    return min((lam_p - 0.188) / lam_p ** 2, 1.0)


def _plate_rho(width: float, t: float, e: float, psi: float, *, internal: bool) -> float:
    """EN 1993-1-5 Table 4.1 / 4.2 plate buckling reduction factor rho."""
    if width <= 0 or t <= 0:
        return 1.0
    if internal:
        if psi >= 0.0:
            k = 8.2 / (1.05 + psi)
        elif psi > -1.0:
            k = 7.81 - 6.29 * psi + 9.78 * psi ** 2
        elif psi == -1.0:
            k = 23.9
        else:
            k = 5.98 * (1.0 - psi) ** 2
        lam_p = (width / t) / (28.4 * e * math.sqrt(k))
        return max(_rho_internal(lam_p, psi), 0.0)
    k = 0.43 if psi >= 1.0 else 0.57 - 0.21 * psi + 0.07 * psi ** 2          # the largest compression at the free edge
    lam_p = (width / t) / (28.4 * e * math.sqrt(k))
    return max(_rho_outstand(lam_p), 0.0)


def _subtract_strips(A0: float, I0: float, c_half: float, strips: list[tuple[float, float]]) -> tuple[float, float]:
    """Subtract (area, centroid_coord) ineffective strips from symmetric (A0, I0); return (A_eff, W_eff)."""
    dA = sum(a for a, _ in strips)
    A_eff = max(A0 - dA, 1e-12)
    yc = -sum(a * z for a, z in strips) / A_eff
    I_eff = max(I0 + A0 * yc ** 2 - sum(a * (z - yc) ** 2 for a, z in strips), 1e-12)
    return A_eff, I_eff / (c_half + abs(yc))


def _bending_eff_y(sec, h: float, tf: float, bw: float, tw: float, bf_c: float, rho_f: float,
                   e: float, *, flange_internal: bool) -> float:
    """Effective elastic modulus W_eff,y for an I or RHS section under pure M_y (EN 1993-1-5 4.4)."""
    # Compression flange ineffective strip at z = +(h - tf) / 2
    zf = 0.5 * (h - tf)
    strips: list[tuple[float, float]] = []
    if flange_internal:
        af = (1.0 - rho_f) * bf_c * tf
        if af > 0:
            strips.append((af, zf))
    else:
        af = 2.0 * (1.0 - rho_f) * bf_c * tf
        if af > 0:
            strips.append((af, zf))
    # One iteration for neutral axis shift -> web stress ratio psi
    A_tmp = max(sec.A - sum(a for a, _ in strips), 1e-12)
    yc = -sum(a * z for a, z in strips) / A_tmp
    z_top_w = 0.5 * bw
    psi_w = -(z_top_w + yc) / max(z_top_w - yc, 1e-12) if z_top_w > yc else 1.0
    n_webs = 2 if flange_internal else 1
    rho_w = _plate_rho(bw, tw, e, psi_w, internal=True)
    if rho_w < 1.0:
        bc = bw / (1.0 - psi_w) if psi_w < 1.0 else bw
        beff = rho_w * bc
        b_ineff = max(bc - beff, 0.0)
        be1 = 0.4 * beff
        # Centroid of the ineffective web strip: z_top_w - be1 - 0.5 * b_ineff
        zw = z_top_w - be1 - 0.5 * b_ineff
        strips.append((n_webs * b_ineff * tw, zw))
    _, W_eff_y = _subtract_strips(sec.A, sec.Iy, 0.5 * h, strips)
    return W_eff_y


def effective_section(sec, fy: float) -> tuple[float, float, float] | None:
    """EN 1993-1-5 effective (A_eff, W_eff_y, W_eff_z) for Class 4 'i' and 'rhs' sections, or None if unsupported."""
    e = eps(fy)
    d = sec.dims or {}
    if sec.shape == "i" and {"h", "b", "tw", "tf"} <= set(d):
        h, b, tw, tf = float(d["h"]), float(d["b"]), float(d["tw"]), float(d["tf"])
        r = float(d.get("r", 0.0))
        bw = max(h - 2.0 * tf - 2.0 * r, 0.0)
        cf = max(0.5 * (b - tw - 2.0 * r), 0.0)
        rho_w_c = _plate_rho(bw, tw, e, 1.0, internal=True)
        rho_f_c = _plate_rho(cf, tf, e, 1.0, internal=False)
        A_eff = max(sec.A - (1.0 - rho_w_c) * bw * tw - 4.0 * (1.0 - rho_f_c) * cf * tf, 1e-12)
        W_eff_y = _bending_eff_y(sec, h, tf, bw, tw, cf, rho_f_c, e, flange_internal=False)
        # Bending about z: one outstand per flange is in compression with psi = (tw + 2r) / b
        psi_fz = min((tw + 2.0 * r) / b, 1.0) if b > 0 else 1.0
        rho_fz = _plate_rho(cf, tf, e, psi_fz, internal=False)
        c_ineff_z = (1.0 - rho_fz) * cf
        strips_z = [(2.0 * c_ineff_z * tf, 0.5 * b - 0.5 * c_ineff_z)] if c_ineff_z > 0 else []
        _, W_eff_z = _subtract_strips(sec.A, sec.Iz, 0.5 * b, strips_z)
        return A_eff, W_eff_y, W_eff_z
    if sec.shape == "rhs" and {"h", "b", "t"} <= set(d):
        h, b, t = float(d["h"]), float(d["b"]), float(d["t"])
        bf, hf = max(b - 3.0 * t, 0.0), max(h - 3.0 * t, 0.0)
        rho_b = _plate_rho(bf, t, e, 1.0, internal=True)
        rho_h = _plate_rho(hf, t, e, 1.0, internal=True)
        A_eff = max(sec.A - 2.0 * (1.0 - rho_b) * bf * t - 2.0 * (1.0 - rho_h) * hf * t, 1e-12)
        W_eff_y = _bending_eff_y(sec, h, t, hf, t, bf, rho_b, e, flange_internal=True)
        W_eff_z = _bending_eff_y(type(sec)(name=sec.name, shape=sec.shape, A=sec.A, Iy=sec.Iz, Iz=sec.Iy,
                                           Wel_y=sec.Wel_z, Wel_z=sec.Wel_y, Wpl_y=sec.Wpl_z, Wpl_z=sec.Wpl_y,
                                           J=sec.J, Iw=sec.Iw, Av_y=sec.Av_z, Av_z=sec.Av_y, fab=sec.fab, dims=sec.dims),
                                 b, t, bf, t, hf, rho_h, e, flange_internal=True)
        return A_eff, W_eff_y, W_eff_z
    return None


def check_member(sec, fy: float, E: float, G: float, L: float, N: float, My: tuple, Mz: tuple, V: tuple, *,
                 N_t: float = 0.0, ky: float = 1.0, kz: float = 1.0, k_lt: float = 1.0, restrained: bool = False,
                 gamma_M0: float = 1.0, gamma_M1: float = 1.0) -> dict:
    """One member in one case. N = the largest compression (> 0) or 0, N_t = the largest tension (> 0) or 0,
    My / Mz = (start, end, peak with sign), V = the largest (|Vy|, |Vz|). Section check 6.2.1(7): N / N_Rd + My / My_Rd +
    Mz / Mz_Rd <= 1 for the compression and for the tension (gross area), the moment resistances reduced by a shear force
    above one half of its resistance (6.2.8). Returns the class, resistances, reduction factors, k factors and utilizations."""
    if fy <= 0:
        raise SteelCheckError("the material needs a yield strength Re (fy)")
    cls, part = section_class(sec, fy, N > 0)
    eff = effective_section(sec, fy) if cls == 4 else None
    A_chk = eff[0] if eff is not None else sec.A
    W_y = eff[1] if eff is not None else (sec.Wpl_y if cls <= 2 else sec.Wel_y)
    W_z = eff[2] if eff is not None else (sec.Wpl_z if cls <= 2 else sec.Wel_z)
    NRk, MyRk, MzRk = A_chk * fy, W_y * fy, W_z * fy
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
    Vy, Vz = (abs(float(v)) for v in V)
    VyRd, VzRd = ((a or b or sec.A) * fy / math.sqrt(3) / gamma_M0 for a, b in ((sec.Av_y, sec.Av_z), (sec.Av_z, sec.Av_y)))
    round_ = sec.shape in ("tube", "circle")                      # no axes: the resultant shear counts
    Vr = math.hypot(Vy, Vz)
    qy, qz = (Vr / VyRd, Vr / VzRd) if round_ else (Vy / VyRd, Vz / VzRd)
    left = lambda v: max(1.0 - min(max(2.0 * v - 1.0, 0.0), 1.0) ** 2, 1e-9)      # noqa: E731  (6.2.8: 1 - rho)
    u_m = MyEd / (left(qz) * MyRk / gamma_M0) + (MzEd / (left(qy) * MzRk / gamma_M0) if MzRk else 0.0)
    u_sec = max(N / (NRk / gamma_M0), N_t / (sec.A * fy / gamma_M0)) + u_m
    out = {"class": cls, "class_part": part, "N_Ed": N, "N_t_Ed": N_t, "My_Ed": MyEd, "Mz_Ed": MzEd,
           "Vy_Ed": Vy, "Vz_Ed": Vz,
           "N_Rk": NRk, "My_Rk": MyRk, "Mz_Rk": MzRk, "Vy_pl_Rd": VyRd, "Vz_pl_Rd": VzRd, "curves": {"y": cy, "z": cz, "LT": clt if lt else None},
           "lambda_y": lam_y, "lambda_z": lam_z, "chi_y": chi_y, "chi_z": chi_z, "chi_LT": chi_lt, "M_cr": Mcr,
           "lambda_LT": lam_lt, "psi_y": psi_y, "psi_z": psi_z, "k": {"yy": kyy, "yz": kyz, "zy": kzy, "zz": kzz},
           "utilization": {"section": u_sec, "shear": max(qy, qz), "6.61": u61, "6.62": u62}}
    if eff is not None:
        out["A_eff"], out["W_eff_y"], out["W_eff_z"] = eff
    out["governing"] = max(out["utilization"], key=out["utilization"].get)
    out["max_utilization"] = out["utilization"][out["governing"]]
    out["ok"] = out["max_utilization"] <= 1.0 and (cls <= 3 or eff is not None)
    if cls == 4 and eff is None:
        out["note"] = "class 4: effective section properties (EN 1993-1-5) are not covered for this shape; the elastic values are shown"
    return out
