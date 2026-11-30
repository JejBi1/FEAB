"""Parametric section shapes with their outlines and torsion formulas.

Exact formulas for the doubly symmetric shapes (I with root radii, rectangle, circle, tube, RHS/SHS by EN 10219-2 /
EN 10210-2 annex); outline integration for U, L, T and the mono-symmetric I (A, I, W by Green, principal axes, W_pl by
the equal-area axis). I_t of open shapes = strips (Roark) + a junction term calibrated against FE (sectionproperties
3.10); I_w and the shear centre of U, L, T are thin-walled (against FE: U +-8 %, shear centre 3-7 %). W_t of open shapes is
nominal I_t / t_max. Shear areas by EN 1993-1-1, 6.2.6(3) with eta = 1.0 (on the safe side).

Input frames (y0, z0): I, RHS, tube, rectangle, circle - centred; U - back of the web at y0 = 0, flanges towards +y0;
L - corner at the origin, leg b along +y0, leg h along +z0; T - bottom of the web at z0 = 0, flange on top.
"""
from __future__ import annotations

import inspect
import math

import numpy as np

from feab.analytic.section import NSEG, Circle, SectionError, SectionProps, from_outline, num, outline_props, rounded, swap_yz

ETA = 1.0


# ------------------------------------------------------------------------------------------------ outlines (input frame)
def i_rings(h, b, tw, tf, r=0.0, b2=None, tf2=None, nseg=NSEG):
    b2, tf2 = (b if b2 is None else b2), (tf if tf2 is None else tf2)
    y1, y2, zt, zb = b / 2, b2 / 2, h / 2, -h / 2
    pts = [(-y2, zb), (y2, zb), (y2, zb + tf2), (tw / 2, zb + tf2), (tw / 2, zt - tf), (y1, zt - tf), (y1, zt), (-y1, zt),
           (-y1, zt - tf), (-tw / 2, zt - tf), (-tw / 2, zb + tf2), (-y2, zb + tf2)]
    return [rounded(pts, [0, 0, 0, r, r, 0, 0, 0, 0, r, r, 0], nseg)]


def channel_rings(h, b, tw, tf, r=0.0, slope=0.0, r2=0.0, tf_y=None, nseg=NSEG):
    """Rolled U; with `slope` the flange thickness tf is at y0 = tf_y and the inner face slopes."""
    if slope:
        ym = tw + (b - tw) / 2 if tf_y is None else tf_y
        t_tip, t_root = tf - slope * (b - ym), tf + slope * (ym - tw)
    else:
        t_tip = t_root = tf
    pts = [(0, -h / 2), (b, -h / 2), (b, -h / 2 + t_tip), (tw, -h / 2 + t_root), (tw, h / 2 - t_root), (b, h / 2 - t_tip),
           (b, h / 2), (0, h / 2)]
    return [rounded(pts, [0, 0, r2, r, r, r2, 0, 0], nseg)]


def sheet_channel_rings(h, b, t, ri, nseg=NSEG):
    ro = ri + t
    pts = [(0, -h / 2), (b, -h / 2), (b, -h / 2 + t), (t, -h / 2 + t), (t, h / 2 - t), (b, h / 2 - t), (b, h / 2), (0, h / 2)]
    return [rounded(pts, [ro, 0, 0, ri, ri, 0, 0, ro], nseg)]


def angle_rings(h, b, t, r1=0.0, r2=0.0, nseg=NSEG):
    return [rounded([(0, 0), (b, 0), (b, t), (t, t), (t, h), (0, h)], [0, 0, r2, r1, r2, 0], nseg)]


def tee_rings(h, b, tw, tf, r=0.0, nseg=NSEG):
    pts = [(-tw / 2, 0), (tw / 2, 0), (tw / 2, h - tf), (b / 2, h - tf), (b / 2, h), (-b / 2, h), (-b / 2, h - tf),
           (-tw / 2, h - tf)]
    return [rounded(pts, [0, 0, r, 0, 0, 0, 0, r], nseg)]


def rect_rings(b, h, nseg=NSEG):
    return [np.array([(-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2)])]


def circle_rings(d, nseg=NSEG):
    return [Circle(0.0, 0.0, d / 2)]


def tube_rings(D, t, nseg=NSEG):
    return [Circle(0.0, 0.0, D / 2), Circle(0.0, 0.0, D / 2 - t)]


def rhs_rings(h, b, t, ro, ri, nseg=NSEG):
    o = [(-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2)]
    i = [(-b / 2 + t, -h / 2 + t), (b / 2 - t, -h / 2 + t), (b / 2 - t, h / 2 - t), (-b / 2 + t, h / 2 - t)]
    return [rounded(o, [ro] * 4, nseg), rounded(i, [ri] * 4, nseg)[::-1]]


OUTLINES = {"i": i_rings, "channel": channel_rings, "sheet_channel": sheet_channel_rings, "angle": angle_rings,
            "tee": tee_rings, "rect": rect_rings, "circle": circle_rings, "tube": tube_rings, "rhs": rhs_rings}


def outline(shape: str, dims: dict, nseg: int = NSEG) -> list:
    """Outline of a shape in its input frame from the stored dimensions."""
    return OUTLINES[shape](**dims, nseg=nseg)


# ------------------------------------------------------------------------------------------------ helper formulas
def _spandrel(r: float):
    """Corner fillet (square r x r minus the quarter circle): area, centroid distance from the corner, own I."""
    if r <= 0:
        return 0.0, 0.0, 0.0
    As = (1.0 - math.pi / 4.0) * r * r
    dc = r / (6.0 * (1.0 - math.pi / 4.0))
    return As, r - dc, r ** 4 * (1.0 / 3.0 - math.pi / 16.0) - As * dc * dc


def rect_series(a: float, b: float, nterms: int) -> tuple[float, float]:
    """Solid rectangle a >= b (Saint-Venant, Timoshenko & Goodier sec. 109): returns (I_t, tau_max / T).
    I_t = a b^3 / 3 [1 - 192 b / (pi^5 a) sum_n odd tanh(n pi a / 2b) / n^5],
    tau_max = T b / I_t [1 - 8 / pi^2 sum_n odd 1 / (n^2 cosh(n pi a / 2b))] at the middle of the long sides."""
    n = np.arange(1, 2 * nterms, 2, dtype=float)
    x = n * math.pi * a / (2 * b)
    s1 = np.sum(np.tanh(x) / n ** 5)
    s2 = np.sum(np.where(x < 700, 1.0 / np.cosh(np.minimum(x, 700)), 0.0) / n ** 2)
    J = a * b ** 3 / 3.0 * (1.0 - 192.0 * b / (math.pi ** 5 * a) * s1)
    return J, b / J * (1.0 - 8.0 / math.pi ** 2 * s2)


def strip_J(L: float, t: float, free_ends: int) -> float:
    """Thin strip L x t: L t^3 / 3, with the end correction of Roark (table 10.7 case 4) for 1 or 2 free ends."""
    if free_ends == 2:
        return L * t ** 3 * (1 / 3 - 0.21 * t / L * (1 - t ** 4 / (12 * L ** 4)))
    if free_ends == 1:
        return L * t ** 3 * (1 / 3 - 0.105 * t / L * (1 - t ** 4 / (192 * L ** 4)))
    return L * t ** 3 / 3


# Junction term of I_t for L, U, T: j t^4 = I_t(FE) - strips, for long outstands; FE of sectionproperties 3.10 (tri6,
# mesh t^2/25), cubic in rho = r / t for a table of tau = tw / tf, linear between the tau values (fit error < 1e-3 t^4).
# The calibration scripts are in the FEA Studio scratch folder, not in git.
_J_L = (0.06245, 0.26907, 0.14178, 0.18126)              # L (equal leg thickness), rho = r1 / t
_J_U = {0.3: (0.05085, 0.07923, 0.01534, 0.00464), 0.5: (0.05064, 0.13534, 0.04347, 0.02402),
        0.7: (0.05013, 0.19824, 0.07504, 0.06653), 0.85: (0.05004, 0.24807, 0.09984, 0.11609),
        1.0: (0.05009, 0.30046, 0.1235, 0.18179)}       # U corner (flange tf, web tw <= tf)
_J_T = {0.3: (0.15895, 0.30089, 0.09559, 0.01976), 0.5: (0.16022, 0.4013, 0.15283, 0.06219),
        0.7: (0.15925, 0.5173, 0.20616, 0.13476), 1.0: (0.1538, 0.71691, 0.27461, 0.30421),
        1.4: (0.1606, 0.96121, 0.39498, 0.61054), 2.0: (0.17489, 1.34549, 0.553, 1.10162)}   # T junction


def _junction(table, tau: float, rho: float) -> float:
    rho = min(max(rho, 0.0), 2.5)
    if isinstance(table, tuple):
        return float(np.polyval(table, rho))
    taus = sorted(table)
    return float(np.interp(tau, taus, [float(np.polyval(table[t], rho)) for t in taus]))


def _t_junction(tf: float, tw: float, r: float) -> float:
    """T junction of a rolled I (ArcelorMittal / El Darwish & Johnston): alpha D^4."""
    alpha = tw / tf * (0.145 + 0.1 * r / tf)
    D = ((tf + r) ** 2 + tw * (r + tw / 4)) / (2 * r + tf)
    return alpha * D ** 4


def _centred(p: SectionProps, rings) -> SectionProps:
    """Doubly symmetric shape centred at the origin: outline stored; strong axis vertical -> rotate by 90 deg."""
    p.outline = list(rings)
    if p.Iz > p.Iy * (1 + 1e-12):
        p.Iy, p.Iz, p.Wel_y, p.Wel_z, p.Wpl_y, p.Wpl_z = p.Iz, p.Iy, p.Wel_z, p.Wel_y, p.Wpl_z, p.Wpl_y
        p.Av_y, p.Av_z, p.ys, p.zs = p.Av_z, p.Av_y, p.zs, -p.ys
        p.outline = [swap_yz(R) for R in p.outline]
        p.alpha = math.pi / 2
    return p


# ------------------------------------------------------------------------------------------------ closed-form shapes
def i_section(h, b, tw, tf, r=0.0, name="", source="", fab="") -> SectionProps:
    """Doubly symmetric I with root radius r (rolled; r = 0 = welded)."""
    hw = h - 2 * tf
    if hw <= 0 or tw >= b or min(h, b, tw, tf) <= 0 or r < 0:
        raise SectionError("invalid I section dimensions")
    As, e, I_own = _spandrel(r)
    zf, yf = h / 2 - tf - e, tw / 2 + e              # fillet centroid from the section centroid
    A = 2 * b * tf + hw * tw + 4 * As
    Iy = (b * h ** 3 - (b - tw) * hw ** 3) / 12 + 4 * (I_own + As * zf ** 2)
    Iz = (2 * tf * b ** 3 + hw * tw ** 3) / 12 + 4 * (I_own + As * yf ** 2)
    J = 2 / 3 * (b - 0.63 * tf) * tf ** 3 + hw * tw ** 3 / 3 + (2 * _t_junction(tf, tw, r) if r > 0 else 0.0)
    Avz = max(A - 2 * b * tf + (tw + 2 * r) * tf, ETA * hw * tw) if r > 0 else ETA * hw * tw   # 6.2.6(3)a / d
    p = SectionProps(name=name or f"{'I' if r else 'Welded I'} {num(h)}x{num(b)}x{num(tw)}x{num(tf)}", shape="i",
                     dims=dict(h=h, b=b, tw=tw, tf=tf, r=r), source=source or "I section (exact formulas)",
                     fab=fab or ("rolled" if r else "welded"), A=A, Iy=Iy, Iz=Iz, J=J,
                     Iw=tf * b ** 3 * (h - tf) ** 2 / 24, Wel_y=Iy / (h / 2), Wel_z=Iz / (b / 2),
                     Wpl_y=tw * hw ** 2 / 4 + b * tf * (h - tf) + 4 * As * zf,
                     Wpl_z=tf * b ** 2 / 2 + hw * tw ** 2 / 4 + 4 * As * yf, Av_y=A - hw * tw, Av_z=Avz,
                     Wt=J / max(tf, tw))
    return _centred(p, i_rings(h, b, tw, tf, r))


def rect(b, h, name="") -> SectionProps:
    """Solid rectangle b (along y0) x h (along z0)."""
    if b <= 0 or h <= 0:
        raise SectionError("invalid rectangle dimensions")
    J, k = rect_series(max(b, h), min(b, h), 50)
    Wt = 1 / k
    A = b * h
    p = SectionProps(name=name or f"Rectangle {num(b)}x{num(h)}", shape="rect", dims=dict(b=b, h=h),
                     source="solid rectangle (Saint-Venant series)", A=A, Iy=b * h ** 3 / 12, Iz=h * b ** 3 / 12, J=J,
                     Wel_y=b * h * h / 6, Wel_z=h * b * b / 6, Wpl_y=b * h * h / 4, Wpl_z=h * b * b / 4, Av_y=A, Av_z=A,
                     As_y=5 / 6 * A, As_z=5 / 6 * A, Wt=Wt)
    return _centred(p, rect_rings(b, h))


def circle(d, name="") -> SectionProps:
    """Solid circle of diameter d."""
    if d <= 0:
        raise SectionError("invalid diameter")
    A, I = math.pi * d * d / 4, math.pi * d ** 4 / 64
    return _centred(SectionProps(name=name or f"Circle D{num(d)}", shape="circle", dims=dict(d=d), source="solid circle",
                                 A=A, Iy=I, Iz=I, J=2 * I, Wel_y=I / (d / 2), Wel_z=I / (d / 2), Wpl_y=d ** 3 / 6,
                                 Wpl_z=d ** 3 / 6, Av_y=A, Av_z=A, As_y=0.9 * A, As_z=0.9 * A,
                                 Wt=math.pi * d ** 3 / 16), circle_rings(d))


def _cowper_tube(D: float, d: float, nu: float = 0.3) -> float:
    """Timoshenko shear coefficient of a circular tube (Cowper 1966): 0.886 for a solid circle, -> 0.53 for a thin tube."""
    m2 = (d / D) ** 2
    return 6 * (1 + nu) * (1 + m2) ** 2 / ((7 + 6 * nu) * (1 + m2) ** 2 + (20 + 12 * nu) * m2)


def tube(D, t, name="", source="", fab="") -> SectionProps:
    """Circular tube D x t."""
    if D <= 0 or t <= 0 or 2 * t > D:
        raise SectionError("invalid tube dimensions")
    d = D - 2 * t
    A, I = math.pi * (D * D - d * d) / 4, math.pi * (D ** 4 - d ** 4) / 64
    p = SectionProps(name=name or f"Tube {num(D)}x{num(t)}", shape="tube", dims=dict(D=D, t=t),
                     source=source or "tube (exact formulas)", fab=fab, A=A, Iy=I, Iz=I, J=2 * I, Wel_y=I / (D / 2),
                     Wel_z=I / (D / 2), Wpl_y=(D ** 3 - d ** 3) / 6, Wpl_z=(D ** 3 - d ** 3) / 6, Av_y=2 * A / math.pi,
                     Av_z=2 * A / math.pi, As_y=_cowper_tube(D, d) * A, As_z=_cowper_tube(D, d) * A, Wt=2 * I / (D / 2))
    return _centred(p, tube_rings(D, t))


def rhs_radii(t: float, fab: str = "cold") -> tuple[float, float]:
    """Corner radii: EN 10219-2 (cold) r_o = 2t (t <= 6), 2.5t (<= 10), 3t, r_i = r_o - t; EN 10210-2 (hot) 1.5t / t."""
    if fab == "hot":
        return 1.5 * t, t
    ro = 2.0 * t if t <= 6 else (2.5 * t if t <= 10 else 3.0 * t)
    return ro, ro - t


def rhs(h, t, b=None, ro=None, ri=None, fab="cold", name="", source="") -> SectionProps:
    """Rectangular / square hollow section h (along z0) x b (along y0) x t; corners by EN 10219 / 10210 by default."""
    b = h if b is None else b
    if min(h, b, t) <= 0 or 2 * t >= min(h, b):
        raise SectionError("invalid hollow section dimensions")
    if ro is None:
        ro, ri0 = rhs_radii(t, fab)
        ri = ri0 if ri is None else ri
    ri = max(ro - t, 0.0) if ri is None else ri
    if ro > min(h, b) / 2 or ri > min(h, b) / 2 - t:
        raise SectionError("corner radius of the hollow section is greater than half the side")
    (Ao, eo, Io), (Ai, ei, Ii) = _spandrel(ro), _spandrel(ri)
    hi, bi = h - 2 * t, b - 2 * t
    A = 2 * t * (b + h - 2 * t) - (4 - math.pi) * (ro * ro - ri * ri)
    Iy = (b * h ** 3 - bi * hi ** 3) / 12 - 4 * (Io + Ao * (h / 2 - eo) ** 2) + 4 * (Ii + Ai * (hi / 2 - ei) ** 2)
    Iz = (h * b ** 3 - hi * bi ** 3) / 12 - 4 * (Io + Ao * (b / 2 - eo) ** 2) + 4 * (Ii + Ai * (bi / 2 - ei) ** 2)
    Wpl_y = (b * h * h / 4 - 4 * Ao * (h / 2 - eo)) - (bi * hi * hi / 4 - 4 * Ai * (hi / 2 - ei))
    Wpl_z = (h * b * b / 4 - 4 * Ao * (b / 2 - eo)) - (hi * bi * bi / 4 - 4 * Ai * (bi / 2 - ei))
    Rc = (ro + ri) / 2                                # EN 10219-2 / 10210-2 annex: I_t = t^3 h_p / 3 + 2 K A_h
    hp = 2 * ((b - t) + (h - t)) - 2 * Rc * (4 - math.pi)
    Ah = (b - t) * (h - t) - Rc * Rc * (4 - math.pi)
    K = 2 * Ah * t / hp
    J = t ** 3 * hp / 3 + 2 * K * Ah
    std = {"hot": "EN 10210-2:2019 (hot-finished)", "cold": "EN 10219-2:2019 (cold-formed)"}.get(fab, "")
    nm = f"SHS {num(h)}x{num(t)}" if abs(h - b) < 1e-9 else f"RHS {num(h)}x{num(b)}x{num(t)}"
    p = SectionProps(name=name or nm, shape="rhs", dims=dict(h=h, b=b, t=t, ro=ro, ri=ri), fab=fab,
                     source=source or f"hollow section, formulas of the annex of {std or 'EN 10219-2'}", A=A, Iy=Iy, Iz=Iz,
                     J=J, Wel_y=Iy / (h / 2), Wel_z=Iz / (b / 2), Wpl_y=Wpl_y, Wpl_z=Wpl_z, Av_z=A * h / (b + h),
                     Av_y=A * b / (b + h), Wt=J / (t + K / t))
    return _centred(p, rhs_rings(h, b, t, ro, ri))


# ------------------------------------------------------------------------------------------------ outline shapes
def _channel_thin(hp, bp, tw, tfun, n: int = 2000):
    """Thin-walled U with flange thickness t(y): shear centre e behind the web axis and I_w about it."""
    dy = bp / n
    y = (np.arange(n) + 0.5) * dy
    t = tfun(y)
    Iy = tw * hp ** 3 / 12 + 2 * (hp / 2) ** 2 * t.sum() * dy
    e = hp ** 2 / (2 * Iy) * (t * y).sum() * dy
    Iw = e * e * tw * hp ** 3 / 12 + 2 * (hp / 2) ** 2 * ((e - y) ** 2 * t).sum() * dy
    return float(e), float(Iw)


def channel(h, b, tw, tf, r=0.0, slope=0.0, r2=0.0, tf_y=None, name="", source="", fab="") -> SectionProps:
    """Rolled or welded U (UPE: parallel flanges; UPN: inner face slope `slope`, tf at y0 = tf_y from the back)."""
    if min(h, b, tw, tf) <= 0 or 2 * tf >= h or tw >= b:
        raise SectionError("invalid U section dimensions")
    dims = dict(h=h, b=b, tw=tw, tf=tf, r=r)
    if slope:
        dims.update(slope=slope, r2=r2, tf_y=tw + (b - tw) / 2 if tf_y is None else tf_y)
    hw, c, bp, hp = h - 2 * tf, b - tw, b - tw / 2, h - tf
    if slope:
        # sloping flange: strip of the mean thickness + correction to the mean t^3; corner with the root thickness
        tm = tf - slope * (tw + c / 2 - dims["tf_y"])
        tr, t2 = tm + slope * c / 2, tm - slope * c / 2
        k3 = (tr ** 4 - t2 ** 4) / (4 * (tr - t2)) / tm ** 3
        J = (2 * (strip_J(b, tm, 2) + (k3 - 1) * c * tm ** 3 / 3) + (h - 2 * tr) * tw ** 3 / 3
             + 2 * _junction(_J_U, tw / tr, r / tr) * tr ** 4)
        e, Iw = _channel_thin(hp, bp, tw, lambda y: tf - slope * (np.maximum(y + tw / 2, tw) - dims["tf_y"]))
    else:
        J = 2 * strip_J(b, tf, 2) + hw * tw ** 3 / 3 + 2 * _junction(_J_U, tw / tf, r / tf) * tf ** 4
        e = 3 * bp * bp * tf / (6 * bp * tf + hp * tw)
        Iw = tf * bp ** 3 * hp ** 2 / 12 * (3 * bp * tf + 2 * hp * tw) / (6 * bp * tf + hp * tw)
    rings = channel_rings(**dims)
    A = outline_props(rings)["A"]
    return from_outline(name or f"U {num(h)}x{num(b)}x{num(tw)}x{num(tf)}", "channel", dims, rings, J=J, Iw=Iw,
                        Av_y0=A - hw * tw, Av_z0=A - 2 * b * tf + (tw + r) * tf, sc0=(tw / 2 - e, 0.0),
                        source=source or "U section (outline integration)", t_max=max(tf, tw),
                        fab=fab or ("rolled" if r else "welded"))


def sheet_channel(h, b, t, ri=None, name="") -> SectionProps:
    """U (C) bent from a sheet of thickness t, inner bend radius ri (default t); thin-walled I_t, I_w, shear centre."""
    ri = t if ri is None else ri
    if min(h, b, t) <= 0 or 2 * (t + ri) >= h or t + ri >= b:
        raise SectionError("invalid dimensions of the sheet channel")
    rm = ri + t / 2
    Ls = 2 * (b - t / 2 - rm) + (h - t - 2 * rm) + math.pi * rm          # length of the mid-line
    bp, hp, hw = b - t / 2, h - t, h - 2 * t
    rings = sheet_channel_rings(h, b, t, ri)
    A = outline_props(rings)["A"]
    return from_outline(name or f"U sheet {num(h)}x{num(b)}x{num(t)}", "sheet_channel", dict(h=h, b=b, t=t, ri=ri), rings,
                        J=Ls * t ** 3 / 3, Iw=t * bp ** 3 * hp ** 2 / 12 * (3 * bp + 2 * hp) / (6 * bp + hp),
                        Av_y0=A - hw * t, Av_z0=ETA * hw * t, sc0=(t / 2 - 3 * bp * bp / (6 * bp + hp), 0.0),
                        source="sheet channel (outline integration, thin-walled I_t, I_w)", t_max=t, fab="cold")


def angle(h, t, b=None, r1=0.0, r2=0.0, name="", source="", fab="") -> SectionProps:
    """L section: leg h along z0, leg b along y0 (default h), thickness t; r1 root, r2 leg tips."""
    b = h if b is None else b
    if min(h, b, t) <= 0 or t >= min(h, b):
        raise SectionError("invalid L section dimensions")
    dims = dict(h=h, b=b, t=t, r1=r1, r2=r2)
    J = strip_J(b, t, 2) + strip_J(h - t, t, 1) + _junction(_J_L, 1.0, r1 / t) * t ** 4
    nm = f"L {num(h)}x{num(t)}" if h == b else f"L {num(max(h, b))}x{num(min(h, b))}x{num(t)}"
    return from_outline(name or nm, "angle", dims, angle_rings(**dims), J=J, Iw=t ** 3 / 36 * ((b - t / 2) ** 3 + (h - t / 2) ** 3),
                        Av_y0=b * t, Av_z0=h * t, sc0=(t / 2, t / 2), source=source or "L section (outline integration)",
                        t_max=t, fab=fab or ("rolled" if r1 else "welded"))


def tee(h, b, tw, tf, r=0.0, name="", source="", fab="") -> SectionProps:
    """T section: height h, flange b x tf on top, web tw, root radius r."""
    if min(h, b, tw, tf) <= 0 or tf >= h or tw >= b:
        raise SectionError("invalid T section dimensions")
    dims, c = dict(h=h, b=b, tw=tw, tf=tf, r=r), h - tf
    fab = fab or ("rolled" if r else "welded")
    rings = tee_rings(**dims)
    A = outline_props(rings)["A"]
    return from_outline(name or f"T {num(h)}x{num(b)}x{num(tw)}x{num(tf)}", "tee", dims, rings,
                        J=strip_J(b, tf, 2) + strip_J(c, tw, 1) + _junction(_J_T, tw / tf, r / tf) * tf ** 4,
                        Iw=tf ** 3 * b ** 3 / 144 + tw ** 3 * (h - tf / 2) ** 3 / 36, Av_y0=b * tf,
                        Av_z0=0.9 * (A - b * tf) if fab == "rolled" else ETA * c * tw,      # 6.2.6(3)c (AC)
                        sc0=(0.0, h - tf / 2), source=source or "T section (outline integration, I_t Roark)",
                        t_max=max(tf, tw), fab=fab)


def welded_i(h, b, tw, tf, b2=None, tf2=None, name="", source="") -> SectionProps:
    """Welded I without fillets, also mono-symmetric: top flange b x tf, bottom b2 x tf2."""
    b2, tf2 = (b if b2 is None else b2), (tf if tf2 is None else tf2)
    if abs(b2 - b) < 1e-12 and abs(tf2 - tf) < 1e-12:
        return i_section(h, b, tw, tf, 0.0, name=name, source=source, fab="welded")
    if min(h, b, b2, tw, tf, tf2) <= 0 or tf + tf2 >= h or tw >= min(b, b2):
        raise SectionError("invalid welded I dimensions")
    dims, hw = dict(h=h, b=b, tw=tw, tf=tf, b2=b2, tf2=tf2), h - tf - tf2
    hp = h - tf / 2 - tf2 / 2                          # distance of the flange centroids
    I1, I2 = tf * b ** 3 / 12, tf2 * b2 ** 3 / 12
    A = b * tf + b2 * tf2 + hw * tw
    return from_outline(name or f"Welded I {num(h)}x{num(b)}/{num(b2)}x{num(tw)}x{num(tf)}/{num(tf2)}", "i", dims,
                        i_rings(**dims), J=strip_J(b, tf, 2) + strip_J(b2, tf2, 2) + hw * tw ** 3 / 3,
                        Iw=hp * hp * I1 * I2 / (I1 + I2), Av_y0=A - hw * tw, Av_z0=ETA * hw * tw,
                        sc0=(0.0, h / 2 - tf / 2 - hp * I2 / (I1 + I2)),
                        source=source or "welded mono-symmetric I (outline integration)", t_max=max(tf, tf2, tw),
                        fab="welded")


def i_shape(h, b, tw, tf, r=0.0, b2=None, tf2=None, name="") -> SectionProps:
    """I section: rolled (r > 0, doubly symmetric) or welded (r = 0, mono-symmetric with b2, tf2)."""
    mono = (b2 is not None and b2 != b) or (tf2 is not None and tf2 != tf)
    if mono and r:
        raise SectionError("a mono-symmetric I with fillets is not supported")
    return welded_i(h, b, tw, tf, b2, tf2, name=name) if mono or not r else i_section(h, b, tw, tf, r, name=name)


SHAPES = {"rect": rect, "circle": circle, "tube": tube, "rhs": rhs, "i": i_shape, "tee": tee, "channel": channel,
          "sheet_channel": sheet_channel, "angle": angle}


def parametric(shape: str, **dims) -> SectionProps:
    """Parametric section by shape name (see SHAPES) and its dimensions [mm]."""
    fn = SHAPES.get(shape)
    if fn is None:
        raise SectionError(f"unknown shape {shape!r} (known: {', '.join(SHAPES)})")
    params = inspect.signature(fn).parameters
    bad = sorted(set(dims) - set(params))
    if bad:
        raise SectionError(f"shape {shape}: unknown dimension(s) {', '.join(bad)} (known: {', '.join(params)})")
    try:
        return fn(**{k: (float(v) if isinstance(v, (int, float)) else v) for k, v in dims.items()})
    except TypeError as e:
        raise SectionError(f"shape {shape}: {e}") from None
