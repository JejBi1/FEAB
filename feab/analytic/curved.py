"""Curved bars: Winkler-Bach stress in a bar curved in its plane; circular arcs and a pinched ring by Castigliano.

The section of a curved bar is its outline (all rings: holes count), read along the radial direction: the signed width
b(s) at the radial coordinate s (outwards from the centre of curvature) is the sum over the edges of the oriented rings
(holes give a negative width), exact for polygons and circles. Units mm, N, MPa, N mm.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from math import pi, sqrt

import numpy as np

from feab.analytic.beams import stiffness
from feab.analytic.checks import check_item
from feab.analytic.section import Circle, orient

# radial direction (outwards) in the section axes -> rotation (y, z) -> (lateral, s); all are proper rotations
RADIAL = {"+z": ((1, 0), (0, 1)), "-z": ((-1, 0), (0, -1)), "+y": ((0, -1), (1, 0)), "-y": ((0, 1), (-1, 0))}


@dataclass
class Profile:
    """Section along the radial coordinate s (inner fibre at s = 0): strips (s1, s2, b1, b2) with a signed linear width,
    circles (s_centre, radius, sign) with sign -1 = hole; `polys` = the rotated polygons for the width function."""
    strips: list
    circles: list
    polys: list
    height: float


def _poly_width(P: np.ndarray, s: np.ndarray) -> np.ndarray:
    """Signed chord length of an oriented polygon at the heights s (outer CCW positive, holes negative)."""
    x1, y1 = P[:, 0], P[:, 1]
    x2, y2 = np.roll(x1, -1), np.roll(y1, -1)
    s = np.asarray(s, float)[:, None]
    cross = (np.minimum(y1, y2) < s) & (np.maximum(y1, y2) > s)
    with np.errstate(divide="ignore", invalid="ignore"):
        xc = np.sign(y2 - y1) * (x1 + (s - y1) * (x2 - x1) / (y2 - y1))
    return np.where(cross, xc, 0.0).sum(axis=1)


def profile(rings, radial: str = "+z") -> Profile:
    """Profile of an outline; `radial` = section axis pointing away from the centre of curvature."""
    if radial not in RADIAL:
        raise ValueError(f"radial must be one of {', '.join(RADIAL)}")
    Rm = np.array(RADIAL[radial], float)
    polys, circles = [], []
    for i, R in enumerate(orient(rings)):
        if isinstance(R, Circle):
            circles.append([float(Rm[1] @ [R.y, R.z]), R.r, -1.0 if i else 1.0])
        else:
            polys.append(R @ Rm.T)
    lo = min([P[:, 1].min() for P in polys] + [c[0] - c[1] for c in circles])
    hi = max([P[:, 1].max() for P in polys] + [c[0] + c[1] for c in circles])
    polys = [P - [0.0, lo] for P in polys]
    for c in circles:
        c[0] -= lo
    strips = []
    for P in polys:                       # the width of a polygon is linear between its vertex heights
        ys = np.unique(P[:, 1])
        for a, b in zip(ys, ys[1:]):
            w1, w3 = _poly_width(P, [a + 0.25 * (b - a), a + 0.75 * (b - a)])
            strips.append((float(a), float(b), w1 - (w3 - w1) / 2, w3 + (w3 - w1) / 2))
    return Profile(strips, [tuple(c) for c in circles], polys, float(hi - lo))


def width(p: Profile, s) -> np.ndarray:
    """Signed total width b(s) [mm]."""
    s = np.atleast_1d(np.asarray(s, float))
    b = sum((_poly_width(P, s) for P in p.polys), np.zeros_like(s))
    for sc, c, sg in p.circles:
        b += sg * 2 * np.sqrt(np.maximum(c * c - (s - sc) ** 2, 0.0))
    return b


def width_table(rows) -> np.ndarray:
    """A symmetric polygon (y lateral, z radial) from width samples [(s, b)] (linear between them) or strips
    [(s1, s2, b1, b2)]."""
    rows = [tuple(map(float, r)) for r in rows]
    if rows and len(rows[0]) == 4:
        rows = [p for s1, s2, b1, b2 in rows for p in ((s1, b1), (s2, b2))]
    right = [(b / 2, s) for s, b in rows]
    return np.array(right + [(-y, s) for y, s in reversed(right)])


_GX, _GW = np.polynomial.legendre.leggauss(16)


def _strip_quad(y1, y2, shift, fn):
    """int fn(y, r) dy over [y1, y2], r = shift + y, in parts of width <= r/2 (16-point Gauss: 1/r exact to rounding)."""
    tot, a = 0.0, y1
    while a < y2:
        b = min(y2, a + 0.5 * (a + shift))
        y = 0.5 * (b - a) * _GX + 0.5 * (a + b)
        tot += 0.5 * (b - a) * float(np.dot(_GW, fn(y, y + shift)))
        a = b
    return tot


@dataclass
class CurvedBeamResult:
    A: float                 # area [mm^2]
    R: float                 # radius of the centroidal axis [mm]
    r_n: float               # radius of the neutral axis [mm] = A / int dA/r
    e: float                 # R - r_n [mm]
    r_i: float               # inner fibre radius [mm]
    r_o: float               # outer fibre radius [mm]
    I: float                 # second moment about the centroidal axis normal to the plane of curvature [mm^4]
    sigma_i: float           # inner fibre stress [MPa]
    sigma_o: float           # outer fibre stress [MPa]
    sigma_i_straight: float  # the same by the straight bar N/A + M (r - R)/I
    sigma_o_straight: float
    K_i: float               # curvature factors (curved / straight), Roark table 9.1
    K_o: float
    N: float = 0.0
    M: float = 0.0
    warnings: list = field(default_factory=list)
    check: list = field(default_factory=list)

    def stress(self, r):
        """sigma(r) = N/A + M (r - r_n) / (A e r)."""
        r = np.asarray(r, float)
        return self.N / self.A + self.M * (r - self.r_n) / (self.A * self.e * r)


def _centroid(p: Profile):
    A = Sy = 0.0
    for a, b_, b1, b2 in p.strips:
        A += 0.5 * (b1 + b2) * (b_ - a)
        Sy += (b_ - a) * (b1 * (2 * a + b_) + b2 * (a + 2 * b_)) / 6
    for yc, c, sg in p.circles:
        A += sg * pi * c * c
        Sy += sg * pi * c * c * yc
    if A <= 0:
        raise ValueError("the section has no positive area")
    return A, Sy / A


def _q_and_i(p: Profile, shift: float, yg: float):
    """Q = int (r - R)^2 / r dA and I = int (r - R)^2 dA."""
    Q = Ig = 0.0
    for a, b_, b1, b2 in p.strips:
        def bw(y, a=a, b_=b_, b1=b1, b2=b2):
            return b1 + (b2 - b1) * (y - a) / (b_ - a)
        Q += _strip_quad(a, b_, shift, lambda y, r, bw=bw: bw(y) * (y - yg) ** 2 / r)
        Ig += _strip_quad(a, b_, shift, lambda y, r, bw=bw: bw(y) * (y - yg) ** 2)
    for yc, c, sg in p.circles:
        R0 = yc + shift
        s = sqrt((R0 - c) * (R0 + c))
        Sc = 2 * pi * c * c / (R0 + s)                   # int dA/r of a disc = 2 pi (R0 - sqrt(R0^2 - c^2))
        Q0 = R0 * pi * c ** 4 / (R0 + s) ** 2            # int (r - R0)^2 / r dA
        d = yc - yg
        Q += sg * (Q0 - 2 * d * Q0 / R0 + d * d * Sc)
        Ig += sg * (pi * c ** 4 / 4 + pi * c * c * d * d)
    return Q, Ig


def curved_beam(section=None, *, rings=None, radial: str = "+z", M: float = 0.0, N: float = 0.0,
                r_inner: float | None = None, R: float | None = None) -> CurvedBeamResult:
    """Winkler-Bach stress of a curved bar under the moment M and the axial force N (at the centroid).

    section: SectionProps (its outline in the principal axes) or `rings` in any frame; `radial` = the section axis
    pointing away from the centre of curvature. Position: r_inner (inner fibre) or R (centroidal axis).
    Signs: N > 0 tension; M > 0 increases the curvature (outer fibres in tension).
    e is computed stably: Q = int (r - R)^2/r dA, int dA/r = A/R + Q/R^2, e = R Q / (A R + Q) (also for R/h -> inf).
    """
    if (r_inner is None) == (R is None):
        raise ValueError("give exactly one of r_inner (inner fibre radius) or R (centroidal radius)")
    p = profile(section.outline if rings is None else rings, radial)
    A, yg = _centroid(p)
    shift = r_inner if r_inner is not None else R - yg
    Rg, ri, ro = yg + shift, shift, p.height + shift
    if ri <= 0:
        raise ValueError(f"the inner fibre r_i = {ri:.6g} mm must have a positive radius")
    Q, Ig = _q_and_i(p, shift, yg)
    e = Rg * Q / (A * Rg + Q)
    ci, co = -yg, p.height - yg                          # fibres from the centroid
    bi, bo = (ci + e) / (A * e * ri), (co + e) / (A * e * ro)
    res = CurvedBeamResult(A, Rg, Rg - e, e, ri, ro, Ig, N / A + M * bi, N / A + M * bo, N / A + M * ci / Ig,
                           N / A + M * co / Ig, bi / (ci / Ig), bo / (co / Ig), N, M)
    if Rg / p.height > 10:
        res.warnings.append(f"R/h = {Rg / p.height:.3g} > 10: the curvature effect is small (K_i = {res.K_i:.4f}), "
                            "the straight-bar formula is sufficient")
    res.check = _self_check(res, p, shift)
    return res


def _self_check(res: CurvedBeamResult, p: Profile, shift: float, n: int = 20000) -> list[dict]:
    """Independent midpoint quadrature of the width b(s): area, neutral axis and the resultants of sigma(r)."""
    h = p.height
    s = (np.arange(n) + 0.5) * h / n
    dA = width(p, s) * h / n
    r = s + shift
    A = dA.sum()
    sig = res.stress(r)
    sF, sM = abs(res.N) + abs(res.M) / h + 1e-300, abs(res.N) * h + abs(res.M) + 1e-300
    return [check_item("area (quadrature / closed form - 1)", A / res.A - 1, 1e-5),
            check_item("neutral axis (quadrature - closed form) / h", (A / (dA / r).sum() - res.r_n) / h, 1e-5),
            check_item("(int sigma dA - N) / load scale", ((sig * dA).sum() - res.N) / sF, 1e-4),
            check_item("(int sigma (r - R) dA - M) / load scale", ((sig * (r - res.R) * dA).sum() - res.M) / sM, 1e-4)]


# ------------------------------------------------------------------------------------------------ arcs and rings
@dataclass
class ArcResult:
    u_r: float               # radial end displacement (outwards) [mm]
    u_t: float               # tangential end displacement (towards increasing angle) [mm]
    rot: float               # end rotation [rad], anticlockwise
    ux: float                # global (centre at the origin, clamp at (R, 0))
    uy: float
    M_fixed: float           # moment at the clamp [N mm]
    M_absmax: float
    compliance: np.ndarray   # 3 x 3 end compliance in (F_r, F_t, M)
    phi: np.ndarray = field(repr=False, default=None)
    M: np.ndarray = field(repr=False, default=None)
    N: np.ndarray = field(repr=False, default=None)     # tension +
    V: np.ndarray = field(repr=False, default=None)


def _arc_flex(EI, EA, kGA, w, m, nn, v):
    """C_ij = int (m_i m_j / EI + n_i n_j / EA + v_i v_j / kappa G A) ds."""
    C = (m * w) @ m.T / EI
    if EA:
        C += (nn * w) @ nn.T / EA
    if kGA:
        C += (v * w) @ v.T / kGA
    return C


def _arc_unit(R, th, phi):
    """Section forces at the angles phi from unit end loads F_r, F_t (end axes) and M."""
    rx, ry = R * (np.cos(th) - np.cos(phi)), R * (np.sin(th) - np.sin(phi))
    t, n_ = np.array([-np.sin(phi), np.cos(phi)]), np.array([np.cos(phi), np.sin(phi)])
    m, nn, v = [], [], []
    for F in (np.array([np.cos(th), np.sin(th)]), np.array([-np.sin(th), np.cos(th)])):
        m.append(rx * F[1] - ry * F[0])
        nn.append(F @ t)
        v.append(F @ n_)
    return np.array(m + [np.ones_like(phi)]), np.array(nn + [np.zeros_like(phi)]), np.array(v + [np.zeros_like(phi)])


def _arc_props(E, I, section, axis, axial, shear, G, nu, A, A_s, kappa):
    EI, cs = stiffness(E, I, section, axis, shear, G, nu, A, A_s, kappa)
    EA = None
    if axial:
        area = A if A is not None else (section.A if section is not None else None)
        if not area:
            raise ValueError("give A or a section for the axial compliance")
        EA = E * area
    return EI, EA, (1 / cs if cs else None)


def arc_cantilever(R: float, theta: float, *, Fr: float = 0.0, Ft: float = 0.0, M: float = 0.0, E: float,
                   I: float | None = None, section=None, axis: str = "y", axial: bool = False, shear: bool = False,
                   G=None, nu: float = 0.3, A=None, A_s=None, kappa: float = 5 / 6, n: int = 64) -> ArcResult:
    """Circular arc of radius R and angle theta [rad], clamped at angle 0 (point (R, 0)), running anticlockwise; at the free
    end the force F_r (radially out), F_t (towards increasing angle) and the moment M (anticlockwise). Castigliano with
    bending, optionally axial and shear terms; Gauss quadrature with n points (exact for this trigonometric integrand).
    """
    EI, EA, kGA = _arc_props(E, I, section, axis, axial, shear, G, nu, A, A_s, kappa)
    gx, gw = np.polynomial.legendre.leggauss(n)
    phi = 0.5 * theta * (gx + 1)
    C = _arc_flex(EI, EA, kGA, gw * 0.5 * theta * R, *_arc_unit(R, theta, phi))
    P = np.array([Fr, Ft, M])
    ur, ut, rot = C @ P
    c, s = np.cos(theta), np.sin(theta)
    ph = np.linspace(0, theta, 181)
    mm, n2, v2 = _arc_unit(R, theta, ph)
    Mp = P @ mm
    return ArcResult(ur, ut, rot, ur * c - ut * s, ur * s + ut * c, float(Mp[0]), float(np.abs(Mp).max()), C, ph, Mp,
                     P @ n2, P @ v2)


@dataclass
class RingResult:
    dD_load: float           # change of the diameter along the forces [mm] (negative = shorter)
    dD_perp: float           # change of the diameter normal to them [mm]
    M_load: float            # moment at the force [N mm] (M > 0 increases the curvature)
    M_side: float            # moment at 90 deg from the forces
    N_side: float            # normal force at 90 deg [N] (compression -F/2)


def ring_pinch(F: float, R: float, *, E: float, I=None, section=None, axis="y", axial=False, shear=False, G=None,
               nu=0.3, A=None, A_s=None, kappa=5 / 6, n: int = 64) -> RingResult:
    """Thin ring (mid-line radius R) pinched by two opposite forces F (Roark table 9.2, case 1): a quarter, the moment at
    the force from zero rotation (Castigliano). Bending only: M_load = -FR/pi, M_side = FR(1/2 - 1/pi),
    dD_load = -(pi/4 - 2/pi) FR^3/EI, dD_perp = (2/pi - 1/2) FR^3/EI.
    """
    EI, EA, kGA = _arc_props(E, I, section, axis, axial, shear, G, nu, A, A_s, kappa)
    gx, gw = np.polynomial.legendre.leggauss(n)
    a = 0.25 * pi * (gx + 1)                         # angle from the force along the ring to the side
    w = gw * 0.25 * pi * R
    m_F, n_F, v_F = (F / 2) * R * np.sin(a), -(F / 2) * np.sin(a), (F / 2) * np.cos(a)
    M0 = -np.sum(w * m_F) / np.sum(w)                # zero rotation on the symmetry axis
    Mt = M0 + m_F

    def work(mu, nu_, vu):
        val = np.sum(w * Mt * mu) / EI
        if EA:
            val += np.sum(w * n_F * nu_) / EA
        if kGA:
            val += np.sum(w * v_F * vu) / kGA
        return val

    # virtual unit pairs on the statically determinate basic system (reduction theorem), whole ring = 4 quarters
    dl = -4 * work(0.5 * R * np.sin(a), -0.5 * np.sin(a), 0.5 * np.cos(a))
    dp = 4 * work(0.5 * R * (1 - np.cos(a)), 0.5 * np.cos(a), 0.5 * np.sin(a))
    return RingResult(dl, dp, float(M0), float(M0 + (F / 2) * R), -F / 2)
