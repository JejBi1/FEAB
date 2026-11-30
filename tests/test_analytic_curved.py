"""Curved bars, arcs and rings (feab.analytic.curved); ported from FEA Studio tests/test_beam_analytic.py.

The Winkler-Bach profiles of FEA Studio (rect, trapezoid, circle, tube, tee, ishape, strip_table, polygon) are outline
rings here: the ring functions of feab.analytic.shapes (input frame) or a polygon.
"""
from math import log, pi, sqrt

import numpy as np
import pytest

from feab.analytic import curved as an
from feab.analytic import shapes

E, I, L = 210000.0, 8.0e6, 3000.0
EI = E * I
q, P = 2.0, 1000.0


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def cb(rings, **kw):
    return an.curved_beam(rings=rings, **kw)


# ---------------------------------------------------------------------- 3. curved bar
def test_winkler_rect_roark():
    c = cb(shapes.rect_rings(10, 100), M=1e6, R=100)       # R/h = 1 (R/c = 2)
    assert c.K_i == pytest.approx(1.52, abs=0.005) and c.K_o == pytest.approx(0.73, abs=0.005)
    assert rel(c.r_n, 100 / log(3)) < 1e-13
    assert c.sigma_i < 0 < c.sigma_o                          # M > 0 increases the curvature: the outer fibres in tension
    assert rel(c.sigma_i, c.K_i * c.sigma_i_straight) < 1e-12
    assert rel(float(c.stress(c.r_o)), c.sigma_o) < 1e-12 and abs(float(c.stress(c.r_n))) < 1e-9
    c2 = cb(shapes.rect_rings(10, 100), M=0, N=5000, R=100)
    assert rel(c2.sigma_i, 5000 / 1000) < 1e-12


def test_winkler_closed_forms():
    ri, h = 40.0, 60.0
    ro = ri + h
    c = cb([[(-15, 0), (15, 0), (5, h), (-5, h)]], r_inner=ri)
    S = 10 - 30 + (30 * ro - 10 * ri) / h * log(ro / ri)      # Shigley tab. 3-4
    assert rel(c.r_n, 20 * h / S) < 1e-12
    c = cb(shapes.circle_rings(50), r_inner=ri)
    assert rel(c.r_n, (sqrt(ri + 50) + sqrt(ri)) ** 2 / 4) < 1e-12
    c = cb(shapes.tee_rings(60, 40, 8, 10), radial="-z", r_inner=ri)
    assert rel(c.r_n, 800 / (40 * log(50 / 40) + 8 * log(100 / 50))) < 1e-12
    c = cb(shapes.tube_rings(50, 5), R=60)
    S = 2 * pi * ((60 - sqrt(60 ** 2 - 25 ** 2)) - (60 - sqrt(60 ** 2 - 20 ** 2)))
    assert rel(c.r_n, pi * (25 ** 2 - 20 ** 2) / S) < 1e-12
    # I of the section = the table of strips = polygon
    ci = cb(shapes.i_rings(80, 30, 6, 8, b2=50, tf2=10), r_inner=30)
    ct = cb([an.width_table([(0, 10, 50, 50), (10, 72, 6, 6), (72, 80, 30, 30)])], r_inner=30)
    pts = [(-25, 0), (25, 0), (25, 10), (3, 10), (3, 72), (15, 72), (15, 80), (-15, 80), (-15, 72), (-3, 72),
           (-3, 10), (-25, 10)]
    cp = cb([pts], r_inner=30)
    assert rel(ci.e, ct.e) < 1e-12 and rel(ci.e, cp.e) < 1e-10 and rel(ci.I, cp.I) < 1e-10
    cs = cb([an.width_table([(0, 30), (60, 10)])], r_inner=ri)   # samples of the width = trapezium
    assert rel(cs.r_n, 20 * h / (10 - 30 + (30 * ro - 10 * ri) / h * log(ro / ri))) < 1e-12


def test_winkler_large_radius_stable():
    for R in (1e3, 1e6, 1e9):
        c = cb(shapes.rect_rings(10, 1.0), M=1.0, R=R)
        assert rel(c.e, 1.0 / (12 * R)) < 1e-7                # e → I/(A·R)
        assert c.warnings and abs(c.K_i - 1) < 1e-3
    assert not cb(shapes.rect_rings(10, 100), R=300).warnings
    with pytest.raises(ValueError):
        cb(shapes.rect_rings(10, 100), R=40)                # inner fibre r < 0


# ---------------------------------------------------------------------- 4. arcs and rings
R, F = 200.0, 100.0


def test_arc_quarter_and_half():
    a = an.arc_cantilever(R, pi / 2, Fr=F, E=E, I=I)
    assert rel(a.u_r, pi * F * R ** 3 / (4 * EI)) < 1e-12
    assert rel(a.u_t, -F * R ** 3 / (2 * EI)) < 1e-12
    assert rel(a.rot, -F * R ** 2 / EI) < 1e-12
    assert rel(a.ux, F * R ** 3 / (2 * EI)) < 1e-12 and rel(a.uy, a.u_r) < 1e-12
    assert rel(abs(a.M_fixed), F * R) < 1e-12
    a = an.arc_cantilever(R, pi / 2, Ft=F, E=E, I=I)          # ∫(1 − sin φ)² = 3π/4 − 2
    assert rel(a.u_t, (3 * pi / 4 - 2) * F * R ** 3 / EI) < 1e-12
    h = an.arc_cantilever(R, pi, Fr=F, E=E, I=I)
    assert rel(h.u_r, pi * F * R ** 3 / (2 * EI)) < 1e-12
    h = an.arc_cantilever(R, pi, Ft=F, E=E, I=I)
    assert rel(h.u_t, 1.5 * pi * F * R ** 3 / EI) < 1e-12
    C = an.arc_cantilever(R, pi, E=E, I=I).compliance        # symetrie poddajnosti (Maxwell)
    assert np.allclose(C, C.T, rtol=1e-12, atol=0)
    m = an.arc_cantilever(R, pi / 3, M=1e4, E=E, I=I)        # moment: rotation M·Rθ/EI
    assert rel(m.rot, 1e4 * R * pi / 3 / EI) < 1e-12


def test_arc_axial_shear_and_straight_limit():
    A, G, As = 600.0, 80769.0, 500.0
    a = an.arc_cantilever(R, pi / 2, Fr=F, E=E, I=I, A=A, axial=True, shear=True, G=G, A_s=As)
    ref = pi * F * R ** 3 / (4 * EI) + pi * R * F / (4 * E * A) + pi * R * F / (4 * G * As)
    assert rel(a.u_r, ref) < 1e-12
    Ls, Rb = 1000.0, 1e7                                     # nearly straight bar → cantilever FL³/3EI
    s = an.arc_cantilever(Rb, Ls / Rb, Fr=F, E=E, I=I)
    assert rel(s.u_r, F * Ls ** 3 / (3 * EI)) < 1e-4


def test_ring_pinch():
    r = an.ring_pinch(F, R, E=E, I=I)
    assert rel(r.dD_load, -0.1488 * F * R ** 3 / EI) < 2e-4 and rel(r.dD_perp, 0.1366 * F * R ** 3 / EI) < 2e-4
    assert rel(r.dD_load, -(pi / 4 - 2 / pi) * F * R ** 3 / EI) < 1e-12
    assert rel(r.dD_perp, (2 / pi - 0.5) * F * R ** 3 / EI) < 1e-12
    assert rel(r.M_load, -F * R / pi) < 1e-12 and rel(r.M_side, F * R * (0.5 - 1 / pi)) < 1e-12


def test_ring_vs_arc():
    """A ring with tension and shear = a quarter as a cantilever arc (clamping at the side, rotation at the top 0)."""
    kw = dict(E=E, I=I, A=600.0, axial=True, shear=True, A_s=500.0, nu=0.3)
    r = an.ring_pinch(F, R, **kw)
    a0 = an.arc_cantilever(R, pi / 2, Fr=-F / 2, **kw)
    a1 = an.arc_cantilever(R, pi / 2, M=1.0, **kw)
    Mt = -a0.rot / a1.rot
    ur, ut = a0.u_r + Mt * a1.u_r, a0.u_t + Mt * a1.u_t
    assert rel(2 * ur, r.dD_load) < 1e-12 and rel(2 * ut, r.dD_perp) < 1e-12


