"""Findings of the review of 2026-12-21 in the calculators and the fatigue kernels (revize/REVIZE_FEAB_2026-12-21_2.md): every
test compares with a closed form or an independent integration and fails on the code before the fix."""
import math

import numpy as np
import pytest

from feab.analytic import shapes
from feab.analytic.registry import calculate
from feab.kernel import critical_plane as cpk
from feab.kernel import rainflow as rf
from feab.kernel.heat import gap_conductance
from feab.model.schema import SchemaError
from feab.post.fracture import grow, stress_intensity
from feab.post.steel_check import check_member
from tests.helpers import frame_project, frame_solve
from tests.test_cavity_radiation import Surf, factors, rect

E = 210000.0


def row(r: dict, key: str) -> dict:
    return next(c for c in r["checks"] if c["key"] == key)


# ---------------------------------------------------------------------------------------------------- bolts
def joint(**kw) -> dict:
    return calculate("bolt_joint", {"d": 10.0, "layers": [{"t": 10.0, "E": E}] * 2, "n": 0.5, "preload": "force",
                                    "preload_value": 25000.0, **kw})


def test_the_inner_plate_of_a_double_shear_joint_takes_the_whole_force():
    """N3: three plates of 10 mm, F_Q = 60 kN: the inner one bears 60 kN, F_b,Rd = k1 alpha_b f_u d t / gamma_M2."""
    def bearing(t, **kw):
        r = calculate("bolt_joint", {"d": 16.0, "layers": [{"t": x, "E": E} for x in t], "n": 0.5, "preload": "force",
                                     "preload_value": 80000.0, "F_Q": 60000.0, "en1993": {"fu": 360.0, "n_shear": 2, **kw}})
        return row(r, "en_bearing")
    b = bearing((10, 10, 10))
    assert b["demand"] == pytest.approx(60000) and b["limit"] == pytest.approx(2.5 * 360 * 16 * 10 / 1.25)
    thin = bearing((4, 10, 4))                                           # 30 kN on 4 mm is worse than 60 kN on 10 mm
    assert thin["demand"] == pytest.approx(30000) and thin["limit"] == pytest.approx(2.5 * 360 * 16 * 4 / 1.25)


def test_the_bending_moment_counts_in_the_fatigue_of_a_bolt():
    """N11: M_b goes with F_A from zero: its amplitude M_b / (2 W_s) of the stress area adds to that of the axial force."""
    a, b = joint(F_A=5000.0), joint(F_A=5000.0, M_b=20000.0)
    ds = math.sqrt(4 * a["results"]["A_s"] / math.pi) if "A_s" in a["results"] else 0.5 * (9.0256 + 8.1597)
    assert b["results"]["sigma_a"] - a["results"]["sigma_a"] == pytest.approx(20000 / (math.pi * ds ** 3 / 32) / 2, rel=2e-3)
    assert row(b, "fatigue")["demand"] > 5 * row(a, "fatigue")["demand"]


def test_a_transverse_load_takes_the_larger_embedding():
    """N16: two layers, one inner interface, roughness 10-40: 3 + 2 x 3 + 2 = 11 um axially, 3 + 2 x 4.5 + 2.5 = 14.5 with shear."""
    assert joint()["results"]["f_Z"] == pytest.approx(0.011)
    assert joint(F_Q=3000.0)["results"]["f_Z"] == pytest.approx(0.0145)


# ---------------------------------------------------------------------------------------------------- beams, columns, curved bars
def test_a_beam_fixed_on_the_left_with_an_inner_support():
    """S2: refused as a mechanism, its mirror image passed."""
    base = {"length": 3000.0, "E": E, "I": 1.9e7}
    for right in ("pinned", "free"):
        a = calculate("beam", {**base, "left": "fixed", "right": right, "inner": [1200.0],
                               "loads": [{"kind": "force", "value": 10000.0, "x": 2500.0}]})
        b = calculate("beam", {**base, "left": right, "right": "fixed", "inner": [1800.0],
                               "loads": [{"kind": "force", "value": 10000.0, "x": 500.0}]})
        assert a["ok"] and all(c["ok"] for c in a["self_check"])
        assert a["results"]["extremes"]["M"]["abs"]["value"] == \
            pytest.approx(b["results"]["extremes"]["M"]["abs"]["value"], rel=1e-9)


@pytest.mark.parametrize("load", [{"kind": "force", "value": 1000.0, "x": -100.0}, {"kind": "moment", "value": 1e6, "x": 1500.0},
                                  {"kind": "distributed", "value": 1.0, "x": 1200.0, "end": 1500.0}])
def test_a_load_beside_the_beam_is_refused(load):
    with pytest.raises((SchemaError, ValueError), match="outside the beam"):
        calculate("beam", {"length": 1000.0, "E": E, "I": 1e6, "loads": [load]})


def test_open_sections_warn_of_torsional_flexural_buckling():
    def warnings(**section):
        return " ".join(calculate("column", {"length": 1000.0, "E": E, "section": section, "fy": 235.0, "curve": "b",
                                             "N_Ed": 1.0})["warnings"])
    assert "torsional-flexural" in warnings(profile="L 100x8") and "torsional-flexural" in warnings(profile="UPE 200")
    assert "torsional-flexural" not in warnings(profile="HEB 200")


def test_a_curved_bar_with_flanges_warns():
    def warnings(**section):
        r = calculate("curved_beam", {"section": section, "r_inner": 100.0, "M": 1e6})
        return " ".join(r["warnings"])
    assert "bends the flanges" in warnings(profile="IPE 100")
    assert "bends the flanges" not in warnings(shape="rect", dims={"b": 10.0, "h": 40.0})


# ---------------------------------------------------------------------------------------------------- rotors, vibration
def test_the_resonance_with_the_second_critical_speed_is_found():
    n2 = calculate("critical_speed", {"model": "uniform", "L": 1000.0, "d": 50.0})["results"]["n_cr2"]
    r = calculate("critical_speed", {"model": "uniform", "L": 1000.0, "d": 50.0, "n": n2})
    assert row(r, "resonance")["utilization"] > 1 and any("mode 2" in w for w in r["warnings"])
    r = calculate("critical_speed", {"model": "uniform", "L": 1000.0, "d": 50.0, "n": 0.5 * n2})
    assert row(r, "resonance")["utilization"] < 1


def test_the_first_mode_with_a_very_heavy_tip_mass():
    """N9: a bar with a tip mass 1e4 times its own: omega = sqrt(EA / (L (m + m_bar / 3)))."""
    f = {"model": "bar", "E": 2e5, "L": 100.0, "A": 100.0, "mass_per_length": 1e-8, "tip_mass": 0.01, "modes": 2}
    want = math.sqrt(2e5 * 100 / 100 / (0.01 + 1e-6 / 3)) / (2 * math.pi)
    assert calculate("natural_frequency", f)["results"]["f"][0] == pytest.approx(want, rel=1e-4)


# ---------------------------------------------------------------------------------------------------- plates, springs
def test_the_stress_under_a_central_force_does_not_depend_on_the_output_points():
    """N14: r_eq = 0.325 t: sigma = 3 P / (2 pi t^2) ((1 + nu) ln(a / r_eq) + 1) of a simply supported plate (Roark)."""
    a, t, nu, P = 100.0, 5.0, 0.3, 1000.0
    want = 3 * P / (2 * math.pi * t ** 2) * ((1 + nu) * math.log(a / (0.325 * t)) + 1)
    for points in (41, 401, 4001):
        r = calculate("plate", {"a": a, "t": t, "E": E, "nu": nu, "P": P, "edge": "simply_supported", "points": points})
        assert r["results"]["sigma_max"] == pytest.approx(want, rel=0.01)


def test_a_patch_beyond_the_edge_of_the_plate_is_refused():
    with pytest.raises(SchemaError, match="beyond the edge"):
        calculate("plate", {"shape": "rectangular", "a": 100.0, "b": 100.0, "t": 3.0, "E": E, "P": 1000.0,
                            "edge": "simply_supported", "x0": 95.0, "y0": 50.0, "u": 40.0, "v": 40.0})


def test_springs_past_their_travel():
    disc = {"type": "disc", "De": 50.0, "Di": 25.4, "t": 2.0}
    with pytest.raises(SchemaError, match="h0 > 0"):
        calculate("helical_spring", {**disc, "h0": 0.0, "s": 0.5})
    assert any("beyond the flat position" in w for w in calculate("helical_spring", {**disc, "h0": 1.4, "s": 3.0})["warnings"])
    r = calculate("helical_spring", {"type": "compression", "d": 3.0, "D": 24.0, "n": 8.0, "L0": 60.0, "s": 50.0})
    assert any("solid length" in w for w in r["warnings"])


# ---------------------------------------------------------------------------------------------------- frames, steel
def test_an_arc_with_a_released_end_torque_keeps_its_torsional_stiffness():
    """N13: T released at a held end = a held end whose rotation about the axis is free (the end elements are chords: the
    difference falls with their length)."""
    R, c = 1000.0, math.cos(math.pi / 4)
    nodes, sec = {"A": [R, 0, 0], "B": [0, R, 0]}, {"S": {"shape": "tube", "dims": {"D": 60.0, "t": 4.0}}}
    m = {"name": "m", "start": "A", "end": "B", "section": "S", "through": [R * c, R * c, 0], "segments": 200}
    load = {"q": [{"kind": "member_load", "member": "m", "q": [0, 0, -1.0]}]}
    free = frame_solve(frame_project(nodes, sec, [m]), "frame_static",
                       [{"node": "A"}, {"node": "B", "fixed": ["ux", "uy", "uz", "ry", "rz"]}], load).member("m")
    rel = frame_solve(frame_project(nodes, sec, [{**m, "release_end": ["T"]}]), "frame_static",
                      [{"node": "A"}, {"node": "B"}], load).member("m")
    for k in ("T", "My"):
        assert np.abs(rel[k]).max() == pytest.approx(np.abs(free[k]).max(), rel=0.03)
    assert np.abs(rel["u"][:, 2]).max() == pytest.approx(np.abs(free["u"][:, 2]).max(), rel=0.01)
    assert np.abs(free["T"]).max() > 1000


def test_the_shear_of_a_round_tube_is_its_resultant():
    sec = shapes.tube(100.0, 5.0)
    V = 1.2 * sec.Av_y * 235 / math.sqrt(3)
    for deg in (0, 45, 90):
        a = math.radians(deg)
        r = check_member(sec, 235.0, E, 81000.0, 1000.0, 0.0, (0, 0, 0), (0, 0, 0), (V * math.sin(a), V * math.cos(a)))
        assert r["utilization"]["shear"] == pytest.approx(1.2, rel=1e-6) and not r["ok"]


# ---------------------------------------------------------------------------------------------------- fracture
def test_a_crack_that_grows_only_at_the_surface_has_a_finite_life():
    """N1: dK at the deepest point under the threshold, at the surface over it: integration of both points by small steps."""
    a, c, t, sb, C, m, th = 7.0, 8.0, 10.0, 200.0, 1.65e-8, 3.0, 2.0
    r = grow("surface", a, c, t, dsm=0.0, dsb=sb, dK_th=th, K_mat=300, Re=355, Rm=510, sm=0.0, sb=sb)
    N, x, y = 0.0, a, c
    while y < r["c"][-1]:                                                # to the size where the crack leaves the FAD
        kA, kC = stress_intensity("surface", x, y, t, 0.0, sb)
        va, vc = (C * k ** m if k > th else 0.0 for k in (kA, kC))
        assert va or vc
        dN = 0.002 * min(x / va if va else math.inf, y / vc if vc else math.inf)
        x, y, N = x + va * dN, y + vc * dN, N + dN
    assert r["end"] == "fad" and math.isfinite(r["life"]) and r["life"] == pytest.approx(N, rel=0.05)


# ---------------------------------------------------------------------------------------------------- fatigue kernels
def critical_plane(F, S, crit, SD=200.0, Rm=600.0, k2=0.0):
    planes, one = 100, np.ones(1)
    kf = cpk.findley_k(math.sqrt(3)) if crit == 0 else 0.0
    out, N = [np.zeros(1) for _ in range(3)], np.zeros((1, 3))
    cpk.critical_plane_nodes(np.ascontiguousarray(F, float), np.ascontiguousarray(S, float), np.arange(1),
                             cpk.hemisphere(planes), 3, math.sqrt(2 * math.pi / planes), crit, kf, cpk.findley_lambda(kf),
                             rf.MEAN_GOODMAN if crit else 0, SD * one, 1e6 * one, 5.0 * one, k2 * one, Rm * one, 1e6, True, 18,
                             *out, N)
    return [float(x[0]) for x in out], N[0]


def test_the_normal_criterion_finds_the_plane_with_the_mean_stress_below_the_limit():
    """N5: x +-100 without mean, y +-90 about 300: no damage on either plane; the safety is the one of y,
    1 / (90 / 200 + 300 / 600) = 1.05, not 200 / 100 = 2 of x."""
    t = np.array([0.0, 1.0, 0.0, -1.0])
    S = np.zeros((1, 6, 3))
    S[0, 0, 0], S[0, 1, 1], S[0, 1, 2] = 100.0, 90.0, 300.0
    (_, safety, _), n = critical_plane(np.column_stack([t, t, np.ones(4)]), S, 1)
    assert safety == pytest.approx(1 / (90 / 200 + 300 / 600), rel=0.01) and abs(n[1]) > 0.98


def test_the_lost_sign_of_a_shear_reversal_is_measured():
    """N4: tension 100 + shear +-100 from two cases: the signed von Mises keeps its sign, its range is 0 although the shear
    swings by 200; one proportional case has nothing to lose."""
    S = np.zeros((1, 6, 2))
    S[0, 0, 0], S[0, 3, 1] = 100.0, 100.0
    F = np.array([[1.0, 0.0], [1.0, 1.0], [1.0, 0.0], [1.0, -1.0]])
    own, full = np.zeros(1), np.zeros(1)
    rf.range_loss(F, S, 0, own, full)
    assert full[0] == pytest.approx(100 * math.sqrt(3), rel=1e-9) and own[0] < 0.5 * full[0]
    S[0, :, 1] = [50.0, 0, 0, 0, 0, 0]
    rf.range_loss(F, S, 0, own, full)
    assert own[0] == pytest.approx(full[0], rel=1e-9)


# ---------------------------------------------------------------------------------------------------- heat across a gap, cavities
@pytest.mark.parametrize("gap", [0.1, 2.0, 10.0])
def test_a_gap_conducts_only_over_the_smaller_surface(gap):
    """S7: a foot 10 x 10 over a panel 20 x 20: 100 mm2 whichever is the slave."""
    s = Surf()
    s.add(rect([0, 0, 0], [20, 0, 0], [0, 20, 0], 10, 10), 0)
    s.add(rect([5, 5, gap], [10, 0, 0], [0, 10, 0], 4, 4, flip=True), 1)
    n, t, g = s.arrays()
    for slave in (0, 1):
        area = gap_conductance(n, t[g == slave], t[g == 1 - slave], 1.0)[3][0]
        assert area == pytest.approx(100, rel=0.08)


@pytest.mark.parametrize("patch_size,tol", [(5.0, 0.01), (20.0, 0.05)])
def test_a_screen_between_large_patches(patch_size, tol):
    """S8: two squares 10 x 10 at 5 mm with a screen 5 x 5 in the middle: against a Monte Carlo integral; also with one patch
    per square (it was 0.13 instead of 0.24)."""
    rng = np.random.default_rng(0)
    a, b = rng.random((2, 400_000, 2)) * 10
    r2 = ((a - b) ** 2).sum(1) + 25
    m = (a + b) / 2
    seen = ~((np.abs(m - 5) < 2.5).all(1))
    ref = (seen * 25 / r2 ** 2).mean() * 100 / math.pi
    lo, up = rect([0, 0, 0], [10, 0, 0], [0, 10, 0], 8, 8), rect([0, 0, 5], [10, 0, 0], [0, 10, 0], 8, 8, flip=True)
    screen = [rect([2.5, 2.5, 2.5], [5, 0, 0], [0, 5, 0], 4, 4, flip=f) for f in (False, True)]
    assert factors(lo, up, *screen, patch_size=patch_size)[0][0, 1] == pytest.approx(ref, abs=tol)
