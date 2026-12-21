"""Steel member checks in the form of EN 1993-1-1 (feab/post/steel_check.py, command steel_check) on frame results.

References: the flexural buckling resistance of the column calculator (`feab.analytic.buckling.euler_buckling`, chi of
6.3.1.2), M_cr of a doubly symmetric I beam under a uniform moment (C1 = 1) by hand, the class limits of Table 5.2 and
the interaction of a member in pure compression (6.62 = N / (chi_z N_Rk))."""
import math

import pytest

from feab.analytic import profiles, shapes
from feab.analytic.buckling import euler_buckling
from feab.app import Session
from feab.post.steel_check import buckling_curves, check_member, effective_section, section_class
from tests.helpers import FRAME_E, frame_project

FY = 235.0


def session(members_load, supports, L=3000.0):
    p = frame_project({"A": [0, 0, 0], "B": [0, 0, L]} if members_load == "column" else {"A": [0, 0, 0], "B": [L, 0, 0]},
                      {"S": {"profile": "IPE 200"}}, [{"name": "M", "start": "A", "end": "B", "section": "S"}])
    p.materials[0].Re = FY
    s = Session(p, in_process=True)
    s.run("add_analysis", name="F", type="frame_static")
    for sup in supports:
        s.run("add_support", analysis="F", kind="frame_support", **sup)
    return s


def test_pinned_column_buckles_about_the_weak_axis():
    s = session("column", [{"node": "A", "fixed": ["ux", "uy", "uz", "rz"]}, {"node": "B", "fixed": ["ux", "uy", "rz"]}])
    s.run("add_load", analysis="F", case="N", kind="node_load", node="B", force=[0, 0, -100000.0])
    s.run("solve", analysis="F")
    out = s.run("steel_check", analysis="F")
    r = out["members"]["M"]["cases"]["N"]
    sec = profiles.get("IPE 200")
    ref = euler_buckling(3000.0, E=FRAME_E, section=sec, axis="z", fy=FY, curve="b")
    assert r["class"] == 1 and r["curves"]["z"] == "b" and r["curves"]["y"] == "a"
    assert r["chi_z"] == pytest.approx(ref.chi, rel=1e-9)
    assert r["utilization"]["6.62"] == pytest.approx(100000.0 / ref.N_b_Rd, rel=1e-6)
    assert out["members"]["M"]["governing"] == "6.62" and out["ok"] == (out["max_utilization"]["value"] <= 1)


def test_uniform_moment_beam_lateral_torsional_buckling():
    L, M = 4000.0, 2.0e7
    s = session("beam", [{"node": "A", "fixed": ["ux", "uy", "uz", "rx"]}, {"node": "B", "fixed": ["uy", "uz", "rx"]}], L)
    s.run("add_load", analysis="F", case="M", kind="node_load", node="A", moment=[0, M, 0])
    s.run("add_load", analysis="F", case="M", kind="node_load", node="B", moment=[0, -M, 0])
    s.run("solve", analysis="F")
    r = s.run("steel_check", analysis="F")["members"]["M"]["cases"]["M"]
    sec = profiles.get("IPE 200")
    E, G = FRAME_E, FRAME_E / (2 * 1.3)
    Mcr = math.pi ** 2 * E * sec.Iz / L ** 2 * math.sqrt(sec.Iw / sec.Iz + L ** 2 * G * sec.J / (math.pi ** 2 * E * sec.Iz))
    assert r["psi_y"] == pytest.approx(1.0, rel=1e-6) and r["My_Ed"] == pytest.approx(M, rel=1e-6)
    assert r["M_cr"] == pytest.approx(Mcr, rel=1e-6)                           # C1 = 1 for a uniform moment
    lam = math.sqrt(sec.Wpl_y * FY / Mcr)
    phi = 0.5 * (1 + 0.21 * (lam - 0.2) + lam ** 2)                              # curve a (rolled, h / b = 2)
    assert r["chi_LT"] == pytest.approx(1 / (phi + math.sqrt(phi ** 2 - lam ** 2)), rel=1e-9)
    restrained = s.run("steel_check", analysis="F", restrained=["M"])["members"]["M"]["cases"]["M"]
    assert restrained["chi_LT"] == 1.0 and restrained["utilization"]["6.61"] < r["utilization"]["6.61"]


def test_section_classes_and_curves():
    ipe = profiles.get("IPE 200")
    assert section_class(ipe, 235.0, compression=False)[0] == 1
    slender = shapes.i_shape(800.0, 200.0, 5.0, 12.0)                            # welded, web 776 / 5 = 155 > 124 eps
    assert section_class(slender, 235.0, compression=False) == (4, "web")
    assert buckling_curves(slender) == ("b", "c", "d")
    chs = shapes.tube(100.0, 1.6)                                                 # d / t = 62.5: class 2 (50 < 62.5 <= 70)
    assert section_class(chs, 235.0, True)[0] == 2
    assert section_class(chs, 355.0, True)[0] == 4                               # S355: 90 eps^2 = 59.6 < 62.5
    r = check_member(slender, 235.0, 210000.0, 80769.0, 5000.0, 0.0, (1e6, 1e6, 1e6), (0, 0, 0), (0.0, 0.0))
    assert r["class"] == 4 and r["ok"] and r["W_eff_y"] < slender.Wel_y and "note" not in r
    r_chs = check_member(chs, 355.0, 210000.0, 80769.0, 2000.0, 1000.0, (0, 0, 0), (0, 0, 0), (0.0, 0.0))
    assert r_chs["class"] == 4 and not r_chs["ok"] and "class 4" in r_chs["note"]


def test_class4_effective_section_en1993_1_5():
    slender = shapes.i_shape(800.0, 200.0, 5.0, 12.0)                            # bw = 776, tw = 5, cf = 97.5, tf = 12
    A_eff, W_eff_y, W_eff_z = effective_section(slender, 235.0)
    # Pure compression (eps = 1): flange cf/tf = 8.125 -> lam_p = 8.125 / (28.4 * sqrt(0.43)) = 0.436 < 0.748 -> rho_f = 1.0
    # Web bw/tw = 155.2 -> lam_p = 155.2 / (28.4 * 2.0) = 2.73239 -> rho_w = (lam_p - 0.22) / lam_p^2
    lam_w = 776.0 / 5.0 / (28.4 * 2.0)
    rho_w = (lam_w - 0.22) / lam_w ** 2
    assert A_eff == pytest.approx(slender.A - (1.0 - rho_w) * 776.0 * 5.0, rel=1e-9)
    assert W_eff_y < slender.Wel_y and W_eff_z == pytest.approx(slender.Wel_z, rel=1e-9)
    r = check_member(slender, 235.0, 210000.0, 80769.0, 5000.0, 1.0e5, (1e6, 1e6, 1e6), (0, 0, 0), (0.0, 0.0))
    assert r["N_Rk"] == pytest.approx(A_eff * 235.0, rel=1e-9)
    assert r["My_Rk"] == pytest.approx(W_eff_y * 235.0, rel=1e-9)

    rhs = shapes.rhs(300.0, 4.0, 200.0)                                          # Class 4 walls at S355
    A_r, Wy_r, Wz_r = effective_section(rhs, 355.0)
    assert A_r < rhs.A and Wy_r < rhs.Wel_y and Wz_r < rhs.Wel_z


def test_tension_and_the_shear_of_the_weak_direction_count():
    sec = profiles.get("IPE 200")
    N, M = sec.A * FY, sec.Wpl_y * FY
    args = (sec, FY, 210000.0, 80769.0, 1000.0, 0.0)
    m = (0.5 * M,) * 3
    zero = (0.0, 0.0, 0.0)
    r = check_member(*args, m, zero, (0.0, 0.0), N_t=0.8 * N, restrained=True)
    assert r["utilization"]["section"] == pytest.approx(1.3, rel=1e-12) and not r["ok"]
    vz, vy = sec.Av_z * FY / math.sqrt(3), sec.Av_y * FY / math.sqrt(3)
    assert vz < 0.9 * vy
    assert check_member(*args, zero, zero, (0.0, 0.9 * vz))["utilization"]["shear"] == pytest.approx(0.9, rel=1e-12)
    assert check_member(*args, zero, zero, (0.9 * vy, 0.0))["utilization"]["shear"] == pytest.approx(0.9, rel=1e-12)
    r = check_member(*args, m, zero, (0.0, 0.75 * vz), restrained=True)                    # 6.2.8: rho = 0.25
    assert r["utilization"]["section"] == pytest.approx(0.5 / 0.75, rel=1e-12)


def test_the_steel_check_of_a_tie_takes_the_tension():
    s = session("column", [{"node": "A", "fixed": ["ux", "uy", "uz", "rz"]}, {"node": "B", "fixed": ["ux", "uy", "rz"]}])
    s.run("add_load", analysis="F", case="N", kind="node_load", node="B", force=[0, 0, 100000.0])
    s.run("solve", analysis="F")
    r = s.run("steel_check", analysis="F")["members"]["M"]["cases"]["N"]
    assert r["utilization"]["section"] == pytest.approx(100000.0 / (profiles.get("IPE 200").A * FY), rel=1e-6)


def test_slender_flange_in_weak_axis_bending():
    """EN 1993-1-5 Table 4.2, the largest compression at the free edge of the outstand: k = 0.57 - 0.21 psi + 0.07 psi^2."""
    b, tw, tf, fy = 600.0, 8.0, 10.0, 355.0
    sec = shapes.i_shape(400.0, b, tw, tf)
    c, psi = (b - tw) / 2, tw / b
    lam = c / tf / (28.4 * math.sqrt(235.0 / fy) * math.sqrt(0.57 - 0.21 * psi + 0.07 * psi ** 2))
    lost = (1 - (lam - 0.188) / lam ** 2) * c
    a, at = 2 * lost * tf, b / 2 - lost / 2                                        # both flanges, the strips at the compressed edges
    y = -a * at / (sec.A - a)
    W = (sec.Iz + sec.A * y ** 2 - a * (at - y) ** 2) / (b / 2 - y)
    assert effective_section(sec, fy)[2] == pytest.approx(W, rel=1e-9) and W < 0.75 * sec.Wel_z
