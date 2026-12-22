"""Key, spline, pin and rivet calculators (modules/feab-machine/feab_machine/mech_joints.py) against hand calculations with the formulas of
the sources: DIN 6885-1:1968 key sizes and DIN 6892:2012 (p = 2 T K_lambda / (d h' l_tr n phi), phi = 0.75 for two keys,
also in the exercise sheet "WNV Aufgaben 1", TU Dresden / Bildungsportal Sachsen); Roloff/Matek, Maschinenelemente, chapter
"Bolzen- und Stiftverbindungen" (peak shear 4/3 F / (2 A), clevis pin bending M = F (t_S + 2 t_G) / 8, F t_S / 8,
F t_G / 4; radial pin
p_W = 6 T / (d D^2), p_N = 4 T / (d (D_N^2 - D^2)); longitudinal pin tau = 2 T / (d D l), p = 4 T / (d D l));
EN 1993-1-8:2005 tables 3.3, 3.4 and 3.8 (rivets). The numbers are recomputed here independently of the module; the
printed worked examples (Roloff/Matek pins and rivets) are in test_analytic_verification.py."""
import math

import pytest

import feab_machine.mech_joints  # noqa: F401
from feab_machine.mech_joints import key_size
from feab.analytic.registry import calculate
from feab.model.schema import SchemaError


def run(kind, **f):
    out = calculate(kind, f)
    assert out["ok"], out["self_check"]
    return out


def rows(out):
    return {r["key"]: r for r in out["checks"]}


def test_din6885_table():
    assert key_size(45) == (14, 9, 5.5, 3.8) and key_size(30) == (8, 7, 4.0, 3.3) and key_size(30.01) == (10, 8, 5.0, 3.3)
    with pytest.raises(SchemaError, match="outside DIN 6885-1"):
        key_size(600)


def test_parallel_key_din6892():
    """d = 45 (key 14 x 9, t1 = 5.5), l = 56 form A: l_tr = 42; T = 500 N m; F_t = 2 T / d = 22 222 N."""
    out = run("key_spline", connection="parallel_key", T=5e5, L=56, d=45, Re_shaft=370, Re_hub=250)
    r, Ft = out["results"], 2 * 5e5 / 45
    assert r["l_tr"] == 42 and r["p_shaft"] == pytest.approx(Ft / (5.5 * 42), rel=1e-12)
    assert r["p_hub"] == pytest.approx(Ft / (3.5 * 42), rel=1e-12)            # h - t1 = 3.5 < t2 = 3.8
    assert r["tau_key"] == pytest.approx(Ft / (14 * 42), rel=1e-12)
    c = rows(out)
    assert c["p_hub"]["limit"] == 250 and c["p_shaft"]["limit"] == 295        # min(Re_shaft, Re_key = 295)
    assert c["tau_key"]["limit"] == pytest.approx(295 / math.sqrt(3))
    assert r["l_required"] == pytest.approx(Ft / (3.5 * 250) + 14, rel=1e-12)  # hub governs, + b for form A
    two = run("key_spline", connection="parallel_key", T=5e5, L=56, d=45, Re_shaft=370, Re_hub=250, n_keys=2, form="B",
              K_A=1.5)["results"]
    assert two["l_tr"] == 56 and two["p_hub"] == pytest.approx(1.5 * Ft / (2 * 0.75 * 3.5 * 56), rel=1e-12)


def test_splines():
    """ISO 14 8 x 36 x 40, chamfer 0.3: d_m = 38, h' = 1.4; DIN 5480 W 45 x 2 x 21 (Roloff/Matek): d_m = m z = 42, h' = 0.5 (44.6 - (41 + 0.32)) = 1.64."""
    r = run("key_spline", connection="straight_spline", T=5e5, L=30, z=8, d=36, D=40, g=0.3, Re_shaft=370, Re_hub=250)["results"]
    assert r["p"] == pytest.approx(2 * 5e5 / (38 * 1.4 * 30 * 8 * 0.75), rel=1e-12)
    assert r["L_required"] == pytest.approx(30 * r["p"] / 250, rel=1e-12)
    r = run("key_spline", connection="involute_spline", T=5e5, L=30, z=21, m=2, d_B=45, Re_shaft=370, Re_hub=250)["results"]
    assert r["d_m"] == pytest.approx(42.0) and r["h_eff"] == pytest.approx(1.64)
    assert r["p"] == pytest.approx(2 * 5e5 / (42.0 * 1.64 * 30 * 21 * 0.75), rel=1e-12)


def test_key_spline_refusals():
    base = {"T": 5e5, "L": 56, "Re_shaft": 370, "Re_hub": 250}
    for f, msg in (({"connection": "parallel_key"}, "give d"), ({"connection": "involute_spline", "z": 21}, "give m, d_B"),
                   ({"connection": "parallel_key", "d": 45, "L": 10}, "not positive"),
                   ({"connection": "parallel_key", "d": 45, "b": 14, "h": 9, "t1": 9, "t2": 3}, "smaller than h"),
                   ({"connection": "parallel_key", "d": 45, "n_keys": 3}, "not one of")):
        with pytest.raises(SchemaError, match=msg):
            calculate("key_spline", {**base, **f})


def test_clevis_pin_roloff():
    out = run("pin", case="clevis", d=20, F=20000, t_rod=25, t_fork=12, Rm=600)
    r, A = out["results"], math.pi * 100
    assert r["M_b"] == pytest.approx(20000 * 49 / 8) and r["sigma_b"] == pytest.approx(32 * 122500 / (math.pi * 8000))
    assert r["tau"] == pytest.approx(4 / 3 * 20000 / (2 * A)) and r["p_rod"] == 40 and r["p_fork"] == pytest.approx(20000 / 480)
    assert (r["tau_allow"], r["sigma_b_allow"], r["p_allow"]) == pytest.approx((120, 180, 210))   # static 0.2 / 0.3 / 0.35 Rm
    for fit, M in (("fixed_fork", 20000 * 25 / 8), ("fixed_rod", 20000 * 12 / 4)):
        assert run("pin", case="clevis", d=20, F=20000, t_rod=25, t_fork=12, Rm=600, fit=fit)["results"]["M_b"] == pytest.approx(M)
    s = run("pin", case="single_shear", d=10, F=5000, t1=6, t2=8, tau_allow=80, sigma_b_allow=1, p_allow=100)
    assert rows(s)["p_1"]["utilization"] == pytest.approx(5000 / 60 / 100) and s["results"]["tau"] == pytest.approx(4 / 3 * 5000 / (25 * math.pi))


def test_shaft_pins_roloff():
    r = run("pin", case="radial_pin", d=8, T=1e5, D=32, D_hub=50, Rm=600, Rm_part=500)["results"]
    assert r["tau"] == pytest.approx(1e5 / (32 * 16 * math.pi)) and r["p_shaft"] == pytest.approx(6e5 / (8 * 32 ** 2))
    assert r["p_hub"] == pytest.approx(4e5 / (8 * (50 ** 2 - 32 ** 2))) and r["p_allow"] == pytest.approx(0.35 * 500)
    r = run("pin", case="longitudinal_pin", d=8, T=1e5, D=32, l=40, Rm=600, load="pulsating")["results"]
    assert r["tau"] == pytest.approx(2e5 / (8 * 32 * 40)) and r["p"] == pytest.approx(2 * r["tau"]) and r["tau_allow"] == 90
    for f, msg in (({"case": "clevis", "F": 1}, "give t_rod, t_fork"), ({"case": "radial_pin", "T": 1, "D": 30, "D_hub": 20},
                                                                       "larger than D"),
                   ({"case": "longitudinal_pin", "T": 1, "D": 30, "l": 20, "Rm": None, "tau_allow": 50}, "give Rm")):
        with pytest.raises(SchemaError, match=msg):
            calculate("pin", {"d": 8, "Rm": 600, **f})


def test_rivet_en1993():
    """Lap joint, 4 rivets in 2 rows, d0 = 17, t = 10, b = 120, e1 = 40, e2 = 30, p1 = p2 = 60, f_ur = 400, S235 plates:
    F_v,Rd = 0.6 400 227 / 1.25 = 43.58 kN; alpha_b = e1 / 3 d0 = 0.784, k1 = 2.5 (2.8 e2 / d0 - 1.7 = 3.24,
    1.4 p2 / d0 - 1.7 = 3.24): F_b,Rd = 2.5 0.784 360 17 10 / 1.25 = 96.0 kN; N_u,Rd = 0.9 (120 - 2 17) 10 360 / 1.25."""
    out = run("rivet", method="en1993", F=100000, n=4, rows=2, d0=17, t1=10, t2=12, b=120, e1=40, e2=30, p1=60, p2=60,
              f_ur=400, fu=360, fy=235)
    r, c, A0 = out["results"], rows(out), math.pi * 17 ** 2 / 4
    assert r["F_v_Rd"] == pytest.approx(0.6 * 400 * A0 / 1.25) and r["F_b_Rd"] == pytest.approx(2.5 * 40 / 51 * 360 * 170 / 1.25)
    assert c["net_section"]["limit"] == pytest.approx(0.9 * 860 * 360 / 1.25) and c["shear"]["demand"] == 25000
    assert c["min_p2"]["demand"] == pytest.approx(2.4 * 17) and c["min_p2"]["counts"]
    assert r["F_Rd"] == pytest.approx(4 * r["F_v_Rd"])                        # shear governs
    butt = run("rivet", method="en1993", joint="butt", F=100000, n=4, rows=4, d0=17, t1=10, t2=6, p1=100, f_ur=400, fu=360)
    L, beta = 300, 1 - (300 - 15 * 17) / (200 * 17)                           # 3.8: long joint, L_j = 300 > 15 d0
    assert butt["results"]["beta_Lf"] == pytest.approx(beta) and L > 255
    assert rows(butt)["shear"]["demand"] == 12500 and butt["results"]["t_bearing"] == 10


def test_rivet_allowable_and_blind():
    out = run("rivet", method="allowable", joint="butt", rivet="blind", F=5000, n=4, rows=2, d0=4.9, t1=2, t2=1.5,
              F_v_rivet=1200, F_t_rivet=1500, F_t=1000, p_allow=200, b=60, sigma_allow=120, e1=10, e2=10, p1=15, p2=20)
    c = rows(out)
    assert c["shear"]["demand"] == 625 and c["bearing"]["demand"] == pytest.approx(1250 / (4.9 * 2))
    assert c["combined"]["demand"] == pytest.approx(625 / 1200 + 250 / 1500) and not c["min_e1"]["counts"]
    assert c["net_section"]["demand"] == pytest.approx(5000 / ((60 - 2 * 4.9) * 2))
    al = run("rivet", method="allowable", F=3000, n=3, d0=5, t1=2, t2=2, tau_allow=100, p_allow=180)["results"]
    assert al["tau"] == pytest.approx(1000 / (6.25 * math.pi)) and al["F_Rd"] == pytest.approx(min(3 * 100 * 6.25 * math.pi, 3 * 5 * 2 * 180))
    for f, msg in (({"n": 3, "rows": 2}, "not divisible"), ({"method": "en1993"}, "give fu, f_ur"),
                   ({"F_t": 100}, "not covered"), ({"b": 9}, "no net section")):
        with pytest.raises(SchemaError, match=msg):
            calculate("rivet", {"method": "allowable", "F": 3000, "n": 3, "d0": 5, "t1": 2, "t2": 2, "tau_allow": 100,
                                "p_allow": 180, "sigma_allow": 100, **f})
