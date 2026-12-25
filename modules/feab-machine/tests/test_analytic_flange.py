"""Bolted flange of ASME BPVC VIII-1 Mandatory Appendix 2 (modules/feab-machine/feab_machine/flange.py).

Sources: ASME BPVC Section VIII Division 1 (2021), Mandatory Appendix 2: 2-3 (loads and lever arms, table 2-6), 2-5 (bolt
loads, b = b0 / 0.5 sqrt(25.4 b0)), 2-7 (table 2-7.1 stress formulas; the T, U, Y, Z equations of figure 2-7.1; table 2-7.6
closed forms of F, V, f), 2-14 (rigidity index); gasket factors of table 2-5.1. The F and V charts (figures 2-7.2, 2-7.3)
start at g1/g0 = 1 with F = 0.908920 and V = 0.550103 (a straight hub, short h/h0), and table 2-7.1 lists T, U, Y, Z to
three digits. The load chain and the stresses are recomputed by hand from the code formulas.
"""
import math

import pytest

import feab_machine.flange as fl  # registers the calculator
from feab.analytic.registry import calculate
from feab.model.schema import SchemaError

WN = dict(P=2.0, A=520.0, B=310.0, C=460.0, t=45.0, g0=10.0, g1=20.0, h=60.0, G_o=380.0, N=15.0, n_bolts=16,
          bolt_d=24.0, S_a=172.0, S_b=172.0, S_fa=138.0, S_fo=138.0)


def test_k_factors_table_2_7_1():
    for K, ref in ((1.5, (1.71, 5.45, 4.96, 2.60)), (2.0, (1.51, 3.26, 2.96, 1.67))):   # T, U, Y, Z
        assert fl.k_factors(K) == pytest.approx(ref, abs=0.006)


def test_fvf_straight_hub_and_trends():
    F, V, f = fl.fvf_integral(1.0, 0.05)
    assert (F, V, f) == pytest.approx((0.908920, 0.550103, 1.0), abs=2e-6)
    F2, V2, f2 = fl.fvf_integral(3.0, 1.0)            # a thicker, longer hub: F and V fall (figures 2-7.2, 2-7.3)
    assert F2 < F and V2 < V and f2 >= 1.0
    assert fl.fvf_integral(4.0, 0.2)[2] > 5             # a short steep hub: large f (figure 2-7.6)


def test_weld_neck_by_hand():
    out = calculate("flange", WN)
    assert out["ok"], out["self_check"]
    r = out["results"]
    b0 = 7.5
    b = 0.5 * math.sqrt(25.4 * b0)                      # b0 > 6 mm
    G = 380.0 - 2 * b
    m, y = 3.0, 10000 * 0.00689475729                   # spiral wound stainless (table 2-5.1)
    H, Hp = math.pi / 4 * G ** 2 * 2.0, 2 * b * math.pi * G * m * 2.0
    Wm2 = math.pi * b * G * y
    Am = max((H + Hp) / 172.0, Wm2 / 172.0)
    Ab = 16 * math.pi / 4 * (24 - 1.22687 * 3) ** 2
    W = (Am + Ab) * 172.0 / 2
    assert (r["b"], r["G"], r["W_m1"], r["W_m2"], r["A_m"], r["A_b"]) == pytest.approx((b, G, H + Hp, Wm2, Am, Ab), rel=1e-12)
    HD, HT, HG = math.pi / 4 * 310 ** 2 * 2.0, H - math.pi / 4 * 310 ** 2 * 2.0, Hp
    R = (460 - 310) / 2 - 20
    hD, hG = R + 10, (460 - G) / 2
    hT = (R + 20 + hG) / 2
    Mo = HD * hD + HT * hT + HG * hG
    assert r["M_o"] == pytest.approx(Mo, rel=1e-12) and r["M_seating"] == pytest.approx(W * hG, rel=1e-12)
    T, U, Y, Z = fl.k_factors(520 / 310)
    h0 = math.sqrt(310 * 10)
    F, V, f = fl.fvf_integral(2.0, 60 / h0)
    e, d = F / h0, U * h0 * 100 / V
    L = (45 * e + 1) / T + 45 ** 3 / d
    SR = (1.33 * 45 * e + 1) * Mo / (L * 45 ** 2 * 310)
    s = r["operating"]
    assert s["S_H"] == pytest.approx(f * Mo / (L * 400 * 310), rel=1e-12)
    assert s["S_R"] == pytest.approx(SR, rel=1e-12)
    assert s["S_T"] == pytest.approx(Y * Mo / (45 ** 2 * 310) - Z * SR, rel=1e-12)
    assert s["J"] == pytest.approx(52.14 * V * Mo / (L * 2e5 * 100 * 0.3 * h0), rel=1e-12)
    assert max(c["utilization"] for c in out["checks"] if c["counts"]) <= 1.0


def test_loose_ring_and_custom_gasket():
    f = {k: v for k, v in WN.items() if k not in ("g0", "g1", "h")}
    out = calculate("flange", {**f, "flange_type": "loose_ring", "t": 60.0, "gasket": "custom", "m": 2.0, "y": 11.0,
                               "N": 10.0, "G_o": 360.0})
    assert out["ok"]
    r = out["results"]
    G = 360.0 - 10.0                                    # b0 = 5 mm <= 6: G = the mean diameter
    assert r["G"] == pytest.approx(G) and r["b"] == pytest.approx(5.0)
    assert r["h_D"] == pytest.approx(75.0) and r["h_T"] == pytest.approx((75.0 + (460 - G) / 2) / 2)
    Y = fl.k_factors(520 / 310)[2]
    assert r["operating"]["S_T"] == pytest.approx(Y * r["M_o"] / (60 ** 2 * 310), rel=1e-12)
    assert r["operating"]["S_H"] == 0 and r["seating"]["J"] == pytest.approx(
        109.4 * r["M_seating"] / (2e5 * 60 ** 3 * 0.2 * math.log(520 / 310)), rel=1e-12)


@pytest.mark.parametrize("bad, msg", [({"C": 370.0}, "G_o < C"), ({"g1": None}, "integral"), ({"bolt_d": 25.0}, "bolt_d"),
                                      ({"gasket": "custom"}, "custom"), ({"P": -1.0}, "minimum")])
def test_refusals(bad, msg):
    with pytest.raises(SchemaError, match=msg):
        calculate("flange", {**WN, **bad})


def test_hub_stress_limit_of_the_neck():
    """2-8: S_H <= min(1.5 S_f, 2.5 S_n) of an integral flange (S_n = the neck welded to the hub), 1.5 S_f of a loose one."""
    def limits(**kw):
        out = calculate("flange", {**WN, **kw})
        rows = {c["key"]: c for c in out["checks"]}
        return out, rows["operating_S_H"]["limit"], rows["seating_S_H"]["limit"]
    out, op, seat = limits()
    s = out["results"]
    (w,) = [w for w in out["warnings"] if "2.5 S_n" in w]
    assert (op, seat) == (1.5 * 138, 1.5 * 138)
    assert f"S_no >= {s['operating']['S_H'] / 2.5:.4g} MPa" in w and f"S_na >= {s['seating']['S_H'] / 2.5:.4g} MPa" in w
    out, op, seat = limits(S_na=60.0, S_no=100.0)                    # 2.5 S_n = 150 < 207 < 250
    assert (op, seat) == (1.5 * 138, 150.0) and not any("2.5 S_n" in w for w in out["warnings"])
    out, op, seat = limits(flange_type="loose_hub", S_na=60.0, S_no=60.0)
    assert (op, seat) == (1.5 * 138, 1.5 * 138) and not any("2.5 S_n" in w for w in out["warnings"])


def test_loose_hub_factors_and_stresses_by_hand():
    # F_L, V_L: the integral equations with C36 = C37 = 0; a long straight hub (h/h0 large) forgets its end, so F_L, V_L
    # tend to F, V of the integral flange; a short hub gives large F_L, V_L (figures 2-7.4, 2-7.5 rise to the left)
    FL, VL = fl.fv_loose(1.0, 3.0)
    F, V, _ = fl.fvf_integral(1.0, 3.0)
    assert (FL, VL) == pytest.approx((F, V), rel=2e-3)
    assert fl.fv_loose(1.0, 0.2)[0] > fl.fv_loose(1.0, 0.5)[0] > FL and fl.fv_loose(2.0, 0.2)[1] > fl.fv_loose(2.0, 0.5)[1]
    out = calculate("flange", {**WN, "flange_type": "loose_hub"})
    assert out["ok"]
    r = out["results"]
    h0 = math.sqrt(310 * 10.0)
    FL, VL = fl.fv_loose(2.0, 60 / h0)
    T, U, Y, Z = fl.k_factors(520 / 310)
    e, d = FL / h0, U * h0 * 100 / VL
    L = (45 * e + 1) / T + 45 ** 3 / d
    assert (r["F_L"], r["V_L"], r["f"], r["L"]) == pytest.approx((FL, VL, 1.0, L), rel=1e-12)
    assert r["h_D"] == pytest.approx((460 - 310) / 2) and "F" not in r      # loose lever arms
    s, Mo = r["operating"], r["M_o"]
    SR = (1.33 * 45 * e + 1) * Mo / (L * 45 ** 2 * 310)
    assert (s["S_H"], s["S_R"]) == pytest.approx((Mo / (L * 400 * 310), SR), rel=1e-12)
    assert s["J"] == pytest.approx(52.14 * VL * Mo / (L * 2e5 * 100 * 0.2 * h0), rel=1e-12)
    with pytest.raises(SchemaError, match="loose_hub"):
        calculate("flange", {**WN, "flange_type": "loose_hub", "h": None})
