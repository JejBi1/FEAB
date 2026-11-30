"""Fillet welds as lines: throat stresses of a weld group (hand cases, back-integration), EN 1993-1-8, S-N curves."""
import math

import pytest

from feab.analytic import registry, welds


def test_beta_w():
    assert welds.beta_w(235) == 0.8 and welds.beta_w(275) == 0.85 and welds.beta_w(355) == 0.9 and welds.beta_w(460) == 1.0


def test_weld_sn_en1993_and_iiw():
    assert welds.damage([36.0], [2e6], 36.0, False, "EN 1993-1-9") == pytest.approx(1.0)
    assert welds.damage([80.0], [2e6], 80.0, True, "EN 1993-1-9") == pytest.approx(1.0)
    assert welds.damage([10.0], [1e9], 36.0, False, "EN 1993-1-9") == 0.0             # below the cut-off
    assert welds.damage([36.0], [2e6], 36.0, False, "EN 1993-1-9", 1.15) == pytest.approx(1.15 ** 3)
    assert welds.damage([36.0], [2e6], 36.0, False, "IIW") == pytest.approx(1.0)
    sD = 0.737 * 36                                                                     # m = 5 branch to 1e8
    assert welds.sn_cycles(0.9 * sD, 36, False, "EN 1993-1-9") == pytest.approx(5e6 / 0.9 ** 5)
    s_k = 36 * (2e6 / 1e7) ** (1 / 3)                                                   # IIW knee at 1e7
    assert welds.sn_cycles(s_k, 36, False, "IIW") == pytest.approx(1e7)
    assert welds.sn_cycles(0.5 * s_k, 36, False, "IIW", "constant") == pytest.approx(1e7 * 2 ** 22)
    assert welds.sn_cycles(0.5 * s_k, 36, False, "IIW", "variable") == pytest.approx(1e7 * 2 ** 5)
    t_k = 80 * (2e6 / 1e8) ** 0.2
    assert welds.sn_cycles(0.5 * t_k, 80, True, "IIW") == pytest.approx(1e8 * 2 ** 9)


def test_hot_spot_weights():
    assert welds.hot_spot(100, 100) == pytest.approx(100) and welds.hot_spot(100, 100, "coarse") == pytest.approx(100)
    assert welds.hot_spot(110, 100) == pytest.approx(1.67 * 110 - 0.67 * 100)


def test_two_longitudinal_welds_in_shear():
    """Two welds a = 5, L = 100 along y carry V_y = 10 kN: tau_par = F / (2 a L) = 10 MPa, nothing else."""
    lines = [((0, 0), (100, 0), 5.0), ((0, 50), (100, 50), 5.0)]
    g = welds.group(lines, {"V_y": 10000.0}, ref=(50, 25))
    for p in welds.points(g, [1, -1]):
        assert p["tau_par"] == pytest.approx(10.0) and abs(p["sigma_perp"]) < 1e-12 and abs(p["tau_perp"]) < 1e-12


def test_transverse_weld_in_tension_and_bending():
    """One weld a = 4, L = 100 along y at z = 0 under N = 20 kN: sigma_x = 50 MPa -> sigma_perp = tau_perp = 50/sqrt 2.
    Bending M_z of the same line: sigma_x = -M_z y / I, I = a L^3 / 12 (folded throat, elastic)."""
    g = welds.group([((-50, 0), (50, 0), 4.0)], {"N": 20000.0})
    p = welds.points(g, [1])[0]
    assert p["sigma_perp"] == pytest.approx(50 / math.sqrt(2)) and p["tau_perp"] == pytest.approx(50 / math.sqrt(2))
    assert welds.directional(p["sigma_perp"], p["tau_perp"], p["tau_par"]) == pytest.approx(50 * math.sqrt(2))
    g = welds.group([((-50, 0), (50, 0), 4.0)], {"M_z": 1e6})
    I = 4 * 100 ** 3 / 12
    ends = welds.points(g, [1])
    assert welds.stress_at(g, (50, 0))[0] == pytest.approx(-1e6 * 50 / I)
    assert ends[0]["sigma_perp"] == pytest.approx(1e6 * 50 / I / math.sqrt(2))


def test_rectangle_group_torsion_and_back_integration():
    """Weld all round a 100 x 60 rectangle, a = 5: torsion tau = M_x r / I_p with I_p = sum a int r^2 ds; every load
    case integrates back to the applied loads (also with a load point away from the centroid)."""
    a, b, h = 5.0, 100.0, 60.0
    lines = [((0, 0), (b, 0), a), ((b, 0), (b, h), a), ((b, h), (0, h), a), ((0, h), (0, 0), a)]
    g = welds.group(lines, {"M_x": 1e6}, ref=(b / 2, h / 2))
    Ip = a * (2 * (b ** 3 / 12 + b * (h / 2) ** 2) + 2 * (h ** 3 / 12 + h * (b / 2) ** 2))
    assert g["I_p"] == pytest.approx(Ip)
    s = welds.stress_at(g, (b / 2, h / 2))
    assert math.hypot(s[1], s[2]) == pytest.approx(1e6 * math.hypot(b / 2, h / 2) / Ip)
    loads = {"N": 3e3, "V_y": 2e3, "V_z": -4e3, "M_x": 5e5, "M_y": 2e5, "M_z": -3e5}
    g = welds.group(lines, loads, ref=(130.0, -20.0))
    back = welds.back_integrate(g, [1, -1, 0, 1])
    for k, v in back.items():
        assert v == pytest.approx(g["loads"][k], rel=1e-12, abs=1e-6), k


def test_weld_calculator():
    out = registry.calculate("weld", {
        "lines": [{"start": [0, 0], "end": [100, 0], "a": 5}, {"start": [0, 50], "end": [100, 50], "a": 5}],
        "fu": 360, "fy": 235, "V_y": 10000, "N": 5000, "M_z": 1e5, "ref": [50, 25],
        "fatigue": {"load_range": {"V_y": 10000}, "spectrum": [[1.0, 1e6]]}})
    assert out["ok"], [c for c in out["self_check"] if not c["ok"]]
    rows = {r["key"]: r for r in out["checks"]}
    assert rows["directional"]["limit"] == pytest.approx(360 / (0.8 * 1.25)) and rows["directional"]["counts"]
    assert not rows["simplified"]["counts"]
    f = out["results"]["fatigue"]
    assert f["d_tau_w"] == pytest.approx(10.0) and f["D_tau"] == 0.0               # 10 * 1.15 < 0.457 * 80: cut-off
    al = registry.calculate("weld", {"lines": [{"start": [0, 0], "end": [80, 0], "a": 2}], "fu": 260, "fy": 215, "N": 1000,
                                     "base_material": "other"})
    assert not any(r["counts"] for r in al["checks"]) and any("EN 1999" in w for w in al["warnings"])
    assert any("a < 3 mm" in w for w in al["warnings"])


def test_iiw_damage_limit_for_a_varying_mean_stress():
    """IIW-1823-07, 4.3.1: D = 0.5 for a variable amplitude spectrum, D = 0.2 for a strongly varying mean stress."""
    base = {"lines": [{"start": [0, 0], "end": [100, 0], "a": 5}], "fu": 360, "fy": 235, "N": 1000,
            "fatigue": {"load_range": {"N": 20000}, "spectrum": [[1.0, 1e5]], "curve": "IIW"}}
    lim = {r["key"]: r for r in registry.calculate("weld", base)["checks"]}["fatigue"]["limit"]
    assert lim == 0.5
    v = {**base, "fatigue": {**base["fatigue"], "mean_stress": "varying"}}
    out = registry.calculate("weld", v)
    assert {r["key"]: r for r in out["checks"]}["fatigue"]["limit"] == 0.2
    assert "4.3.1" in out["validity"]["fatigue"] and "to be confirmed" not in out["validity"]["fatigue"]
    en = registry.calculate("weld", {**v, "fatigue": {**v["fatigue"], "curve": "EN 1993-1-9"}})
    assert {r["key"]: r for r in en["checks"]}["fatigue"]["limit"] == 1.0
    assert any("only for the IIW curve" in w for w in en["warnings"]) and "NOTE 3" in en["validity"]["fatigue"]


def test_sn_range_is_the_inverse_of_sn_cycles():
    for curve in ("EN 1993-1-9", "IIW"):
        for amp in ("variable", "constant"):
            for shear, fat in ((False, 36.0), (True, 80.0)):
                for n in (1e4, 2e6, 6e6, 3e7, 5e7, 9e7):
                    s = welds.sn_range(n, fat, shear, curve, amp)
                    assert welds.sn_cycles(s, fat, shear, curve, amp) == pytest.approx(n, rel=1e-12), (curve, amp, shear, n)
    assert welds.sn_range(2e6, 36, False, "IIW", "constant") == pytest.approx(36.0)
    s_k = 36 * (2e6 / 1e7) ** (1 / 3)                                                   # IIW 3.2: m = 22 beyond 1e7
    assert welds.sn_range(1e9, 36, False, "IIW", "constant") == pytest.approx(s_k * 100 ** (-1 / 22))
    assert welds.sn_range(1e9, 36, False, "IIW", "variable") == pytest.approx(s_k * 100 ** (-1 / 5))
    assert welds.sn_range(1e9, 36, False, "EN 1993-1-9") == pytest.approx(0.549 * 0.737 * 36, rel=2e-3)  # cut-off


def test_iiw_constant_amplitude_compares_the_range_with_the_sn_curve():
    """IIW-1823-07, 4.3 eq. (4.2) and 3.2: one transverse weld a = 5, L = 100 under a range N = 20 kN x 0.4: Delta sigma_w
    = 16 MPa, 1e8 cycles; Delta sigma_R,k(1e8) = 36 (2e6 / 1e7)^(1/3) (1e7 / 1e8)^(1/22) (m = 22 beyond the knee),
    Delta sigma_R,d = Delta sigma_R,k / 1.15; criterion (16 / Delta sigma_R,d)^2 <= CV = 1.0; damage n / N = ratio^22."""
    base = {"lines": [{"start": [-50, 0], "end": [50, 0], "a": 5}], "fu": 360, "fy": 235, "N": 1000,
            "fatigue": {"load_range": {"N": 20000}, "spectrum": [[0.4, 1e8]], "curve": "IIW", "amplitude": "constant"}}
    out = registry.calculate("weld", base)
    rows = {r["key"]: r for r in out["checks"]}
    R = 36 * (2e6 / 1e7) ** (1 / 3) * (1e7 / 1e8) ** (1 / 22) / 1.15
    assert rows["fatigue_sigma"]["demand"] == pytest.approx(16.0) and rows["fatigue_sigma"]["limit"] == pytest.approx(R)
    assert rows["fatigue"]["limit"] == 1.0 and rows["fatigue"]["demand"] == pytest.approx((16.0 / R) ** 2)
    assert rows["fatigue"]["utilization"] < 1 and rows["fatigue_tau"]["demand"] == 0.0
    f = out["results"]["fatigue"]
    assert f["D_sigma"] == pytest.approx((16.0 / R) ** 22, rel=1e-9) and f["D_sigma"] < 1
    assert "eq. (4.2)" in out["validity"]["fatigue"] and "m = 22" in out["validity"]["fatigue"]
    assert out["ok"], [c for c in out["self_check"] if not c["ok"]]
    # the same range as a variable amplitude spectrum: Miner sum with m2 = 5 and D = 0.5
    var = registry.calculate("weld", {**base, "fatigue": {**base["fatigue"], "amplitude": "variable"}})
    vrow = {r["key"]: r for r in var["checks"]}["fatigue"]
    assert vrow["limit"] == 0.5 and "fatigue_sigma" not in {r["key"] for r in var["checks"]}
    s_k = 36 * (2e6 / 1e7) ** (1 / 3)
    assert vrow["demand"] == pytest.approx(1e8 / (1e7 * (s_k / (1.15 * 16.0)) ** 5))


def test_iiw_constant_amplitude_shear_and_input_rules():
    """Shear: Delta tau_R,k(n) on m = 5 to 1e8; combined (Ds/Ds_R)^2 + (Dt/Dt_R)^2. One spectrum entry only; D_limit and
    mean_stress 'varying' are not used (warnings)."""
    base = {"lines": [{"start": [-50, 0], "end": [50, 0], "a": 5}], "fu": 360, "fy": 235,
            "fatigue": {"load_range": {"N": 10000, "V_y": 10000}, "spectrum": [[1.0, 1e6]], "curve": "IIW",
                        "amplitude": "constant", "gamma_Ff": 1.1}}
    out = registry.calculate("weld", base)
    rows = {r["key"]: r for r in out["checks"]}
    Rs, Rt = 36 * 2 ** (1 / 3) / 1.15, 80 * 2 ** 0.2 / 1.15
    assert rows["fatigue_sigma"]["limit"] == pytest.approx(Rs) and rows["fatigue_tau"]["limit"] == pytest.approx(Rt)
    assert rows["fatigue_sigma"]["demand"] == pytest.approx(1.1 * 20.0) and rows["fatigue_tau"]["demand"] == pytest.approx(1.1 * 20.0)
    assert rows["fatigue"]["demand"] == pytest.approx((22.0 / Rs) ** 2 + (22.0 / Rt) ** 2)
    with pytest.raises(Exception, match="exactly one spectrum entry"):
        registry.calculate("weld", {**base, "fatigue": {**base["fatigue"], "spectrum": [[1.0, 1e5], [0.5, 1e6]]}})
    w = registry.calculate("weld", {**base, "fatigue": {**base["fatigue"], "D_limit": 0.3, "mean_stress": "varying"}})
    assert {r["key"]: r for r in w["checks"]}["fatigue"]["limit"] == 1.0
    assert any("D_limit is not used" in x for x in w["warnings"]) and any("variable amplitude only" in x for x in w["warnings"])
    en = registry.calculate("weld", {**base, "fatigue": {**base["fatigue"], "curve": "EN 1993-1-9"}})
    assert any("changes only the IIW curve" in x for x in en["warnings"])
