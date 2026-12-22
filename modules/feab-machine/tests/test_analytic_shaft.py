"""Shaft calculator after DIN 743 (modules/feab-machine/feab_machine/shaft_din743.py).

Reference: the worked example "Festigkeitsnachweis Getriebewelle" of dswerk.de, "Wellenberechnung DIN 743: Schritt für
Schritt mit Beispielen" (2026, after DIN 743-1/-2:2012): 42CrMo4 quenched and tempered, sigma_B = 1100, sigma_S = 900,
sigma_bW = 550, tau_tW = 330 MPa at d_B = 16 mm; shoulder d = 50, D = 60, r = 3 mm with alpha_sigma = 1.65, alpha_tau =
1.32 given; Rz = 10 um; M_ba = 600 N m (rotating), T = 500 +- 150 N m; constant mean stress (dswerk calls it load
case 2; DIN 743-1, DIN 743 Bbl 1 and Decker call it load case 1, the numbering used here). Printed: K1 = 0.871, K2 = 0.873,
K_F,sigma = 0.850, K_F,tau = 0.914, phi = 0.140, G'_sigma = 0.874, G'_tau = 0.383, n_sigma = 1.035, n_tau = 1.023,
beta_sigma = 1.59, beta_tau = 1.29, K_sigma = 2.00, K_tau = 1.57, sigma_bWK = 239.4, tau_tWK = 182.9, psi_tauK = 0.106,
tau_tADK = 180.8, sigma_bADK = 234, S_D = 4.73. dswerk takes K1 of R_m also for R_e (the rule of the 2000 edition);
DIN 743-2:2012 6.2 has 1 - 0.34 lg(d_eff / 16 mm) for R_e of quenched and tempered steels (MESYS "Calculation basis DIN
743", the foreword of DIN 743-2:2012), so the example is reproduced with the strengths of the part given (material = none).
Further published examples: the ZN743 manual (Uni Bayreuth, for Decker Maschinenelemente, DIN 743:2000) and DIN 743
Beiblatt 1:2000-10, examples 4.1 and 4.3. The rest by hand from the DIN 743 formulas.
"""
import math

import numpy as np
import pytest

import feab_machine.shaft_din743  # noqa: F401
from feab.analytic.registry import calculate
from feab_machine.shaft_din743 import form_factors, k3
from feab.model.schema import SchemaError

EX = dict(d=50.0, D=60.0, r=3.0, notch="shoulder", alpha_sigma=1.65, alpha_tau=1.32, Rm=1100.0, Re=900.0, sigma_bW=550.0,
          tau_tW=330.0, Rz=10.0, Mb_a=600e3, T_m=500e3, T_a=150e3, load_case=1)


def run(**f):
    out = calculate("shaft", f)
    assert out["ok"], out["self_check"]
    return out


K1_DSWERK = 1 - 0.26 * math.log10(50 / 16)


def part(f, k1):
    """The inputs with the strengths of the part (K1 of R_m applied to R_m, R_e and the fatigue strengths, 2000 rule)."""
    keys = ("Rm", "Re", "sigma_zdW", "sigma_bW", "tau_tW")
    return {**f, "material": "none", **{k: f[k] * k1 for k in keys if k in f}}


def test_dswerk_example():
    assert run(**EX)["results"]["K1_Rm"] == pytest.approx(0.871, abs=5.1e-4)
    r = run(**part(EX, K1_DSWERK))["results"]
    printed = {"K2": 0.873, "K_F_sigma": 0.850, "K_F_tau": 0.914, "phi": 0.140, "G_sigma": 0.874,
               "G_tau": 0.383, "n_b": 1.035, "n_t": 1.023, "beta_b": 1.59, "beta_t": 1.29, "K_b": 2.00, "K_t": 1.57,
               "sigma_bWK": 239.4, "tau_tWK": 182.9, "psi_tau_tK": 0.106, "tau_tADK": 180.8, "sigma_bADK": 234,
               "S_D": 4.73, "sigma_b_a": 48.9, "tau_t_m": 20.4, "tau_t_a": 6.1}
    for k, v in printed.items():
        decimals = len(str(v).partition(".")[2])
        assert r[k] == pytest.approx(v, abs=0.51 * 10 ** -decimals), k        # within half a printed digit


def test_load_case_2_and_yield_branch_by_hand():
    out = run(**{**EX, "load_case": 2})
    r = out["results"]
    ratio = r["sigma_mv"] / r["sigma_b_a"]
    assert r["sigma_bADK"] == pytest.approx(r["sigma_bWK"] / (1 + r["psi_sigma_bK"] * ratio), rel=1e-12)
    rt = r["tau_mv"] / r["tau_t_a"]                                # here the yield line of the part governs torsion
    assert r["tau_tADK"] == pytest.approx(r["tau_tFK"] / (1 + rt), rel=1e-12)
    assert r["tau_tADK"] < r["tau_tWK"] / (1 + r["psi_tau_tK"] * rt)
    assert r["S_D"] == pytest.approx(1 / math.hypot(r["sigma_b_a"] / r["sigma_bADK"], r["tau_t_a"] / r["tau_tADK"]))
    assert r["S_D"] < run(**EX)["results"]["S_D"]                 # case 2 is the more severe here
    # static: sigma_FK = K1 K2F gamma_F sigma_S, gamma_F = 1.05 for alpha 1.65, K2F = 1.2 (solid shaft), K1 of R_e
    # = 1 - 0.34 lg(50 / 16) (DIN 743-2:2012, quenched and tempered)
    assert r["K1_Re"] == pytest.approx(1 - 0.34 * math.log10(50 / 16), rel=1e-12)
    assert r["sigma_bFK"] == pytest.approx((1 - 0.34 * math.log10(50 / 16)) * 1.2 * 1.05 * 900, rel=1e-9)
    assert r["S_F"] == pytest.approx(1 / math.hypot(r["sigma_b_a"] / r["sigma_bFK"], (r["tau_t_m"] + r["tau_t_a"]) / r["tau_tFK"]))
    # a large mean torque moves load case 1 onto the yield line: tau_ADK = tau_FK - tau_mv
    r = run(**{**EX, "T_m": 11e6})["results"]
    assert r["tau_tADK"] == pytest.approx(r["tau_tFK"] - r["tau_mv"], rel=1e-12)
    assert [c["key"] for c in run(**EX)["checks"]] == ["fatigue", "yield"]


def test_form_factors_and_gradient():
    a = form_factors("shoulder", 40.0, 50.0, 2.0)                  # zd, b, t by the formulas of DIN 743-2
    rt, rd = 0.4, 0.05
    assert a[1] == pytest.approx(1 + 1 / math.sqrt(0.62 * rt + 11.6 * rd * 1.21 + 0.2 * rt ** 3 * 0.8))
    assert a[2] == pytest.approx(1 + 1 / math.sqrt(3.4 * rt + 38 * rd * 1.21 + rt ** 2 * 0.8))
    g = form_factors("groove", 40.0, 50.0, 2.0)
    assert (g > a).all() and (a > 1).all()                         # a groove is sharper than a shoulder
    assert (form_factors("shoulder", 40.0, 50.0, 4.0) < a).all()   # a larger fillet lowers alpha
    r = run(**{k: v for k, v in EX.items() if not k.startswith("alpha")})["results"]
    assert r["alpha_b"] == pytest.approx(form_factors("shoulder", 50.0, 60.0, 3.0)[1])
    r = run(d=40.0, notch="hole", d_hole=4.0, alpha_sigma=2.6, alpha_tau=1.8, Rm=800.0, Re=600.0, Mb_a=2e5)["results"]
    assert r["G_sigma"] == pytest.approx(2.3 / 2.0) and r["G_tau"] == pytest.approx(1.15 / 2.0)


def test_transverse_hole_net_section():
    """DIN 743-2 (Hochschule Anhalt, Übung Achsen und Wellen, sheet 24): alpha = A + B u + C sqrt(u), u = 2 r / d, with
    sigma_bn = M_b / (pi d^3 / 32 - r d^2 / 3); the gross section was used before."""
    f = dict(d=40.0, notch="hole", d_hole=8.0, Rm=800.0, Re=600.0, Mb_a=2e5, T_a=1e5, F_a=1e4)
    r = run(**f)["results"]
    assert r["sigma_b_a"] == pytest.approx(2e5 / (math.pi / 32 * 40 ** 3 - 4 * 40 ** 2 / 3), rel=1e-12)
    assert r["sigma_zd_a"] == pytest.approx(1e4 / (math.pi / 4 * 40 ** 2 - 8 * 40), rel=1e-12)
    assert r["tau_t_a"] == pytest.approx(1e5 / (math.pi / 16 * 40 ** 3 - 4 * 40 ** 2 / 3), rel=1e-12)
    assert (r["alpha_zd"], r["alpha_b"], r["alpha_t"]) == pytest.approx((2.8, 3 + 0.28 - 2.8 * 0.2 ** 0.5, 2.023 - 1.125 * 0.2 ** 0.5))
    chart = run(**{**f, "d_hole": 12.0})["results"]                # read at the right end of the chart of the sheet
    assert (chart["alpha_zd"], chart["alpha_b"], chart["alpha_t"]) == pytest.approx((2.7, 1.9, 1.42), abs=0.02)
    # hollow: the bending modulus by a numerical integration over the height (strips less the hole)
    z = (np.arange(200000) + 0.5) / 200000 * 20.0
    w = 2 * np.sqrt(400 - z * z) - 2 * np.sqrt(np.maximum(100 - z * z, 0)) - 8.0 * (z > 10)
    h = run(**{**f, "d_i": 20.0})["results"]
    assert h["W_b_net"] == pytest.approx(2 * float((w * z * z).sum()) * 1e-4 / 20.0, rel=5e-3)
    given = run(**{**f, "alpha_sigma": 2.0})["results"]            # a given bending factor does not lower the one of tension
    assert given["alpha_b"] == 2.0 and given["alpha_zd"] == pytest.approx(2.8)
    assert any("0.3" in w_ for w_ in run(**{**f, "d_hole": 16.0})["warnings"])
    with pytest.raises(SchemaError):
        calculate("shaft", {**f, "d_hole": 30.0})


def test_key_seat_and_plain():
    r = run(d=40.0, notch="key_seat", Rm=800.0, Re=600.0, material="none", Mb_a=1e5, T_m=2e5)["results"]
    bs = 3.0 * 0.8 ** 0.38                                         # beta_sigma(d_BK) = 3 (sigma_B / 1000)^0.38, d = d_BK
    assert r["beta_b"] == pytest.approx(bs) and r["beta_t"] == pytest.approx(0.56 * bs + 0.1)
    r = run(d=80.0, notch="key_seat", Rm=800.0, Re=600.0, material="none", Mb_a=1e5)["results"]
    assert r["beta_b"] == pytest.approx(bs * k3(40.0, bs) / k3(80.0, bs))
    p = run(d=20.0, notch="plain", Rm=600.0, Re=400.0, Rz=1.0, material="none", Mb_a=1e5)["results"]
    assert p["K_b"] == pytest.approx(1 / p["K2"]) and p["sigma_bWK"] == pytest.approx(300.0 * p["K2"])


def test_hollow_shaft_and_hardening():
    r = run(**{**EX, "d_i": 25.0, "K_V": 1.2})["results"]
    assert r["sigma_b_a"] == pytest.approx(600e3 / (math.pi / 32 * 50 ** 3 * (1 - 0.5 ** 4)))
    assert r["K2F_b"] == pytest.approx(1.0) and r["K2F_t"] == pytest.approx(1.0) and r["gamma_F"] == 1.0
    r = run(**{**EX, "K_V": 1.2})["results"]                       # hard surface layer, solid: 1.1 (DIN 743-1 table 4)
    assert r["K2F_b"] == pytest.approx(1.1) and r["K2F_t"] == pytest.approx(1.1)
    r = run(**{**EX, "d_i": 25.0})["results"]                      # hollow, not hardened: 1.1 bending, 1.0 torsion
    assert r["K2F_b"] == pytest.approx(1.1) and r["K2F_t"] == 1.0


def test_refusals():
    for bad in ({"D": None}, {"d_i": 50.0}, {"Re": 1200.0}, {"notch": "hole"}, {"notch": "beta"}, {"load_case": 3}):
        with pytest.raises(SchemaError):
            calculate("shaft", {**EX, **bad})
    with pytest.raises(SchemaError):                               # the mean stress exceeds the part yield strength
        calculate("shaft", {**EX, "T_m": 5e7})


def test_zn743_example_decker():
    """ZN743 manual (baymp.de/docu/n743.pdf, Uni Bayreuth, for Decker Maschinenelemente, DIN 743:2000): shoulder D = 50,
    d = 40, r = 3 mm, Rz = 5 um, 36CrNiMo4 sigma_B 1100, sigma_S 900, sigma_zdW 440, sigma_bW 550, tau_tW 330 MPa, K1 =
    0.87 (d_eff = 50), the nominal stresses given, load case 1. Printed per component zd / b / t."""
    d = 40.0
    A, Wb = math.pi / 4 * d * d, math.pi / 32 * d ** 3
    f = dict(d=d, D=50.0, r=3.0, notch="shoulder", Rm=1100.0, Re=900.0, sigma_zdW=440.0, sigma_bW=550.0, tau_tW=330.0,
             Rz=5.0, F_m=200 * A, F_a=50 * A, Mb_m=300 * Wb, Mb_a=60 * Wb, T_m=100 * 2 * Wb, T_a=40 * 2 * Wb, load_case=1)
    r = run(**part(f, K1_DSWERK))["results"]
    printed = {"alpha_zd": 1.97, "alpha_b": 1.80, "alpha_t": 1.40, "G_sigma": 0.87, "G_tau": 0.38, "n_b": 1.03,
               "n_t": 1.02, "beta_zd": 1.90, "beta_b": 1.74, "beta_t": 1.37, "K2": 0.89, "K_F_sigma": 0.90,
               "K_F_tau": 0.94, "K_zd": 2.02, "K_b": 2.08, "K_t": 1.61, "sigma_zdWK": 190, "sigma_bWK": 231,
               "tau_tWK": 179, "psi_sigma_zdK": 0.11, "psi_sigma_bK": 0.14, "psi_tau_tK": 0.10, "K2F_b": 1.2,
               "K2F_t": 1.2, "gamma_F": 1.05, "sigma_zdFK": 823, "sigma_bFK": 988, "tau_tFK": 543,
               "sigma_zdADK": 132, "tau_tADK": 147, "sigma_mv": 529, "tau_mv": 305, "S_D": 1.24, "S_F": 1.40}
    for k, v in printed.items():
        decimals = len(str(v).partition(".")[2])
        assert r[k] == pytest.approx(v, abs=0.51 * 10 ** -decimals), k
    # printed sigma_bADK = 157: sigma_bWK - psi sigma_mv = 230.73 - 0.1368 x 529.15 = 158.3; the manual's value follows
    # from the rounded psi = 0.14 (156.7); S_D = 1.24 either way
    assert r["sigma_bADK"] == pytest.approx(157, rel=0.01)


def test_din743_supplement_1_examples():
    """DIN 743 Beiblatt 1:2000-10, example 4.1: 34CrMo4 R_m 1000, R_e 800 MPa, shoulder d = 42, D = 50, r = 5 mm,
    d_eff = 50, K1 = 0.871: alpha 1.557 / 1.283, G' 0.542 / 0.23, n 1.036 / 1.024, beta 1.503 / 1.253, K2F = 1.2,
    gamma_F = 1.05, sigma_bFK = 878.0, tau_tFK = 482.7. Example 4.3: E335, d_eff = 122 mm, K1(R_e) = 0.849."""
    f = dict(d=42.0, D=50.0, r=5.0, notch="shoulder", Rm=1000.0, Re=800.0, Mb_a=1e5, T_a=1e5)
    r = run(**part(f, 0.871))["results"]                             # the printed K1
    printed = {"alpha_b": 1.557, "alpha_t": 1.283, "G_sigma": 0.542, "G_tau": 0.23, "n_b": 1.036, "n_t": 1.024,
               "beta_b": 1.503, "beta_t": 1.253, "K2F_b": 1.2, "gamma_F": 1.05, "sigma_bFK": 878.0}
    for k, v in printed.items():
        decimals = len(str(v).partition(".")[2])
        assert r[k] == pytest.approx(v, abs=0.51 * 10 ** -decimals), k
    assert r["tau_tFK"] == pytest.approx(482.7, abs=0.1)              # 0.871 x 1.2 x 800 / sqrt 3 = 482.76, printed cut
    r = run(d=122.0, notch="plain", material="structural", Rm=490.0, Re=335.0, Mb_a=1e6)["results"]
    assert r["K1_Re"] == pytest.approx(0.849, abs=5.1e-4)
