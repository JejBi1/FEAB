"""Analytic calculators against published worked examples and the tables of their standards.

Each test names its source. Values printed in the source are compared within the printed rounding (or the stated
tolerance when the source rounds an intermediate value). Shaft (DIN 743) examples are in test_analytic_shaft.py, the
crack assessment (Newman-Raju, BS 7910, Paris) in test_fracture.py.
"""
import math

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.stats import norm

import feab.analytic.bearing_iso281  # noqa: F401
import feab.analytic.critical_speed  # noqa: F401
import feab.analytic.fatigue_life  # noqa: F401
import feab.analytic.flange  # noqa: F401
import feab.analytic.hardness  # noqa: F401
import feab.analytic.mech_joints  # noqa: F401
from feab.analytic.bearing_iso281 import A1, DGBB
from feab.analytic.critical_speed import LAMBDA1
from feab.analytic.fatigue_life import RELIABILITY
from feab.analytic.flange import fvf_integral, k_factors
from feab.analytic.hardness import TABLE
from feab.analytic.mech_joints import KEYS
from feab.analytic.registry import calculate


def run(name, **f):
    out = calculate(name, f)
    assert out["ok"], out["self_check"]
    return out["results"]


# ISO 18265:2013 (DIN EN ISO 18265:2014-02) table A.1 as published by ws-stahl.de ("Härtevergleichstabelle", values
# "entsprechen der Norm DIN EN ISO 18265, Tabelle A.1"), cross-checked with the Studer-Biennaform sheet JAS-003 (2025):
# Rm, HV, HBW, HRB, HRC; '-' = no value. HRB 81.7 and 85.0 at HV 160 and 170 after Studer (ws-stahl shifts the two cells
# to 155 and 165, out of line with its own HRF column); HRC 61.0 at HV 720 (ws-stahl prints 61.5, out of the monotone
# sequence); the bracketed HRB values above 250 HV (outside the defined range of HRB) are left out.
ISO18265 = """
255 80 76.0 - -|270 85 80.7 41.0 -|285 90 85.5 48.0 -|305 95 90.2 52.0 -|320 100 95.0 56.2 -|335 105 99.8 - -
350 110 105 62.3 -|370 115 109 - -|385 120 114 66.7 -|400 125 119 - -|415 130 124 71.2 -|430 135 128 - -
450 140 133 75.0 -|465 145 138 - -|480 150 143 78.7 -|495 155 147 - -|510 160 152 81.7 -|530 165 156 - -
545 170 162 85.0 -|560 175 166 - -|575 180 171 87.1 -|595 185 176 - -|610 190 181 89.5 -|625 195 185 - -
640 200 190 91.5 -|660 205 195 92.5 -|675 210 199 93.5 -|690 215 204 94.0 -|705 220 209 95.0 -|720 225 214 96.0 -
740 230 219 96.7 -|755 235 223 - -|770 240 228 98.1 20.3|785 245 233 - 21.3|800 250 238 99.5 22.2|820 255 242 - 23.1
835 260 247 - 24.0|850 265 252 - 24.8|865 270 257 - 25.6|880 275 261 - 26.4|900 280 266 - 27.1|915 285 271 - 27.8
930 290 276 - 28.5|950 295 280 - 29.2|965 300 285 - 29.8|995 310 295 - 31.0|1030 320 304 - 32.2|1060 330 314 - 33.3
1095 340 323 - 34.4|1125 350 333 - 35.5|1155 360 342 - 36.6|1190 370 352 - 37.7|1220 380 361 - 38.8
1255 390 371 - 39.8|1290 400 380 - 40.8|1320 410 390 - 41.8|1350 420 399 - 42.7|1385 430 409 - 43.6
1420 440 418 - 44.5|1455 450 428 - 45.3|1485 460 437 - 46.1|1520 470 447 - 46.9|1555 480 456 - 47.7
1595 490 466 - 48.4|1630 500 475 - 49.1|1665 510 485 - 49.8|1700 520 494 - 50.5|1740 530 504 - 51.1
1775 540 513 - 51.7|1810 550 523 - 52.3|1845 560 532 - 53.0|1880 570 542 - 53.6|1920 580 551 - 54.1
1955 590 561 - 54.7|1995 600 570 - 55.2|2030 610 580 - 55.7|2070 620 589 - 56.3|2105 630 599 - 56.8
2145 640 608 - 57.3|2180 650 618 - 57.8|- 660 - - 58.3|- 670 - - 58.8|- 680 - - 59.2|- 690 - - 59.7|- 700 - - 60.1
- 720 - - 61.0|- 740 - - 61.8|- 760 - - 62.5|- 780 - - 63.3|- 800 - - 64.0|- 820 - - 64.7|- 840 - - 65.3
- 860 - - 65.9|- 880 - - 66.4|- 900 - - 67.0|- 920 - - 67.5|- 940 - - 68.0"""


def test_hardness_table_is_iso_18265_table_a1():
    rows = [[math.nan if x == "-" else float(x) for x in r.split()] for r in ISO18265.replace("\n", "|").split("|") if r]
    ref = np.array([(r[1], r[0], r[2], r[3], r[4]) for r in rows])           # HV, Rm, HB, HRB, HRC like TABLE
    np.testing.assert_array_equal(TABLE, ref)
    r = run("hardness", value=66.7, scale="HRB")                               # a table row back and forth
    assert (r["HV"], r["Rm"], r["HB"]) == pytest.approx((120, 385, 114))


def test_rolling_bearing_jtekt_example():
    """JTEKT (Koyo) bearing knowledge 5-7, examples 2 and 3: 6308, Fr = 3500 N, Fa = 1000 N, n = 800 1/min, Cr = 50.9 kN,
    C0r = 24.0 kN, f0 = 13.2; VG 68 at 70 deg C (nu = 20 mm^2/s), Dpw = 65 mm, e_c = 0.5, Cu = 1850 N, 96 %.
    Printed: f0 Fa / C0r = 0.550, e = 0.24, X = 0.56, Y = 1.82, Pr = 3780 N, L10h = 50 900 h, nu1 = 21.7 mm^2/s,
    kappa = 0.92, e_c Cu / P = 0.24, a_ISO = 7.7 (from the chart), a1 = 0.55, L4m = 0.55 x 7.7 x 50 900 = 216 000 h."""
    r = run("rolling_bearing", C=50900.0, C0=24000.0, f0=13.2, Fr=3500.0, Fa=1000.0, n=800.0, reliability=96.0,
            C_u=1850.0, e_C=0.5, nu=20.0, dm=65.0)
    printed = {"f0_Fa_C0": 0.550, "e": 0.24, "X": 0.56, "Y": 1.82, "nu1": 21.7, "kappa": 0.92, "eC_Cu_P": 0.24,
               "a_ISO": 7.7, "a1": 0.55}
    for k, v in printed.items():
        decimals = len(str(v).partition(".")[2])
        assert r[k] == pytest.approx(v, abs=0.51 * 10 ** -decimals), k
    assert r["P"] == pytest.approx(3780, abs=5)                               # 3783 from the unrounded Y = 1.823
    assert r["L10h"] == pytest.approx(50900, rel=0.005)                       # 50 741 h with P = 3783 N
    assert r["L_nmh"] == pytest.approx(216000, rel=0.015)                     # 213 947 h with a_ISO = 7.666


def test_rolling_bearing_tables_are_iso_281():
    """ISO 281:2007 table 3 (single-row radial ball bearings) and table 12, as in the text of the standard and the
    JTEKT / NTN catalogues."""
    assert DGBB.tolist() == [[0.172, 0.345, 0.689, 1.03, 1.38, 2.07, 3.45, 5.17, 6.89],
                             [0.19, 0.22, 0.26, 0.28, 0.30, 0.34, 0.38, 0.42, 0.44],
                             [2.30, 1.99, 1.71, 1.55, 1.45, 1.31, 1.15, 1.04, 1.00]]
    assert A1 == {90.0: 1, 95.0: 0.64, 96.0: 0.55, 97.0: 0.47, 98.0: 0.37, 99.0: 0.25, 99.2: 0.22, 99.4: 0.19,
                  99.6: 0.16, 99.8: 0.12, 99.9: 0.093, 99.92: 0.087, 99.94: 0.080, 99.95: 0.077}


def test_din_6885_1_key_table():
    """DIN 6885-1:1968 table (fasten.it, norm DIN 6885-1; rows 10 ... 110 mm also on dswerk.de): d over, up to, b, h,
    t1, t2."""
    ref = """6 8 2 2 1.2 1.0|8 10 3 3 1.8 1.4|10 12 4 4 2.5 1.8|12 17 5 5 3.0 2.3|17 22 6 6 3.5 2.8|22 30 8 7 4.0 3.3
    30 38 10 8 5.0 3.3|38 44 12 8 5.0 3.3|44 50 14 9 5.5 3.8|50 58 16 10 6.0 4.3|58 65 18 11 7.0 4.4|65 75 20 12 7.5 4.9
    75 85 22 14 9.0 5.4|85 95 25 14 9.0 5.4|95 110 28 16 10.0 6.4|110 130 32 18 11.0 7.4|130 150 36 20 12.0 8.4
    150 170 40 22 13.0 9.4|170 200 45 25 15.0 10.4|200 230 50 28 17.0 11.4|230 260 56 32 20.0 12.4
    260 290 63 32 20.0 12.4|290 330 70 36 22.0 14.4|330 380 80 40 25.0 15.4|380 440 90 45 28.0 17.4
    440 500 100 50 31.0 19.5"""
    rows = [tuple(float(x) for x in r.split()) for r in ref.replace("\n", "|").split("|")]
    assert [tuple(map(float, k)) for k in KEYS] == rows


def test_parallel_key_maschinenbaurechner_example():
    """maschinenbaurechner.de, parallel key DIN 6892 (method C): d = 40 mm, T = 500 N m, key 12 x 8 x 80 form A,
    l_tr = 68 mm; shaft p = 73.5 MPa (h' = t1 = 5), hub p = 122.5 MPa (h' = h - t1 = 3), hub p_perm = 0.9 Re = 238.5 MPa
    (Re = 265 MPa)."""
    r = run("key_spline", connection="parallel_key", T=500e3, L=80.0, d=40.0, Re_shaft=600.0, Re_hub=265.0,
            Re_key=600.0, f_S=0.9)
    assert (r["key_b"], r["key_h"], r["key_t1"], r["l_tr"]) == (12.0, 8.0, 5.0, 68.0)
    assert r["p_shaft"] == pytest.approx(73.5, abs=0.051) and r["p_hub"] == pytest.approx(122.5, abs=0.051)
    assert r["p_allow_hub"] == pytest.approx(238.5, abs=0.051)


IN, PSI, LB = 25.4, 0.00689475729, 4.4482216153


def test_flange_pressure_vessel_engineering_example():
    """Pressure Vessel Engineering, "Loads on Flanges" (pveng.com, 2016), ASME VIII-1 Appendix 2 sheets: integral flange
    fig. 2-4(5), A = 22, B = 16, C = 20.25, t = 1.75, g0 = g1 = 0.75, h = 0.375 in, 16 bolts with 0.566 in^2 root area,
    gasket 17.75 / 16.25 in, m = 3, y = 10 000 psi, P = 100 psi, S = 20 000 psi, E = 27.9e6 psi. The sheets use 0.785 and
    3.14 for pi (0.05 % in H, H_p, W_m1, M_o and the operating stresses)."""
    r = run("flange", P=100 * PSI, A=22 * IN, B=16 * IN, C=20.25 * IN, t=1.75 * IN, G_o=17.75 * IN, N=0.75 * IN,
            n_bolts=16, bolt_d=24, bolt_area=0.566 * IN ** 2, S_a=20000 * PSI, S_b=20000 * PSI, S_fa=20000 * PSI,
            S_fo=20000 * PSI, flange_type="integral", g0=0.75 * IN, g1=0.75 * IN, h=0.375 * IN, gasket="custom", m=3.0,
            y=10000 * PSI, E_a=27.9e6 * PSI)
    printed = {"b0": (0.375, IN), "b": (0.306, IN), "G": (17.138, IN), "H": (23055, LB), "H_p": (9886, LB),
               "H_D": (20106, LB), "W_m1": (32941, LB), "W_m2": (164849, LB), "A_m": (8.242, IN * IN),
               "W": (172984, LB), "H_G": (9886, LB), "h_D": (1.750, IN), "h_T": (1.841, IN), "h_G": (1.556, IN),
               "M_o": (55998, LB * IN), "M_seating": (269196, LB * IN), "h0": (3.464, IN), "F": (0.909, 1),
               "V": (0.550, 1), "f": (1, 1), "K": (1.375, 1), "T": (1.765, 1), "U": (6.877, 1), "Y": (6.258, 1),
               "Z": (3.246, 1), "d": (24.360, IN ** 3), "e": (0.262, 1 / IN), "L": (1.047, 1)}
    for k, (v, u) in printed.items():
        assert r[k] / u == pytest.approx(v, rel=6e-4, abs=0.0006), k
    assert r["H_T"] / LB == pytest.approx(2949, rel=0.005)                     # H - H_D: the 0.785 of H in 12 lb
    for case, (SH, SR, ST, J) in (("seating", (28577, 8454, 6943, 0.452)), ("operating", (5945, 1759, 1444, 0.094))):
        s = r[case]
        assert s["S_H"] / PSI == pytest.approx(SH, rel=1e-3) and s["S_R"] / PSI == pytest.approx(SR, rel=1e-3), case
        assert s["S_T"] / PSI == pytest.approx(ST, rel=1e-3) and s["J"] == pytest.approx(J, abs=6e-4), case


def test_flange_factors_against_published_values():
    """K factors of table 2-7.1 and F, V, f of the tapered hub: PV Elite 2017 report of Pressure Vessel Engineering
    (11110c-1, weld neck: K = A / B = 21.25 / 13.5 = 1.574, T = 1.679, U = 4.895, Y = 4.454, Z = 2.353; g1/g0 = 2.689, h/h0 = 0.238: F = 0.884,
    V = 0.299, f = 4.381); kezareng.com "ASME VIII-1 2025 flange design changes": K = 1.2625: Y = 8.463, T = 1.813,
    U = 9.300, Z = 4.368, and the Appendix 2 chain at g1/g0 = 2, h/h0 = 0.4725: F = 0.8318, V = 0.2352, f = 1.3239."""
    assert k_factors(21.25 / 13.5) == pytest.approx((1.679, 4.895, 4.454, 2.353), abs=6e-4)
    assert k_factors(1.2625) == pytest.approx((1.813, 9.300, 8.463, 4.368), abs=6e-4)
    F, V, f = fvf_integral(2.689, 0.238)                    # h/h0 printed to 3 digits: V and f within that rounding
    assert F == pytest.approx(0.884, abs=6e-4) and V == pytest.approx(0.299, abs=0.0015) and f == pytest.approx(4.381, abs=0.003)
    assert fvf_integral(2.0, 0.4725) == pytest.approx((0.8318, 0.2352, 1.3239), abs=2e-4)


def test_critical_speed_lambdas_are_the_roots_of_the_frequency_equations():
    """Blevins table 8-1: the first roots of sin(l) = 0 (pinned-pinned), cos(l) cosh(l) = 1 (clamped-clamped) and
    cos(l) cosh(l) = -1 (clamped-free)."""
    assert LAMBDA1["simply_supported"] == math.pi
    assert LAMBDA1["clamped"] == pytest.approx(brentq(lambda x: math.cos(x) * math.cosh(x) - 1, 4, 5), abs=1e-9)
    assert LAMBDA1["overhung"] == pytest.approx(brentq(lambda x: math.cos(x) * math.cosh(x) + 1, 1, 2), abs=1e-9)


def test_reliability_factors_of_shigley_table_6_5():
    """Shigley (10th ed.) table 6-5 is k_e = 1 - 0.08 z_a with the standard normal variate z_a of the reliability."""
    for R, ke in RELIABILITY.items():
        assert ke == pytest.approx(1 - 0.08 * (norm.ppf(R / 100) if R > 50 else 0.0), abs=5.1e-4), R


def test_loose_ring_flange_pressure_vessel_engineering_sample_5():
    """Pressure Vessel Engineering, "Sample5_APV.pdf" (pveng.com, 2016; Advanced Pressure Vessel 10.0.2, ASME VIII-1 2007),
    pages 19-21, 10" inlet flange F1, loose ring flange without hub, ring gasket: A = 14.75, B = 10.875, C = 13, t = 1.375,
    gasket OD 12.125, N = 0.5 in, m = 1, y = 200 psi, P = 200 + 1 psi static head, 8 bolts 3/4" with 0.302 in^2 root area,
    S_a = S_b = 25 000, S_fa = 20 000, S_fo = 18 600 psi; E = 28.3e6 (seating), 26.7e6 psi (operating) as in the J lines.
    The report prints "Minimum W_m1 = H + H_p = 25004 lb" but carries W_m1 = 41 173 lb into A_m1 and H_G (not explained in
    the report); the first run checks the loads up to W_m1 = 25004, the second reproduces the rest of the chain with the
    gasket factor m that gives H_p = 41 173 - H (m = 5.405, a stand-in, stated here)."""
    G = 12.125 - 0.5
    m_eq = (41173 * LB - math.pi / 4 * (G * IN) ** 2 * 201 * PSI) / (2 * 0.25 * IN * math.pi * G * IN * 201 * PSI)
    base = dict(P=201 * PSI, A=14.75 * IN, B=10.875 * IN, C=13 * IN, t=1.375 * IN, G_o=12.125 * IN, N=0.5 * IN,
                n_bolts=8, bolt_d=20, bolt_area=0.302 * IN ** 2, S_a=25000 * PSI, S_b=25000 * PSI, S_fa=20000 * PSI,
                S_fo=18600 * PSI, flange_type="loose_ring", gasket="custom", y=200 * PSI, E_a=28.3e6 * PSI,
                E_o=26.7e6 * PSI)
    r = run("flange", m=1.0, **base)
    printed = {"b0": (0.25, IN), "b": (0.25, IN), "G": (11.625, IN), "H": (21334, LB), "H_p": (3670, LB),
               "W_m1": (25004, LB), "W_m2": (1826, LB), "A_b": (2.416, IN * IN), "H_D": (18670, LB), "H_T": (2664, LB),
               "h_D": (1.0625, IN), "h_G": (0.6875, IN), "h_T": (0.875, IN), "K": (1.3563, 1), "Y": (6.5293, 1)}
    for k, (v, u) in printed.items():
        assert r[k] / u == pytest.approx(v, rel=1e-4, abs=0.51), k        # Y from the printed K = 1.3563: 6.5290
    r = run("flange", m=m_eq, **base)
    printed = {"W_m1": (41173, LB), "A_m": (1.6469, IN * IN), "W": (50786, LB), "H_G": (19839, LB),
               "M_o": (35807, LB * IN), "M_seating": (34915, LB * IN)}
    for k, (v, u) in printed.items():
        assert r[k] / u == pytest.approx(v, rel=1e-4), k
    for case, (ST, J) in (("operating", (11371, 0.93)), ("seating", (11088, 0.85))):
        assert r[case]["S_T"] / PSI == pytest.approx(ST, rel=1e-4), case    # 11 370.5 / 11 087.4 (Y 6.5290)
        assert r[case]["J"] == pytest.approx(J, abs=0.005) and r[case]["S_H"] == r[case]["S_R"] == 0, case


def test_critical_speed_shigley_example_7_5():
    """Budynas, Nisbett: Shigley's Mechanical Engineering Design, 8th ed., McGraw-Hill 2008, example 7-5 (pp. 374-376,
    sample chapter 7 on highered.mheducation.com): simply supported steel shaft d = 1 in, span 31 in, gears of 35 lbf at
    7 in and 55 lbf at 20 in, E = 30e6 psi, gamma = 0.282 lbf/in^3, g = 386.1 in/s^2. Printed: Rayleigh 124.8 rad/s
    (1192 rev/min), Dunkerley 120.3 rad/s (1149 rev/min) (both without the shaft mass), the shaft alone 520.4 rad/s
    (4970 rev/min), Dunkerley with the shaft 117.3 rad/s (1120 rev/min). The example rounds omega_11 = 231.4 and
    omega_22 = 140.9 rad/s before Dunkerley (0.05 %)."""
    g = 386.1 * IN
    f = dict(model="discs", L=31 * IN, d=IN, E=30e6 * PSI, density=0.282 * LB / IN ** 3 / g,
             discs=[dict(m=35 * LB / g, x=7 * IN), dict(m=55 * LB / g, x=20 * IN)])
    w = math.pi / 30                                                            # rev/min -> rad/s
    r = run("critical_speed", shaft_mass=False, **f)
    assert r["n_cr_rayleigh"] * w == pytest.approx(124.8, abs=0.051) and r["n_cr_rayleigh"] == pytest.approx(1192, abs=0.51)
    assert r["n_cr_dunkerley"] * w == pytest.approx(120.3, rel=6e-4) and r["n_cr_dunkerley"] == pytest.approx(1149, abs=0.51)
    assert r["n_cr_dunkerley"] < r["n_cr"] < r["n_cr_rayleigh"]
    r = run("critical_speed", shaft_mass=True, **f)
    assert r["n_cr_shaft"] * w == pytest.approx(520.4, abs=0.051) and r["n_cr_shaft"] == pytest.approx(4970, abs=1)
    assert r["n_cr_dunkerley"] * w == pytest.approx(117.3, abs=0.051) and r["n_cr_dunkerley"] == pytest.approx(1120, abs=0.51)


def test_pins_roloff_matek_examples():
    """Wittel, Jannasch, Vossiek, Spura: Roloff/Matek Maschinenelemente, 21st ed., Springer Vieweg 2013, 9.6 examples.
    9.1 (Einbaufall 3, pin fitted in the rod): F = 9 kN, K_A = 1.8, d = 16 mm, A_S = 201 mm^2, fork plates bearing over
    t_G = 6.5 mm: tau_max = 4/3 K_A F / (2 A_S) = 54, p = 78 MPa; allowables (pulsating) 0.15 x 400 = 60, 0.25 x 360 = 90,
    sigma_b,zul = 0.2 x 400 = 80 MPa. 9.2 (Einbaufall 1, loose): F = 32 kN, K_A = 1.1, t_S = 50, t_G = 20, d = 40:
    M_b = 3.6e5 N mm (nominal), sigma_b = K_A M / (0.1 d^3) ~ 62 (W = pi d^3 / 32 here: 63.0), p = 18 MPa.
    9.3 (cross pin): T = 18 000 N mm, d = 5, shaft 20, hub 40: p_N = 12, p_W = 54, tau = 46 MPa. 9.4 (two longitudinal
    pins, one carries T / 2): d = 16, D = 210, l = 29, T = 1060 N m, K_A = 1.3: p = 28 MPa."""
    r = run("pin", case="clevis", fit="fixed_rod", d=16.0, F=9000.0, K_A=1.8, t_rod=16.0, t_fork=6.5, Rm=400.0,
            Rm_part=360.0, load="pulsating")
    assert r["tau"] * math.pi * 64 / 201 == pytest.approx(54, abs=0.5) and r["p_fork"] == pytest.approx(78, abs=0.5)
    assert (r["tau_allow"], r["sigma_b_allow"], r["p_allow"]) == pytest.approx((60, 80, 90))
    r = run("pin", case="clevis", fit="loose", d=40.0, F=32000.0, K_A=1.1, t_rod=50.0, t_fork=20.0, Rm=400.0)
    assert r["M_b"] / 1.1 == pytest.approx(3.6e5) and r["p_rod"] == pytest.approx(18, abs=0.5)
    assert r["sigma_b"] * math.pi / 3.2 == pytest.approx(62, abs=0.5)                 # 0.1 d^3 of the book
    r = run("pin", case="radial_pin", d=5.0, T=18000.0, D=20.0, D_hub=40.0, Rm=400.0)
    assert (r["p_hub"], r["p_shaft"], r["tau"]) == pytest.approx((12, 54, 46), abs=0.5)
    r = run("pin", case="longitudinal_pin", d=16.0, T=1060e3 / 2, K_A=1.3, D=210.0, l=29.0, Rm=400.0)
    assert r["p"] == pytest.approx(28, abs=0.5)


def test_din_5480_tip_diameters_of_roloff_matek_tb_12_4b():
    """Roloff/Matek (21st ed.) TB 12-4b, DIN 5480 extract (d_B, m, z, d, d_a1, d_a2): the shaft tip d_B - 0.2 m, the hub
    tip d_B - 2 m and d = m z, which the involute spline uses for h' = 0.5 (d_a1 - (d_a2 + 0.16 m)) = 0.82 m (Gl. 12.2)."""
    for dB, m, z, d, da1, da2 in ((20, 1.25, 14, 17.5, 19.75, 17.5), (45, 2, 21, 42, 44.6, 41), (55, 3, 17, 51, 54.4, 49),
                                  (90, 5, 16, 80, 89, 80)):
        assert (m * z, dB - 0.2 * m, dB - 2 * m) == pytest.approx((d, da1, da2))
        r = run("key_spline", connection="involute_spline", T=1e5, L=30.0, z=z, m=m, d_B=dB, Re_shaft=300.0, Re_hub=300.0)
        assert (r["d_m"], r["h_eff"]) == pytest.approx((d, 0.5 * (da1 - (da2 + 0.16 * m))))


def test_rivet_roloff_matek_example_7_1():
    """Roloff/Matek (21st ed.) example 7.1: aluminium rivets d = 8.4 mm (A = 55 mm^2, R_m,rivet = 300), plates R_m = 310,
    t = 6 mm, gamma_M2 = 1.25, two rivets, N_Ed = 16 kN, e1 = 18, e2 = 20, p = 25 mm, the formulas of EN 1993-1-8 table 3.4.
    Printed: F_v,Rd = 0.6 x 300 x 55 / 1.25 = 7.92 kN < 8 kN (here pi d^2 / 4 = 55.4 mm^2: 7.98 kN); alpha_b = 18 / (3 x 8.4)
    = 0.71, fub / fu = 0.96, k1 = 1.4 x 25 / 8.4 - 1.7 = 2.47 (the book takes p2 = 25), F_b,Rd = 21.92 kN (rounded
    factors; 22.02 kN unrounded); A_net = 288 - 2 x 8.4 x 3 = 237 mm^2, N_u,Rd = 0.9 x 237 x 310 / 1.25 = 52.9 kN."""
    base = dict(method="en1993", F=16000.0, n=2, d0=8.4, t1=6.0, t2=6.0, f_ur=300.0, fu=310.0, e1=18.0, e2=20.0)
    out = calculate("rivet", dict(rows=1, p2=25.0, **base))
    r, rows = out["results"], {c["key"]: c for c in out["checks"]}
    assert r["F_v_Rd"] == pytest.approx(7920, rel=0.01) and rows["shear"]["utilization"] > 1      # "nicht erfuellt"
    assert (r["alpha_b"], r["k1"]) == pytest.approx((0.71, 2.47), abs=0.005)
    assert r["F_b_Rd"] == pytest.approx(21920, rel=0.005)
    out = calculate("rivet", dict(rows=2, p1=25.0, b=288 / 6, **base))
    assert out["results"]["A_net"] == pytest.approx(237, rel=0.003)
    assert {c["key"]: c for c in out["checks"]}["net_section"]["limit"] == pytest.approx(52900, rel=0.003)


def test_static_safety_iso_76_catalogue_examples():
    """ISO 76 static equivalent load of a single-row deep-groove ball bearing P0 = max(0.6 Fr + 0.5 Fa, Fr) as printed in
    SKF Rolling bearings (PUB BU/P1 17000/1 EN, 2018, p. 254), NSK CAT. E728 table 2, NTN CAT. 2203/E (deep-groove table
    header), Schaeffler TPI 165 p. 8 (P0 = F0r for F0a / F0r <= 0.8). Example of the bearing seller FULI (blog "Static vs
    dynamic load rating"): 6206, C0r = 10.85 kN, Fr = 4 kN, Fa = 1.5 kN: 0.6 x 4 + 0.5 x 1.5 = 3.15 kN < Fr, so P0 = 4 kN,
    s0 = 2.7; Fr = 9 kN: s0 = 1.2. SKF General Catalogue 5000 E (2003), example 5: spherical roller bearing 24026,
    C0 = 815 kN, P0 = 500 kN: s0 = 1.63."""
    r = run("rolling_bearing", type="ball", C=20300.0, C0=10850.0, Fr=4000.0, Fa=1500.0, n=1000.0)
    assert r["P0"] == 4000 and r["s0"] == pytest.approx(2.7, abs=0.05)
    r = run("rolling_bearing", type="ball", C=20300.0, C0=10850.0, Fr=9000.0, Fa=1500.0, n=1000.0)
    assert r["s0"] == pytest.approx(1.2, abs=0.05)
    r = run("rolling_bearing", type="ball", C=20300.0, C0=10850.0, Fr=4000.0, Fa=4000.0, n=1000.0)
    assert r["P0"] == pytest.approx(0.6 * 4000 + 0.5 * 4000)                   # Fa / Fr > 0.8: the X0, Y0 line governs
    r = run("rolling_bearing", type="roller", C=540e3, C0=815e3, Fr=500e3, n=100.0, X0=1.0, Y0=2.0)
    assert r["s0"] == pytest.approx(1.63, abs=0.005)


def test_loose_hub_flange_taylor_forge_example():
    """Loose flange with a hub, Taylor Forge (1961) problem as reproduced in the CAEPIPE flange tutorial, problem 1
    (sstcae.com, "Tutorial on flange qualification using CAEPIPE"): A = 40.375, B = 33.25, C = 38.25, t = 2.125,
    g0 = 0.875, g1 = 1.125, h = 2.5 in, 44 bolts of 1 in (root area 0.551 in^2), S_a = S_b = 20 000 psi, gasket
    35.75 / 34.25 in, m = 2.75, y = 3700 psi, P = 400 psi, S_f = 17 500 psi. Printed (textbook / CAEPIPE) operating
    S_H 20 800 / 21 153, S_R 11 100 / 11 110, S_T 13 800 / 13 826; seating 14 400 / 14 623, 7660 / 7681, 9500 / 9558 psi
    (the textbook reads F_L, V_L from the charts). Second: F_L = 2.128, V_L = 2.324 at g1/g0 = 24/14, h = 40 mm,
    B = 830 mm, g0 = 14 mm of the Kezar Engineering article "ASME VIII-1 2025 flange design changes" (case B, old rules)."""
    i, psi = 25.4, 0.00689475729
    d = dict(P=400 * psi, A=40.375 * i, B=33.25 * i, C=38.25 * i, t=2.125 * i, g0=0.875 * i, g1=1.125 * i, h=2.5 * i,
             G_o=35.75 * i, N=0.75 * i, n_bolts=44, bolt_d=24.0, bolt_area=0.551 * i * i, S_a=20000 * psi,
             S_b=20000 * psi, S_fa=17500 * psi, S_fo=17500 * psi, flange_type="loose_hub", gasket="custom", m=2.75,
             y=3700 * psi)
    r = run("flange", **d)
    for case, caepipe, book in (("operating", (21153, 11110, 13826), (20800, 11100, 13800)),
                                ("seating", (14623, 7681, 9558), (14400, 7660, 9500))):
        got = [r[case][k] / psi for k in ("S_H", "S_R", "S_T")]
        assert got == pytest.approx(caepipe, rel=1.5e-3)
        assert got == pytest.approx(book, rel=0.025)
    from feab.analytic.flange import fv_loose
    assert fv_loose(24 / 14, 40 / math.sqrt(830 * 14)) == pytest.approx((2.128, 2.324), abs=6e-4)


def test_spline_roloff_matek_aufgabe_12_3_and_a_fine_serration():
    """Roloff/Matek Aufgabensammlung (12th ed. 2003 p. 222, 15th ed. 2010), Aufgabe 12.3: spline DIN ISO 14 - 6 x 26 x 30,
    P = 12 kW at 1600 1/min (T = 9550 P / n = 71.6 N m), K_A = 2, hub GS-45: printed L ~ 22 mm with d_m = 28 mm,
    h' = 1.6 mm, n = 6, p_zul ~ 65 N/mm^2 (Gl. 12.2 with phi = 0.75: L_req = 21.9 mm). A fine serration of the VUT Brno
    bachelor thesis "Pásové vozidlo pro dopravu nákladu" (2024, section 5.2): d = 42 mm, h = 2 mm, z = 38, l = 75 mm,
    M_k = 2 992 000 N mm, load share 0.5: printed p = 49.99 MPa."""
    T = 9550 * 12 / 1600 * 1e3
    r = run("key_spline", connection="straight_spline", T=T, K_A=2.0, L=22.0, z=6, d_m=28.0, h_eff=1.6, Re_shaft=295.0,
            Re_hub=230.0, p_allow=65.0)
    assert r["L_required"] == pytest.approx(21.9, abs=0.05) and round(r["L_required"]) == 22
    assert r["p"] == pytest.approx(64.6, abs=0.05)
    r = run("key_spline", connection="involute_spline", T=2992000.0, L=75.0, z=38, d_m=42.0, h_eff=2.0, phi=0.5,
            Re_shaft=200.0, Re_hub=200.0)
    assert r["p"] == pytest.approx(49.99, abs=0.005)


def test_rolling_bearing_types_catalogue_examples():
    """Catalogue examples of bearings other than deep-groove ones (P and the life as printed; none of them prints P0):
    - SKF Rolling bearings (PUB BU/P1 17000 EN, 2018), example C.3 "Centrifugal pump", pp. 228-230: pair of 7312 BECBP
      back-to-back (40 deg), Fr = 1.45 kN, Fa = 11.5 kN, 3000 1/min, C = 1.62 x 104 kN: P = 0.57 Fr + 0.93 Fa = 11.52 kN,
      L10h = 17 400 h (C0 is not used by the example: a stand-in).
    - JTEKT (Koyo) Bearing knowledge 5-7, applied example 4: tapered roller 30209 JR (Cr = 83.9 kN, e = 0.40, Y = 1.48),
      Fr = 6800 N, Fa = 3225 N: P = 0.4 x 6800 + 1.48 x 3225 = 7493 N, L10 = 3140 x 10^6 rev.
    - NTN CAT. 2203/E, p. A-44, example 4: 32908XU (Cr = 36.0 kN, Y = 2.07, e = 0.29), Fr = 4.18 kN, Fa = 1.45 kN:
      P = 4.67 kN.
    - NSK CAT. E1103, pp. A054-A055, example 4: spherical roller 23126CE4 (Cr = 505 kN), Fr = 45 kN, Fa = 8 kN, Fa / Fr
      below e, Y3 = 2.4: P = Fr + Y3 Fa = 64 200 N."""
    r = run("rolling_bearing", type="angular_contact_ball", alpha=40, arrangement="pair", C=1.62 * 104e3, C0=150e3,
            Fr=1450.0, Fa=11500.0, n=3000.0)
    assert r["P"] == pytest.approx(11520, abs=5) and r["L10h"] == pytest.approx(17400, rel=0.003)
    r = run("rolling_bearing", type="tapered_roller", C=83.9e3, C0=100e3, e=0.40, Y=1.48, Fr=6800.0, Fa=3225.0, n=1000.0)
    assert r["P"] == pytest.approx(7493, abs=0.5) and r["L10"] == pytest.approx(3140, rel=0.002)
    r = run("rolling_bearing", type="tapered_roller", C=36.0e3, C0=50e3, e=0.29, Y=2.07, Fr=4180.0, Fa=1450.0, n=2000.0)
    assert r["P"] == pytest.approx(4670, abs=5)
    r = run("rolling_bearing", type="spherical_roller", C=505e3, C0=700e3, e=0.3, Y1=2.4, Fr=45e3, Fa=8e3, n=500.0)
    assert r["P"] == pytest.approx(64200)
