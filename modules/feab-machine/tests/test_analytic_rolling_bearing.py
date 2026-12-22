"""Rolling bearing calculator (modules/feab-machine/feab_machine/bearing_iso281.py) against ISO 281:2007 by hand.

L10 = (C / P)^3 for a 6309 deep-groove ball bearing (catalogue data C = 55.3 kN, C0 = 31.5 kN, f0 = 13, C_u = 1.34 kN, as
used in the SKF catalogue calculation example; the data are not re-checked) under Fr = 10 kN at 3000 1/min:
L10 = 169.1 * 10^6 rev = 939.5 h. X, Y and e from ISO 281 table 3 (single-row radial ball bearings), a1 from table 12,
a_ISO and nu1 from the equations of ISO 281:2007 (continuity at the kappa limits, the cap 50), P0 after ISO 76.
"""
import math

import pytest

import feab_machine.bearing_iso281  # noqa: F401
from feab_machine.bearing_iso281 import a_iso, nu1
from feab.analytic.registry import calculate
from feab.model.schema import SchemaError

B6309 = dict(C=55300.0, C0=31500.0, f0=13.0, Fr=10000.0, n=3000.0)


def run(**f):
    out = calculate("rolling_bearing", f)
    assert out["ok"], out["self_check"]
    return out


def test_basic_life_6309():
    r = run(**B6309)["results"]
    assert r["L10"] == pytest.approx(5.53 ** 3, rel=1e-12) and r["L10"] == pytest.approx(169.1, abs=0.05)
    assert r["L10h"] == pytest.approx(5.53 ** 3 * 1e6 / (60 * 3000.0), rel=1e-12) and r["L10h"] == pytest.approx(939.5, abs=0.05)
    assert r["P0"] == 10000.0 and r["s0"] == pytest.approx(3.15)


def test_deep_groove_table():
    # f0 Fa / C0 = 1.03 exactly a row of table 3: e = 0.28, Y = 1.55; Fa / Fr = 0.5 > e: X = 0.56
    Fa = 1.03 * 31500.0 / 13.0
    r = run(**{**B6309, "Fr": 2 * Fa, "Fa": Fa})["results"]
    assert (r["e"], r["X"], r["Y"]) == pytest.approx((0.28, 0.56, 1.55))
    assert r["P"] == pytest.approx(0.56 * 2 * Fa + 1.55 * Fa)
    assert r["P0"] == pytest.approx(max(0.6 * 2 * Fa + 0.5 * Fa, 2 * Fa))
    # halfway between the rows 1.03 and 1.38: linear interpolation
    Fa = 1.205 * 31500.0 / 13.0
    r = run(**{**B6309, "Fr": Fa, "Fa": Fa})["results"]
    assert (r["e"], r["Y"]) == pytest.approx((0.29, 1.50))
    # Fa / Fr <= e: X = 1, Y = 0
    r = run(**{**B6309, "Fa": 2000.0})["results"]
    assert (r["X"], r["Y"], r["P"]) == (1.0, 0.0, 10000.0)


def test_reliability_and_modified_life():
    r = run(**B6309, reliability=99.0, a_ISO=2.0, L_req=400.0)
    res = r["results"]
    assert res["a1"] == 0.25 and res["L_nmh"] == pytest.approx(0.25 * 2.0 * res["L10h"])
    assert r["checks"][0]["key"] == "life" and r["checks"][0]["utilization"] == pytest.approx(400.0 / res["L_nmh"])
    # a_ISO from kappa: nu1 = 4500 n^-0.5 dm^-0.5 (n >= 1000), kappa = nu / nu1, ball bearing equation
    r = run(**B6309, C_u=1340.0, e_C=0.5, nu=20.0, dm=72.5)["results"]
    assert r["nu1"] == pytest.approx(4500 / math.sqrt(3000 * 72.5))
    k, x = r["kappa"], 0.5 * 1340.0 / 10000.0
    assert r["a_ISO"] == pytest.approx(0.1 * (1 - (2.5671 - 1.9987 / k ** 0.071739) ** 0.83 * x ** (1 / 3)) ** -9.3)
    assert nu1(500.0, 50.0) == pytest.approx(45000 * 500 ** -0.83 / math.sqrt(50.0))


def test_a_iso_equations():
    for fam in ("ball", "roller"):
        for kb in (0.4, 1.0):                                       # the three kappa ranges join continuously
            assert a_iso(fam, kb * (1 - 1e-9), 0.2) == pytest.approx(a_iso(fam, kb, 0.2), rel=1e-3)
        assert a_iso(fam, 4.0, 5.0) == 50.0                         # capped
        assert a_iso(fam, 0.5, 0.1) < a_iso(fam, 2.0, 0.1) < a_iso(fam, 2.0, 0.5)
    k, x = 0.5, 0.3
    assert a_iso("roller", k, x) == pytest.approx(0.1 * (1 - (1.5859 - 1.2348 / k ** 0.19087) * x ** 0.4) ** -9.185)


def test_roller_bearing():
    r = run(C=100000.0, C0=120000.0, Fr=20000.0, n=1000.0, type="roller", X0=1.0, Y0=0.0)["results"]
    assert r["p"] == pytest.approx(10 / 3) and r["L10"] == pytest.approx(5.0 ** (10 / 3))


def test_refusals():
    for bad in ({"Fa": 1000.0, "f0": None}, {"reliability": 93.0}, {"C_u": 1340.0}, {"C_u": 1340.0, "e_C": 0.5},
                {"C_u": 1340.0, "e_C": 0.5, "kappa": 0.05}, {"Fr": 0.0}):
        with pytest.raises(SchemaError):
            calculate("rolling_bearing", {**B6309, **bad})
    with pytest.raises(SchemaError):
        calculate("rolling_bearing", {**B6309, "type": "roller"})   # roller: X0, Y0 needed


def test_angular_contact_ball_factors():
    # 40 deg single row (ISO 281 table 3: X 0.35, Y 0.57, e 1.14; ISO 76: X0 0.5, Y0 0.26)
    base = dict(C=100e3, C0=80e3, n=1000.0, type="angular_contact_ball", alpha=40)
    r = run(**base, Fr=2000.0, Fa=4000.0)["results"]
    assert (r["X"], r["Y"], r["e"]) == (0.35, 0.57, 1.14) and r["P"] == pytest.approx(0.35 * 2000 + 0.57 * 4000)
    assert r["P0"] == pytest.approx(0.5 * 2000 + 0.26 * 4000)
    r = run(**base, Fr=4000.0, Fa=2000.0)["results"]                           # Fa / Fr <= e: P = Fr; P0 >= Fr
    assert (r["P"], r["P0"]) == (4000.0, 4000.0)
    # a pair back-to-back = double row: Y1 0.55 below e, X 0.57 Y 0.93 above, P0 = Fr + 0.52 Fa
    r = run(**base, arrangement="pair", Fr=4000.0, Fa=2000.0)["results"]
    assert r["P"] == pytest.approx(4000 + 0.55 * 2000) and r["P0"] == pytest.approx(4000 + 0.52 * 2000)
    # 25 deg: e 0.68, X 0.41, Y 0.87; 15 deg: f0 i Fa / C0 = 1.07 a row of the table: e 0.46, Y 1.23, pair Y2 2.00 (X 0.72)
    r = run(**{**base, "alpha": 25.0}, Fr=1000.0, Fa=1000.0)["results"]
    assert r["P"] == pytest.approx(0.41 * 1000 + 0.87 * 1000) and r["P0"] == pytest.approx(max(0.5 * 1000 + 0.38 * 1000, 1000))
    Fa = 1.07 * 80e3 / 14.0
    r = run(**{**base, "alpha": 15.0}, f0=14.0, Fr=Fa, Fa=Fa)["results"]
    assert (r["e"], r["X"], r["Y"]) == pytest.approx((0.46, 0.44, 1.23))
    r = run(**{**base, "alpha": 15.0}, f0=14.0, Fr=Fa, Fa=Fa / 2, arrangement="pair")["results"]   # i = 2: the same row
    assert (r["X"], r["Y"]) == pytest.approx((0.72, 2.00))


def test_double_row_types_from_the_catalogue_e():
    # spherical roller 22220 E (SKF: e 0.26, Y1 2.6, Y2 3.9, Y0 2.5): ISO 0.45 / 0.67 / 0.44 cot alpha, cot = 1.5 / e
    base = dict(C=425e3, C0=475e3, n=1000.0, type="spherical_roller", e=0.26)
    r = run(**base, Fr=50e3, Fa=5e3)["results"]
    cot = 1.5 / 0.26
    assert (r["Y1"], r["Y2"]) == pytest.approx((0.45 * cot, 0.67 * cot)) and r["Y1"] == pytest.approx(2.6, abs=0.01)
    assert r["P"] == pytest.approx(50e3 + 0.45 * cot * 5e3) and r["P0"] == pytest.approx(50e3 + 0.44 * cot * 5e3)
    assert r["p"] == pytest.approx(10 / 3)
    r = run(**base, Fr=10e3, Fa=5e3, Y1=2.6, Y2=3.9, Y0=2.5)["results"]          # the catalogue values first
    assert r["P"] == pytest.approx(0.67 * 10e3 + 3.9 * 5e3) and r["P0"] == pytest.approx(10e3 + 2.5 * 5e3)
    # self-aligning ball: 0.42 / 0.65 / 0.44 cot alpha, X = 0.65 above e
    r = run(C=30e3, C0=10e3, n=1000.0, type="self_aligning_ball", e=0.3, Fr=1000.0, Fa=1000.0)["results"]
    assert r["P"] == pytest.approx(0.65 * 1000 + 0.65 * 5 * 1000) and r["P0"] == pytest.approx(1000 + 0.44 * 5 * 1000)
    assert r["p"] == 3.0


def test_tapered_cylindrical_and_thrust():
    # tapered single row 30210 (SKF: e 0.43, Y 1.4, Y0 0.8): P = 0.4 Fr + Y Fa above e; P0 = max(0.5 Fr + Y0 Fa, Fr)
    base = dict(C=76.5e3, C0=86.5e3, n=1000.0, type="tapered_roller", e=0.43, Y=1.4)
    r = run(**base, Fr=5000.0, Fa=4000.0, Y0=0.8)["results"]
    assert r["P"] == pytest.approx(0.4 * 5000 + 1.4 * 4000) and r["P0"] == pytest.approx(max(0.5 * 5000 + 0.8 * 4000, 5000))
    r = run(**base, Fr=5000.0, Fa=1000.0)["results"]                           # Y0 from e: 0.22 cot alpha = 0.33 / e
    assert r["P"] == 5000.0 and r["P0"] == 5000.0
    r = run(**base, Fr=5000.0, Fa=8000.0)["results"]
    assert r["P0"] == pytest.approx(0.5 * 5000 + 0.33 / 0.43 * 8000)
    # cylindrical roller: P = P0 = Fr; locating with an axial force: 0.92 Fr + Y Fa above e (SKF)
    cyl = dict(C=100e3, C0=100e3, n=1000.0, type="cylindrical_roller")
    r = run(**cyl, Fr=10e3)["results"]
    assert (r["P"], r["P0"], r["p"]) == pytest.approx((10e3, 10e3, 10 / 3))
    r = run(**cyl, Fr=10e3, Fa=3e3, e=0.2, Y=0.6)["results"]
    assert (r["P"], r["P0"]) == pytest.approx((0.92 * 10e3 + 0.6 * 3e3, 10e3))
    # thrust ball: P = P0 = Fa; spherical roller thrust 293: P = Fa + 1.2 Fr, P0 = Fa + 2.7 Fr
    r = run(C=50e3, C0=100e3, n=500.0, type="thrust_ball", Fr=0.0, Fa=8000.0)["results"]
    assert (r["P"], r["P0"], r["p"]) == (8000.0, 8000.0, 3.0)
    r = run(C=500e3, C0=1500e3, n=500.0, type="thrust_spherical_roller", Fr=10e3, Fa=40e3)["results"]
    assert (r["P"], r["P0"]) == pytest.approx((40e3 + 1.2 * 10e3, 40e3 + 2.7 * 10e3))
    r = run(C=500e3, C0=1500e3, n=500.0, type="thrust_spherical_roller", series="294", Fr=10e3, Fa=40e3)["results"]
    assert (r["P"], r["P0"]) == pytest.approx((40e3 + 1.3 * 10e3, 40e3 + 2.9 * 10e3))
    # a_ISO of thrust bearings: e_C C_u / (3 P) (ball), / (2.5 P) (roller)
    r = run(C=50e3, C0=100e3, n=500.0, type="thrust_ball", Fr=0.0, Fa=8000.0, C_u=4000.0, e_C=0.5, kappa=1.5)["results"]
    assert r["a_ISO"] == pytest.approx(a_iso("ball", 1.5, 0.5 * 4000 / (3 * 8000)))
    r = run(C=500e3, C0=1500e3, n=500.0, type="thrust_spherical_roller", Fr=0.0, Fa=40e3, C_u=100e3, e_C=0.5,
            kappa=1.5)["results"]
    assert r["a_ISO"] == pytest.approx(a_iso("roller", 1.5, 0.5 * 100e3 / (2.5 * 40e3)))


@pytest.mark.parametrize("bad", [dict(type="angular_contact_ball"), dict(type="angular_contact_ball", alpha=15.0, Fa=1000.0),
                                 dict(type="tapered_roller", e=0.4), dict(type="spherical_roller"),
                                 dict(type="cylindrical_roller", Fa=1000.0), dict(type="thrust_ball", Fa=1000.0),
                                 dict(type="thrust_spherical_roller", Fa=1000.0), dict(type="angular_contact_ball", alpha=33.0)])
def test_type_refusals(bad):
    with pytest.raises(SchemaError):
        calculate("rolling_bearing", {"C": 50e3, "C0": 40e3, "Fr": 2000.0, "n": 1000.0, **bad})
