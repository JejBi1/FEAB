"""Calculator shell_buckling against NASA/SP-8007-2020/REV 2 (cylinders) and NASA SP-8032 (spheres)."""
import math

import pytest

from feab.analytic import shell_buckling as sb
from feab.analytic.registry import calculate

E, NU = 70000.0, 0.3


def run(**f):
    out = calculate("shell_buckling", {"E": E, **f})
    assert out["ok"], [c for c in out["self_check"] if not c["ok"]]
    return out


def test_axial_classical_0605_and_knock_down():
    """r/t = 100: classical 0.6052 E t/r; phi = 10/16, gamma = 1 - 0.901 (1 - e^-0.625) = 0.58127."""
    r = run(R=100.0, t=1.0, L=300.0, axial_force=1000.0)["results"]
    assert r["sigma_classical"] == pytest.approx(E / 100 / math.sqrt(3 * (1 - NU ** 2)), rel=1e-12)
    assert r["sigma_classical"] / (E / 100) == pytest.approx(0.6052, abs=1e-4)
    assert r["gamma_axial"] == pytest.approx(0.58127, abs=1e-5)
    assert r["gamma_bending"] == pytest.approx(1 - 0.731 * (1 - math.exp(-0.625)), rel=1e-14)
    assert r["sigma_cr_axial_design"] == pytest.approx(r["gamma_axial"] * r["sigma_classical"], rel=1e-12)
    sig = 1000.0 / (2 * math.pi * 100.0)
    assert r["R_c"] == pytest.approx(sig / r["sigma_cr_axial_design"], rel=1e-12)
    assert r["P_cr_design"] == pytest.approx(r["sigma_cr_axial_design"] * 2 * math.pi * 100.0, rel=1e-12)


def test_short_cylinder_is_not_weaker_than_the_long_value():
    """gamma Z < 2.85: k_x = 1 + 12 (gamma Z)^2 / pi^4 (plate-like) is above the long-cylinder line."""
    r = run(R=100.0, t=1.0, L=10.0, axial_force=1.0)["results"]
    assert r["Z"] < 2.85 and r["sigma_classical"] > r["sigma_classical_0605"]
    assert sb.k_x(1.0) == pytest.approx(1 + 12 / math.pi ** 4, rel=1e-14)


def test_lateral_pressure_moderate_and_long():
    """Moderate length: eq. 20 minimum tends to eq. 24, 0.855 / (1 - nu^2)^0.75 E (t/r)^2.5 (r/L), for large Z;
    very long: eq. 27, E / (4 (1 - nu^2)) (t/r)^3, with gamma 0.90; moderate design = eq. 20 with gamma 0.5625 in Z."""
    r, t = 500.0, 1.0
    L = 20000.0
    o = run(R=r, t=t, L=L, pressure=1e-4)["results"]
    p24 = 0.855 / (1 - NU ** 2) ** 0.75 * E * (t / r) ** 2.5 * (r / L)
    assert o["mode_pressure"] == "moderate length" and o["p_classical"] == pytest.approx(p24, rel=2e-3)
    assert o["gamma_pressure"] == pytest.approx(0.75, rel=1e-3)                   # sqrt(0.5625) for gamma Z >> 100
    o = run(R=r, t=t, L=200000.0, pressure=1e-5)["results"]
    assert o["mode_pressure"].startswith("long")
    assert o["p_classical"] == pytest.approx(E / (4 * (1 - NU ** 2)) * (t / r) ** 3, rel=1e-14)
    assert o["p_cr_design"] == pytest.approx(0.9 * o["p_classical"], rel=1e-14)


def test_hydrostatic_is_below_lateral_for_a_short_cylinder():
    lat = run(R=500.0, t=1.0, L=300.0, pressure=1e-3)["results"]["p_classical"]
    hyd = run(R=500.0, t=1.0, L=300.0, pressure=1e-3, pressure_kind="hydrostatic")["results"]["p_classical"]
    assert hyd < lat


def test_interaction_and_margin():
    o = run(R=500.0, t=1.0, L=1000.0, axial_force=2e4, moment=1e6, pressure=0.002, factor_of_safety=1.25)
    r = o["results"]
    assert r["interaction_index"] == pytest.approx(r["R_c"] + r["R_b"] + r["R_p"], rel=1e-14)
    assert r["MS"] == pytest.approx(1 / (1.25 * r["interaction_index"]) - 1, rel=1e-12)
    assert o["checks"][0]["demand"] == pytest.approx(1.25 * r["interaction_index"])


def test_plasticity_reduces_a_thick_cylinder():
    el = run(R=50.0, t=2.5, L=100.0, axial_force=1.0)["results"]["sigma_cr_axial_design"]
    pl = run(R=50.0, t=2.5, L=100.0, axial_force=1.0, sigma_02=300.0, n_ro=20.0)["results"]
    assert el > 1000 and 300 < pl["sigma_cr_axial_design"] < 340 and pl["eta"] < 0.4


def test_sphere_zoelly_and_sp8032():
    """p_cl = 1.2104 E (t/R)^2 (nu = 0.3); complete sphere lambda large -> gamma = 0.14 + 3.2 / lambda^2."""
    o = run(shape="sphere", R=1000.0, t=2.0, pressure=0.01)["results"]
    assert o["p_classical"] / (E * (2 / 1000) ** 2) == pytest.approx(1.2104, abs=1e-4)
    lam = (12 * (1 - NU ** 2)) ** 0.25 * math.sqrt(500) * 2 * math.sin(math.pi / 4)
    assert o["lambda"] == pytest.approx(lam, rel=1e-14)
    assert o["gamma_pressure"] == pytest.approx(0.14 + 3.2 / lam ** 2, rel=1e-14)
    shallow = calculate("shell_buckling", {"E": E, "shape": "sphere", "R": 1000.0, "t": 2.0, "cap_half_angle": 2.0, "pressure": 0.01})
    assert any("outside its range" in w for w in shallow["warnings"])
