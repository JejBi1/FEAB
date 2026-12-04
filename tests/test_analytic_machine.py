"""Machine-element calculators (feab/analytic/machine.py) against hand calculations and the textbook examples: Bayer
snap-fit formulas, the inclined plane and the power screw, Euler-Eytelwein, the damping conversions and Rayleigh
coefficients, and the press-in force of press_fit."""
import math

import pytest

from feab.analytic.registry import calculate
from feab.model.schema import SchemaError


def res(kind, **f):
    out = calculate(kind, f)
    assert out["ok"], out["self_check"]
    return out["results"]


def test_snap_fit_bayer():
    r = res("snap_fit", L=20.0, h=2.0, b=5.0, y=1.5, E_s=2000.0, alpha=30.0, alpha_release=45.0, mu=0.3)
    eps = 1.5 * 2.0 / (2 / 3 * 400.0)                           # y = 2/3 eps L^2 / h
    assert r["strain"] == pytest.approx(eps, rel=1e-12)
    P = 5.0 * 4.0 * 2000.0 * eps / (6 * 20.0)
    assert r["P_deflection"] == pytest.approx(P, rel=1e-12)
    t = math.tan(math.radians(30.0))
    assert r["W_mating"] == pytest.approx(P * (0.3 + t) / (1 - 0.3 * t), rel=1e-12)
    tapered = res("snap_fit", L=20.0, h=2.0, b=5.0, y=1.5, E_s=2000.0, taper="half_at_tip")
    assert tapered["strain"] == pytest.approx(eps * (2 / 3) / 1.09, rel=1e-12)   # the tapered hook strains less
    assert res("snap_fit", L=20.0, h=2.0, b=5.0, y=1.5, E_s=2000.0)["self_locking_release"]   # 90 deg return angle
    out = calculate("snap_fit", {"L": 20.0, "h": 2.0, "b": 5.0, "y": 1.5, "E_s": 2000.0, "eps_allow": 0.01})
    assert out["checks"][0]["utilization"] == pytest.approx(eps / 0.01)


def test_friction_cases():
    r = res("friction", case="inclined_plane", mu=0.2, G=1000.0, angle=10.0)
    a = math.radians(10.0)
    assert r["F_up"] == pytest.approx(1000 * (math.sin(a) + 0.2 * math.cos(a))) and r["self_locking"]
    # M10 power screw: d2 = 9.026, P = 1.5, mu = 0.15, F = 10 kN
    r = res("friction", case="screw", mu=0.15, F=10000.0, d2=9.026, lead=1.5)
    phi, rho = math.atan(1.5 / (math.pi * 9.026)), math.atan(0.15 / math.cos(math.radians(30)))
    assert r["T_raise"] == pytest.approx(10000 * 9.026 / 2 * math.tan(phi + rho), rel=1e-12) and r["self_locking"]
    assert r["efficiency"] == pytest.approx(math.tan(phi) / math.tan(phi + rho), rel=1e-12)
    r = res("friction", case="belt", mu=0.3, T_slack=100.0, wrap=180.0)
    assert r["T_tight"] == pytest.approx(100 * math.exp(0.3 * math.pi), rel=1e-12)
    v = res("friction", case="belt", mu=0.3, T_tight=500.0, wrap=180.0, groove_angle=40.0)
    assert v["mu_effective"] == pytest.approx(0.3 / math.sin(math.radians(20)), rel=1e-12)
    with pytest.raises(SchemaError, match="give"):
        calculate("friction", {"case": "screw", "mu": 0.1})


def test_damping_conversions_and_rayleigh():
    for f in ({"zeta": 0.02}, {"eta": 0.04}, {"Q": 25.0}, {"f_n": 100.0, "f1": 98.0, "f2": 102.0},
              {"log_decrement": 2 * math.pi * 0.02 / math.sqrt(1 - 0.02 ** 2)}):
        r = res("damping", **f)
        assert r["zeta"] == pytest.approx(0.02, rel=1e-9) and r["Q"] == pytest.approx(25.0, rel=1e-9)
    r = res("damping", f1=10.0, f2=100.0, zeta1=0.02, zeta2=0.03)
    for f, z in ((10.0, 0.02), (100.0, 0.03)):
        w = 2 * math.pi * f
        assert r["rayleigh_alpha"] / (2 * w) + r["rayleigh_beta"] * w / 2 == pytest.approx(z, rel=1e-12)
    with pytest.raises(SchemaError, match="exactly one"):
        calculate("damping", {"zeta": 0.02, "Q": 10.0})


def test_press_fit_press_in_force():
    fit = {"D_F": 40.0, "D_a": 80.0, "L": 40.0, "U_max": 0.04, "shaft": {"E": 210000.0, "nu": 0.3},
           "hub": {"E": 210000.0, "nu": 0.3}, "mu": 0.12, "mu_press": 0.08}
    r = res("press_fit", **fit)
    p = r["states"]["assembly_max"]["p"]
    assert r["F_press_in_max"] == pytest.approx(0.08 * p * math.pi * 40.0 * 40.0, rel=1e-12)
