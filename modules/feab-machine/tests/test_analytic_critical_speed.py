"""Critical speed calculator (modules/feab-machine/feab_machine/critical_speed.py).

References: the first bending frequency of a uniform Euler-Bernoulli beam omega = lambda^2 / L^2 sqrt(E I / (rho A)),
lambda = pi, 4.73004, 1.87510 (R. D. Blevins, Formulas for Natural Frequency and Mode Shape, table 8-1); a disc on a
massless simply supported shaft omega = sqrt(48 E I / (m L^3)) (J. P. Den Hartog, Mechanical Vibrations); Rayleigh with
the static deflection under the own weight of a simply supported uniform beam omega = sqrt(3024 / 31) sqrt(E I / (mu L^4))
= 1.000715 x the exact value (S. Timoshenko, Vibration Problems in Engineering); Dunkerley with the influence
coefficients a(x, x) = x^2 (L - x)^2 / (3 E I L) by hand.
"""
import math

import pytest

import feab_machine.critical_speed  # noqa: F401
from feab.analytic.registry import calculate
from feab.model.schema import SchemaError

E, D, L = 210000.0, 50.0, 1000.0
EI = E * math.pi / 64 * D ** 4
MU = 7.85e-9 * math.pi / 4 * D ** 2
RPM = 30 / math.pi


def run(**f):
    out = calculate("critical_speed", f)
    assert out["ok"], out["self_check"]
    return out


@pytest.mark.parametrize("support,lam,length", [("simply_supported", math.pi, L), ("clamped", 4.730040745, L),
                                                ("overhung", 1.875104069, 500.0)])
def test_uniform_shaft_exact(support, lam, length):
    r = run(model="uniform", support=support, L=length, d=D)["results"]
    w = lam ** 2 / length ** 2 * math.sqrt(EI / MU)
    assert r["n_cr_shaft"] == pytest.approx(w * RPM, rel=1e-12)
    assert r["n_cr"] == pytest.approx(w * RPM, rel=1e-6)          # beam model
    assert r["n_cr_rayleigh"] >= r["n_cr"]


def test_rayleigh_self_weight_simply_supported():
    r = run(model="uniform", L=L, d=D)["results"]
    assert r["n_cr_rayleigh"] / r["n_cr_shaft"] == pytest.approx(math.sqrt(3024 / 31) / math.pi ** 2, rel=1e-7)


def test_single_disc_massless_shaft():
    r = run(model="discs", L=L, d=D, shaft_mass=False, discs=[{"m": 0.05, "x": 500.0}])["results"]
    w = math.sqrt(48 * EI / (0.05 * L ** 3))
    for k in ("n_cr", "n_cr_dunkerley", "n_cr_rayleigh"):
        assert r[k] == pytest.approx(w * RPM, rel=1e-9), k
    # elastic bearings: the midspan flexibility L^3 / (48 E I) + 1 / (2 k) (both bearings carry F / 2)
    k = 2e4
    r = run(model="discs", L=L, d=D, shaft_mass=False, discs=[{"m": 0.05, "x": 500.0}], k_bearing=k)["results"]
    assert r["n_cr"] == pytest.approx(RPM / math.sqrt(0.05 * (L ** 3 / (48 * EI) + 1 / (2 * k))), rel=1e-9)


def test_two_discs_dunkerley_by_hand_and_bounds():
    discs = [{"m": 0.05, "x": 300.0}, {"m": 0.03, "x": 700.0}]
    out = run(model="discs", L=L, d=D, discs=discs, n=1500.0)
    r = out["results"]
    w_s = math.pi ** 2 / L ** 2 * math.sqrt(EI / MU)
    inv = 1 / w_s ** 2 + sum(q["m"] * q["x"] ** 2 * (L - q["x"]) ** 2 / (3 * EI * L) for q in discs)
    assert r["n_cr_dunkerley"] == pytest.approx(RPM / math.sqrt(inv), rel=1e-8)   # shaft term: beam model
    assert r["n_cr_dunkerley"] < r["n_cr"] < r["n_cr_rayleigh"] < r["n_cr2"]
    assert r["speed_ratio"] == pytest.approx(1500.0 / r["n_cr"])
    row = out["checks"][0]
    assert row["key"] == "resonance" and row["utilization"] == pytest.approx(0.3 / abs(r["speed_ratio"] - 1))
    near = run(model="discs", L=L, d=D, discs=discs, n=r["n_cr"])
    assert near["checks"][0]["utilization"] > 1 and near["warnings"]


def test_overhang_and_spring_mass():
    out = run(model="discs", L=L, overhang=200.0, d=D, discs=[{"m": 0.05, "x": 500.0}, {"m": 0.02, "x": 1200.0}],
              k_bearing=2e5)
    r = out["results"]
    assert r["n_cr_dunkerley"] < r["n_cr"] < r["n_cr_rayleigh"] and out["warnings"]
    r = run(model="spring_mass", k=1e4, m=0.01, k_bearing=1e5, n=2000.0)["results"]
    assert r["n_cr"] == pytest.approx(RPM * math.sqrt(1 / (1e-4 + 1e-5) / 0.01))


def test_refusals():
    for f in ({"model": "uniform", "L": L}, {"model": "discs", "L": L, "d": D},
              {"model": "uniform", "L": L, "d": D, "discs": [{"m": 0.1, "x": 10.0}]},
              {"model": "discs", "L": L, "d": D, "discs": [{"m": 0.1, "x": 1100.0}]},
              {"model": "discs", "L": L, "d": D, "discs": [{"m": 0.1, "x": 0.0}]},
              {"model": "uniform", "support": "clamped", "L": L, "d": D, "k_bearing": 1e5},
              {"model": "spring_mass", "k": 1e4}, {"model": "uniform", "L": L, "d": D, "margin": 2.0}):
        with pytest.raises(SchemaError):
            calculate("critical_speed", f)
