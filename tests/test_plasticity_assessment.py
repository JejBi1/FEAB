"""Neuber and Glinka notch rules on the monotonic curve of the material, and the session command."""
import numpy as np
import pytest

from feab.model import Material
from feab.post.plasticity import PlasticityError, assess, curve, local
from tests.test_section import bar_session

E, Re = 200000.0, 300.0


def test_elastic_below_the_yield_and_the_closed_forms():
    S, P = curve(Material("M", E=E, Re=Re, plastic_Et=2000.0))
    H = E * 2000.0 / (E - 2000.0)
    e = np.array([200.0, 500.0, 900.0])
    n = local(e, E, S, P, "neuber")
    assert n["stress"][0] == pytest.approx(200.0, rel=1e-10) and n["plastic_strain"][0] == 0.0
    # Neuber bilinear: s (s / E + (s - Re) / H) = e^2 / E
    for i in (1, 2):
        s = n["stress"][i]
        assert s * (s / E + (s - Re) / H) == pytest.approx(e[i] ** 2 / E, rel=1e-9)
    g = local(e, E, S, P, "glinka")
    for i in (1, 2):
        s = g["stress"][i]
        assert s * s / (2 * E) + (s * s - Re * Re) / (2 * H) == pytest.approx(e[i] ** 2 / (2 * E), rel=1e-9)
        assert g["strain"][i] < n["strain"][i]                 # Neuber is the upper bound


def test_perfectly_plastic_and_a_table_equal_to_the_bilinear_curve():
    S, P = curve(Material("M", E=E, Re=Re))
    e = np.array([600.0])
    n, g = local(e, E, S, P, "neuber"), local(e, E, S, P, "glinka")
    assert n["stress"][0] == pytest.approx(Re) and n["strain"][0] == pytest.approx(e[0] ** 2 / (E * Re), rel=1e-12)
    assert g["plastic_strain"][0] == pytest.approx((e[0] ** 2 - Re ** 2) / (2 * E * Re), rel=1e-9)
    H = E * 2000.0 / (E - 2000.0)
    tab = Material("T", E=E, plastic_curve=[(Re, 0.0), (Re + 0.01 * H, 0.01)])
    bil = Material("B", E=E, Re=Re, plastic_Et=2000.0)
    a, b = local(np.array([800.0]), E, *curve(tab), "glinka"), local(np.array([800.0]), E, *curve(bil), "glinka")
    assert a["strain"][0] == pytest.approx(b["strain"][0], rel=1e-9)
    with pytest.raises(PlasticityError):
        curve(Material("X", E=E))


def test_a_plastic_curve_replaces_Re():
    """The yield is the start of the curve that the local stress uses, as in nonlinear_static: Re of the same material is
    not used, above or below that start."""
    P = [(200.0, 0.0), (400.0, 0.05)]
    vm = np.array([190.0, 250.0])
    peaks = lambda v: [int(np.argmax(v))]
    for re_ in (0.0, 150.0, 300.0):
        rows, zone = assess(vm, np.zeros(2, int), [Material("M", E=E, Re=re_, plastic_curve=P)], peaks)
        (row,) = rows
        assert row["node"] == 1 and row["yield_MPa"] == 200.0 and row["neuber"]["plastic_strain"] > 0
        assert zone == {0: 0.5}


def test_command_reports_the_peaks_above_the_yield(tmp_path):
    s = bar_session(tmp_path, [{"kind": "fixed", "selection": "F5"}], {"T": {"kind": "force", "selection": "F6", "F": [6000.0, 0, 0]}})
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=7.85e-9, alpha=12e-6, Re=Re, plastic_Et=1000.0, Rm=400.0)
    s.run("solve", analysis="S")
    out = s.run("plasticity_assessment", analysis="S", n=3, strain_limit=0.01)
    rows = out["cases"]["T"]
    assert rows and all(r["elastic_MPa"] > Re for r in rows)
    r0 = rows[0]
    assert Re < r0["neuber"]["stress_MPa"] < r0["elastic_MPa"] and r0["glinka"]["strain"] < r0["neuber"]["strain"]
    assert r0["status"] in ("pass", "fail")
    big = s.run("plasticity_assessment", analysis="S", plastic_zone_limit=1e-4)
    assert big["warnings"] and "not a local plastic zone" in big["warnings"][0]
