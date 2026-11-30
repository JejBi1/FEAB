"""impact: dynamic factor, peak force, contact time; Hertz impact."""
import math

import pytest

from feab.analytic import impact, registry


def test_sudden_load_and_drop_on_a_spring():
    """h = 0 gives the factor 2; m = 10 kg, k = 1000 N/mm, h = 100 mm by the energy balance by hand."""
    r0 = impact.linear_impact(0.01, 1000.0, 0.0)
    assert r0["dynamic_factor"] == pytest.approx(2.0, abs=1e-12) and r0["t_contact"] == pytest.approx(2 * math.pi / r0["omega"])
    out = registry.calculate("impact", {"target": "spring", "m": 0.01, "k": 1000, "h": 100})
    r = out["results"]
    dst = 0.01 * 9810 / 1000
    assert out["ok"] and r["delta_max"] == pytest.approx(dst * (1 + math.sqrt(1 + 200 / dst)), rel=1e-12)
    assert r["F_max"] == pytest.approx(1000 * r["delta_max"])
    horiz = registry.calculate("impact", {"target": "spring", "m": 0.01, "k": 1000, "v0": 1000, "gravity": False})["results"]
    assert horiz["delta_max"] == pytest.approx(1000 * math.sqrt(0.01 / 1000)) and horiz["t_contact"] == pytest.approx(math.pi * 0.01 ** 0.5 / 1000 ** 0.5)


def test_beam_target():
    out = registry.calculate("impact", {"target": "beam", "m": 0.01, "E": 210000, "I": 1e5, "L": 1000, "W": 5e3, "h": 50,
                                        "support": "cantilever_tip"})
    r = out["results"]
    assert out["ok"] and r["k"] == pytest.approx(3 * 210000 * 1e5 / 1e9)
    assert r["M_max"] == pytest.approx(r["F_max"] * 1000) and r["sigma_max"] == pytest.approx(r["M_max"] / 5e3)


def test_hertz_impact():
    """Johnson sec. 11.4: delta_max = (15 m v^2 / (16 E* sqrt R))^(2/5), t_c = 2.94 delta_max / v."""
    out = registry.calculate("impact", {"target": "hertz", "m": 0.001, "E": 210000, "R": 10, "v0": 1000})
    r = out["results"]
    Es = 210000 / (2 * 0.91)
    dm = (15 * 0.001 * 1e6 / (16 * Es * math.sqrt(10))) ** 0.4
    assert out["ok"] and r["delta_max"] == pytest.approx(dm, rel=1e-12)
    assert r["t_contact"] == pytest.approx(2.94 * dm / 1000, rel=2e-3)
    assert impact.hertz_time_constant() == pytest.approx(2.9432, rel=1e-4)
