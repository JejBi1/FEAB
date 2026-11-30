"""stress_concentration: Peterson / Pilkey fits, notch sensitivity (Peterson, Neuber), K_f."""
import math

import pytest

from feab.analytic import notch, registry
from feab.model.schema import SchemaError


def test_plate_hole_net_factor():
    """Infinite plate K_t = 3; d/H = 0.2 gives 2.5065 (Pilkey chart 4.1 polynomial); sigma_nom on the net section."""
    assert notch.kt_plate_hole(0.0, 1.0) == pytest.approx(3.0, abs=1e-12)
    out = registry.calculate("stress_concentration", {"geometry": "plate_hole", "d": 20, "H": 100, "t": 10, "F": 1e4,
                                                      "sensitivity": "none"})
    r = out["results"]
    assert out["ok"] and r["Kt"] == pytest.approx(3 - 3.14 * 0.2 + 3.667 * 0.04 - 1.527 * 0.008, rel=1e-12)
    assert r["Kt"] == pytest.approx(2.5065, abs=1e-4)
    assert r["sigma_nom"] == pytest.approx(1e4 / 800) and r["sigma_peak"] == pytest.approx(r["Kt"] * 12.5)


def test_shoulder_torsion_against_chart_reading():
    """D/d = 1.5, r/d = 0.1 in torsion: about 1.4 (Peterson chart, e.g. Shigley fig. A-15-8; chart reading, 5 %)."""
    out = registry.calculate("stress_concentration", {"geometry": "shoulder", "load": "torsion", "D": 30, "d": 20, "r": 2,
                                                      "T": 1e4, "sensitivity": "none"})
    assert out["ok"] and out["results"]["Kt"] == pytest.approx(1.41, rel=0.05)
    assert out["results"]["sigma_nom"] == pytest.approx(16e4 / (math.pi * 8000))


@pytest.mark.parametrize("geometry,load", [("shoulder", "tension"), ("shoulder", "bending"), ("shoulder", "torsion"),
                                           ("groove", "tension")])
def test_fits_fall_with_the_radius_and_join_at_the_range_limit(geometry, load):
    ks = [notch.kt_bar(geometry, load, 30.0, 20.0, r)[0] for r in (0.5, 1.0, 2.0, 4.0)]
    assert all(a > b > 1.0 for a, b in zip(ks, ks[1:]))
    out = registry.calculate("stress_concentration", {"geometry": geometry, "load": load, "D": 30, "d": 20, "r": 2,
                                                      "sensitivity": "none"})
    assert out["ok"]


def test_notch_sensitivity_peterson_and_neuber():
    """Peterson a = 0.0254 (2070/Rm)^1.8; Neuber sqrt(a) = 0.0623 sqrt(in) at 100 kpsi (Shigley eq. 6-35a)."""
    assert notch.peterson_a(690.0) == pytest.approx(0.0254 * 3.0 ** 1.8, rel=1e-3)
    assert notch.neuber_sqrt_a(689.4757, False) / math.sqrt(25.4) == pytest.approx(0.0623, abs=1e-4)
    out = registry.calculate("stress_concentration", {"geometry": "given", "Kt": 2.0, "r": 3.0, "sensitivity": "neuber",
                                                      "Rm": 689.4757, "sigma_nom": 100.0})
    r = out["results"]
    assert out["ok"] and r["q"] == pytest.approx(1 / (1 + 0.0623 / math.sqrt(3 / 25.4)), rel=2e-3)
    assert r["Kf"] == pytest.approx(1 + r["q"]) and r["sigma_fatigue"] == pytest.approx(100 * r["Kf"])


def test_refuses_missing_fit():
    with pytest.raises(SchemaError):
        notch.kt_bar("groove", "shear", 30, 20, 2)


def test_peterson_torsion_uses_the_shear_constant():
    """Torsion: a_shear = 0.6 a_bending (Peterson / Pilkey), so q in torsion is higher than in bending."""
    base = {"geometry": "given", "Kt": 2.0, "r": 1.0, "sensitivity": "peterson", "Rm": 690.0, "sigma_nom": 100.0}
    a = 0.0254 * (2070 / 690.0) ** 1.8
    rb = registry.calculate("stress_concentration", {**base, "load": "bending"})["results"]
    rt = registry.calculate("stress_concentration", {**base, "load": "torsion"})["results"]
    assert rb["q"] == pytest.approx(1 / (1 + a), rel=1e-12)
    assert rt["q"] == pytest.approx(1 / (1 + 0.6 * a), rel=1e-12) and rt["q"] > rb["q"]
