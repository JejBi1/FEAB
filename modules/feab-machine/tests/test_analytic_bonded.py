"""bonded_lap: Volkersen shear lag, rigid-adherend limit, Goland-Reissner moment factor."""
import math

import numpy as np
import pytest

from feab.analytic import registry
from feab_machine import bonded

BASE = {"F": 5000, "b": 25, "L": 12.5, "E1": 70000, "t1": 1.6, "Ga": 1000, "ta": 0.2}


def test_balanced_single_lap_volkersen():
    out = registry.calculate("bonded_lap", {"joint": "single", **BASE})
    r = out["results"]
    lam = math.sqrt(1000 / 0.2 * 2 / (70000 * 1.6))
    hl = lam * 12.5 / 2
    assert out["ok"] and r["lambda"] == pytest.approx(lam) and r["tau_avg"] == pytest.approx(5000 / (25 * 12.5))
    assert r["tau_max"] == pytest.approx(r["tau_avg"] * hl / math.tanh(hl), rel=1e-12)
    assert r["tau_x0"] == pytest.approx(r["tau_xL"], rel=1e-12)


def test_rigid_adherends_give_the_mean_stress():
    out = registry.calculate("bonded_lap", {"joint": "single", **{**BASE, "E1": 1e13}})
    assert out["results"]["tau_max"] == pytest.approx(5000 / (25 * 12.5), rel=1e-4)


def test_unbalanced_and_double_lap():
    """The peak is at the end of the softer adherend; double lap with t_inner = 2 t_outer is balanced per bond line."""
    x = np.linspace(0, 10, 11)
    tau, _ = bonded.volkersen(100.0, 10.0, 70000 * 1.0, 70000 * 3.0, 5000.0, x)
    assert tau[0] > tau[-1]
    out = registry.calculate("bonded_lap", {"joint": "double", **BASE, "t2": 3.2})
    r = out["results"]
    assert out["ok"] and r["tau_avg"] == pytest.approx(5000 / (2 * 25 * 12.5)) and r["tau_x0"] == pytest.approx(r["tau_xL"])


def test_goland_reissner_limits():
    """k -> 1 for a small load, k -> 1 / (1 + 2 sqrt 2) = 0.261 for a large load or a long overlap."""
    assert bonded.goland_reissner_k(1e-12, 1.6, 70000, 0.3, 12.5) == pytest.approx(1.0, abs=1e-6)
    assert bonded.goland_reissner_k(1e3, 1.6, 70000, 0.3, 1e4) == pytest.approx(1 / (1 + 2 * math.sqrt(2)), rel=1e-9)
    r = registry.calculate("bonded_lap", {"joint": "single", **BASE})["results"]
    assert r["M0"] == pytest.approx(r["k_GR"] * 200 * 1.6 / 2) and r["sigma_peel"] > 0


def test_very_long_overlap_does_not_overflow():
    """lambda L ~ 756 (E 70000, t 2, G_a 1000, t_a 0.1, L 2000): cosh overflowed before. The peak equals the long-overlap
    limit of the balanced joint tau_max = P lambda / 2 (coth -> 1), in both ends."""
    out = registry.calculate("bonded_lap", {"joint": "single", "F": 1000, "b": 25, "L": 2000, "E1": 70000, "t1": 2,
                                            "Ga": 1000, "ta": 0.1})
    r = out["results"]
    lam = math.sqrt(1000 / 0.1 * 2 / (70000 * 2))
    assert lam * 2000 == pytest.approx(756, rel=1e-3)
    assert math.isfinite(r["tau_max"]) and r["tau_max"] == pytest.approx(1000 / 25 * lam / 2, rel=1e-12)
    assert r["tau_x0"] == pytest.approx(r["tau_xL"], rel=1e-12)
    assert out["ok"]


def test_the_stress_along_the_overlap_is_a_shear_stress():
    """The key "tau" of a bolt is its torsional stress; the graph of the bonded joint must not take that name."""
    pytest.importorskip("PySide6")
    from feab.ui.calc_labels import result_title
    registry.kinds()                                    # loads the modules of the calculators
    assert result_title("bonded_lap", "tau") == "Shear stress in the adhesive τ"
    assert result_title("bolt_joint", "tau") == "Torsional stress τ_max"
