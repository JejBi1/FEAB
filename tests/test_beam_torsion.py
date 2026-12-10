"""Calculator beam_torsion: bending and torsion of a beam or shaft against hand values."""
import math

import pytest

from feab.analytic.registry import calculate

D, L, F, A, T = 40.0, 1000.0, 2000.0, 400.0, 3.0e5
W = math.pi * D ** 3 / 32
WT = math.pi * D ** 3 / 16


def run(**kw):
    base = {"length": L, "section": {"shape": "circle", "dims": {"d": D}},
            "loads": [{"kind": "force", "value": F, "x": A}], "torques": [{"value": T, "x": A}], "diagram": False}
    return calculate("beam_torsion", {**base, **kw})


@pytest.mark.parametrize("criterion,k", [("von_mises", 3.0), ("tresca", 4.0)])
def test_round_shaft_against_hand_values(criterion, k):
    out = run(twist_held="right", criterion=criterion, Re=355.0)
    r = out["results"]
    m = F * A * (L - A) / L
    assert r["M_max"] == pytest.approx(m, rel=1e-9)
    assert r["sigma_b_max"] == pytest.approx(m / W, rel=1e-9)
    assert r["tau_t_max"] == pytest.approx(T / WT, rel=1e-12)
    assert r["sigma_eq_max"] == pytest.approx(math.sqrt((m / W) ** 2 + k * (T / WT) ** 2), rel=1e-9)
    assert r["x_crit"] == pytest.approx(A)
    assert r["M_eq"] == pytest.approx(math.sqrt(m ** 2 + k / 4 * T ** 2), rel=1e-9)
    assert all(c["ok"] for c in out["self_check"])
    assert out["checks"][0]["limit"] == pytest.approx(355.0 / 1.5)


def test_held_ends_and_twist():
    G = 210000.0 / 2.6
    J = math.pi * D ** 4 / 32
    left = run(twist_held="left")["results"]
    assert left["T_A"] == pytest.approx(-T) and left["T_B"] == 0.0
    assert left["phi_max"] == pytest.approx(T * A / (G * J), rel=1e-9)      # the twist stays constant right of the torque
    both = run(twist_held="both")
    r = both["results"]
    assert r["T_A"] == pytest.approx(-T * (L - A) / L, rel=1e-12) and r["T_B"] == pytest.approx(-T * A / L, rel=1e-12)
    assert all(c["ok"] for c in both["self_check"])


def test_not_round_section_warns():
    out = run(section={"profile": "IPE 200"})
    assert any("not a round section" in w for w in out["warnings"])
