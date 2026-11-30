"""Calculator torsion_section against textbook values and the torsion constants of feab.analytic.shapes."""
import math

import pytest

from feab.analytic import shapes, torsion
from feab.analytic.registry import calculate

G = 80000.0


def run(**f):
    out = calculate("torsion_section", f)
    assert out["ok"], [c for c in out["self_check"] if not c["ok"]]
    return out["results"]


@pytest.mark.parametrize("ratio, alpha, beta", [(1, 0.208, 0.141), (1.5, 0.231, 0.196), (2, 0.246, 0.229), (3, 0.267, 0.263),
                                                (5, 0.291, 0.291), (10, 0.312, 0.312)])
def test_rectangle_coefficients(ratio, alpha, beta):
    """tau_max = T / (alpha a b^2), I_t = beta a b^3 (Timoshenko & Goodier table, sec. 109; Strojnicke tabulky, p. 38)."""
    r = run(shape="rectangle", a=10.0 * ratio, b=10.0, T=1000.0)
    assert r["alpha"] == pytest.approx(alpha, abs=6e-4) and r["beta"] == pytest.approx(beta, abs=6e-4)
    assert r["tau_max"] == pytest.approx(1000.0 / (r["alpha"] * 10.0 * ratio * 100.0), rel=1e-14)


def test_rectangle_matches_section_module():
    J_sec = shapes.rect(40.0, 15.0).J
    assert run(shape="rectangle", a=40.0, b=15.0)["J"] == pytest.approx(J_sec, rel=1e-6)    # shapes sums 50 terms
    J, _ = torsion.rect_series(1e4, 1.0, 400)
    assert J == pytest.approx(1e4 / 3 * (1 - 0.630 / 1e4), rel=1e-6)          # thin strip limit (1 - 0.630 b/a)


def test_circle_tube_and_twist():
    r = run(shape="circle", d=20.0, T=1e5, G=G, length=500.0)
    assert r["J"] == pytest.approx(math.pi * 20 ** 4 / 32) and r["tau_max"] == pytest.approx(16e5 / (math.pi * 8000))
    assert r["phi"] == pytest.approx(1e5 * 500 / (G * r["J"]), rel=1e-14)
    t = run(shape="tube", D=60.0, wall=3.0, T=1e5)
    assert t["J"] == pytest.approx(shapes.tube(60, 3).J, rel=1e-12)
    assert t["J_bredt_thin"] / t["J"] == pytest.approx(1 / (1 + (3 / 57) ** 2), rel=1e-12)


def test_ellipse():
    r = run(shape="ellipse", a=20.0, b=10.0, T=1000.0)
    assert r["J"] == pytest.approx(math.pi * 8000 * 1000 / 500) and r["tau_max"] == pytest.approx(2000 / (math.pi * 20 * 100))


def test_open_thin_walled_channel():
    """Strips: sum L t^3 / 3, tau = T t / I_t."""
    strips = [{"length": 100.0, "t": 4.0}, {"length": 50.0, "t": 6.0}, {"length": 50.0, "t": 6.0}]
    r = run(shape="open", strips=strips, T=1e4)
    J = (100 * 64 + 2 * 50 * 216) / 3
    assert r["J"] == pytest.approx(J) and r["tau_max"] == pytest.approx(1e4 * 6 / J)
    assert "strip 1" in r["location"]


def test_closed_single_cell_box_and_section_module():
    """Box 100 x 50 (mid-line) with walls 4 / 2: I_t = 4 A^2 / int ds/t; RHS of the section module (Bredt with the corner term)."""
    walls = [{"length": 100.0, "t": 4.0}, {"length": 100.0, "t": 4.0}, {"length": 50.0, "t": 2.0}, {"length": 50.0, "t": 2.0}]
    r = run(shape="closed", cells=[5000.0], walls=walls, T=1e6, G=G)
    J = 4 * 5000 ** 2 / (2 * 100 / 4 + 2 * 50 / 2)
    assert r["J"] == pytest.approx(J, rel=1e-12)
    assert r["q"][0] == pytest.approx(1e6 / (2 * 5000)) and r["tau_max"] == pytest.approx(1e6 / (2 * 5000 * 2))
    rhs = shapes.rhs(104.0, 4.0, 54.0, ro=0.0, ri=0.0)                       # square corners: same mid-line
    sq = run(shape="closed", cells=[100 * 50.0], walls=[{"length": 100.0, "t": 4.0}] * 2 + [{"length": 50.0, "t": 4.0}] * 2)
    assert sq["J"] == pytest.approx(rhs.J, rel=6e-3)          # shapes.rhs adds the open term t^3 h_p / 3 (0.48 %)


def test_closed_two_cells():
    """Two equal cells side by side: the middle web carries no flow, I_t = that of the outer box.
    Unequal cells (Megson, Aircraft Structures, multi-cell example type): the equations hold and T = sum 2 A q."""
    w = [{"length": 100.0, "t": 2.0, "left": 1}, {"length": 100.0, "t": 2.0, "left": 2}, {"length": 10.0, "t": 2.0, "left": 1, "right": 2}]
    r = run(shape="closed", cells=[1000.0, 1000.0], walls=w, T=1e5)
    assert r["J"] == pytest.approx(4 * 2000 ** 2 / 100, rel=1e-12) and r["tau_walls"][2] == pytest.approx(0, abs=1e-9)
    w2 = [{"length": 300.0, "t": 2.0, "left": 1}, {"length": 200.0, "t": 1.5, "left": 2}, {"length": 80.0, "t": 3.0, "left": 1, "right": 2}]
    r2 = run(shape="closed", cells=[20000.0, 8000.0], walls=w2, T=2e6)
    assert 2 * (20000 * r2["q"][0] + 8000 * r2["q"][1]) == pytest.approx(2e6, rel=1e-12)
    single = 4 * 28000 ** 2 / (300 / 2 + 200 / 1.5)
    assert r2["J"] > single                                   # the web adds stiffness
