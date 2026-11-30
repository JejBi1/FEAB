"""hertz_contact: circular, elliptical and line contact against closed forms and textbook constants."""
import math

import pytest

from feab.analytic import contact, registry

STEEL = {"E1": 210000.0, "nu1": 0.3}


def test_sphere_on_plane():
    """R = 10, F = 1000 N, steel: a = (3 F R / 4 E*)^(1/3); tau_max = 0.31 p0 at z = 0.48 a (Johnson, nu = 0.3)."""
    out = registry.calculate("hertz_contact", {"case": "sphere_plane", "F": 1000, "R1": 10, **STEEL})
    r = out["results"]
    Es = 210000 / (2 * (1 - 0.09))
    a = (3 * 1000 * 10 / (4 * Es)) ** (1 / 3)
    assert out["ok"] and r["a"] == pytest.approx(a, rel=1e-12) and r["delta"] == pytest.approx(a * a / 10, rel=1e-12)
    assert r["p_max"] == pytest.approx(1.5 * 1000 / (math.pi * a * a), rel=1e-12)
    assert r["tau_max"] / r["p_max"] == pytest.approx(0.31, abs=0.002)
    assert r["z_tau_max"] / a == pytest.approx(0.48, abs=0.005)


def test_plane_is_the_limit_of_a_large_sphere():
    a = registry.calculate("hertz_contact", {"case": "sphere_sphere", "F": 500, "R1": 8, "R2": 1e9, **STEEL})["results"]
    b = registry.calculate("hertz_contact", {"case": "sphere_plane", "F": 500, "R1": 8, **STEEL})["results"]
    assert a["a"] == pytest.approx(b["a"], rel=1e-8) and a["delta"] == pytest.approx(b["delta"], rel=1e-8)


def test_elliptical_against_hamrock_brewe_and_force_law():
    """Ellipticity a/b against Hamrock & Brewe (1983) k = 1.0339 (R_y/R_x)^0.636 (approximation, 1 %); delta ~ F^(2/3)."""
    out = registry.calculate("hertz_contact", {"case": "general", "F": 1000, "R1x": 40, "R1y": 10, **STEEL})
    r = out["results"]
    assert out["ok"] and r["a"] / r["b"] == pytest.approx(1.0339 * 4 ** 0.636, rel=0.01)
    A, B = contact.relative_curvatures(40, 10, None, None)
    r2 = contact.point_contact(8000, A, B, r["E_star"])
    assert r2["delta"] / r["delta"] == pytest.approx(4.0, rel=1e-9)
    # equal crossed cylinders = sphere of the same radius on a plane
    c = registry.calculate("hertz_contact", {"case": "cylinders_crossed", "F": 1000, "R1": 10, "R2": 10, **STEEL})["results"]
    s = registry.calculate("hertz_contact", {"case": "sphere_plane", "F": 1000, "R1": 10, **STEEL})["results"]
    assert c["a"] == pytest.approx(s["a"], rel=1e-9)


def test_ball_in_groove_is_larger_than_on_a_plane():
    g = registry.calculate("hertz_contact", {"case": "sphere_groove", "F": 1000, "R1": 5, "R2": 5.2, **STEEL})
    p = registry.calculate("hertz_contact", {"case": "sphere_plane", "F": 1000, "R1": 5, **STEEL})
    assert g["ok"] and g["results"]["p_max"] < p["results"]["p_max"] and g["results"]["a"] > g["results"]["b"]


def test_parallel_cylinders():
    """b = sqrt(4 F' R / (pi E*)), p0 = 2 F' / (pi b); tau_max = 0.300 p0 at z = 0.786 b (Johnson sec. 4.2)."""
    out = registry.calculate("hertz_contact", {"case": "cylinders_parallel", "F": 2000, "R1": 10, "R2": 20, "L": 20, **STEEL})
    r = out["results"]
    R = 1 / (1 / 10 + 1 / 20)
    b = math.sqrt(4 * 100 * R / (math.pi * r["E_star"]))
    assert out["ok"] and r["b"] == pytest.approx(b, rel=1e-12) and r["p_max"] == pytest.approx(200 / (math.pi * b))
    assert r["tau_max"] / r["p_max"] == pytest.approx(0.300, abs=0.001) and r["z_tau_max"] / b == pytest.approx(0.786, abs=0.002)


def test_nearly_circular_contact():
    """B/A = 1.0001: reference k from a direct root solve of (E/k^2 - K)/(K - E) = B/A with scipy's complete elliptic
    integrals (at m ~ 1e-4 their cancellation error is ~1e-12); B/A = 1 + 1e-7 against the small-m series
    B/A - 1 = 3 m / 4 + O(m^2). The contact must approach the circular one continuously."""
    from scipy.optimize import brentq
    from scipy.special import ellipe, ellipk

    def ratio(m):
        return (ellipe(m) / (1 - m) - ellipk(m)) / (ellipk(m) - ellipe(m))
    m_ref = brentq(lambda m: ratio(m) - 1.0001, 1e-6, 1e-2, xtol=1e-18, rtol=1e-15)
    A = 0.01
    r = contact.point_contact(1000.0, A, 1.0001 * A, 1.15e5)
    assert r["k"] == pytest.approx(math.sqrt(1 - m_ref), rel=1e-9) and r["k"] == pytest.approx(0.99993, abs=1e-5)
    r = contact.point_contact(1000.0, A, (1 + 1e-7) * A, 1.15e5)
    assert r["k"] == pytest.approx(math.sqrt(1 - 1e-7 / 0.75), rel=1e-12)
    c = contact.point_contact(1000.0, A, A, 1.15e5)
    assert r["a"] == pytest.approx(c["a"], rel=1e-6) and r["p_max"] == pytest.approx(c["p_max"], rel=1e-6)
