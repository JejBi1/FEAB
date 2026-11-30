"""Plate calculator against textbook values: circular plates (Timoshenko & Woinowsky-Krieger ch. 3), annular plates (limit
and reciprocity), rectangular plates (Navier series against table 8, clamped Ritz against Taylor & Govindjee and table 35),
natural frequencies (Leissa)."""
import math

import pytest

from feab.analytic import plates, registry
from feab.model import SchemaError

E, NU, T = 210000.0, 0.3, 5.0
D = E * T ** 3 / (12 * (1 - NU ** 2))


def calc(**f):
    r = registry.calculate("plate", {"t": T, "E": E, **f})
    assert r["ok"], [c for c in r["self_check"] if not c["ok"]]
    return r["results"]


def test_circular_uniform_pressure():
    """Clamped: w = q a^4 / (64 D), sigma at the edge = 3 q a^2 / (4 t^2). Simply supported: w = (5 + nu) q a^4 /
    (64 (1 + nu) D), sigma at the centre = 3 (3 + nu) q a^2 / (8 t^2)."""
    a, q = 100.0, 0.1
    c = calc(a=a, q=q, edge="clamped")
    assert c["w_max"] == pytest.approx(q * a ** 4 / (64 * D), rel=1e-12)
    assert c["sigma_max"] == pytest.approx(-3 * q * a ** 2 / (4 * T ** 2), rel=1e-12) and c["r_sigma_max"] == a
    assert c["reactions"]["outer"]["R_per_length"] == pytest.approx(q * a / 2, rel=1e-12)
    s = calc(a=a, q=q, edge="simply_supported")
    assert s["w_max"] == pytest.approx((5 + NU) * q * a ** 4 / (64 * (1 + NU) * D), rel=1e-12)
    assert s["sigma_max"] == pytest.approx(3 * (3 + NU) * q * a ** 2 / (8 * T ** 2), rel=1e-12) and s["r_sigma_max"] == 0.0


def test_circular_central_force():
    """Point force: clamped w = P a^2 / (16 pi D); a load on a circle of radius c >= 0.5 t, simply supported:
    M(0) = P / (4 pi) [(1 + nu) ln(a / c) + 1 - (1 - nu) c^2 / (4 a^2)],
    w(0) = P / (16 pi D) [(3 + nu) / (1 + nu) a^2 - (7 + 3 nu) / (4 (1 + nu)) c^2 + c^2 ln(c / a)] (Timoshenko & W.-K. section 19)."""
    a, P = 100.0, 1000.0
    c = calc(a=a, P=P, edge="clamped")
    assert c["w_max"] == pytest.approx(P * a ** 2 / (16 * math.pi * D), rel=1e-6)
    r_eq = math.sqrt(T ** 2) - 0.675 * T                                      # Roark: r'_o for r_o = 0
    assert c["equivalent_radius"] == pytest.approx(r_eq)
    assert c["sigma_max"] == pytest.approx(6 / T ** 2 * P / (4 * math.pi) * ((1 + NU) * math.log(a / r_eq)), rel=1e-3)
    cc = 10.0
    s = calc(a=a, P=P, load_radius=cc, edge="simply_supported")
    M0 = P / (4 * math.pi) * ((1 + NU) * math.log(a / cc) + 1 - (1 - NU) * cc ** 2 / (4 * a ** 2))
    assert s["sigma_max"] == pytest.approx(6 * M0 / T ** 2, rel=1e-12)
    w0 = P / (16 * math.pi * D) * ((3 + NU) / (1 + NU) * a ** 2 - (7 + 3 * NU) / (4 * (1 + NU)) * cc ** 2 + cc ** 2 * math.log(cc / a))
    assert s["w_max"] == pytest.approx(w0, rel=1e-12)


def test_annular_plate_small_hole_limit():
    """A free hole of radius 1e-3 a in a simply supported plate: the deflection is that of the solid plate and the hoop
    stress at the hole is twice the centre stress of the solid plate (Timoshenko & W.-K. section 18)."""
    a, q = 100.0, 0.1
    s = calc(a=a, q=q, edge="simply_supported")
    h = calc(a=a, r_i=1e-3 * a, q=q, edge="simply_supported", inner_edge="free")
    assert h["w_max"] == pytest.approx(s["w_max"], rel=1e-4)
    assert h["sigma_max"] == pytest.approx(2 * s["sigma_max"], rel=1e-4) and h["sigma_max_component"] == "tangential"


def test_annular_plate_reciprocity_and_equilibrium():
    """Maxwell-Betti: w(r1) from a ring force at r2 equals w(r2) from the same ring force at r1."""
    kw = dict(a=100.0, t=T, E=E, nu=NU, r_i=30.0, outer="clamped", inner="guided")
    p1 = plates.CircularPlate(**kw, rings=[(50.0, 1000.0)])
    p2 = plates.CircularPlate(**kw, rings=[(80.0, 1000.0)])
    assert p1.at(80.0)["w"] == pytest.approx(p2.at(50.0)["w"], rel=1e-10)
    r = calc(a=100, r_i=30, rings=[{"radius": 30, "F": 1000}], edge="simply_supported", inner_edge="free")
    assert r["reactions"]["outer"]["R"] == pytest.approx(1000.0, rel=1e-12)
    with pytest.raises(SchemaError):
        registry.calculate("plate", {"t": T, "E": E, "a": 100, "r_i": 30, "q": 0.1, "edge": "free", "inner_edge": "free"})


@pytest.mark.parametrize("ratio,alpha,beta", [(1.0, 0.00406, 0.0479), (1.5, 0.00772, 0.0812), (2.0, 0.01013, 0.1017)])
def test_rectangle_simply_supported_navier_vs_table(ratio, alpha, beta):
    """Timoshenko & W.-K. table 8 (nu = 0.3): w_max = alpha q a^4 / D, M_x,max = beta q a^2 (a = the shorter side)."""
    a, q = 200.0, 0.01
    r = calc(shape="rectangular", a=a, b=a * ratio, q=q, edge="simply_supported")
    assert r["w_max"] == pytest.approx(alpha * q * a ** 4 / D, rel=2e-3)
    assert r["M_x_max"] == pytest.approx(beta * q * a ** 2, rel=2e-3)
    assert r["sigma_max"] == pytest.approx(6 * r["M_x_max"] / T ** 2, rel=1e-12)


def test_rectangle_simply_supported_square_reactions_and_patch():
    """Square: edge reaction at the middle 0.420 q a, corner force 0.065 q a^2 (table 8); a patch equals the point force
    in w far from it; the force balance holds."""
    a, q = 200.0, 0.01
    r = calc(shape="rectangular", a=a, b=a, q=q, edge="simply_supported")
    assert r["edge_reaction_mid"]["x=0"] == pytest.approx(0.420 * q * a, rel=3e-3)
    assert r["corner_forces"]["(a,b)"] == pytest.approx(0.065 * q * a ** 2, rel=1e-2)
    pt = calc(shape="rectangular", a=a, b=300, P=1000, x0=60, y0=100, edge="simply_supported")
    pa = calc(shape="rectangular", a=a, b=300, P=1000, x0=60, y0=100, u=2, v=2, edge="simply_supported")
    assert pt["sigma_max"] is None and pa["sigma_max"] > 0
    assert pa["w_max"] == pytest.approx(pt["w_max"], rel=2e-3)


@pytest.mark.parametrize("ratio,w_t,me_t,mc_t,tol", [(1.0, 0.00126532, -0.0513338, 0.0229051, 1e-3),
                                                    (1.5, 0.00220, -0.0757, 0.0368, 5e-3), (2.0, 0.00254, -0.0829, 0.0412, 5e-3)])
def test_rectangle_clamped_ritz(ratio, w_t, me_t, mc_t, tol):
    """Square: Taylor & Govindjee 2004; b/a = 1.5, 2: Timoshenko & W.-K. table 35 (3 digits)."""
    a, q = 200.0, 0.01
    r = calc(shape="rectangular", a=a, b=a * ratio, q=q, edge="clamped")
    assert r["w_max"] == pytest.approx(w_t * q * a ** 4 / D, rel=tol)
    assert r["M_x_edge_mid"] == pytest.approx(me_t * q * a ** 2, rel=tol)
    assert r["M_x_centre"] == pytest.approx(mc_t * q * a ** 2, rel=tol)


def test_natural_frequencies():
    """Leissa (NASA SP-160): circular clamped lambda^2 = 10.2158, simply supported (nu = 0.3) 4.935; square clamped 35.99;
    simply supported rectangle exact pi^2 (1 + (a / b)^2)."""
    rho = 7.85e-9
    c = calc(a=100, q=0.0, edge="clamped", rho=rho)
    assert c["lambda2"] == pytest.approx(10.2158, rel=2e-5)
    assert c["f1"] == pytest.approx(10.2158 / (2 * math.pi * 100 ** 2) * math.sqrt(D / (rho * T)), rel=2e-5)
    assert calc(a=100, edge="simply_supported", rho=rho)["lambda2"] == pytest.approx(4.935, rel=2e-4)
    assert calc(shape="rectangular", a=200, b=200, q=0.01, edge="clamped", rho=rho)["lambda2"] == pytest.approx(35.99, rel=1e-3)
    ss = calc(shape="rectangular", a=200, b=300, q=0.01, edge="simply_supported", rho=rho)
    assert ss["f1"] == pytest.approx(math.pi / 2 * (1 / 200 ** 2 + 1 / 300 ** 2) * math.sqrt(D / (rho * T)), rel=1e-12)


def test_warnings_and_refusals():
    r = registry.calculate("plate", {"t": 1.0, "E": E, "a": 100, "q": 1.0, "edge": "simply_supported"})
    assert any("membrane" in w for w in r["warnings"])
    with pytest.raises(SchemaError):
        registry.calculate("plate", {"t": T, "E": E, "a": 100, "shape": "rectangular"})
    with pytest.raises(SchemaError):
        registry.calculate("plate", {"t": T, "E": E, "a": 100, "b": 100, "shape": "rectangular", "edge": "free", "q": 1})
