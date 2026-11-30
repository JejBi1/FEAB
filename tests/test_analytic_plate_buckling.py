"""Calculator plate_buckling against textbook buckling coefficients (Timoshenko & Gere, EN 1993-1-5)."""
import math

import pytest

from feab.analytic import plate_buckling as pb
from feab.analytic.registry import calculate
from feab.model.schema import SchemaError

E, NU, T = 70000.0, 0.3, 2.0


def run(**f):
    out = calculate("plate_buckling", {"E": E, "t": T, **f})
    assert out["ok"], [c for c in out["self_check"] if not c["ok"]]
    return out["results"]


def test_square_simply_supported_compression_k_4():
    r = run(a=500, b=500, sigma_x=1.0)
    assert r["k_x"] == pytest.approx(4.0, abs=1e-14)
    se = math.pi ** 2 * E / (12 * (1 - NU ** 2)) * (T / 500) ** 2
    assert r["sigma_cr_x"] == pytest.approx(4 * se, rel=1e-14) and r["lambda_cr"] == pytest.approx(4 * se, rel=1e-12)


@pytest.mark.parametrize("ratio, k, m", [(math.sqrt(2), 4.5, 1), (math.sqrt(6), 4.0 + 1 / 6, 2), (0.5, 6.25, 1), (3.0, 4.0, 3)])
def test_bryan_coefficients(ratio, k, m):
    """k = (m/r + r/m)^2: r = sqrt(2) -> 4.5 (m = 1 and 2 equal), r = sqrt(6) -> 4.1667, r = 0.5 -> 6.25 (Timoshenko & Gere 9.2)."""
    kk, mm = pb.k_ss_uniaxial(ratio)
    assert kk == pytest.approx(k, rel=1e-12) and (mm == m or ratio == math.sqrt(2))


def test_biaxial_square_equal_stress_k_2():
    r = run(a=400, b=400, sigma_x=1.0, sigma_y=1.0)
    assert r["lambda_cr"] * 1.0 / pb.sigma_e(E, T, 400, NU) == pytest.approx(2.0, rel=1e-12)


def test_shear_coefficients():
    r = run(a=500, b=500, tau=1.0)
    assert r["k_s"] == pytest.approx(9.34) and r["tau_cr"] == pytest.approx(9.34 * pb.sigma_e(E, T, 500, NU), rel=1e-14)
    assert run(a=200, b=1000, tau=1.0)["k_s"] == pytest.approx(5.34 + 4 * 0.04)      # shorter side is the reference
    assert run(a=500, b=500, tau=1.0, edges="clamped")["k_s"] == pytest.approx(8.98 + 5.6)


@pytest.mark.parametrize("psi, k", [(1.0, 4.0), (0.0, 7.81), (-1.0, 23.9), (0.5, 8.2 / 1.55), (-2.0, 5.98 * 9)])
def test_stress_ratio_en_1993_1_5(psi, k):
    assert pb.k_ss_psi(psi) == pytest.approx(k, rel=1e-12)
    if psi != 1:
        assert run(a=2000, b=500, sigma_x=1.0, psi=psi)["k_x"] == pytest.approx(k, rel=1e-12)


def test_interaction_compression_and_shear():
    """R_n = R_s = 0.5: lambda 0.5 + lambda^2 0.25 = 1 -> lambda = sqrt(5) - 1 = 1.2361."""
    se = pb.sigma_e(E, T, 500, NU)
    r = run(a=500, b=500, sigma_x=0.5 * 4 * se, tau=0.5 * 9.34 * se, factor_of_safety=1.25)
    assert r["R_n"] == pytest.approx(0.5) and r["R_s"] == pytest.approx(0.5)
    assert r["lambda_cr"] == pytest.approx(math.sqrt(5) - 1, rel=1e-12)
    assert r["MS"] == pytest.approx((math.sqrt(5) - 1) / 1.25 - 1, rel=1e-12)


def test_other_edges_and_errors():
    assert run(a=1000, b=200, sigma_x=1.0, edges="clamped")["k_x"] == 6.97
    assert run(a=1000, b=200, sigma_x=1.0, edges="ss_free")["k_x"] == pytest.approx(0.425 + 0.04)
    assert run(a=1000, b=200, sigma_x=1.0, edges="clamped_free")["k_x"] == 1.277
    with pytest.raises(SchemaError, match="sigma_y"):
        calculate("plate_buckling", {"E": E, "t": T, "a": 1, "b": 1, "sigma_y": 1.0, "edges": "clamped"})
    with pytest.raises(SchemaError, match="shear"):
        calculate("plate_buckling", {"E": E, "t": T, "a": 1, "b": 1, "tau": 1.0, "edges": "ss_free"})


def test_plasticity_reduction():
    """Stocky plate: elastic sigma_cr far above sigma_02 is reduced; the result satisfies sigma = eta(sigma) sigma_el."""
    r = run(a=100, b=50, t=4.0, sigma_x=100.0, sigma_02=250.0, n_ro=15.0)
    s_el, s = r["lambda_el"] * 100, r["lambda_cr"] * 100
    assert s_el > 1000 and 250 < s < 300 and r["eta"] < 0.3
    Es, Et = pb.ramberg_osgood(s, E, 250.0, 15.0)
    assert s == pytest.approx(pb.eta_plate_compression(Es, Et, E) * s_el, rel=1e-10)
    # slender plate: eta = 1 to round-off
    assert run(a=1000, b=500, sigma_x=1.0, sigma_02=250.0, n_ro=15.0)["eta"] == pytest.approx(1.0, abs=1e-9)
