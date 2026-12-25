"""helical_spring: helical rate, Bergstraesser factor, buckling, surge frequency, torsion spring, disc springs against the
table of CSN 02 6060 (Strojnicke tabulky, 6th ed., p. 637)."""
import math

import pytest

from feab.analytic import registry
from feab_machine import springs


def test_compression_rate_stress_and_surge():
    out = registry.calculate("helical_spring", {"type": "compression", "d": 4, "D": 32, "n": 8, "L0": 80, "s": 20,
                                                "G": 78500})
    r = out["results"]
    assert out["ok"] and r["R"] == pytest.approx(78500 * 4 ** 4 / (8 * 32 ** 3 * 8), rel=1e-12)
    assert r["k_bergstraesser"] == pytest.approx(8.5 / 7.25) and r["tau"] == pytest.approx(8 * r["F"] * 32 / (math.pi * 64))
    # EN 13906-1 steel shortcut f_e = 3.56e5 d / (n D^2) (G = 78.5 GPa, rho = 7.85 kg/dm^3)
    assert r["f_e"] == pytest.approx(3.56e5 * 4 / (8 * 32 ** 2), rel=1e-3)
    assert r["L_c"] == 40.0 and r["s_K"] is None


def test_buckling_limit_slenderness():
    """Radicand zero at L0 / D = pi / nu sqrt((1 - G/E) / (0.5 + G/E)) (5.16 for steel, both ends fixed)."""
    gE = 81500 / 206000
    lim = math.pi / 0.5 * math.sqrt((1 - gE) / (0.5 + gE))
    assert lim == pytest.approx(5.16, abs=0.01)
    assert springs.buckling_sk(0.99 * lim * 30, 30, 0.5, 81500, 206000) is None
    sk = springs.buckling_sk(1.01 * lim * 30, 30, 0.5, 81500, 206000)
    assert sk is not None and 0 < sk < 1.01 * lim * 30
    out = registry.calculate("helical_spring", {"type": "compression", "d": 2, "D": 30, "n": 20, "L0": 200, "s": 100})
    assert out["results"]["buckling"] == "buckles at s_K" and any("s_K" in w for w in out["warnings"])


@pytest.mark.parametrize("fields", [{"type": "compression", "d": 4, "D": 32, "n": 8}, {"type": "extension", "d": 2, "D": 16, "n": 20},
                                    {"type": "disc", "De": 40, "Di": 20.4, "t": 2.0, "h0": 0.9}])
def test_the_deflection_and_the_force_together_are_refused(fields):
    from feab.model.schema import SchemaError
    with pytest.raises(SchemaError, match="not both"):
        registry.calculate("helical_spring", {**fields, "s": 0.5, "F": 100.0})


def test_extension_and_torsion_spring():
    out = registry.calculate("helical_spring", {"type": "extension", "d": 2, "D": 16, "n": 20, "F0": 10, "F": 50})
    r = out["results"]
    assert out["ok"] and r["s"] == pytest.approx(40 / r["R"])
    out = registry.calculate("helical_spring", {"type": "torsion", "d": 2, "D": 16, "n": 6, "M": 500})
    r = out["results"]
    assert out["ok"] and r["R_M"] == pytest.approx(206000 * 16 / (64 * 16 * 6)) and r["q"] == pytest.approx(8.07 / 7.25)
    assert r["sigma"] == pytest.approx(32 * 500 / (math.pi * 8))


@pytest.mark.parametrize("t,h0,F_h,F_075,sigma", [(2.0, 1.1, 7399, 5812, 1678), (2.2, 0.9, 8058, 6201, 1420),
                                                   (1.0, 1.4, 1177, 1153, 1454)])
def test_disc_spring_against_csn_table(t, h0, F_h, F_075, sigma):
    """De 40 / Di 20.4 (CSN 02 6060 table, E = 210 GPa): F at s = h0 and s = 0.75 h0, sigma_max (point III) at s = h0."""
    a = registry.calculate("helical_spring", {"type": "disc", "De": 40, "Di": 20.4, "t": t, "h0": h0, "s": h0, "E": 210000})
    b = registry.calculate("helical_spring", {"type": "disc", "De": 40, "Di": 20.4, "t": t, "h0": h0, "s": 0.75 * h0, "E": 210000})
    assert a["ok"] and b["ok"]
    assert a["results"]["F_flat"] == pytest.approx(F_h, rel=1e-3) and b["results"]["F"] == pytest.approx(F_075, rel=1e-3)
    assert a["results"]["sigma_III"] == pytest.approx(sigma, rel=1e-3)
    c = registry.calculate("helical_spring", {"type": "disc", "De": 40, "Di": 20.4, "t": t, "h0": h0, "F": F_075, "E": 210000})
    assert c["results"]["F"] == pytest.approx(F_075, rel=1e-9)        # inverse: s from F (flat characteristic near h0/t = 1.4)
    assert c["results"]["s"] == pytest.approx(0.75 * h0, rel=2e-2)


def test_compression_solid_length_stress_is_uncorrected():
    """EN 13906-1: the static check at the solid length uses tau_c = 8 F_c D / (pi d^3) without the stress factor;
    tau_kc = k tau_c is for fatigue."""
    r = registry.calculate("helical_spring", {"type": "compression", "d": 4, "D": 32, "n": 8, "L0": 80, "G": 78500})["results"]
    tau_c = 8 * r["F_c"] * 32 / (math.pi * 4 ** 3)
    assert r["tau_c"] == pytest.approx(tau_c, rel=1e-12)
    assert r["tau_kc"] == pytest.approx(r["k_bergstraesser"] * tau_c, rel=1e-12)


def _disc_F(s, t, h0, De=40.0, Di=20.4, E=210000.0, mu=0.3):
    """Almen-Laszlo written out independently of the module."""
    dl = De / Di
    K1 = ((dl - 1) / dl) ** 2 / ((dl + 1) / (dl - 1) - 2 / math.log(dl)) / math.pi
    return 4 * E / (1 - mu * mu) * t ** 4 / (K1 * De * De) * (s / t) * ((h0 / t - s / t) * (h0 / t - s / (2 * t)) + 1)


def test_disc_spring_with_a_falling_characteristic():
    """h0 / t = 2: F(s) rises to a maximum near s = 1.18 mm and falls to F(h0). A force between F(h0) and the maximum
    has two deflections: the first (rising branch) is used and the second is listed. A force above the maximum is
    refused (the old bisection returned a point near the maximum)."""
    base = {"type": "disc", "De": 40, "Di": 20.4, "t": 1, "h0": 2, "E": 210000}
    F = 1800.0
    r = registry.calculate("helical_spring", {**base, "F": F})
    s = r["results"]["s"]
    assert _disc_F(s, 1, 2) == pytest.approx(F, rel=1e-9) and s < 1.18
    other = r["results"]["s_other_roots"]
    assert len(other) == 1 and other[0] > 1.18 and _disc_F(other[0], 1, 2) == pytest.approx(F, rel=1e-9)
    assert any("more than one deflection" in w for w in r["warnings"])
    Fmax = max(_disc_F(2 * i / 4000, 1, 2) for i in range(4001))
    for F in (1.01 * Fmax, 8248.0):
        with pytest.raises(Exception, match="above the largest force"):
            registry.calculate("helical_spring", {**base, "F": F})
