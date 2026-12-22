"""Fatigue life calculator (modules/feab-fatigue/feab_fatigue/fatigue_life.py).

Sources: ASTM E1049-85 (reapproved 2017), 5.4.4 and figure 6 (rainflow example -2, 1, -3, 5, -1, 3, -4, 4, -2: ranges
3 (0.5), 4 (1.5), 6 (0.5), 8 (1.0), 9 (0.5) cycles); Haibach, Betriebsfestigkeit, 3rd ed. 2006, 6.2 (Miner original,
elementary, modified k2 = 2k - 1); FKM guideline, 7th ed. 2020, 4.4.2.3 (mean stress sensitivity M = 0.35e-3 Rm - 0.1 and
the four regimes of the Haigh diagram); Shigley's Mechanical Engineering Design, 10th ed., 6.12 and table 6-5 (Goodman,
Gerber, Soderberg; reliability factors). Damage, life and safety are recomputed by hand from these definitions.
"""
import math

import numpy as np
import pytest
from scipy.stats import norm

import feab_fatigue.fatigue_life as fat  # noqa: F401  (registers the calculator)
from feab.analytic.registry import calculate
from feab.model.schema import SchemaError


def run(**f):
    out = calculate("fatigue_life", {"Rm": 600.0, **f})
    assert out["ok"], out["self_check"]
    return out


def test_rainflow_astm_e1049_example():
    rf = fat.rainflow([-2, 1, -3, 5, -1, 3, -4, 4, -2])
    got = {}
    for rng, _, c in rf:
        got[rng] = got.get(rng, 0) + c
    assert got == {3: 0.5, 4: 1.5, 6: 0.5, 8: 1.0, 9: 0.5}
    closed = fat.rainflow([-2, 1, -3, 5, -1, 3, -4, 4, -2], close=True)
    assert closed[:, 0].max() == 9 and closed[:, 2].sum() == pytest.approx(4.0)   # 4 closed cycles of the block


def test_constant_amplitude_miner_rules():
    SD = 0.45 * 600                                     # sigma_W estimate, no reduction
    for miner, k2 in (("elementary", 5.0), ("haibach", 9.0)):
        r = run(sigma_a=200.0, cycles=1e5, mean_stress="none", miner=miner)["results"]
        N = 1e6 * (SD / 200.0) ** k2                    # below the knee
        assert r["D"] == pytest.approx(1e5 / N, rel=1e-12) and r["life_cycles"] == pytest.approx(N, rel=1e-12)
    r = run(sigma_a=200.0, cycles=1e5, mean_stress="none", miner="original")["results"]
    assert r["D"] == 0 and math.isinf(r["life_cycles"])
    assert r["safety"] == pytest.approx(SD / 200 * 10 ** 0.2, rel=1e-9)   # j sa reaches N = 1e5 on the k = 5 branch
    r = run(sigma_a=400.0, cycles=1e4, mean_stress="none")["results"]   # above the knee: N = N_D (S_D / S)^k
    N = 1e6 * (SD / 400) ** 5
    assert r["D"] == pytest.approx(1e4 / N, rel=1e-12)
    assert r["safety"] == pytest.approx((N / 1e4) ** 0.2, rel=1e-9)       # one slope: j = (N / n)^(1/k)


def test_mean_stress_criteria():
    sa, sm = 150.0, 100.0
    M = 0.35e-3 * 600 - 0.1
    ref = {"goodman": sa / (1 - sm / 600), "gerber": sa / (1 - (sm / 600) ** 2), "soderberg": sa / (1 - sm / 400),
           "swt": math.sqrt((sa + sm) * sa), "fkm": sa + M * sm, "none": sa}
    for crit, sar in ref.items():
        r = run(sigma_a=sa, sigma_m=sm, mean_stress=crit, Re=400.0)["results"]
        assert r["bins"]["S_ar"][0] == pytest.approx(sar, rel=1e-12), crit
    fkm = fat.FatigueLifeCalc(Rm=600.0, mean_stress="fkm")
    s = fkm._equivalent(np.array([100.0, 100.0, 100.0]), np.array([-150.0, 200.0, 400.0]), 270.0)
    assert s == pytest.approx([100 * (1 - M), (1 + M) * (100 + M / 3 * 200) / (1 + M / 3), 100 * (1 + M) ** 2 / (1 + M / 3)])
    assert run(sigma_a=sa, sigma_m=-100.0, mean_stress="goodman")["results"]["bins"]["S_ar"][0] == sa   # no compressive benefit


def test_spectrum_factors_and_curves():
    spec = [{"amplitude": 250.0, "mean": 50.0, "cycles": 1e3}, {"amplitude": 150.0, "mean": 50.0, "cycles": 1e5}]
    out = run(load="spectrum", spectrum=spec, repetitions=10.0, K_f=1.5, C_surface=0.9, reliability=99.0)
    r = out["results"]
    SD = 270 * 0.9 * 0.814 / 1.5
    assert r["S_D"] == pytest.approx(SD, rel=1e-12)
    sar = np.array([250.0, 150.0]) / (1 - 50 / 600)
    N = 1e6 * (SD / sar) ** np.where(sar >= SD, 5.0, 9.0)
    D1 = float(np.sum(np.array([1e3, 1e5]) / N))
    assert r["D_repetition"] == pytest.approx(D1, rel=1e-12) and r["D"] == pytest.approx(10 * D1, rel=1e-12)
    assert r["life_repetitions"] == pytest.approx(1 / D1, rel=1e-12)
    assert len(r["haigh"]["x"]) == len(r["haigh"]["S_a"]) and len(r["sn_curve"]["x"]) == len(r["sn_curve"]["S_a"])
    assert {c["key"] for c in out["checks"]} == {"damage", "safety"}
    assert run(sigma_a=100.0, K_total=2.0)["results"]["S_D"] == pytest.approx(135.0)


def test_history_input():
    r = run(load="history", history=[0, 300, -100, 200, -300, 0], closed_block=False, mean_stress="none")["results"]
    assert sorted(r["rainflow"]["range"]) == sorted(fat.rainflow([0, 300, -100, 200, -300, 0])[:, 0].tolist())
    assert r["bins"]["S_a"] == pytest.approx([x / 2 for x in r["rainflow"]["range"]])


@pytest.mark.parametrize("f, msg", [({}, "sigma_a"), ({"load": "spectrum"}, "spectrum"), ({"load": "history", "history": [1.0]}, "history"),
                                    ({"sigma_a": 100.0, "mean_stress": "soderberg"}, "Re"),
                                    ({"sigma_a": 100.0, "miner": "custom"}, "k2"), ({"sigma_a": 100.0, "reliability": 80.0}, "not one of")])
def test_refusals(f, msg):
    with pytest.raises(SchemaError, match=msg):
        calculate("fatigue_life", {"Rm": 600.0, **f})


def test_the_fkm_constants_follow_the_material_group():
    """Wrought aluminium Rm 310: M = 0.31 - 0.04 = 0.27 (the constants of steel gave 0.0085), sigma_W = 0.30 Rm."""
    r = run(Rm=310.0, group="wrought aluminium", sigma_a=50.0, sigma_m=40.0, mean_stress="fkm")["results"]
    assert r["bins"]["S_ar"][0] == pytest.approx(50.0 + 0.27 * 40.0, rel=1e-12) and r["sigma_W"] == pytest.approx(93.0)
    low = fat.FatigueLifeCalc(Rm=200.0, mean_stress="fkm")                            # steel below Rm 286 MPa: never negative
    assert low._M() == 0.0
    assert run(Rm=310.0, group="wrought aluminium", f_W=0.4, sigma_a=50.0)["results"]["sigma_W"] == pytest.approx(124.0)


def test_reliability_factors_of_shigley_table_6_5():
    """Shigley (10th ed.) table 6-5 is k_e = 1 - 0.08 z_a with the standard normal variate z_a of the reliability."""
    for R, ke in fat.RELIABILITY.items():
        assert ke == pytest.approx(1 - 0.08 * (norm.ppf(R / 100) if R > 50 else 0.0), abs=5.1e-4), R
