"""Strain-life (epsilon-N): Coffin-Manson-Basquin inverted exactly, Neuber and Glinka against closed forms and an
independent root finder, SWT at R = -1 = Morrow at zero mean, Morrow at R = 0 by hand, the uniform material law
estimate, and the FE path through the session."""
import math

import numpy as np
import pytest
from scipy.optimize import brentq

from feab.analyses import _en
from feab.kernel import strain_life as enk
from tests.test_fatigue import channel, fatigue, tension_session

E = 210000.0
SF, B, EF, C = 1000.0, -0.1, 0.5, -0.6
NP = B / C                                                   # compatible cyclic curve
KP = SF / EF ** NP
EN = {"en_sigma_f": SF, "en_b": B, "en_eps_f": EF, "en_c": C}


def cmb(rev):
    return SF / E * rev ** B + EF * rev ** C


def ro(s, K=KP, n=NP):
    return s / E + (s / K) ** (1 / n)


def test_life_equation_inverted_exactly():
    for rev in (10.0, 1e3, 1e5, 1e7, 1e9):
        ea = cmb(rev)
        assert enk.reversals_to_failure(ea, 0.0, 1.0, E, SF, B, EF, C, enk.EN_NONE) == pytest.approx(rev, rel=1e-10)
        sm = 150.0                                           # Morrow: the elastic term with (sigma'_f - sigma_m)
        ea_m = (SF - sm) / E * rev ** B + EF * rev ** C
        assert enk.reversals_to_failure(ea_m, sm, 1.0, E, SF, B, EF, C, enk.EN_MORROW) == pytest.approx(rev, rel=1e-10)
        smax = 400.0                                         # SWT
        p = (SF * SF / E * rev ** (2 * B) + SF * EF * rev ** (B + C)) / smax
        assert enk.reversals_to_failure(p, 0.0, smax, E, SF, B, EF, C, enk.EN_SWT) == pytest.approx(rev, rel=1e-10)
    assert enk.reversals_to_failure(0.0, 0.0, 1.0, E, SF, B, EF, C, enk.EN_NONE) == math.inf
    assert enk.reversals_to_failure(1e-3, 0.0, -10.0, E, SF, B, EF, C, enk.EN_SWT) == math.inf   # sigma_max <= 0
    assert enk.reversals_to_failure(1.0, 0.0, 1.0, E, SF, B, EF, C, enk.EN_NONE) == 1.0          # beyond one reversal


def test_neuber_and_glinka():
    """n' = 1: Neuber and Glinka have the closed form sigma = e / sqrt(1 + E / K'); n' = 0.15: the root of the equation
    by brentq; Glinka gives less local strain than Neuber; e in the elastic range stays e."""
    K1 = 50000.0
    for e in (100.0, 500.0, 1500.0):
        exact = e / math.sqrt(1 + E / K1)
        for notch in (enk.NOTCH_NEUBER, enk.NOTCH_GLINKA):
            assert enk.local_stress(e, E, K1, 1.0, notch) == pytest.approx(exact, rel=1e-13)
    K, n = 1200.0, 0.15
    for e in (200.0, 600.0, 1500.0, 4000.0):
        sN = brentq(lambda s: s * ro(s, K, n) - e * e / E, 1e-9, e, xtol=1e-14, rtol=1e-15)
        sG = brentq(lambda s: s * s / (2 * E) + s / (n + 1) * (s / K) ** (1 / n) - e * e / (2 * E), 1e-9, e,
                    xtol=1e-14, rtol=1e-15)
        assert enk.local_stress(e, E, K, n, enk.NOTCH_NEUBER) == pytest.approx(sN, rel=1e-12)
        assert enk.local_stress(e, E, K, n, enk.NOTCH_GLINKA) == pytest.approx(sG, rel=1e-12)
        assert ro(sG, K, n) < ro(sN, K, n)
    assert enk.local_stress(300.0, E, K, n, enk.NOTCH_NONE) == 300.0


def test_cycle_local_values():
    """Fully reversed: zero mean, sigma_max = the amplitude on the cyclic curve; pulsating 0 -> e (notch none):
    mean e / 2, strain amplitude from the curve at e / 2."""
    a = enk.local_stress(500.0, E, KP, NP, enk.NOTCH_NEUBER)
    ea, sm, smax = enk.cycle_local(500.0, -500.0, E, KP, NP, enk.NOTCH_NEUBER)
    assert sm == pytest.approx(0.0, abs=1e-9) and smax == pytest.approx(a, rel=1e-14) and ea == pytest.approx(ro(a), rel=1e-14)
    ea, sm, smax = enk.cycle_local(400.0, 0.0, E, KP, NP, enk.NOTCH_NONE)
    assert (sm, smax) == (200.0, 400.0) and ea == pytest.approx(ro(200.0), rel=1e-14)


def test_uniform_material_law_estimate():
    p = _en.en_of({"name": "St", "E": E, "Rm": 600.0}, "uniform_material_law")
    assert (p.sigma_f, p.b, p.eps_f, p.c, p.K, p.n) == pytest.approx((900.0, -0.087, 0.59, -0.58, 990.0, 0.15))
    assert "ESTIMATE" in p.source
    p = _en.en_of({"name": "St", "E": E, "Rm": 1200.0}, "uniform_material_law")
    assert p.eps_f == pytest.approx(0.59 * (1.375 - 125 * 1200 / E))
    p = _en.en_of({"name": "Al", "E": 70000.0, "Rm": 400.0}, "uniform_material_law")
    assert (p.sigma_f, p.b, p.eps_f, p.c, p.K, p.n) == pytest.approx((668.0, -0.095, 0.35, -0.69, 644.0, 0.11))
    p = _en.en_of({"name": "x", "E": E, **EN})
    assert (p.n, p.K) == pytest.approx((NP, KP)) and "compatibility" in p.source
    with pytest.raises(_en.ENError, match="no strain-life parameters"):
        _en.en_of({"name": "x", "E": E, "Rm": 600.0})
    with pytest.raises(_en.ENError, match="en_b < 0"):
        _en.en_of({"name": "x", "E": E, "en_sigma_f": 900.0})


# ------------------------------------------------------------------------------------------------ FE path

def en_session(tmp_path, **material):
    return tension_session(tmp_path, **{**EN, **material})


def test_fe_life_from_the_inverted_equation(tmp_path):
    """Uniform sigma_zz, notch none: choose 2N = 1e5, the strain amplitude from CMB, the stress amplitude from the
    cyclic curve (brentq); a +-1 history on a case scaled to that stress gives the life 5e4 cycles at every node."""
    rev = 1e5
    sa = brentq(lambda s: ro(s) - cmb(rev), 1.0, 5000.0, xtol=1e-13, rtol=1e-15)
    s = en_session(tmp_path)
    fatigue(s, "F", life_model="strain_life", notch="none", en_mean_stress="none", blocks=1e3)
    channel(s, "F", "CA", "Z", [[0, -sa / 100.0], [1, sa / 100.0]])
    out = s.run("solve", analysis="F")
    r = s.results("F")
    assert np.allclose(r.fields["life_blocks"][:, 0], rev / 2, rtol=1e-8)
    assert np.allclose(r.fields["strain_amplitude"][:, 0], cmb(rev), rtol=1e-8)
    assert out["info"]["en_parameters"]["Steel"]["sigma_f"] == SF and out["sn_curves"] is None
    # safety: the multiple of the elastic stress for 1e3 blocks = 2N = 2e3 reversals: sa' from the curve
    sa3 = brentq(lambda x: ro(x) - cmb(2e3), 1.0, 5000.0, xtol=1e-13, rtol=1e-15)
    assert np.allclose(r.fields["safety"][:, 0], sa3 / sa, rtol=1e-8)


def test_fe_swt_at_r_minus_one_equals_morrow_at_zero_mean(tmp_path):
    """Compatible K', n' (n' = b / c, K' = sigma'_f / eps'_f^n'): at R = -1 the local sigma_max = sigma'_f (2N)^b, so
    SWT = CMB = Morrow (zero mean), with Neuber and with Glinka."""
    s = en_session(tmp_path)
    for name, mean, notch in (("swt", "swt", "neuber"), ("mor", "morrow", "neuber"), ("swtg", "swt", "glinka"),
                              ("morg", "morrow", "glinka")):
        fatigue(s, name, life_model="strain_life", en_mean_stress=mean, notch=notch)
        channel(s, name, "CA", "Z", [[0, -6.0], [1, 6.0]])               # +-600 MPa elastic: plastic at the root
        s.run("solve", analysis=name)
    d = {n: s.results(n).fields["damage"][:, 0] for n in ("swt", "mor", "swtg", "morg")}
    assert d["swt"].min() > 0
    assert np.allclose(d["swt"], d["mor"], rtol=1e-9) and np.allclose(d["swtg"], d["morg"], rtol=1e-9)
    assert (d["swtg"] < d["swt"]).all()                                  # Glinka: less local strain


def test_fe_morrow_pulsating_by_hand(tmp_path):
    """0 -> 500 MPa, notch none: sigma_m = 250, eps_a = eps(250) of the cyclic curve; life by brentq of the Morrow
    equation; SWT with sigma_max = 500 by brentq; a closed repeated block of one pulse = one cycle."""
    s = en_session(tmp_path)
    for name, mean in (("mor", "morrow"), ("swt", "swt")):
        fatigue(s, name, life_model="strain_life", en_mean_stress=mean, notch="none")
        channel(s, name, "P", "Z", [[0, 0.0], [1, 5.0]])
        s.run("solve", analysis=name)
    ea = ro(250.0)
    rev_m = 10 ** brentq(lambda x: (SF - 250.0) / E * 10 ** (B * x) + EF * 10 ** (C * x) - ea, 0, 30, xtol=1e-14)
    rev_s = 10 ** brentq(lambda x: SF * SF / E * 10 ** (2 * B * x) + SF * EF * 10 ** ((B + C) * x) - 500.0 * ea, 0, 30,
                         xtol=1e-14)
    assert np.allclose(s.results("mor").fields["damage"][:, 0], 2 / rev_m, rtol=1e-9)
    assert np.allclose(s.results("swt").fields["damage"][:, 0], 2 / rev_s, rtol=1e-9)


def test_fe_strain_life_estimate_and_errors(tmp_path):
    s = tension_session(tmp_path)                                       # no en_* fields, Rm 400
    fatigue(s, "F", life_model="strain_life")
    channel(s, "F", "CA", "Z", [[0, -3.0], [1, 3.0]])
    with pytest.raises(Exception, match="no strain-life parameters"):
        s.run("solve", analysis="F")
    s.run("set_settings", analysis="F", en_estimate="uniform_material_law")
    out = s.run("solve", analysis="F")
    assert any("ESTIMATE" in w for w in out["info"]["warnings"])
    assert "ESTIMATE" in out["info"]["en_parameters"]["Steel"]["source"]
    assert out["cases"]["CA"]["max_damage"] > 0
