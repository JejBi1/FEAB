"""Margins of safety of the FE bolts in the form of ECSS-E-HB-32-23 (feab_space/bolt_margins.py, session command
`bolt_margins`) on the two plates of tests/test_bolt_assessment.py: M10 8.8, F_V 10 kN, F_A 4 kN, F_Q 500 N."""
import math

import pytest

from feab.analytic import fasteners as fs
from feab.app.session import Session
from tests.test_bolt_assessment import F_V, project
from tests.test_fe_bolt import two_plates


@pytest.fixture(scope="module")
def session(tmp_path_factory):
    s = Session(project(), workdir=tmp_path_factory.mktemp("margins"), in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 40, 40, 20]])
    m = two_plates()
    m.key = s._mesh_key()
    s._mesh = m
    return s


@pytest.fixture(scope="module")
def result(session):
    return session.run("assess_bolts", analysis="S")


def test_ecss_bolt_margins_by_hand(session, result):
    from feab_space.bolt_margins import BoltFactors, BoltMarginError, case_margins
    out = session.run("bolt_margins", analysis="S", scatter=0.2, F_Z=500.0, dF_th=300.0, mu=0.2, KM=1.1)
    b = out["bolts"]["M10"]
    fe = result["bolts"]["M10"]["cases"]["Tension"]["fe"]
    c = b["cases"]["Tension"]
    lo, hi = 0.8 * F_V - 500.0 - 300.0, 1.2 * F_V
    As = fs.thread(10.0).As
    assert c["F_V_min_N"] == pytest.approx(lo) and c["F_V_max_N"] == pytest.approx(hi)
    assert c["MoS_separation"] == pytest.approx(lo / (1.2 * 1.1 * fe["F_PA"]) - 1, rel=1e-12)
    W = As * math.sqrt(4 * As / math.pi) / 8                                    # pi d_s^3 / 32
    for key, R, fos in (("MoS_yield", 640.0, 1.1), ("MoS_ultimate", 800.0, 1.25)):
        sigma = (hi + fos * 1.1 * fe["F_SA"]) / As + fos * 1.1 * fe["M_b"] / W
        tau = fos * 1.1 * fe["F_Q"] / As                                     # the joint slips: the bolt carries F_Q
        assert c[key] == pytest.approx(R / math.sqrt(sigma ** 2 + 3 * tau ** 2) - 1, rel=1e-12)
    assert c["MoS_slip"] < 0 and c["F_Q_carried_by"] == "bolt"
    assert c["MoS_slip"] == pytest.approx(0.2 * (lo - 1.1 * fe["F_PA"]) / (1.1 * 1.1 * fe["F_Q"]) - 1, rel=1e-12)
    assert c["MoS_min"] == min(c["MoS_separation"], c["MoS_yield"], c["MoS_ultimate"], c["MoS_slip"])
    pre = b["cases"]["Bolt preload"]
    assert pre["MoS_separation"] is None and pre["MoS_slip"] is None     # no external load in the preload case
    assert out["minimum"]["bolt"] == "M10" and out["pass"] == (b["MoS_min"] >= 0)
    with pytest.raises(BoltMarginError, match="not positive"):
        case_margins(1000.0, 0.0, 0.0, 0.0, As, 640.0, 800.0, BoltFactors(scatter=0.5), F_Z=600.0)


def test_a_bolt_without_friction_carries_the_transverse_force():
    """M8 8.8, 20 kN across: the bolt fails (tau = 1.25 F_Q / A_s = 683 MPa); the margins were those of the tension alone."""
    from feab_space.bolt_margins import BoltFactors, case_margins
    As, f = 36.6, BoltFactors()
    r = case_margins(12000.0, 0.0, 0.0, 20000.0, As, 640.0, 800.0, f)
    sigma, tau = 1.25 * 12000.0 / As, 1.25 * 20000.0 / As
    assert r["F_Q_carried_by"] == "bolt" and r["MoS_slip"] is None
    assert r["MoS_ultimate"] == pytest.approx(800.0 / math.sqrt(sigma ** 2 + 3 * tau ** 2) - 1, rel=1e-12) and r["MoS_ultimate"] < -0.3
    slips = case_margins(12000.0, 0.0, 0.0, 20000.0, As, 640.0, 800.0, f, mu=0.2)
    assert slips["F_Q_carried_by"] == "bolt" and slips["MoS_ultimate"] == r["MoS_ultimate"]
    holds = case_margins(12000.0, 0.0, 0.0, 500.0, As, 640.0, 800.0, f, mu=0.2)
    assert holds["F_Q_carried_by"] == "friction" and holds["MoS_ultimate"] == pytest.approx(800.0 / sigma - 1, rel=1e-12)
