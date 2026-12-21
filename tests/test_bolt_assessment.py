"""Bolted-joint assessment from the FE bolt forces (feab/post/bolt_assessment.py, session command assess_bolts).

Two bonded plates 40 x 40 x 10 with one M10 8.8 (tests/test_fe_bolt.py), F_V = 10 kN, F_A = 4 kN and F_Q = 500 N on the
top face: the force through the joint plane equals the applied load, the calculator gets the FE split of F_A, and the
working stress equals the hand calculation of VDI 2230 R8 with F_S,max = F_M,max + F_SA(FE). The FE preload is the
preload after settlement by default: F_M,min = F_V + F_Z, F_M,max = alpha_A F_M,min (VDI 2230 R1 / R2).
"""
import math

import pytest

from feab.analytic import fasteners as fs
from feab.app.session import CommandError, Session
from feab.model import Analysis, Box, LoadCase, Project, Selection, load_feature
from tests.test_fe_bolt import two_plates

F_V, F_A, F_Q = 10000.0, 4000.0, 500.0


def project(F_A=F_A, F_Q=F_Q, F_V=F_V) -> Project:
    lo, hi = 10.0, 30.0
    p = Project.from_json('{"materials": [{"name": "Steel", "E": 210000.0, "nu": 0.3, "alpha": 1.2e-5}]}')
    p.selections = [Selection("Head", faces=[6], box=Box((lo, lo, 19.9), (hi, hi, 20.1))),
                    Selection("Nut", faces=[5], box=Box((lo, lo, -0.1), (hi, hi, 0.1))),
                    Selection("Base1", faces=[5], box=Box((-0.1, -0.1, -0.1), (5.1, 40.1, 0.1))),
                    Selection("Base2", faces=[5], box=Box((34.9, -0.1, -0.1), (40.1, 40.1, 0.1))),
                    Selection("Top", faces=[6])]
    sup = [load_feature({"kind": "fixed", "selection": "Base1"}), load_feature({"kind": "fixed", "selection": "Base2"})]
    bolt = load_feature({"kind": "bolt", "head": "Head", "nut": "Nut", "d": 10.0, "bolt_class": "8.8", "preload": F_V,
                         "name": "M10"})
    case = LoadCase("Tension", [load_feature({"kind": "force", "selection": "Top", "F": [F_Q, 0.0, F_A]})])
    a = Analysis("S", supports=sup, cases=[case])
    if hasattr(a, "connections"):
        a.connections = [bolt]
    else:                                                     # older model: the bolt sits with the supports
        a.supports.append(bolt)
    p.analyses = [a]
    return p


@pytest.fixture(scope="module")
def session(tmp_path_factory):
    s = Session(project(), workdir=tmp_path_factory.mktemp("assess"), in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 40, 40, 20]])
    m = two_plates()
    m.key = s._mesh_key()
    s._mesh = m
    return s


@pytest.fixture(scope="module")
def result(session):
    return session.run("assess_bolts", analysis="S")


def test_rows_for_the_preload_case_and_the_tension_case(result):
    b = result["bolts"]["M10"]
    assert set(b["cases"]) == {"Tension", "Bolt preload"}
    for c in b["cases"].values():
        keys = {r["key"] for r in c["result"]["checks"]}
        assert {"assembly_preload", "clamp_force", "working_stress", "thread_stripping"} <= keys
        assert c["result"]["ok"] and c["utilization"] > 0 and c["governing"]
    assert {r["case"] for r in result["table"]} == {"Tension", "Bolt preload"}
    # FE geometry: two layers of 10 mm, steel, one joint plane P1 / P2
    assert [round(x["t"], 9) for x in b["input"]["layers"]] == [10.0, 10.0]
    assert b["geometry"]["planes"][0]["upper"] == "P1" and b["geometry"]["planes"][0]["lower"] == "P2"
    pre, res = b["preload"], b["cases"]["Tension"]["result"]["results"]
    assert pre["meaning"] == "after_settlement" and b["input"]["preload"] == "force"
    assert res["F_Mmin"] == pytest.approx(F_V + res["F_Z"], rel=1e-12)          # VDI 2230 R1 / R2
    assert res["F_Mmax"] == pytest.approx(1.6 * (F_V + res["F_Z"]), rel=1e-12)
    assert b["input"]["preload_value"] == pytest.approx(res["F_Mmax"], rel=1e-12) and pre["F_M_max"] == res["F_Mmax"]
    assert result["preload_meaning"] == "after_settlement" and "F_V + F_Z" in result["preload_rule"]


def test_fe_forces_and_the_working_stress_by_hand(result):
    c = result["bolts"]["M10"]["cases"]["Tension"]
    fe, res = c["fe"], c["result"]["results"]
    assert fe["F_A"] == pytest.approx(F_A, rel=1e-9)            # force through the plane = the load on the upper plate
    assert fe["F_Q"] == pytest.approx(F_Q, rel=1e-9)
    assert fe["F_SA"] == pytest.approx(fe["F_axial"], rel=1e-12) and 0 < fe["F_SA"] < F_A
    assert res["F_SA"] == pytest.approx(fe["F_SA"], rel=1e-12)  # the calculator split = the FE split
    assert res["F_PA"] == pytest.approx(fe["F_PA"], rel=1e-9)
    F_Mmax = 1.6 * (F_V + res["F_Z"])
    assert res["F_Smax"] == pytest.approx(F_Mmax + fe["F_SA"], rel=1e-12)
    assert c["F_S_max_FE"] == pytest.approx(F_Mmax + fe["F_SA"], rel=1e-12)
    # VDI 2230 R8 by hand: sigma_red = sqrt(sigma_z^2 + 3 (0.5 tau)^2), A_0 = A_s (no shank), mu_G = 0.12
    th = fs.thread(10.0)
    F_S = F_Mmax + fe["F_SA"]
    tau = F_Mmax * th.d2 / 2 * (th.P / (math.pi * th.d2) + 1.155 * 0.12) / (math.pi * th.ds ** 3 / 16)
    sig = math.sqrt((F_S / th.As) ** 2 + 3 * (0.5 * tau) ** 2)
    ws = next(r for r in c["result"]["checks"] if r["key"] == "working_stress")
    assert ws["demand"] == pytest.approx(sig, rel=1e-12)
    assert ws["utilization"] == pytest.approx(sig / fs.strength_class("8.8", 10.0).Rp02, rel=1e-12)
    # load factor: information line Phi_FE against the VDI Phi_K
    ph = c["phi"]
    assert ph["Phi_FE"] == pytest.approx(fe["F_SA"] / fe["F_A"], rel=1e-12)
    assert ph["n_FE"] == pytest.approx(ph["Phi_FE"] / ph["Phi_K"], rel=1e-12)
    assert "Phi_FE" in ph["line"] and "Phi_K" in ph["line"]


def test_preload_case_alone(result):
    c = result["bolts"]["M10"]["cases"]["Bolt preload"]
    assert c["fe"]["F_axial"] == pytest.approx(F_V, rel=1e-9) and c["fe"]["F_A"] == 0.0 and c["fe"]["F_SA"] == 0.0
    res = c["result"]["results"]
    assert res["F_Smax"] == pytest.approx(res["F_Mmax"], rel=1e-12)
    assert res["F_Mmax"] == pytest.approx(1.6 * (F_V + res["F_Z"]), rel=1e-12)
    names = [x["name"] for x in c["result"]["self_check"]]
    assert "preload case: F_A through the plane [N]" in names


def test_given_n_uses_the_vdi_split_and_reports_the_fe_one(session):
    r = session.run("assess_bolts", analysis="S", cases="Tension", n=0.5, alpha_A=1.4)
    c = r["bolts"]["M10"]["cases"]["Tension"]
    res = c["result"]["results"]
    assert list(r["bolts"]["M10"]["cases"]) == ["Tension"]
    assert res["F_SA"] == pytest.approx(0.5 * res["phi_K"] * F_A, rel=1e-12)
    assert c["phi"]["n_source"] == "input (VDI split)" and "n = 0.5" in c["phi"]["line"]
    assert res["F_Mmin"] == pytest.approx(F_V + res["F_Z"], rel=1e-12)       # alpha_A changes F_M,max only
    assert res["F_Mmax"] == pytest.approx(1.4 * (F_V + res["F_Z"]), rel=1e-12)
    assert r["bolts"]["M10"]["origin"]["alpha_A"] == "override"


def test_clear_messages(session):
    with pytest.raises(CommandError, match="come from the FE results"):
        session.run("assess_bolts", analysis="S", F_A=1000.0)
    with pytest.raises(CommandError, match="unknown field"):
        session.run("assess_bolts", analysis="S", grip=3.0)
    with pytest.raises(CommandError, match="unknown case"):
        session.run("assess_bolts", analysis="S", cases="Wind")
    with pytest.raises(CommandError, match="unknown bolt"):
        session.run("assess_bolts", analysis="S", per_bolt={"M12": {"mu_T": 0.1}})
    s = Session(workdir=session.workdir / "other", in_process=True)
    s.run("add_analysis", name="M", type="modal")
    with pytest.raises(CommandError, match="static is required"):
        s.run("assess_bolts", analysis="M")


def test_without_bolts_the_message_names_the_analysis(tmp_path):
    p = project()
    a = p.analyses[0]
    if hasattr(a, "connections"):
        a.connections = []
    a.supports = [x for x in a.supports if x.KIND != "bolt"]
    s = Session(p, workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 40, 40, 20]])
    m = two_plates()
    m.key = s._mesh_key()
    s._mesh = m
    with pytest.raises(CommandError, match="no FE bolt results"):
        s.run("assess_bolts", analysis="S")


def test_the_command_is_listed_for_mcp():
    c = Session.commands()["assess_bolts"]
    assert set(c["params"]) == {"analysis", "cases", "per_bolt", "preload_meaning", "pairs"} and "VDI 2230" in c["help"]


def test_a_temperature_case_without_f_a_uses_the_fe_bolt_force(tmp_path):
    from feab.model.schema import REGISTRY
    if "alpha" not in REGISTRY["bolt"].__dataclass_fields__:
        pytest.skip("the FE bolt has no thermal expansion")
    p = project()
    a = p.analyses[0]
    a.cases.append(LoadCase("Hot", [load_feature({"kind": "uniform_temperature", "T": 70.0})]))
    bolt = next(f for f in [*a.supports, *getattr(a, "connections", [])] if f.KIND == "bolt")
    bolt.alpha = 2.4e-5                                       # expands more than the steel plates: preload loss
    s = Session(p, workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 40, 40, 20]])
    m = two_plates()
    m.key = s._mesh_key()
    s._mesh = m
    c = s.run("assess_bolts", analysis="S", cases="Hot")["bolts"]["M10"]["cases"]["Hot"]
    fe, rows = c["fe"], {r["key"]: r for r in c["result"]["checks"]}
    assert abs(fe["F_A"]) < 1e-6 * F_V and fe["F_SA"] < -0.1 * F_V      # no external load, the bolt force falls
    assert fe["F_PA"] == pytest.approx(-fe["F_SA"], rel=1e-9)
    res = c["result"]["results"]
    assert rows["fe_clamp_force"]["demand"] == pytest.approx(fe["F_PA"] + res["F_Z"], rel=1e-12)
    assert rows["fe_clamp_force"]["counts"] and rows["fe_working_stress"]["counts"]
    assert c["phi"]["Phi_FE"] is None and any("F_A = 0" in w for w in c["result"]["warnings"])


@pytest.mark.parametrize("meaning", ["assembly_max", "assembly_mean"])
def test_preload_meaning_overrides(session, meaning):
    r = session.run("assess_bolts", analysis="S", cases="Tension", preload_meaning=meaning)
    b = r["bolts"]["M10"]
    res = b["cases"]["Tension"]["result"]["results"]
    F_max = F_V if meaning == "assembly_max" else 2 * 1.6 * F_V / 2.6
    assert res["F_Mmax"] == pytest.approx(F_max, rel=1e-12)
    assert res["F_Mmin"] == pytest.approx(F_max / 1.6, rel=1e-12)
    if meaning == "assembly_mean":
        assert 0.5 * (res["F_Mmax"] + res["F_Mmin"]) == pytest.approx(F_V, rel=1e-12)
    assert b["preload"]["meaning"] == meaning and r["preload_meaning"] == meaning
    with pytest.raises(CommandError, match="preload_meaning"):
        session.run("assess_bolts", analysis="S", preload_meaning="nominal")


def test_preload_given_as_override_is_not_changed(session):
    r = session.run("assess_bolts", analysis="S", cases="Tension", preload="force", preload_value=12000.0)
    b = r["bolts"]["M10"]
    assert b["cases"]["Tension"]["result"]["results"]["F_Mmax"] == pytest.approx(12000.0, rel=1e-12)
    assert b["preload"]["meaning"] == "override" and any("overrides" in w for w in b["warnings"])


def test_fatigue_from_pairs_of_cases_by_hand(session, result):
    """Miner sum of two pairs on the VDI 2230 S-N curve: sigma_a = |dF_SA| / (2 A_s), N = N_D (sigma_ASV / S_D sigma_a)^k."""
    F_SA = result["bolts"]["M10"]["cases"]["Tension"]["fe"]["F_SA"]
    pairs = [["Tension", "", 1e5], ["Tension", "Bolt preload", 3e6]]
    r = session.run("assess_bolts", analysis="S", pairs=pairs, S_D_min=40.0)
    fp = r["bolts"]["M10"]["fatigue_pairs"]
    th = fs.thread(10.0)
    sASV = 0.85 * (150 / 10 + 45)
    s = 40.0 * abs(F_SA) / (2 * th.As)

    def N(x):
        return 2e6 * (sASV / x) ** (3 if x >= sASV else 5)

    D = 1e5 / N(s) + 3e6 / N(s)
    assert fp["D"] == pytest.approx(D, rel=1e-12) and fp["check"]["key"] == "fatigue_pairs"
    assert [p["sigma_a"] for p in fp["pairs"]] == pytest.approx([abs(F_SA) / (2 * th.As)] * 2, rel=1e-12)
    assert fp["utilization"] == pytest.approx(D, rel=1e-12) and r["pairs"] == [list(p[:2]) + [p[2]] for p in pairs]
    assert any(t["case"] == "fatigue pairs" for t in r["table"])
    assert r["bolts"]["M10"]["utilization"] >= fp["utilization"]
    with pytest.raises(CommandError, match="not assessed"):
        session.run("assess_bolts", analysis="S", pairs=[["Wind", "", 10.0]])
    with pytest.raises(CommandError, match="positive"):
        session.run("assess_bolts", analysis="S", pairs=[["Tension", "", 0.0]])


def test_fatigue_limit_of_a_thread_rolled_after_heat_treatment(session, result):
    """VDI 2230 R9: rolled after heat treatment sigma_AS = (2 - sigma_Sm / Rp0.2) sigma_ASV with the mean bolt force of the cycle;
    the FE fatigue row and the pairs used sigma_ASV (rolled before) whatever `rolled` was."""
    from feab.analytic.bolt_vdi2230 import joint_basics
    from feab.post.bolt_assessment import _fe_rows
    from tests.test_analytic_bolts import joint
    th, sASV = fs.thread(10.0), 0.85 * (150 / 10 + 45)

    def sAS(mean, Rp02):
        return (2 - mean / (th.As * Rp02)) * sASV

    # the row fe_fatigue (added when the FE has no joint plane or F_A = 0): on / off cycle, mean = F_Vmax + F_SA / 2
    def fe_limit(j, F_SA):
        return next(x for x in _fe_rows(j, joint_basics(j), F_SA, None, 0.0) if x.key == "fe_fatigue").limit

    j_after = joint(rolled="after")
    bj = joint_basics(j_after)
    assert fe_limit(joint(), 3000.0) == pytest.approx(sASV, rel=1e-12)
    assert fe_limit(j_after, 3000.0) == pytest.approx(sAS(bj["F_Mmax"] - bj["F_Z"] + 1500.0, bj["mat"].Rp02), rel=1e-12)
    assert fe_limit(j_after, 3000.0) > sASV                  # (2 - sigma_Sm / Rp0.2) > 1: rolling after heat treatment helps

    # the pairs: sigma_AS of the mean force of each pair
    pairs = [["Tension", "", 1e5], ["Tension", "Bolt preload", 3e6]]
    before = session.run("assess_bolts", analysis="S", pairs=pairs, S_D_min=40.0)["bolts"]["M10"]
    after = session.run("assess_bolts", analysis="S", pairs=pairs, S_D_min=40.0, rolled="after")["bolts"]["M10"]
    res = after["cases"]["Tension"]["result"]["results"]
    Rp02 = next(c for c in after["cases"]["Tension"]["result"]["checks"] if c["key"] == "working_stress")["limit"]
    F_SA = {c: after["cases"][c]["fe"]["F_SA"] for c in after["cases"]}
    D = 0.0
    for (a, b, n), p in zip(pairs, after["fatigue_pairs"]["pairs"]):
        Fb = F_SA[b] if b else 0.0
        lim = sAS(res["F_Mmax"] - res["F_Z"] + (F_SA[a] + Fb) / 2, Rp02)
        s = 40.0 * abs(F_SA[a] - Fb) / (2 * th.As)
        D += n / (2e6 * (lim / s) ** (3 if s >= lim else 5))
        assert p["sigma_AS"] == pytest.approx(lim, rel=1e-12) and lim > sASV
    assert after["fatigue_pairs"]["D"] == pytest.approx(D, rel=1e-12)
    assert "rolled after" in after["fatigue_pairs"]["check"]["title"]
    assert after["fatigue_pairs"]["D"] < before["fatigue_pairs"]["D"]               # the higher limit damages less
    assert all(p["sigma_AS"] == pytest.approx(sASV, rel=1e-12) for p in before["fatigue_pairs"]["pairs"])


def test_forces_at_are_the_nodal_forces_of_the_whole_recovery_bit_for_bit(session, result):
    """CaseState.forces_at recovers only the elements at the nodes: the same numbers as the whole mesh / the whole part."""
    import numpy as np
    from feab.mesh.split import model_mesh
    from feab.post.bolt_assessment import CaseState
    a, mesh, dm, _ = session._static_assessment("S", "assess_bolts", "")
    res, mesh = session._results["S"][1], model_mesh(mesh, dm)
    st = CaseState(mesh, dm, res, list(range(len(res.case_names))))
    n = len(mesh.nodes)
    nodes = np.unique(np.random.default_rng(5).integers(0, n, 300))
    assert np.array_equal(st.forces_at(nodes), st.recover()[1].reshape(n, 3, -1)[nodes])
    for p in range(len(mesh.part_names)):
        assert np.array_equal(st.forces_at(nodes, p), st.part(p)[1].reshape(n, 3, -1)[nodes])


# ------------------------------------------------------------------------------------------------ ECSS-E-HB-32-23 margins
def test_ecss_bolt_margins_by_hand(session, result):
    from feab.post.bolt_ecss import BoltFactors, BoltMarginError, case_margins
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
    from feab.post.bolt_ecss import BoltFactors, case_margins
    As, f = 36.6, BoltFactors()
    r = case_margins(12000.0, 0.0, 0.0, 20000.0, As, 640.0, 800.0, f)
    sigma, tau = 1.25 * 12000.0 / As, 1.25 * 20000.0 / As
    assert r["F_Q_carried_by"] == "bolt" and r["MoS_slip"] is None
    assert r["MoS_ultimate"] == pytest.approx(800.0 / math.sqrt(sigma ** 2 + 3 * tau ** 2) - 1, rel=1e-12) and r["MoS_ultimate"] < -0.3
    slips = case_margins(12000.0, 0.0, 0.0, 20000.0, As, 640.0, 800.0, f, mu=0.2)
    assert slips["F_Q_carried_by"] == "bolt" and slips["MoS_ultimate"] == r["MoS_ultimate"]
    holds = case_margins(12000.0, 0.0, 0.0, 500.0, As, 640.0, 800.0, f, mu=0.2)
    assert holds["F_Q_carried_by"] == "friction" and holds["MoS_ultimate"] == pytest.approx(800.0 / sigma - 1, rel=1e-12)
