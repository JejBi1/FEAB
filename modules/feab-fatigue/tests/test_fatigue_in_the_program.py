"""The fatigue analysis among the other parts of FEAB: excitations, links, edits of the project, the gallery, temperatures,
interfaces of materials; and the kernels against findings of the review of 2026-12-21."""
import math

import numpy as np
import pytest

from feab.analyses import excitation_kinds, users_of
from feab.app import CommandError, Session
from feab_fatigue import critical_plane as cpk
from feab_fatigue import rainflow as rf
from test_fatigue_critical_plane import run
from tests.helpers import box_mesh
from tests.test_session_edit import model
from tests.test_temperature_coverage import STEEL, TAB


def with_history() -> Session:
    s = model()
    s.run("add_analysis", name="Hist", type="fatigue")
    s.run("link_analysis", analysis="Hist", role="source", source="Static")
    s.run("add_load", analysis="Hist", case="Hist", kind="load_history", load_case="Down", points=[[0, 0], [1, 1]])
    return s


def test_the_load_history_belongs_to_the_fatigue_analysis():
    assert "load_history" in excitation_kinds() and users_of("load_history") == ["fatigue"]
    s = with_history()
    with pytest.raises(CommandError, match="load_history"):
        s.run("add_load", analysis="Static", case="Down", kind="load_history", load_case="Down", points=[[0, 0], [1, 1]])


def test_the_case_of_a_channel_is_a_reference():
    s = with_history()
    with pytest.raises(CommandError, match="analysis 'Hist': load load_history.*field load_case"):
        s.run("remove_feature", analysis="Static", domain="case", in_case="Down")
    out = s.run("rename", kind="case", analysis="Static", name="Down", new_name="Gravity")
    assert s.project.analysis("Hist").cases[0].loads[0].load_case == "Gravity" and len(out["references"]) == 1


def test_the_source_on_another_mesh_is_refused():
    s = model()
    s.run("set_mesh", size=20.0)
    s.run("add_mesh", name="fine", size=10.0)
    s.run("add_analysis", name="Fat", type="fatigue", mesh="fine")
    s.run("link_analysis", analysis="Fat", role="source", source="Static")
    with pytest.raises(CommandError, match="mesh of its source"):
        s.run("solve", analysis="Fat")


def test_names_and_gallery():
    from feab.report.labels import type_name
    from feab.ui import i18n
    from feab.ui.start_page import load_gallery
    from feab.ui.summary_names import path_title
    assert type_name("cs", "fatigue") == "Únava" and type_name("en", "fatigue") == "Fatigue"
    assert "fatigue_beam" in [e["name"] for e in load_gallery()]
    with i18n.speaking("cs"):                                   # a column of a parametric study: a setting of the module
        assert path_title("analyses[Life].settings.marin") == "Marinův součinitel (Life)"


def test_fatigue_takes_the_stress_of_each_material_at_an_interface(tmp_path):
    """N6: aluminium against steel, heated: the damage comes from the own stress of the aluminium, not from the mean of both."""
    from feab.kernel.recovery import von_mises
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 10, 10], [20, 0, 0, 20, 10, 10]])
    s.run("set_mesh", size=5.0)
    s.run("add_material", name="Alu", E=70000.0, nu=0.33, alpha=23e-6, Rm=320.0, fatigue_SD=60.0, fatigue_ND=1e6, fatigue_k=6.0)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, alpha=12e-6, Rm=1200.0, fatigue_SD=500.0, fatigue_ND=1e6, fatigue_k=6.0)
    parts = s.run("mesh")["parts"]
    s.run("assign_material", part=parts[0], material="Alu")
    s.run("assign_material", part=parts[1], material="Steel")
    s.run("add_analysis", name="A")
    for i, n in enumerate("xyz"):
        s.run("add_selection", name=n, plane={"point": [0, 0, 0], "normal": [float(i == j) for j in range(3)], "tol": 1e-6})
        s.run("add_support", analysis="A", kind="displacement", selection=n, **{"u" + n: 0.0})
    s.run("add_load", analysis="A", case="T", kind="uniform_temperature", T=80.0, T_ref=20.0)
    s.run("add_analysis", name="F", type="fatigue", equivalent="signed_von_mises", mean_stress="none")
    s.run("link_analysis", analysis="F", role="source", source="A")
    s.run("add_load", analysis="F", case="C", kind="load_history", load_case="T", shape="sine", amplitude=1.0, mean=0.0, cycles=10,
          duration=1.0)
    s.run("solve", analysis="F")
    m, res = s.mesh_object(), s.results("A")
    alu = np.unique(m.tets[m.tet_part == 0])
    own = von_mises(res.part_stress(0)[alu]).max()
    assert own > 1.05 * res.vm[alu, 0].max()                                     # the interface governs, the mean is lower
    assert s.results("F").summary()["cases"]["C"]["min_safety"] == pytest.approx(60.0 / own, rel=0.02)
    s.close()


def test_fatigue_estimate_from_Rm_of_T():
    from feab_fatigue import analysis as fatigue
    from feab_fatigue import sn as _sn
    from feab.discrete import DiscreteModel
    m = box_mesh((10, 10, 10), (1, 1, 1))
    n = len(m.nodes)
    data = {"S": {**STEEL, "temperature_table": TAB}}
    dm = DiscreteModel(m.nodes, m.tets, np.zeros(len(m.tets), np.int32), np.zeros((1, 6, 6)), np.zeros(len(m.tets)),
                       np.zeros(3 * n, bool), np.zeros(3 * n), np.zeros((3 * n, 1)), ["c"], {},
                       {"materials": ["S"], "material_data": data}, 3, {"src_T": np.full(n, 320.0)})
    node, mat, sn, curves = fatigue._pairs(dm, 1.0)
    warn = fatigue._at_temperature(dm, node, mat, sn, curves, 1.0, True)
    est = _sn.sn_of({**STEEL, "Rm": 350.0})                         # the estimate of Rm(320) = 350
    assert np.allclose(sn["Rm"], 350.0) and np.allclose(sn["SD"], est.SD) and np.allclose(sn["k"], est.k)
    assert any("Rm(T)" in w for w in warn)
    dm.arrays.pop("src_T")
    node, mat, sn, curves = fatigue._pairs(dm, 1.0)
    assert any("no node temperatures" in w for w in fatigue._at_temperature(dm, node, mat, sn, curves, 1.0, True))
    assert np.allclose(sn["Rm"], 500.0)


def test_the_strain_criteria_take_the_estimates_at_the_node_temperature():
    """The shear parameters estimated from the axial ones and sigma_y = Re follow the node temperature, as the axial ones;
    given values stay. TAB at 320 degC: Rm 350, Re 200, E 180 000."""
    from feab.discrete import DiscreteModel
    from feab_fatigue import analysis as fatigue
    from feab_fatigue import en as _en
    m = box_mesh((10, 10, 10), (1, 1, 1))
    n = len(m.nodes)
    T = np.full(n, 20.0)
    T[: n // 2] = 320.0
    s = {**fatigue.SETTINGS, "life_model": "strain_life", "equivalent": "critical_plane", "cp_criterion": "fatemi_socie",
         "en_estimate": "uniform_material_law"}
    for given in ({}, {"en_tau_f": 400.0, "en_sigma_y": 250.0}):
        data = {"S": {**STEEL, "temperature_table": TAB, **given}}
        dm = DiscreteModel(m.nodes, m.tets, np.zeros(len(m.tets), np.int32), np.zeros((1, 6, 6)), np.zeros(len(m.tets)),
                           np.zeros(3 * n, bool), np.zeros(3 * n), np.zeros((3 * n, 1)), ["c"], {},
                           {"materials": ["S"], "material_data": data}, 3, {"src_T": T})
        node, mat, _, _ = fatigue._pairs(dm, 1.0)
        info = {"warnings": []}
        x = fatigue._en_setup(dm, s, mat, ["S"], info, node)
        y = fatigue._ecp_setup(dm, s, mat, ["S"], info, node)
        for t, Rm, Re, E in ((20.0, 500.0, 300.0, 210000.0), (320.0, 350.0, 200.0, 180000.0)):
            on = T[node] == t
            ref = _en.en_of({**STEEL, "Rm": Rm, "E": E}, "uniform_material_law")
            assert np.allclose(x["sigma_f"][on], ref.sigma_f) and np.allclose(x["E"][on], E)
            assert np.allclose(y["tau_f"][on], given.get("en_tau_f", ref.sigma_f / math.sqrt(3)))
            assert np.allclose(y["gamma_f"][on], ref.eps_f * math.sqrt(3))
            assert np.allclose(y["sigma_y"][on], given.get("en_sigma_y", Re))


def test_the_remedy_of_a_lost_shear_reversal_fits_the_life_model():
    from feab_fatigue.analysis import _sign_warning
    S = np.zeros((1, 6, 2))
    S[0, 0, 0], S[0, 3, 1] = 100.0, 100.0
    F = np.array([[1.0, 0.0], [1.0, 1.0], [1.0, 0.0], [1.0, -1.0]])
    assert "(findley)" in _sign_warning(F, S, 0, "c")
    strain = _sign_warning(F, S, 0, "c", strain=True)
    assert "fatemi_socie or brown_miller" in strain and "findley" not in strain


def test_the_limit_of_sine_cycles_is_the_one_in_the_message():
    from feab.model import SchemaError, load_feature
    sine = {"kind": "load_history", "load_case": "c", "shape": "sine", "amplitude": 1.0}
    load_feature({**sine, "cycles": 83333.0})
    with pytest.raises(SchemaError, match="more than 83333 sine cycles"):
        load_feature({**sine, "cycles": 83334.0})


# ---------------------------------------------------------------------------------------------------- fatigue kernels
def test_the_normal_criterion_finds_the_plane_with_the_mean_stress_below_the_limit():
    """N5: x +-100 without mean, y +-90 about 300: no damage on either plane; the safety is the one of y,
    1 / (90 / 200 + 300 / 600) = 1.05, not 200 / 100 = 2 of x."""
    t = np.array([0.0, 1.0, 0.0, -1.0])
    S = np.zeros((1, 6, 3))
    S[0, 0, 0], S[0, 1, 1], S[0, 1, 2] = 100.0, 90.0, 300.0
    _, sf, _, n = run(np.column_stack([t, t, np.ones(4)]), S, crit=cpk.CRIT_NORMAL, SD=200.0, k2=0.0, Rm=600.0,
                      mean=rf.MEAN_GOODMAN)
    assert sf[0] == pytest.approx(1 / (90 / 200 + 300 / 600), rel=0.01) and abs(n[0, 1]) > 0.98


def test_the_lost_sign_of_a_shear_reversal_is_measured():
    """N4: tension 100 + shear +-100 from two cases: the signed von Mises keeps its sign, its range is 0 although the shear
    swings by 200; one proportional case has nothing to lose."""
    S = np.zeros((1, 6, 2))
    S[0, 0, 0], S[0, 3, 1] = 100.0, 100.0
    F = np.array([[1.0, 0.0], [1.0, 1.0], [1.0, 0.0], [1.0, -1.0]])
    own, full = np.zeros(1), np.zeros(1)
    rf.range_loss(F, S, 0, own, full)
    assert full[0] == pytest.approx(100 * math.sqrt(3), rel=1e-9) and own[0] < 0.5 * full[0]
    S[0, :, 1] = [50.0, 0, 0, 0, 0, 0]
    rf.range_loss(F, S, 0, own, full)
    assert own[0] == pytest.approx(full[0], rel=1e-9)
