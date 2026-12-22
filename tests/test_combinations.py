"""Load combinations (superposition of a static analysis, EN 1990 generator) and envelopes."""
import numpy as np
import pytest

from feab.analyses import static
from feab.app import Session
from feab.app.session import CommandError
from feab.discrete import DiscretizationError, build
from feab.kernel.recovery import von_mises
from feab.model import Combination, LoadCase, Project
from feab.post.combinations import CombinationError, en1990
from tests.helpers import box_mesh
from tests.test_static import project


def two_cases():
    m = box_mesh((10.0, 10.0, 40.0), (2, 2, 4))
    p = project([{"kind": "fixed", "selection": "F5"}],
                {"G": [{"kind": "force", "selection": "F6", "F": [0, 0, -100.0]}],
                 "Q": [{"kind": "force", "selection": "F6", "F": [50.0, 0, 0]}]})
    return p, m


def test_a_combination_is_the_superposition_of_its_cases():
    p, m = two_cases()
    p.analyses[0].combinations = [Combination("C", {"G": 1.35, "Q": 1.5})]
    r = static.solve(build(p, m, p.analyses[0]))
    assert r.case_names == ["G", "Q", "C"]
    assert np.allclose(r.U[:, :, 2], 1.35 * r.U[:, :, 0] + 1.5 * r.U[:, :, 1], rtol=1e-14, atol=0)
    S = 1.35 * r.S[:, :, 0] + 1.5 * r.S[:, :, 1]
    assert np.allclose(r.S[:, :, 2], S) and np.allclose(r.vm[:, 2], von_mises(S[:, :, None])[:, 0])
    assert np.allclose(r.reactions["C"]["F5"], [-75.0, 0, 135.0], rtol=1e-10)
    assert r.info["combinations"][0]["factors"] == {"G": 1.35, "Q": 1.5}


def test_combinations_are_refused_outside_static_and_with_unknown_cases():
    p, m = two_cases()
    p.analyses[0].combinations = [Combination("C", {"X": 1.0})]
    with pytest.raises(DiscretizationError, match="unknown load case"):
        build(p, m, p.analyses[0])
    p.analyses[0].combinations = [Combination("G", {"Q": 1.0})]
    with pytest.raises(DiscretizationError, match="name of a load case"):
        build(p, m, p.analyses[0])


def cases(*spec):
    out = []
    for name, cat, cls, ex in spec:
        out.append(LoadCase(name=name, category=cat, psi_class=cls, exclusive=ex))
    return out


def test_en1990_uls_and_sls_factors():
    cs = cases(("G1", "permanent", "A", ""), ("G2", "permanent", "A", ""), ("Imposed", "variable", "B", ""),
               ("Wind", "variable", "wind", ""))
    out = en1990(cs, ("uls", "characteristic", "frequent", "quasi_permanent"))
    uls = [c["factors"] for c in out if c["kind"] == "ULS"]
    assert {"G1": 1.35, "G2": 1.35, "Imposed": 1.5, "Wind": 0.9} in uls
    assert {"G1": 1.35, "G2": 1.35, "Wind": 1.5, "Imposed": 1.05} in uls
    assert {"G1": 1.0, "G2": 1.0, "Imposed": 1.5, "Wind": 0.9} in uls
    assert {"G1": 1.35, "G2": 1.35} in uls and {"G1": 1.0, "G2": 1.0} in uls
    freq = [c["factors"] for c in out if c["kind"] == "SLS frequent"]
    assert {"G1": 1.0, "G2": 1.0, "Imposed": 0.5} in freq                 # wind psi2 = 0 is left out
    assert {"G1": 1.0, "G2": 1.0, "Wind": 0.2, "Imposed": 0.3} in freq
    qp = [c["factors"] for c in out if c["kind"] == "SLS quasi-permanent"]
    assert qp == [{"G1": 1.0, "G2": 1.0, "Imposed": 0.3}]
    char = [c["factors"] for c in out if c["kind"] == "SLS characteristic"]
    assert {"G1": 1.0, "G2": 1.0, "Wind": 1.0, "Imposed": 0.7} in char


def test_en1990_610ab_accidental_and_exclusive_groups():
    cs = cases(("G", "permanent", "A", ""), ("Q", "variable", "0.7,0.5,0.3", ""), ("W+x", "variable", "wind", "wind"),
               ("W-x", "variable", "wind", "wind"), ("Impact", "accidental", "A", ""))
    out = en1990(cs, ("uls", "accidental"), expression="6.10ab")
    for c in out:
        assert not ({"W+x", "W-x"} <= set(c["factors"]))                 # never both wind directions
    uls = [c["factors"] for c in out if c["kind"] == "ULS"]
    assert {"G": 1.35, "Q": 1.05, "W+x": 0.9} in uls                     # 6.10a
    assert {"G": 1.35 * 0.85, "Q": 1.5, "W-x": 0.9} in uls              # 6.10b, Q leading
    acc = [c["factors"] for c in out if c["kind"] == "ULS accidental"]
    assert {"G": 1.0, "Impact": 1.0, "Q": 0.5} in acc                    # Q leading with psi1, wind psi2 = 0
    with pytest.raises(CombinationError, match="psi class"):
        en1990(cases(("Q", "variable", "Z", "")))


def session(tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 40]])
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=7.85e-9)
    for i in (5, 6):
        s.run("add_selection", name=f"F{i}", faces=[i])
    m = box_mesh((10, 10, 40), (2, 2, 4))
    m.key = s._mesh_key("default")
    s._meshes["default"] = m
    s.run("add_analysis", name="S", type="static")
    s.run("add_support", analysis="S", kind="fixed", selection="F5")
    s.run("add_load", analysis="S", case="G", kind="acceleration", a=[0, 0, -9810.0])
    s.run("add_load", analysis="S", case="W+", kind="force", selection="F6", F=[200.0, 0, 0])
    s.run("add_load", analysis="S", case="W-", kind="force", selection="F6", F=[-200.0, 0, 0])
    s.run("set_case_category", analysis="S", case="G", category="permanent")
    for c in ("W+", "W-"):
        s.run("set_case_category", analysis="S", case=c, category="variable", psi_class="wind", exclusive="wind")
    return s


def test_session_generates_combinations_and_the_envelope_names_the_governing_case(tmp_path):
    s = session(tmp_path)
    out = s.run("en1990_combinations", analysis="S", sets="uls")
    assert out["by_kind"] == {"ULS": 6}
    s.run("add_combination", analysis="S", name="Mine", factors={"G": 1.0, "W+": 2.0})
    s.run("solve", analysis="S")
    hi = s.run("envelope", analysis="S", field="Ux", over="combinations", kind="ULS")
    lo = s.run("envelope", analysis="S", field="Ux", over="combinations", kind="ULS", largest=False)
    assert "W+" in hi["governing"] and "W-" in lo["governing"]
    assert hi["extreme"] == pytest.approx(-lo["extreme"], rel=1e-6)          # the Kuhn mesh is not quite symmetric
    mine = s.run("envelope", analysis="S", field="Ux", over="all")
    assert mine["governing"] == "Mine" and mine["extreme"] == pytest.approx(2 / 1.5 * hi["extreme"], rel=1e-6)
    # regenerating keeps the user combination
    s.run("en1990_combinations", analysis="S", sets="characteristic")
    names = [c.name for c in s.project.analysis("S").combinations]
    assert "Mine" in names and not any(n.startswith("ULS") for n in names)
    with pytest.raises(CommandError, match="unknown load case"):
        s.run("add_combination", analysis="S", name="Bad", factors={"X": 1.0})


def test_categories_and_combinations_survive_the_project_file(tmp_path):
    s = session(tmp_path)
    s.run("en1990_combinations", analysis="S", sets="quasi_permanent")
    path = tmp_path / "p.feab.json"
    s.project.save(path)
    q = Project.open(path)
    a = q.analysis("S")
    assert [c.category for c in a.cases] == ["permanent", "variable", "variable"]
    assert a.cases[1].exclusive == "wind" and a.combinations[0].factors == {"G": 1.0}


def test_reactions_with_moments_superpose_too():
    from feab.post import StaticResults
    from feab.post.combinations import append_static
    R = {"a": {"S": [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]}, "b": {"S": [0.0, 1.0, 0.0, 1.0, 0.0, 1.0]}}
    r = append_static(StaticResults(["a", "b"], np.zeros((1, 3, 2)), np.zeros((1, 6, 2)), np.zeros((1, 2)), R, {"a": 0.0, "b": 0.0}),
                      [Combination("C", {"a": 2.0, "b": -1.0})])
    assert r.reactions["C"]["S"] == [2.0, 3.0, 6.0, 7.0, 10.0, 11.0]
