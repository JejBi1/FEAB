"""Nodal stresses per part at the nodes shared by parts (feab/kernel/recovery.py `part_sides`, StaticResults.side_*):
a step of the thermal strain across a part boundary is not averaged away; probe_point(part=...), the extremes and the
safety rows take each part's own values."""
import numpy as np
import pytest

from feab.app import Session
from feab.app.results_api import result_sides
from feab.kernel.recovery import von_mises

E, NU, ALPHA = 200000.0, 0.3, 1e-5


@pytest.fixture(scope="module")
def two_boxes(tmp_path_factory):
    """Two boxes in a row (parts share the interface nodes), the first heated by 100 K, both ends held in x."""
    s = Session(workdir=tmp_path_factory.mktemp("parts"), in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 10, 10], [20, 0, 0, 20, 10, 10]])
    s.run("set_mesh", size=3.0)
    s.run("add_material", name="Steel", E=E, nu=NU, alpha=ALPHA, Re=300.0)
    parts = s.run("mesh")["parts"]
    for nm, x in (("X0", 0.0), ("X1", 40.0)):
        s.run("add_selection", name=nm, plane={"point": [x, 0, 0], "normal": [1, 0, 0], "tol": 1e-6})
    s.run("add_selection", name="Y0", plane={"point": [0, 0, 0], "normal": [0, 1, 0], "tol": 1e-6})
    s.run("add_selection", name="Z0", plane={"point": [0, 0, 0], "normal": [0, 0, 1], "tol": 1e-6})
    s.run("add_analysis", name="A")
    for nm in ("X0", "X1"):
        s.run("add_support", analysis="A", kind="displacement", selection=nm, ux=0.0)
    s.run("add_support", analysis="A", kind="displacement", selection="Y0", uy=0.0)
    s.run("add_support", analysis="A", kind="displacement", selection="Z0", uz=0.0)
    s.run("add_load", analysis="A", case="T", kind="uniform_temperature", T=120.0, T_ref=20.0, parts=[parts[0]])
    s.run("solve", analysis="A")
    return s, parts


def test_sides_at_the_interface(two_boxes):
    s, parts = two_boxes
    r, m = s.results("A"), s.mesh_object()
    on = np.isclose(m.nodes[r.side_node, 0], 20.0)
    assert r.side_node is not None and on.all()                      # only the interface nodes
    assert set(np.unique(r.side_part)) == {0, 1}
    hot, cold = r.part_stress(0), r.part_stress(1)
    i = r.side_node[r.side_part == 0]
    assert np.array_equal(np.sort(i), np.sort(r.side_node[r.side_part == 1]))
    # per node the plain average lies between the two sides (it is their mean weighted by the element counts)
    lo, hi = np.minimum(hot[i], cold[i]), np.maximum(hot[i], cold[i])
    assert ((r.S[i] >= lo - 1e-9) & (r.S[i] <= hi + 1e-9)).all()
    # the middle of the interface: the lateral stress jumps (the hot part is held sideways by the cold one)
    c = i[np.argmin(np.linalg.norm(m.nodes[i] - [20.0, 5.0, 5.0], axis=1))]
    assert cold[c, 1, 0] - hot[c, 1, 0] > 25.0                          # measured 39 MPa


def test_probe_extremes_and_safety_take_the_part_s_own(two_boxes):
    s, parts = two_boxes
    r, m = s.results("A"), s.mesh_object()
    c = r.side_node[np.argmin(np.linalg.norm(m.nodes[r.side_node] - [20.0, 5.0, 5.0], axis=1))]
    p = [float(x) for x in m.nodes[c]]
    a = s.run("probe_point", analysis="A", point=p, part=parts[0], field="Syy")
    b = s.run("probe_point", analysis="A", point=p, part=parts[1], field="Syy")
    assert a["located"]["part"] == parts[0] and b["located"]["part"] == parts[1]
    va, vb = a["values"]["T"]["Syy [MPa]"], b["values"]["T"]["Syy [MPa]"]
    assert va == pytest.approx(float(r.part_stress(0)[c, 1, 0]), rel=1e-9)
    assert vb == pytest.approx(float(r.part_stress(1)[c, 1, 0]), rel=1e-9) and vb - va > 25.0
    f = s.run("result_fields", analysis="A")
    row = f["fields"]["Syy [MPa]"]["cases"][0]
    assert "part_stresses" in f
    assert row["min"] == pytest.approx(min(float(r.S[:, 1, 0].min()), float(r.side_S[:, 1, 0].min())), rel=1e-12)
    assert row["min"] < float(r.S[:, 1, 0].min())                       # the hot side at the interface: below the average
    safety = {row["part"]: row for row in s.run("result_overview", analysis="A")["safety"]}
    for k, nm in enumerate(parts):
        own = von_mises(r.part_stress(k)[:, :, 0][:, :, None])[:, 0]
        nodes = np.unique(m.tets[m.tet_part == k])
        assert safety[nm]["max_von_mises_MPa"] == pytest.approx(float(own[nodes].max()), rel=1e-9)
    assert len(result_sides(r, m)) == 2


def test_one_part_has_no_sides(tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 10, 10]])
    s.run("set_mesh", size=4.0)
    s.run("add_material", name="Steel", E=E, nu=NU, alpha=ALPHA)
    s.run("add_selection", name="X0", plane={"point": [0, 0, 0], "normal": [1, 0, 0], "tol": 1e-6})
    s.run("add_analysis", name="A")
    s.run("add_support", analysis="A", kind="fixed", selection="X0")
    s.run("add_load", analysis="A", case="T", kind="uniform_temperature", T=120.0)
    s.run("solve", analysis="A")
    assert s.results("A").side_node is None
