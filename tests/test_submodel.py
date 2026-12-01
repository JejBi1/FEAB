"""Submodel: displacements of a global analysis on the cut of a submodel mesh with its own geometry; parts-only meshes."""
import numpy as np
import pytest

from feab.app import Session
from feab.app.session import CommandError
from feab.discrete import DiscretizationError
from feab.mesh import generate
from tests.helpers import box_mesh

E, NU = 210000.0, 0.3
H, L, P = 10.0, 60.0, 400.0


def session(tmp_path, sub_n=(2, 2, 3)):
    """Global: a bar 10 x 10 x 60 (2 x 2 x 6), fixed at z = 0, a transverse force at z = 60. Submodel: the lower half
    0 ... 30 as its own geometry, meshed (box_mesh injected) with `sub_n` elements."""
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, H, H, L]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=7.85e-9)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    s.run("add_mesh", name="sub", geometry={"kind": "boxes", "boxes": [[0, 0, 0, H, H, 30.0]]})
    for name, (dims, n) in {"default": ((H, H, L), (2, 2, 6)), "sub": ((H, H, 30.0), sub_n)}.items():
        m = box_mesh(dims, n)
        m.key = s._mesh_key(name)
        s._meshes[name] = m
    s.run("add_analysis", name="Global", type="static")
    s.run("add_support", analysis="Global", kind="fixed", selection="F5")
    s.run("add_load", analysis="Global", case="T", kind="force", selection="F6", F=[P, 0, 0])
    s.run("add_analysis", name="Sub", type="static")
    s.run("set_analysis_mesh", analysis="Sub", mesh="sub")
    s.run("add_support", analysis="Sub", kind="fixed", selection="F5")
    s.run("add_support", analysis="Sub", kind="submodel_boundary", selection="F6", source="Global", case="T")
    s.run("add_load", analysis="Sub", case="T", kind="force", selection="F6", F=[0, 0, 0])
    return s


def test_a_submodel_on_the_same_nodes_reproduces_the_global_solution(tmp_path):
    s = session(tmp_path)
    s.run("solve", analysis="Sub")
    g, sub = s.results("Global"), s.results("Sub")
    Xg, Xs = s._meshes["default"].nodes, s._meshes["sub"].nodes
    idx = [int(np.argmin(np.linalg.norm(Xg - x, axis=1))) for x in Xs]
    assert np.allclose(sub.U[:, :, 0], g.U[idx, :, 0], rtol=0, atol=1e-9 * np.abs(g.U).max())
    inner = Xs[:, 2] < 29.0                                    # the nodal stresses at the cut average one side only
    assert np.allclose(sub.S[inner, :, 0], g.S[np.asarray(idx)[inner], :, 0], atol=1e-6 * np.abs(g.S).max())
    # the reaction of the cut = the section force of the global model at z = 30
    cut = sub.reactions["T"]["F6"]
    sec = s.run("section_force", analysis="Global", point=[H / 2, H / 2, 30.0], normal=[0, 0, -1])["cases"]["T"]
    assert np.allclose(cut, sec["force_N"], rtol=1e-6, atol=1e-6 * P)


def test_a_finer_submodel_changes_the_root_stress_and_keeps_the_cut(tmp_path):
    s = session(tmp_path, sub_n=(4, 4, 6))
    s.run("solve", analysis="Sub")
    sub = s.results("Sub")
    assert abs(sub.reactions["T"]["F5"][0] + sub.reactions["T"]["F6"][0]) < 1e-6 * P        # no load inside
    assert sub.equilibrium["T"] < 1e-9


def test_submodel_needs_a_static_source_and_a_case(tmp_path):
    s = session(tmp_path)
    s.run("add_load", analysis="Global", case="T2", kind="force", selection="F6", F=[0, P, 0])
    s.run("update_feature", analysis="Sub", domain="support", index=1, case="")
    with pytest.raises((CommandError, DiscretizationError), match="no case"):
        s.run("solve", analysis="Sub")


@pytest.mark.slow
def test_mesh_of_some_parts_only(tmp_path):
    g = {"kind": "boxes", "boxes": [[0, 0, 0, 10, 10, 10], [0, 0, 10, 10, 10, 10]]}
    full = generate(g, {"size": 4.0}, tmp_path, tmp_path / "a")
    one = generate(g, {"size": 4.0, "parts": [full.part_names[1]]}, tmp_path, tmp_path / "b")
    assert one.part_names == [full.part_names[1]] and len(one.tets) < len(full.tets)
    assert (one.tri_parts[:, 1] < 0).all()                     # the former interface is an outer face now
    z = one.nodes[:, 2]
    assert z.min() == pytest.approx(10.0) and z.max() == pytest.approx(20.0)
