"""Edge and point selections: the curves (line3) and points of the mesh, supports and forces on them; one Gmsh mesh."""
import numpy as np
import pytest

from feab.analyses import static
from feab.discrete import DiscretizationError, build, selection_edges, selection_points, selection_tris
from feab.kernel import integrate
from feab.mesh import Mesh, generate
from feab.model import Box, Selection
from tests.helpers import box_mesh
from tests.test_static import project

L = (10.0, 20.0, 30.0)


def with_selection(p, **kw):
    p.selections.append(Selection(**kw))
    return p


def test_box_curves_and_points_and_the_rules():
    m = box_mesh(L, (2, 2, 3))
    for cid, length in ((1, 10.0), (5, 20.0), (9, 30.0), (12, 30.0)):
        e = m.edges[m.edge_id == cid]
        assert integrate.line_length(m.nodes, e) == pytest.approx(length, rel=1e-12)
    s = Selection(name="E", edges=[9, 10, 11, 12], box=Box((-1, -1, -1), (11, 1, 31)))   # the z edges at y = 0
    idx = selection_edges(s, m)
    assert set(m.edge_id[idx]) == {9, 10}
    pts = selection_points(Selection(name="P", points=[1, 8]), m)
    assert np.allclose(np.sort(m.nodes[pts], axis=0), [[0, 0, 0], list(L)])
    assert not selection_tris(Selection(name="E", edges=[1]), m).any()


def test_mesh_file_keeps_the_curves_and_points(tmp_path):
    m = box_mesh(L, (1, 2, 1))
    m.save(tmp_path / "m.npz")
    r = Mesh.load(tmp_path / "m.npz")
    assert np.array_equal(r.edges, m.edges) and np.array_equal(r.edge_id, m.edge_id)
    assert np.array_equal(r.vertex_node, m.vertex_node) and np.array_equal(r.vertex_id, m.vertex_id)


def test_force_on_a_curve_and_on_points_has_the_resultant():
    m = box_mesh(L, (2, 2, 3))
    p = project([{"kind": "fixed", "selection": "F5"}],
                {"E": [{"kind": "force", "selection": "Top", "F": [0, 100.0, 0]}],
                 "P": [{"kind": "force", "selection": "Corners", "F": [30.0, 0, -60.0]}]})
    with_selection(p, name="Top", edges=[3])                # along x at (y, z) = (0, Lz)
    with_selection(p, name="Corners", points=[5, 6])
    dm = build(p, m, p.analyses[0])
    FE, FP = dm.F[:, 0].reshape(-1, 3), dm.F[:, 1].reshape(-1, 3)
    assert np.allclose(FE.sum(axis=0), [0, 100.0, 0], rtol=1e-12)
    on = np.abs(FE[:, 1]) > 0
    assert np.allclose(m.nodes[on][:, 1:], [0.0, 30.0])     # only the nodes of the curve
    assert np.allclose(FP.sum(axis=0), [30.0, 0, -60.0]) and np.count_nonzero(np.abs(FP).sum(axis=1)) == 2


def test_a_beam_held_on_an_edge_and_two_points():
    """A bar fixed along one bottom edge (hinge line) and a point: statics solves, the reactions balance the load."""
    m = box_mesh((40.0, 10.0, 10.0), (4, 1, 1))
    p = project([{"kind": "fixed", "selection": "Hinge"}, {"kind": "displacement", "selection": "Far", "uz": 0.0}],
                {"G": [{"kind": "pressure", "selection": "F6", "value": 0.1}]})
    with_selection(p, name="Hinge", edges=[5])              # along y at x = 0, z = 0
    with_selection(p, name="Far", points=[2, 4])            # the corners (Lx, 0, 0), (Lx, Ly, 0)
    r = static.solve(build(p, m, p.analyses[0]))
    total = sum(v[2] for v in r.reactions["G"].values())
    assert total == pytest.approx(0.1 * 400.0, rel=1e-10)
    assert r.equilibrium["G"] < 1e-10


def test_a_face_feature_on_an_edge_selection_is_refused():
    m = box_mesh(L, (1, 1, 1))
    p = project([{"kind": "fixed", "selection": "F5"}], {"P": [{"kind": "pressure", "selection": "E", "value": 1.0}]})
    with_selection(p, name="E", edges=[1])
    with pytest.raises(DiscretizationError, match="needs faces"):
        build(p, m, p.analyses[0])
    q = project([{"kind": "fixed", "selection": "E"}], {"P": []})
    with_selection(q, name="E", edges=[99])
    with pytest.raises(DiscretizationError, match="no curve"):
        build(q, m, q.analyses[0])


@pytest.mark.slow
def test_gmsh_mesh_has_the_curves_and_points_of_a_box(tmp_path):
    m = generate({"kind": "boxes", "boxes": [[0, 0, 0, 10, 20, 30]]}, {"size": 6.0}, tmp_path, tmp_path / "w")
    assert len(set(m.edge_id)) == 12 and len(m.vertex_node) == 8
    lengths = sorted(integrate.line_length(m.nodes, m.edges[m.edge_id == c]) for c in set(m.edge_id))
    assert np.allclose(lengths, [10] * 4 + [20] * 4 + [30] * 4, rtol=1e-9)
    corners = np.sort(m.nodes[m.vertex_node], axis=0)
    assert np.allclose(corners[0], 0) and np.allclose(corners[-1], [10, 20, 30])


def test_setup_check_knows_curve_and_point_selections(tmp_path):
    from feab.app import Session
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 20, 30]])
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=7.85e-9)
    m = box_mesh(L, (1, 1, 1))
    m.key = s._mesh_key("default")
    s._meshes["default"] = m
    s.run("add_selection", name="Hinge", edges=[5])
    s.run("add_selection", name="Tip", points=[8])
    s.run("add_selection", name="Ghost", edges=[99])
    s.run("add_analysis", name="S", type="static")
    s.run("add_support", analysis="S", kind="fixed", selection="Hinge")
    s.run("add_support", analysis="S", kind="displacement", selection="Ghost", uz=0.0)
    s.run("add_load", analysis="S", case="L", kind="force", selection="Tip", F=[0, 0, -10.0])
    rows = s.run("check_setup", analysis="S")
    empty = [r["item"] for r in rows if r["code"] == "selection_empty"]
    assert empty == ["selection 'Ghost'"]
