"""Topology optimization (SIMP, analysis type `topology`) on a cantilever block: the volume constraint holds, the compliance
falls from the first iteration, the material goes to the clamped root and the load path, the densities stay within
x_min ... 1, the session runs it and the viewer has the density field."""
import numpy as np
import pytest

from feab.analyses import static, topology
from feab.app import Session
from feab.discrete import build
from feab.model import Analysis, LoadCase, Project, Selection, load_feature
from tests.helpers import box_mesh


def model(**settings):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": 210000.0, "nu": 0.3}]}')
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    a = Analysis(name="T", type="topology", supports=[load_feature({"kind": "fixed", "selection": "F1"})],
                 cases=[LoadCase("Tip", [load_feature({"kind": "force", "selection": "F2", "F": [0, 0, -1000.0]})])],
                 settings={k: float(v) for k, v in settings.items()})
    p.analyses = [a]
    mesh = box_mesh((60.0, 10.0, 20.0), (12, 2, 4))
    return p, mesh, build(p, mesh, a, "structural", None, {**topology.SETTINGS, **a.settings})


def test_cantilever_layout():
    p, mesh, dm = model(volume_fraction=0.4, iterations=40)
    r = topology.solve(dm)
    t = r.info["topology"]
    from feab.kernel import integrate
    vol = integrate.tet_volumes(mesh.nodes, mesh.tets)
    assert (r.element_density * vol).sum() / vol.sum() == pytest.approx(0.4, abs=1e-6)
    assert r.compliance[-1] < 0.8 * r.compliance[0]
    assert r.element_density.min() >= 1e-3 - 1e-12 and r.element_density.max() <= 1.0
    c = mesh.nodes[mesh.tets[:, :4]].mean(axis=1)
    top_bottom = (c[:, 2] < 5) | (c[:, 2] > 15)                          # the flanges carry the bending
    assert r.element_density[top_bottom].mean() > r.element_density[~top_bottom].mean()
    # the solid design (volume fraction 1) is the static solution
    p1, _, dm1 = model(volume_fraction=1.0, iterations=1)
    r1, rs = topology.solve(dm1), static.solve(dm1)
    assert r1.U == pytest.approx(rs.U, rel=1e-9, abs=1e-12)
    assert t["iterations"] <= 40 and max(r.equilibrium.values()) < 1e-6


def test_session_and_refusals(tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 60, 10, 20]])
    s.run("add_material", name="Steel", E=210000.0, nu=0.3)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    m = box_mesh((60.0, 10.0, 20.0), (6, 1, 2))
    m.key = s._mesh_key()
    s._mesh = m
    s.run("add_analysis", name="T", type="topology", volume_fraction=0.5, iterations=5)
    s.run("add_support", analysis="T", kind="fixed", selection="F1")
    s.run("add_load", analysis="T", case="Tip", kind="force", selection="F2", F=[0, 0, -1000.0])
    s.run("solve", analysis="T")
    from feab.app.results_api import describe
    v = describe(s.results("T"), m.n_nodes)
    assert "density [-]" in v.fields and np.all(v.field("density [-]", 0) <= 1.0)
    with pytest.raises(Exception, match="volume_fraction"):
        topology.solve(model(volume_fraction=1.5)[2])


def test_float32_iterations_give_the_float64_design(monkeypatch):
    """Iterations with a float32 factor (+ refinement, as a large model) give the design of float64 iterations; the
    final design is solved in float64 again."""
    _, _, dm = model(volume_fraction=0.4, iterations=8)
    r64 = topology.solve(dm)
    monkeypatch.setattr(topology, "ITERATION_MIXED_GB", 0.0)
    r32 = topology.solve(dm)
    assert np.abs(r32.element_density - r64.element_density).max() < 1e-6
    assert r32.compliance == pytest.approx(r64.compliance, rel=1e-8)
    assert r32.info["plan"]["precision"] == "float64" and np.abs(r32.U - r64.U).max() < 1e-8 * np.abs(r64.U).max()
