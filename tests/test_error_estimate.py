"""Zienkiewicz-Zhu error estimate: zero for an exactly represented field, decreasing with refinement, the session command."""
import numpy as np
import pytest

from feab.analyses import static
from feab.discrete import build
from feab.kernel.recovery import recover
from feab.post.error_estimate import _geometry, _stress, estimate_cases
from tests.helpers import box_mesh
from tests.test_section import bar_session
from tests.test_static import SYM, project


def solved(mesh, supports, loads):
    p = project(supports, loads)
    dm = build(p, mesh, p.analyses[0])
    return dm, static.solve(dm)


def zz(dm, r, k=0):
    return estimate_cases(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, [(r.U[:, :, k].ravel(), r.S[:, :, k], None)])[0]


def test_gauss_stresses_equal_the_recovery_and_uniform_tension_has_no_error():
    m = box_mesh((10.0, 10.0, 20.0), (2, 2, 2))
    dm, r = solved(m, SYM, {"T": [{"kind": "pressure", "selection": "F6", "value": -50.0}]})
    G, w = _geometry(dm.nodes, dm.tets)
    sig = _stress(G, dm.tets, dm.mat_of, dm.Ctab, r.U[:, :, 0].ravel())
    assert np.allclose(sig[..., 2], 50.0, rtol=1e-9) and np.isclose(w.sum(), 2000.0)
    S, _ = recover(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, r.U[:, :, 0].reshape(-1, 1))
    assert np.allclose(S[:, :, 0], r.S[:, :, 0])
    e = zz(dm, r)
    assert e["eta"] < 1e-9 and e["element_eta"].max() < 1e-6


def test_the_error_of_a_cantilever_decreases_with_refinement():
    etas = []
    for n in ((1, 1, 4), (2, 2, 8), (3, 3, 12)):
        dm, r = solved(box_mesh((10.0, 10.0, 100.0), n), [{"kind": "fixed", "selection": "F5"}],
                       {"T": [{"kind": "force", "selection": "F6", "F": [100.0, 0, 0]}]})
        etas.append(zz(dm, r)["eta"])
    assert etas[0] > etas[1] > etas[2] > 0
    assert etas[2] < 0.6 * etas[0]


def test_error_estimate_command_names_the_worst_elements(tmp_path):
    s = bar_session(tmp_path, [{"kind": "fixed", "selection": "F5"}], {"T": {"kind": "force", "selection": "F6", "F": [500.0, 0, 0]}})
    out = s.run("error_estimate", analysis="S", top=3)
    c = out["cases"]["T"]
    assert 0 < c["eta"] < 1 and len(c["worst"]) == 3
    assert c["worst"][0]["eta_e"] >= c["worst"][1]["eta_e"] >= c["worst"][2]["eta_e"]
    assert c["worst"][0]["centroid"][2] < 20.0              # the clamped end governs


@pytest.mark.slow
def test_adapt_mesh_refines_where_the_error_is_and_the_error_falls(tmp_path):
    from feab.app import CommandError, Session
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 20, 100]])
    s.run("set_mesh", size=10.0)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3)
    s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": [0, 0, 1]})
    s.run("add_selection", name="Tip", plane={"point": [0, 0, 100], "normal": [0, 0, 1]})
    s.run("add_analysis", name="S", type="static")
    s.run("add_support", analysis="S", kind="fixed", selection="Root")
    s.run("add_load", analysis="S", case="F", kind="force", selection="Tip", F=[0, 1000.0, 0])
    out = s.run("adapt_mesh", analysis="S", target=1e-3, cycles=2, spheres=8)
    rows = out["cycles"]
    assert len(rows) == 3 and not out["reached"] and out["spheres_added"] > 0
    assert rows[0]["eta"] > rows[1]["eta"] > rows[2]["eta"] and rows[2]["nodes"] > rows[0]["nodes"]
    sp = s.project_data().mesh.spheres
    assert len(sp) == out["spheres_added"] and min(c.center[2] for c in sp) < 30.0       # at the clamped end first
    assert s.state("S") == "up_to_date"                                                  # the refined mesh stays, solved
    done = s.run("adapt_mesh", analysis="S", target=0.9, cycles=3)
    assert done["reached"] and len(done["cycles"]) == 1                                  # already below: nothing to do
    with pytest.raises(CommandError, match="target"):
        s.run("adapt_mesh", analysis="S", target=2.0)
    s.close()
