"""Zienkiewicz-Zhu error estimate: zero for an exactly represented field, decreasing with refinement, the session command."""
import numpy as np

from feab.analyses import static
from feab.discrete import build
from feab.kernel.recovery import recover
from feab.post.error_estimate import estimate, gauss_stress
from tests.helpers import box_mesh
from tests.test_section import bar_session
from tests.test_static import SYM, project


def solved(mesh, supports, loads):
    p = project(supports, loads)
    dm = build(p, mesh, p.analyses[0])
    return dm, static.solve(dm)


def zz(dm, r, k=0):
    return estimate(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, r.U[:, :, k].ravel(), r.S[:, :, k])


def test_gauss_stresses_equal_the_recovery_and_uniform_tension_has_no_error():
    m = box_mesh((10.0, 10.0, 20.0), (2, 2, 2))
    dm, r = solved(m, SYM, {"T": [{"kind": "pressure", "selection": "F6", "value": -50.0}]})
    sig, w = gauss_stress(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, r.U[:, :, 0].ravel())
    assert np.allclose(sig[..., 2], 50.0, rtol=1e-9) and np.isclose(w.sum(), 2000.0)
    S, _ = recover(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, r.U[:, :, 0].reshape(-1, 1))
    assert np.allclose(S[:, :, 0], r.S[:, :, 0])
    e = zz(dm, r)
    assert e["eta"] < 1e-9 and e["node_eta"].max() < 1e-6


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
