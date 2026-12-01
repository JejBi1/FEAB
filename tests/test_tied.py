"""Tied (bonded) contact of non-conforming meshes (feab_plugins/tied.py).

References: matching meshes reproduce the uniform stress exactly; on non-matching meshes the node-to-surface tie holds
the linear displacement exactly but its force transfer is not variationally consistent (not a mortar method), so the
patch test is passed only in the limit: the stiffness error of a uniaxial bar falls like 1 / n with the mesh and the
stress disturbance stays at the interface. A cantilever of two blocks glued in the middle bends like the one-piece
cantilever."""
import numpy as np
import pytest

from feab.analyses import modal, nonlinear_static as nls, static
from feab.backends import calculix
from feab.discrete import DiscretizationError, build
from feab.model import Analysis, LoadCase, Project, Selection, load_feature
from tests.helpers import box_mesh, two_blocks

E, NU = 210000.0, 0.3


def model(supports, loads, mesh, tied=None, kind="static", nsel=12):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r, "rho": 7.85e-9}]}' % (E, NU))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, nsel + 1)]
    a = Analysis(name="A", type=kind, supports=[load_feature(s) for s in supports],
                 cases=[LoadCase(name="L", loads=[load_feature(x) for x in loads])])
    if tied:
        a.connections = [load_feature({"kind": "tied", **tied}, "A", "connection")]
    p.analyses = [a]
    return p, build(p, mesh, a)


ROLLERS = [{"kind": "displacement", "selection": "F5", "uz": 0.0}, {"kind": "displacement", "selection": "F1", "ux": 0.0},
           {"kind": "displacement", "selection": "F3", "uy": 0.0}, {"kind": "displacement", "selection": "F7", "ux": 0.0},
           {"kind": "displacement", "selection": "F9", "uy": 0.0}]


def _uniaxial(lower, upper, slave="F11", master="F6", p_=50.0):
    _, dm = model(ROLLERS, [{"kind": "pressure", "selection": "F12", "value": p_}], two_blocks(lower, upper),
                  {"slave": slave, "master": master})
    r = static.solve(dm)
    top = np.isclose(dm.nodes[:, 2], 20.0)
    return dm, r, abs(r.U[top, 2, 0].mean() / (-p_ * 20.0 / E) - 1.0)


def test_matching_meshes_tied_are_exact():
    dm, r, err = _uniaxial((2, 2, 2), (2, 2, 2))
    assert err < 1e-12 and r.S[:, 2, 0] == pytest.approx(np.full(len(dm.nodes), -50.0), abs=1e-9)
    assert max(r.equilibrium.values()) < 1e-12


def test_non_matching_interface_converges_and_stays_local():
    """Lower 2 x 2, upper 3 x 3 elements on the interface (refined together): the stiffness error of the bar 0.24 %,
    0.12 %, 0.08 % (about 1 / n); with the coarse side as the slave about 4 x larger; away from the interface (|z - 10| >
    2.5 mm) the stress is uniform to 1.5 %; equilibrium to round-off."""
    errs = [_uniaxial(lo, up)[2] for lo, up in (((2, 2, 2), (3, 3, 2)), ((4, 4, 4), (6, 6, 4)), ((6, 6, 6), (9, 9, 6)))]
    assert errs[0] < 3e-3 and errs[1] < 0.6 * errs[0] and errs[2] < 0.75 * errs[1]
    assert _uniaxial((2, 2, 2), (3, 3, 2), "F6", "F11")[2] > 2 * errs[0]      # put the finer mesh on the slave side
    dm, r, _ = _uniaxial((4, 4, 4), (6, 6, 4))
    far = np.abs(dm.nodes[:, 2] - 10.0) > 2.5
    assert r.S[far, 2, 0] == pytest.approx(np.full(far.sum(), -50.0), rel=0.015)
    assert max(r.equilibrium.values()) < 1e-9


def test_glued_cantilever_bends_like_one_piece():
    """Cantilever 10 x 10 x 20 (two cubes, 2 x 2 x 2 and 3 x 3 x 2 elements, glued at z = 10), tip load across: the tip
    deflection within 2 % of the cantilever meshed in one piece (3 x 3 x 4), the first frequency within 2 %."""
    F = 1000.0
    _, dm = model([{"kind": "fixed", "selection": "F5"}], [{"kind": "force", "selection": "F12", "F": [F, 0, 0]}],
                  two_blocks((3, 3, 4), (4, 4, 4)), {"slave": "F11", "master": "F6"})
    u = static.solve(dm).U[:, 0, 0].max()
    _, dm1 = model([{"kind": "fixed", "selection": "F5"}], [{"kind": "force", "selection": "F6", "F": [F, 0, 0]}],
                   box_mesh((10.0, 10.0, 20.0), (3, 3, 8)), nsel=6)
    u1 = static.solve(dm1).U[:, 0, 0].max()
    assert u == pytest.approx(u1, rel=0.02)
    p, _ = model([{"kind": "fixed", "selection": "F5"}], [], two_blocks((3, 3, 4), (4, 4, 4)), {"slave": "F11", "master": "F6"})
    a = p.analyses[0]
    a.type, a.settings = "modal", {"modes": 2}
    f = modal.solve(build(p, two_blocks((3, 3, 4), (4, 4, 4)), a)).frequencies
    p1, _ = model([{"kind": "fixed", "selection": "F5"}], [], box_mesh((10.0, 10.0, 20.0), (3, 3, 8)), nsel=6)
    a1 = p1.analyses[0]
    a1.type, a1.settings = "modal", {"modes": 2}
    f1 = modal.solve(build(p1, box_mesh((10.0, 10.0, 20.0), (3, 3, 8)), a1)).frequencies
    assert f[0] == pytest.approx(f1[0], rel=0.02)


def test_far_nodes_are_not_tied_and_refusals():
    shifted = two_blocks()
    up = np.arange(len(shifted.nodes)) >= len(box_mesh((10, 10, 10), (2, 2, 2)).nodes)
    shifted.nodes[up, 2] += 4.0                                    # a 4 mm gap: beyond the default 0.5 x 5.7 mm
    with pytest.raises(DiscretizationError, match="no slave node lies within"):
        model(ROLLERS, [], shifted, {"slave": "F11", "master": "F6"})
    _, dm = model(ROLLERS, [{"kind": "pressure", "selection": "F12", "value": 1.0}], shifted,
                  {"slave": "F11", "master": "F6", "tolerance": 4.5})
    assert len(dm.arrays["con_dep"]) > 0                            # the gap is bridged with a larger tolerance
    with pytest.raises(Exception, match="two different"):
        load_feature({"kind": "tied", "slave": "F1", "master": "F1"}, "A", "connection")


@pytest.mark.skipif(calculix.find_ccx() is None, reason="CalculiX (ccx) not found")
def test_tied_interface_in_calculix_equals_the_own_static():
    p, dm = model(ROLLERS, [{"kind": "pressure", "selection": "F12", "value": 50.0}], two_blocks(),
                  {"slave": "F11", "master": "F6"})
    r0 = static.solve(dm)
    a = p.analyses[0]
    a.type = "nonlinear_static"
    r = nls.solve(build(p, two_blocks(), a, "structural", None, dict(nls.SETTINGS)))
    assert r.U[:, :, 0] == pytest.approx(r0.U[:, :, 0], abs=2e-6 * np.abs(r0.U).max())
