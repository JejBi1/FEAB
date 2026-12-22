"""Open weld root of the FE weld (Weld.open_root, feab/mesh/split.py, weld_assessment.open_root_pieces, discrete.build).

No Gmsh: structured tet10 meshes. A wide T-joint: flange 60 x 100 x 10 (z 0 ... 10), web 20 x 100 x 30 (x 20 ... 40,
z 10 ... 40), element 2.5 x 10 x 5 mm, two fillet welds a = 3 (leg 4.24 mm) along y at x = 20 and x = 40. With the
open root the contact is bonded in two strips of 5 mm (the face columns within the leg of the lines); the middle 10 mm
of the web footprint is open. The flange bottom is clamped, the loads act on the web top.
"""
import dataclasses as dc
import math
from pathlib import Path

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.analyses import modal, static
from feab.discrete import Context, DiscretizationError, build
from feab.kernel.recovery import recover
from feab.mesh import MeshError, split
from feab.model import Analysis, LoadCase, Plane, Project, Selection, load_feature
from feab.post import weld_assessment as wa
from tests.helpers import box_mesh
from tests.test_weld_hot_spot import _carve

A, L, X0, X1 = 3.0, 100.0, 20.0, 40.0
LOADS = {"Shear": [0.0, 10000.0, 0.0], "Tension": [0.0, 0.0, 20000.0], "Lateral": [5000.0, 0.0, 0.0]}


def wide_t_joint():
    m = box_mesh((60.0, L, 40.0), (24, 10, 8))
    c = m.nodes[m.tets[:, :4]].mean(axis=1)
    keep = (c[:, 2] < 10.0) | ((c[:, 0] > X0) & (c[:, 0] < X1))
    return _carve(m, keep, lambda cc: cc[:, 2] > 10.0, ["Flange", "Web"], "wide_t_joint")


def project(open_root=True, welds_=None, cases=tuple(LOADS)) -> Project:
    p = Project.from_json('{"materials": [{"name": "S235", "E": 210000.0, "nu": 0.3, "Re": 235.0, "Rm": 360.0}]}')
    p.selections = [Selection("Base", plane=Plane((0, 0, 0), (0, 0, 1))),
                    Selection("Top", parts=["Web"], plane=Plane((0, 0, 40), (0, 0, 1)))]
    if welds_ is None:
        welds_ = [{"name": f"W{i + 1}", "parts": ["Web", "Flange"], "a": A, "lines": [[[x, 0, 10], [x, L, 10]]],
                   "segments": 10, "open_root": open_root} for i, x in enumerate((X0, X1))]
    a = Analysis("S", supports=[load_feature({"kind": "fixed", "selection": "Base"})],
                 connections=[load_feature({"kind": "weld", **w}) for w in welds_],
                 cases=[LoadCase(k, [load_feature({"kind": "force", "selection": "Top", "F": LOADS[k]})]) for k in cases])
    p.analyses = [a]
    return p


def solve(p, m):
    a = p.analyses[0]
    dm = build(p, m, a)
    r = static.solve(dm)
    return dm, r, wa.assess(p, m, a, dm, r)


@pytest.fixture(scope="module")
def mesh():
    return wide_t_joint()


@pytest.fixture(scope="module")
def runs(mesh):
    return {root: solve(project(root), mesh) for root in (True, False)}


def _seg_mean(out, w, case, key):
    return float(np.mean([s[key] for s in out["welds"][w]["cases"][case]["segments"]]))


# ------------------------------------------------------------------------------------------------ the split itself
def test_duplicate_apply_and_alias_on_two_boxes():
    m = box_mesh((2.0, 2.0, 2.0), (2, 2, 2))
    c = m.nodes[m.tets[:, :4]].mean(axis=1)
    m = dc.replace(m, tet_part=(c[:, 2] > 1.0).astype(np.int32), part_names=["Low", "High"])
    tp = np.full((len(m.tris), 2), -1, np.int32)
    tp[:, 0] = (m.nodes[m.tris[:, :3]].mean(axis=1)[:, 2] > 1.0)
    m = dc.replace(m, tri_parts=tp)
    mid = np.nonzero(np.isclose(m.nodes[:, 2], 1.0) & (m.nodes[:, 0] < 1.0 - 1e-9))[0]    # half of the interface
    new, alias, part, share = split.duplicate(m, [(1, mid)])
    assert not len(share)
    n = len(m.nodes)
    assert len(new.nodes) == n + len(mid) and np.array_equal(alias, mid) and (part == 1).all()
    assert np.array_equal(new.nodes[n:], m.nodes[mid])
    hi = new.tets[new.tet_part == 1]
    assert not np.isin(hi, mid).any() and np.isin(np.arange(n, n + len(mid)), hi).all()      # High uses the copies only
    assert np.array_equal(new.tets[new.tet_part == 0], m.tets[m.tet_part == 0])               # Low is unchanged
    side = (new.tri_parts[:, 0] == 1)
    assert not np.isin(new.tris[side], mid).any()                                             # outer faces of High renumbered
    assert np.array_equal(split.node_alias(n, alias)[new.tets], m.tets)                       # alias maps every node back
    again = split.apply(m, alias, part)
    assert np.array_equal(again.tets, new.tets) and np.array_equal(again.tris, new.tris) and again.key == new.key
    with pytest.raises(MeshError, match="twice"):
        split.duplicate(m, [(1, mid), (1, mid[:1])])
    with pytest.raises(MeshError, match="not a node of part"):
        split.duplicate(m, [(1, np.nonzero(m.nodes[:, 2] == 0.0)[0])])
    # values of the unsplit mesh on the split mesh (for example the temperatures of a heat analysis without welds)
    ctx = Context(Project(), new, 1)
    ctx.split_alias = alias
    T = np.arange(n, dtype=float)
    assert np.array_equal(ctx.on_mesh(T), np.concatenate([T, T[mid]]))
    assert ctx.on_mesh(np.zeros(len(new.nodes))).shape == (len(new.nodes),)


# ------------------------------------------------------------------------------------------------ the open root
def test_open_root_bonds_only_the_strips(runs, mesh):
    dm, r, out = runs[True]
    info = dm.info["open_root"]
    pair = info["pairs"][0]
    assert pair["contact_area_mm2"] == pytest.approx(20.0 * L) and pair["bonded_area_mm2"] == pytest.approx(10.0 * L)
    assert pair["strip_width_mm"] == pytest.approx([math.sqrt(2) * A] * 2)
    n = len(mesh.nodes)
    assert len(dm.nodes) == n + info["duplicated_nodes"] == info["mesh_nodes"] + 147       # 3 x 21 + 4 x 21 opened nodes
    extra = np.asarray(info["original_of_extra"])
    assert np.array_equal(dm.nodes[n:], mesh.nodes[extra])
    x = mesh.nodes[extra]
    assert np.allclose(x[:, 2], 10.0) and (x[:, 0] > 25.0 - 1e-9).all() and (x[:, 0] < 35.0 + 1e-9).all()
    assert r.U.shape[0] == len(dm.nodes) and out["open_root"]["duplicated_nodes"] == 147
    assert out["welds"]["W1"]["root"] == "open" and "open root" in out["limitation"]
    # the opened area carries nothing: the forces of the web elements at the copies are 0 (free nodes without a load)
    sm = split.model_mesh(mesh, dm)
    mA = sm.tet_part == 1
    U = r.U.reshape(len(dm.nodes) * 3, -1)
    FA = recover(sm.nodes, sm.tets[mA], dm.mat_of[mA], dm.Ctab, U)[1].reshape(len(dm.nodes), 3, -1)
    assert np.abs(FA[n:]).max() < 1e-9 * 20000.0


def test_bonded_root_carries_load_through_the_middle_of_the_contact(runs, mesh):
    dm, r, out = runs[False]
    assert "split_alias" not in dm.arrays and len(dm.nodes) == len(mesh.nodes) and "open_root" not in dm.info
    assert out["welds"]["W1"]["root"] == "bonded"
    mA = mesh.tet_part == 1
    k = list(r.case_names).index("Tension")
    FA = recover(mesh.nodes, mesh.tets[mA], dm.mat_of[mA], dm.Ctab, r.U[:, :, [k]].reshape(-1, 1))[1].reshape(-1, 3)
    x = mesh.nodes
    middle = np.isclose(x[:, 2], 10.0) & (x[:, 0] > 25.0 + 1e-9) & (x[:, 0] < 35.0 - 1e-9) & np.isin(
        np.arange(len(x)), mesh.tets[mA])
    share = -FA[middle, 2].sum() / 20000.0
    assert share == pytest.approx(0.4135, abs=1e-3)              # 41 % of the tension goes through the middle half


def test_force_along_the_weld_is_f_over_2_a_l_and_equilibrium(runs):
    for root in (True, False):
        _, r, out = runs[root]
        cs = [out["welds"][w]["cases"]["Shear"] for w in ("W1", "W2")]
        assert -sum(c["F_weld_N"][1] for c in cs) == pytest.approx(10000.0, rel=1e-9)
        tp = [s["tau_par"] for c in cs for s in c["segments"]]
        assert abs(np.mean(tp)) == pytest.approx(10000.0 / (2 * A * L), rel=1e-9)
        for cn in LOADS:
            for w in ("W1", "W2"):
                c = out["welds"][w]["cases"][cn]
                assert c["ok"], c["self_check"]
                assert any(x["name"].startswith("equilibrium of Web") for x in c["self_check"])
            assert r.equilibrium[cn] < 1e-9
        tot = np.add(out["welds"]["W1"]["cases"]["Tension"]["F_weld_N"], out["welds"]["W2"]["cases"]["Tension"]["F_weld_N"])
        assert np.allclose(tot, [0.0, 0.0, -20000.0], rtol=0, atol=1e-6 * 20000.0)


def test_measured_line_forces_open_against_bonded(runs):
    """Regression of the measured values (docs, connections.md weld / Validation): the distribution along the line
    under shear hardly changes; the in-plane f_o under tension grows (it is not an effect of the bonded middle)."""
    o, b = runs[True][2], runs[False][2]
    assert _seg_mean(b, "W1", "Tension", "f_o_N_mm") == pytest.approx(11.19, rel=2e-3)
    assert _seg_mean(o, "W1", "Tension", "f_o_N_mm") == pytest.approx(16.00, rel=2e-3)
    assert _seg_mean(o, "W1", "Tension", "f_n_N_mm") == pytest.approx(100.04, rel=2e-3)
    assert _seg_mean(b, "W1", "Lateral", "f_n_N_mm") == pytest.approx(101.73, rel=2e-3)
    assert _seg_mean(o, "W1", "Lateral", "f_n_N_mm") == pytest.approx(94.13, rel=2e-3)
    fl_o = [s["f_l_N_mm"] for s in o["welds"]["W1"]["cases"]["Shear"]["segments"]]
    fl_b = [s["f_l_N_mm"] for s in b["welds"]["W1"]["cases"]["Shear"]["segments"]]
    assert np.abs(np.subtract(fl_o, fl_b)).max() < 3.5                              # N/mm, of a peak of 62 N/mm (3.3)


def test_bonded_root_is_the_model_without_welds(mesh):
    """open_root False: the weld does not change the model (as before the open root)."""
    p = project(False)
    dm, r, _ = solve(p, mesh)
    q = project(welds_=[])
    q.analyses[0].connections = []
    r0 = static.solve(build(q, mesh, q.analyses[0]))
    assert np.array_equal(r.U, r0.U)


def test_no_mechanism_and_the_mass_counts_once(mesh):
    f, mass = {}, {}
    for root in (True, False):
        p = project(root, cases=())
        a = p.analyses[0]
        a.type, a.settings = "modal", {"modes": 4.0}
        dm = build(p, mesh, a, "structural", None, {**modal.SETTINGS, **a.settings})
        res = modal.solve(dm)
        assert not np.asarray(res.rigid).any()
        f[root], mass[root] = np.asarray(res.frequencies), np.asarray(res.total_mass[:3])
    assert np.allclose(mass[True], mass[False], rtol=1e-12)
    assert (f[True] < f[False] * (1 + 1e-9)).all() and (f[True] > 0.9 * f[False]).all()   # measured -0.9 ... -7 %


def test_a_linked_analysis_gets_the_same_split_mesh(runs, mesh):
    p = project(True)
    p.analyses.append(Analysis("B", type="buckling", links={"base_state": "S"}))
    dm = build(p, mesh, p.analyses[1], "structural", None, None, False)
    assert len(dm.nodes) == len(runs[True][0].nodes)
    assert np.array_equal(dm.arrays["split_alias"], runs[True][0].arrays["split_alias"])


def test_butt_weld_without_width_bonds_the_whole_contact_and_mixed_roots_are_refused(mesh):
    welds_ = [{"name": "B", "parts": ["Web", "Flange"], "a": 20.0, "type": "butt", "lines": [[[X0, 0, 10], [X0, L, 10]]]}]
    dm = build(project(welds_=welds_, cases=("Tension",)), mesh, project(welds_=welds_, cases=("Tension",)).analyses[0])
    assert len(dm.nodes) == len(mesh.nodes) and "split_alias" not in dm.arrays
    mixed = [{"name": f"W{i}", "parts": ["Web", "Flange"], "a": A, "lines": [[[x, 0, 10], [x, L, 10]]], "open_root": o}
             for i, (x, o) in enumerate(((X0, True), (X1, False)))]
    p = project(welds_=mixed, cases=("Tension",))
    with pytest.raises(DiscretizationError, match="open_root must be the same"):
        build(p, mesh, p.analyses[0])


def test_session_assess_welds_on_the_split_mesh(tmp_path, mesh):
    from feab.app.session import Session
    s = Session(project(True, cases=("Shear",)), workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 60, 100, 10], [20, 0, 10, 20, 100, 30]])
    m = dc.replace(mesh)
    m.key = s._mesh_key()
    s._mesh = m
    out = s.run("assess_welds", analysis="S")
    assert out["open_root"]["duplicated_nodes"] == 147 and out["welds"]["W2"]["cases"]["Shear"]["ok"]
    assert len(s.results("S").U) == len(mesh.nodes) + 147


def test_calculix_cross_check_of_the_split_model(runs, tmp_path):
    from feab.backends import calculix
    if calculix.find_ccx() is None:
        pytest.skip("CalculiX (ccx) not found: set FEAB_CCX")
    dm, r, _ = runs[True]
    out = calculix.cross_check(dm, r, "static", Path(tmp_path) / "ccx", title="open root")
    assert out["agrees"], out["worst"]
