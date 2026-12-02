"""FE weld as a line with a throat a (feab_plugins/weld.py, feab/post/weld_assessment.py, session command assess_welds).

No Gmsh: a structured tet10 T-joint. Flange 40 x 100 x 10 (z 0 ... 10), web 10 x 100 x 30 (x 15 ... 25, z 10 ... 40), one
conforming mesh (bonded contact z = 10). Two fillet welds a = 5, L = 100 along y at x = 15 and x = 25 (a double fillet,
the FEA Studio case W1). The flange bottom is clamped, the loads act on the web top.
"""
import dataclasses as dc
import math

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.analyses import static
from feab.analytic import welds
from feab.app.session import CommandError, Session
from feab.discrete import DiscretizationError, build
from feab.mesh import Mesh
from feab.mesh.transfer import FACES6
from feab.mesh.worker import TET_FACES, orient
from feab.model import Analysis, LoadCase, Plane, Project, Selection, load_feature
from feab.post import weld_assessment as wa
from tests.helpers import box_mesh

A, L, F_SHEAR, F_TENSION = 5.0, 100.0, 10000.0, 20000.0
LINE1 = [[15.0, 0.0, 10.0], [15.0, 100.0, 10.0]]
LINE2 = [[25.0, 0.0, 10.0], [25.0, 100.0, 10.0]]


def t_joint() -> Mesh:
    m = box_mesh((40.0, 100.0, 40.0), (8, 10, 8))
    c = m.nodes[m.tets[:, :4]].mean(axis=1)
    keep = (c[:, 2] < 10.0) | ((c[:, 0] > 15.0) & (c[:, 0] < 25.0))
    tets = m.tets[keep]
    used = np.unique(tets)
    new = np.full(len(m.nodes), -1, np.int64)
    new[used] = np.arange(len(used))
    nodes, tets = m.nodes[used], new[tets]
    part = (nodes[tets[:, :4]].mean(axis=1)[:, 2] > 10.0).astype(np.int32)      # 0 = Flange, 1 = Web
    f6 = np.array([[a, b, cc, *FACES6[k, 3:]] for k, (a, b, cc) in enumerate(TET_FACES)])
    tf = tets[:, f6].reshape(-1, 6)
    _, inv, cnt = np.unique(np.sort(tf[:, :3], axis=1), axis=0, return_inverse=True, return_counts=True)
    tris = tf[cnt[inv.ravel()] == 1]
    tris, tri_parts = orient(nodes, tets, part, tris)
    mesh = Mesh(nodes, tets, part, ["Flange", "Web"], tris, np.ones(len(tris), np.int32), tri_parts, key="t_joint")
    mesh.check()
    return mesh


def project(welds_: list[dict], cases=("Shear", "Tension")) -> Project:
    p = Project.from_json('{"materials": [{"name": "S235", "E": 210000.0, "nu": 0.3, "Re": 235.0, "Rm": 360.0}]}')
    p.selections = [Selection("Base", plane=Plane((0, 0, 0), (0, 0, 1))),
                    Selection("Top", parts=["Web"], plane=Plane((0, 0, 40), (0, 0, 1))),
                    Selection("WebSide1", parts=["Web"], plane=Plane((15, 0, 0), (1, 0, 0))),
                    Selection("FlangeTop", parts=["Flange"], plane=Plane((0, 0, 10), (0, 0, 1)))]
    loads = {"Shear": [0.0, F_SHEAR, 0.0], "Tension": [0.0, 0.0, F_TENSION]}
    a = Analysis("S", supports=[load_feature({"kind": "fixed", "selection": "Base"})],
                 connections=[load_feature({"kind": "weld", **w}) for w in welds_],
                 cases=[LoadCase(k, [load_feature({"kind": "force", "selection": "Top", "F": loads[k]})]) for k in cases])
    p.analyses = [a]
    return p


DOUBLE = [{"name": "W1", "parts": ["Web", "Flange"], "a": A, "lines": [LINE1], "segments": 10},
          {"name": "W2", "parts": ["Web", "Flange"], "a": A, "lines": [LINE2], "segments": 10}]


def solve_assess(p, m, cases=None):
    a = p.analyses[0]
    dm = build(p, m, a)
    r = static.solve(dm)
    return wa.assess(p, m, a, dm, r, cases), r


@pytest.fixture(scope="module")
def mesh():
    return t_joint()


@pytest.fixture(scope="module")
def double(mesh):
    return solve_assess(project(DOUBLE), mesh)[0]


def _mean(rows, key):
    return sum(r[key] * (r["s1_mm"] - r["s0_mm"]) for r in rows) / sum(r["s1_mm"] - r["s0_mm"] for r in rows)


# ------------------------------------------------------------------------------------------------ (a) along the weld
def test_force_along_the_weld_gives_tau_par_f_over_2_a_l(double):
    cs = [double["welds"][w]["cases"]["Shear"] for w in ("W1", "W2")]
    Fy = -sum(c["F_weld_N"][1] for c in cs)                   # force of the flange on the web = - the load
    assert Fy == pytest.approx(F_SHEAR, rel=1e-9)               # the two welds carry the whole load (statics)
    # double fillet: the mean tau_par of the two welds = F / (2 a L) = 10 MPa (FEA Studio W1)
    assert abs(_mean(cs[0]["segments"] + cs[1]["segments"], "tau_par")) == pytest.approx(F_SHEAR / (2 * A * L), rel=1e-9)
    for c in cs:                  # each weld about half (the Kuhn split of the cubes is not mirror symmetric about x = 20)
        assert -c["F_weld_N"][1] == pytest.approx(F_SHEAR / 2, rel=5e-3)
        assert c["ok"] and len(c["segments"]) == 10
    assert double["limitation"] and double["table"]


# ------------------------------------------------------------------------------------------------ (b) across the weld
def test_throat_of_a_45_deg_fillet_is_the_en_1993_hand_formula():
    f = 100.0                                                 # N/mm normal to the contact: sigma_perp = tau_perp = f / (sqrt 2 a)
    assert wa.throat_stresses(f, 0.0, 0.0, A, "fillet") == pytest.approx((f / (math.sqrt(2) * A),) * 2 + (0.0,), rel=1e-15)
    for fn, fo, fl in ((100.0, 0.0, 0.0), (0.0, 70.0, 0.0), (30.0, -40.0, 25.0)):
        own = wa.throat_stresses(fn, fo, fl, A, "fillet")
        # feab.analytic.welds.throat: folded stresses (sigma_x, tau_y, tau_z) with x = n, in-plane (y, z) = (o, e), side -1
        ref = welds.throat(np.array([fn, fo, fl]) / A, np.array([0.0, 1.0]), -1)
        assert own == pytest.approx(ref, rel=1e-14, abs=1e-14)
    assert wa.throat_stresses(100.0, 20.0, 30.0, 10.0, "butt") == (10.0, 2.0, 3.0)


def test_force_across_the_weld_splits_into_sigma_and_tau_perp(double):
    for w in ("W1", "W2"):
        c = double["welds"][w]["cases"]["Tension"]
        assert -c["F_weld_N"][2] == pytest.approx(F_TENSION / 2, rel=5e-3)   # B holds A down: f_n > 0 = tension of the weld
        rows = c["segments"]
        for r in rows:                                        # every segment by the hand formula of its line forces
            sp, tp, tl = wa.throat_stresses(r["f_n_N_mm"], r["f_o_N_mm"], r["f_l_N_mm"], A, "fillet")
            assert (r["sigma_perp"], r["tau_perp"], r["tau_par"]) == pytest.approx((sp, tp, tl), rel=1e-12)
        # mean over the line: the normal part is (sigma_perp + tau_perp) / 2 = f_n / (sqrt 2 a), f_n = F_n / L
        mean = 0.5 * (_mean(rows, "sigma_perp") + _mean(rows, "tau_perp"))
        assert mean == pytest.approx(-c["F_weld_N"][2] / (math.sqrt(2) * A * L), rel=1e-9)
        assert c["utilization"] > 0 and c["governing"]["governing"] in ("directional", "sigma_perp")


# ------------------------------------------------------------------------------------------------ (c) equilibrium
def test_segment_sums_and_the_equilibrium_of_the_attached_part(double, mesh):
    for w in ("W1", "W2"):
        for cn in ("Shear", "Tension"):
            c = double["welds"][w]["cases"][cn]
            names = [x["name"] for x in c["self_check"]]
            assert any(n.startswith("equilibrium of Web") for n in names) and c["ok"], c["self_check"]
            seg = np.sum([r["F_N"] for r in c["segments"]], axis=0)
            assert np.abs(seg - np.asarray(c["F_weld_N"])).max() < 1e-9 * F_TENSION
    tot = np.add(double["welds"]["W1"]["cases"]["Tension"]["F_weld_N"], double["welds"]["W2"]["cases"]["Tension"]["F_weld_N"])
    assert np.allclose(tot, double["welds"]["W1"]["cases"]["Tension"]["F_contact_N"], rtol=0, atol=1e-9 * F_TENSION)
    assert np.allclose(tot, [0.0, 0.0, -F_TENSION], rtol=0, atol=1e-7 * F_TENSION)


def test_edge_of_two_faces_equals_the_given_line(mesh):
    welds_ = [dict(DOUBLE[0], lines=[], edges=[["WebSide1", "FlangeTop"]]), DOUBLE[1]]
    out = solve_assess(project(welds_, ("Shear",)), mesh)[0]
    ref = solve_assess(project(DOUBLE, ("Shear",)), mesh)[0]
    a, b = out["welds"]["W1"]["cases"]["Shear"], ref["welds"]["W1"]["cases"]["Shear"]
    pts = np.asarray(out["welds"]["W1"]["lines"][0]["points"])
    assert np.allclose(pts[:, [0, 2]], [15.0, 10.0]) and np.ptp(pts[:, 1]) == pytest.approx(L)
    if pts[0, 1] > pts[-1, 1]:                                # the walk may start at either end
        a = dict(a, segments=a["segments"][::-1])
    assert np.allclose([r["F_N"] for r in a["segments"]], [r["F_N"] for r in b["segments"]], rtol=1e-9, atol=1e-6)


def test_strip_width_of_a_bonded_root_warns_that_it_carries_part_of_the_contact(mesh):
    welds_ = [dict(w, width=3.0, open_root=False) for w in DOUBLE]          # bonded root: the strip is only a filter
    out = solve_assess(project(welds_, ("Tension",)), mesh)[0]
    c = out["welds"]["W1"]["cases"]["Tension"]
    assert 0 < c["share_of_contact"] < 0.99 and any("strip" in x for x in c["warnings"])


def test_fatigue_rows_from_the_case_range(mesh):
    welds_ = [dict(w, fatigue={"spectrum": [[1.0, 2e6]], "fat_sigma": 36.0, "fat_tau": 80.0}) for w in DOUBLE]
    out = solve_assess(project(welds_, ("Shear",)), mesh)[0]
    r = out["welds"]["W1"]["cases"]["Shear"]["segments"][0]
    D = welds.damage([math.hypot(r["sigma_perp"], r["tau_perp"])], [2e6], 36.0, False, "EN 1993-1-9", 1.15) + \
        welds.damage([abs(r["tau_par"])], [2e6], 80.0, True, "EN 1993-1-9", 1.15)
    assert r["fatigue"]["D"] == pytest.approx(D, rel=1e-12)
    assert "fatigue" in {x["key"] for x in r["checks"]}


# ------------------------------------------------------------------------------------------------ (d) refusals
@pytest.mark.parametrize("line", [[[15.0, 0.0, 20.0], [15.0, 100.0, 20.0]],     # on the web side, above the contact
                                  [[20.0, 0.0, 10.0], [20.0, 100.0, 10.0]],     # inside the contact, not on its edge
                                  [[5.0, 0.0, 10.0], [5.0, 100.0, 10.0]]])      # on the flange top, beside the web
def test_a_line_that_is_not_on_the_contact_edge_is_refused(mesh, line):
    p = project([{"name": "W", "parts": ["Web", "Flange"], "a": A, "lines": [line]}], ("Shear",))
    with pytest.raises(DiscretizationError, match="not on the edge of the contact"):
        build(p, mesh, p.analyses[0])


def test_parts_that_do_not_touch_and_bad_inputs_are_refused(mesh):
    m = dc.replace(mesh, part_names=["Flange", "Web"])
    p = project([{"name": "W", "parts": ["Web", "Web2"], "a": A, "lines": [LINE1]}], ("Shear",))
    with pytest.raises(DiscretizationError, match="unknown part"):
        build(p, m, p.analyses[0])
    from feab.model import SchemaError
    for bad, msg in (({"parts": ["Web", "Web"], "a": A, "lines": [LINE1]}, "different"),
                     ({"parts": ["Web", "Flange"], "a": A}, "give the weld line")):
        with pytest.raises(SchemaError, match=msg):
            load_feature({"kind": "weld", **bad})


def test_session_command_and_its_refusal(tmp_path, mesh):
    s = Session(project(DOUBLE), workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 40, 100, 10], [15, 0, 10, 10, 100, 30]])
    m = dc.replace(mesh)
    m.key = s._mesh_key()
    s._mesh = m
    out = s.run("assess_welds", analysis="S", cases="Shear")
    assert out["cases"] == ["Shear"] and set(out["welds"]) == {"W1", "W2"}
    assert "assess_welds" in Session.commands()
    with pytest.raises(CommandError, match="unknown case"):
        s.run("assess_welds", analysis="S", cases="Nope")
