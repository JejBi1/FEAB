"""Contact on the open weld root in the CalculiX analyses nonlinear_static and nonlinear_dynamic (Weld.root_contact,
feab_plugins/weld.py).

No Gmsh: a small structured tet10 T-joint, flange 60 x 20 x 10 (z 0 ... 10), web 20 x 20 x 30 (x 20 ... 40), elements
5 x 10 x 5 mm, ONE fillet weld a = 3 along y at x = 20: the contact is bonded in the column x 20 ... 25, the web footprint
x 25 ... 40 is the open root. Flange bottom clamped, the web top pushed (Push) and then pulled (Pull) by 20 kN.

References: without the root contact the copied root nodes of the web move into the flange under Push; with it the
penetration is the penalty overclosure p / K, and the web is in equilibrium: the force of the root contact pair + the
force through the bonded strip = the load (static equilibrium of the web). Under Pull the root opens: no pressure, and
the results equal those without the root contact."""
import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.analyses import nonlinear_dynamic as nld
from feab.analyses import nonlinear_static as nls
from feab.backends import calculix
from feab.discrete import build
from feab.mesh import split
from feab.model import Analysis, LoadCase, Plane, Project, Selection, load_feature
from feab.model.schema import dump
from feab.post.bolt_assessment import CaseState
from tests.helpers import box_mesh, carve

CCX = calculix.find_ccx()
needs_ccx = pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not found: set FEAB_CCX")
F, X0, X1 = 20000.0, 20.0, 40.0


def t_joint():
    m = box_mesh((60.0, 20.0, 40.0), (12, 2, 8))
    c = m.nodes[m.tets[:, :4]].mean(axis=1)
    keep = (c[:, 2] < 10.0) | ((c[:, 0] > X0) & (c[:, 0] < X1))
    return carve(m, keep, lambda cc: cc[:, 2] > 10.0, ["Flange", "Web"], "weld_root_contact")


def model(mesh, root_contact: bool, kind="nonlinear_static", cases=(("Push", -1.0), ("Pull", 1.0)), curve=None, **settings):
    p = Project.from_json('{"materials": [{"name": "S235", "E": 210000.0, "nu": 0.3, "rho": 7.85e-9}]}')
    p.selections = [Selection("Base", plane=Plane((0, 0, 0), (0, 0, 1))),
                    Selection("Top", parts=["Web"], plane=Plane((0, 0, 40), (0, 0, 1)))]
    weld = {"kind": "weld", "name": "W1", "parts": ["Web", "Flange"], "a": 3.0, "lines": [[[X0, 0, 10], [X0, 20, 10]]],
            "root_contact": root_contact}
    load = {"kind": "force", "selection": "Top", **({"curve": curve} if curve else {})}
    a = Analysis("N", type=kind, supports=[load_feature({"kind": "fixed", "selection": "Base"})],
                 connections=[load_feature(weld, "N", "connection")],
                 cases=[LoadCase(k, [load_feature({**load, "F": [0, 0, s * F]})]) for k, s in cases])
    a.settings = settings or {"initial_increment": 0.5, "max_increment": 1.0}
    p.analyses = [a]
    mod = nls if kind == "nonlinear_static" else nld
    dm = build(p, mesh, a, "structural", None, {**mod.SETTINGS, **a.settings})
    dm.info["material_data"] = {m.name: dump(m) for m in p.materials}
    return dm


def root_nodes(mesh, dm):
    """(copies, their original nodes) of the open root: the extra nodes of the web on z = 10."""
    n0 = len(mesh.nodes)
    alias = np.asarray(dm.arrays["split_alias"])
    on = np.isclose(dm.nodes[n0:, 2], 10.0)
    return n0 + np.nonzero(on)[0], alias[on]


@pytest.fixture(scope="module")
def runs():
    mesh = t_joint()
    out = {}
    for rc in (False, True):
        dm = model(mesh, rc)
        out[rc] = (dm, nls.solve(dm))
    return mesh, out


def test_the_root_pair_is_written_only_with_root_contact():
    mesh = t_joint()
    dm = model(mesh, True)
    (c,) = dm.info["contacts"]
    assert c["weld_root"] == ["Web", "Flange"] and c["welds"] == ["W1"] and c["mu"] == 0.0
    copies, _ = root_nodes(mesh, dm)
    assert set(copies.tolist()) <= set(dm.arrays["ct0_n"].tolist())        # every copied root node is a slave node
    assert len(dm.arrays["ct0_s"]) == len(dm.arrays["ct0_m"]) == 3 * 2 * 2   # 3 x 2 open face quads, 2 tris each
    assert "contacts" not in model(mesh, False).info


@needs_ccx
def test_push_the_root_contact_stops_the_penetration_and_carries_the_load(runs):
    mesh, out = runs
    gaps = {}
    for rc, (dm, r) in out.items():
        copies, orig = root_nodes(mesh, dm)
        gaps[rc] = r.U[copies, 2, 0] - r.U[orig, 2, 0]                       # > 0 = open, < 0 = penetration
    assert gaps[False].min() < -1e-3                                         # the open root passes through
    dm, r = out[True]
    p_max = r.contact["contact_pressure"][:, 0].max()
    K = r.info["contacts"][0]["K"]
    assert -gaps[True].min() < 2 * p_max / K < 1e-3 * -gaps[False].min()   # only the penalty overclosure is left
    # equilibrium of the web: force through the root contact (at the copies) + force through the bonded strip = load
    sm = split.model_mesh(mesh, dm)
    iw = sm.part_index("Web")
    web = np.unique(sm.tets[sm.tet_part == iw])
    on = web[np.isclose(sm.nodes[web, 2], 10.0)]
    cs = CaseState(sm, dm, r, [0])
    F_strip, F_root = (cs.forces_at(nd, iw)[:, 2, 0].sum() for nd in (on[on < len(mesh.nodes)], on[on >= len(mesh.nodes)]))
    assert F_strip + F_root == pytest.approx(F, rel=1e-5) and F_root > 0.6 * F    # the root carries most of the push
    # the pair force of ccx (CF): the force at the copies + a part at the root line, where the slave and master faces
    # share their nodes (self-equilibrated there): 1.7 % on this coarse mesh
    Fc = r.info["contacts"][0]["forces"][r.case_names[0]]
    assert Fc["normal_N"] == pytest.approx(F_root, rel=0.025) and Fc["tangential_N"] < 1e-4 * F
    assert max(r.equilibrium.values()) < 1e-4
    assert r.info["weld_root_contact"] == {"Root Web - Flange": {"parts": ["Web", "Flange"], "welds": ["W1"]}}
    assert "weld_root_contact" not in out[False][1].info


@needs_ccx
def test_pull_the_root_opens_no_pressure_and_the_same_results(runs):
    _, out = runs
    r0, r1 = out[False][1], out[True][1]
    assert r1.contact["contact_pressure"][:, 1].max() == 0.0
    assert r1.info["contacts"][0]["forces"][r1.case_names[1]]["normal_N"] < 1e-6 * F
    u0, u1 = r0.U[:, :, 1], r1.U[:, :, 1]
    assert np.abs(u1 - u0).max() < 1e-4 * np.abs(u0).max()


@needs_ccx
def test_the_root_contact_in_nonlinear_dynamic_ends_at_the_static_state(runs):
    """The push as a slow ramp (0.4 ms, about 20 periods of the web) held for 0.1 ms: the root pair carries at the end what
    it carries in nonlinear_static, and the root nodes stay out of the flange; without the pair they pass through it."""
    mesh, out = runs
    r0 = out[True][1]
    static = r0.info["contacts"][0]["forces"][r0.case_names[0]]["normal_N"]
    gap = {}
    for rc in (False, True):
        dm = model(mesh, rc, "nonlinear_dynamic", (("Push", -1.0),), {"shape": "ramp", "duration": 4e-4},
                   end_time=5e-4, time_step=1e-5)
        r = nld.solve(dm)
        copies, orig = root_nodes(mesh, dm)
        gap[rc] = (r.U[copies, 2, -1, 0] - r.U[orig, 2, -1, 0]).min()
    pair = r.info["contacts"][0]
    assert pair["forces"]["Push"]["normal_N"][-1] == pytest.approx(static, rel=0.02)
    assert gap[False] < -1e-3 and 0 < -gap[True] < 2 * r.contact["contact_pressure"][:, -1].max() / pair["K"]
