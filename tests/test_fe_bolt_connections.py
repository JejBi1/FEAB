"""FE bolt as a connection: the list `Analysis.connections`, the thermal elongation of the bolt, and the mass of the head,
the nut and the washers (eigen analyses and acceleration loads).

No Gmsh: the structured two-plate assembly of tests/test_fe_bolt.py.
"""
import json

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.analyses import modal, static
from feab.analytic import fasteners as fs
from feab.app.session import CommandError, Session
from feab.discrete import DiscretizationError, build
from feab.kernel.constraints import rigid_mass
from feab.model import Analysis, LoadCase, Material, Project, SchemaError, Selection, load_feature
from feab_plugins.bolt import STEEL_DENSITY, fitting_pieces
from tests.test_fe_bolt import bolted_project, two_plates

RHO = 7.85e-9
BOLT = {"kind": "bolt", "head": "Head", "nut": "Nut", "d": 10.0, "bolt_class": "8.8", "preload": 10000.0, "name": "M10"}


# ------------------------------------------------------------------------------------------------ the connections list
def test_an_old_file_with_the_bolt_among_the_supports_is_moved_to_the_connections(tmp_path):
    p = bolted_project()
    data = json.loads(p.to_json())
    a = data["analyses"][0]
    a["supports"].insert(1, a.pop("connections")[0])                  # the layout of the first FEAB versions
    path = tmp_path / "old.feab.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    q = Project.open(path)
    assert [f.KIND for f in q.analyses[0].supports] == ["fixed", "fixed"]
    assert [f.KIND for f in q.analyses[0].connections] == ["bolt"]
    assert len(q.notes) == 1 and "moved from the supports to the connections" in q.notes[0]
    assert json.loads(q.to_json()) == json.loads(p.to_json())         # saved again: the new layout
    s = Session(workdir=tmp_path / "w", in_process=True)
    out = s.run("open", path=str(path))
    assert out["notes"] == q.notes
    assert "notes" not in Session(workdir=tmp_path / "w2", in_process=True).run("open", path=str(s.save(str(tmp_path / "new.feab.json"))))


def test_add_connection_graph_cache_key_and_the_refusals(tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 40, 40, 20]])
    s.run("add_material", name="Steel", E=210000.0)
    for name, rule in (("Head", {"faces": [6]}), ("Nut", {"faces": [5]}), ("Side", {"faces": [1]})):
        s.run("add_selection", name=name, **rule)
    s.run("add_analysis", name="S")
    s.run("add_support", analysis="S", kind="fixed", selection="Side")
    a = s.project.analysis("S")
    k0 = s._result_key(a)
    out = s.run("add_connection", analysis="S", kind="bolt", head="Head", nut="Nut", d=10.0, name="M10")
    assert out["kind"] == "bolt" and [f.KIND for f in a.connections] == ["bolt"] and len(a.supports) == 1
    assert s._result_key(a) != k0                                     # the result cache follows the connections
    card = s.run("project_graph")["analyses"][0]
    assert card["connections"] == [{"kind": "bolt", "name": "M10"}] and card["supports"] == 1
    with pytest.raises(SchemaError, match="unknown feature kind 'bolt' in support"):
        s.run("add_support", analysis="S", kind="bolt", head="Head", nut="Nut", d=10.0)
    with pytest.raises(SchemaError, match="unknown feature kind 'fixed' in connection"):
        s.run("add_connection", analysis="S", kind="fixed", selection="Side")
    assert "add_connection" in Session.commands()
    with pytest.raises(CommandError):
        s.run("add_connection", analysis="S")


def test_a_bolt_put_among_the_supports_by_code_is_refused():
    m = two_plates(n=(8, 8, 2))
    p = bolted_project()
    a = p.analyses[0]
    a.supports.append(a.connections.pop())
    with pytest.raises(DiscretizationError, match="is a connection"):
        build(p, m, a)


# ------------------------------------------------------------------------------------------------ temperature
def thermal_project(plate: Material, dT: float, F_V: float = 10000.0) -> Project:
    """The two plates with supports that allow the free thermal expansion: uz = 0 on the base strips, ux = 0 on x = 0,
    uy = 0 on y = 0; case "Heat" = all parts at 20 + dT degC; the bolt M10 8.8 (steel, alpha 11.5e-6)."""
    p = bolted_project(F_V=F_V)
    p.materials = [plate]
    p.selections += [Selection("X0", faces=[1]), Selection("Y0", faces=[3])]
    sup = [{"kind": "displacement", "selection": "Base1", "uz": 0.0}, {"kind": "displacement", "selection": "Base2", "uz": 0.0},
           {"kind": "displacement", "selection": "X0", "ux": 0.0}, {"kind": "displacement", "selection": "Y0", "uy": 0.0}]
    p.analyses = [Analysis("S", supports=[load_feature(s) for s in sup], connections=[load_feature(BOLT | {"preload": F_V})],
                           cases=[LoadCase("Heat", [load_feature({"kind": "uniform_temperature", "T": 20.0 + dT})])])]
    return p


@pytest.fixture(scope="module")
def plates():
    return two_plates(n=(8, 8, 2))


def solve_thermal(m, plate, dT):
    p = thermal_project(plate, dT)
    dm = build(p, m, p.analyses[0])
    r = static.solve(dm)
    return r, dm


def test_a_bolt_that_expands_with_its_plates_keeps_its_force(plates):
    dT = 100.0
    steel = Material("Steel", 210000.0, 0.3, RHO, alpha=11.5e-6)            # the alpha of the bolt class 8.8
    r, dm = solve_thermal(plates, steel, dT)
    bolt = dm.info["constraints"]["beams"][0]
    assert bolt["alpha_1_K"] == fs.strength_class("8.8").alpha == 11.5e-6
    g_th = r.info["bolts"]["thermal_elongation_mm"]["M10"]["Heat"]
    assert g_th == pytest.approx(11.5e-6 * bolt["L_mm"] * dT, rel=1e-12)    # alpha L dT_mean (uniform: dT)
    k_b = 1.0 / bolt["delta_S_mm_N"]                                     # the axial stiffness of the bolt (VDI delta_S)
    N = r.info["bolts"]["forces"]["M10"]["Heat"]["F_axial"]
    # the free expansion is stress free: the bolt and the rigid bearing faces expand with the plates (measured |N| 1e-10 N,
    # von Mises 2e-11 MPa); a bolt that did not expand would carry about k g_th = 8.1 kN, rigid faces that did not expand
    # gave 616 N (7.6 % of k g_th)
    assert abs(N) < 1e-9 * k_b * g_th and r.vm[:, 0].max() < 1e-6
    assert max(r.equilibrium.values()) < 1e-9
    assert r.info["bolts"]["forces"]["M10"]["Bolt preload"]["F_axial"] == pytest.approx(10000.0, rel=1e-9)
    assert r.info["thermal_strain"] and r.dT.shape[1] == 2 and not r.dT[:, 1].any()


def test_aluminium_plates_and_a_steel_bolt_change_the_preload_like_vdi_2230(plates):
    dT = 80.0
    alu = Material("AlMg3", 70000.0, 0.33, 2.7e-9, alpha=23e-6)
    r, dm = solve_thermal(plates, alu, dT)
    bolt = dm.info["constraints"]["beams"][0]
    L, F_V = bolt["L_mm"], 10000.0
    # VDI 2230-1 (5.4.2.3): dF_Vth = (alpha_S l_K - sum alpha_P l_P) dT / (delta_S + delta_P) with one plate material and
    # l_P = l_K = L. delta_S + delta_P of THIS FE model from its preload state: g = -F_V (delta_S + delta_P)
    g = r.info["bolts"]["gaps_mm"]["M10"]
    delta = -g / F_V
    dF = (11.5e-6 - 23e-6) * L * dT / delta
    N = r.info["bolts"]["forces"]["M10"]["Heat"]["F_axial"]
    assert N > 0                                                          # the plates expand more: the bolt gets tension
    # exact (measured 1e-14): the plates expand freely and the mismatch acts on the compliance of the joint
    assert N == pytest.approx(-dF, rel=1e-9) and N == pytest.approx(5678.36, rel=1e-5)
    assert max(r.equilibrium.values()) < 1e-9


# ------------------------------------------------------------------------------------------------ head, nut, washers
def hexagon_area(s):
    """Shoelace area of the regular hexagon with the width across flats s."""
    R = s / np.sqrt(3.0)                                                  # circumradius = side
    a = np.arange(6) * np.pi / 3
    x, y = R * np.cos(a), R * np.sin(a)
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def test_the_fitting_masses_are_the_iso_dimensions():
    d = 10.0
    hd, nt, w = fs.head(d, "hex"), fs.nut(d), fs.washer(d)
    p = fitting_pieces(d, "hex", "nut", True, True, STEEL_DENSITY)
    head = {n: x for n, *x in p["head"]}
    nut = {n: x for n, *x in p["nut"]}
    m_head = STEEL_DENSITY * hexagon_area(hd["s"]) * hd["k"]
    m_nut = STEEL_DENSITY * (hexagon_area(nt["s"]) - np.pi * d * d / 4) * nt["m"]
    m_w = STEEL_DENSITY * np.pi / 4 * (w["d2"] ** 2 - w["d1"] ** 2) * w["h"]
    assert head["head"][0] == pytest.approx(m_head, rel=1e-12) and nut["nut"][0] == pytest.approx(m_nut, rel=1e-12)
    assert head["washer"][0] == pytest.approx(m_w, rel=1e-12) and nut["washer"][0] == pytest.approx(m_w, rel=1e-12)
    assert head["head"][1] == pytest.approx(w["h"] + hd["k"] / 2, rel=1e-12)    # the head sits on the washer
    assert nut["nut"][1] == pytest.approx(w["h"] + nt["m"] / 2, rel=1e-12)
    # socket head: cylinder dk x k minus the socket s x 0.5 k; its CG is below k/2 (the socket is at the top)
    sk = fs.head(d, "socket")
    (name, m_s, z_s, Ja, Jt), = fitting_pieces(d, "socket", "tapped", False, False, STEEL_DENSITY)["head"]
    V_c, V_h = np.pi / 4 * sk["dk"] ** 2 * sk["k"], hexagon_area(sk["s"]) * 0.5 * sk["k"]
    assert m_s == pytest.approx(STEEL_DENSITY * (V_c - V_h), rel=1e-12)
    assert z_s == pytest.approx((V_c * sk["k"] / 2 - V_h * 0.75 * sk["k"]) / (V_c - V_h), rel=1e-12) and z_s < sk["k"] / 2
    assert fitting_pieces(d, "socket", "tapped", False, False, STEEL_DENSITY)["nut"] == []


def test_the_rigid_mass_block_is_a_rigid_body():
    m, r, J = 2.0, np.array([0.0, 0.0, -3.0]), np.diag([0.5, 0.7, 0.9])
    M = rigid_mass(m, r, J)
    assert np.allclose(M, M.T) and np.linalg.eigvalsh(M).min() > 0
    for d in np.eye(3):
        assert np.concatenate([d, np.zeros(3)]) @ M @ np.concatenate([d, np.zeros(3)]) == pytest.approx(m)
    # rotation about x through the reference point: the CG at z = -3 moves 3 mm in y -> J_xx + m 9
    w = np.array([0, 0, 0, 1.0, 0, 0])
    assert w @ M @ w == pytest.approx(0.5 + m * 9.0)
    w = np.array([0, 0, 0, 0, 0, 1.0])
    assert w @ M @ w == pytest.approx(0.9)                                 # about the axis through the CG


def test_free_body_mass_is_mesh_shank_head_nut_and_washers(plates):
    p = bolted_project()
    p.materials[0].rho = RHO
    bolt = p.analyses[0].connections[0]
    bolt.washer_head = bolt.washer_nut = True
    a = Analysis("M", type="modal", connections=[bolt], settings={"modes": 4.0})
    dm = build(p, plates, a, "structural", None, {**modal.SETTINGS, **a.settings}, False)
    b = dm.info["constraints"]["beams"][0]
    hd, nt, w = fs.head(10.0, "hex"), fs.nut(10.0), fs.washer(10.0)
    m_hand = STEEL_DENSITY * (b["A_s_mm2"] * b["L_mm"] + hexagon_area(hd["s"]) * hd["k"]
                              + (hexagon_area(nt["s"]) - np.pi * 25.0) * nt["m"]
                              + 2 * np.pi / 4 * (w["d2"] ** 2 - w["d1"] ** 2) * w["h"])
    assert b["mass_t"] == pytest.approx(m_hand, rel=1e-12)
    r = modal.solve(dm)
    m_mesh = RHO * 40 * 40 * 20
    assert np.allclose(r.total_mass[:3], m_mesh + m_hand, rtol=1e-12)
    assert r.info["bolt_mass_t"] == pytest.approx(m_hand, rel=1e-12)
    assert r.rigid.sum() == 6
    # the rotary inertia about the bolt axis (z through x = y = 20) of the free body = the mesh + the fittings on the axis
    Rz = r.total_mass[5]                                                   # about the origin z axis: includes m (x^2 + y^2)
    J_mesh = RHO * 40 * 40 * 20 * (40 ** 2 + 40 ** 2) / 12 + m_mesh * (20 ** 2 + 20 ** 2)
    assert Rz > J_mesh + m_hand * 800.0                                    # the bolt adds m r^2 and its own J
    no = Analysis("M", type="modal", connections=[load_feature(BOLT | {"fittings": False})], settings={"modes": 4.0})
    b0 = build(p, plates, no, "structural", None, {**modal.SETTINGS, **no.settings}, False).info["constraints"]["beams"][0]
    assert b0["mass_t"] == b0["shank_mass_t"] == b["shank_mass_t"] and b0["head_mass_t"] == 0.0


def test_static_gravity_carries_the_weight_of_the_bolt(plates):
    p = bolted_project()
    p.materials[0].rho = RHO
    a = p.analyses[0]
    a.connections[0].preload = None
    a.cases = [LoadCase("1 g", [load_feature({"kind": "acceleration", "a": [0.0, 0.0, -9810.0]})]),
               LoadCase("Side", [load_feature({"kind": "acceleration", "a": [3000.0, 0.0, 0.0]})])]
    dm = build(p, plates, a)
    r = static.solve(dm)
    m_bolt = dm.info["constraints"]["beams"][0]["mass_t"]
    W = (RHO * 40 * 40 * 20 + m_bolt) * 9810.0
    Rz = sum(v[2] for v in r.reactions["1 g"].values())
    assert Rz == pytest.approx(W, rel=1e-9)                                # reactions = the total weight with the bolt
    Rx = sum(v[0] for v in r.reactions["Side"].values())
    assert Rx == pytest.approx(-(RHO * 40 * 40 * 20 + m_bolt) * 3000.0, rel=1e-9)
    assert max(r.equilibrium.values()) < 1e-9
    assert r.info["bolts"]["forces"]["M10"]["1 g"]["F_axial"] != 0.0


def test_a_tapped_joint_has_no_nut_washer():
    with pytest.raises(SchemaError, match="no washer under the nut"):
        load_feature(BOLT | {"connection": "tapped", "washer_nut": True})
