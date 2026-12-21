"""Nonlinear statics in CalculiX (`nonlinear_static`): elastic-plastic materials, load-controlled step sequences.

Independent references: the bilinear stress-strain curve of a bar in uniaxial tension (loading and unloading), the
plastic limit moment M_p = 1.5 M_e of a rectangular section (three-point bending, beam theory) and the own linear static
solution below the yield stress. The ccx tests are skipped when no ccx executable is found.
"""
import glob

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.analyses import nonlinear_static as nls
from feab.analyses import static
from feab.app import Session
from feab.backends import calculix
from feab.backends.calculix import nonlinear as ccxnl
from feab.backends.calculix.deck import DeckError
from feab.discrete import build
from feab.model import Analysis, LoadCase, Project, Selection, load_feature
from feab.model.schema import dump
from tests.helpers import box_mesh, two_blocks

E, NU, RE, ET = 210000.0, 0.3, 250.0, 2100.0
CCX = calculix.find_ccx()
needs_ccx = pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not found: set FEAB_CCX")


def model(material: dict, supports, cases, mesh, **settings):
    p = Project.from_json('{"materials": [%s]}' % __import__("json").dumps({"name": "Steel", "E": E, "nu": NU, **material}))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    a = Analysis(name="A", type="nonlinear_static", supports=[load_feature(s) for s in supports],
                 cases=[LoadCase(name=n, loads=[load_feature(x) for x in ls]) for n, ls in cases.items()])
    a.settings = dict(settings)
    p.analyses = [a]
    dm = build(p, mesh, a, "structural", None, {**nls.SETTINGS, **a.settings})
    dm.info["material_data"] = {m.name: dump(m) for m in p.materials}      # what the session adds (MATERIAL_DATA)
    return p, dm


BAR_SUPPORTS = [{"kind": "displacement", "selection": "F5", "uz": 0.0}, {"kind": "displacement", "selection": "F1", "ux": 0.0},
                {"kind": "displacement", "selection": "F3", "uy": 0.0}]


def bar(sigma: float, material: dict, **settings):
    """Bar 10 x 10 x 100 mm in uniaxial tension sigma (rollers on three faces, force on the end face)."""
    return model(material, BAR_SUPPORTS, {"Pull": [{"kind": "force", "selection": "F6", "F": [0, 0, sigma * 100.0]}]},
                 box_mesh((10, 10, 100), (1, 1, 4)), **settings)


# ------------------------------------------------------------------------------------------------ without ccx
def test_bilinear_and_tabular_hardening():
    H = E * ET / (E - ET)
    assert ccxnl.plastic_table({"Re": RE, "plastic_Et": ET}, E) == [(RE, 0.0), (RE + H, 1.0)]
    assert ccxnl.plastic_table({"Re": RE}, E) == [(RE, 0.0)]                       # perfectly plastic
    assert ccxnl.plastic_table({"Re": 0.0}, E) is None                            # elastic
    curve = [[200.0, 0.0], [300.0, 0.05], [320.0, 0.2]]
    assert ccxnl.plastic_table({"Re": RE, "plastic_curve": curve}, E) == [tuple(c) for c in curve]
    for bad, msg in (([[200.0, 0.01]], "first plastic strain"), ([[200.0, 0.0], [210.0, 0.0]], "increase"),
                     ([[200.0, 0.0], [150.0, 0.1]], "not decrease")):
        with pytest.raises(DeckError, match=msg):
            ccxnl.plastic_table({"name": "x", "plastic_curve": bad}, E)
    with pytest.raises(DeckError, match="below E"):
        ccxnl.plastic_table({"name": "x", "Re": RE, "plastic_Et": E}, E)


def test_step_sequence():
    names = ["Pull", "Side load"]
    assert ccxnl.parse_sequence("", names) == [(0, 1.0), (1, 1.0)]
    assert ccxnl.parse_sequence(" Pull*1.5, Side load , Pull*0", names) == [(0, 1.5), (1, 1.0), (0, 0.0)]
    assert ccxnl.step_names([(0, 1.5), (0, 0.0)], names) == ["Step 1: Pull x1.5", "Step 2: Pull x0"]
    with pytest.raises(DeckError, match="no load case"):
        ccxnl.parse_sequence("Push*1", names)
    with pytest.raises(DeckError, match="not a factor"):
        ccxnl.parse_sequence("Pull*a", names)


def test_deck_has_the_plastic_card_the_steps_and_sanitised_names(tmp_path):
    p, dm = bar(300.0, {"Re": RE, "plastic_Et": ET})
    dm.case_names = ["Pull\n*BOUNDARY"]
    seq = [(0, 1.0), (0, 0.0)]
    tables = [ccxnl.plastic_table(dump(p.materials[0]), E)]
    info = ccxnl.write_nonlinear_deck(dm, tmp_path / "x.inp", seq, tables, nlgeom=True, dt0=0.2, dt_max=0.5, max_inc=50)
    txt = (tmp_path / "x.inp").read_text(encoding="ascii")
    cards = [ln.split(",")[0].strip().upper() for ln in txt.splitlines() if ln.startswith("*") and not ln.startswith("**")]
    assert cards.count("*STEP") == 2 and cards.count("*PLASTIC") == 1 and cards.count("*BOUNDARY") == 2
    assert txt.count("*STEP, INC=50, NLGEOM") == 2 and "*PLASTIC, HARDENING=ISOTROPIC" in txt
    assert "*CLOAD, OP=NEW\n1, 1, 0.000000000000e+00" in txt                   # the unloading step
    assert txt.count("FREQUENCY=99999") == 4 and "S, PEEQ" in txt
    assert "2.000000000000e-01, 1.000000000000e+00, 1.000000000000e-05, 5.000000000000e-01" in txt
    assert info["steps"] == 2 and info["nlgeom"] and info["materials"][0]["plastic"] == tables[0]
    with pytest.raises(DeckError, match="increments"):
        ccxnl.write_nonlinear_deck(dm, tmp_path / "y.inp", seq, tables, dt0=0.5, dt_max=0.2)


def test_sta_statistics_and_warnings():
    sta = ("SUMMARY OF JOB INFORMATION\n  STEP      INC     ATT  ITRS     TOT TIME     STEP TIME      INC TIME\n"
           "     1          1     1     2  0.1E+00  0.1E+00  0.1E+00\n     1          2     3     5  0.2E+00  0.2E+00  0.1E+00\n"
           "     2          1     1     4  0.11E+01  0.1E+00  0.1E+00\n     2          2     1U     4  0.11E+01  0.1E+00  0.1E+00\n")
    s = ccxnl.log_stats(" *WARNING: a\n *WARNING: a\n x\n", sta)
    assert s["steps"] == [{"increments": 2, "iterations": 7, "cutbacks": 2}, {"increments": 1, "iterations": 4, "cutbacks": 0}]
    assert s["warnings"] == ["*WARNING: a"]


def test_results_round_trip(tmp_path):
    n = 4
    r = nls.NonlinearResults(["Step 1: A x1"], np.ones((n, 3, 1)), np.zeros((n, 6, 1)), np.zeros((n, 1)),
                             {"Step 1: A x1": {}}, {"Step 1: A x1": 0.0}, {"backend": "calculix"}, None, np.full((n, 1), 0.01))
    r.save(tmp_path / "r.npz")
    q = nls.NonlinearResults.load(tmp_path / "r.npz")
    assert np.array_equal(q.peeq, r.peeq) and q.case_names == r.case_names
    assert q.summary()["cases"]["Step 1: A x1"]["max_peeq"] == 0.01


# ------------------------------------------------------------------------------------------------ with ccx
@needs_ccx
def test_bar_follows_the_bilinear_curve_and_keeps_the_plastic_strain_after_unloading():
    p, dm = bar(300.0, {"Re": RE, "plastic_Et": ET}, sequence="Pull*1, Pull*0", initial_increment=0.1, max_increment=0.2)
    r = nls.solve(dm)
    H = E * ET / (E - ET)
    eps_pl = (300.0 - RE) / H
    eps = 300.0 / E + eps_pl                                     # 0.025: Re / E + (sigma - Re) / Et
    assert r.case_names == ["Step 1: Pull x1", "Step 2: Pull x0"]
    top = np.isclose(dm.nodes[:, 2], 100.0)
    assert r.U[top, 2, 0] / 100.0 == pytest.approx(np.full(top.sum(), eps), rel=1e-6)
    assert r.U[top, 2, 1] / 100.0 == pytest.approx(np.full(top.sum(), eps_pl), rel=1e-6)
    assert r.S[:, 2, 0] == pytest.approx(np.full(len(dm.nodes), 300.0), rel=2e-5)
    assert np.abs(r.S[:, :, 1]).max() < 1e-6                     # unloaded uniform bar: no residual stress
    assert r.peeq[:, 0] == pytest.approx(np.full(len(dm.nodes), eps_pl), rel=2e-5)
    assert r.peeq[:, 1] == pytest.approx(r.peeq[:, 0], rel=1e-6)
    assert r.reactions["Step 1: Pull x1"]["F5"][2] == pytest.approx(-30000.0, rel=1e-6)
    assert max(r.equilibrium.values()) < 1e-6
    assert r.info["plastic_materials"]["Steel"][0] == (RE, 0.0) and r.summary()["cases"]["Step 2: Pull x0"]["max_peeq"] > 0.02


@needs_ccx
def test_perfectly_plastic_bar_cannot_carry_more_than_the_yield_stress():
    p, dm = bar(260.0, {"Re": RE})
    with pytest.raises(calculix.CcxError, match="increment size smaller than minimum"):
        nls.solve(dm)


@needs_ccx
def test_below_yield_equals_the_own_linear_static_solution():
    sup = [{"kind": "fixed", "selection": "F5"}]
    cases = {"Tip": [{"kind": "force", "selection": "F6", "F": [100.0, -50.0, 0.0]}]}
    p, dm = model({"Re": RE, "plastic_Et": ET}, sup, cases, box_mesh((10, 10, 100), (2, 2, 10)), initial_increment=1.0,
                  residual_tol=1e-8)
    r = nls.solve(dm)
    own = static.solve(dm)
    assert r.peeq.max() == 0.0 and own.vm.max() < RE
    assert np.abs(r.U[:, :, 0] - own.U[:, :, 0]).max() / np.abs(own.U).max() < 1e-6
    assert np.abs(r.vm[:, 0] - own.vm[:, 0]).max() / own.vm.max() < 1e-4
    assert r.reactions["Step 1: Tip x1"]["F5"] == pytest.approx(own.reactions["Tip"]["F5"], abs=1e-3)   # 7-digit RF


@needs_ccx
def test_session_solves_a_nonlinear_static_analysis(tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 100]])
    s.run("add_material", name="Steel", E=E, nu=NU, Re=RE, plastic_curve=[[RE, 0.0], [RE + 100.0, 0.05]])
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh((10, 10, 100), (1, 1, 4))
    mesh.key = s._mesh_key()
    s._mesh = mesh
    s.run("add_analysis", name="NL", type="nonlinear_static", sequence="Pull*1, Pull*0")
    for sp in BAR_SUPPORTS:
        s.run("add_support", analysis="NL", **sp)
    s.run("add_load", analysis="NL", case="Pull", kind="force", selection="F6", F=[0, 0, 300.0 * 100.0])
    out = s.run("solve", analysis="NL")
    eps_pl = 50.0 / (100.0 / 0.05)                               # the table: H = 2000 MPa
    assert out["cases"]["Step 2: Pull x0"]["max_peeq"] == pytest.approx(eps_pl, rel=2e-5)
    U = s.results("NL").U
    assert U[:, 2, 0].max() == pytest.approx(100 * (300.0 / E + eps_pl), rel=1e-6)
    assert U[:, 2, 1].max() == pytest.approx(100 * eps_pl, rel=1e-6)


@pytest.mark.slow
@needs_ccx
def test_three_point_bending_collapses_at_the_plastic_moment(tmp_path):
    """Half model of a narrow beam 4 x 12 mm, span 2 x 120 mm, perfectly plastic: the load is raised beyond the beam
    theory collapse load (M_p = 1.5 M_e at the middle) until the Newton iteration of ccx fails; the last converged load
    factor is the FE limit load."""
    B, H, L = 4.0, 12.0, 120.0
    Me = RE * B * H ** 2 / 6
    Qe = Me / L
    sup = [{"kind": "displacement", "selection": "F5", "uz": 0.0},             # symmetry plane at the middle
           {"kind": "displacement", "selection": "F6", "ux": 0.0, "uy": 0.0}]  # support at the end
    p, dm = model({"Re": RE}, sup, {"Q": [{"kind": "force", "selection": "F5", "F": [0, -Qe, 0]}]},
                  box_mesh((B, H, L), (1, 4, 20)), sequence="Q*1.45, Q*2", min_increment=1e-4, max_increment=0.2)
    r = nls.solve(dm, workdir=tmp_path, keep_files=True)               # the stop: step 1 and the diagnosis, no error
    assert r.case_names == ["Step 1: Q x1.45"] and "increment size smaller than minimum" in r.info["stopped"]["error"]
    assert any("stopped converging" in w for w in r.info["warnings"])
    sta = glob.glob(str(tmp_path / "*" / "feab_nl.sta"))[0]
    rows = [ln.split() for ln in open(sta, encoding="latin-1") if len(ln.split()) >= 7 and ln.split()[0] == "2"
            and ln.split()[2].isdigit()]
    lam = 1.45 + (2.0 - 1.45) * float(rows[-1][5])                       # step 2 ramps the factor from 1.45 to 2
    last = r.info["stopped"]["last_converged"]
    assert last["step"] == 2 and 1.45 + 0.55 * (last["total_time"] - 1.0) == pytest.approx(lam, rel=1e-5)
    assert 1.50 <= lam <= 1.62, lam                                     # measured 1.59 (1.56 with a mesh 2 x 8 x 40)


# ------------------------------------------------------------------------------------------------ contact
def contact_model(supports, mu=0.0, kind="nonlinear_static", mesh=None, slave="F11", master="F6", parts=None, extra=(),
                  interference=0.0):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r}]}' % (E, NU))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 13)]
    a = Analysis(name="A", type=kind, supports=[load_feature(s) for s in supports], cases=[LoadCase(name="Go", loads=[])])
    pair = {"parts": list(parts)} if parts else {"slave": slave, "master": master}
    a.connections = [load_feature({"kind": "contact", **pair, "mu": mu, "interference": interference}, "A", "connection"),
                     *(load_feature(x, "A", "connection") for x in extra)]
    a.settings = {"initial_increment": 0.1, "max_increment": 0.25}
    p.analyses = [a]
    dm = build(p, mesh or two_blocks(), a, "structural", None, {**nls.SETTINGS, **a.settings})
    dm.info["material_data"] = {m.name: dump(m) for m in p.materials}
    return dm


D = 0.01                                                        # closure of the two blocks [mm]
PRESS = [{"kind": "displacement", "selection": f, **c} for f, c in
         (("F5", {"uz": 0.0}), ("F1", {"ux": 0.0}), ("F3", {"uy": 0.0}), ("F7", {"ux": 0.0}), ("F9", {"uy": 0.0}),
          ("F12", {"uz": -D}))]
SLIDE = [{"kind": "fixed", "selection": "F5"}, {"kind": "displacement", "selection": "F12", "ux": 0.2, "uy": 0.0, "uz": -D}]


def test_contact_deck_and_refusals(tmp_path):
    from feab.discrete import DiscretizationError
    dm = contact_model(SLIDE, mu=0.3)
    info = ccxnl.write_nonlinear_deck(dm, tmp_path / "c.inp", [(0, 1.0)], [None])
    txt = (tmp_path / "c.inp").read_text(encoding="ascii")
    c = info["contacts"][0]
    assert c["K"] == pytest.approx(10 * E) and c["lambda"] == pytest.approx(0.1 * E) and c["mu"] == 0.3
    assert "*SURFACE, NAME=CS1, TYPE=ELEMENT" in txt and "*CONTACT PAIR, INTERACTION=SI1, TYPE=SURFACE TO SURFACE\nCS1, CM1" in txt
    assert "*FRICTION\n3.000000000000e-01, 2.100000000000e+04" in txt and "*CONTACT PRINT, SLAVE=CS1, MASTER=CM1" in txt
    assert "PEEQ" not in txt                                     # no plastic material: no PEEQ request
    # every slave face of the deck is a face of its element on the plane z = 10 (face numbers of C3D10)
    from feab.mesh.worker import TET_FACES
    for e, f in dm.arrays["ct0_s"]:
        assert np.allclose(dm.nodes[dm.tets[e, TET_FACES[f - 1]], 2], 10.0)
    assert len(dm.arrays["ct0_s"]) == 18 and len(dm.arrays["ct0_m"]) == 8
    with pytest.raises(DiscretizationError, match="nonlinear_static"):
        contact_model(SLIDE, kind="static")
    with pytest.raises(DiscretizationError, match="share mesh nodes"):
        contact_model([{"kind": "fixed", "selection": "F5"}], mesh=box_mesh((10, 10, 10), (1, 1, 1)), slave="F1", master="F3")


@needs_ccx
def test_two_blocks_pressed_together_carry_p_equal_F_over_A():
    """Frictionless, rollers: uniaxial state; the closure D = 2 h p / E + p / K (two blocks of height h in series and
    the penalty overclosure), so p = D / (2 h / E + 1 / K) exactly."""
    dm = contact_model(PRESS)
    r = nls.solve(dm)
    name = r.case_names[0]
    K = 10 * E
    p_ref = D / (2 * 10.0 / E + 1.0 / K)                            # 104.4776 MPa
    pair = r.info["contacts"][0]["forces"][name]
    assert pair["normal_N"] / 100.0 == pytest.approx(p_ref, rel=1e-5) and pair["tangential_N"] < 1e-6
    assert r.reactions[name]["F5"][2] == pytest.approx(p_ref * 100.0, rel=1e-5)
    closed = r.contact["contact_pressure"][:, 0] > 0
    assert closed.sum() == 49                                    # the slave nodes (upper block, 3 x 3 tet10 faces)
    assert r.contact["contact_pressure"][closed, 0] == pytest.approx(np.full(49, p_ref), rel=1e-3)
    assert r.contact["contact_opening"][closed, 0] == pytest.approx(np.full(49, -p_ref / K), rel=1e-3)
    assert max(r.equilibrium.values()) < 1e-6
    assert r.summary()["cases"][name]["max_contact_pressure_MPa"] == pytest.approx(p_ref, rel=1e-3)


@needs_ccx
def test_sliding_block_carries_the_friction_force_mu_N():
    dm = contact_model(SLIDE, mu=0.3)
    r = nls.solve(dm)
    name = r.case_names[0]
    pair = r.info["contacts"][0]["forces"][name]
    assert pair["tangential_N"] / pair["normal_N"] == pytest.approx(0.3, rel=1e-4)    # sliding: plateau mu N
    R = r.reactions[name]["F5"]
    assert -R[0] / R[2] == pytest.approx(0.3, rel=1e-2)          # global axes: the slave face tilts 8e-4 rad
    closed = r.contact["contact_pressure"][:, 0] > 0
    assert np.all(r.contact["contact_status"][closed, 0] == ccxnl.STATUS_SLIP)
    assert max(r.equilibrium.values()) < 1e-6


@needs_ccx
def test_session_contact_through_the_worker_process(tmp_path):
    """add_connection(kind='contact') and the compute worker process (the results file carries the contact fields)."""
    s = Session(workdir=tmp_path)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10], [0, 0, 10, 10, 10, 10]])
    s.run("add_material", name="Steel", E=E, nu=NU)
    for i in range(1, 13):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = two_blocks()
    mesh.key = s._mesh_key()
    s._mesh = mesh
    s.run("add_analysis", name="NL", type="nonlinear_static", initial_increment=0.25)
    for sp in PRESS:
        s.run("add_support", analysis="NL", **sp)
    s.run("add_connection", analysis="NL", kind="contact", slave="F11", master="F6", name="Interface")
    out = s.run("solve", analysis="NL")
    p_ref = D / (2 * 10.0 / E + 1.0 / (10 * E))
    c = next(iter(out["cases"].values()))                       # "Step 1: (no load) x1"
    assert c["max_contact_pressure_MPa"] == pytest.approx(p_ref, rel=1e-3)
    res = s.results("NL")
    assert res.contact["contact_pressure"].shape == (len(mesh.nodes), 1)
    assert out["info"]["contacts"][0]["name"] == "Interface"


@needs_ccx
def test_nlgeom_bar_carries_the_force_with_the_cauchy_stress_on_the_deformed_area():
    """NLGEOM: the Cauchy stress times the deformed cross-section is the applied force (the small-strain run gives
    sigma A0 instead), and the plastic strain follows the hardening curve at the true (Cauchy) stress."""
    p, dm = bar(300.0, {"Re": RE, "plastic_Et": ET}, nlgeom=1.0, initial_increment=0.05, max_increment=0.1)
    r = nls.solve(dm)
    X = dm.nodes
    ax = r.U[np.isclose(X[:, 0], 10.0), 0, 0].mean()
    ay = r.U[np.isclose(X[:, 1], 10.0), 1, 0].mean()
    sig = r.S[:, 2, 0].mean()
    assert sig * (10 + ax) * (10 + ay) == pytest.approx(30000.0, rel=1e-4)      # measured 29999.7 (6-digit .frd)
    assert sig > 305.0                                                        # the area shrinks: true stress > 300
    H = E * ET / (E - ET)
    assert r.peeq[:, 0].mean() == pytest.approx((sig - RE) / H, rel=1e-4)
    assert r.info["nlgeom"] is True and max(r.equilibrium.values()) < 1e-6


# ------------------------------------------------------------------------------------------------ contact on a conforming mesh
def stacked_blocks(n=(3, 3)):
    """The two cubes of `two_blocks` as ONE conforming mesh (the parts share the nodes of the plane z = 10, as the Gmsh
    assembly mesh): faces 1-6 Lower, 7-12 Upper as in `two_blocks`, 13 = the interface (not selectable)."""
    import dataclasses as dc
    from feab.mesh.worker import orient
    m = box_mesh((10, 10, 20), (*n, 4))
    X = m.nodes
    tp = (X[m.tets[:, :4]].mean(axis=1)[:, 2] > 10.0).astype(np.int32)
    lower_faces = [[0, 1, 2, 4, 5, 6], [0, 1, 3, 4, 8, 7], [1, 2, 3, 5, 9, 8], [0, 2, 3, 6, 9, 7]]
    tf = m.tets[tp == 0][:, np.array(lower_faces)].reshape(-1, 6)
    inter = tf[np.isclose(X[tf[:, :3], 2], 10.0).all(axis=1)]
    tris, tri_parts = orient(X, m.tets, tp, np.vstack([m.tris, inter]))
    cen = X[tris[:, :3]].mean(axis=1)
    face = np.full(len(tris), 13, np.int32)
    for ax in range(2):
        face[np.isclose(cen[:, ax], 0)] = 2 * ax + 1
        face[np.isclose(cen[:, ax], 10)] = 2 * ax + 2
    face[np.isclose(cen[:, 2], 0)] = 5
    face[cen[:, 2] > 10.0] += 6                                # Upper: 7-10 sides
    face[np.isclose(cen[:, 2], 20)] = 12
    assert (tri_parts[face == 13, 1] >= 0).all() and (face == 13).sum() == len(inter)
    out = dc.replace(m, tet_part=tp, part_names=["Lower", "Upper"], tris=tris, tri_face=face, tri_parts=tri_parts,
                     key="stacked blocks")
    out.check()
    return out


def test_contact_by_parts_opens_the_interface_and_writes_the_faces():
    from feab.discrete import DiscretizationError
    from feab.mesh.split import node_alias
    m = stacked_blocks()
    dm = contact_model(PRESS, parts=("Lower", "Upper"), mesh=m)
    n = len(m.nodes)
    alias = dm.arrays["split_alias"]
    assert len(dm.nodes) == n + 49 and (dm.arrays["split_part"] == 1).all()         # 7 x 7 interface nodes for Upper
    assert np.allclose(dm.nodes[alias, 2], 10.0) and np.array_equal(dm.nodes[n:], m.nodes[alias])
    tp = m.tet_part
    assert not np.isin(alias, dm.tets[tp == 1]).any() and np.array_equal(dm.tets[tp == 0], m.tets[tp == 0])
    assert np.array_equal(node_alias(n, alias)[dm.tets], m.tets)
    from feab.mesh.worker import TET_FACES
    for key, part in (("ct0_s", 1), ("ct0_m", 0)):                             # slave = Upper (copies), master = Lower
        f = dm.arrays[key]
        assert len(f) == 18 and (tp[f[:, 0]] == part).all()
        assert np.allclose(dm.nodes[dm.tets[f[:, 0][:, None], TET_FACES[f[:, 1] - 1]], 2], 10.0)
    c = dm.info["contacts"][0]
    assert (c["slave"], c["master"], c["parts"]) == ("Upper", "Lower", ["Lower", "Upper"])
    rec = dm.info["open_root"]["pairs"][0]
    assert rec["copied_side"] == "Upper" and rec["contact_area_mm2"] == pytest.approx(100.0)
    # a bonded model (no contact) of the same mesh is not split
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r}]}' % (E, NU))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 13)]
    a = Analysis(name="S", type="static", supports=[load_feature(s) for s in PRESS], cases=[LoadCase(name="Go", loads=[])])
    p.analyses = [a]
    bonded = build(p, m, a, "structural")
    assert bonded.nodes is m.nodes and "split_alias" not in bonded.arrays and "open_root" not in bonded.info
    # refusals: the selections of a conforming interface do not exist, no shared face, a weld on the same part pair
    with pytest.raises(DiscretizationError, match="share no mesh face"):
        contact_model(PRESS, parts=("Lower", "Upper"))                         # meshed apart: give the selections
    weld = {"kind": "weld", "parts": ["Upper", "Lower"], "a": 3.0, "lines": [[[0, 0, 10], [10, 0, 10]]]}
    with pytest.raises(DiscretizationError, match="same part pair"):
        contact_model(PRESS, parts=("Lower", "Upper"), mesh=m, extra=[weld])
    from feab.model.schema import SchemaError
    with pytest.raises(SchemaError, match="either parts"):
        load_feature({"kind": "contact", "parts": ["Lower", "Upper"], "slave": "F11"}, "A", "connection").validate()


def _compare_with_hand_merged(supports, mu):
    """(conforming split result, hand-merged result, dm split, dm hand-merged) of the same two cubes 3 x 3 x 2 each."""
    dc_ = contact_model(supports, mu=mu, parts=("Lower", "Upper"), mesh=stacked_blocks())
    dh = contact_model(supports, mu=mu, mesh=two_blocks((3, 3, 2), (3, 3, 2)))
    rc, rh = nls.solve(dc_), nls.solve(dh)
    for r in (rc, rh):
        assert max(r.equilibrium.values()) < 1e-6
    # the same node positions per part: displacements equal (6-digit .frd of ccx)
    for part in (0, 1):
        out = []
        for dm, r in ((dc_, rc), (dh, rh)):
            nodes = np.unique(dm.tets[_tet_parts(dm) == part])
            key = np.lexsort(np.round(dm.nodes[nodes], 6).T)
            out.append(r.U[nodes[key], :, 0])
        assert np.abs(out[0] - out[1]).max() <= 1e-6 * np.abs(out[1]).max() + 1e-12
    return rc, rh, dc_, dh


def _tet_parts(dm):
    """Part of every element (Lower = the elements below z = 10)."""
    return (dm.nodes[dm.tets[:, :4]].mean(axis=1)[:, 2] > 10.0).astype(np.int32)


@needs_ccx
def test_conforming_blocks_pressed_together_equal_the_hand_merged_mesh():
    rc, rh, dc_, dh = _compare_with_hand_merged(PRESS, 0.0)
    name = rc.case_names[0]
    p_ref = D / (2 * 10.0 / E + 1.0 / (10 * E))
    fc, fh = rc.info["contacts"][0]["forces"][name], rh.info["contacts"][0]["forces"][name]
    assert fc["normal_N"] / 100.0 == pytest.approx(p_ref, rel=1e-5)
    assert fc["normal_N"] == pytest.approx(fh["normal_N"], rel=1e-6)
    assert rc.reactions[name]["F5"][2] == pytest.approx(rh.reactions[name]["F5"][2], rel=1e-6)
    closed = rc.contact["contact_pressure"][:, 0] > 0
    assert closed.sum() == 49 and closed[len(dc_.nodes) - 49:].all()        # the slave nodes = the copies (Upper side)
    assert rc.contact["contact_pressure"][closed, 0] == pytest.approx(np.full(49, p_ref), rel=1e-3)


@needs_ccx
def test_conforming_block_slides_with_the_friction_plateau_mu_N():
    rc, rh, dc_, dh = _compare_with_hand_merged(SLIDE, 0.3)
    name = rc.case_names[0]
    pair = rc.info["contacts"][0]["forces"][name]
    assert pair["tangential_N"] / pair["normal_N"] == pytest.approx(0.3, rel=1e-4)
    assert pair["normal_N"] == pytest.approx(rh.info["contacts"][0]["forces"][name]["normal_N"], rel=1e-6)


def test_contact_status_uses_the_mu_of_each_pair(tmp_path):
    """Two pairs: a frictionless one (slave nodes 1, 2) and one with mu = 0.3 (slave nodes 3, 4). The same pressure and a
    small shear: frictionless nodes slip, the frictional ones stick (before, the largest mu of all pairs was used)."""
    from types import SimpleNamespace
    from feab.backends.calculix import nonlinear as nl
    (tmp_path / f"{nl.JOB}.dat").write_text("", encoding="latin-1")
    vals = np.zeros((4, 6))
    vals[:, 3] = 10.0                                    # CPRESS
    vals[:, 4] = 1.0                                     # CSHEAR1 < 0.3 * 10
    blk = SimpleNamespace(name="CONTACT", time=1.0, node_ids=np.arange(1, 5), values=vals)
    pairs = [{"name": "free", "mu": 0.0}, {"name": "rough", "mu": 0.3}]
    st = nl.contact_results(tmp_path, [blk], pairs, 5, 1, slave_nodes=[[0, 1], [2, 3]])["contact_fields"]["contact_status"]
    assert list(st[:, 0]) == [nl.STATUS_SLIP] * 2 + [nl.STATUS_STICK] * 2 + [nl.STATUS_OPEN]


@needs_ccx
@pytest.mark.parametrize("delta", [D, -0.005])
def test_interference_fit_of_two_blocks_carries_the_same_pressure_as_the_closure(delta):
    """The upper block held at its top (no closure) and the pair given an interference D: the same uniaxial state as
    pressing the blocks together by D, p = D / (2 h / E + 1 / K). A clearance (< 0) leaves the faces open."""
    held = [s if s["selection"] != "F12" else {**s, "uz": 0.0} for s in PRESS]
    dm = contact_model(held, interference=delta)
    r = nls.solve(dm)
    name = r.case_names[0]
    K = 10 * E
    p_ref = max(delta, 0.0) / (2 * 10.0 / E + 1.0 / K)
    pair = r.info["contacts"][0]["forces"][name]
    if delta > 0:
        assert pair["normal_N"] / 100.0 == pytest.approx(p_ref, rel=1e-4)
        assert r.reactions[name]["F5"][2] == pytest.approx(p_ref * 100.0, rel=1e-4)
    else:
        assert pair is None or pair["normal_N"] < 1e-6
        assert np.abs(r.U).max() < 1e-12


@needs_ccx
def test_limit_load_mode_returns_the_collapse_load_factor_and_the_load_path():
    """The three-point bending beam above: with limit_load = 1 the analysis returns the last converged state and its load
    factor (the collapse load, 1.50 ... 1.62 x the elastic limit as measured from the .sta), and the load path."""
    B, H, L = 4.0, 12.0, 120.0
    Qe = RE * B * H ** 2 / 6 / L
    sup = [{"kind": "displacement", "selection": "F5", "uz": 0.0}, {"kind": "displacement", "selection": "F6", "ux": 0.0, "uy": 0.0}]
    p, dm = model({"Re": RE}, sup, {"Q": [{"kind": "force", "selection": "F5", "F": [0, -Qe, 0]}]},
                  box_mesh((B, H, L), (1, 4, 20)), sequence="Q*1.45, Q*2", min_increment=1e-4, max_increment=0.2, limit_load=1.0)
    r = nls.solve(dm)
    lam = r.info["limit_load_factor"]
    assert 1.50 <= lam <= 1.62, lam
    path = r.info["load_path"]
    assert path["load_factor"][-1] == pytest.approx(lam, rel=1e-9) and len(path["time"]) > 5
    assert np.all(np.diff(path["load_factor"]) >= -1e-12) and path["max_displacement_mm"][-1] > path["max_displacement_mm"][0]
    assert r.case_names[-1].startswith("Step 2") and max(r.equilibrium.values()) < 1e-4


@needs_ccx
def test_imperfection_from_the_buckling_mode_is_amplified_by_one_over_one_minus_p_over_pcr(tmp_path):
    """Cantilever column 10 x 10 x 200 under an axial load P = Pcr / 2 with the imperfection e0 x its first buckling mode:
    the lateral tip deflection grows by e0 (P / Pcr) / (1 - P / Pcr) = e0 (NLGEOM, elastic)."""
    from tests.helpers import box_mesh as bm
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 200]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=7.85e-9)
    for i in (5, 6):
        s.run("add_selection", name=f"F{i}", faces=[i])
    m = bm((10, 10, 200), (2, 2, 20))
    m.key = s._mesh_key("default")
    s._meshes["default"] = m
    s.run("add_analysis", name="Pre", type="static")
    s.run("add_support", analysis="Pre", kind="fixed", selection="F5")
    s.run("add_load", analysis="Pre", case="P", kind="force", selection="F6", F=[0, 0, -1000.0])
    s.run("add_analysis", name="Buck", type="buckling", modes=1)
    s.run("link_analysis", analysis="Buck", role="base_state", source="Pre")
    s.run("solve", analysis="Buck")
    lam = float(s.results("Buck").load_factors[0])
    e0 = 0.5
    s.run("add_analysis", name="NL", type="nonlinear_static", nlgeom=1.0, imperfection_amplitude=e0, imperfection_mode=1.0,
          limit_load=1.0, max_increment=0.1)
    s.run("add_support", analysis="NL", kind="fixed", selection="F5")
    s.run("add_load", analysis="NL", case="P", kind="force", selection="F6", F=[0, 0, -500.0 * lam])
    s.run("link_analysis", analysis="NL", role="imperfection", source="Buck")
    s.run("solve", analysis="NL")
    r = s.results("NL")
    tip = np.isclose(m.nodes[:, 2], 200.0)
    lateral = np.linalg.norm(r.U[tip, :2, -1], axis=1).mean()
    assert lateral == pytest.approx(e0, rel=0.08)
    assert r.info["imperfection"]["amplitude_mm"] == pytest.approx(e0) and "limit_load_factor" not in r.info


# ------------------------------------------------------------------------------------------------ compression-only support
ROLLERS = [{"kind": "displacement", "selection": "F1", "ux": 0.0}, {"kind": "displacement", "selection": "F3", "uy": 0.0}]


def test_compression_only_support_writes_a_fixed_ground_under_the_faces(tmp_path):
    support = {"kind": "compression_only_support", "selection": "F5"}
    _, dm = model({}, [*ROLLERS, support], {"Press": [{"kind": "pressure", "selection": "F6", "value": 10.0}]},
                  box_mesh((10, 10, 10), (2, 2, 2)))
    info = ccxnl.write_nonlinear_deck(dm, tmp_path / "g.inp", [(0, 1.0), (0, 0.5)], [None])
    txt = (tmp_path / "g.inp").read_text(encoding="ascii")
    assert info["contacts"][0]["ground"] and "*SURFACE, NAME=CM1, TYPE=ELEMENT" in txt
    assert txt.count("*BOUNDARY\nNG1, 1, 3\n") == 2                # held in every step (after the OP=NEW of step 2)
    gx, gt = ccxnl.ground_elements(dm.nodes, dm.tets, dm.arrays["ct0_s"])
    assert len(gt) == 8 and np.allclose(gx[gt[:, :3], 2], 0.0) and np.all(gx[gt[:, 3], 2] < 0)   # base z = 0, apex below
    x = gx[gt[:, :4]]
    vol = np.einsum("ij,ij->i", np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), x[:, 3] - x[:, 0])
    assert np.all(vol > 0)                                         # C3D10 orientation as the mesh elements
    mids = gx[gt[:, 4:]]
    ref = (x[:, [0, 1, 2, 0, 1, 2]] + x[:, [1, 2, 0, 3, 3, 3]]) / 2
    assert np.allclose(mids, ref)


@needs_ccx
@pytest.mark.parametrize("K", [0.0, 100.0])
def test_compression_only_support_carries_pressure(K):
    """A cube on the support, pressure p on the top: the support force = p A, the top moves down by p h / E + p / K
    (uniaxial with rollers; K = the penalty or the foundation modulus)."""
    p, gap = 10.0, 0.0
    support = {"kind": "compression_only_support", "selection": "F5", "stiffness": K}
    _, dm = model({}, [*ROLLERS, support], {"Press": [{"kind": "pressure", "selection": "F6", "value": p}]},
                  box_mesh((10, 10, 10), (2, 2, 2)), initial_increment=0.1, max_increment=0.25)
    r = nls.solve(dm)
    name = r.case_names[0]
    Keff = K or 10 * E
    top = np.isclose(dm.nodes[:, 2], 10.0)
    assert r.U[top, 2, 0] == pytest.approx(np.full(top.sum(), -(gap + p * 10 / E + p / Keff)), rel=1e-4)
    pair = r.info["contacts"][0]["forces"][name]
    assert pair["normal_N"] == pytest.approx(p * 100.0, rel=1e-5)
    assert max(r.equilibrium.values()) < 1e-6


@needs_ccx
def test_compression_only_support_closes_its_gap_first():
    """Gap 0.05 mm, foundation modulus K = 100 MPa/mm, the top pushed down by 0.1 mm: the support pressure
    p = (0.1 - gap) / (h / E + 1 / K)."""
    gap, K, d = 0.05, 100.0, 0.1
    support = {"kind": "compression_only_support", "selection": "F5", "stiffness": K, "gap": gap}
    push = {"kind": "displacement", "selection": "F6", "uz": -d}
    _, dm = model({}, [*ROLLERS, support, push], {"Go": []}, box_mesh((10, 10, 10), (2, 2, 2)),
                  initial_increment=0.1, max_increment=0.25)
    r = nls.solve(dm)
    name = r.case_names[0]
    p_ref = (d - gap) / (10 / E + 1 / K)
    assert r.info["contacts"][0]["forces"][name]["normal_N"] == pytest.approx(p_ref * 100.0, rel=1e-5)
    assert r.reactions[name]["F6"][2] == pytest.approx(-p_ref * 100.0, rel=1e-5)


@needs_ccx
def test_compression_only_support_lets_the_part_lift_off():
    """The cube hangs on its top face lifted by 0.1 mm under its weight (a large acceleration): the bottom lifts off the
    support with it (no tension in the support): support force 0, the top carries the weight."""
    support = {"kind": "compression_only_support", "selection": "F5"}
    lift = {"kind": "displacement", "selection": "F6", "uz": 0.1}
    a = -9.81e6
    _, dm = model({}, [*ROLLERS, support, lift], {"Go": [{"kind": "acceleration", "a": [0, 0, a]}]},
                  box_mesh((10, 10, 10), (2, 2, 2)), initial_increment=0.1, max_increment=0.25)
    r = nls.solve(dm)
    name = r.case_names[0]
    bottom = np.isclose(dm.nodes[:, 2], 0.0)
    assert r.U[bottom, 2, 0] == pytest.approx(np.full(bottom.sum(), 0.1), abs=1e-4)
    assert r.info["contacts"][0]["forces"][name]["normal_N"] < 1e-6
    assert r.reactions[name]["F6"][2] == pytest.approx(-7.85e-9 * 1000.0 * a, rel=1e-5)
    assert max(r.equilibrium.values()) < 1e-6


# ------------------------------------------------------------------------------------------------ constraint equations, bolts
def _as_nonlinear(p, **settings):
    a = p.analyses[0]
    a.type = "nonlinear_static"
    a.settings = dict(settings)
    return a


@needs_ccx
def test_rigid_remote_force_and_remote_support_in_calculix_equal_the_own_static():
    """Equations of rigid faces, held reference DOFs (prescribed rotation) and a load on dependent DOFs: a linear job of
    ccx gives the FEAB static solution (7 significant digits of the .dat)."""
    sup = [{"kind": "remote_support", "selection": "F5", "point": [5.0, 5.0, -10.0], "rx": 0.0, "ry": 0.0, "rz": 1e-4}]
    loads = {"T": [{"kind": "remote_force", "selection": "F6", "F": [200.0, -100.0, 500.0], "M": [0.0, 3000.0, 1000.0],
                    "behavior": "rigid"}]}
    mesh = box_mesh((10, 10, 20), (2, 2, 4))
    p, dm = model({}, sup, loads, mesh)
    r0 = static.solve(dm)
    a = _as_nonlinear(p)
    dmn = build(p, mesh, a, "structural", None, dict(nls.SETTINGS))
    r = nls.solve(dmn)
    assert r.U[:, :, 0] == pytest.approx(r0.U[:, :, 0], abs=2e-6 * np.abs(r0.U).max())
    assert max(r.equilibrium.values()) < 1e-6
    assert r.info["deck"]["constraints"]["equations"] == len(dmn.arrays["con_dep"])


def _bolted(contact: bool, sequence: str, n=(8, 8, 2)):
    from feab.model import Box
    F_V, F_A = 10000.0, 4000.0
    if contact:                     # two plates 40 x 40 x 10 meshed apart, contact between them
        m = two_blocks((n[0], n[1], n[2] // 2 or 1), (n[0], n[1], n[2] // 2 or 1), (40.0, 40.0, 10.0), ("P2", "P1"))
        top, under, over = 12, 11, 6
    else:
        from tests.test_fe_bolt import two_plates
        m, top = two_plates(n=n), 6
    p = Project.from_json('{"materials": [{"name": "Steel", "E": 210000.0, "nu": 0.3}]}')
    p.selections = [Selection("Head", faces=[top], box=Box((10, 10, 19.9), (30, 30, 20.1))),
                    Selection("Nut", faces=[5], box=Box((10, 10, -0.1), (30, 30, 0.1))),
                    Selection("Base1", faces=[5], box=Box((-0.1, -0.1, -0.1), (5.1, 40.1, 0.1))),
                    Selection("Base2", faces=[5], box=Box((34.9, -0.1, -0.1), (40.1, 40.1, 0.1))),
                    Selection("Top", faces=[top])]
    conn = [load_feature({"kind": "bolt", "head": "Head", "nut": "Nut", "d": 10.0, "preload": F_V, "name": "M10"},
                         "A", "connection")]
    if contact:
        p.selections += [Selection("Under", faces=[under]), Selection("Over", faces=[over])]
        conn.append(load_feature({"kind": "contact", "slave": "Under", "master": "Over"}, "A", "connection"))
    a = Analysis(name="A", type="static", supports=[load_feature({"kind": "fixed", "selection": s}) for s in ("Base1", "Base2")],
                 connections=conn, cases=[LoadCase("Tension", [load_feature({"kind": "force", "selection": "Top", "F": [0, 0, F_A]})])])
    p.analyses = [a]
    return p, m, F_V, F_A


@needs_ccx
def test_preloaded_bolt_in_calculix_equals_the_own_static_of_a_bonded_joint():
    """Bonded plates (one conforming mesh), M10 with F_V: the preload step and the step preload + tension of the linear
    ccx job (anchors from a preload job, the load k g) equal the superposition of the FEAB static cases."""
    p, m, F_V, F_A = _bolted(False, "")
    r0 = static.solve(build(p, m, p.analyses[0]))
    a = _as_nonlinear(p)
    r = nls.solve(build(p, m, a, "structural", None, dict(nls.SETTINGS)))
    assert r.case_names == ["Bolt preload", "Step 1: Tension x1"]
    bf, b0 = r.info["bolts"]["forces"]["M10"], r0.info["bolts"]["forces"]["M10"]
    assert bf["Bolt preload"]["F_axial"] == pytest.approx(F_V, rel=1e-6)
    assert bf["Step 1: Tension x1"]["F_axial"] == pytest.approx(F_V + b0["Tension"]["F_axial"], rel=1e-6)
    U0 = r0.U[:, :, 1] + r0.U[:, :, 0]                              # preload + tension
    assert r.U[:, :, 1] == pytest.approx(U0, abs=2e-6 * np.abs(U0).max())
    assert r.info["bolts"]["gaps_mm"]["M10"] == pytest.approx(r0.info["bolts"]["gaps_mm"]["M10"], rel=1e-5)
    assert max(r.equilibrium.values()) < 1e-5


@needs_ccx
def test_preloaded_bolted_joint_with_contact_separates():
    """Plates meshed apart with contact, M10 preloaded to F_V, the top pulled by F_A, then 3 F_A: equilibrium of the top
    plate F_bolt = F_A + F_contact in every step; closed: F_V < F_bolt << F_V + F_A; after the separation the contact
    force is 0 and the bolt carries 3 F_A alone (the elongation stays locked after the preload step: *BOUNDARY, FIXED)."""
    p, m, F_V, F_A = _bolted(True, "")
    a = _as_nonlinear(p, sequence="Tension*1, Tension*3", initial_increment=0.1, max_increment=0.25)
    r = nls.solve(build(p, m, a, "structural", None, {**nls.SETTINGS, **a.settings}))
    bolt = {k: v["F_axial"] for k, v in r.info["bolts"]["forces"]["M10"].items()}
    cont = {k: v["normal_N"] for k, v in r.info["contacts"][0]["forces"].items()}
    pre, s1, s2 = r.case_names
    assert bolt[pre] == pytest.approx(F_V, rel=1e-5) and cont[pre] == pytest.approx(F_V, rel=1e-5)
    assert bolt[s1] - cont[s1] == pytest.approx(F_A, rel=1e-5)
    assert F_V < bolt[s1] < F_V + 0.1 * F_A
    assert cont[s2] == 0.0 and bolt[s2] == pytest.approx(3 * F_A, rel=1e-5)
    assert max(r.equilibrium.values()) < 1e-5


def test_bolts_with_a_temperature_change_are_refused_in_the_deck(tmp_path):
    p, m, _, _ = _bolted(False, "")
    p.analyses[0].cases[0].loads.append(load_feature({"kind": "uniform_temperature", "T": 70.0}))
    p.materials[0].alpha = 12e-6
    a = _as_nonlinear(p)
    dm = build(p, m, a, "structural", None, dict(nls.SETTINGS))
    with pytest.raises(DeckError, match="thermal expansion of FE bolts"):
        ccxnl.write_nonlinear_deck(dm, tmp_path / "b.inp", [(-1, 0.0), (0, 1.0)], [None])


def test_load_path_follows_the_true_step_times():
    """A creep step holds the loads for its duration: the increments after it belong to the next step (one unit per step was assumed)."""
    from feab.backends.calculix.nonlinear import load_path
    u = np.array([[1.0, 0.0, 0.0]])
    disp = [(t, None, u) for t in (0.5, 1.0, 51.0, 101.0, 101.5, 102.0)]
    out = load_path(disp, [(0, 1.0), (0, 1.0), (0, 2.0)], [1.0, 101.0, 102.0])
    assert np.allclose(out["load_factor"], [0.5, 1.0, 1.0, 1.0, 1.5, 2.0])


def test_the_bolt_elongation_is_read_at_the_end_of_the_preload_step(monkeypatch):
    from types import SimpleNamespace

    from feab.analyses.nonlinear_static import _bolts
    from feab.backends.calculix import constraints
    g = np.array([[0.01, 0.02, 0.05, 0.05]])                                # 3 output times of the preload step, 1 of the load step
    monkeypatch.setattr(constraints, "bolt_forces", lambda *a: (np.zeros((1, 12, 4)), g))
    cp = SimpleNamespace(axial=[(0, 0, 0, 1000.0)])
    dm = SimpleNamespace(info={})
    out = _bolts(cp, None, dm, ["a", "b", "Preload", "L"], [(-1, 1.0), (0, 1.0)], None, 2)
    assert out["gaps_mm"] == {"Bolt 1": 0.05} and out["preload_case"] == "Preload"
