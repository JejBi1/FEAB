"""Model checks (NASA-STD-5002B 4.9.3.1): mass properties against closed forms, free-free rigid modes, rigid-motion strain
energy, 1 g reactions = weight, a grounded and a mechanism model that fail, the optional modal-basis link in a session."""
import numpy as np
import pytest

from feab.analyses import model_check
from feab.app import Session
from feab.discrete import build
from feab.model import Analysis, Project, Selection, load_feature
from tests.helpers import box_mesh

E, NU, RHO = 210000.0, 0.3, 7.85e-9


def project(supports, **settings):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r, "rho": %r}]}' % (E, NU, RHO))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    p.analyses = [Analysis(name="C", type="model_check", supports=[load_feature(s) for s in supports],
                           settings={k: float(v) for k, v in settings.items()})]
    return p


def discrete(p, mesh):
    return build(p, mesh, p.analyses[0], "structural", None, {**model_check.SETTINGS, **p.analyses[0].settings}, False)


def run(p, mesh, extra=None):
    dm = discrete(p, mesh)
    if extra:
        dm.arrays.update(extra)
    return model_check.solve(dm)


FIXED = [{"kind": "fixed", "selection": "F5"}]


def test_mass_properties_of_a_box_against_the_closed_form():
    a, b, c = 20.0, 30.0, 60.0
    r = run(project(FIXED), box_mesh((a, b, c), (2, 2, 4)))
    mp = r.mass_properties
    m = RHO * a * b * c
    assert mp["mass_t"] == pytest.approx(m, rel=1e-12)
    assert mp["mass_element_integration_t"] == pytest.approx(m, rel=1e-12)
    assert np.allclose(mp["cg_mm"], [a / 2, b / 2, c / 2], rtol=1e-12)
    Jcg = np.diag([b * b + c * c, a * a + c * c, a * a + b * b]) * m / 12
    assert np.allclose(mp["inertia_cg_t_mm2"], Jcg, rtol=1e-9, atol=1e-9 * Jcg.max())
    Jo = np.array([[(b * b + c * c) / 3, -a * b / 4, -a * c / 4],
                   [-a * b / 4, (a * a + c * c) / 3, -b * c / 4],
                   [-a * c / 4, -b * c / 4, (a * a + b * b) / 3]]) * m
    assert np.allclose(mp["inertia_origin_t_mm2"], Jo, rtol=1e-9, atol=1e-9 * Jo.max())
    assert r.check("mass")["status"] == "pass"
    assert r.check("effective_mass")["status"] == "not_applicable"
    # the supports do not change the mass properties: ALL DOFs count
    free = run(project([]), box_mesh((a, b, c), (2, 2, 4)))
    assert free.mass_properties["mass_t"] == pytest.approx(m, rel=1e-12)


def test_targets_pass_and_fail():
    mesh = box_mesh((20.0, 30.0, 60.0), (1, 1, 2))
    m = RHO * 36000
    ok = run(project(FIXED, target_mass=m * 1.005, mass_tol=0.01, target_cg_x=10, target_cg_y=15, target_cg_z=30, cg_tol=0.1), mesh)
    assert ok.check("target_mass")["status"] == "pass" and ok.check("target_cg")["status"] == "pass"
    bad = run(project(FIXED, target_mass=m * 1.05, target_cg_z=31, cg_tol=0.5), mesh)
    assert bad.check("target_mass")["status"] == "fail" and bad.check("target_cg")["status"] == "fail"
    assert not bad.passed


def test_free_free_six_rigid_modes_below_the_nasa_limit():
    # large coarse elements: the float64 rounding floor of K (~1e-4 Hz here) is not the limit
    r = run(project(FIXED), box_mesh((2000.0, 2000.0, 6000.0), (2, 2, 6)))
    c = r.check("free_free")
    assert c["status"] == "pass", c["explanation"]
    assert len(c["value"]["rigid_Hz"]) == 6 and max(abs(f) for f in c["value"]["rigid_Hz"]) < 1e-4
    assert c["value"]["first_elastic_Hz"] > 100
    assert r.passed


def test_fine_stiff_mesh_is_at_the_rounding_floor_warning_not_failure():
    r = run(project(FIXED), box_mesh((20.0, 20.0, 60.0), (2, 2, 6)))
    c = r.check("free_free")
    rigid = np.abs(c["value"]["rigid_Hz"])
    floor = c["value"]["rounding_floor_Hz"]
    assert floor > 1e-4 and rigid.max() <= floor                 # rounding of the stored K, not grounding
    assert c["status"] in ("pass", "warning")
    assert r.check("strain_energy")["status"] == "pass"


def test_rigid_motion_strain_energy_is_zero():
    r = run(project(FIXED), box_mesh((20.0, 30.0, 60.0), (2, 2, 4)))
    c = r.check("strain_energy")
    assert c["status"] == "pass"
    for k, e in c["value"].items():
        assert abs(e) <= 1e-4 * c["limit"][k]                       # 1e-14 of max K_ii max |r|^2: rounding only
        assert c["force_ratio"][k] < 1e-12


def test_unit_gravity_reactions_equal_the_weight():
    a, b, c = 20.0, 30.0, 60.0
    r = run(project(FIXED), box_mesh((a, b, c), (2, 2, 4)))
    g = r.check("gravity")
    assert g["status"] == "pass"
    W = RHO * a * b * c * 9810.0
    for d, axis in enumerate("xyz"):
        s = np.asarray(g["value"]["reaction_sum_N"][axis])
        assert s[d] == pytest.approx(-W, rel=1e-6)
        assert np.abs(np.delete(s, d)).max() < 1e-6 * W
        assert g["value"]["relative_deviation"][axis] < 1e-9
    assert r.U_1g.shape == (len(r.U_1g), 3, 3)
    assert g["value"]["max_displacement_mm"]["x"] > 0
    free = run(project([]), box_mesh((a, b, c), (1, 1, 2)))
    assert free.check("gravity")["status"] == "not_applicable"


def test_grounded_model_fails_strain_energy_and_free_free():
    mesh = box_mesh((20.0, 20.0, 60.0), (2, 2, 6))
    node = int(np.argmax(mesh.nodes[:, 2]))
    spring = {"stiffness_conn": np.array([[3 * node]]), "stiffness_blocks": np.array([[[1.0]]])}   # 1 N/mm to ground in x
    r = run(project(FIXED), mesh, spring)
    se = r.check("strain_energy")
    assert se["status"] == "fail" and "tx" in se["explanation"]
    assert se["value"]["tx"] == pytest.approx(0.5, rel=1e-6)     # + the rounding of the element K (1.7e-8 N mm)
    ff = r.check("free_free")
    assert ff["status"] == "fail" and "grounded" in ff["explanation"]
    assert not r.passed
    # under 1 g in x the spring carries a part of the weight to ground: the support reactions miss it
    g = r.check("gravity")
    assert g["status"] == "fail" and g["value"]["relative_deviation"]["x"] > 1e-6
    assert g["value"]["relative_deviation"]["z"] < 1e-6             # only the Poisson motion in x loads the spring


def test_mechanism_fails_the_gravity_check():
    only_z = [{"kind": "displacement", "selection": "F5", "uz": 0}]
    r = run(project(only_z), box_mesh((20.0, 20.0, 60.0), (1, 1, 2)))
    assert r.check("gravity")["status"] == "fail"


def test_results_round_trip(tmp_path):
    r = run(project(FIXED, cutoff_Hz=100), box_mesh((20.0, 30.0, 60.0), (1, 1, 2)))
    r.save(tmp_path / "r.npz")
    q = model_check.Results.load(tmp_path / "r.npz")
    assert q.summary()["checks"] == r.summary()["checks"]
    assert np.array_equal(q.free_frequencies, r.free_frequencies)
    assert r.check("cutoff")["status"] == "not_applicable"


def session(tmp_path, L=(8.0, 16.0, 200.0), n=(2, 2, 20)) -> Session:
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, *L]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=RHO)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh(L, n)
    mesh.key = s._mesh_key()
    s._mesh = mesh
    return s


def test_session_without_and_with_a_modal_basis(tmp_path):
    s = session(tmp_path)
    s.run("add_analysis", name="Check", type="model_check", cutoff_Hz=100.0)
    s.run("add_support", analysis="Check", kind="fixed", selection="F5")
    out = s.run("solve", analysis="Check")                          # the basis link is optional
    rows = {c["id"]: c for c in out["checks"]}
    assert rows["effective_mass"]["status"] == "not_applicable" and rows["gravity"]["status"] == "pass"
    assert "LAR 69" in rows["free_free"]["reference"] and "1.0E-4 Hz" in rows["free_free"]["reference"]
    s.run("add_analysis", name="Modal", type="modal", modes=4.0)
    s.run("add_support", analysis="Modal", kind="fixed", selection="F5")
    s.run("link_analysis", analysis="Check", role="basis", source="Modal")
    assert s.run("state", analysis="Check") == "needs_update"
    out = s.run("solve", analysis="Check")
    rows = {c["id"]: c for c in out["checks"]}
    eff = rows["effective_mass"]
    # 4 modes of a cantilever: the 2 + 2 bending modes in x, y carry ~61 % + ~19 %; z (axial) nothing -> below the goal
    assert eff["status"] == "warning" and eff["value"]["z"] < 0.1 and 0.6 < eff["value"]["x"] < 0.95
    assert "goal" in eff["reference"]
    cut = rows["cutoff"]
    modal = s.results("Modal")
    assert cut["value"] == pytest.approx(float(modal.frequencies.max()), rel=1e-12)
    assert cut["status"] == ("pass" if modal.frequencies.max() >= 150 else "fail")
    graph = s.run("project_graph")
    card = next(c for c in graph["analyses"] if c["name"] == "Check")
    assert card["state"] == "up_to_date" and any("Effective mass" in w for w in card["checks"]["warnings"])


# ------------------------------------------------------------------------------------------------ unit temperature (ECSS-E-ST-32-03)
def _thermal(p, mesh, alphas):
    from feab.model.schema import dump
    dm = discrete(p, mesh)
    for m, a in zip(p.materials, alphas):
        m.alpha = a
    dm.info["material_data"] = {m.name: dump(m) for m in p.materials}      # what the session adds (MATERIAL_DATA)
    return model_check.solve(dm)


def test_unit_temperature_of_one_material_is_stress_free():
    r = _thermal(project(FIXED), box_mesh((20.0, 30.0, 60.0), (2, 2, 4)), [12e-6])
    row = r.check("unit_temperature")
    assert row["status"] == "pass" and row["value"]["relative"] < 1e-9
    # free expansion alpha dT (x - a) plus the rigid motion that the 3-2-1 support leaves: of the order alpha dT x the size
    d = 12e-6 * np.sqrt(20 ** 2 + 30 ** 2 + 60 ** 2)
    assert 0.5 * d < row["value"]["max_displacement_mm"] < 2 * d
    assert "material_data" not in r.info
    assert _thermal(project(FIXED), box_mesh((20.0, 30.0, 60.0), (1, 1, 2)), [0.0]).check("unit_temperature")["status"] == "not_applicable"


def test_unit_temperature_finds_a_rigid_face_and_two_alphas():
    """A point mass on a rigid face (RBE2-like) holds the face from expanding: the check fails and names a node of that
    face; two parts of different alpha bonded together: stressed by design, a warning."""
    import dataclasses as dc
    mesh = box_mesh((20.0, 20.0, 40.0), (2, 2, 4))
    p = project(FIXED)
    p.analyses[0].connections = [load_feature({"kind": "point_mass", "selection": "F6", "mass": 1e-3, "behavior": "rigid"},
                                              "C", "connection")]
    row = _thermal(p, mesh, [12e-6]).check("unit_temperature")
    assert row["status"] == "fail" and row["value"]["relative"] > 1e-3
    assert mesh.nodes[row["value"]["node"], 2] == pytest.approx(40.0)          # at the rigid face
    c = mesh.nodes[mesh.tets[:, :4]].mean(axis=1)
    two = dc.replace(mesh, tet_part=(c[:, 2] > 20.0).astype(np.int32), part_names=["Al", "Steel"])
    p2 = project(FIXED)
    p2.materials.append(dc.replace(p2.materials[0], name="Alu", E=70000.0))
    p2.assignment = {"Al": "Alu", "Steel": "Steel"}
    row2 = _thermal(p2, two, [12e-6, 23e-6]).check("unit_temperature")
    assert row2["status"] == "warning" and row2["value"]["relative"] > 1e-2
