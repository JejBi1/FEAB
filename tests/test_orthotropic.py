"""Coordinate systems and orthotropic materials: the elasticity in material axes, its rotation, exact patch tests, the
CalculiX / Nastran material cards, the commands and the references of a coordinate system."""
import numpy as np
import pytest

from feab.analyses import static
from feab.discrete import DiscretizationError, build, conductivity, elasticity
from feab.kernel.csys import axes, local_axes, to_local
from feab.kernel.elements import iso_C, ortho_C, rotate_C, strain_rotation
from feab.model import CoordinateSystem, Project, SchemaError, load
from tests.helpers import box_mesh
from tests.test_static import SYM, project

E1, E2, E3, NU12, NU13, NU23, G12, G13, G23 = 140000.0, 10000.0, 9000.0, 0.3, 0.25, 0.4, 5000.0, 4500.0, 3500.0


def ortho_material(**kw) -> dict:
    return {"name": "CFRP", "E": E1, "nu": NU12, "model": "orthotropic", "E2": E2, "E3": E3, "nu13": NU13, "nu23": NU23,
            "G12": G12, "G13": G13, "G23": G23, "rho": 1.6e-9, **kw}


def test_isotropic_constants_give_the_isotropic_matrix():
    E, nu = 210000.0, 0.3
    G = E / (2 * (1 + nu))
    assert np.allclose(ortho_C(E, E, E, nu, nu, nu, G, G, G), iso_C(E, nu), rtol=1e-12, atol=1e-6)


def test_compliance_of_the_orthotropic_matrix():
    S = np.linalg.inv(ortho_C(E1, E2, E3, NU12, NU13, NU23, G12, G13, G23))
    assert S[0, 0] == pytest.approx(1 / E1) and S[1, 1] == pytest.approx(1 / E2) and S[2, 2] == pytest.approx(1 / E3)
    assert S[1, 0] == pytest.approx(-NU12 / E1) and S[2, 1] == pytest.approx(-NU23 / E2)
    assert S[3, 3] == pytest.approx(1 / G12) and S[4, 4] == pytest.approx(1 / G13) and S[5, 5] == pytest.approx(1 / G23)


def test_constants_that_are_not_positive_definite_are_refused():
    with pytest.raises(ValueError, match="positive definite"):
        ortho_C(E1, E2, E3, 4.0, NU13, NU23, G12, G13, G23)


def test_rotation_keeps_an_isotropic_matrix_and_the_energy():
    rng = np.random.default_rng(1)
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    assert np.allclose(rotate_C(iso_C(70000, 0.33), Q), iso_C(70000, 0.33), atol=1e-7)
    C = ortho_C(E1, E2, E3, NU12, NU13, NU23, G12, G13, G23)
    eps_g = rng.normal(size=6)
    eps_l = strain_rotation(Q) @ eps_g
    assert eps_g @ rotate_C(C, Q) @ eps_g == pytest.approx(eps_l @ C @ eps_l, rel=1e-12)


def test_material_axis_1_along_global_y_swaps_e1_and_e2():
    cs = CoordinateSystem("Fibres", origin=(0, 0, 0), z=(0, 0, 1), x=(0, 1, 0))       # axis 1 = global y, axis 2 = -x
    Cg = rotate_C(ortho_C(E1, E2, E3, NU12, NU13, NU23, G12, G13, G23), axes(cs))
    S = np.linalg.inv(Cg)
    assert 1 / S[1, 1] == pytest.approx(E1) and 1 / S[0, 0] == pytest.approx(E2)


def test_cylindrical_axes_and_coordinates():
    cs = CoordinateSystem("Cyl", kind="cylindrical", origin=(1, 2, 0), z=(0, 0, 1), x=(1, 0, 0))
    X = np.array([[3.0, 2.0, 5.0], [1.0, 5.0, -1.0], [1.0, 2.0, 7.0]])
    A, on = local_axes(cs, X)
    assert np.allclose(A[0], [[1, 0, 0], [0, 1, 0], [0, 0, 1]]) and np.allclose(A[1, 0], [0, 1, 0]) and np.allclose(A[1, 1], [-1, 0, 0])
    assert on.tolist() == [False, False, True] and np.allclose(A[2, 0], [1, 0, 0])
    assert np.allclose(to_local(cs, X)[:2], [[2.0, 0.0, 5.0], [3.0, np.pi / 2, -1.0]])


def test_a_coordinate_system_with_x_along_z_is_refused():
    with pytest.raises(SchemaError, match="parallel"):
        load(CoordinateSystem, {"name": "Bad", "z": [0, 0, 2], "x": [0, 0, -1]}, "cs")


def _ortho_project(supports, loads, orientation=""):
    p = project(supports, loads)
    p.materials = [load(type(p.materials[0]), ortho_material(orientation=orientation), "m")]
    p.default_material = "CFRP"
    p.coordinate_systems = [CoordinateSystem("Rot", z=(0, 0, 1), x=(0, 1, 0)), CoordinateSystem("Skew", z=(0.2, 0.1, 1.0), x=(1.0, 0.5, 0.0))]
    p.validate()
    return p


@pytest.mark.parametrize("orientation, axis, modulus", [("", 0, E1), ("Rot", 0, E2), ("Rot", 1, E1)])
def test_uniform_tension_of_an_orthotropic_block_is_exact(orientation, axis, modulus):
    """Tension along a global axis of a block held on three symmetry planes: the strain is sigma / E of the material axis
    that lies along the load (patch test, exact for tet10)."""
    L = (10.0, 12.0, 14.0)
    m = box_mesh(L, (2, 2, 2))
    sigma = 50.0
    face = 2 * axis + 2                                     # the face x = Lx or y = Ly
    p = _ortho_project(SYM, {"T": [{"kind": "pressure", "selection": f"F{face}", "value": -sigma}]}, orientation)
    r = static.solve(build(p, m, p.analyses[0]))
    U = r.U[:, :, 0]
    assert np.allclose(U[:, axis], sigma / modulus * m.nodes[:, axis], rtol=1e-9, atol=1e-12)
    assert np.allclose(r.S[:, axis, 0], sigma, rtol=1e-8)


def test_orthotropic_conductivity_in_material_axes():
    p = _ortho_project(SYM, {}, "Rot")
    m = p.materials[0]
    m.k, m.k2, m.k3 = 5.0, 1.0, 0.0
    K = conductivity(p, m)
    assert np.allclose(K, np.diag([1.0, 5.0, 5.0]))       # axis 1 (k) along y, axis 2 (k2) along -x, axis 3 (k = k) along z


def test_orientation_must_be_rectangular_and_known():
    p = _ortho_project(SYM, {}, "Rot")
    p.coordinate_systems.append(CoordinateSystem("C", kind="cylindrical"))
    p.materials[0].orientation = "C"
    with pytest.raises(SchemaError, match="rectangular"):
        p.validate()
    p.materials[0].orientation = "Nope"
    with pytest.raises(DiscretizationError, match="unknown coordinate system"):
        elasticity(p, p.materials[0])


def test_isotropic_material_saves_no_orthotropic_keys_and_round_trips():
    p = _ortho_project(SYM, {}, "Rot")
    p.materials.append(load(type(p.materials[0]), {"name": "Steel", "E": 210000.0}, "m"))
    data = p.to_json()
    q = Project.from_json(data)
    assert q.materials[0].model == "orthotropic" and q.materials[0].orientation == "Rot" and q.csys("Rot").x == (0.0, 1.0, 0.0)
    import json
    steel = json.loads(data)["materials"][1]
    assert "model" not in steel and "E2" not in steel and "orientation" not in steel


def test_calculix_cards_of_an_orthotropic_material(tmp_path):
    from feab.backends.calculix.deck import write_deck
    p = _ortho_project([{"kind": "fixed", "selection": "F1"}], {"T": [{"kind": "force", "selection": "F2", "F": [10, 0, 0]}]}, "Rot")
    dm = build(p, box_mesh((10, 10, 10), (1, 1, 1)), p.analyses[0])
    info = write_deck(dm, tmp_path / "m.inp")
    txt = (tmp_path / "m.inp").read_text()
    assert "*ELASTIC, TYPE=ANISO" in txt and info["materials"][0]["anisotropic"]
    rows = txt.split("*ELASTIC, TYPE=ANISO\n")[1].splitlines()[:3]
    vals = [float(v) for r in rows for v in r.split(",")]
    C = dm.Ctab[0]
    assert len(vals) == 21 and vals[0] == pytest.approx(C[0, 0]) and vals[1] == pytest.approx(C[0, 1])
    assert vals[2] == pytest.approx(C[1, 1]) and vals[20] == pytest.approx(C[5, 5])


def test_coordinate_system_commands_and_references():
    from feab.app import CommandError, Session
    with Session(in_process=True) as s:
        s.run("add_coordinate_system", name="Rot", z=[0, 0, 1], x=[0, 1, 0])
        s.run("add_material", name="CFRP", **{k: v for k, v in ortho_material(orientation="Rot").items() if k != "name"})
        with pytest.raises(CommandError, match="used by"):
            s.run("remove_coordinate_system", name="Rot")
        s.run("rename", kind="csys", name="Rot", new_name="Fibres")
        assert s.project_data().material("CFRP").orientation == "Fibres"
        out = s.run("remove_coordinate_system", name="Fibres", force=True)
        assert out["removed_users"] and s.project_data().material("CFRP").orientation == ""


def test_orthotropic_static_and_modal_agree_with_calculix(tmp_path):
    """The rotated orthotropic matrix written as *ELASTIC, TYPE=ANISO: ccx solves the same discrete model."""
    from feab.analyses import modal
    from feab.backends import calculix
    if calculix.find_ccx() is None:
        pytest.skip("CalculiX (ccx) not found: set FEAB_CCX")
    p = _ortho_project([{"kind": "fixed", "selection": "F5"}],
                       {"Tip": [{"kind": "force", "selection": "F6", "F": [100, -50, 20]}],
                        "Gravity": [{"kind": "acceleration", "a": [0, 0, -9810]}]}, "Skew")
    m = box_mesh((10, 12, 60), (2, 2, 6))
    dm = build(p, m, p.analyses[0])
    r = calculix.cross_check(dm, static.solve(dm), "static", tmp_path / "s", threads=2)
    assert r["agrees"], r["worst"]
    p.analyses[0].type, p.analyses[0].cases = "modal", []
    p.analyses[0].settings = {"modes": 2}         # modes 3, 4 of this mesh differ by ~1e-4 from ccx also for an isotropic steel
    dm = build(p, m, p.analyses[0], "structural", None, {**modal.SETTINGS, "modes": 2}, False)
    r = calculix.cross_check(dm, modal.solve(dm), "modal", tmp_path / "m", threads=2)
    assert r["agrees"], r["worst"]
