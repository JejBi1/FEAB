"""Margins of safety in the form of ECSS-E-ST-32-10 (feab_space/margins.py, session command `margins`).

Reference: a bar 10 x 10 x 60 mm on rollers pulled along z carries the uniform stress sigma = F / A (uniaxial, exact for
tet10), so every margin has the closed form Re / (FOSY KM KP KQ sigma) - 1."""
import numpy as np
import pytest

from feab.app.session import CommandError
from feab_space.margins import Factors, MarginError, governing, part_margins, qsl_vectors
from tests.test_section import bar_session
from tests.test_temperature_coverage import held_bar_session

F, A = 20000.0, 100.0                       # sigma = 200 MPa
Re, Rm = 300.0, 450.0
ROLLERS = [{"kind": "displacement", "selection": "F5", "uz": 0.0}, {"kind": "displacement", "selection": "F1", "ux": 0.0},
           {"kind": "displacement", "selection": "F3", "uy": 0.0}]


def session(tmp_path, cases):
    s = bar_session(tmp_path, ROLLERS, cases, two_parts=True)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=7.85e-9, Re=Re, Rm=Rm)
    s.run("solve", analysis="S")
    return s


def test_margins_of_a_uniform_bar_follow_the_closed_form(tmp_path):
    s = session(tmp_path, {"Pull": {"kind": "force", "selection": "F6", "F": [0, 0, F]}})
    out = s.run("margins", analysis="S", FOSY=1.25, FOSU=1.4, KM=1.1)
    sd = 1.1 * F / A
    for p in ("Low", "High"):
        row = out["parts"][p]
        assert row["sigma_MPa"] == pytest.approx(F / A, rel=1e-9)
        assert row["MoS_yield"] == pytest.approx(Re / (1.25 * sd) - 1, rel=1e-9)
        assert row["MoS_ultimate"] == pytest.approx(Rm / (1.4 * sd) - 1, rel=1e-9)
    assert out["minimum"]["MoS_min"] == pytest.approx(Re / (1.25 * sd) - 1, rel=1e-9)   # 0.091: yield governs
    assert out["pass"] and out["design_load_factor"] == pytest.approx(1.1)
    low = s.run("margins", analysis="S", KQ=1.25, KM=1.1, FOSY=1.25, parts=["Low"])
    assert list(low["parts"]) == ["Low"] and not low["pass"]       # x 1.25 at qualification level: -0.127


def test_quasi_static_loads_superpose_the_unit_cases(tmp_path):
    """Unit cases: 'Z' = the pull, 'X' and 'Y' without load (the bar has no lateral stress): the QSL 7.5 g axial with
    3 g lateral gives 7.5 x the stress of 'Z' as the governing case."""
    s = session(tmp_path, {"Z": {"kind": "force", "selection": "F6", "F": [0, 0, 1000.0]},
                           "X": {"kind": "force", "selection": "F6", "F": [0, 0, 0.0]},
                           "Y": {"kind": "force", "selection": "F6", "F": [0, 0, 0.0]}})
    out = s.run("margins", analysis="S", unit_cases={"x": "X", "y": "Y", "z": "Z"}, axial_g=7.5, lateral_g=3.0, directions=8)
    assert out["load_cases"] == 2 + 2 * 8 + 8
    sig = 7.5 * 1000.0 / A
    assert out["minimum"]["sigma_MPa"] == pytest.approx(sig, rel=1e-9)
    assert out["minimum"]["MoS_yield"] == pytest.approx(Re / (1.1 * sig) - 1, rel=1e-9)
    assert out["minimum"]["case"].startswith("QSL +7.5 g z") or out["minimum"]["case"].startswith("QSL -7.5 g z")


def test_excluded_selections_and_refusals(tmp_path):
    s = session(tmp_path, {"Pull": {"kind": "force", "selection": "F6", "F": [0, 0, F]}})
    out = s.run("margins", analysis="S", exclude=["F6"], exclude_radius=5.0)
    assert out["nodes_not_counted"] > 0 and out["parts"]["High"]["xyz"][2] < 55.0 - 1e-9
    with pytest.raises(CommandError, match="at least 1"):
        s.run("margins", analysis="S", FOSY=0.9)
    with pytest.raises(CommandError, match="unit_cases"):
        s.run("margins", analysis="S", unit_cases={"x": "Pull"})


def test_qsl_vectors_and_the_governing_row():
    v = dict(qsl_vectors(6.0, 2.0, "x", 4))
    assert len(v) == 2 + 2 * 4 + 4
    assert np.allclose(v["QSL +6 g x, 2 g lateral at 90 deg"], [6.0, 0.0, 2.0])
    assert np.allclose(v["QSL 2 g lateral at 0 deg"], [0.0, 2.0, 0.0])
    with pytest.raises(MarginError):
        qsl_vectors(1.0, 1.0, "w")
    vm, part = np.array([100.0, 150.0, 80.0]), np.array([0, 0, 1])
    rows = part_margins(vm, part, [300.0, 0.0], [400.0, 0.0], Factors())
    assert rows[0]["node"] == 1 and rows[1]["MoS_yield"] is None
    g = governing({"A": rows, "B": part_margins(2 * vm, part, [300.0, 0.0], [400.0, 0.0], Factors())})
    assert g[0]["case"] == "B" and 1 not in g                     # a part without Re / Rm has no margin


@pytest.mark.parametrize("heated", [0, 1])
def test_each_part_is_assessed_with_its_own_stress_at_the_interface(tmp_path, heated):
    """Aluminium on steel, heated: at the nodes of the interface each part has its own stress and its own strength; the
    result must not depend on which part owns the shared nodes."""
    from feab.app import Session
    from feab.kernel.recovery import von_mises
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 10, 10], [20, 0, 0, 20, 10, 10]])
    s.run("set_mesh", size=5.0)
    s.run("add_material", name="Alu", E=70000.0, nu=0.33, alpha=23e-6, Re=280.0, Rm=320.0)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, alpha=12e-6, Re=100.0, Rm=1000.0)
    parts = s.run("mesh")["parts"]
    s.run("assign_material", part=parts[heated], material="Steel")
    s.run("assign_material", part=parts[1 - heated], material="Alu")
    s.run("add_analysis", name="A")
    for i, n in enumerate("xyz"):
        s.run("add_selection", name=n, plane={"point": [0, 0, 0], "normal": [float(i == j) for j in range(3)], "tol": 1e-6})
        s.run("add_support", analysis="A", kind="displacement", selection=n, **{"u" + n: 0.0})
    s.run("add_load", analysis="A", case="T", kind="uniform_temperature", T=120.0, T_ref=20.0)
    s.run("solve", analysis="A")
    m, res, out = s.mesh_object(), s.results("A"), s.run("margins", analysis="A")["parts"]
    plastic = s.run("plasticity_assessment", analysis="A")
    for p, name in enumerate(parts):
        nodes = np.unique(m.tets[m.tet_part == p])
        vm = von_mises(res.part_stress(p)[nodes])[:, 0].max()
        assert out[name]["sigma_MPa"] == pytest.approx(vm, rel=1e-9)
        assert out[name]["MoS_yield"] == pytest.approx(s.project.material_of(name).Re / (1.1 * vm) - 1, rel=1e-9)
        assert out[name]["node"] in nodes
    steel = next(r for r in next(iter(plastic["cases"].values())) if r["part"] == parts[heated])
    nodes = np.unique(m.tets[m.tet_part == heated])
    assert steel["elastic_MPa"] == pytest.approx(von_mises(res.part_stress(heated)[nodes])[:, 0].max(), rel=1e-9)


def test_the_default_directions_of_the_lateral_load_miss_less_than_half_a_percent():
    """A stress proportional to the lateral g along any direction: the largest of the generated vectors against the exact one."""
    d = np.array([v[:2] for name, v in qsl_vectors(0.0, 1.0)])
    t = np.linspace(0, 2 * np.pi, 721)
    worst = (d @ np.array([np.cos(t), np.sin(t)])).max(axis=0).min()
    assert worst > 1 - 0.0045


def test_margins_with_Re_of_T(tmp_path):
    """A held bar heated by 100 K: Re(T), Rm(T) of the material table at the node temperature (from
    tests/test_temperature_coverage.py)."""
    s = held_bar_session(tmp_path, [{"T": 20, "Re": 300.0, "Rm": 500.0, "E": 210000.0}, {"T": 420, "Re": 100.0, "Rm": 200.0,
                                                                                         "E": 170000.0}])
    out = s.run("margins", analysis="A", FOSY=1.0, FOSU=1.0)
    row = out["cases"]["Hot"][0]
    vm = 200000 * 1.2e-5 * 100                                          # E(120) alpha dT
    assert row["Re"] == pytest.approx(250.0) and row["T_degC"] == pytest.approx(120.0)
    assert row["MoS_yield"] == pytest.approx(250.0 / vm - 1, rel=1e-6)
    assert row["MoS_ultimate"] == pytest.approx(425.0 / vm - 1, rel=1e-6)
    s.close()


def test_the_commands_of_the_module_are_registered_read_only_where_they_only_read():
    from feab.app import session as session_mod
    assert session_mod.is_readonly("margins") and session_mod.is_readonly("gmat_orbit")
    assert not session_mod.is_readonly("bolt_margins") and not session_mod.is_readonly("import_gmat")
