"""Margins of safety in the form of ECSS-E-ST-32-10 (feab/post/margins.py, session command `margins`).

Reference: a bar 10 x 10 x 60 mm on rollers pulled along z carries the uniform stress sigma = F / A (uniaxial, exact for
tet10), so every margin has the closed form Re / (FOSY KM KP KQ sigma) - 1."""
import numpy as np
import pytest

from feab.app.session import CommandError
from feab.post.margins import Factors, MarginError, governing, part_margins, qsl_vectors
from tests.test_section import bar_session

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
    out = s.run("margins", analysis="S", unit_cases={"x": "X", "y": "Y", "z": "Z"}, axial_g=7.5, lateral_g=3.0)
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
