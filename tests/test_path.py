"""Results along a path and the stress linearization (stress classification line)."""
import numpy as np
import pytest

_trapz = getattr(np, "trapezoid", None) or np.trapz          # numpy 2 renamed trapz

from feab.app import Session
from feab.app.session import CommandError
from feab.post.path import PathError, linearize, points, simpson, tresca
from tests.test_remote import tube_sector

E, NU = 210000.0, 0.3


def test_simpson_and_the_linearization_of_known_fields():
    s = np.linspace(0, 4.0, 9)
    assert simpson(s ** 2, s) == pytest.approx(64 / 3, rel=1e-14)
    S = np.zeros((9, 6))
    S[:, 0] = 10 + 5 * (1 - s / 2)                             # membrane 10, bending 5 at s = 0
    S[:, 3] = 3.0
    r = linearize(s, S)
    assert r["membrane"]["xx"] == pytest.approx(10.0, rel=1e-13) and r["bending"]["xx"] == pytest.approx(5.0, rel=1e-13)
    assert r["membrane"]["xy"] == pytest.approx(3.0) and abs(r["bending"]["xy"]) < 1e-13
    assert abs(r["start"]["peak_von_mises"]) < 1e-12
    S[:, 1] = (s - 2.0) ** 2                                   # a quadratic: mean 4/3, no bending, peak 4 - 4/3 at the ends
    r = linearize(s, S)
    assert r["membrane"]["yy"] == pytest.approx(4 / 3, rel=1e-13) and abs(r["bending"]["yy"]) < 1e-13
    assert r["end"]["peak"]["yy"] == pytest.approx(4 - 4 / 3, rel=1e-12)
    assert tresca(np.array([3.0, -1.0, 0, 0, 0, 0])) == pytest.approx(4.0)
    with pytest.raises(PathError):
        points([0, 0, 0], [0, 0, 0], 5)


def tube_session(tmp_path, a, b, p):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 1, 1, 1]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=7.85e-9)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    m = tube_sector(a, b, n=(8, 12, 1))
    m.key = s._mesh_key("default")
    s._meshes["default"] = m
    s.run("add_analysis", name="S", type="static")
    for sel, comp in (("F3", "uy"), ("F4", "ux"), ("F5", "uz"), ("F6", "uz")):
        s.run("add_support", analysis="S", kind="displacement", selection=sel, **{comp: 0.0})
    s.run("add_load", analysis="S", case="P", kind="pressure", selection="F1", value=p)
    s.run("solve", analysis="S")
    return s


def test_thick_tube_linearization_matches_lame(tmp_path):
    """Free thick tube under inner pressure (plane strain): the hoop membrane = p a / (b - a) (equilibrium of the
    section), sigma_r = -p inside and 0 outside; the hoop m + b at the inner face is close to the Lame value."""
    a, b, p = 20.0, 40.0, 10.0
    s = tube_session(tmp_path, a, b, p)
    out = s.run("path_results", analysis="S", start=[a, 0, 5.0], end=[b, 0, 5.0], points=41)
    lin = out["linearization"]
    assert lin["thickness_mm"] == pytest.approx(b - a)
    assert lin["membrane"]["yy"] == pytest.approx(p * a / (b - a), rel=5e-3)
    sr = out["values"]["Sxx [MPa]"]
    assert sr[0] == pytest.approx(-p, rel=0.03) and abs(sr[-1]) < 0.03 * p
    A = p * a * a / (b * b - a * a)
    hoop = lambda r: A * (1 + b * b / (r * r))                  # noqa: E731
    r_ = np.linspace(a, b, 2001)
    m_exact = _trapz(hoop(r_), r_) / (b - a)
    b_exact = 6 / (b - a) ** 2 * _trapz(hoop(r_) * ((b - a) / 2 - (r_ - a)), r_)
    assert lin["bending"]["yy"] == pytest.approx(b_exact, rel=0.02)
    assert lin["membrane"]["yy"] == pytest.approx(m_exact, rel=5e-3)


def test_a_path_outside_the_mesh_is_refused(tmp_path):
    s = tube_session(tmp_path, 20.0, 40.0, 1.0)
    with pytest.raises(CommandError, match="outside the mesh"):
        s.run("path_results", analysis="S", start=[0, 0, 5.0], end=[40, 0, 5.0])
    one = s.run("path_results", analysis="S", start=[25, 0, 5.0], end=[35, 0, 5.0], points=5, fields=["von Mises"],
                linearize=False)
    assert list(one["values"]) == ["von Mises [MPa]"] and "linearization" not in one


def test_the_shear_fields_carry_the_kernel_order(tmp_path):
    """FEAB stores xx yy zz xy xz yz (CalculiX C3D10): a pure xz shear shows in the field Sxz, not in Syz."""
    from feab.app.results_api import describe
    from feab.kernel.elements import iso_C
    from feab.kernel.recovery import recover, von_mises
    from feab.post import StaticResults
    from tests.helpers import box_mesh
    m = box_mesh((1.0, 1.0, 1.0), (1, 1, 1))
    U = np.zeros((len(m.nodes), 3))
    U[:, 0] = 1e-3 * m.nodes[:, 2]
    S, _ = recover(m.nodes, m.tets, np.zeros(len(m.tets), int), iso_C(E, NU)[None], U.reshape(-1, 1))
    v = describe(StaticResults(["c"], U[:, :, None], S, von_mises(S), {"c": {}}, {"c": 0.0}))
    assert np.allclose(v.field("Sxz [MPa]", 0), E / (2 * (1 + NU)) * 1e-3) and np.allclose(v.field("Syz [MPa]", 0), 0)
