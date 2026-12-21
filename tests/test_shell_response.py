"""Harmonic, random and shock response of shells over a shell_modal basis: the modal method = the direct one, the static
limit, a cantilever strip against the closed forms of the beam, a mixed model and the refusals. Synthetic meshes, no Gmsh."""
import numpy as np
import pytest

from feab.analyses._response import ResponseError
from feab.app import CommandError, Session
from feab.discrete import DiscretizationError
from tests.test_shell_heat import plates

E, NU, RHO, G = 70000.0, 0.0, 2.7e-9, 9810.0
L, B, T = 100.0, 10.0, 1.0
BETA, GAIN = 1.8751040687, 1.5659870         # first mode of a cantilever: beta L, participation x tip value
F1 = BETA ** 2 / (2 * np.pi * L ** 2) * np.sqrt(E * T ** 2 / 12 / RHO)
ZETA = 0.02


def session(tmp_path, n=(20, 1), modes=6, mesh=None, thickness=T, support=None, basis=None) -> Session:
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, L, B, 1.0]])
    s.run("add_material", name="Al", E=E, nu=NU, rho=RHO)
    mesh = mesh or plates((L, B, *n, (0, 0, 0)))
    mesh.key = s._mesh_key()
    s._mesh = mesh
    for name, x in (("root", 0.0), ("tip", L)):
        s.run("add_selection", name=name, plane={"point": [x, 0, 0], "normal": [1, 0, 0], "tol": 1e-6})
    s.run("add_selection", name="all", faces=[1])
    s.run("set_shell_thickness", part="P1", thickness=thickness)
    s.run("add_analysis", name="Modal", type="shell_modal", modes=modes, **(basis or {}))
    s.run("add_support", analysis="Modal", **(support or {"kind": "shell_support", "selection": "root", "type": "fixed"}))
    return s


def response(s, name, type_, load=None, **settings):
    s.run("add_analysis", name=name, type=type_, **settings)
    s.run("link_analysis", analysis=name, role="basis", source="Modal")
    if load:
        s.run("add_load", analysis=name, case="C", **load)
        s.run("add_probe", analysis=name, name="tip", point=[L, B / 2, 0.0])
    return name


def solved(s, name):
    s.run("solve", analysis=name)
    return s.results(name)


@pytest.mark.parametrize("load", [{"kind": "sine_base", "direction": [0, 0.6, 0.8], "g": 1.0},
                                  {"kind": "shell_pressure", "selection": "all", "value": 1e-3}])
def test_modal_superposition_equals_the_direct_solution(tmp_path, load):
    s = session(tmp_path, n=(8, 1), modes=12)
    for m in ("modal", "direct"):
        response(s, m, "harmonic", load, f_min=5.0, f_max=600.0, points=30, method=m, damping=0.0, eta=0.03)
    a, b = solved(s, "modal"), solved(s, "direct")
    assert np.allclose(a.frequencies, b.frequencies)
    for k in ("max_u_mm", "max_vm_MPa", "max_acc_g"):
        assert np.allclose(a.curves[k], b.curves[k], rtol=5e-3), k
    assert np.allclose(a.probes["tip"]["u_mm"], b.probes["tip"]["u_mm"], rtol=1e-3, atol=2e-3 * np.abs(b.probes["tip"]["u_mm"]).max())


def test_low_frequency_sine_is_the_static_inertia_load(tmp_path):
    s = session(tmp_path)
    response(s, "H", "harmonic", {"kind": "sine_base", "direction": [0, 0, 1], "g": 1.0}, f_min=0.01, f_max=0.1, points=3)
    s.run("add_analysis", name="S", type="shell_static")
    s.run("add_support", analysis="S", kind="shell_support", selection="root", type="fixed")
    s.run("add_load", analysis="S", case="1g", kind="shell_acceleration", a=[0, 0, -G])
    h, st = solved(s, "H"), solved(s, "S")
    assert h.fields["u_mm"][:, 0] == pytest.approx(np.linalg.norm(st.U[:, :, 0], axis=1), rel=1e-3, abs=1e-9)    # lumped mass here, consistent load there
    assert h.fields["von_mises_MPa"][:, 0] == pytest.approx(st.vm[:, 0], rel=1e-2, abs=2e-3 * st.vm.max())
    assert h.info["physics"] == "shell"


def test_cantilever_strip_against_the_beam(tmp_path):
    """Resonance under a sine base, the RMS under white noise (Miles) and the shock peak of the first mode; the root stress
    is E t / 2 of the curvature of the mode, the same at both surfaces."""
    s = session(tmp_path, n=(40, 1), modes=4)
    response(s, "H", "harmonic", {"kind": "sine_base", "direction": [0, 0, 1], "g": 1.0}, f_min=20.0, f_max=200.0, points=20, damping=ZETA)
    response(s, "R", "random_vibration", {"kind": "random_base", "direction": [0, 0, 1], "psd": [[5, 1e-3], [300, 1e-3]]}, damping=ZETA)
    response(s, "S", "response_spectrum", {"kind": "shock_base", "direction": [0, 0, 1], "srs": [[10, 1e-6], [F1 * 0.99, 10.0], [F1 * 1.01, 10.0], [2000, 1e-6]]})
    w2 = (2 * np.pi * F1) ** 2
    assert solved(s, "Modal").frequencies[0] == pytest.approx(F1, rel=2e-3)
    curvature = 2 * BETA ** 2 / L ** 2 / 2                       # root curvature per unit tip deflection of the mode
    stress = {}
    for name, u, field, vm in (("H", GAIN * G / w2 / (2 * ZETA), "u_mm", "von_mises_MPa"),
                               ("R", GAIN * G / w2 * np.sqrt(np.pi / 2 * F1 / (2 * ZETA) * 1e-3), "u_rms_mm", "von_mises_rms_MPa"),
                               ("S", GAIN * G / w2 * 10.0, "u_mm", "von_mises_MPa")):
        r = solved(s, name)
        assert r.fields[field].max() == pytest.approx(u, rel=0.012), name
        stress[name] = r.fields[vm].max() / (E * T / 2 * curvature * u)
    assert all(0.95 < v < 1.02 for v in stress.values()), stress              # the facet strain is the mean over a facet
    p = s.results("R").info["probes"][0]
    assert p["method"] == "interpolated" and p["stress_surface"].startswith("top")


def test_membrane_plus_bending_takes_the_larger_surface(tmp_path):
    """An offset mesh under an in-plane + transverse sine load: the field is the larger of both surfaces (= shell_static)."""
    s = session(tmp_path)
    s.run("set_shell_thickness", part="P1", thickness=T, offset=0.5)
    F = {"kind": "shell_force", "selection": "tip", "F": [50.0, 0.0, -0.3]}
    response(s, "H", "harmonic", F, f_min=0.01, f_max=0.02, points=2)
    s.run("add_analysis", name="S", type="shell_static")
    s.run("add_support", analysis="S", kind="shell_support", selection="root", type="fixed")
    s.run("add_load", analysis="S", case="C", **F)
    h, st = solved(s, "H"), solved(s, "S")
    assert h.fields["von_mises_MPa"][:, 0] == pytest.approx(st.vm[:, 0], rel=1e-4, abs=1e-5)
    from feab.kernel.recovery import von_mises
    tip = int(np.argmin(np.linalg.norm(s._mesh.nodes - [L, B / 2, 0], axis=1)))
    assert h.probes["tip"]["von_mises_MPa"][0, 0] == pytest.approx(von_mises(st.S_top)[tip, 0], rel=1e-3)


def test_refusals(tmp_path):
    s = session(tmp_path, n=(4, 1))
    response(s, "H", "harmonic", f_min=1.0, f_max=2.0)
    s.run("add_load", analysis="H", case="C", kind="force", selection="tip", F=[0, 0, 1])
    with pytest.raises((CommandError, DiscretizationError, ResponseError), match="structural feature"):
        solved(s, "H")
    response(s, "P", "harmonic", {"kind": "sine_base", "direction": [0, 0, 1], "g": 1.0}, f_min=1.0, f_max=2.0)
    s.run("add_probe", analysis="P", name="far", point=[L / 2, B / 2, 5.0])
    with pytest.raises((CommandError, DiscretizationError, ResponseError), match="not on the shell"):
        s.run("solve", analysis="P")
    response(s, "Q", "harmonic", {"kind": "sine_base", "direction": [0, 0, 1], "g": 1.0}, f_min=1.0, f_max=2.0)
    s.run("add_support", analysis="Q", kind="shell_support", selection="tip", type="fixed")
    with pytest.raises((CommandError, DiscretizationError, ResponseError), match="other supports"):
        s.run("solve", analysis="Q")
