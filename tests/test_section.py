"""Section force through a plane cut and through the interface of two parts."""
import dataclasses as dc

import numpy as np
import pytest

from feab.app import Session
from feab.app.session import CommandError
from tests.helpers import box_mesh

E, NU, ALPHA = 210000.0, 0.3, 12e-6
L, H, P = 60.0, 10.0, 500.0


def bar_session(tmp_path, supports, loads, two_parts=False):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, H, H, L]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=7.85e-9, alpha=ALPHA)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    m = box_mesh((H, H, L), (2, 2, 6))
    if two_parts:
        c = m.nodes[m.tets[:, :4]].mean(axis=1)
        m = dc.replace(m, tet_part=(c[:, 2] > 30.0).astype(np.int32), part_names=["Low", "High"])
    m.key = s._mesh_key("default")
    s._meshes["default"] = m
    s.run("add_analysis", name="S", type="static")
    for sup in supports:
        s.run("add_support", analysis="S", **sup)
    for case, ld in loads.items():
        s.run("add_load", analysis="S", case=case, **ld)
    return s


def test_cut_of_a_cantilever_carries_the_shear_and_the_moment(tmp_path):
    s = bar_session(tmp_path, [{"kind": "fixed", "selection": "F5"}],
                    {"T": {"kind": "force", "selection": "F6", "F": [P, 0, 0]}})
    out = s.run("section_force", analysis="S", point=[H / 2, H / 2, 20.0], normal=[0, 0, 1])
    r = out["cases"]["T"]
    assert np.allclose(r["force_N"], [-P, 0, 0], atol=1e-8 * P)
    assert np.allclose(r["moment_Nmm"], [0, -P * (L - 20.0), 0], rtol=1e-9, atol=1e-6 * P * L)
    assert r["shear_force_N"] == pytest.approx(P, rel=1e-9) and abs(r["normal_force_N"]) < 1e-8 * P
    assert r["bending_moment_Nmm"] == pytest.approx(P * (L - 20.0), rel=1e-9) and abs(r["torsion_Nmm"]) < 1e-6 * P * L


def test_interface_of_two_parts_equals_the_plane_cut(tmp_path):
    s = bar_session(tmp_path, [{"kind": "fixed", "selection": "F5"}],
                    {"T": {"kind": "force", "selection": "F6", "F": [0, P, -2 * P]}}, two_parts=True)
    a = s.run("section_force", analysis="S", point=[H / 2, H / 2, 30.0], normal=[0, 0, 1])["cases"]["T"]
    b = s.run("section_force", analysis="S", point=[H / 2, H / 2, 30.0], parts=["High"])["cases"]["T"]
    assert np.allclose(a["force_N"], b["force_N"], rtol=1e-12, atol=1e-9) and a["normal_force_N"] == pytest.approx(-2 * P)
    assert np.allclose(a["moment_Nmm"], b["moment_Nmm"], rtol=1e-12, atol=1e-6)


def test_heated_bar_between_rollers_carries_minus_E_alpha_dT_A(tmp_path):
    sup = [{"kind": "displacement", "selection": "F5", "uz": 0.0}, {"kind": "displacement", "selection": "F6", "uz": 0.0},
           {"kind": "displacement", "selection": "F1", "ux": 0.0}, {"kind": "displacement", "selection": "F3", "uy": 0.0}]
    s = bar_session(tmp_path, sup, {"Hot": {"kind": "uniform_temperature", "T": 70.0}})
    r = s.run("section_force", analysis="S", point=[0, 0, 33.0], normal=[0, 0, -1])["cases"]["Hot"]
    assert r["normal_force_N"] == pytest.approx(-E * ALPHA * 50.0 * H * H, rel=1e-9)
    with pytest.raises(CommandError, match="no element on one side"):
        s.run("section_force", analysis="S", point=[0, 0, 100.0], normal=[0, 0, 1])


def test_section_force_with_temperature_dependent_stiffness(tmp_path):
    """E falls to one half at 620 degC: the force through the cut is the applied one, whatever E is."""
    s = bar_session(tmp_path, [{"kind": "fixed", "selection": "F5"}], {"T": {"kind": "force", "selection": "F6", "F": [P, 0, 0]}})
    s.run("add_load", analysis="S", case="T", kind="uniform_temperature", T=620.0, T_ref=20.0)
    s.run("add_material", name="Steel", E=E, nu=NU, rho=7.85e-9, alpha=ALPHA,
          temperature_table=[{"T": 20.0, "E": E}, {"T": 620.0, "E": E / 2}])
    r = s.run("section_force", analysis="S", point=[5, 5, 30.0], normal=[0, 0, 1])["cases"]["T"]
    assert np.allclose(r["force_N"], [-P, 0, 0], atol=1e-6 * P)
    assert r["bending_moment_Nmm"] == pytest.approx(P * 30.0, rel=1e-6)
