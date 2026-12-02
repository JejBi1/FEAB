"""The own 2D solver (`_twod_own`, the default `solver` feab of twod_static / twod_modal) against CalculiX (CAX6, CPS6,
CPE6) on the same mesh: a quarter ring under inner pressure, its own weight and a temperature change in the three kinds,
the axial frequencies of a rod. The closed forms of tests/test_twod.py run the own solver (the default)."""
import pytest
pytestmark = pytest.mark.slow
import numpy as np

from tests.test_twod import QUARTER_RING, arc, needs_ccx, plane, session


def _pair(s, typ, **kw):
    out = {}
    for solver in ("feab", "calculix"):
        name = f"{typ}_{kw.get('kind', '')}_{solver}"
        s.run("add_analysis", name=name, type=typ, solver=solver, **kw)
        out[solver] = name
    return out


@needs_ccx
def test_quarter_ring_against_calculix(tmp_path):
    """Quarter ring a 10, b 20: inner pressure, gravity along y, a uniform temperature change (held at both cut planes, so
    the plane strain thermal stress is not zero); U of the own solver = CalculiX to 2e-3 (the same tri6 elements, another
    integration of the curved ones; measured 5e-8 ... 1.4e-3), the nodal stresses to 3 % of the peak off the axis
    (CalculiX extrapolates from the integration points, the own solver evaluates at the nodes), the reactions to 1e-5."""
    a, b = 10.0, 20.0
    s = session(tmp_path, QUARTER_RING.format(a=a, b=b), 1.5)
    plane(s, "X0", 0, 0.0)
    plane(s, "Y0", 1, 0.0)
    arc(s, "Inner", a)
    for kind, kw in (("axisymmetric", {}), ("plane_stress", {"thickness": 2.0}), ("plane_strain", {"thickness": 2.0})):
        names = _pair(s, "twod_static", kind=kind, **kw)
        for name in names.values():
            s.run("add_support", analysis=name, kind="twod_support", selection="Y0", type="symmetry")
            if kind != "axisymmetric":
                s.run("add_support", analysis=name, kind="twod_support", selection="X0", type="symmetry")
            s.run("add_load", analysis=name, case="P", kind="twod_pressure", selection="Inner", value=50.0)
            s.run("add_load", analysis=name, case="G", kind="twod_acceleration", a=[0, -9810.0, 0])
            s.run("add_load", analysis=name, case="T", kind="twod_temperature", dT=40.0)
            s.run("solve", analysis=name)
        own, ccx = s.results(names["feab"]), s.results(names["calculix"])
        assert own.info["backend"] == "feab" and ccx.info["backend"] == "calculix"
        X = s._mesh_for().nodes
        off_axis = X[:, 0] > 1e-6 if kind == "axisymmetric" else np.ones(len(X), bool)
        comps = [0, 1, 2, 3] if kind != "plane_stress" else [0, 1, 3]      # CPS6 has a small szz (free faces), the own 0
        for k, case in enumerate(own.case_names):
            u0 = np.abs(ccx.U[:, :2, k]).max()
            assert np.abs(own.U[:, :2, k] - ccx.U[:, :2, k]).max() < 2e-3 * u0, (kind, case)     # measured 5e-8 ... 1.4e-3
            s0 = max(np.abs(ccx.S[:, :4, k]).max(), 210000.0 * 1.2e-5 * 40.0 if case == "T" else 0.0)
            d = np.abs(own.S[off_axis][:, comps, k] - ccx.S[off_axis][:, comps, k]).max()
            assert d < 0.03 * s0, (kind, case, d / s0)          # nodal values: CalculiX extrapolates the integration points
            for sup, rc in ccx.reactions[case].items():
                ro = own.reactions[case][sup]
                assert np.allclose(ro[:2], rc[:2], rtol=1e-5, atol=1e-6 * max(1.0, np.abs(rc).max())), (kind, case, sup)


@needs_ccx
def test_rod_frequencies_against_calculix(tmp_path):
    """Axisymmetric rod R 5, L 100 on a roller: the first three axial frequencies and the effective axial masses of the own
    solver = CalculiX to 1e-6; a free plate in plane stress: 3 rigid modes, the elastic ones equal."""
    s = session(tmp_path, "occ.addRectangle(0, 0, 0, 5, 100)", 1.0, nu=0.0)
    plane(s, "Base", 1, 0.0)
    names = _pair(s, "twod_modal", kind="axisymmetric", modes=3)
    for name in names.values():
        s.run("add_support", analysis=name, kind="twod_support", selection="Base", type="roller", direction=[0, 1, 0])
        s.run("solve", analysis=name)
    own, ccx = s.results(names["feab"]), s.results(names["calculix"])
    assert np.allclose(own.frequencies, ccx.frequencies, rtol=1e-6)
    assert np.allclose(own.effective_mass[:, 1], ccx.effective_mass[:, 1], rtol=1e-5)
    names = _pair(s, "twod_modal", kind="plane_stress", thickness=1.0, modes=3)
    for name in names.values():
        s.run("solve", analysis=name)
    own, ccx = s.results(names["feab"]), s.results(names["calculix"])
    assert own.rigid.sum() == ccx.rigid.sum() == 3
    assert np.allclose(own.frequencies[~own.rigid], ccx.frequencies[~ccx.rigid], rtol=1e-6)
