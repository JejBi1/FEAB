"""FEAB on the NAFEMS standard benchmarks and classical literature problems (Scordelis-Lo roof, plate buckling): the
published target, FEAB on 2 ... 3 meshes (own kernel and CalculiX on the same discrete model where both exist). The models are the functions of `feab.app.verification`; the tables and the discussion
are in docs/verification/en.md (the numbers there were measured with the same functions, also on finer meshes).

Tolerances: the target within what the mesh gives (the coarse mesh may be off, the error must fall with refinement). The own kernel and CalculiX solve the same discrete model:
their values at a node agree to the digits of the CalculiX output.

Two FEAB defects this comparison found are fixed and kept as tests: the CalculiX shell path with two held rotations
(Scordelis-Lo, the drilling rotation was held) and the residual check of the own eigen solver on a supported body with
rigid modes (FV52, the shift of a positive definite K).
"""
import math
import os

import numpy as np
import pytest

pytestmark = pytest.mark.slow
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from feab.app import verification as V                  # noqa: E402
from feab.backends.calculix.run import find_ccx          # noqa: E402

needs_ccx = pytest.mark.skipif(find_ccx() is None, reason="CalculiX (ccx) not found: set FEAB_CCX")

def rel(a, b):
    return abs(a - b) / abs(b)



@needs_ccx
def test_le10_thick_plate(tmp_path):
    r = [V.le10_model(tmp_path / f"t{h}", h, ccx=True) for h in (300.0, 150.0)]
    for x in r:
        assert x["own"] == pytest.approx(x["ccx"], rel=2e-5)                    # the same model, C3D10 in CalculiX
    e = [rel(x["own"], -5.38) for x in r]                                       # measured 2.8 %, 0.57 % (75 mm: 0.17 %)
    assert e[1] < e[0] and e[1] < 0.01
    h = V.le10_model(tmp_path / "h300", 300.0, element="hex20")                 # CalculiX C3D20R, 1237 nodes
    assert rel(h["own"], -5.38) < 0.035                                         # measured -5.532 (+2.8 %)


@needs_ccx
def test_le11_thermal_stress(tmp_path):
    r = [V.le11_model(tmp_path / f"t{h}", h, ccx=True) for h in (200.0, 100.0)]
    for x in r:
        assert x["own"] == pytest.approx(x["ccx"], rel=2e-5)
    e = [rel(x["own"], -105.0) for x in r]                                      # measured 4.4 %, 1.8 % (50 mm: 0.55 %)
    assert e[1] < e[0] and e[1] < 0.025
    h = V.le11_model(tmp_path / "h200", 200.0, element="hex20")                # 1888 nodes: -102.70
    assert rel(h["own"], -105.0) < 0.03                                        # measured -2.2 %


@needs_ccx
def test_le1_plane_stress(tmp_path):
    r = {h: {sv: V.le1_2d_model(tmp_path / f"{sv}{h}", h, sv)["own"] for sv in ("feab", "calculix")} for h in (200.0, 50.0)}
    for sv in ("feab", "calculix"):
        assert rel(r[50.0][sv], 92.7) < 0.01 and rel(r[50.0][sv], 92.7) < rel(r[200.0][sv], 92.7)   # 0.6 %, 0.4 %
    assert rel(r[50.0]["feab"], r[50.0]["calculix"]) < 0.005                    # own tri6 against CPS6 (C3D15 slab)


@needs_ccx
def test_t1_hot_spot(tmp_path):
    for sv in ("feab", "calculix"):
        x = V.t1_model(tmp_path / sv, 0.04, sv)
        assert rel(x["own"], 50.0) < 0.015                                       # +0.8 / +1.0 %: the finite plate (20 x 20 mm)
        assert abs(x["nodal"]) < 2.0                                            # the plain nodal average mixes both sides
        if sv == "feab":                                                        # per part: each side of D its own value
            assert x["own"] == x["plate_side"] and rel(x["plate_side"], x["continuity"]) < 1e-3     # 50.41 vs 50.43
            assert rel(x["spot_side"], -50.0) < 0.015                           # the hot spot: -E alpha dT / 2


@needs_ccx
def test_fv32_and_fv41_frequencies(tmp_path):
    for sv in ("feab", "calculix"):
        f = V.fv32_model(tmp_path / f"fv32{sv}", 500.0, sv)["own"]
        assert max(rel(a, b) for a, b in zip(f, V.FV32)) < 5e-4                  # measured 0.03 %
        g = V.fv41_model(tmp_path / f"fv41{sv}", 200.0, sv)["own"]
        assert g[0] == 0.0                                                      # the rigid axial motion
        assert max(rel(a, b) for a, b in zip(g[1:], V.FV41)) < 5e-4              # measured 0.03 %


def test_t3_transient_heat(tmp_path):
    be = V.t3_model(tmp_path / "be", 5.0, dt=1.0, theta=1.0)["own"]             # backward Euler, fixed step 1 s
    assert be == pytest.approx(36.103, rel=2e-3) and rel(be, 36.60) > 0.01     # -1.4 %: the time error of backward Euler
    cn = V.t3_model(tmp_path / "cn", 5.0, dt=0.25, theta=0.5)["own"]            # Crank-Nicolson: the time error is gone
    assert cn == pytest.approx(36.60, rel=1e-3)                                 # measured 36.595


def test_t4_convection(tmp_path):
    r = [V.t4_model(tmp_path / f"t{h}", h)["own"] for h in (100.0, 50.0, 25.0)]   # 18.32, 18.24, 18.25
    assert abs(r[2] - r[1]) < 0.02                                               # converged at 50 mm
    assert rel(r[2], 18.3) < 0.005                                               # 18.3 is the rounded target


@needs_ccx
def test_fv52_line_support_own_against_calculix(tmp_path):
    x = V.fv52_model(tmp_path / "t", 2000.0, ccx=True)                           # 1271 nodes
    f, c = x["own"][3:], x["ccx"][3:]
    assert max(x["own"][:3]) < 1e-3                                              # the 3 in-plane rigid modes
    assert max(rel(a, b) for a, b in zip(f, c)) < 2e-3                           # own vs CalculiX C3D10
    assert f[0] == pytest.approx(44.16, rel=2e-3)                                # coarse line support (falls with refinement)


def test_fv52_face_support_converges(tmp_path):
    """uz = 0 on the whole side faces (hex20 in CalculiX): the line support of NAFEMS is singular in 3D elasticity (the
    frequencies fall with refinement), this support converges: 44.19, 44.18 Hz at 500, 250 mm."""
    x = V.fv52_model(tmp_path / "h", 500.0, element="hex20", support="faces")["own"]
    assert x[3] == pytest.approx(44.19, rel=1e-3) and x[7] == pytest.approx(193.65, rel=1e-3)


def test_fv52_face_support_own_tet10_coarse(tmp_path):
    """Once refused by the residual check (1.6e-8 > 1e-8 with the small shift of a positive definite K): the 3 rigid modes
    of the supported plate now switch to the free-body shift (residuals about 5e-11)."""
    f = V.fv52_model(tmp_path / "t", 1000.0, support="faces")["own"]
    assert max(f[:3]) < 1e-3 and f[3] == pytest.approx(44.19, rel=0.02)          # measured 44.645 (tet10, 1000 mm)


@needs_ccx
def test_nl2_elastic_axisymmetric(tmp_path):
    for sv in ("feab", "calculix"):
        v = V.nl2_elastic_model(tmp_path / sv, 5.0, sv)["own"]
        for i, r in enumerate(V.NL2_R):
            ref = V.NL2[80.0][i]
            if r == 124.2:
                ref = (ref[0], 95.81)                                           # Lame; NAFEMS prints 98.50 (see below)
            assert v[r][0] == pytest.approx(ref[0], abs=0.15) and v[r][1] == pytest.approx(ref[1], abs=0.15)


@needs_ccx
def test_nl2_plastic_thick_cylinder(tmp_path):
    out = V.nl2_model(tmp_path / "n", 10.0)["own"]
    for p in V.NL2_P:
        for i, r in enumerate(V.NL2_R):
            ref = V.NL2[p][i]
            if (p, r) == (80.0, 124.2):
                # the NAFEMS table: 98.50; Lame (still elastic at 80 MPa): 95.81
                assert out[p][i][1] == pytest.approx(95.8, abs=0.5)
                continue
            assert out[p][i][0] == pytest.approx(ref[0], abs=0.012 * abs(ref[1]) + 0.3)   # measured within 0.5 MPa
            assert out[p][i][1] == pytest.approx(ref[1], rel=0.012)


def test_scordelis_lo_roof_own_shell(tmp_path):
    r = [V.roof_model(tmp_path / f"r{h}", h)["own"] for h in (950.0, 475.0)]       # 91.67, 91.64 (240 mm: 91.62)
    assert rel(r[1], 91.2) < 0.006


@needs_ccx
def test_scordelis_lo_roof_calculix_shell(tmp_path):
    """Once 11.1 mm: rx, ry held on the mid-span edge (normal in the x-y plane) also held the drilling rotation, which
    locks the expanded S6 in CalculiX; the node now holds only the in-plane rotation about n x z in local axes."""
    c = V.roof_model(tmp_path / "c", 475.0, "calculix")["own"]                   # measured 91.92 (own 91.64)
    assert rel(c, 91.2) < 0.012                                                  # +0.8 %


def test_plate_buckling(tmp_path):
    D = 1e8 * 0.01 ** 3 / (12 * (1 - 0.09))
    ref = 4 * math.pi ** 2 * D / 4.0                                               # 90.38
    r = [V.plate_buckling_model(tmp_path / f"b{h}", h)["own"] for h in (0.05, 0.025)]   # 89.53, 89.74 (0.0125: 89.82)
    assert all(rel(x, ref) < 0.012 for x in r) and rel(r[1], ref) < rel(r[0], ref)
    assert np.isfinite(r).all()
