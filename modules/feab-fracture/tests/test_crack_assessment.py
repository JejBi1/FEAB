"""Crack assessment: stress intensity factors, Option 1 FAD, Paris growth and the command on a plate; the other crack
geometries (plate, cylinder, bar, hole) against the published values named in each test."""
import math

import numpy as np
import pytest

from feab.app import Session
from feab.app.session import CommandError
from feab_fracture.assessment import (SOLUTIONS, Flaw, FractureError, assess, critical_size, edge, fad, fad_parameters,
                                 geometry_factors, grow, newman_raju, ref_stress, stress_intensity)
from tests.helpers import box_mesh

SQM = math.sqrt(math.pi / 1000.0)


def Y(K, s, a):
    return K / (s * math.sqrt(a) * SQM)


def test_newman_raju_against_hand_values_and_limits():
    """a/c = 0.2, a/t = 0.2, deepest point (hand evaluation of the Newman-Raju 1981 equations): M1 = 1.112,
    M2 = 1.685, M3 = -0.6103, F = 1.1784, Q = 1.10276, F / sqrt(Q) = 1.12217."""
    kA, kC = newman_raju(2.0, 10.0, 10.0, 100.0, 0.0)
    assert Y(kA, 100.0, 2.0) == pytest.approx(1.1784 / math.sqrt(1.10276), rel=2e-4)
    assert Y(kC, 100.0, 2.0) < Y(kA, 100.0, 2.0)
    # a long shallow crack -> the edge crack 1.122; a shallow semicircle: 0.66 at the deepest point, ~1.1 x at the surface
    assert Y(newman_raju(0.01, 10.0, 100.0, 1.0, 0.0)[0], 1.0, 0.01) == pytest.approx(1.122, rel=0.01)
    sA, sC = newman_raju(0.1, 0.1, 100.0, 1.0, 0.0)
    assert Y(sA, 1.0, 0.1) == pytest.approx(0.66, rel=0.01) and Y(sC, 1.0, 0.1) / Y(sA, 1.0, 0.1) == pytest.approx(1.1, rel=0.01)
    # bending = tension for a shallow crack; at the deepest point it falls with a/t (H < 1)
    assert newman_raju(0.01, 0.05, 100.0, 0.0, 1.0)[0] == pytest.approx(newman_raju(0.01, 0.05, 100.0, 1.0, 0.0)[0], rel=1e-3)
    assert newman_raju(5.0, 10.0, 10.0, 0.0, 1.0)[0] < 0.6 * newman_raju(5.0, 10.0, 10.0, 1.0, 0.0)[0]
    # the a / c > 1 fit meets the a / c <= 1 fit at a = c (to 1e-4: M3 = -0.106 against -0.11)
    assert newman_raju(2.0, 1.9999, 10.0, 1.0, 1.0) == pytest.approx(newman_raju(2.0, 2.0, 10.0, 1.0, 1.0), rel=2e-4)


def test_through_and_edge_cracks():
    k, _ = stress_intensity("through", 0, 25.0, 10.0, 60.0, 40.0)
    assert k == pytest.approx(100.0 * math.sqrt(math.pi * 0.025), rel=1e-12)
    kw, _ = stress_intensity("through", 0, 25.0, 10.0, 100.0, 0.0, W=200.0)
    assert kw / k == pytest.approx(math.sqrt(1 / math.cos(math.pi * 25 / 200)), rel=1e-12)
    assert Y(edge(1e-4, 10.0, 1.0, 0.0), 1.0, 1e-4) == pytest.approx(1.122, abs=1e-3)
    assert Y(edge(1e-4, 10.0, 0.0, 1.0), 1.0, 1e-4) == pytest.approx(1.122, abs=1e-3)
    assert Y(edge(5.0, 10.0, 1.0, 0.0), 1.0, 5.0) == pytest.approx(2.83, rel=2e-3)      # Tada table, a / W = 0.5


def test_fad_curve_and_reference_stress():
    assert fad(0.0) == pytest.approx(1.0)
    assert fad(1.0) == pytest.approx(1.5 ** -0.5 * (0.3 + 0.7 * math.exp(-0.6)), rel=1e-12)
    assert float(fad(1.0)) == pytest.approx(0.5586, abs=1e-4)
    assert float(fad(1.3, 1.2)) == 0.0
    assert ref_stress("edge", 0.0, 0, 10.0, 100.0, 0.0) == pytest.approx(100.0)        # no crack: membrane
    assert ref_stress("edge", 0.0, 0, 10.0, 0.0, 90.0) == pytest.approx(60.0)          # bending: 2/3 (limit moment 1.5)
    assert ref_stress("edge", 5.0, 0, 10.0, 100.0, 0.0, bending_restrained=True) == pytest.approx(200.0)   # net section
    r = assess("through", 0, 20.0, 10.0, 100.0, 0.0, 60.0, 300.0, 400.0)
    lam = r["load_factor"]
    assert lam * r["K_r"] == pytest.approx(float(fad(lam * r["L_r"])), rel=1e-9)        # on the FAD line


def test_paris_through_crack_against_the_closed_form():
    C, m, ds, c0 = 1.65e-8, 3.0, 80.0, 2.0
    g = grow("through", 0, c0, 10.0, ds, 0.0, C, m, 0.0, 0.0, 0.0, 100.0, 300.0, 400.0)
    cf = g["c"][-1]
    exact = 2 / ((m - 2) * C * (ds * SQM) ** m) * (c0 ** (1 - m / 2) - cf ** (1 - m / 2))
    assert g["end"] == "limit" and g["life"] == pytest.approx(exact, rel=1e-6)
    assert g["N"][0] == 0 and all(np.diff(g["N"]) > 0)
    # stopped by the FAD at the maximum stress: the final size is the critical size
    g = grow("through", 0, c0, 10.0, ds, 0.0, C, m, 0.0, 150.0, 0.0, 60.0, 300.0, 400.0)
    s = critical_size("through", 0, c0, 10.0, 150.0, 0.0, 60.0, 300.0, 400.0)
    assert g["end"] == "fad" and g["c"][-1] == pytest.approx(s * c0, rel=2e-3)
    assert grow("through", 0, c0, 10.0, 1.0, 0.0, C, m, 5.0, 0, 0, 60.0, 300.0, 400.0)["end"] == "threshold"


def test_surface_crack_grows_in_depth_and_length():
    g = grow("surface", 1.0, 5.0, 20.0, 120.0, 30.0, 1.65e-8, 3.0, 2.0, 150.0, 40.0, 150.0, 355.0, 510.0)
    assert g["end"] == "limit" and g["a"][-1] == pytest.approx(16.0) and g["c"][-1] > 5.0 and g["life"] > 0


def plate(tmp_path, L=(100.0, 40.0, 10.0), n=(10, 4, 4)):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, *L]])
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=7.85e-9, Re=355.0, Rm=510.0)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    m = box_mesh(L, n)
    m.key = s._mesh_key("default")
    s._meshes["default"] = m
    s.run("add_analysis", name="S", type="static")
    s.run("add_support", analysis="S", kind="displacement", selection="F1", ux=0.0, uy=0.0, uz=0.0)
    s.run("add_load", analysis="S", case="T", kind="force", selection="F2", F=[40000.0, 0, 0])     # sigma_m = 100 MPa
    s.run("add_load", analysis="S", case="TB", kind="force", selection="F2", F=[40000.0, 0, 0])
    s.run("add_load", analysis="S", case="TB", kind="force", selection="F2", F=[0, 0, 2000.0])     # M(50) = 100 kN mm
    s.run("solve", analysis="S")
    return s


def test_command_on_a_plate_in_tension_and_bending(tmp_path):
    """Section x = 50 of a cantilever plate 40 x 10: sigma_m = 40000 / 400 = 100 MPa, sigma_b = 6 M / (b t^2) = 150 MPa
    (tension at z = 0, where the path starts); the range TB - T is pure bending. The coarse mesh (4 tet10 layers, averaged
    nodal stresses) gives them to 1.3 %."""
    s = plate(tmp_path)
    r = s.run("crack_assessment", analysis="S", start=[50, 20, 0], end=[50, 20, 10], K_mat=100.0, a=2.0, c=6.0,
              case="TB", case_min="T", design_blocks=10.0, cycles_per_block=1e3)
    assert abs(r["normal"][0]) == pytest.approx(1.0, abs=1e-6) and r["part"]
    assert r["thickness_mm"] == pytest.approx(10.0)
    assert r["sigma_m"] == pytest.approx(100.0, rel=0.02) and r["sigma_b"] == pytest.approx(150.0, rel=0.02)
    assert abs(r["delta_sigma_m"]) < 2.0 and r["delta_sigma_b"] == pytest.approx(150.0, rel=0.02)
    kA, kC = newman_raju(2.0, 6.0, 10.0, r["sigma_m"], r["sigma_b"])
    assert r["K_deepest"] == pytest.approx(kA) and r["K_surface"] == pytest.approx(kC)
    assert r["Re"] == 355.0 and r["L_r"] == pytest.approx(r["sigma_ref"] / 355.0) and r["load_factor"] > 1 and r["pass"]
    assert r["end"] in ("limit", "fad") and 0 < r["life_cycles"] < math.inf and r["life_blocks"] == pytest.approx(r["life_cycles"] / 1e3)
    assert len(r["growth"]["x"]) == len(r["growth"]["a"]) == len(r["growth"]["c"]) > 10
    assert {c["key"] for c in r["checks"]} == {"fad", "collapse", "load_factor", "life"}
    with pytest.raises(CommandError, match="0.8 t"):
        s.run("crack_assessment", analysis="S", start=[50, 20, 0], end=[50, 20, 10], K_mat=100.0, a=9.0)
    # the other geometries take the same linearized stresses: a cylinder (the wall of the plate read as a shell) and a bar
    p = dict(analysis="S", start=[50, 20, 0], end=[50, 20, 10], K_mat=100.0, case="TB", case_min="T")
    r = s.run("crack_assessment", **p, a=2.0, c=6.0, geometry="cylinder", Ri=100.0, orientation="circumferential")
    f = Flaw("surface", 10.0, geometry="cylinder", Ri=100.0, orientation="circumferential")
    assert r["geometry"] == "cylinder" and "SSM" in r["source"] and r["flaw"]["Ri"] == 100.0
    assert (r["K_deepest"], r["K_surface"]) == pytest.approx(stress_intensity(f, 2.0, 6.0, sm=r["sigma_m"], sb=r["sigma_b"]))
    r = s.run("crack_assessment", **p, a=2.0, c=6.0, weld_toe=True, weld_L=20.0)
    assert r["K_surface"] > kC and r["flaw"]["weld_L"] == 20.0
    r = s.run("crack_assessment", **p, a=2.0, crack="edge")
    assert r["points"] == ["tip", "tip"] and r["flaw"]["bending_restrained"] is False
    for bad, msg in ((dict(geometry="cylinder"), "Ri"), (dict(geometry="bar", crack="edge"), "crack of a bar"),
                     (dict(weld_toe=True), "weld_L"), (dict(geometry="hole", crack="through", hole_radius=2.0, a=0.1, c=0.1), "")):
        if msg:
            with pytest.raises(CommandError, match=msg):
                s.run("crack_assessment", **{**p, **bad})
        else:
            assert s.run("crack_assessment", **{**p, **bad})["geometry"] == "hole"


# Raju & Newman, NASA TP-1578 (1979), table I: finite element boundary-correction factors K / (S sqrt(pi a / Q)) of a
# surface crack, c/b = 0.2 (W = 10 c), nu = 0.3, Q the exact elliptic integral; per a/c the rows tension phi = 0,
# tension phi = 90 deg, bending phi = 0, bending phi = 90 deg, each for a/t = 0.2, 0.4, 0.6, 0.8.
TP1578 = {0.2: ((0.617, 0.724, 0.899, 1.190), (1.173, 1.359, 1.642, 1.851), (0.572, 0.629, 0.701, 0.787),
                (0.862, 0.729, 0.586, 0.321)),
          0.4: ((0.767, 0.896, 1.080, 1.318), (1.138, 1.225, 1.370, 1.447), (0.705, 0.755, 0.798, 0.838),
                (0.830, 0.629, 0.416, 0.123)),
          0.6: ((0.916, 1.015, 1.172, 1.353), (1.110, 1.145, 1.230, 1.264), (0.838, 0.851, 0.862, 0.868),
                (0.800, 0.564, 0.317, 0.015)),
          1.0: ((1.174, 1.229, 1.355, 1.464), (1.049, 1.062, 1.107, 1.112), (1.076, 1.029, 1.003, 0.964),
                (0.742, 0.482, 0.207, -0.104)),
          2.0: ((0.821, 0.848, 0.866, 0.876), (0.495, 0.501, 0.501, 0.496), (0.759, 0.720, 0.683, 0.648),
                (0.329, 0.176, 0.019, -0.141))}


def test_newman_raju_against_the_finite_element_table_of_nasa_tp_1578():
    """The equation (Newman & Raju 1981; the same equations as NASA TM-85793 eq. 14-36) within 5 % of the FE values in
    tension for a/t <= 0.6 and 8 % at a/t = 0.8 (the equation is 7 % higher at a/c = 0.2, a/t = 0.8, deepest point);
    bending within 0.07 of the normalized factor H F (it passes through zero near a/t = 0.8)."""
    from scipy.special import ellipe
    for ac, (t0, t90, b0, b90) in TP1578.items():
        k = min(ac, 1 / ac)
        Q = ellipe(1 - k * k) ** 2
        for i, at in enumerate((0.2, 0.4, 0.6, 0.8)):
            a = 1.0
            c, t = a / ac, a / at
            norm = math.sqrt(a / Q) * SQM
            ft = newman_raju(a, c, t, 1.0, 0.0, W=10 * c) / norm
            fb = newman_raju(a, c, t, 0.0, 1.0, W=10 * c) / norm
            tol = 0.05 if at <= 0.6 else 0.08
            assert ft[0] == pytest.approx(t90[i], rel=tol) and ft[1] == pytest.approx(t0[i], rel=tol), (ac, at)
            assert fb[0] == pytest.approx(b90[i], abs=0.07) and fb[1] == pytest.approx(b0[i], abs=0.07), (ac, at)


def test_option_1_fad_of_bs_7910_2019():
    """BS 7910:2019 7.3.3 as quoted in the ABS Guidance Notes on Fracture Analysis (2022) 6/4.1: mu = min(0.001 E / Re,
    0.6), N = 0.3 (1 - Re / Rm), f(1) L_r^((N - 1) / (2 N)) above L_r = 1, cut-off (Re + Rm) / (2 Re)."""
    mu, N = fad_parameters(355.0, 470.0, 207000.0)
    assert mu == pytest.approx(0.583099, rel=1e-6) and N == pytest.approx(0.3 * (1 - 355 / 470), rel=1e-12)
    assert fad_parameters(200.0, 400.0)[0] == 0.6                      # E / Re large: 0.6
    f1 = 1.5 ** -0.5 * (0.3 + 0.7 * math.exp(-mu))
    assert float(fad(1.0, mu=mu, N=N)) == pytest.approx(f1, rel=1e-12)
    assert float(fad(1.1, 1.2, mu, N)) == pytest.approx(f1 * 1.1 ** ((N - 1) / (2 * N)), rel=1e-12)
    assert float(fad(1.0 + 1e-9, mu=mu, N=N)) == pytest.approx(f1, rel=1e-6)    # continuous at L_r = 1
    assert float(fad(1.25, 1.2, mu, N)) == 0.0
    r = assess("surface", 3.0, 10.0, 20.0, 250.0, 0.0, 80.0, 355.0, 470.0, E=207000.0)
    assert (r["mu"], r["N"]) == pytest.approx((mu, N)) and r["L_r_max"] == pytest.approx(825 / 710)
    assert r["f_L_r"] == pytest.approx(float(fad(r["L_r"], r["L_r_max"], mu, N)), rel=1e-12)


def test_reference_stress_of_bs_7910_annex_p():
    """BS 7910 Annex P plate solutions as reproduced in TWI PVP2011-57255 annex A (eq. A.1, A.2)."""
    pm, pb, a, c, t = 100.0, 60.0, 4.0, 10.0, 20.0
    al = a / t / (1 + t / c)
    exp = (pb + math.sqrt(pb ** 2 + 9 * pm ** 2 * (1 - al) ** 2)) / (3 * (1 - al) ** 2)
    assert ref_stress("surface", a, c, t, pm, pb) == pytest.approx(exp, rel=1e-12)
    al = 2 * a * c / (t * 50.0)                                         # W = 50 < 2 (c + t): (2a/B)(c/W)
    exp = (pb + math.sqrt(pb ** 2 + 9 * pm ** 2 * (1 - al) ** 2)) / (3 * (1 - al) ** 2)
    assert ref_stress("surface", a, c, t, pm, pb, W=50.0) == pytest.approx(exp, rel=1e-12)
    W = 200.0                                                           # through-thickness: 3 (1 - 2a/W), not squared
    exp = (pb + math.sqrt(pb ** 2 + 9 * pm ** 2)) / (3 * (1 - 2 * c / W))
    assert ref_stress("through", 0.0, c, t, pm, pb, W=W) == pytest.approx(exp, rel=1e-12)


def test_paris_esdep_worked_example():
    """ESDEP lecture 12.13, worked example: an extended surface crack of 2 mm in a thick plate grows to 10 mm under a
    stress range of 100 MPa, C = 2e-13 (N, mm), m = 3, Y = 1.12: N = 0.782 / (2e-13 x 198.53^3) = 500 000 cycles. Here
    the edge crack of a 1000 mm plate (Tada Y = 1.122 ... 1.125 for a/t <= 0.01), C converted to MPa sqrt(m)."""
    C = 2e-13 * 1000 ** 1.5                                             # (N/mm^1.5)^-3 -> (MPa sqrt m)^-3
    g = grow("edge", 2.0, 0.0, 1000.0, 100.0, 0.0, C, 3.0, 0.0, 0.0, 0.0, 1e6, 300.0, 400.0, steps=2000)
    N10 = float(np.interp(math.log(10.0), np.log(g["a"]), g["N"]))
    closed = 2 * (2 ** -0.5 - 10 ** -0.5) / (2e-13 * (1.12 * 100 * math.sqrt(math.pi)) ** 3)
    assert closed == pytest.approx(5.0e5, rel=1e-3)
    assert N10 == pytest.approx(closed, rel=0.01) and N10 < closed     # Tada's Y slightly above 1.12


def test_saq_handbook_example_reference_stress_and_k():
    """SAQ/FoU-Report 96/08 (Andersson et al.: A procedure for safety assessment of components with cracks - Handbook,
    3rd ed., osti.gov 529059), appendix X example: plate t = 40, width 500 mm, surface crack a = 9, l = 2c = 36 mm,
    primary membrane 100 MPa, R_p0.2 = 280, R_m = 490 MPa. Printed: zeta = a l / (t (l + 2 t)) = 0.0698 (= alpha of
    BS 7910 P), L_r = 100 / ((1 - 0.0698) 280) = 0.384; K_I at the deepest / surface point 15.07 / 12.41 MPa sqrt(m)
    (geometry functions 0.896 / 0.738 from the tables of the handbook, not Newman-Raju: 3.4 % / 0.8 %). The example
    assesses on the R6 Rev. 3 line (1 - 0.14 L_r^2)(0.3 + 0.7 exp(-0.65 L_r^6)) = 0.978, the Option 1 line of
    BS 7910:2019 gives 0.964 at L_r = 0.384."""
    r = assess("surface", 9.0, 18.0, 40.0, 100.0, 0.0, 150.0, 280.0, 490.0, W=500.0)
    assert 9 * 36 / (40 * (36 + 80)) == pytest.approx(0.0698, abs=5e-5)
    assert r["L_r"] == pytest.approx(0.384, abs=5e-4) and r["sigma_ref"] == pytest.approx(100 / (1 - 0.0698), rel=1e-4)
    assert r["K_deepest"] == pytest.approx(15.07, rel=0.04) and r["K_surface"] == pytest.approx(12.41, rel=0.01)
    Lr = r["L_r"]
    assert (1 - 0.14 * Lr ** 2) * (0.3 + 0.7 * math.exp(-0.65 * Lr ** 6)) == pytest.approx(0.978, abs=5e-4)
    assert r["f_L_r"] == pytest.approx(0.964, abs=5e-4) and r["L_r_max"] == pytest.approx((280 + 490) / 560)


# ---------------------------------------------------------------- the other crack geometries
def Yn(flaw, a, c, norm):
    """Geometry factors of the flaw (2 points x membrane, bending) normalized by sqrt(pi norm)."""
    return geometry_factors(flaw, a, c) / (math.sqrt(norm) * SQM)


def test_every_geometry_assesses_and_grows():
    """Each solution of the registry: the FAD point, the critical size and Paris growth (a and c from the two crack-front
    points where there are two) end at the limit size, the FAD line or the validity range."""
    cases = [Flaw("surface", 20.0), Flaw("surface", 20.0, weld_L=40.0), Flaw("embedded", 20.0, d=6.0),
             Flaw("corner", 20.0, W=200.0), Flaw("through", 20.0, W=400.0), Flaw("edge", 20.0),
             Flaw("surface", 20.0, geometry="cylinder", Ri=200.0), Flaw("surface", 20.0, geometry="cylinder", Ri=150.0,
                                                                        orientation="circumferential", location="outside"),
             Flaw("through", 10.0, geometry="cylinder", Ri=200.0),
             Flaw("through", 10.0, geometry="cylinder", Ri=200.0, orientation="circumferential", location="outside"),
             Flaw("surface", 40.0, geometry="bar"), Flaw("circumferential", 40.0, geometry="bar"),
             Flaw("through", 10.0, geometry="hole", hole_radius=5.0, cracks=2, W=100.0)]
    assert {(f.geometry, f.crack) for f in cases} == set(SOLUTIONS)
    for f in cases:
        a, c = (0.0, 10.0 if f.geometry == "cylinder" else 4.0) if f.crack == "through" else (3.0, 4.0 if f.crack in ("surface", "embedded", "corner") else 0.0)
        a = 3.0 if f.geometry == "bar" and f.crack == "surface" else a
        r = assess(f, a, c, sm=100.0, sb=30.0, K_mat=60.0, Re=355.0, Rm=510.0)
        assert r["K_deepest"] > 0 and r["sigma_ref"] >= 100.0 and r["load_factor"] > 1, f
        g = grow(f, a, c, dsm=80.0, dsb=20.0, C=1.65e-8, m=3.0, dK_th=2.0, sm=150.0, sb=40.0, K_mat=60.0, Re=355.0, Rm=510.0)
        assert g["end"] in ("limit", "fad", "validity") and g["life"] > 0 and all(np.diff(g["N"]) > 0), f
        if f.solution.growth == "ac":
            assert g["a"][-1] > a and g["c"][-1] > c, f
    with pytest.raises(FractureError, match="no solution"):
        stress_intensity("embedded", 2.0, 4.0, 20.0, 100.0, 0.0, geometry="bar")


# NASA TM-89070 (Raju & Newman 1987, Finite-element analysis of corner cracks in rectangular bars) table 1, FE values K / (S sqrt(pi a / Q)),
# c/b = 0.04, Q = 1 + 1.464 (a/c)^1.65: (a/c, a/t): (tension phi 0, 90 deg), (bending phi 0, 90 deg)
TM89070 = {(1.0, 0.2): ((1.1480, 1.1653), (1.0543, 0.7944)), (1.0, 0.5): ((1.2421, 1.2041), (0.9863, 0.3638)),
           (0.4, 0.2): ((0.7851, 1.1316), (0.7278, 0.8120)), (0.4, 0.5): ((0.9498, 1.3250), (0.7602, 0.5296)),
           (0.2, 0.5): ((0.7905, 1.5232), (0.6602, 0.6848)), (2.0, 0.2): ((0.8006, 0.5860), (0.7361, 0.3975))}


def test_corner_crack_against_the_finite_elements_of_nasa_tm_89070():
    """Newman & Raju TM-85793 eq. 37-52 within -3 ... +11 % of the FE values in tension (largest at the deepest point of
    a/c = 0.2 ... 0.4, a/t = 0.5: conservative) and within -0.05 ... +0.11 of the normalized factor in bending."""
    for (ac, at), ((t0, t90), (b0, b90)) in TM89070.items():
        a = 1.0
        c, t = a / ac, a / at
        y = Yn(Flaw("corner", t, W=c / 0.04), a, c, a / (1 + 1.464 * min(ac, 1 / ac) ** 1.65))
        assert -0.03 <= y[0, 0] / t90 - 1 <= 0.11 and -0.03 <= y[1, 0] / t0 - 1 <= 0.11, (ac, at)
        assert -0.05 <= y[0, 1] - b90 <= 0.11 and -0.05 <= y[1, 1] - b0 <= 0.11, (ac, at)


def test_embedded_crack_tables_of_ssm_2018_18_against_newman_raju():
    """SSM 2018:18 tables K4, K5 (centred crack, membrane) against the embedded-crack equation of Newman & Raju
    (TM-85793 eq. 3-11, deepest point = point on the minor axis): within 1 %; off-centre the near tip rises."""
    for ac in (1.0, 0.5, 0.25, 0.125):
        Q = 1 + 1.464 * ac ** 1.65
        for ta in (0.1, 0.2, 0.3, 0.4, 0.5):                      # 2a/t
            t, a = 100.0, 50.0 * ta
            M2, M3 = 0.05 / (0.11 + ac ** 1.5), 0.29 / (0.23 + ac ** 1.5)
            nr = (1 + M2 * ta ** 2 + M3 * ta ** 4) / math.sqrt(Q)
            assert Yn(Flaw("embedded", t), a, a / ac, a)[0, 0] == pytest.approx(nr, rel=0.01), (ac, ta)
    near = Yn(Flaw("embedded", 100.0, d=20.0), 10.0, 20.0, 10.0)
    assert near[0, 0] > near[1, 0] > 0 and near[0, 1] > near[1, 1] > 0         # bending: 0.4 sigma_b at the far tip


def test_edge_crack_reference_stress_free_to_bend():
    """SSM 2018:18 L4 (free to bend, the default): the plastic hinge of the ligament (1 - a/t) t under the tension with
    its eccentricity, (N / Np)^2 + M / Mp = 1; at a/t = 0.5, sigma_m = 100: 1 / s from 40000 x^2 + 400 x = 1 -> 482.84,
    2.41 x the restrained value of BS 7910 Annex P (200); at a/t = 0.2 1.28 x."""
    x = (-400 + math.sqrt(400 ** 2 + 4 * 40000)) / 80000
    assert ref_stress("edge", 5.0, 0, 10.0, 100.0, 0.0) == pytest.approx(1 / x, rel=1e-9)
    assert 1 / x == pytest.approx(200 * (1 + math.sqrt(2)), rel=1e-12)
    ratio = ref_stress("edge", 2.0, 0, 10.0, 100.0, 0.0) / ref_stress("edge", 2.0, 0, 10.0, 100.0, 0.0, bending_restrained=True)
    assert ratio == pytest.approx(1.281, abs=1e-3)
    assert ref_stress("edge", 5.0, 0, 10.0, 0.0, 90.0) == pytest.approx(ref_stress("edge", 5.0, 0, 10.0, 0.0, 90.0,
                                                                                    bending_restrained=True))


def test_cylinder_tables_of_ssm_2018_18():
    """Printed cells of SSM 2018:18 (f0 of the deepest point / of the tip at u = 0; bending factor f0 - 2 (a/t) f1 of a
    surface crack, f0 - 2 f1 of a through crack): K7 axial inside Ri/t = 10, l/a = 5, a/t = 0.5: 1.058; Ri/t = 4, l/a = 2,
    a/t = 0.2: 0.643. K13-1 axial through Ri/t = 5, l/t = 10: f0 2.396, f1 0.987; K21-1 circumferential through Ri/t =
    10, lm/Rm = 0.4: f0 1.583, f1 0.649."""
    cyl = dict(geometry="cylinder")
    assert Yn(Flaw("surface", 10.0, Ri=100.0, **cyl), 5.0, 12.5, 5.0)[0, 0] == pytest.approx(1.058, abs=1e-9)
    assert Yn(Flaw("surface", 10.0, Ri=40.0, **cyl), 2.0, 2.0, 2.0)[0, 0] == pytest.approx(0.643, abs=1e-9)
    y = Yn(Flaw("through", 10.0, Ri=50.0, **cyl), 0, 50.0, 50.0)
    assert y[0] == pytest.approx([2.396, 2.396 - 2 * 0.987], abs=1e-9)
    Rm = 105.0
    y = Yn(Flaw("through", 10.0, Ri=100.0, orientation="circumferential", **cyl), 0, 0.2 * Rm, 0.2 * Rm)
    assert y[0] == pytest.approx([1.583, 1.583 - 2 * 0.649], abs=1e-9)
    # outside start: the tips swap and the bending changes sign
    yo = Yn(Flaw("through", 10.0, Ri=50.0, location="outside", **cyl), 0, 50.0, 50.0)
    yi = Yn(Flaw("through", 10.0, Ri=50.0, **cyl), 0, 50.0, 50.0)
    assert yo[:, 0] == pytest.approx(yi[::-1, 0]) and yo[:, 1] == pytest.approx(-yi[::-1, 1])
    with pytest.raises(FractureError, match="Ri/t"):
        stress_intensity("surface", 2.0, 5.0, 10.0, 100.0, 0.0, Ri=20.0, **cyl)


def test_axial_through_crack_bulging_against_folias():
    """The mean of the tip factors of SSM 2018:18 K13 / K14 against the Folias bulging factor (Erdogan & Kibler 1969,
    M = sqrt(1 + 1.255 l^2 - 0.0135 l^4), l = c / sqrt(Rm t)): -4.1 ... +3.5 % for l = 0.4 ... 2.1."""
    for Rit, ct in ((5, 1.0), (5, 5.0), (10, 2.0), (20, 5.0), (50, 10.0), (100, 20.0)):
        t = 10.0
        c = ct * t
        lam = c / math.sqrt((Rit + 0.5) * t * t)
        folias = math.sqrt(1 + 1.255 * lam ** 2 - 0.0135 * lam ** 4)
        y = Yn(Flaw("through", t, geometry="cylinder", Ri=Rit * t), 0, c, c)
        assert -0.045 <= y[:, 0].mean() / folias - 1 <= 0.04, (Rit, ct)


# Raju & Newman, NASA TM-87594 (1985) table 1: external circumferential surface crack in a pipe in tension,
# K / (S sqrt(pi a / Q)), Q = 1 + 1.464 (a/c)^1.65; R/t = 10, a/t = 0.2, 0.5, 0.8: (A deepest, B surface)
TM87594_1 = {1.0: ((1.020, 1.152), (1.049, 1.233), (1.074, 1.380)), 0.8: ((1.057, 1.051), (1.101, 1.156), (1.144, 1.335)),
             0.6: ((1.097, 0.930), (1.167, 1.070), (1.247, 1.290))}


def test_circumferential_outside_crack_against_raju_newman():
    """SSM 2018:18 K18 / K19 (outside, circumferential) within -1 ... +7 % of the FE values of Raju & Newman."""
    for ac, rows in TM87594_1.items():
        for at, (A, B) in zip((0.2, 0.5, 0.8), rows):
            t = 10.0
            a = at * t
            if at == 0.8:
                continue                                                # a < 0.8 t
            f = Flaw("surface", t, geometry="cylinder", Ri=95.0, orientation="circumferential", location="outside")
            y = Yn(f, a, a / ac, a / (1 + 1.464 * ac ** 1.65))
            assert -0.01 <= y[0, 0] / A - 1 <= 0.07 and -0.01 <= y[1, 0] / B - 1 <= 0.07, (ac, at)


def test_bar_cracks():
    """Surface crack: Raju & Newman TM-87594 table 3 (a/c = 0.8, a/D = 0.2: tension A 1.131, B 1.200, bending A 0.830,
    B 1.028). Circumferential crack: Tada 27.1 / 27.2 (Benthem & Koiter) within 3 % in tension and 4 % in bending of
    the SSM 2018:18 table K26 (f0, fbg at a/R = 0.1 ... 0.8). Net section of a shallow crack: sigma_m and the plastic
    bending of the round section 16 / (3 pi) M / Mel."""
    a, D = 4.0, 20.0
    y = Yn(Flaw("surface", D, geometry="bar"), a, 5.0, a / (1 + 1.464 * 0.8 ** 1.65))
    assert y == pytest.approx(np.array([[1.131, 0.830], [1.200, 1.028]]), abs=1e-9)
    with pytest.raises(FractureError, match="a/c"):
        stress_intensity("surface", 2.0, 5.0, D, 100.0, 0.0, geometry="bar")
    K26 = {0.1: (1.1665, 1.1808), 0.2: (1.3161, 1.2619), 0.3: (1.5968, 1.3927), 0.4: (2.0876, 1.6014),
           0.5: (2.9793, 1.9385), 0.6: (4.7728, 2.5139), 0.7: (9.0842, 3.6150), 0.8: (23.421, 6.2377)}
    for aR, (fbg, f0) in K26.items():
        y = Yn(Flaw("circumferential", 2.0, geometry="bar"), aR, 0, aR)
        assert y[0, 0] == pytest.approx(f0, rel=0.03) and y[0, 1] == pytest.approx(fbg, rel=0.04), aR
    assert ref_stress("surface", 1e-3, 1e-3, 20.0, 100.0, 0.0, geometry="bar") == pytest.approx(100.0, rel=1e-3)
    assert ref_stress("surface", 1e-3, 1e-3, 20.0, 0.0, 100.0, geometry="bar") == pytest.approx(300 * math.pi / 16, rel=1e-3)


def test_through_cracks_at_a_hole_against_bowie():
    """Newman's fit of the Bowie solution (NASA TN D-8244 eq. 14) against the boundary-collocation values of NASA
    TN D-6376 table I (two cracks, uniaxial tension, K / (S sqrt(pi a)) with a = r + c): 0 ... -3.6 %; one crack
    -> 3.39 (Kt 3 x 1.122) for a short and 0.707 for a long crack."""
    TN = {1.02: 0.4514, 1.06: 0.7104, 1.10: 0.8400, 1.20: 0.9851, 1.30: 1.0358, 1.50: 1.0582, 2.00: 1.0409,
          3.00: 1.0161, 4.00: 1.0077}
    for aR, F in TN.items():
        c = aR - 1.0
        y = Yn(Flaw("through", 1.0, geometry="hole", hole_radius=1.0, cracks=2), 0, c, c)
        assert -0.036 <= y[0, 0] / (F * math.sqrt(aR / c)) - 1 <= 0.002, aR
    one = Flaw("through", 1.0, geometry="hole", hole_radius=1.0, cracks=1)
    assert Yn(one, 0, 1e-6, 1e-6)[0, 0] == pytest.approx(3.39, rel=0.01)
    assert Yn(one, 0, 1e6, 1e6)[0, 0] == pytest.approx(math.sqrt(0.5), rel=0.01)


def test_weld_toe_mk():
    """Bowness & Lee M_k (FITNET A.80-A.83): >= 1, large near the toe (about 2 at a/B = 0.01, a/2c = 0.05, L/B = 2;
    the 2D solution gives 2.56 there, BSEE TA&R 675), 1 for a deep crack, and it multiplies the plate solution."""
    from feab_fracture.solutions import weld_toe_mk
    mk = weld_toe_mk(0.2, 2.0, 20.0, 40.0)
    assert mk[0, 0] == pytest.approx(2.01, abs=0.02) and (mk >= 1).all()
    assert weld_toe_mk(12.0, 30.0, 20.0, 40.0)[0] == pytest.approx([1.0, 1.0])
    plain, welded = (Yn(Flaw("surface", 20.0, weld_L=L), 1.0, 5.0, 1.0) for L in (0.0, 40.0))
    assert welded == pytest.approx(plain * weld_toe_mk(1.0, 5.0, 20.0, 40.0))
    with pytest.raises(FractureError, match="a/2c"):
        stress_intensity("surface", 2.0, 1.5, 20.0, 100.0, 0.0, weld_L=40.0)


def test_a_crack_that_grows_only_at_the_surface_has_a_finite_life():
    """N1: dK at the deepest point under the threshold, at the surface over it: integration of both points by small steps."""
    a, c, t, sb, C, m, th = 7.0, 8.0, 10.0, 200.0, 1.65e-8, 3.0, 2.0
    r = grow("surface", a, c, t, dsm=0.0, dsb=sb, dK_th=th, K_mat=300, Re=355, Rm=510, sm=0.0, sb=sb)
    N, x, y = 0.0, a, c
    while y < r["c"][-1]:                                                # to the size where the crack leaves the FAD
        kA, kC = stress_intensity("surface", x, y, t, 0.0, sb)
        va, vc = (C * k ** m if k > th else 0.0 for k in (kA, kC))
        assert va or vc
        dN = 0.002 * min(x / va if va else math.inf, y / vc if vc else math.inf)
        x, y, N = x + va * dN, y + vc * dN, N + dN
    assert r["end"] == "fad" and math.isfinite(r["life"]) and r["life"] == pytest.approx(N, rel=0.05)
