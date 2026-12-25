"""Shells (shell_static, shell_modal; the own solver and CalculiX S6) against closed forms: a cantilever strip (beam
theory, nu = 0), a simply supported square plate under pressure (Timoshenko & Woinowsky-Krieger 1959, Table 8: w =
0.00406 q a^4 / D, sigma = 0.2874 q a^2 / t^2 for nu = 0.3), its half model with a symmetry support, the first natural
frequencies of the strip and of the plate, the weight under gravity, and the refusals (solids mixed with shells,
missing thickness). Then the additions: an offset stepped strip under an axial force (beam theory of the eccentric
force), the strip with inclined supports (*TRANSFORM) against the same strip in global axes, an end moment and a
prescribed end rotation (M L^2 / (2 E I), theta = M L / (E I)), stresses in a surface frame, and the free-free strip
(6 rigid modes). The geometry is written as STEP by Gmsh (faces without a solid). Every solution runs with both
solvers; the ccx ones are skipped when ccx is not found."""
import math
import subprocess
import sys

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.app.session import CommandError, Session
from feab.backends import calculix
from feab.discrete import DiscretizationError

needs_ccx = pytest.mark.skipif(calculix.find_ccx() is None, reason="CalculiX (ccx) not found: set FEAB_CCX")
E, RHO = 210000.0, 7.85e-9


@pytest.fixture(params=["feab", pytest.param("calculix", marks=needs_ccx)])
def solver(request):
    """The setting `solver` of the shell analyses: the own solver (always) and CalculiX (where it is installed)."""
    return request.param


STEP_SCRIPT = """
import sys, gmsh
gmsh.initialize(["-noenv"], readConfigFiles=False)
gmsh.option.setNumber("General.Terminal", 0)
for r in eval(sys.argv[2]):
    gmsh.model.occ.addRectangle(*r)
for b in eval(sys.argv[3]):
    gmsh.model.occ.addBox(*b)
if float(sys.argv[4]):
    gmsh.model.occ.rotate(gmsh.model.occ.getEntities(), 0, 0, 0, 0, 0, 1, float(sys.argv[4]))
gmsh.model.occ.synchronize()
gmsh.write(sys.argv[1])
gmsh.finalize()
"""


def step(path, rects, boxes=(), angle=0.0):
    """A STEP file of rectangles (x, y, z, dx, dy) and boxes, rotated by `angle` [rad] about z, written by Gmsh."""
    subprocess.run([sys.executable, "-c", STEP_SCRIPT, str(path), repr(list(rects)), repr(list(boxes)), repr(angle)], check=True)
    return path


def session(tmp_path, rects, t, size, nu=0.3, boxes=(), angle=0.0):
    s = Session(workdir=tmp_path / "w")
    s.run("set_geometry", kind="step", path=str(step(tmp_path / "g.step", rects, boxes, angle)))
    s.run("set_mesh", size=size)
    s.run("add_material", name="Steel", E=E, nu=nu, rho=RHO)
    for part in s.run("mesh")["parts"]:                                   # the part name = the STEP product name
        s.run("set_shell_thickness", part=part, thickness=t)
    return s


def plane(name, s, axis, value, tol=1e-6):
    n = [0.0, 0.0, 0.0]
    n[axis] = 1.0
    p = [0.0, 0.0, 0.0]
    p[axis] = value
    s.run("add_selection", name=name, plane={"point": p, "normal": n, "tol": tol})


def near(s, res, point):
    """Index of the mesh node nearest to a point."""
    m = s._mesh_for()
    return int(((m.nodes - point) ** 2).sum(axis=1).argmin())


def test_cantilever_strip_matches_beam_theory(tmp_path, solver):
    L, b, t, F = 200.0, 10.0, 2.0, 10.0
    s = session(tmp_path, [(0, 0, 0, L, b)], t, 2.5, nu=0.0)
    plane("Root", s, 0, 0.0)
    plane("Tip", s, 0, L)
    s.run("add_analysis", name="A", type="shell_static", solver=solver)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_load", analysis="A", case="Tip load", kind="shell_force", selection="Tip", F=[0, 0, -F])
    s.run("solve", analysis="A")
    r = s.results("A")
    EI = E * b * t ** 3 / 12
    w_ref = F * L ** 3 / (3 * EI) + F * L / (5 / 6 * E / 2 * b * t)       # bending + shear (Timoshenko)
    tip = near(s, r, (L, b / 2, 0))
    assert abs(-r.U[tip, 2, 0] / w_ref - 1) < 0.01
    theta = F * L ** 2 / (2 * EI)                                           # end slope: rotation about -y
    assert abs(r.rotation[tip, 1, 0] / theta - 1) < 0.01
    mid = near(s, r, (L / 2, b / 2, 0))
    sig = F * (L / 2) * (t / 2) / (b * t ** 3 / 12)                         # 150 MPa, tension on the top (+z)
    assert abs(r.S_top[mid, 0, 0] / sig - 1) < 0.01 and abs(r.S_bot[mid, 0, 0] / -sig - 1) < 0.01
    assert abs(r.S[mid, 0, 0]) < 1e-3 * sig                                  # no membrane stress
    R = r.reactions["Tip load"]["Root"]
    assert abs(R[2] - F) < 1e-6 * F and abs(R[4] - (-F * L)) < 1e-4 * F * L   # Fz and My about the origin
    assert r.equilibrium["Tip load"] < 1e-6
    assert r.info["balance"]["Tip load"]["moment_imbalance"] < 1e-4
    summ = s.run("summary", analysis="A")
    assert summ["cases"]["Tip load"]["max_von_mises_top_MPa"] > sig


def ss_plate(tmp_path, solver, half=False):
    a, t = 100.0, 1.0
    s = session(tmp_path, [(0, 0, 0, a / 2 if half else a, a)], t, 5.0)
    for nm, ax, v in (("X0", 0, 0.0), ("Y0", 1, 0.0), ("Y1", 1, a)) + ((("X1", 0, a),) if not half else ()):
        plane(nm, s, ax, v)
    s.run("add_selection", name="Plate", parts=s.run("mesh")["parts"])
    s.run("add_analysis", name="A", type="shell_static", solver=solver)
    for nm in ("X0", "Y0", "Y1") + (() if half else ("X1",)):
        s.run("add_support", analysis="A", kind="shell_support", selection=nm, type="pinned")
    if half:
        plane("Sym", s, 0, a / 2)
        s.run("add_support", analysis="A", kind="shell_support", selection="Sym", type="symmetry")
    s.run("add_load", analysis="A", case="q", kind="shell_pressure", selection="Plate", value=-0.01)   # along +z
    return s, a, t


@pytest.mark.parametrize("half", [False, True])
def test_simply_supported_plate_matches_timoshenko(tmp_path, solver, half):
    s, a, t = ss_plate(tmp_path, solver, half)
    s.run("solve", analysis="A")
    r = s.results("A")
    q, nu = 0.01, 0.3
    D = E * t ** 3 / (12 * (1 - nu ** 2))
    c = near(s, r, (a / 2, a / 2, 0))
    assert abs(r.U[c, 2, 0] / (0.00406 * q * a ** 4 / D) - 1) < 0.02
    assert abs(abs(r.S_top[c, 0, 0]) / (0.2874 * q * a ** 2 / t ** 2) - 1) < 0.02
    total = sum(v[2] for v in r.reactions["q"].values())
    area = a * a / (2 if half else 1)
    assert abs(total + q * area) < 1e-6 * q * area                         # the supports carry the pressure
    assert r.equilibrium["q"] < 1e-6


def test_gravity_reaction_is_the_weight(tmp_path, solver):
    s, a, t = ss_plate(tmp_path, solver)
    s.run("add_load", analysis="A", case="g", kind="shell_acceleration")
    s.run("solve", analysis="A")
    r = s.results("A")
    weight = RHO * a * a * t * 9810.0
    assert abs(sum(v[2] for v in r.reactions["g"].values()) / weight - 1) < 1e-6
    assert abs(r.info["mass_t"] / (RHO * a * a * t) - 1) < 1e-9


def test_natural_frequencies_strip_and_plate(tmp_path, solver):
    L, b, t = 200.0, 10.0, 2.0
    s = session(tmp_path / "strip", [(0, 0, 0, L, b)], t, 2.5, nu=0.0)
    plane("Root", s, 0, 0.0)
    s.run("add_analysis", name="M", type="shell_modal", solver=solver, modes=3)
    s.run("add_support", analysis="M", kind="shell_support", selection="Root", type="fixed")
    s.run("solve", analysis="M")
    r = s.results("M")
    f1 = 1.875104 ** 2 / (2 * math.pi * L ** 2) * math.sqrt(E * b * t ** 3 / 12 / (RHO * b * t))
    assert abs(r.frequencies[0] / f1 - 1) < 0.01
    s2, a, t2 = ss_plate(tmp_path / "plate", solver)
    s2.run("add_analysis", name="M", type="shell_modal", solver=solver, modes=4)
    for nm in ("X0", "X1", "Y0", "Y1"):
        s2.run("add_support", analysis="M", kind="shell_support", selection=nm, type="pinned")
    s2.run("solve", analysis="M")
    m = s2.results("M")
    D = E * t2 ** 3 / (12 * 0.91)
    f11 = math.pi / 2 * (2 / a ** 2) * math.sqrt(D / (RHO * t2))           # omega = pi^2 (2 / a^2) sqrt(D / rho t)
    assert abs(m.frequencies[0] / f11 - 1) < 0.02
    assert abs(m.frequencies[1] / (2.5 * f11) - 1) < 0.03                    # modes (1, 2) and (2, 1): 5/2 f11
    ratio = m.effective_mass[0, 2] / (RHO * a * a * t2)                    # mode (1, 1): 64 / pi^4 of the plate mass
    assert abs(ratio / (64 / math.pi ** 4) - 1) < 0.03
    assert s2.run("summary", analysis="M")["modes"][0]["frequency_Hz"] == pytest.approx(m.frequencies[0])


def test_solids_and_shells_make_a_mixed_mesh(tmp_path):
    """A face beside a solid is a shell part of a mixed mesh (tests/test_shell_mixed.py); the shell part needs a
    thickness."""
    s = Session(workdir=tmp_path / "w")
    s.run("set_geometry", kind="step", path=str(step(tmp_path / "mix.step", [(0, 0, 20, 10, 10)], [(0, 0, 0, 10, 10, 10)])))
    parts = s.run("mesh")["parts"]
    m = s._mesh_for()
    assert len(parts) == 2 and len(m.tets) and (m.tri_parts[:, 0] == 1).any()
    s.run("add_material", name="Steel", E=E, nu=0.3, rho=RHO)
    s.run("add_analysis", name="A", type="shell_static")
    s.run("add_selection", name="Base", plane={"point": [0, 0, 0], "normal": [0, 0, 1], "tol": 1e-6})
    s.run("add_support", analysis="A", kind="shell_support", selection="Base", type="fixed")
    with pytest.raises(DiscretizationError, match="no shell thickness"):
        s.run("solve", analysis="A")


def test_refusals_on_a_shell_mesh(tmp_path):
    s = session(tmp_path, [(0, 0, 0, 50, 10)], 1.0, 5.0)
    plane("Root", s, 0, 0.0)
    assert s.run("mesh")["shell_elements"] > 0
    s.run("add_analysis", name="S", type="static")
    s.run("add_selection", name="All", parts=s.run("mesh")["parts"])
    s.run("add_support", analysis="S", kind="fixed", selection="All")
    with pytest.raises(CommandError, match="only surface parts"):
        s.run("solve", analysis="S")
    s.run("add_analysis", name="A", type="shell_static")
    s.run("add_support", analysis="A", kind="fixed", selection="Root")
    with pytest.raises(DiscretizationError, match="shell analysis"):
        s.run("solve", analysis="A")
    s.run("set_shell_thickness", part=s.run("mesh")["parts"][0], thickness=0)
    s.project.analysis("A").supports = []
    s.run("add_support", analysis="A", kind="shell_support", selection="Root")
    with pytest.raises(DiscretizationError, match="no shell thickness"):
        s.run("solve", analysis="A")
    assert "shell_thickness" not in s.project.to_json()                    # an empty mapping is not saved
    part = s.run("mesh")["parts"][0]
    s.run("set_shell_thickness", part=part, thickness=1.0, offset=0.5)
    assert s.project.shell_offset == {part: 0.5} and "shell_offset" in s.project.to_json()
    s.run("set_shell_thickness", part=part, thickness=0)
    assert not s.project.shell_offset and "shell_offset" not in s.project.to_json()
    with pytest.raises(CommandError, match="finite offset"):
        s.run("set_shell_thickness", part=part, thickness=1.0, offset=float("nan"))


def test_offset_stepped_strip_bends_under_an_axial_force(tmp_path, solver):
    """Two strips t1 2 mm and t2 4 mm with the mesh on their common bottom face (offset -0.5): the axial force at the tip
    acts on the mid-surface of the thick strip, e = (t2 - t1) / 2 above the mid-surface of the thin one, so the thin strip
    carries a constant moment F e: w_tip = kappa L1^2 / 2 + kappa L1 L2, kappa = F e / (E I1) (beam theory, nu 0)."""
    L1, L2, b, t1, t2, F = 100.0, 100.0, 10.0, 2.0, 4.0, 100.0
    s = session(tmp_path, [(0, 0, 0, L1, b), (L1, 0, 0, L2, b)], 1.0, 2.0, nu=0.0)
    p1, p2 = s.run("mesh")["parts"]
    s.run("set_shell_thickness", part=p1, thickness=t1, offset=-0.5)
    s.run("set_shell_thickness", part=p2, thickness=t2, offset=-0.5)
    plane("Root", s, 0, 0.0)
    plane("Tip", s, 0, L1 + L2)
    s.run("add_analysis", name="A", type="shell_static", solver=solver)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_load", analysis="A", case="N", kind="shell_force", selection="Tip", F=[F, 0, 0])
    s.run("solve", analysis="A")
    r = s.results("A")
    kappa = F * (t2 - t1) / 2 / (E * b * t1 ** 3 / 12)
    tip = near(s, r, (L1 + L2, b / 2, 0))
    assert abs(-r.U[tip, 2, 0] / (kappa * L1 ** 2 / 2 + kappa * L1 * L2) - 1) < 1e-4
    mid = near(s, r, (L1 / 2, b / 2, 0))
    sm, sb = F / (b * t1), F * (t2 - t1) / 2 / (b * t1 ** 2 / 6)        # 5 MPa membrane, 15 MPa bending
    assert abs(r.S_top[mid, 0, 0] / (sm + sb) - 1) < 1e-4 and abs(r.S_bot[mid, 0, 0] / (sm - sb) - 1) < 1e-4
    R = r.reactions["N"]["Root"]
    assert abs(R[0] + F) < 1e-6 * F and abs(R[4] + F * t2 / 2) < 1e-5 * F * t2   # the force line is the mid-surface z = 2
    assert r.info["balance"]["N"]["moment_imbalance"] < 1e-5
    if r.info["backend"] == "calculix":
        assert {sec["offset"] for sec in r.info["deck"]["sections"]} == {-0.5}


def strip_model(tmp_path, angle, solver):
    """Cantilever strip held by a symmetry plane, a roller along the shell normal and a corner roller along the root edge
    (= clamped), meshed in global axes and then rotated by `angle` about z (the same mesh for every angle)."""
    L, b, t = 200.0, 10.0, 2.0
    s = session(tmp_path, [(0, 0, 0, L, b)], t, 5.0, nu=0.0)
    c, sn = math.cos(angle), math.sin(angle)
    m = s._mesh_for()
    m.nodes[:] = m.nodes @ np.array([[c, -sn, 0], [sn, c, 0], [0, 0, 1]]).T
    ex, ey = [c, sn, 0.0], [-sn, c, 0.0]
    s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": ex, "tol": 1e-6})
    s.run("add_selection", name="Tip", plane={"point": [L * c, L * sn, 0], "normal": ex, "tol": 1e-6})
    s.run("add_selection", name="Corner", plane={"point": [0, 0, 0], "normal": ex, "tol": 1e-6},
          box={"lo": [-1e-6, -1e-6, -1.0], "hi": [1e-6, 1e-6, 1.0]})
    s.run("add_analysis", name="A", type="shell_static", solver=solver)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="symmetry")
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="roller", direction=[0, 0, 1])
    s.run("add_support", analysis="A", kind="shell_support", selection="Corner", type="roller", direction=ey)
    s.run("add_load", analysis="A", case="F", kind="shell_force", selection="Tip", F=[0, 0, -10])   # bending only: see
    s.run("add_selection", name="All", parts=s.run("mesh")["parts"])                                # docs (membrane)
    s.run("add_load", analysis="A", case="F", kind="shell_pressure", selection="All", value=0.005)
    s.run("solve", analysis="A")
    return s, s.results("A"), np.array([ex, ey, [0, 0, 1]])


def test_inclined_supports_give_the_rotated_result(tmp_path, solver):
    """The strip in global axes and rotated by 30 degrees (local node axes, *TRANSFORM): the same displacements, reactions
    and surface-frame stresses in the strip axes. U and forces from the 7-digit .dat (1e-6), moments and stresses from the
    6-digit .frd (1e-5)."""
    s0, r0, _ = strip_model(tmp_path / "a", 0.0, solver)
    s1, r1, Q = strip_model(tmp_path / "b", math.radians(30), solver)
    if r0.info["backend"] == "calculix":
        assert r0.info["deck"]["transformed_nodes"] == 0 and r1.info["deck"]["transformed_nodes"] > 0
        assert "warnings" not in r0.info and "membrane" in r1.info["warnings"][0]    # in-plane hold in inclined axes
    u0, u1 = r0.U[:, :, 0], r1.U[:, :, 0] @ Q.T                          # U of the rotated model in the strip axes
    assert np.abs(u1 - u0).max() < 1e-6 * np.abs(u0).max()
    for sup in ("Root", "Corner"):
        a, b = np.array(r0.reactions["F"][sup]), np.array(r1.reactions["F"][sup])
        b = np.concatenate([Q @ b[:3], Q @ b[3:]])
        assert np.abs(a[:3] - b[:3]).max() < 1e-6 * 10.0 and np.abs(a[3:] - b[3:]).max() < 1e-5 * 10.0 * 200.0
    L, b, t = 200.0, 10.0, 2.0                                              # beam theory with shear, nu 0
    tip = near(s0, r0, (L, b / 2, 0))
    EI, GAs = E * b * t ** 3 / 12, 5 / 6 * E / 2 * b * t                  # tip force 10 N + uniform load q b L = 10 N
    w = 10 * L ** 3 / (3 * EI) + 10 * L / GAs + 10 * L ** 3 / (8 * EI) + 10 * L / (2 * GAs)
    assert abs(-r0.U[tip, 2, 0] / w - 1) < 0.01
    l0, l1 = r0.surface_stress((1, 0, 0)), r1.surface_stress(Q[0])
    assert np.abs(l0["top"][:, 0, 0] - r0.S_top[:, 0, 0]).max() < 1e-9 * np.abs(r0.S_top).max()   # plane xy: s11 = sxx
    assert np.abs(l0["bottom"][:, 2, 0] - r0.S_bot[:, 3, 0]).max() < 1e-9 * np.abs(r0.S_bot).max()
    away = s0._mesh_for().nodes[:, 0] > 10.0                               # two elements from the supports (see docs)
    for k in ("top", "mid", "bottom"):
        assert np.abs(l1[k] - l0[k])[away].max() < 1e-5 * np.abs(l0["top"]).max()
        assert np.abs(l1[k] - l0[k]).max() < 1e-4 * np.abs(l0["top"]).max()


def test_end_moment_and_prescribed_rotation(tmp_path, solver):
    L, b, t, M, th = 200.0, 10.0, 2.0, 1000.0, 0.01
    EI = E * b * t ** 3 / 12
    s = session(tmp_path, [(0, 0, 0, L, b)], t, 2.5, nu=0.0)
    plane("Root", s, 0, 0.0)
    plane("Tip", s, 0, L)
    for name in ("M", "R"):
        s.run("add_analysis", name=name, type="shell_static", solver=solver)
        s.run("add_support", analysis=name, kind="shell_support", selection="Root", type="fixed")
    s.run("add_load", analysis="M", case="M", kind="shell_moment", selection="Tip", M=[0, M, 0])
    s.run("add_support", analysis="R", kind="shell_displacement", selection="Tip", ry=th)
    s.run("add_load", analysis="R", case="theta", kind="shell_acceleration", a=[0, 0, 0])
    s.run("solve", analysis="M")
    r = s.results("M")
    tip = near(s, r, (L, b / 2, 0))
    assert abs(r.U[tip, 2, 0] / (-M * L ** 2 / (2 * EI)) - 1) < 1e-4       # pure bending: exact in the element
    assert abs(r.rotation[tip, 1, 0] / (M * L / EI) - 1) < 2e-3      # own: 9e-4 (DKT facets, the edge moment 1/6 2/3 1/6)
    assert abs(r.reactions["M"]["Root"][4] + M) < 1e-5 * M
    assert r.info["balance"]["M"]["moment_imbalance"] < 1e-5 and r.equilibrium["M"] < 1e-6
    s.run("solve", analysis="R")
    r = s.results("R")
    assert abs(r.U[tip, 2, 0] / (-th * L / 2) - 1) < 1e-4                 # w = theta L / 2, reaction M = E I theta / L
    assert abs(r.reactions["theta"]["Tip"][4] / (EI * th / L) - 1) < 1e-5
    assert abs(r.reactions["theta"]["Root"][4] / (-EI * th / L) - 1) < 1e-5
    s.run("add_load", analysis="M", case="M", kind="shell_moment", selection="Tip", M=[0, 0, M])
    with pytest.raises(DiscretizationError, match="drilling"):
        s.run("solve", analysis="M")


def test_free_free_strip_has_six_rigid_modes(tmp_path, solver):
    L, b, t = 200.0, 10.0, 2.0
    s = session(tmp_path, [(0, 0, 0, L, b)], t, 2.5, nu=0.0)
    s.run("add_analysis", name="M", type="shell_modal", solver=solver, modes=2)
    s.run("solve", analysis="M")
    r = s.results("M")
    assert r.rigid.tolist() == [True] * 6 + [False] * 2 and (r.frequencies[:6] == 0).all()
    f1 = 4.730041 ** 2 / (2 * math.pi * L ** 2) * math.sqrt(E * b * t ** 3 / 12 / (RHO * b * t))   # free-free beam
    assert abs(r.frequencies[6] / f1 - 1) < 0.01
    assert abs(r.total_mass[0] / (RHO * L * b * t) - 1) < 1e-5 and r.info["free_body"]
