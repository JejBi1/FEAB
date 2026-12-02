"""Beams in the mixed model (S2): the frame members of the project as CalculiX B32R elements in shell_static /
shell_modal. A stiffener on a shell line shares its nodes (a T or + section of plate and bar); a beam from a shell
node is joined to it rigidly (the expanded beam and shell are tied at the node, also in rotation). Closed forms: beam
theory of the cantilever (Timoshenko), the first bending frequency (Euler-Bernoulli), the weight."""
import math
import subprocess
import sys

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.app.session import Session
from feab.backends import calculix
from feab.discrete import DiscretizationError

needs_ccx = pytest.mark.skipif(calculix.find_ccx() is None, reason="CalculiX (ccx) not found: set FEAB_CCX")
E, NU, RHO = 210000.0, 0.3, 7.85e-9
G = E / (2 * (1 + NU))

GEOMETRY = """
import sys, gmsh
gmsh.initialize(["-noenv"], readConfigFiles=False)
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
exec(sys.argv[2])
occ.synchronize()
gmsh.write(sys.argv[1])
gmsh.finalize()
"""


def session(tmp_path, code, size, t):
    path = tmp_path / "g.step"
    tmp_path.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, "-c", GEOMETRY, str(path), code], check=True, capture_output=True)
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("set_geometry", kind="step", path=str(path))
    s.run("set_mesh", size=size)
    s.run("add_material", name="Steel", E=E, nu=NU, rho=RHO)
    for p in s.run("mesh")["parts"]:
        s.run("set_shell_thickness", part=p, thickness=t)
    s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": [1, 0, 0], "tol": 1e-6})
    return s


def stiffened(tmp_path, b=4.0, h=8.0):
    """Strip 100 x 10 x 1 in the x-y plane of two faces (the line y = 5 between them is meshed) and a bar b x h along
    that line (a + section: the bar axis in the plate mid-surface)."""
    s = session(tmp_path, "a = occ.addRectangle(0, 0, 0, 100, 5); c = occ.addRectangle(0, 5, 0, 100, 5); "
                          "occ.fragment([(2, a)], [(2, c)])", 2.5, 1.0)
    s.run("set_frame", nodes=[{"name": "R", "xyz": [0, 5, 0]}, {"name": "T", "xyz": [100, 5, 0]}],
          sections=[{"name": "Bar", "material": "Steel", "shape": "rect", "dims": {"b": b, "h": h}}],
          members=[{"name": "Stiffener", "start": "R", "end": "T", "section": "Bar"}])
    return s


@needs_ccx
def test_stiffener_on_a_shell_line(tmp_path):
    b, h, L, F = 4.0, 8.0, 100.0, 10.0
    s = stiffened(tmp_path, b, h)
    s.run("add_analysis", name="A", type="shell_static", solver="calculix", beams=1)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_load", analysis="A", case="F", kind="node_load", node="T", force=[0, 0, -F])
    s.run("add_load", analysis="A", case="G", kind="shell_acceleration")
    s.run("solve", analysis="A")
    r = s.results("A")
    bm = r.info["beams"]
    m = bm["members"][0]
    assert m["along_shell"] and bm["joined_to_mesh"] == ["R", "T"] and bm["nodes"] == 0     # all its nodes are shell nodes
    I = b * h ** 3 / 12 + 10.0 * 1.0 ** 3 / 12 / (1 - NU ** 2)                  # bar + plate strip (plate stiffness)
    ref = F * L ** 3 / (3 * E * I) + F * L / (5 / 6 * G * b * h)
    w = -r.U[bm["joints"]["T"], 2, 0]
    assert abs(w / ref - 1) < 0.02                                               # measured -0.6 %
    assert abs(r.reactions["F"]["Root"][2] / F - 1) < 1e-6
    assert abs(r.reactions["F"]["Root"][4] / (-F * L) - 1) < 1e-5               # My about the origin
    weight = RHO * 9810 * (b * h * L + 10 * 1.0 * L)
    assert abs(r.reactions["G"]["Root"][2] / weight - 1) < 1e-6
    assert abs(r.info["mass_t"] / (RHO * (b * h * L + 1000.0)) - 1) < 1e-9
    assert max(r.equilibrium.values()) < 1e-6


@needs_ccx
def test_first_frequencies_of_the_stiffened_strip(tmp_path):
    """The first two modes: bending in the plane of the plate (bar h b^3 / 12 + plate t w^3 / 12) and out of it."""
    b, h, L = 4.0, 8.0, 100.0
    s = stiffened(tmp_path, b, h)
    s.run("add_analysis", name="M", type="shell_modal", solver="calculix", modes=2, beams=1)
    s.run("add_support", analysis="M", kind="shell_support", selection="Root", type="fixed")
    s.run("solve", analysis="M")
    f = s.results("M").frequencies
    m = RHO * (b * h + 10.0)
    beam = lambda I: 1.875104 ** 2 / (2 * math.pi * L ** 2) * math.sqrt(E * I / m)        # noqa: E731
    in_plane, out = beam(h * b ** 3 / 12 + 1.0 * 10.0 ** 3 / 12), beam(b * h ** 3 / 12 + 10.0 / 12 / (1 - NU ** 2))
    assert abs(f[0] / in_plane - 1) < 0.02 and abs(f[1] / out - 1) < 0.02


def extension(tmp_path, section=None, member=None):
    """Strip 50 x 10 x 2 clamped at x = 0 and a beam from the middle of its free edge (50, 5, 0) to (100, 5, 0)."""
    s = session(tmp_path, "occ.addRectangle(0, 0, 0, 50, 10)", 2.5, 2.0)
    s.run("set_frame", nodes=[{"name": "J", "xyz": [50, 5, 0]}, {"name": "T", "xyz": [100, 5, 0]}],
          sections=[section or {"name": "S", "material": "Steel", "shape": "tube", "dims": {"D": 12.0, "t": 1.5}}],
          members=[{"name": "Arm", "start": "J", "end": "T", "section": "S", "segments": 10, **(member or {})}])
    return s


@needs_ccx
def test_beam_from_a_shell_node(tmp_path):
    """The beam is joined to the shell node rigidly (no mechanism): its own bending from the cubic term of its deflection
    w(s) = w_J + theta_J s + F (L s^2 / 2 - s^3 / 6) / EI (the joint rotation and the shear are in the lower terms), its
    bending on s <= 30 mm (away from the loaded node, see `_beams`); its elongation under its own weight along it; the
    weight of strip and beam."""
    D, t, Lb, F = 12.0, 1.5, 50.0, 5.0
    s = extension(tmp_path)
    s.run("add_analysis", name="A", type="shell_static", solver="calculix", beams=1)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_load", analysis="A", case="Z", kind="node_load", node="T", force=[0, 0, -F])
    s.run("add_load", analysis="A", case="X", kind="shell_acceleration", a=[1.0e6, 0, 0])
    s.run("add_load", analysis="A", case="G", kind="shell_acceleration")
    s.run("solve", analysis="A")
    r = s.results("A")
    bm = r.info["beams"]
    assert bm["joined_to_mesh"] == ["J"] and bm["members"][0]["ccx_section"] == "PIPE" and bm["elements"] == 10
    J, T = bm["joints"]["J"], bm["joints"]["T"]
    ids = bm["members"][0]["nodes"]                                             # from J to T, equally spaced
    assert ids[0] == J and ids[-1] == T and len(ids) == 21
    I = math.pi / 64 * (D ** 4 - (D - 2 * t) ** 4)
    A = math.pi / 4 * (D ** 2 - (D - 2 * t) ** 2)
    sx = np.linspace(0, Lb, 21)
    near = sx <= 30.0                         # a force on a beam node is spread over the expanded section by CalculiX:
    c = np.polyfit(sx[near], -r.U[ids, 2, 0][near], 3)          # local deformation within about D of it (left out)
    assert abs(-F / (6 * c[0]) / (E * I) - 1) < 0.02                             # EI from the cubic term: measured -1.0 %
    du = r.U[T, 0, 1] - r.U[J, 0, 1]                    # own weight along the axis (*DLOAD GRAV): rho a L^2 / (2 E)
    assert abs(du / (RHO * 1.0e6 * Lb ** 2 / (2 * E)) - 1) < 0.01
    weight = RHO * 9810 * (50 * 10 * 2.0 + A * Lb)
    assert abs(r.reactions["G"]["Root"][2] / weight - 1) < 1e-6
    assert max(r.equilibrium.values()) < 1e-6


def test_refusals(tmp_path):
    """What the beams of the mixed model do not take, each refused with a message naming it."""
    def solve(s):
        s.run("add_analysis", name="A", type="shell_static", solver="calculix", beams=1)
        s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
        s.run("add_load", analysis="A", case="F", kind="node_load", node="T", force=[0, 0, -1])
        s.run("solve", analysis="A")

    cases = [({"name": "S", "material": "Steel", "shape": "i", "dims": {"h": 20, "b": 10, "tw": 1, "tf": 1}}, {},
              "rect, circle, tube or rhs"),
             (None, {"release_end": ["My"]}, "spherical hinge"),
             (None, {"release_start": ["T", "My", "Mz"], "release_end": ["T", "My", "Mz"]}, "spin"),
             (None, {"kind": "truss", "release_end": ["My"]}, "hinged ends"),
             ({"name": "S", "material": "Steel", "shape": "rect", "dims": {"b": 5, "h": 5}, "override": {"Iy": 1.0}}, {},
              "overrides")]
    for k, (sec, mem, msg) in enumerate(cases):
        s = extension(tmp_path / str(k), sec, mem)
        with pytest.raises(DiscretizationError, match=msg):
            solve(s)
    s = session(tmp_path / "even", "a = occ.addRectangle(0, 0, 0, 100, 5); c = occ.addRectangle(0, 5, 0, 100, 5); "
                                     "occ.fragment([(2, a)], [(2, c)])", 2.5, 1.0)
    X = s._mesh_for().nodes
    on = np.sort(X[np.abs(X[:, 1] - 5) < 1e-9, 0])
    s.run("set_frame", nodes=[{"name": "R", "xyz": [0, 5, 0]}, {"name": "T", "xyz": [float(on[-2]), 5, 0]}],
          sections=[{"name": "Bar", "material": "Steel", "shape": "rect", "dims": {"b": 4, "h": 8}}],
          members=[{"name": "Stiffener", "start": "R", "end": "T", "section": "Bar"}])
    with pytest.raises(DiscretizationError, match="even number"):                  # ends at a mid-side node
        solve(s)
    s = session(tmp_path / "noframe", "occ.addRectangle(0, 0, 0, 50, 10)", 5.0, 2.0)
    with pytest.raises(DiscretizationError, match="frame feature"):
        solve(s)
    s = extension(tmp_path / "off", {"name": "S", "material": "Steel", "shape": "i", "dims": {"h": 20, "b": 10, "tw": 1,
                                                                                             "tf": 1}})
    s.run("add_analysis", name="Off", type="shell_static", solver="calculix")              # without the setting beams the frame stays out
    s.run("add_support", analysis="Off", kind="shell_support", selection="Root", type="fixed")
    s.run("add_load", analysis="Off", case="G", kind="shell_acceleration")
    s.run("solve", analysis="Off")
    assert "beams" not in s.results("Off").info
    s.run("add_load", analysis="Off", case="F", kind="node_load", node="T", force=[0, 0, -1])
    with pytest.raises(DiscretizationError, match="setting beams 1"):
        s.run("solve", analysis="Off")
    s = extension(tmp_path / "node")
    s.run("add_analysis", name="A", type="shell_static", solver="calculix", beams=1)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_load", analysis="A", case="F", kind="node_load", node="Nowhere", force=[0, 0, -1])
    with pytest.raises(DiscretizationError, match="not a node of a member"):
        s.run("solve", analysis="A")


def _close(a, b, scale, tol):
    return np.abs(np.asarray(a, float) - np.asarray(b, float)).max() / scale < tol


@needs_ccx
def test_section_forces_of_a_beam(tmp_path):
    """Section forces from the stresses at the integration points of the expanded elements (`_beams.section_forces`):
    the tube from the strip node as a cantilever. Tip force: Vz = F, My = F (L - s); own weight along the axis:
    N = rho A a (L - s); a tip torque and a tip moment about y: T and My constant. At every inner node the end of one
    element equals the start of the next (no load there)."""
    D, t, Lb, F = 12.0, 1.5, 50.0, 5.0
    s = extension(tmp_path)
    s.run("add_analysis", name="A", type="shell_static", solver="calculix", beams=1)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_load", analysis="A", case="Z", kind="node_load", node="T", force=[0, 0, -F])
    s.run("add_load", analysis="A", case="X", kind="shell_acceleration", a=[1.0e6, 0, 0])
    s.run("add_load", analysis="A", case="T", kind="node_load", node="T", moment=[1000.0, 0, 0])
    s.run("add_load", analysis="A", case="M", kind="node_load", node="T", moment=[0, 700.0, 0])
    s.run("solve", analysis="A")
    r = s.results("A")
    A = math.pi / 4 * (D ** 2 - (D - 2 * t) ** 2)
    bf = {c: r.beam_forces[c]["Arm"] for c in r.case_names}
    x = np.array(bf["Z"]["s"])
    assert len(x) == 20 and x[0] == 0 and abs(x[-1] - Lb) < 1e-9
    zero = ("N", "Vy", "T", "Mz")
    assert _close(bf["Z"]["Vz"], -F, F, 1e-5) and _close(bf["Z"]["My"], F * (Lb - x), F * Lb, 1e-5)   # measured 3e-7, 2e-7
    assert all(_close(bf["Z"][c], 0, F * Lb, 1e-6) for c in zero)
    N = RHO * A * 1.0e6 * (Lb - x)                                                     # tension: the beam hangs on the joint
    assert _close(bf["X"]["N"], N, N.max(), 1e-5)
    assert _close(bf["T"]["T"], 1000.0, 1000.0, 1e-5) and _close(bf["M"]["My"], 700.0, 700.0, 1e-5)
    for c in ("Z", "X", "T", "M"):
        v = np.array([bf[c][k] for k in ("N", "Vy", "Vz", "T", "My", "Mz")]).reshape(6, -1, 2)
        assert np.abs(v[:, 1:, 0] - v[:, :-1, 1]).max() < 1e-5 * (F * Lb)              # end of e = start of e + 1
    summ = r.summary()["info"]["beam_forces"]["Z"]["Arm"]
    assert abs(summ["start"]["My"] - F * Lb) < 1e-3 and abs(summ["max_abs"]["Vz"] - F) < 1e-4
    r2 = type(r).load(_saved(r, tmp_path))                                             # kept with the result
    assert r2.beam_forces["Z"]["Arm"]["My"] == bf["Z"]["My"]


def _saved(r, tmp_path):
    p = tmp_path / "r.npz"
    r.save(p)
    return p


@needs_ccx
def test_moment_on_an_inclined_beam(tmp_path):
    """A moment on a free beam node of a member that is not along a global axis: CalculiX takes it about the axes of the
    section only (mean rotation of the expanded section), so FEAB gives it in the member axes (*TRANSFORM): the section
    forces are the moment in the member axes, the reaction is the moment. The member lies in the plane of the strip: the
    joint carries rotations about in-plane axes (a beam on one shell node turns freely about the shell normal)."""
    s = session(tmp_path, "occ.addRectangle(0, 0, 0, 50, 10)", 2.5, 2.0)
    s.run("set_frame", nodes=[{"name": "J", "xyz": [50, 5, 0]}, {"name": "T", "xyz": [85, 40, 0]}],
          sections=[{"name": "S", "material": "Steel", "shape": "tube", "dims": {"D": 12.0, "t": 1.5}}],
          members=[{"name": "Arm", "start": "J", "end": "T", "section": "S", "segments": 8}])
    s.run("add_analysis", name="A", type="shell_static", solver="calculix", beams=1)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_load", analysis="A", case="M", kind="node_load", node="T", moment=[1000.0, 0, 0])
    s.run("solve", analysis="A")
    r = s.results("A")
    assert r.info["deck"]["transformed_nodes"] == 1
    bf = r.beam_forces["M"]["Arm"]
    ex, ey = np.array([1.0, 1.0, 0]) / math.sqrt(2), np.array([-1.0, 1.0, 0]) / math.sqrt(2)      # member x, y (z up)
    assert _close(bf["T"], 1000.0 * ex[0], 1000.0, 1e-4) and _close(bf["My"], 1000.0 * ey[0], 1000.0, 1e-4)   # measured 1.5e-5
    assert _close(bf["Mz"], 0.0, 1000.0, 1e-4) and _close(bf["Vz"], 0.0, 1000.0 / 50, 1e-4)   # force scale M / L
    assert np.allclose(r.reactions["M"]["Root"][3:], [-1000.0, 0, 0], atol=0.05)
    assert max(r.equilibrium.values()) < 1e-6


@needs_ccx
def test_beam_on_one_shell_node_is_a_hinge_about_the_normal(tmp_path):
    """The expanded shell gives a knot no stiffness about the shell normal (its three nodes lie on the normal): a moment
    about the normal on a beam from one shell node is a mechanism, stopped by the equilibrium check with the reason."""
    from feab.post import EquilibriumError
    s = extension(tmp_path)
    s.run("add_analysis", name="A", type="shell_static", solver="calculix", beams=1)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_load", analysis="A", case="M", kind="node_load", node="T", moment=[0, 0, 300.0])
    with pytest.raises(EquilibriumError, match="about the shell normal"):
        s.run("solve", analysis="A")


@needs_ccx
@pytest.mark.parametrize("sec", [{"shape": "rect", "dims": {"b": 4.0, "h": 8.0}},
                                 {"shape": "rhs", "dims": {"h": 12.0, "b": 8.0, "t": 1.0}}])
def test_section_forces_of_rect_and_box(tmp_path, sec):
    """The integration schemes of RECT (gauss3d13) and BOX (beamintscheme): a tip force in y and z of the arm."""
    F, Lb = 5.0, 50.0
    s = extension(tmp_path, {"name": "S", "material": "Steel", **sec})
    s.run("add_analysis", name="A", type="shell_static", solver="calculix", beams=1)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_load", analysis="A", case="F", kind="node_load", node="T", force=[2 * F, 0, -F])
    s.run("solve", analysis="A")
    bf = s.results("A").beam_forces["F"]["Arm"]
    x = np.array(bf["s"])
    assert _close(bf["N"], 2 * F, F, 1e-5) and _close(bf["Vz"], -F, F, 1e-5) and _close(bf["My"], F * (Lb - x), F * Lb, 1e-5)
    assert _close(bf["Vy"], 0, F, 1e-5) and _close(bf["T"], 0, F * Lb, 1e-5) and _close(bf["Mz"], 0, F * Lb, 1e-5)


@needs_ccx
def test_truss_member(tmp_path):
    """A truss member (SPRINGA) from the strip node J to T, T held across the bar: an axial tip force stretches it by
    F L / (E A) beyond J, N = F; under gravity the weight of strip and bar goes to the root and to T, half of the bar to
    each end; modal: the bar mass (MASS elements) is in the total mass of CalculiX."""
    D, t, Lb, F = 12.0, 1.5, 50.0, 100.0
    s = extension(tmp_path, member={"kind": "truss", "segments": 0})
    for name, typ in (("A", "shell_static"), ("M", "shell_modal")):
        s.run("add_analysis", name=name, type=typ, beams=1, **({"modes": 3} if typ == "shell_modal" else {}))
        s.run("add_support", analysis=name, kind="shell_support", selection="Root", type="fixed")
        s.run("add_support", analysis=name, kind="frame_support", node="T", fixed=["uy", "uz"])
    s.run("add_load", analysis="A", case="F", kind="node_load", node="T", force=[F, 0, 0])
    s.run("add_load", analysis="A", case="G", kind="shell_acceleration")
    s.run("solve", analysis="A")
    r = s.results("A")
    A = math.pi / 4 * (D ** 2 - (D - 2 * t) ** 2)
    bm = r.info["beams"]
    J, T = bm["joints"]["J"], bm["joints"]["T"]
    assert bm["members"][0]["element"] == "SPRINGA" and bm["trusses"] == 1 and bm["elements"] == 0
    assert abs((r.U[T, 0, 0] - r.U[J, 0, 0]) / (F * Lb / (E * A)) - 1) < 1e-6
    assert r.beam_forces["F"]["Arm"]["N"] == pytest.approx([F, F], rel=1e-6)
    weight = RHO * 9810 * (50 * 10 * 2.0 + A * Lb)
    Rz = r.reactions["G"]["Root"][2] + r.reactions["G"]["frame node T"][2]
    # 7e-6: CalculiX reports the SPRINGA force on the deformed line (a second-order force at T)
    assert abs(Rz / weight - 1) < 1e-4 and abs(r.reactions["G"]["frame node T"][2] / (RHO * 9810 * A * Lb / 2) - 1) < 1e-4
    assert max(r.equilibrium.values()) < 1e-6
    s.run("solve", analysis="M")
    m = s.results("M")
    assert m.info["mass_t"] == pytest.approx(RHO * (50 * 10 * 2.0 + A * Lb), rel=1e-9)


@needs_ccx
def test_released_end_is_a_spherical_hinge(tmp_path):
    """The arm in two members J - M - T with the start of the first one released (T, My, Mz): it hangs on J by a ball,
    T is pinned (and held about the arm axis): simply supported, a force at M gives My = 0 at J, F L / 4 at M."""
    F, Lb = 10.0, 50.0
    s = session(tmp_path, "occ.addRectangle(0, 0, 0, 50, 10)", 2.5, 2.0)
    s.run("set_frame", nodes=[{"name": "J", "xyz": [50, 5, 0]}, {"name": "M", "xyz": [75, 5, 0]},
                              {"name": "T", "xyz": [100, 5, 0]}],
          sections=[{"name": "S", "material": "Steel", "shape": "tube", "dims": {"D": 12.0, "t": 1.5}}],
          members=[{"name": "a", "start": "J", "end": "M", "section": "S", "release_start": ["T", "My", "Mz"]},
                   {"name": "b", "start": "M", "end": "T", "section": "S"}])
    s.run("add_analysis", name="A", type="shell_static", solver="calculix", beams=1)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_support", analysis="A", kind="frame_support", node="T", fixed=["ux", "uy", "uz", "rx"])
    s.run("add_load", analysis="A", case="F", kind="node_load", node="M", force=[0, 0, -F])
    s.run("solve", analysis="A")
    r = s.results("A")
    a, b = r.beam_forces["F"]["a"], r.beam_forces["F"]["b"]
    assert abs(a["My"][0]) < 1e-4 * F * Lb and abs(a["T"][0]) < 1e-4 * F * Lb                   # released: no moment
    assert abs(a["My"][-1] / (-F * Lb / 4) - 1) < 1e-4 and abs(b["My"][-1]) < 1e-4 * F * Lb       # sagging: My < 0
    assert abs(r.reactions["F"]["frame node T"][2] / (F / 2) - 1) < 1e-4
    assert r.info["beams"]["members"][0]["released"] == ["start"] and len(r.info["beams"]["released_ends"]) == 1
    assert max(r.equilibrium.values()) < 1e-6


@needs_ccx
def test_curved_member(tmp_path):
    """A quarter circle of radius 40 in the x-z plane from the strip node J (clamped by a frame support) up to T, a tip
    force: the section forces along the arc = the statics of the tip force (exact for any stiffness), the tip
    displacement = FEAB's own frame (exact Timoshenko chords of 0.5 deg) to 2 % (a tube: the B32R PIPE is exact in
    torsion, RECT and BOX are 15 - 20 % too stiff in torsion, measured)."""
    R, F = 40.0, 5.0
    J, T = np.array([50.0, 5, 0]), np.array([50.0 + R, 5, R])
    C = np.array([50.0 + R, 5, 0])
    thr = (C + R * np.array([-math.cos(math.pi / 4), 0, math.sin(math.pi / 4)])).tolist()
    frame = dict(nodes=[{"name": "J", "xyz": J.tolist()}, {"name": "T", "xyz": T.tolist()}],
                 sections=[{"name": "S", "material": "Steel", "shape": "tube", "dims": {"D": 8.0, "t": 1.0}}],
                 members=[{"name": "Arc", "start": "J", "end": "T", "section": "S", "through": thr}])
    s = session(tmp_path, "occ.addRectangle(0, 0, 0, 50, 10)", 2.5, 2.0)
    s.run("set_frame", **frame, arc_angle=0.5)
    s.run("add_analysis", name="A", type="shell_static", solver="calculix", beams=1)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_support", analysis="A", kind="frame_support", node="J")
    load = [0.0, 2 * F, -F]                     # nothing along the tangent at T (a PIPE under an axial point load deforms locally)
    s.run("add_load", analysis="A", case="F", kind="node_load", node="T", force=load)
    s.run("solve", analysis="A")
    r = s.results("A")
    m = r.info["beams"]["members"][0]
    assert m["curved"] and m["elements"] >= 4
    bf = r.beam_forces["F"]["Arc"]
    assert abs(bf["s"][-1] / (math.pi / 2 * R) - 1) < 1e-6
    from feab.analytic.frame import arc
    nrm = arc(J, thr, T)[2]                                          # arc_up 'normal': the section axis z = the arc normal
    Fv = np.asarray(load)
    for k in range(len(bf["s"])):                                    # statics: the forces of the part beyond the cut
        phi = bf["s"][k] / R                                         # angle from J (at the left of the centre) towards T
        P = C + R * np.array([-math.cos(phi), 0, math.sin(phi)])
        x = np.array([math.sin(phi), 0, math.cos(phi)])              # the tangent towards T
        Rm = np.array([x, np.cross(nrm, x), nrm])
        want = np.concatenate([Rm @ Fv, Rm @ np.cross(T - P, Fv)])
        got = np.array([bf[c][k] for c in ("N", "Vy", "Vz", "T", "My", "Mz")])
        assert np.abs(got - want).max() < 1e-4 * F * R, (k, got, want)                    # measured 2e-6
    s2 = Session(workdir=tmp_path / "f", in_process=True)
    s2.run("add_material", name="Steel", E=E, nu=NU, rho=RHO)
    s2.run("set_frame", **frame, arc_angle=0.5)
    s2.run("add_analysis", name="S", type="frame_static")
    s2.run("add_support", analysis="S", kind="frame_support", node="J")
    s2.run("add_load", analysis="S", case="F", kind="node_load", node="T", force=load)
    s2.run("solve", analysis="S")
    ref = s2.results("S").node("T")[:3]
    got = r.U[r.info["beams"]["joints"]["T"], :, 0]
    assert np.linalg.norm(got - ref) / np.linalg.norm(ref) < 0.02, (got, ref)     # measured 1.0 % (PIPE: see the docs)
