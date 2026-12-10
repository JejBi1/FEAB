"""2D sections (twod_static, twod_modal; CalculiX CAX6 / CPS6 / CPE6) against closed forms (Timoshenko & Goodier,
Theory of Elasticity): the Lame thick cylinder under internal pressure (axisymmetric with ends held axially = plane
strain, and plane strain on a quarter ring), the thick sphere (axisymmetric quarter), the plate with a central hole in
tension (plane stress, finite-width K_t of Pilkey chart 4.1: `kt_plate_hole` below), the rotating thin disc (axisymmetric),
the held ring under a uniform temperature change, the weight under gravity, the axial natural frequency of a rod, and
the refusals. The geometry is written as STEP by Gmsh (planar faces in the x-y plane). The ccx tests are skipped when
ccx is not found."""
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
E, NU, RHO, ALPHA = 210000.0, 0.3, 7.85e-9, 1.2e-5

STEP_SCRIPT = """
import sys, gmsh
gmsh.initialize(["-noenv"], readConfigFiles=False)
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
exec(sys.argv[2])
occ.synchronize()
gmsh.write(sys.argv[1])
gmsh.finalize()
"""
QUARTER_RING = ("q, _ = occ.intersect([(2, occ.addDisk(0, 0, 0, {b}, {b}))], [(2, occ.addRectangle(0, 0, 0, {b}, {b}))]); "
                "occ.cut(q, [(2, occ.addDisk(0, 0, 0, {a}, {a}))])")



def kt_plate_hole(d: float, H: float) -> float:
    """Reference: finite-width plate, central circular hole, tension, net-section basis (Pilkey chart 4.1 fit)."""
    x = d / H
    return 3.0 - 3.140 * x + 3.667 * x ** 2 - 1.527 * x ** 3

def session(tmp_path, code, size, nu=NU, spheres=()):
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "g.step"
    subprocess.run([sys.executable, "-c", STEP_SCRIPT, str(path), code], check=True)
    s = Session(workdir=tmp_path / "w")
    s.run("set_geometry", kind="step", path=str(path))
    s.run("set_mesh", size=size, spheres=list(spheres))
    s.run("add_material", name="Steel", E=E, nu=nu, rho=RHO, alpha=ALPHA)
    return s


def plane(s, name, axis, value):
    n, p = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
    n[axis], p[axis] = 1.0, value
    s.run("add_selection", name=name, plane={"point": p, "normal": n, "tol": 1e-6})


def arc(s, name, a):
    """The inner arc r = a of a quarter ring: the box (0, 0) - (a, a) holds no other boundary edge."""
    s.run("add_selection", name=name, box={"lo": [-1e-6, -1e-6, -1.0], "hi": [a + 1e-6, a + 1e-6, 1.0]})


def at_r(s, r, x):
    """Nodes at the distance r from the origin (or at x = r with ax 'x')."""
    X = s._mesh_for().nodes
    d = np.abs(X[:, 0] - r) if x else np.abs(np.hypot(X[:, 0], X[:, 1]) - r)
    return np.nonzero(d < 1e-6)[0]


def lame(r, a, b, p):
    A = p * a * a / (b * b - a * a)
    return A * (1 - b * b / r ** 2), A * (1 + b * b / r ** 2), (1 + NU) / E * A * ((1 - 2 * NU) * r + b * b / r)


@needs_ccx
def test_lame_cylinder_axisymmetric_and_plane_strain(tmp_path):
    a, b, h, p = 10.0, 20.0, 5.0, 10.0
    s = session(tmp_path / "ax", f"occ.addRectangle({a}, 0, 0, {b - a}, {h})", 0.5)
    plane(s, "Inner", 0, a)
    plane(s, "Bottom", 1, 0.0)
    plane(s, "Top", 1, h)
    s.run("add_analysis", name="A", type="twod_static", kind="axisymmetric")
    for nm in ("Bottom", "Top"):
        s.run("add_support", analysis="A", kind="twod_support", selection=nm, type="roller", direction=[0, 1, 0])
    s.run("add_load", analysis="A", case="p", kind="twod_pressure", selection="Inner", value=p)
    s.run("add_load", analysis="A", case="g", kind="twod_acceleration")
    s.run("solve", analysis="A")
    r = s.results("A")
    for rr in (a, 15.0, b):
        n = at_r(s, rr, True)
        sr, st, ur = lame(rr, a, b, p)
        assert abs(r.U[n, 0, 0].mean() / ur - 1) < 2e-4
        assert abs(r.S[n, 2, 0].mean() / st - 1) < 2e-3                    # sigma_theta = szz
        assert abs(r.S[n, 0, 0].mean() - sr) < 2e-3 * p
    assert np.abs(r.S[:, 1, 0] - 2 * NU * p * a * a / (b * b - a * a)).max() < 2e-3 * p   # sigma_z = 2 nu A
    axial = 2 * NU * p * a * a / (b * b - a * a) * math.pi * (b * b - a * a)
    assert abs(r.reactions["p"]["Top"][1] / axial - 1) < 1e-5                # over the whole circumference
    weight = RHO * math.pi * (b * b - a * a) * h * 9810.0
    assert abs(sum(v[1] for v in r.reactions["g"].values()) / weight - 1) < 1e-6
    assert abs(r.info["mass_t"] / (RHO * math.pi * (b * b - a * a) * h) - 1) < 1e-9
    assert max(r.equilibrium.values()) < 1e-6

    s2 = session(tmp_path / "pe", QUARTER_RING.format(a=a, b=b), 0.6)
    plane(s2, "X0", 0, 0.0)
    plane(s2, "Y0", 1, 0.0)
    arc(s2, "Inner", a)
    s2.run("add_analysis", name="A", type="twod_static", kind="plane_strain", thickness=2.0)
    for nm in ("X0", "Y0"):
        s2.run("add_support", analysis="A", kind="twod_support", selection=nm, type="symmetry")
    s2.run("add_load", analysis="A", case="p", kind="twod_pressure", selection="Inner", value=p)
    s2.run("solve", analysis="A")
    r2 = s2.results("A")
    for rr in (a, b):
        n = at_r(s2, rr, False)
        sr, st, ur = lame(rr, a, b, p)
        assert abs(np.hypot(r2.U[n, 0, 0], r2.U[n, 1, 0]).mean() / ur - 1) < 2e-4
        c = n[np.abs(s2._mesh_for().nodes[n, 1]) < 1e-6]                     # on the x axis: sigma_yy = sigma_theta
        assert abs(r2.S[c, 1, 0].mean() / st - 1) < 2e-3 and abs(r2.S[c, 0, 0].mean() - sr) < 2e-3 * p
    assert abs(r2.reactions["p"]["Y0"][1] + p * a * 2.0) < 1e-5 * p * a      # the pressure on a quarter: p a t per axis
    assert r2.equilibrium["p"] < 1e-6


@needs_ccx
def test_thick_sphere_axisymmetric(tmp_path):
    a, b, p = 10.0, 20.0, 10.0
    s = session(tmp_path, QUARTER_RING.format(a=a, b=b), 0.4)
    plane(s, "Equator", 1, 0.0)
    arc(s, "Inner", a)
    s.run("add_analysis", name="A", type="twod_static", kind="axisymmetric")
    s.run("add_support", analysis="A", kind="twod_support", selection="Equator", type="symmetry")
    s.run("add_load", analysis="A", case="p", kind="twod_pressure", selection="Inner", value=p)
    s.run("solve", analysis="A")
    r = s.results("A")
    k = p * a ** 3 / (b ** 3 - a ** 3)
    for rr in (a, b):
        n = at_r(s, rr, False)
        n = n[np.abs(s._mesh_for().nodes[n, 1]) < 1e-6]                       # on the equator: szz = sigma_t, sxx = sigma_r
        st, sr = k * (b ** 3 + 2 * rr ** 3) / (2 * rr ** 3), -k * (b ** 3 - rr ** 3) / rr ** 3
        u = rr / E * ((1 - 2 * NU) * k + (1 + NU) * k * b ** 3 / (2 * rr ** 3))
        assert abs(r.U[n, 0, 0].mean() / u - 1) < 2e-4
        assert abs(r.S[n, 2, 0].mean() / st - 1) < 2e-3 and abs(r.S[n, 0, 0].mean() - sr) < 2e-3 * p
    assert abs(r.reactions["p"]["Equator"][1] + p * math.pi * a * a) < 1e-5 * p * math.pi * a * a
    assert r.equilibrium["p"] < 1e-6


@needs_ccx
def test_plate_with_a_hole_plane_stress(tmp_path):
    W, L, rad, t, sig = 40.0, 80.0, 10.0, 2.0, 100.0                          # quarter: half width W, half length L
    s = session(tmp_path, f"occ.cut([(2, occ.addRectangle(0, 0, 0, {W}, {L}))], [(2, occ.addDisk(0, 0, 0, {rad}, {rad}))])",
                2.0, spheres=[{"center": [0, 0, 0], "radius": 14.0, "size": 0.25}])
    plane(s, "X0", 0, 0.0)
    plane(s, "Y0", 1, 0.0)
    plane(s, "Top", 1, L)
    s.run("add_analysis", name="A", type="twod_static", kind="plane_stress", thickness=t)
    for nm in ("X0", "Y0"):
        s.run("add_support", analysis="A", kind="twod_support", selection=nm, type="symmetry")
    s.run("add_load", analysis="A", case="T", kind="twod_force", selection="Top", F=[0, sig * W * t, 0])
    s.run("solve", analysis="A")
    r = s.results("A")
    peak = r.S[at_r(s, rad, False)[np.abs(s._mesh_for().nodes[at_r(s, rad, False), 1]) < 1e-6], 1, 0].mean()
    kt = kt_plate_hole(2 * rad, 2 * W)                                        # net section
    assert abs(peak / (kt * sig * W / (W - rad)) - 1) < 0.02
    assert np.abs(r.S[:, 2, 0]).max() < 0.02 * peak                          # plane stress: szz small (wedge with free faces)
    assert abs(r.reactions["T"]["Y0"][1] + sig * W * t) < 1e-6 * sig * W * t
    assert r.equilibrium["T"] < 1e-6


@needs_ccx
def test_rotating_thin_disc_axisymmetric(tmp_path):
    a, b, h, w = 20.0, 100.0, 1.0, 1000.0                                     # half thickness h, symmetry at y = 0
    s = session(tmp_path, f"occ.addRectangle({a}, 0, 0, {b - a}, {h})", 0.5)
    plane(s, "Mid", 1, 0.0)
    s.run("add_analysis", name="A", type="twod_static", kind="axisymmetric")
    s.run("add_support", analysis="A", kind="twod_support", selection="Mid", type="symmetry")
    s.run("add_load", analysis="A", case="w", kind="twod_rotation", omega=w)
    s.run("solve", analysis="A")
    r = s.results("A")
    c = (3 + NU) / 8 * RHO * w * w
    for rr in (a, 60.0, b):
        n = at_r(s, rr, True)
        st = c * (a * a + b * b + a * a * b * b / rr ** 2 - (1 + 3 * NU) / (3 + NU) * rr ** 2)
        sr = c * (a * a + b * b - a * a * b * b / rr ** 2 - rr ** 2)
        assert abs(r.S[n, 2, 0].mean() / st - 1) < 5e-3                        # plane-stress solution of a thin disc
        assert abs(r.S[n, 0, 0].mean() - sr) < 5e-3 * c * b * b
    assert r.equilibrium["w"] < 1e-6


@needs_ccx
def test_held_ring_under_a_temperature_change(tmp_path):
    a, b, h, dT = 10.0, 20.0, 5.0, 100.0
    s = session(tmp_path, f"occ.addRectangle({a}, 0, 0, {b - a}, {h})", 1.0)
    plane(s, "Bottom", 1, 0.0)
    plane(s, "Top", 1, h)
    plane(s, "Left", 0, a)
    for kind in ("axisymmetric", "plane_strain"):
        s.run("add_analysis", name=kind, type="twod_static", kind=kind)
        for nm in ("Bottom", "Top"):
            s.run("add_support", analysis=kind, kind="twod_support", selection=nm, type="roller", direction=[0, 1, 0])
        s.run("add_load", analysis=kind, case="T", kind="twod_temperature", dT=dT)
    s.run("add_support", analysis="plane_strain", kind="twod_support", selection="Left", type="symmetry")
    for kind in ("axisymmetric", "plane_strain"):
        s.run("solve", analysis=kind)
    r = s.results("axisymmetric")
    assert np.abs(r.S[:, 1, 0] / (-E * ALPHA * dT) - 1).max() < 1e-4             # sigma_z = -E alpha dT
    assert np.abs(r.S[:, [0, 2, 3], 0]).max() < 1e-4 * E * ALPHA * dT
    X = s._mesh_for().nodes
    assert np.abs(r.U[:, 0, 0] / ((1 + NU) * ALPHA * dT * X[:, 0]) - 1).max() < 3e-4   # 2-degree segment: 1.5e-4
    assert abs(r.reactions["T"]["Top"][1] / (-E * ALPHA * dT * math.pi * (b * b - a * a)) - 1) < 1e-5
    assert r.equilibrium["T"] < 1e-6
    q = s.results("plane_strain")                     # the same strip in plane strain: sigma_x = 0, eps_y = eps_z = 0
    assert np.abs(q.S[:, 1:3, 0] / (-E * ALPHA * dT / (1 - NU)) - 1).max() < 1e-4
    assert np.abs(q.S[:, 0, 0]).max() < 1e-4 * E * ALPHA * dT and q.equilibrium["T"] < 1e-6


@needs_ccx
def test_axial_frequency_of_a_rod(tmp_path):
    R, L = 5.0, 100.0
    s = session(tmp_path, f"occ.addRectangle(0, 0, 0, {R}, {L})", 1.0, nu=0.0)
    plane(s, "Base", 1, 0.0)
    s.run("add_analysis", name="M", type="twod_modal", kind="axisymmetric", modes=2)
    s.run("add_support", analysis="M", kind="twod_support", selection="Base", type="roller", direction=[0, 1, 0])
    s.run("solve", analysis="M")
    m = s.results("M")
    c = math.sqrt(E / RHO)
    assert abs(m.frequencies[0] / (c / (4 * L)) - 1) < 1e-3                   # (2n - 1) c / (4 L)
    assert abs(m.frequencies[1] / (3 * c / (4 * L)) - 1) < 2e-3
    mass = RHO * math.pi * R * R * L                                           # the whole body: 8 / pi^2 in mode 1
    assert abs(m.effective_mass[0, 1] / (8 / math.pi ** 2 * mass) - 1) < 2e-3
    s.run("add_analysis", name="F", type="twod_modal", kind="plane_stress", thickness=1.0, modes=2)
    s.run("solve", analysis="F")                                               # a free plate: 3 rigid modes
    f = s.results("F")
    assert f.rigid.sum() == 3 and (f.frequencies[~f.rigid] > 0).sum() >= 2


@needs_ccx
def test_heated_spot_in_a_disc(tmp_path):
    """A disc of radius a heated by dT (parts=[the spot]) inside a cold ring a..b, plane stress, quarter with symmetry.
    Closed form (shrink fit of a free thermal strain eps = alpha dT): interface pressure p = E eps (b^2 - a^2) / (2 b^2),
    u(a) = eps a - (1 - nu) p a / E, u(b) = eps a^2 / b, the spot uniformly at sigma = -p. The section is thin against
    the spot (CalculiX CPS6 is a slab free through its thickness)."""
    a, b, dT = 1.0, 4.0, 100.0
    s = session(tmp_path, f"q, _ = occ.intersect([(2, occ.addDisk(0, 0, 0, {b}, {b}))], [(2, occ.addRectangle(0, 0, 0, {b}, {b}))]); "
                          f"d, _ = occ.intersect([(2, occ.addDisk(0, 0, 0, {a}, {a}))], [(2, occ.addRectangle(0, 0, 0, {a}, {a}))]); "
                          "occ.fragment(q, d)", 0.15)
    parts = sorted(s.run("geometry_preview")["faces"], key=lambda f: f["area"])
    spot = parts[0]["parts"][0]
    plane(s, "X0", 0, 0.0)
    plane(s, "Y0", 1, 0.0)
    s.run("add_analysis", name="A", type="twod_static", kind="plane_stress", thickness=0.01)
    for nm in ("X0", "Y0"):
        s.run("add_support", analysis="A", kind="twod_support", selection=nm, type="symmetry")
    s.run("add_load", analysis="A", case="T", kind="twod_temperature", dT=dT, parts=[spot])
    s.run("solve", analysis="A")
    r = s.results("A")
    X = s._mesh_for().nodes[:, :2]
    R = np.linalg.norm(X, axis=1)
    ur = (r.U[:, :2, 0] * X).sum(axis=1) / np.maximum(R, 1e-12)
    eps = ALPHA * dT
    p = E * eps * (b * b - a * a) / (2 * b * b)
    assert np.abs(ur[np.abs(R - a) < 1e-6] / (eps * a - (1 - NU) * p * a / E) - 1).max() < 6e-3   # 0.43 %
    assert np.abs(ur[np.abs(R - b) < 1e-6] / (eps * a * a / b) - 1).max() < 6e-3
    inner = R < 0.6 * a
    dev = np.abs(r.S[inner][:, :2, 0] / -p - 1)
    assert dev.max() < 1.5e-2 and dev.mean() < 2e-3                          # 0.9 % / 0.07 %
    assert r.info["heated_parts"] == [spot] and r.equilibrium["T"] < 1e-6
    assert (r.dT[R < a - 1e-6, 0] == dT).all() and (r.dT[R > a + 1e-6, 0] == 0).all()
    s.run("add_load", analysis="A", case="T2", kind="twod_temperature", dT=dT)
    with pytest.raises(DiscretizationError, match="same parts"):
        s.run("solve", analysis="A")
    s.run("add_analysis", name="B", type="twod_static", kind="plane_stress", thickness=0.01)
    s.run("add_support", analysis="B", kind="twod_support", selection="X0", type="symmetry")
    s.run("add_load", analysis="B", case="T", kind="twod_temperature", dT=dT, parts=["no such part"])
    with pytest.raises(DiscretizationError, match="unknown part"):
        s.run("solve", analysis="B")


def test_refusals(tmp_path):
    s = session(tmp_path / "box", "occ.addBox(0, 0, 0, 10, 10, 10)", 5.0)
    s.run("add_selection", name="All", parts=s.run("mesh")["parts"])
    s.run("add_analysis", name="A", type="twod_static", kind="plane_stress")
    s.run("add_support", analysis="A", kind="twod_support", selection="All")
    with pytest.raises(DiscretizationError, match="2D analyses need planar surface parts"):
        s.run("solve", analysis="A")
    s = session(tmp_path / "tilted", "occ.addRectangle(0, 0, 0, 10, 10); occ.rotate([(2, 1)], 0, 0, 0, 1, 0, 0, 0.3)", 5.0)
    s.run("add_selection", name="All", parts=s.run("mesh")["parts"])
    s.run("add_analysis", name="A", type="twod_static", kind="plane_stress")
    s.run("add_support", analysis="A", kind="twod_support", selection="All")
    with pytest.raises(DiscretizationError, match="x-y plane"):
        s.run("solve", analysis="A")
    s = session(tmp_path / "flat", "occ.addRectangle(-5, 0, 0, 10, 10)", 5.0)
    s.run("add_selection", name="All", parts=s.run("mesh")["parts"])
    s.run("add_analysis", name="N", type="twod_static")
    s.run("add_support", analysis="N", kind="twod_support", selection="All")
    with pytest.raises(CommandError, match="needs the setting"):
        s.run("solve", analysis="N")
    with pytest.raises(CommandError, match="not one of"):
        s.run("set_settings", analysis="N", kind="3d")
    s.run("set_settings", analysis="N", kind="axisymmetric")
    with pytest.raises(DiscretizationError, match="r >= 0"):
        s.run("solve", analysis="N")
    s.run("add_analysis", name="S", type="twod_static", kind="plane_strain")
    s.run("add_support", analysis="S", kind="fixed", selection="All")
    with pytest.raises(DiscretizationError, match="2D analysis"):
        s.run("solve", analysis="S")
    s.run("add_analysis", name="H", type="shell_static")
    s.run("add_support", analysis="H", kind="twod_support", selection="All")
    with pytest.raises(DiscretizationError, match="shell analysis"):
        s.run("solve", analysis="H")


def test_edge_load_on_one_curved_edge_selected_by_its_curve(tmp_path):
    """A 2D edge load on a curved edge alone (the selection names its geometry curve; the surface mesh keeps its curves):
    a quarter ring under inner pressure against Lame, probed inside an element (tri6 shape functions)."""
    from feab.app import verification as V
    Ri, Ro, p = 50.0, 100.0, 10.0
    s = V._planar(tmp_path / "ring", f"a = occ.addDisk(0, 0, 0, {Ro}, {Ro}); b = occ.addDisk(0, 0, 0, {Ri}, {Ri}); "
                                     f"r, _ = occ.cut([(2, a)], [(2, b)]); "
                                     f"occ.intersect(r, [(2, occ.addRectangle(0, 0, 0, {Ro}, {Ro}))])")
    s.run("set_mesh", size=4.0)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3)
    s.run("mesh")
    inner = V._curves(s, lambda x, y, z: np.abs(np.hypot(x, y) - Ri) < 1e-6)
    assert len(inner) == 1
    s.run("add_selection", name="Inner", edges=inner)
    for nm, ax in (("X0", 0), ("Y0", 1)):
        n = [0.0, 0.0, 0.0]
        n[ax] = 1.0
        s.run("add_selection", name=nm, plane={"point": [0, 0, 0], "normal": n, "tol": 1e-6})
    s.run("add_analysis", name="A", type="twod_static", kind="plane_stress", thickness=1.0)
    s.run("add_support", analysis="A", kind="twod_support", selection="X0", type="symmetry")
    s.run("add_support", analysis="A", kind="twod_support", selection="Y0", type="symmetry")
    s.run("add_load", analysis="A", case="p", kind="twod_pressure", selection="Inner", value=p)
    s.run("solve", analysis="A")
    r = 73.3
    out = s.run("probe_point", analysis="A", point=[r * np.cos(0.6), r * np.sin(0.6), 0.0])
    assert out["located"]["element_type"] == "tri6" and out["located"]["inside"]
    v = out["values"]["p"]
    c = p * Ri ** 2 / (Ro ** 2 - Ri ** 2)
    s_rr, s_tt = c * (1 - Ro ** 2 / r ** 2), c * (1 + Ro ** 2 / r ** 2)
    sxx = s_rr * np.cos(0.6) ** 2 + s_tt * np.sin(0.6) ** 2
    assert v["Sxx [MPa]"] == pytest.approx(sxx, rel=2e-3)
