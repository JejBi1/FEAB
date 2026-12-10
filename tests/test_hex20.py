"""hex20 / wedge15 meshes (mesh setting element = "hex20"): structured Gmsh meshes solved only by the analyses that run in
CalculiX (static, modal, nonlinear_static: C3D20R / C3D20 and C3D15).

Checked: the node orders against CalculiX (every mid-side node halfway between the corners CalculiX pairs it with, faces
outward, volume and surface area exact), patch tests of a distorted 2 x 2 x 2 hex20 block and of a wedge15 prism under
uniaxial pressure (the linear displacement field and the uniform stress exactly), a cantilever box hex20 vs tet10 vs
Timoshenko beam theory, a triangular prism of wedges vs tet10, the first natural frequency of the box (hex20 vs tet10 vs
Euler-Bernoulli), and the refusals: own-kernel analyses, tet10 post-processing, a volume that cannot be structured.
The geometry with wedges and the cylinder are written as STEP by Gmsh. The ccx tests are skipped when ccx is not found."""
import subprocess
import sys

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.analyses import static
from feab.app.session import CommandError, Session
from feab.backends import calculix
from feab.discrete import DiscretizationError, build
from feab.kernel import elements, integrate
from feab.mesh import MeshError
from feab.mesh.worker import HEX_FACES, WEDGE_FACES
from feab.model import dump

needs_ccx = pytest.mark.skipif(calculix.find_ccx() is None, reason="CalculiX (ccx) not found: set FEAB_CCX")
E, NU, RHO = 210000.0, 0.3, 7.85e-9
HEX_EDGES = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]    # C3D20 8..19

STEP_SCRIPT = """
import sys, math, gmsh
gmsh.initialize(["-noenv"], readConfigFiles=False)
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
kind, a, L = sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
if kind == "cylinder":
    occ.addCylinder(0, 0, 0, L, 0, 0, a)
else:
    p = [occ.addPoint(0, *x) for x in [(0, 0), (a, 0), (0, a)]]
    s = occ.addPlaneSurface([occ.addCurveLoop([occ.addLine(p[i], p[(i + 1) % 3]) for i in range(3)])])
    occ.extrude([(2, s)], L, 0, 0)
    if kind == "mixed":                       # a box beside the prism: hex20 and wedge15 share a quad face
        occ.addBox(0, -a, 0, L, a, a)
        occ.fragment([(3, 1)], [(3, 2)])
occ.synchronize()
gmsh.write(sys.argv[1])
gmsh.finalize()
"""


def step(path, kind, a, L):
    """A STEP file written by Gmsh: 'prism' = the right triangle (legs a in y and z) extruded L along x, 'mixed' = the prism
    and a box beside it, 'cylinder' = radius a, length L along x."""
    subprocess.run([sys.executable, "-c", STEP_SCRIPT, str(path), kind, repr(a), repr(L)], check=True, capture_output=True)
    return path


def session(tmp_path, geometry, size, element="hex20", **mesh):
    s = Session(workdir=tmp_path / f"w_{element}", in_process=True)
    if isinstance(geometry, list):
        s.run("set_geometry", kind="boxes", boxes=geometry)
    else:
        s.run("set_geometry", kind="step", path=str(geometry))
    s.run("set_mesh", element=element, size=size, **mesh)
    s.run("add_material", name="Steel", E=E, nu=NU, rho=RHO)
    return s


def plane(s, name, axis, value):
    n = [0.0, 0.0, 0.0]
    n[axis] = 1.0
    p = [0.0, 0.0, 0.0]
    p[axis] = value
    s.run("add_selection", name=name, plane={"point": p, "normal": n})


def cantilever(s, L, F, kind="static", **settings):
    plane(s, "root", 0, 0.0)
    plane(s, "tip", 0, L)
    s.run("add_analysis", name="A", type=kind, **settings)
    s.run("add_support", analysis="A", kind="fixed", selection="root")
    if F is not None:
        s.run("add_load", analysis="A", case="tip", kind="force", selection="tip", F=F)


# ------------------------------------------------------------------------------------------------ without ccx
def test_shape_functions_of_the_serendipity_elements():
    for N, XI in ((elements.serendipity_N(elements.HEX20_XI, elements.HEX20_XI), None),
                  (elements.serendipity_N(elements.QUAD8_XI, elements.QUAD8_XI), None)):
        assert np.allclose(N, np.eye(len(N)), atol=1e-14)                  # 1 at its own node, 0 at the others
    W = np.array([[0, 0, -1], [1, 0, -1], [0, 1, -1], [0, 0, 1], [1, 0, 1], [0, 1, 1]], float)
    X = np.vstack([W, [(W[a] + W[b]) / 2 for a, b in elements.WEDGE15_EDGES]])
    assert np.allclose(elements.wedge15_N(X), np.eye(15), atol=1e-14)
    for N, dN in ((elements.HEX_N20, elements.HEX_DN20), (elements.WEDGE_N15, elements.WEDGE_DN15), (elements.QUAD_N8, elements.QUAD_DN8)):
        assert np.allclose(N.sum(axis=1), 1.0) and np.allclose(dN.sum(axis=2), 0.0, atol=1e-13)
    assert elements.HEX_W27.sum() == pytest.approx(8.0) and elements.WEDGE_W18.sum() == pytest.approx(1.0)


def test_node_orders_faces_and_measures_of_a_mixed_hex_wedge_mesh(tmp_path):
    a, L = 20.0, 60.0
    s = session(tmp_path, step(tmp_path / "m.step", "mixed", a, L), 5.0)
    out = s.run("mesh")
    m = s.mesh_object()
    assert m.is_hex and out["element"] == "hex20" and out["hex20"] > 0 and out["wedge15"] > 0
    assert not len(m.tets) and not len(m.tris) and len(m.part_names) == 2
    x = m.nodes
    hexes, wedges = m.cells[m.cells[:, 15] >= 0], m.cells[m.cells[:, 15] < 0]
    for k, (i, j) in enumerate(HEX_EDGES):                                # straight edges: mid-side = mean of its corners
        assert np.allclose(x[hexes[:, 8 + k]], 0.5 * (x[hexes[:, i]] + x[hexes[:, j]]), atol=1e-9)
    for k, (i, j) in enumerate(elements.WEDGE15_EDGES):
        assert np.allclose(x[wedges[:, 6 + k]], 0.5 * (x[wedges[:, i]] + x[wedges[:, j]]), atol=1e-9)
    assert (wedges[:, 15:] == -1).all()
    vol = integrate.cell_volumes(x, m.cells)
    assert (vol > 0).all()                                                # positive Jacobian: the CalculiX corner order
    assert vol.sum() == pytest.approx(L * a * a * 1.5, rel=1e-12)
    faces, _, parts = m.surface
    outer = faces[parts[:, 1] < 0]
    area = 2 * (a * L + a * a) + 2 * a * L + np.hypot(a, a) * L + a * a     # the box without the shared face, the prism
    assert integrate.face_area(x, outer) == pytest.approx(area, rel=1e-12)
    _, av = integrate.face_geometry(x, outer)                            # outward: the area vectors sum to zero (closed)
    assert np.abs(av.sum(axis=(0, 1))).max() < 1e-9 * area
    assert ((parts[:, 1] >= 0).sum() > 0) and len(HEX_FACES) == 6 and len(WEDGE_FACES) == 5
    # the force on a face is spread with the consistent loads of quad8 / tri6: the resultant is the force
    s.run("add_selection", name="end", plane={"point": [L, 0, 0], "normal": [1, 0, 0]})
    s.run("add_selection", name="start", plane={"point": [0, 0, 0], "normal": [1, 0, 0]})
    s.run("add_analysis", name="A", type="static")
    s.run("add_support", analysis="A", kind="fixed", selection="start")
    s.run("add_load", analysis="A", case="c", kind="force", selection="end", F=[100.0, -30.0, 7.0])
    s.run("add_load", analysis="A", case="g", kind="acceleration", a=[0.0, 0.0, -9810.0])
    dm = build(s.project, m, s.project.analysis("A"))
    assert dm.info["element"] == "C3D20R" and dm.info["volume"] == pytest.approx(L * a * a * 1.5, rel=1e-12)
    assert np.allclose(dm.F[:, 0].reshape(-1, 3).sum(axis=0), [100.0, -30.0, 7.0])
    assert dm.F[:, 1].reshape(-1, 3).sum(axis=0)[2] == pytest.approx(-9810.0 * RHO * L * a * a * 1.5, rel=1e-12)
    held = np.nonzero(dm.fixed.reshape(-1, 3).all(axis=1))[0]
    assert np.allclose(x[held, 0], 0.0) and len(held) > 0


def test_a_volume_that_cannot_be_structured_names_itself(tmp_path):
    s = session(tmp_path, step(tmp_path / "c.step", "cylinder", 10.0, 40.0), 4.0)
    with pytest.raises(MeshError) as e:
        s.run("mesh")
    msg = str(e.value)
    assert "volume 1 (part" in msg and "6 four-sided faces" in msg and "element tet10" in msg
    s = session(tmp_path, [[0, 0, 0, 10, 10, 10]], 5.0, spheres=[{"center": [0, 0, 0], "radius": 2.0, "size": 1.0}])
    with pytest.raises(MeshError, match="hex20 mesh is structured: refinement spheres"):
        s.run("mesh")


def test_own_kernel_analyses_and_tet10_post_processing_refuse_a_hex_mesh(tmp_path):
    s = session(tmp_path, [[0, 0, 0, 40, 10, 10]], 5.0)
    cantilever(s, 40.0, [0, 0, -10.0])
    for kind in ("heat", "topology", "transient"):
        s.run("add_analysis", name=kind, type=kind, **({"end_time": 0.01, "dt": 0.001} if kind == "transient" else {}))
        with pytest.raises(CommandError, match=rf"analysis '{kind}' \({kind}\) needs a tet10 mesh"):
            s.run("solve", analysis=kind)
    for cmd, kw in (("error_estimate", {}), ("adapt_mesh", {}), ("refine_hot_spots", {}), ("assess_welds", {}),
                    ("path_results", {"start": [1, 1, 1], "end": [5, 5, 5]}), ("section_force", {"point": [20, 5, 5]}),
                    ("cross_check", {}), ("convergence", {})):
        with pytest.raises(CommandError, match=rf"{cmd}: analysis 'A' is on the hex20 mesh 'default'; {cmd} needs a tet10 mesh"):
            s.run(cmd, analysis="A", **kw)
    m = s.mesh_object()
    with pytest.raises(MeshError, match="needs a tet10 mesh"):
        m.require_tet10("the ZZ estimate")
    with pytest.raises(DiscretizationError, match=r"analysis 'heat' \(heat\) needs a tet10 mesh"):
        build(s.project, m, s.project.analysis("heat"), "thermal")
    s.run("add_analysis", name="N", type="nonlinear_static")            # a CalculiX type, but contacts are tet10 faces
    s.run("add_support", analysis="N", kind="fixed", selection="root")
    s.run("add_support", analysis="N", kind="compression_only_support", selection="tip")
    with pytest.raises(DiscretizationError, match=r"analysis 'N' \(nonlinear_static\): a contact .* needs a tet10 mesh"):
        build(s.project, m, s.project.analysis("N"))
    s.run("add_connection", analysis="A", kind="tied", slave="tip", master="root")
    with pytest.raises(DiscretizationError, match=r"analysis 'A' \(static\): a connection .* needs a tet10 mesh"):
        build(s.project, m, s.project.analysis("A"))


def test_the_project_file_keeps_a_tet10_mesh_as_before(tmp_path):
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
    key = s._mesh_key()
    s.run("set_mesh", element="tet10")
    assert s._mesh_key() == key                                          # the default element changes no mesh key
    s.run("set_mesh", element="hex20", hex_full_integration=True)
    key_hex = s._mesh_key()
    s.run("set_mesh", hex_full_integration=False)
    assert s._mesh_key() == key_hex != key                               # the integration is the deck's, not the mesh's
    p = tmp_path / "p.json"
    s.run("save", path=str(p))
    assert '"element": "hex20"' in p.read_text(encoding="utf-8")
    s.run("set_mesh", element="tet10")
    s.run("save", path=str(p))
    assert '"element"' not in p.read_text(encoding="utf-8")
    assert dump(s.project.mesh)["element"] == "tet10"


# ------------------------------------------------------------------------------------------------ with ccx
def _uniaxial(s, L, p):
    """Symmetry supports on x = 0, y = 0, z = 0 and the pressure p on x = L: sigma_xx = -p, u = (-p x, nu p y, nu p z) / E."""
    for i, nm in enumerate("xyz"):
        plane(s, f"sym{nm}", i, 0.0)
    plane(s, "end", 0, L)
    s.run("add_analysis", name="A", type="static")
    for nm in "xyz":
        s.run("add_support", analysis="A", kind="displacement", selection=f"sym{nm}", **{f"u{nm}": 0.0})
    s.run("add_load", analysis="A", case="p", kind="pressure", selection="end", value=p)


def _check_uniaxial(res, x, p):
    U = np.column_stack([-p * x[:, 0], NU * p * x[:, 1], NU * p * x[:, 2]]) / E
    assert np.abs(res.U[:, :, 0] - U).max() < 1e-6 * np.abs(U).max()
    S = np.zeros(6)
    S[0] = -p
    assert np.abs(res.S[:, :, 0] - S).max() < 1e-4 * p          # the .frd stresses of ccx: measured 4e-5 (hex20), 1e-6 (wedge15)


@needs_ccx
def test_patch_test_of_a_distorted_hex20_block(tmp_path):
    """2 x 2 x 2 elements of a 10 mm cube with the middle node moved off the grid (the edges stay straight): every element
    is a general hexahedron, the uniaxial state is still exact. A wrong mid-side order would break it."""
    s = session(tmp_path, [[0, 0, 0, 10, 10, 10]], 5.0)
    _uniaxial(s, 10.0, 50.0)
    m = s.mesh_object()
    assert len(m.cells) == 8
    x = m.nodes
    c = int(np.argmin(np.linalg.norm(x - 5.0, axis=1)))
    x[c] += [1.3, -0.9, 0.7]
    for k, (i, j) in enumerate(HEX_EDGES):                                # the mid-side nodes of the moved corner follow
        at = (m.cells[:, i] == c) | (m.cells[:, j] == c)
        x[m.cells[at, 8 + k]] = 0.5 * (x[m.cells[at, i]] + x[m.cells[at, j]])
    dm = build(s.project, m, s.project.analysis("A"))
    res = static.solve(dm, threads=1)
    assert res.info["backend"] == "calculix" and res.info["element"] == "C3D20R"
    _check_uniaxial(res, x, 50.0)


@needs_ccx
def test_patch_test_of_wedge15_prism(tmp_path):
    """A triangular prism of wedges (tri6 ends, quad8 sides): uniaxial pressure on the triangle at x = L."""
    s = session(tmp_path, step(tmp_path / "p.step", "prism", 10.0, 20.0), 5.0)
    _uniaxial(s, 20.0, 40.0)
    s.run("solve", analysis="A")
    m = s.mesh_object()
    assert (m.cells[:, 15] < 0).all()
    _check_uniaxial(s.results("A"), m.nodes, 40.0)


@needs_ccx
def test_cantilever_box_hex20_vs_tet10_vs_beam_theory(tmp_path):
    L, b, h, F = 200.0, 20.0, 20.0, -1000.0
    I, G = b * h ** 3 / 12, E / (2 * (1 + NU))
    beam = F * L ** 3 / (3 * E * I) + F * L / (5 / 6 * G * b * h)              # Timoshenko, k = 5/6
    tip = {}
    for element, full in (("hex20", False), ("hex20", True), ("tet10", False)):
        s = session(tmp_path / f"{element}{full}", [[0, 0, 0, L, b, h]], 5.0, element, **({"hex_full_integration": True} if full else {}))
        cantilever(s, L, [0, 0, F])
        s.run("solve", analysis="A")
        r, m = s.results("A"), s.mesh_object()
        end = np.isclose(m.nodes[:, 0], L)
        tip[(element, full)] = float(r.U[end, 2, 0].mean())
        assert r.equilibrium["tip"] < 1e-6
        assert r.reactions["tip"]["root"][2] == pytest.approx(-F, rel=1e-5)
        if element == "hex20":
            assert r.info["backend"] == "calculix" and r.info["element"] == ("C3D20" if full else "C3D20R")
    hr, hf, t = tip[("hex20", False)], tip[("hex20", True)], tip[("tet10", False)]
    assert hr == pytest.approx(t, rel=2e-3) and hf == pytest.approx(t, rel=2e-3)        # measured 1e-4, 2e-4
    assert hr == pytest.approx(beam, rel=2e-2) and t == pytest.approx(beam, rel=2e-2)   # measured 0.8 % (end restraint)


@needs_ccx
def test_prism_of_wedges_vs_tet10(tmp_path):
    a, L, F = 30.0, 200.0, -500.0
    path = step(tmp_path / "p.step", "prism", a, L)
    u = {}
    for element in ("hex20", "tet10"):
        s = session(tmp_path / element, path, 5.0, element)
        cantilever(s, L, [0, F, 0])
        plane(s, "top", 2, 0.0)
        s.run("add_load", analysis="A", case="tip", kind="pressure", selection="top", value=0.05)
        s.run("add_load", analysis="A", case="tip", kind="acceleration", a=[0.0, 0.0, -98100.0])
        s.run("solve", analysis="A")
        m = s.mesh_object()
        corner = int(np.argmin(np.linalg.norm(m.nodes - [L, 0, 0], axis=1)))   # a geometry point: a node of both meshes
        u[element] = s.results("A").U[corner, :, 0]
    assert np.abs(u["hex20"] - u["tet10"]).max() < 5e-3 * np.abs(u["tet10"]).max()        # measured 1.7e-4


@needs_ccx
def test_first_frequency_of_the_box_hex20_vs_tet10(tmp_path):
    L, b, h = 200.0, 20.0, 20.0
    I, A = b * h ** 3 / 12, b * h
    f_eb = 1.875104 ** 2 / (2 * np.pi * L ** 2) * np.sqrt(E * I / (RHO * A))    # Euler-Bernoulli, no shear: above the FE
    f = {}
    for element in ("hex20", "tet10"):
        s = session(tmp_path / element, [[0, 0, 0, L, b, h]], 5.0, element)
        cantilever(s, L, None, "modal", modes=4)
        s.run("solve", analysis="A")
        r = s.results("A")
        f[element] = r.frequencies
        assert r.effective_mass[:, 1:3].sum(axis=0) == pytest.approx(r.total_mass[1:3], rel=0.4)   # 2 bending modes y, z
    assert f["hex20"][:4] == pytest.approx(f["tet10"][:4], rel=2e-3)            # measured 1e-4
    assert f["hex20"][0] == pytest.approx(f_eb, rel=3e-2) and f["hex20"][0] < f_eb


def test_probe_point_interpolates_in_hex20_and_wedge15(tmp_path):
    """`probe_point` locates a point in the hex20 / wedge15 cell that holds it (the C3D20 / C3D15 shape functions): a
    quadratic field is exact in both (straight cells), not the value of the nearest node."""
    from feab.app.results_api import locate_point
    from feab.app import CommandError
    a, L = 20.0, 60.0
    s = session(tmp_path, step(tmp_path / "m.step", "mixed", a, L), 5.0)
    s.run("mesh")
    m = s.mesh_object()
    f = lambda p: p[..., 0] ** 2 - 3 * p[..., 1] * p[..., 2] + 2 * p[..., 0] * p[..., 1] + p[..., 2] - 4   # noqa: E731
    for p, kind in (([31.3, -7.7, 12.9], "hex20"), ([17.1, 4.4, 6.3], "wedge15"), ([L, -a, a], "hex20")):
        nodes, w, meta = locate_point(m, p)
        assert meta["element_type"] == kind and meta["inside"] and len(nodes) == (20 if kind == "hex20" else 15)
        assert np.allclose(w @ m.nodes[nodes], p, atol=1e-9)
        assert float(w @ f(m.nodes[nodes])) == pytest.approx(float(f(np.array(p))), rel=1e-10, abs=1e-9)
    with pytest.raises(CommandError, match="outside the mesh"):
        locate_point(m, [30.0, 15.0, 15.0])                    # beyond the hypotenuse of the prism
