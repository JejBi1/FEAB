"""Mixed models (S2 of the satellite plan): solids (tet10 -> C3D10) and shells (tri6 -> S6) in one mesh and one CalculiX
analysis. A vertical plate (the shell part) stands on the top face of a block (the solid part); the mesher fragments them
together, so the plate edge shares the nodes of the block face."""
import subprocess
import sys

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.app.session import Session
from feab.backends import calculix
from feab.discrete import DiscretizationError
from feab.post import EquilibriumError

needs_ccx = pytest.mark.skipif(calculix.find_ccx() is None, reason="CalculiX (ccx) not found: set FEAB_CCX")
E, RHO, T, B, L = 210000.0, 7.85e-9, 2.0, 20.0, 30.0

GEOMETRY = """
import sys, gmsh
gmsh.initialize(["-noenv"], readConfigFiles=False)
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
occ.addBox(0, 0, 0, 20, 20, 10)
r = occ.addRectangle(0, 0, 0, 20, 30)
occ.rotate([(2, r)], 0, 0, 0, 1, 0, 0, 3.141592653589793 / 2)
occ.translate([(2, r)], 0, 10, 10)
occ.synchronize()
gmsh.write(sys.argv[1])
gmsh.finalize()
"""


def model(tmp_path, size=2.5, rigid=True):
    path = tmp_path / "m.step"
    subprocess.run([sys.executable, "-c", GEOMETRY, str(path)], check=True, capture_output=True)
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("set_geometry", kind="step", path=str(path))
    s.run("set_mesh", size=size)
    solid, shell = s.run("mesh")["parts"]
    s.run("add_material", name="Block", E=E * (1000.0 if rigid else 1.0), nu=0.3, rho=RHO)
    s.run("add_material", name="Steel", E=E, nu=0.0, rho=RHO)
    s.run("assign_material", part=solid, material="Block")
    s.run("assign_material", part=shell, material="Steel")
    s.run("set_shell_thickness", part=shell, thickness=T)
    s.run("add_selection", name="Bottom", plane={"point": [0, 0, 0], "normal": [0, 0, 1], "tol": 1e-6})
    s.run("add_selection", name="Top", plane={"point": [0, 0, 40], "normal": [0, 0, 1], "tol": 1e-6})
    return s, solid, shell


def test_mixed_mesh_shares_the_nodes_of_the_joint(tmp_path):
    s, solid, shell = model(tmp_path)
    m = s._mesh_for()
    assert len(m.tets) and m.part_names == [solid, shell]
    plate = np.unique(m.tris[m.tri_parts[:, 0] == 1])
    joint = np.intersect1d(plate, np.unique(m.tets))
    assert len(joint) == 2 * int(round(B / 2.5)) + 1 and np.allclose(m.nodes[joint, 2], 10.0)   # the plate edge on the face
    s.run("add_analysis", name="S", type="static")
    s.run("add_support", analysis="S", kind="fixed", selection="Bottom")
    with pytest.raises(DiscretizationError, match="shell_static / shell_modal"):
        s.run("solve", analysis="S")


@needs_ccx
def test_mixed_static_and_modal(tmp_path):
    s, _, _ = model(tmp_path)
    F = 100.0
    s.run("add_analysis", name="A", type="shell_static", solver="calculix")
    s.run("add_support", analysis="A", kind="shell_support", selection="Bottom", type="fixed")
    s.run("add_load", analysis="A", case="Axial", kind="shell_force", selection="Top", F=[0, 0, F])
    s.run("add_load", analysis="A", case="G", kind="shell_acceleration", a=[0, 0, -9810.0])
    s.run("solve", analysis="A")
    r = s.results("A")
    m = s._mesh_for()
    plate = np.unique(m.tris[m.tri_parts[:, 0] == 1])
    far = plate[m.nodes[plate, 2] > 20.0]
    assert np.abs(r.S[far, 2, 0] / (F / (B * T)) - 1).max() < 5e-3                 # the membrane stress of the plate
    top = plate[np.isclose(m.nodes[plate, 2], 40.0)]
    z0, z1 = (plate[np.isclose(m.nodes[plate, 2], z)] for z in (20.0, 40.0))
    strain = (r.U[z1, 2, 0].mean() - r.U[z0, 2, 0].mean()) / 20.0
    assert strain == pytest.approx(F / (E * B * T), rel=1e-3)                       # away from the joint: F / (E b t)
    assert r.U[top, 2, 0].mean() / (F * L / (E * B * T)) - 1 < 0.08                 # the local compliance of the joint
    assert r.reactions["Axial"]["Bottom"][2] == pytest.approx(-F, rel=1e-6)
    weight = (20 * 20 * 10 + B * L * T) * RHO * 9810.0
    assert r.reactions["G"]["Bottom"][2] == pytest.approx(weight, rel=1e-6)         # solids and shells weigh
    assert max(r.equilibrium.values()) < 1e-6
    mix = r.info["mixed"]
    assert mix["tet10"] == len(m.tets) and mix["solid_mass_t"] == pytest.approx(20 * 20 * 10 * RHO, rel=1e-9)
    s.run("add_analysis", name="M", type="shell_modal", solver="calculix", modes=3)
    s.run("add_support", analysis="M", kind="shell_support", selection="Bottom", type="fixed")
    s.run("solve", analysis="M")
    f = s.results("M").frequencies
    assert f[0] < 1e-3 * f[1] and f[1] > 0                                          # the plate hinges about the joint


@needs_ccx
def test_a_transverse_load_on_the_hinged_joint_is_explained(tmp_path):
    s, _, _ = model(tmp_path, size=5.0)
    s.run("add_analysis", name="A", type="shell_static", solver="calculix")
    s.run("add_support", analysis="A", kind="shell_support", selection="Bottom", type="fixed")
    s.run("add_load", analysis="A", case="Bend", kind="shell_force", selection="Top", F=[0, 1.0, 0])
    with pytest.raises(EquilibriumError, match="hinge"):
        s.run("solve", analysis="A")
