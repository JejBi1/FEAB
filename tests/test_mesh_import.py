"""Geometry from CAD files other than STEP (IGES) and from mesh files (STL, MSH, BDF, UNV, VTK, INP): the boundary of the
mesh becomes a solid split into faces at the feature angle and is meshed again (`feab.mesh.from_mesh`)."""
from __future__ import annotations

import numpy as np
import pytest

from feab.app import CommandError, Session
from feab.mesh.from_mesh import boundary, read_inp

pytestmark = pytest.mark.slow
BOX = (10.0, 20.0, 30.0)


@pytest.fixture(scope="module")
def files(tmp_path_factory):
    """A box written by Gmsh as a tet10 mesh in every format, its STL and an IGES file."""
    import gmsh
    d = tmp_path_factory.mktemp("meshes")
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("box")
    gmsh.model.occ.addBox(0, 0, 0, *BOX)
    gmsh.model.occ.synchronize()
    gmsh.write(str(d / "box.igs"))
    gmsh.option.setNumber("Mesh.MeshSizeMax", 5.0)
    gmsh.option.setNumber("Mesh.ElementOrder", 2)
    gmsh.model.mesh.generate(3)
    for ext in ("msh", "bdf", "unv", "vtk", "inp", "stl"):
        gmsh.write(str(d / f"box.{ext}"))
    gmsh.finalize()
    return d


def test_inp_reader_and_boundary(files):
    xyz, tets = read_inp(str(files / "box.inp"))
    assert xyz.shape[1] == 3 and tets.shape[1] == 4 and tets.max() < len(xyz)
    tri = boundary(tets)
    p = xyz[tri]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum()
    assert area == pytest.approx(2 * (10 * 20 + 10 * 30 + 20 * 30), rel=1e-9)               # the surface of the box


@pytest.mark.parametrize("ext", ["stl", "msh", "bdf", "unv", "vtk", "inp"])
def test_a_mesh_file_becomes_a_solid_with_its_faces(files, ext, tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="mesh", path=str(files / f"box.{ext}"))
    s.run("set_mesh", size=4.0)
    s.run("mesh")
    m = s.cached_mesh()
    assert len(np.unique(m.tri_face)) == 6 and m.tets.shape[1] == 10                       # six faces of the box at 40 deg
    assert m.nodes.min(axis=0) == pytest.approx([0, 0, 0], abs=1e-6) and m.nodes.max(axis=0) == pytest.approx(BOX, abs=1e-6)
    pv = s.run("geometry_preview")
    assert len(pv["faces"]) == 6 and sum(f["area"] for f in pv["faces"]) == pytest.approx(2200.0, rel=1e-6)
    s.close()


def test_iges_is_read_like_step_and_wrong_files_are_refused(files, tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="step", path=str(files / "box.igs"))
    s.run("mesh")
    assert len(np.unique(s.cached_mesh().tri_face)) == 6
    with pytest.raises(CommandError, match="takes"):
        s.run("set_geometry", kind="step", path=str(files / "box.stl"))
    with pytest.raises(CommandError, match="does not exist"):
        s.run("set_geometry", kind="mesh", path=str(files / "nope.stl"))
    s.close()
