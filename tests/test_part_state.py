"""Hide and ignore parts without editing the geometry (command set_part_state): a hidden part is meshed and solved but not
drawn; an ignored part is left out of the mesh; the tree lists an ignored part with its state and offers the menu."""
import os

import pytest

from feab.app import CommandError, Session
from feab.mesh import MeshError

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


def two_boxes(tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10], [20, 0, 0, 10, 10, 10]])
    s.run("set_mesh", size=5.0)
    return s


def test_hidden_and_ignored_parts(tmp_path):
    from feab.ui.scene import surface_triangles
    s = two_boxes(tmp_path)
    m = s.run("mesh")
    parts = m["parts"]
    assert len(parts) == 2
    out = s.run("set_part_state", part=parts[1], state="hidden")
    assert out == {"hidden_parts": [parts[1]], "ignored_parts": []}
    mesh = s._mesh_for()
    full, hid = surface_triangles(mesh), surface_triangles(mesh, s.project_data().hidden_parts)
    assert 0 < len(hid["triangles"]) < len(full["triangles"])
    assert set(hid["part_id"].tolist()) == {0}                           # only the first part drawn
    assert s.run("mesh")["parts"] == parts                                 # hidden: still meshed
    s.run("set_part_state", part=parts[1], state="ignored")
    assert s.run("mesh")["parts"] == [parts[0]]                            # ignored: not meshed
    s.run("set_part_state", part=parts[1], state="shown")
    assert s.run("mesh")["parts"] == parts
    with pytest.raises(CommandError, match="state"):
        s.run("set_part_state", part=parts[0], state="gone")
    s.run("set_part_state", part=parts[0], state="ignored")
    s.run("set_part_state", part=parts[1], state="ignored")
    with pytest.raises(MeshError, match="no part left"):
        s.run("mesh")


def test_the_tree_lists_an_ignored_part(tmp_path):
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication
    from feab.ui.tree import ModelTree
    QApplication.instance() or QApplication([])
    s = two_boxes(tmp_path)
    parts = s.run("mesh")["parts"]
    s.run("set_part_state", part=parts[1], state="ignored")
    s.run("mesh")
    t = ModelTree(s)
    t.refresh()
    texts = [a.text() for a in t.build_menu("part", parts[1]).actions()]
    assert "Show" in texts and "Hide" in texts and not any(x.startswith("Ignore") for x in texts)


def _parts(tmp_path, build, name):
    import gmsh
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        build(gmsh.model.occ)
        gmsh.model.occ.synchronize()
        gmsh.write(str(tmp_path / name))
    finally:
        gmsh.finalize()
    s = Session(workdir=tmp_path / "w")
    s.run("set_geometry", path=str(tmp_path / name))
    s.run("set_mesh", size=8.0)
    return s


def test_an_ignored_part_that_cannot_be_meshed_does_not_stop_the_others(tmp_path):
    def build(occ):
        box = occ.addBox(0, 0, 0, 20, 20, 20)
        occ.synchronize()
        import gmsh
        faces = [t for _, t in gmsh.model.getBoundary([(3, box)], oriented=False)]
        occ.remove([(3, box)])
        occ.addVolume([occ.addSurfaceLoop(faces[:-1])])                                     # a solid without its lid
        occ.remove([(2, faces[-1])], recursive=True)
        occ.addBox(40, 0, 0, 20, 20, 20)
    with _parts(tmp_path, build, "open.brep") as s:
        with pytest.raises(MeshError, match="not a closed solid"):
            s.run("mesh")
        open_part, good = s.run("geometry_preview")["parts"]
        s.run("set_part_state", part=open_part, state="ignored")
        out = s.run("mesh")
        assert out["parts"] == [good] and out["elements"] > 100 and s.mesh_object().nodes[:, 0].min() == pytest.approx(40)


def test_the_parts_of_a_mixed_mesh_are_chosen_by_name(tmp_path):
    def build(occ):
        occ.addBox(0, 0, 0, 40, 40, 10)
        occ.addBox(100, 0, 0, 30, 30, 20)
        occ.addRectangle(0, 60, 0, 40, 20)
    with _parts(tmp_path, build, "mixed.brep") as s:
        first, second, sheet = s.run("geometry_preview")["parts"]
        s.run("set_mesh", size=8.0, parts=["nothing"])
        with pytest.raises(MeshError, match="no part left to mesh"):                        # not a mesh without an element
            s.run("mesh")
        for wanted in ([second], [first, sheet], [sheet]):
            s.run("set_mesh", size=8.0, parts=wanted)
            parts, m = s.run("mesh")["parts"], s.mesh_object()
            assert parts == wanted and set(m.tri_parts[:, 0]) == set(range(len(wanted)))
            assert {parts[i] for i in m.tet_part} == {*wanted} - {sheet}
