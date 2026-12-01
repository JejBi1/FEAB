"""Hide and ignore parts without editing the geometry (command set_part_state): a hidden part is meshed and solved but not
drawn; an ignored part is left out of the mesh; the tree lists an ignored part with its state and offers the menu."""
import os

import pytest

from feab.app import CommandError, Session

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
    from feab.mesh import MeshError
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
