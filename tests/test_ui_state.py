"""The state of the window without Qt: the history of Undo, the picked items, the mesh size by the shape of the model."""
import pytest

from feab.app.session import Session
from feab.ui.history import KEEP, History
from feab.ui.model_preview import ModelPreview, fitting_mesh
from feab.ui.picks import Picks

BOX = {"kind": "boxes", "boxes": [[0, 0, 0, 40, 20, 10]]}


def test_history_goes_back_and_forward():
    h = History({"n": 0})
    h.record({"n": 0})                                                  # nothing changed
    assert not h.undone
    for n in (1, 2):
        h.record({"n": n})
    assert h.undo() == {"n": 1} and h.undo() == {"n": 0} and not h.undone
    assert h.redo() == {"n": 1} and h.current == {"n": 1}
    h.record({"n": 5})                                                  # another way from here: no way forward
    assert not h.redone and h.undo() == {"n": 1}
    for n in range(10, 20 + KEEP):
        h.record({"n": n})
    assert len(h.undone) == KEEP
    h.start({"n": -1})
    assert not h.undone and not h.redone


def test_picks_of_every_kind():
    p = Picks()
    assert not p and p.text() == "" and p.fields() == {}
    p.pick("faces", 7, False)
    p.pick("faces", 3, True)
    p.pick("points", 2, False)
    assert p and p.fields() == {"faces": [3, 7], "points": [2]} and p.text() == "faces 7, 3; points 2"
    p.pick("faces", 7, True)                                            # a second click takes it away
    assert p.items["faces"] == [3] and p.marked == p.items and p.marked["faces"] is not p.items["faces"]
    p.mark(faces=[1, 2], edges=(4,))                                    # a selection of the tree: the picks stay
    assert p.marked == {"faces": [1, 2], "edges": [4], "points": []} and p.items["faces"] == [3]
    p.clear()
    assert not p and not any(p.marked.values())


def test_the_size_of_an_import_replaces_only_the_one_of_an_empty_project():
    s = Session()
    s.run("set_geometry", **BOX)
    known = ModelPreview(s)
    box = s.project_data().geometry
    assert known.current(box) is None and fitting_mesh(s.project_data(), None) is None
    key = known.missing(box)
    assert key
    known.failed = key                                                  # it is not tried again
    assert known.missing(box) == ""
    known.failed = ""
    s.run("geometry_preview")
    preview = known.current(box, exact=True)
    assert preview is known.shown and known.missing(box) == ""
    fits = fitting_mesh(s.project_data(), preview)
    assert fits["size"] == pytest.approx(s.run("mesh_presets")["medium"]["size"])
    s.run("set_geometry", **BOX, display_quality="fine")                # drawn in another quality: the old picture stays
    finer = s.project_data().geometry
    assert known.current(finer) is preview and known.current(finer, exact=True) is None and known.missing(finer)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 41, 20, 10]])
    assert known.current(s.project_data().geometry) is None             # another shape
    s.run("set_mesh", size=3.0)
    assert fitting_mesh(s.project_data(), preview) is None
