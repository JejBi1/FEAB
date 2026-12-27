"""The axes in the corner of the 3D view: which part is under the mouse, and the view that a click on it gives."""
import os

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6.QtWidgets")
pytest.importorskip("vtkmodules.vtkRenderingCore")

from PySide6.QtCore import QEvent, QPoint, QPointF, Qt
from PySide6.QtGui import QMouseEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication

from feab.ui import i18n
from feab.ui.triad import HOVER_RGB, PLANES, basis_of, part_under
from feab.ui.viewer import VIEWS, VtkViewer

ISO = basis_of((-1, -1, -1), (0, 0, 1))
FRONT = basis_of((0, 1, 0), (0, 0, 1))              # looking along +y: x to the right, z up


def _seen(basis, *axes, at=1.0):
    """The place of a point of the axes in the picture."""
    return at * basis[:2, list(axes)].sum(axis=1)


def _box(viewer):
    p = np.array([[x, y, z] for x in (0, 60) for y in (0, 40) for z in (0, 20)], float)
    quads = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
    tris = np.array([t for a, b, c, d in quads for t in ((a, b, c), (a, c, d))])
    none = np.zeros(0, np.int32)
    viewer.scene.set_surface({"nodes": p, "triangles": tris, "edges": np.array(quads), "face_id": np.repeat(np.arange(1, 7), 2).astype(np.int32),
                              "part_id": np.zeros(12, np.int32), "part_names": ["Box"], "curve_segments": np.zeros((0, 2), int),
                              "curve_id": none, "vertex_node": none, "vertex_id": none})
    viewer.scene.set_view("iso")


@pytest.fixture
def viewer():
    app = QApplication.instance() or QApplication(["feab-test"])
    v = VtkViewer()
    v.resize(700, 500)
    v.show()
    app.processEvents()
    _box(v)
    v.app = app
    yield v
    v.close()


def _pixel(viewer, *axes, at):
    """The widget pixel of a point of the corner axes."""
    viewer._place_triad()
    t = viewer.triad
    x, y = t._middle + t._unit * _seen(t._basis, *axes, at=at)
    dpr = viewer.iren.devicePixelRatioF()
    return QPoint(round(x / dpr), round(viewer.iren.height() - 1 - y / dpr))


def _camera(viewer):
    cam = viewer.scene.renderer.GetActiveCamera()
    return basis_of(cam.GetDirectionOfProjection(), cam.GetViewUp())


@pytest.mark.parametrize("basis", [ISO, FRONT, basis_of((3, -5, -2), (0, 0, 1))])
def test_the_parts_under_the_mouse(basis):
    assert part_under((0, 0), basis) == "iso" and part_under((1.4, -1.4), basis) == ""
    for i, name in enumerate("xyz"):
        if np.hypot(*basis[:2, i]) > 0.3:
            assert part_under(_seen(basis, i, at=0.9), basis) == name
            assert part_under(_seen(basis, i, at=1.2), basis) == name                 # its letter


def test_the_plates_between_the_axes():
    for name, (i, j) in PLANES.items():
        assert part_under(_seen(ISO, i, j, at=0.5), ISO) == name
    assert part_under(_seen(FRONT, 0, 2, at=0.5), FRONT) == "xz"                      # the only one that is not seen edge-on
    low = basis_of((-0.55, 0.8, -0.35), (0, 0, 1))                                    # two plates over each other: the nearer one
    q = _seen(low, 1, 2, at=0.45)
    s = np.linalg.solve(low[:2][:, [0, 2]], q)
    if (s > 0.16).all() and (s < 0.74).all():
        assert part_under(q, low) == ("xz" if s @ low[2][[0, 2]] > 0.45 * low[2][[1, 2]].sum() else "yz")


@pytest.mark.parametrize(("part", "right", "up"), [("xy", (1, 0, 0), (0, 1, 0)), ("yz", (0, 1, 0), (0, 0, 1)), ("xz", (1, 0, 0), (0, 0, 1)),
                                                   ("x", (0, 1, 0), (0, 0, 1)), ("y", (-1, 0, 0), (0, 0, 1)), ("z", (1, 0, 0), (0, 1, 0))])
def test_a_part_turns_the_view_and_the_second_time_from_behind(viewer, part, right, up):
    """A plane has its first axis to the right and the second one up, an axis points at the viewer."""
    assert viewer.scene.turn_to(part) == part
    assert np.allclose(_camera(viewer)[:2], [right, up], atol=1e-9)
    if len(part) == 1:
        assert np.allclose(_camera(viewer)[2], np.eye(3)["xyz".index(part)], atol=1e-9)
    assert viewer.scene.turn_to(part) == f"-{part}"
    assert np.allclose(_camera(viewer)[:2], [np.negative(right), up], atol=1e-9)
    assert viewer.scene.turn_to(part) == part
    assert viewer.scene.turn_to("iso") == "iso" == viewer.scene.turn_to("iso")
    assert set(VIEWS) == {"iso", *"xyz", *PLANES}


def test_a_click_in_the_corner_turns_the_view_and_picks_nothing(viewer):
    faces, turned = [], []
    viewer.facePicked.connect(lambda f, _p, _s: faces.append(f))
    viewer.viewTurned.connect(lambda: turned.append(1))
    QTest.mouseClick(viewer.iren, Qt.MouseButton.LeftButton, pos=_pixel(viewer, 0, 2, at=0.5))
    assert np.allclose(_camera(viewer), FRONT, atol=1e-9) and turned     # the other view of a comparison follows
    QTest.mouseClick(viewer.iren, Qt.MouseButton.LeftButton, pos=_pixel(viewer, 0, 2, at=0.5))
    assert np.allclose(_camera(viewer)[2], (0, 1, 0), atol=1e-9)
    viewer.set_measure_mode(True)                                       # in every mode
    QTest.mouseClick(viewer.iren, Qt.MouseButton.LeftButton, pos=_pixel(viewer, at=0.0))
    assert np.allclose(_camera(viewer), ISO, atol=1e-9) and not viewer._measure_pts
    viewer.set_measure_mode(False)
    assert faces == []
    QTest.mouseClick(viewer.iren, Qt.MouseButton.LeftButton, pos=QPoint(350, 250))
    assert len(faces) == 1                                              # the model is picked as before


def test_the_part_under_the_mouse_lights_up_and_says_what_it_does(viewer, monkeypatch):
    monkeypatch.setattr(i18n, "_lang", "cs")

    def move(at):
        viewer.app.sendEvent(viewer.iren, QMouseEvent(QEvent.Type.MouseMove, QPointF(at), viewer.iren.mapToGlobal(QPointF(at)), Qt.MouseButton.NoButton,
                                                      Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier))
    for axes, at, part, word in (((0, 1), 0.5, "xy", "rovinu XY"), ((2,), 0.9, "z", "osy Z"), ((), 0.0, "iso", "Izometrický")):
        move(_pixel(viewer, *axes, at=at))
        assert viewer.triad.hovered == part and word in viewer.iren.toolTip()
        assert viewer.iren.cursor().shape() == Qt.CursorShape.PointingHandCursor
        assert viewer.triad._actors[part].GetProperty().GetColor() == pytest.approx(HOVER_RGB)
    move(QPoint(350, 250))
    assert viewer.triad.hovered == "" and viewer.iren.toolTip() == "" and viewer.iren.cursor().shape() == Qt.CursorShape.ArrowCursor


def test_what_is_drawn_is_what_is_clicked(viewer):
    """The lit part is drawn at the place where a click finds it."""
    rw = viewer.iren.GetRenderWindow()
    for axes, at in (((0,), 0.85), ((1,), 0.85), ((2,), 0.85), ((0, 1), 0.5), ((1, 2), 0.5), ((0, 2), 0.5), ((), 0.0)):
        p = _pixel(viewer, *axes, at=at)
        dpr = viewer.iren.devicePixelRatioF()
        x, y = p.x() * dpr, (viewer.iren.height() - 1 - p.y()) * dpr
        part = viewer.triad.part_at(x, y)
        viewer.triad.hover("")
        plain = viewer.scene.grab(rw)
        viewer.triad.hover(part)
        lit = viewer.scene.grab(rw)
        at_px = (plain.shape[0] - 1 - int(y), int(x))
        r, g, b = (int(c) for c in lit[at_px])
        assert part and r > g > b and np.abs(lit[at_px].astype(int) - plain[at_px]).max() > 40, (part, plain[at_px], lit[at_px])
        rest = np.abs(lit.astype(int) - plain).max(axis=2)
        rest[-150:, :150] = 0
        assert rest.max() == 0                                          # nothing changed outside of the corner


def test_dragging_in_the_corner_and_the_wheel_move_the_model(viewer):
    """The corner takes only clicks: a drag that starts there turns the model, and the other view of a comparison is told."""
    viewer.iren.Initialize()
    turned = []
    viewer.viewTurned.connect(lambda: turned.append(1))
    start = _pixel(viewer, 0, 2, at=0.5)
    before = _camera(viewer)
    QTest.mousePress(viewer.iren, Qt.MouseButton.LeftButton, pos=start)
    for k in (10, 20, 30):
        at = QPointF(start + QPoint(k, 0))
        viewer.app.sendEvent(viewer.iren, QMouseEvent(QEvent.Type.MouseMove, at, viewer.iren.mapToGlobal(at), Qt.MouseButton.NoButton,
                                                      Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier))
    QTest.mouseRelease(viewer.iren, Qt.MouseButton.LeftButton, pos=start + QPoint(30, 0))
    now = _camera(viewer)
    assert not np.allclose(before, now, atol=0.02) and turned
    viewer.scene.grab(viewer.iren.GetRenderWindow())
    assert np.allclose(viewer.triad._basis, now, atol=1e-9)              # the corner is drawn turned as the model
    del turned[:]
    viewer.iren._Iren.MouseWheelForwardEvent()
    assert turned and np.allclose(_camera(viewer), now, atol=1e-9)
