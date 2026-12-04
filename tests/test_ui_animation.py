"""Phase A of the result view: colour maps of the legend, the load path of arc-length / nonlinear static results (table rows,
the sequence animation, the step buttons, no loop), recording an animation and writing it (GIF, PNG frames), and the icons.

The results are made here (an `ArcLengthResults` / `NonlinearResults` on a small box mesh), so no solve is needed; the arc
length end to end is in `test_arc_length.py`."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest

pytest.importorskip("vtkmodules.vtkRenderingCore")
pytest.importorskip("PySide6.QtWidgets")

from PySide6.QtWidgets import QApplication, QPushButton, QToolButton  # noqa: E402

from feab.analyses.arc_length import ArcLengthResults  # noqa: E402
from feab.analyses.nonlinear_static import NonlinearResults  # noqa: E402
from feab.app.results_api import describe, load_path_rows  # noqa: E402
from feab.kernel.recovery import von_mises  # noqa: E402
from feab.ui import theme  # noqa: E402
from feab.ui.animation import AnimationBar, ResultAnimation, record_phases  # noqa: E402
from feab.ui.colormaps import COLORMAPS, colormap_rgb  # noqa: E402
from feab.ui.movie import write_animation, write_gif, write_png_frames  # noqa: E402
from feab.ui.results_panel import ResultsPanel  # noqa: E402
from feab.ui.scene import legend_range, surface_triangles  # noqa: E402
from feab.ui.viewer import VtkViewer  # noqa: E402
from tests.helpers import box_mesh  # noqa: E402

MESH = box_mesh((10.0, 10.0, 40.0), (1, 1, 2))
STEPS = [0, 2, 4, 5]                                     # the converged steps kept as cases (4 = the limit point)
LF = np.array([0.0, 0.3, 0.55, 0.7, 0.75, 0.6])


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication(["feab-test"])


def arc_result() -> ArcLengthResults:
    n = MESH.n_nodes
    base = np.zeros((n, 3))
    base[:, 2] = -MESH.nodes[:, 2] / 40.0
    U = np.stack([(i + 1) * base for i in range(len(STEPS))], axis=-1)
    S = np.stack([np.full((n, 6), 10.0 * i) for i in range(len(STEPS))], axis=-1)
    names = [f"step {i} (load factor {LF[i]:.6g})" for i in STEPS]
    path = {"load_factor": LF, "monitor_mm": np.zeros((6, 3)), "negative_pivots": np.array([0, 0, 0, 0, 0, 1]),
            "max_u_mm": np.linspace(0.0, 5.0, 6)}
    info = {"arc_length": {"steps": 5, "saved_steps": STEPS, "limit_points": [{"step": 4, "load_factor": 0.75, "kind": "maximum"}],
                           "final_load_factor": 0.6, "max_load_factor": 0.75, "stopped_by": "max_steps"}}
    return ArcLengthResults(names, U, S, von_mises(S), {}, {}, info, None, path)


@pytest.fixture
def viewer(app):
    v = VtkViewer()
    v.scene.set_surface(surface_triangles(MESH))
    yield v
    v.deleteLater()


# ------------------------------------------------------------------------------------------------ colour maps and legend
def test_colormaps():
    for name in COLORMAPS:
        c = colormap_rgb(name, 256)
        assert c.shape == (256, 3) and c.min() >= 0.0 and c.max() <= 1.0
    rb = colormap_rgb("rainbow", 2)
    assert rb[0][2] > 0.9 and rb[0][0] < 0.1 and rb[1][0] > 0.9 and rb[1][2] < 0.1          # blue -> red
    cw = colormap_rgb("coolwarm", 3)
    assert cw[1].min() > 0.75 and cw[0][2] > cw[0][0] and cw[2][0] > cw[2][2]               # blue - white - red
    g = colormap_rgb("grey", 8)[:, 0]
    assert np.all(np.diff(g) > 0)
    assert np.allclose(colormap_rgb("nonsense", 5), colormap_rgb("rainbow", 5))
    assert len(colormap_rgb("viridis", 7)) == 7                                              # one colour per band


def test_symmetric_legend_range(viewer):
    assert legend_range(np.array([-2.0, 5.0]), symmetric=True) == (-5.0, 5.0)
    assert legend_range(np.array([-2.0, 5.0]), (0.0, 1.0), symmetric=True) == (0.0, 1.0)     # a manual range wins
    sc = viewer.scene
    vals = np.linspace(-1.0, 3.0, MESH.n_nodes)
    sc.set_coloring("Result", vals, "Sxx [MPa]")
    sc.set_legend(colormap="coolwarm", symmetric=True, bands=6)
    assert sc.lut.GetNumberOfTableValues() == 6 and sc.lut.GetTableRange() == pytest.approx((-3.0, 3.0))
    assert np.allclose(sc.lut.GetTableValue(0)[:3], colormap_rgb("coolwarm", 6)[0], atol=1 / 255)          # 8 bits in VTK
    sc.set_legend(colormap="bogus", symmetric=False, bands=0)
    assert sc.legend_opts["colormap"] == "rainbow" and sc.lut.GetNumberOfTableValues() == 256
    assert sc.lut.GetTableRange() == pytest.approx((-1.0, 3.0))


def test_surface_range_and_value_filter(viewer):
    from feab.ui.scene import on_surface, value_filter
    tris = np.array([[0, 1, 2], [1, 2, 3]])
    v = on_surface(np.array([1.0, 2.0, 3.0, 4.0, 99.0]), tris)
    assert np.isnan(v[4]) and v[3] == 4.0
    assert value_filter(np.array([0.0, 1.0, 2.0, 10.0]), tris, 5.0, 20.0).tolist() == [False, True]
    sc = viewer.scene
    surf = sc._surf
    inner = np.setdiff1d(np.arange(MESH.n_nodes), surf["triangles"].ravel())
    assert len(inner)                                                                         # the box mesh has inner nodes
    vals = np.zeros(MESH.n_nodes)
    vals[inner[0]] = 1000.0                                                                   # an inner peak, hidden
    vals[surf["triangles"][0]] = 5.0
    sc.set_coloring("Result", vals, "x")
    assert sc.lut.GetTableRange()[1] == pytest.approx(1000.0)
    sc.set_legend(surface=True, minmax=True)
    assert sc.lut.GetTableRange()[1] == pytest.approx(5.0) and sc._extrema["max"][1] == 5.0
    n_all = sc._surf_pd.GetNumberOfPolys()
    sc.set_legend(filter=(4.0, 6.0))
    kept = sc._surf_pd.GetNumberOfPolys()
    assert 0 < kept < n_all and sc._triangle(0) == int(sc._cells_shown[0]) and sc._triangle(kept) == -1
    assert np.all(vals[surf["triangles"][sc._cells_shown]].max(axis=1) >= 4.0)
    sc.set_coloring("Part")                                                                   # not a result: everything drawn
    assert sc._surf_pd.GetNumberOfPolys() == n_all and sc._cells_shown is None and sc._triangle(3) == 3
    sc.set_legend(filter=None, surface=False, minmax=False)


# ------------------------------------------------------------------------------------------------ load path
def test_load_path_rows_of_arc_length_and_nonlinear_steps():
    r = arc_result()
    rows = load_path_rows(r)
    assert [x["step"] for x in rows] == STEPS and [x["load_factor"] for x in rows] == pytest.approx(LF[STEPS])
    assert [x["limit"] for x in rows] == ["", "", "maximum", ""] and rows[-1]["negative_pivots"] == 1
    v = describe(r, MESH.n_nodes)
    assert v.path == rows and v.animation == "sequence"
    one = ArcLengthResults(r.case_names[:1], r.U[..., :1], r.S[..., :1], r.vm[:, :1], {}, {},
                           {"arc_length": {**r.info["arc_length"], "saved_steps": [0]}}, None, r.path)
    assert describe(one).animation == "static"                                               # one state: nothing to step through
    nl = NonlinearResults(["load", "unload"], r.U[..., :2], r.S[..., :2], r.vm[:, :2], {}, {},
                          {"steps": [{"name": "load", "case": "P", "factor": 1.0}, {"name": "unload", "case": "P", "factor": 0.0}],
                           "increments": [{"increments": 4, "iterations": 11, "cutbacks": 1}]})
    rows = load_path_rows(nl)
    assert [x["load_case"] for x in rows] == ["P", "P"] and [x["load_factor"] for x in rows] == [1.0, 0.0]
    assert rows[0]["iterations"] == 11 and rows[0]["cutbacks"] == 1 and rows[1]["increments"] is None
    assert rows[1]["max_u_mm"] == pytest.approx(np.linalg.norm(r.U[:, :, 1], axis=1).max())
    plain = NonlinearResults(["a", "b"], r.U[..., :2], r.S[..., :2], r.vm[:, :2], {}, {}, {"steps": 3})
    assert load_path_rows(plain) is None and describe(plain).animation == "static"


def test_sequence_animation_steps_through_the_states(app, viewer):
    from vtkmodules.util.numpy_support import vtk_to_numpy
    r = arc_result()
    view = describe(r, MESH.n_nodes)
    anim = ResultAnimation(viewer)
    chosen = []
    anim.stepChosen.connect(chosen.append)
    anim.set_result(view, 1, "von Mises [MPa]")
    sc = viewer.scene
    assert anim.mode == "sequence" and anim.n_steps == 4 and anim.step == 1
    assert "λ = 0.55" in sc.time_actor.GetInput() and "2 / 4" in sc.time_actor.GetInput()
    anim.play()
    assert sc.legend_opts["range"] == (0.0, pytest.approx(r.vm[:, 3].max()))                  # fixed over all states
    anim.show_phase(0.9)
    assert np.allclose(sc._surf_values, r.vm[:, 3])
    nodes = vtk_to_numpy(sc._pts.GetData())
    assert np.allclose(nodes, MESH.nodes + anim._scale * r.U[:, :, 3])
    anim.stop()
    assert sc.legend_opts["range"] is None and np.allclose(sc._surf_values, r.vm[:, 1])       # back at the chosen state
    anim.step_by(1)
    assert anim.case == 2 and chosen[-1] == 2 and np.allclose(sc._surf_values, r.vm[:, 2])
    anim.step_by(10)
    assert anim.step == 3
    anim.show_step(0)
    anim.set_loop(False)
    anim.play()
    anim.tick(100.0)                                                                          # past the end without loop
    assert not anim.playing and anim.step == 3 and chosen[-1] == 3


def test_animation_bar_steps_and_loop(app, viewer):
    anim = ResultAnimation(viewer)
    bar = AnimationBar(anim)
    assert bar.btn_first.isHidden() and not bar.btn_export.isEnabled()
    anim.set_result(describe(arc_result(), MESH.n_nodes), 0)
    assert not bar.btn_next.isHidden() and bar.slider.maximum() == 3 and bar.btn_export.isEnabled()
    bar.btn_next.click()
    assert anim.step == 1 and bar.slider.value() == 1 and bar.lbl.text() == "2/4  λ = 0.55"
    bar.btn_last.click()
    assert anim.step == 3 and bar.slider.value() == 3
    bar.btn_loop.setChecked(False)
    assert anim.loop is False
    asked = []
    bar.exportRequested.connect(lambda: asked.append(1))
    bar.btn_export.click()
    assert asked == [1]


def test_record_and_write(app, viewer, tmp_path):
    assert record_phases(None, 3) == [] and record_phases("mode", 1, 4) == [0.0, 0.25, 0.5, 0.75]
    assert record_phases("sequence", 4) == [0.125, 0.375, 0.625, 0.875]
    r = arc_result()
    anim = ResultAnimation(viewer)
    anim.set_result(describe(r, MESH.n_nodes), 2, "von Mises [MPa]")
    frames = anim.record(lambda: viewer.grab_image((160, 120)))
    assert len(frames) == 4 and frames[0].shape == (120, 160, 3) and frames[0].dtype == np.uint8
    assert not all(np.array_equal(frames[0], f) for f in frames[1:])                         # the states differ
    assert anim.step == 2 and viewer.scene.legend_opts["range"] is None
    assert np.allclose(viewer.scene._surf_values, r.vm[:, 2])                                  # shown as before
    gif = write_gif(frames, tmp_path / "a.gif", fps=5)
    from PIL import Image
    with Image.open(gif) as im:
        assert im.n_frames == 4 and im.size == (160, 120) and im.info["duration"] == 200
    pngs = write_png_frames(frames, tmp_path / "frames", "s")
    assert [p.name for p in pngs] == [f"s_{i:04d}.png" for i in range(1, 5)] and all(p.stat().st_size for p in pngs)
    assert write_animation(frames, tmp_path / "b.png").is_dir()
    with pytest.raises(ValueError):
        write_gif([], tmp_path / "c.gif")


def test_panel_load_path_tab(app):
    panel = ResultsPanel()
    r = arc_result()
    rows = load_path_rows(r)
    got = []
    panel.caseSelected.connect(got.append)
    panel.set_overview({"analysis": "R", "kind": "static", "cases": list(r.case_names), "path": rows})
    i = panel._tabs["path"]
    assert panel.tabs.isTabVisible(i) and panel.tabs.currentIndex() == i
    t = panel.tbl_path
    assert t.rowCount() == 4 and t.columnCount() == 5 and t.item(2, 4).text() == "maximum"
    t.selectRow(2)
    assert got == [2]
    panel.set_overview({"analysis": "N", "kind": "static", "cases": ["load"],
                        "path": [{"case": "load", "load_case": "P", "load_factor": 1.0, "increments": 4, "iterations": 9,
                                  "cutbacks": 0, "max_u_mm": 2.0}]})
    assert t.columnCount() == 7 and t.item(0, 1).text() == "P" and t.item(0, 5).text() == "9"
    panel.set_overview({"analysis": "S", "kind": "static", "cases": ["a"]})
    assert not panel.tabs.isTabVisible(i)


# ------------------------------------------------------------------------------------------------ icons
def test_every_icon_is_valid_svg(app):
    from PySide6.QtCore import QByteArray
    from PySide6.QtSvg import QSvgRenderer
    for name in theme.ICON_NAMES:
        assert QSvgRenderer(QByteArray(theme.icon_svg(name, "#000000").encode())).isValid(), name
        icon = theme.svg_icon(name, "#000000", 24)
        img = icon.pixmap(24, 24).toImage()
        assert any(img.pixelColor(x, y).alpha() for x in range(24) for y in range(24)), name    # something is drawn


def test_app_icon_is_the_fea_studio_picture(app):
    ico, png = theme.APP_ICON_FILES
    assert ico.read_bytes()[:4] == bytes([0, 0, 1, 0]) and png.read_bytes()[:4] == bytes([0x89]) + b"PNG"
    sizes = {(s.width(), s.height()) for s in theme.app_icon().availableSizes()}
    assert (16, 16) in sizes and (256, 256) in sizes


def test_every_icon_the_window_asks_for_exists(app, tmp_path):
    from PySide6.QtCore import QSettings
    from feab.app import Session
    from feab.ui.window import MainWindow
    sess = Session(workdir=tmp_path / "w", in_process=True)
    w = MainWindow(sess, settings=QSettings(str(tmp_path / "ui.ini"), QSettings.Format.IniFormat))
    asked = set()
    for phase in ("schematic", "model", "assembly", "setup", "results"):
        w.set_phase(phase)
        asked |= {b.property("icon_name") for b in w.findChildren(QToolButton) + w.findChildren(QPushButton)
                  if b.property("icon_name")}
    assert {"play", "film", "measure", "section", "solve"} <= asked
    assert not w.windowIcon().isNull() and w.windowIcon().availableSizes()                     # the application icon
    assert not asked - theme.ICON_NAMES, sorted(asked - theme.ICON_NAMES)
    w.close()
    sess.close()
