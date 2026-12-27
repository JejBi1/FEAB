"""The 3D view without a window: surface / field preparation, setup markers, legend options, stale badge, probe pick.

The markers and the geometry helpers are pure NumPy; the `VtkScene` state is checked on the VTK objects (no GL context
needed); one test renders a PNG offscreen and looks at its pixels."""
import numpy as np
import pytest
pytestmark = pytest.mark.slow

pytest.importorskip("vtkmodules.vtkRenderingCore")
pytest.importorskip("PySide6.QtWidgets")

from feab.app.results_api import describe
from feab.ui.scene import (arrow_mesh, barycentric, legend_entries, legend_range, legend_ticks, reference_point, setup_markers,
                           surface_triangles, value_extrema)
from feab.ui.colormaps import DEFAULT as DEFAULT_COLORMAP, DEFAULT_BANDS, colormap_rgb
from feab.ui.viewer import VtkScene
from vtkmodules.vtkRenderingCore import vtkTextRenderer
from tests.helpers import box_mesh, box_session

L = (10.0, 10.0, 60.0)


@pytest.fixture(scope="module")
def sess(tmp_path_factory):
    s = box_session(tmp_path_factory.mktemp("scene"), L, (2, 2, 8), E=210000.0, nu=0.3, rho=7.85e-9)
    s.run("add_selection", name="Nowhere", plane={"point": [0, 0, 500], "normal": [0, 0, 1]})
    s.run("add_analysis", name="Static", type="static")
    s.run("add_support", analysis="Static", kind="fixed", selection="F5")
    s.run("add_load", analysis="Static", case="Pull", kind="force", selection="F6", F=[0, 100, 0])
    s.run("add_load", analysis="Static", case="Pull", kind="pressure", selection="F2", value=2.0)
    s.run("add_load", analysis="Static", case="Suck", kind="pressure", selection="F2", value=-1.0)
    s.run("add_load", analysis="Static", case="G", kind="acceleration", a=[0, 0, -9810.0])
    s.run("solve", analysis="Static")
    yield s
    s.close()


@pytest.fixture
def scene(sess):
    sc = VtkScene()
    sc.set_surface(surface_triangles(sess._mesh))
    return sc


def by_kind(markers, kind, i=0):
    return [m for m in markers if m["kind"] == kind][i]


def test_surface_and_describe(sess):
    mesh = sess._mesh
    surf = surface_triangles(mesh)
    assert len(surf["triangles"]) == len(surf["face_id"]) == 4 * len(surf["edges"]) and len(surf["edges"]) == int((mesh.tri_parts[:, 1] == -1).sum())
    res = sess.results("Static")
    v = describe(res, mesh.n_nodes)
    assert v.cases == list(res.case_names) == ["Pull", "Suck", "G"]
    assert v.default_field == "von Mises [MPa]" and v.animation == "static" and v.times is None
    assert np.array_equal(v.field("von Mises [MPa]", 1), res.vm[:, 1])
    assert np.array_equal(v.displacement(0), res.U[:, :, 0])
    empty = describe(object(), 5)
    assert empty.cases == [] and empty.fields == {} and empty.displacement(0) is None and empty.default_field == ""


def test_markers_of_supports_and_loads(sess):
    mesh = sess._mesh
    ms = setup_markers(sess.project, mesh, "Static")
    assert [m["kind"] for m in ms] == ["fixed", "force", "pressure", "pressure", "acceleration"]
    fix = by_kind(ms, "fixed")
    assert fix["role"] == "support" and fix["selection"] == "F5" and fix["arrows"] == []
    tri = np.asarray(fix["triangles"])
    assert tri.shape[1] == 3 and np.allclose(mesh.nodes[tri][:, :, 2], 0.0)                # the faces at z = 0
    assert len(tri) == 4 * int(np.isclose(mesh.nodes[mesh.tris[:, :3]][:, :, 2], 0).all(axis=1).sum())
    force = by_kind(ms, "force")
    (a,) = force["arrows"]
    assert np.allclose(a["tail"], [5, 5, 60]) and a["tip"][0] == pytest.approx(5) and a["tip"][1] > 5 and a["tip"][2] == pytest.approx(60)
    assert np.linalg.norm(a["tip"] - a["tail"]) == pytest.approx(0.16 * np.linalg.norm(L), rel=0.02)
    # positive pressure on the face x = 10 pushes in: the arrows end on the face and come from outside
    p = by_kind(ms, "pressure", 0)
    assert 1 <= len(p["arrows"]) <= 9
    assert all(a["tip"][0] == pytest.approx(10.0) and a["tail"][0] > 10.0 for a in p["arrows"])
    s = by_kind(ms, "pressure", 1)                                                           # suction: away from the face
    assert all(a["tail"][0] == pytest.approx(10.0) and a["tip"][0] > 10.0 for a in s["arrows"])
    g = by_kind(ms, "acceleration")
    (ga,) = g["arrows"]
    assert np.allclose(ga["tail"], [5, 5, 30]) and ga["tip"][2] < 30 and len(g["triangles"]) == 0
    assert len(setup_markers(sess.project, mesh, "Static", case="G")) == 2                   # support + the case G only
    assert [m["role"] for m in setup_markers(sess.project, mesh, "Static", case="Pull")] == ["support", "load", "load"]
    names = [lab for lab, _ in legend_entries(ms)]
    assert names == ["Fixed support", "Force", "Pressure", "Acceleration"]


def test_markers_of_other_features(sess):
    s = sess
    s.run("add_analysis", name="Miss", type="static")
    s.run("add_load", analysis="Miss", case="C", kind="force", selection="Nowhere", F=[1, 0, 0])
    (lost,) = setup_markers(s.project, s._mesh, "Miss")
    assert lost["kind"] == "force" and len(lost["triangles"]) == 0 and lost["arrows"]         # a selection without a face
    s.run("add_analysis", name="Dyn", type="harmonic", f_min=10.0, f_max=100.0, points=5)
    s.run("add_load", analysis="Dyn", case="Sine", kind="sine_base", direction=[0, 1, 0], g=1.0)
    s.run("add_probe", analysis="Dyn", name="P", point=[5.0, 5.0, 40.0])
    ms = setup_markers(s.project, s._mesh, "Dyn")
    base, probe = by_kind(ms, "sine_base"), by_kind(ms, "probe")
    assert base["label"] == "Base excitation" and base["arrows"][0]["tip"][1] > base["arrows"][0]["tail"][1]
    assert np.allclose(probe["points"], [[5, 5, 40]]) and probe["role"] == "tool"
    s.run("add_analysis", name="Th", type="heat")
    s.run("add_support", analysis="Th", kind="temperature", selection="F5", value=20.0)
    s.run("add_support", analysis="Th", kind="convection", selection="F6", h=10.0, ambient=20.0)
    s.run("add_load", analysis="Th", case="C", kind="heat_flux", selection="F1", q=100.0)
    th = setup_markers(s.project, s._mesh, "Th")
    assert [m["kind"] for m in th] == ["temperature", "convection", "heat_flux"]
    assert len(by_kind(th, "heat_flux")["arrows"]) >= 1 and all(len(m["triangles"]) for m in th)


def test_arrow_mesh_geometry():
    pts, tri = arrow_mesh([[0, 0, 0], [1, 1, 1]], [[0, 0, 10], [1, 1, 1]], sides=6)         # the second has no length
    assert pts.shape == (2 * 19, 3) and tri.shape == (2 * (6 * 5), 3) and tri.max() == len(pts) - 1
    assert np.allclose(pts[18], [0, 0, 10]) and np.allclose(pts[:6].mean(axis=0), [0, 0, 0])   # tip last, tail ring around the tail
    assert np.allclose(pts[6:12].mean(axis=0), [0, 0, 7.0])                                   # the shaft ends at 70 %
    assert np.abs(np.linalg.norm(pts[:6, :2], axis=1) - 0.25).max() < 1e-12
    assert np.isfinite(pts).all()
    assert arrow_mesh(np.zeros((0, 3)), np.zeros((0, 3)))[0].shape == (0, 3)


def test_legend_and_probe_helpers():
    assert value_extrema(np.array([3.0, np.nan, -1.0, 7.0])) == {"min": (2, -1.0), "max": (3, 7.0)}
    assert value_extrema(np.array([np.nan])) is None
    assert legend_range(np.array([2.0, 5.0])) == (2.0, 5.0) and legend_range(np.array([2.0, 5.0]), (9.0, 1.0)) == (1.0, 9.0)
    lo, hi = legend_range(np.array([4.0, 4.0]))
    assert lo == 4.0 and hi > lo
    a, b, c = np.array([0.0, 0, 0]), np.array([4.0, 0, 0]), np.array([0.0, 4, 0])
    w = barycentric(np.array([1.0, 1.0, 0.0]), a, b, c)
    assert w.sum() == pytest.approx(1.0) and np.allclose(w, [0.5, 0.25, 0.25])
    shown = np.array([a, b, c]) + np.array([0, 0, 3.0])                                       # the triangle moved up
    ref = np.array([a, b, c]) * 2
    assert np.allclose(reference_point(np.array([1.0, 1.0, 3.0]), shown, ref), [2.0, 2.0, 0.0])


def test_stale_clear_and_scalar_bar(sess, scene):
    res = sess.results("Static")
    view = describe(res, sess._mesh.n_nodes)
    info = scene.show_result(view, 0, "von Mises [MPa]")
    assert scene.scalar_bar.GetVisibility() and info["scale"] > 0 and scene.deform_scale == pytest.approx(info["scale"])
    assert scene.scale_actor.GetVisibility() and "x" in scene.scale_actor.GetInput()
    scene.set_stale(True)
    assert scene.stale and scene.stale_actor.GetVisibility() and "OUT OF DATE" in scene.stale_actor.GetInput()
    scene.set_stale(True, "REMESH")
    assert scene.stale_actor.GetInput() == "REMESH"
    scene.set_stale(False)
    assert not scene.stale_actor.GetVisibility()
    scene.set_stale(True)
    scene.show_setup(setup_markers(sess.project, sess._mesh, "Static"))
    scene.clear()
    assert not scene.scalar_bar.GetVisibility() and not scene.stale_actor.GetVisibility() and not scene.scale_actor.GetVisibility()
    assert not scene.setup_actor.GetVisibility() and not scene.arrow_actor.GetVisibility() and not scene.setup_legend.GetVisibility()
    assert not scene.mm_actor.GetVisibility() and scene._surf_pd.GetNumberOfPolys() == 0 and scene._pts.GetNumberOfPoints() == 0


def test_the_same_values_after_part_colours_are_uploaded_again(scene):
    """Mesh quality -> Part -> Mesh quality: the quality array is the same object, the part colours removed its scalars."""
    vals = np.linspace(0.0, 1.0, len(scene.nodes))
    for mode in ("Part", "Face"):
        scene.set_coloring("Result", vals, "Quality")
        scene.set_coloring(mode)
        assert scene._surf_pd.GetPointData().GetScalars() is None
        scene.set_coloring("Result", vals, "Quality")
        arr = scene._surf_pd.GetPointData().GetScalars()
        assert arr is not None and arr.GetNumberOfTuples() == len(vals)
    pts = np.array([[0.0, 0, 0], [1, 0, 0], [2, 0, 0]])
    frame = {"points": pts, "segments": np.array([[0, 1], [1, 2]]), "values": np.array([1.0, 2.0, 3.0]), "field": "N"}
    scene.set_frame(frame)
    scene.set_frame({**frame, "values": None})
    assert scene._frame_pd.GetPointData().GetScalars() is None
    scene.set_frame(frame)
    assert scene._frame_pd.GetPointData().GetScalars() is not None


def test_legend_options(sess, scene, tmp_path):
    res = sess.results("Static")
    view = describe(res, sess._mesh.n_nodes)
    scene.show_result(view, 0, "von Mises [MPa]")
    vm = view.field("von Mises [MPa]", 0)
    assert scene.lut.GetTableRange() == (vm.min(), vm.max()) and scene.lut.GetNumberOfTableValues() == DEFAULT_BANDS
    assert scene.shown_range == scene.data_range == (vm.min(), vm.max()) and not scene.lut.GetUseAboveRangeColor()
    scene.set_legend(range=(0.0, 100.0), bands=6)
    assert scene.lut.GetTableRange() == (0.0, 100.0) and scene.lut.GetNumberOfTableValues() == 6
    assert scene._surf_map.GetScalarRange() == (0.0, 100.0) and scene._ticks.GetNumberOfValues() == 7      # labels at band edges
    assert scene.lut.GetUseAboveRangeColor() == (vm.max() > 100.0)                     # the values above 100 grey
    scene.set_legend(range=None, clip=99.0, reverse=True)                              # singular peaks cut off, map reversed
    assert scene.shown_range[1] == pytest.approx(np.percentile(vm, 99.0)) and scene.lut.GetUseAboveRangeColor()
    assert scene.lut.GetTableValue(0)[:3] == pytest.approx(colormap_rgb(DEFAULT_COLORMAP, 6)[-1])
    scene.set_legend(range=(0.0, 100.0), clip=0.0, reverse=False)
    scene.show_result(view, 1, "von Mises [MPa]")                                              # the options survive a new field
    assert scene.lut.GetTableRange() == (0.0, 100.0) and scene.lut.GetNumberOfTableValues() == 6
    scene.set_legend(range=None, bands=0, minmax=True)
    k = view.field("von Mises [MPa]", 1)
    assert scene.lut.GetTableRange() == (k.min(), k.max()) and scene.lut.GetNumberOfTableValues() == 256
    assert scene.mm_actor.GetVisibility() and all(scene._mm_labels[x].GetVisibility() for x in ("min", "max"))
    assert f"node {int(np.argmax(k))}" in scene._mm_labels["max"].GetInput() and f"{k.max():.4g}" in scene._mm_labels["max"].GetInput()
    node = int(np.argmax(k))
    assert np.allclose(scene._mm_labels["max"].GetPosition(), scene._pts.GetPoint(node))        # on the deformed node
    scene.set_legend(minmax=False)
    assert not scene.mm_actor.GetVisibility()
    scene.save_png(tmp_path / "legend.png", None, (480, 320))           # a render fits the card to the title in pixels
    fit = scene._legend_fit
    assert fit is not None and fit[:2] == (480, 320) and scene.legend_card[0].GetVisibility()
    box = [0, 0, 0, 0]
    vtkTextRenderer.GetInstance().GetBoundingBox(scene.scalar_bar.GetTitleTextProperty(), scene.scalar_bar.GetTitle(), box, 72)
    assert scene.scalar_bar.GetWidth() * 480 >= box[1] - box[0]                 # the title stays inside the card
    scene.set_coloring("Part")                                                                    # no result: no bar, no markers
    assert not scene.scalar_bar.GetVisibility()


def test_undeformed_outline_and_scale(sess, scene):
    view = describe(sess.results("Static"), sess._mesh.n_nodes)
    scene.show_result(view, 0, "|U| [mm]", scale_mult=2.0)
    s2 = scene.deform_scale
    scene.show_result(view, 0, "|U| [mm]", scale_mult=1.0)
    assert s2 == pytest.approx(2 * scene.deform_scale) and "x" in scene.scale_actor.GetInput()
    assert not scene.undef_actor.GetVisibility()
    scene.set_undeformed(True)
    assert scene.undef_actor.GetVisibility() and np.allclose(
        np.array([scene._undef_pd.GetPoint(i) for i in range(5)]), sess._mesh.nodes[:5])
    assert not np.allclose(scene._pts.GetPoint(sess._mesh.n_nodes - 1), sess._mesh.nodes[-1])    # the shown model moved
    scene.update_geometry(sess._mesh.nodes)                                                        # undeformed: no scale text
    assert scene.deform_scale == 0.0 and not scene.scale_actor.GetVisibility()
    scene.update_geometry(sess._mesh.nodes, np.ones((sess._mesh.n_nodes, 3)), 3.0, label_scale=9.0)
    assert "9" in scene.scale_actor.GetInput() and scene.deform_scale == 3.0


def test_show_setup_and_pick_point(sess, scene):
    ms = setup_markers(sess.project, sess._mesh, "Static")
    scene.show_setup(ms)
    assert scene.setup_actor.GetVisibility() and scene.arrow_actor.GetVisibility() and scene.setup_legend.GetNumberOfEntries() == 4
    assert scene._setup_pd.GetNumberOfPolys() == sum(len(m["triangles"]) for m in ms)
    assert scene._arrow_pd.GetNumberOfPolys() == sum(len(m["arrows"]) for m in ms) * 40
    bad = [dict(ms[0], triangles=np.array([[0, 1, 10 ** 6]]))]                                    # a node that does not exist is dropped
    scene.show_setup(bad)
    assert scene._setup_pd.GetNumberOfPolys() == 0 and not scene.setup_actor.GetVisibility()
    scene.show_setup(ms)
    scene.set_surface(surface_triangles(sess._mesh))                                               # a new surface drops the markers
    assert not scene.setup_actor.GetVisibility() and scene.setup == []
    scene.set_view("iso")
    hit = scene.pick_point(400, 300)
    assert hit is not None and hit["face"] in range(1, 7)
    d = np.asarray(hit["xyz"])
    assert (np.abs(d - np.clip(d, 0, L)) < 1e-6).all()                                             # on the undeformed model
    scene.clear()
    assert scene.pick_point(400, 300) is None


def test_pick_point_maps_a_deformed_hit_back(sess, scene):
    view = describe(sess.results("Static"), sess._mesh.n_nodes)
    scene.show_result(view, 0, "|U| [mm]", scale_mult=1.0)
    scene.set_view("iso")
    hit = scene.pick_point(400, 300)
    assert hit is not None
    assert np.linalg.norm(np.array(hit["shown"]) - np.array(hit["xyz"])) > 0                      # shown moved, reference did not
    d = np.asarray(hit["xyz"])
    assert (np.abs(d - np.clip(d, 0, L)) < 1e-6).all()


def test_png_pixels(sess, scene, tmp_path):
    from PIL import Image
    view = describe(sess.results("Static"), sess._mesh.n_nodes)
    scene.show_result(view, 0, "von Mises [MPa]")
    scene.set_view("iso")
    scene.set_stale(True)
    path = tmp_path / "result.png"
    scene.save_png(path, size=(480, 360))
    im = np.asarray(Image.open(path).convert("RGB")).astype(int)
    assert im.shape == (360, 480, 3)
    bg = im[2, 2]
    assert (np.abs(im - bg).sum(axis=2) > 60).mean() > 0.04                                       # something is drawn
    red = (im[:, :, 0] > 180) & (im[:, :, 1] < 90) & (im[:, :, 2] < 90)
    blue = (im[:, :, 2] > 180) & (im[:, :, 0] < 90) & (im[:, :, 1] < 120)
    assert red.sum() > 20 and blue.sum() > 20                                                      # the colour map (bar and field)
    scene.clear()
    scene.save_png(tmp_path / "empty.png", size=(480, 360))
    em = np.asarray(Image.open(tmp_path / "empty.png").convert("RGB")).astype(int)
    assert (np.abs(em - em[:, 2:3]).sum(axis=2) > 60).mean() < 0.01                                # nothing left on the screen (vertical gradient)


def test_report_pictures_free_their_scenes_in_the_drawing_thread(sess, monkeypatch):
    """Reference counting frees the scene of each report picture (no cycle holds it): the garbage collector runs in whatever
    thread allocates, and VTK frees an object drawn in a window by making the window's OpenGL context current in that thread
    (Mesa / GLX: X error BadAccess, the process ends)."""
    import gc
    import weakref
    from feab.report import images
    made, make = [], images._scene

    def scene(*a):
        sc = make(*a)
        made.append(weakref.ref(sc))
        return sc
    monkeypatch.setattr(images, "_scene", scene)
    surf = surface_triangles(sess._mesh)
    faces = sorted(set(surf["face_id"].tolist()))
    vm = describe(sess.results("Static"), sess._mesh.n_nodes).field("von Mises [MPa]", 0)
    gc.disable()
    try:
        images.render_setup(surf, {faces[0]}, {faces[-1]}, ("supports", "loads"), (320, 240))
        images.render_result(surf, sess._mesh.nodes, vm, "von Mises [MPa]", size=(320, 240))
        assert len(made) == 3 and all(r() is None for r in made)
    finally:
        gc.enable()
        images.release()
    rw = images._WINDOW.rw                                      # its context is current in no thread (EGL: IsCurrent is always true)
    assert rw.GetClassName() == "vtkEGLRenderWindow" or not rw.IsCurrent()


def test_probe_text_and_click_probe(sess, tmp_path):
    from feab.ui.scene import probe_text
    out = sess.run("probe_point", analysis="Static", point=[5.0, 5.0, 30.0], case="Pull")
    t = probe_text(out)
    assert t.startswith("(5, 5, 30) ") and "von Mises [MPa] = " in t and t.count(";") == 3 and "[Pull]" not in t
    assert "[Pull]" in probe_text(sess.run("probe_point", analysis="Static", point=[5.0, 5.0, 30.0]))
    assert probe_text({"values": {}}) == ""


def test_viewer_probe_mode_emits_the_clicked_point(sess, tmp_path):
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication
    from feab.ui.viewer import VtkViewer
    _app = QApplication.instance() or QApplication(["feab-test"])   # keeps the application alive
    v = VtkViewer()
    v.resize(400, 300)
    v.scene.set_surface(surface_triangles(sess._mesh))
    v.scene.set_view("iso")
    faces, points = [], []
    v.facePicked.connect(lambda f, p, s: faces.append(f))
    v.pointProbed.connect(points.append)
    QTest.mouseClick(v.iren, Qt.MouseButton.LeftButton, pos=QPoint(200, 150))
    assert len(faces) == 1 and points == [] and not v.probe_mode                                   # face picking by default
    v.set_probe_mode(True)
    assert v.probe_mode
    QTest.mouseClick(v.iren, Qt.MouseButton.LeftButton, pos=QPoint(200, 150))
    assert len(faces) == 1 and len(points) == 1 and len(points[0]) == 3
    assert (np.abs(np.asarray(points[0]) - np.clip(points[0], 0, L)) < 1e-6).all() and v.last_probe["xyz"] == points[0]
    v.show_probe_label("P = 1")
    assert v.scene.probe_actor.GetVisibility() and v.scene.probe_label.GetInput() == "P = 1"
    assert np.allclose(v.scene._probe_pd.GetPoint(0), v.last_probe["shown"])
    v.set_probe_mode(False)
    assert not v.scene.probe_actor.GetVisibility() and v.last_probe is None
    v.show_probe_label("text only")
    assert not v.scene.probe_actor.GetVisibility() and v.scene.probe_label.GetVisibility()
    out = v.save_screenshot(tmp_path / "s.png", size=(320, 240))
    assert os.path.getsize(out) > 500
    v.deleteLater()


def test_viewer_picks_edges_and_points(sess):
    """Edge and point picking: the curve or point drawn nearest to the click within PICK_PX, not one hidden behind the
    surface; the picked ones are marked (thick lines, points); the viewer emits by its pick mode."""
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication
    from vtkmodules.vtkRenderingCore import vtkRenderWindow
    from feab.ui.viewer import VtkViewer
    _app = QApplication.instance() or QApplication(["feab-test"])   # keeps the application alive
    mesh = sess._mesh
    X = mesh.nodes
    surf = surface_triangles(mesh)

    def line(x, y):                                 # the nodes of a vertical box edge, bottom to top
        ids = np.nonzero((np.abs(X[:, 0] - x) < 1e-9) & (np.abs(X[:, 1] - y) < 1e-9))[0]
        return ids[np.argsort(X[ids, 2])]
    front, back = line(L[0], L[1]), line(0.0, 0.0)
    seg = np.concatenate([np.column_stack([front[:-1], front[1:]]), np.column_stack([back[:-1], back[1:]])])
    surf.update(curve_segments=seg, curve_id=np.array([7] * (len(front) - 1) + [3] * (len(back) - 1), np.int32),
                vertex_node=np.array([front[-1], back[-1]]), vertex_id=np.array([11, 12], np.int32))
    sc = VtkScene()
    rw = vtkRenderWindow()
    rw.SetOffScreenRendering(1)
    rw.SetSize(400, 300)
    rw.AddRenderer(sc.renderer)
    sc.set_surface(surf)
    cam = sc.renderer.GetActiveCamera()                         # seen from +x, +y, +z (not along the diagonal of the box)
    cam.SetFocalPoint(L[0] / 2, L[1] / 2, L[2] / 2)
    cam.SetPosition(L[0] / 2 + 200, L[1] / 2 + 100, L[2] / 2 + 150)
    cam.SetViewUp(0, 0, 1)
    sc.renderer.ResetCamera()
    rw.Render()

    def at(xyz):
        return sc._display(np.asarray([xyz], float))[0]
    assert sc.pick_curve(*at([L[0], L[1], 30.0])) == 7                           # the front edge
    assert sc.pick_curve(*(at([L[0], L[1], 30.0]) + [5.0, 0.0])) == 7            # 5 px beside it
    assert sc.pick_curve(*at([0.0, 0.0, 30.0])) is None                          # the back edge: hidden behind the box
    assert sc.pick_curve(*at([L[0] / 2, L[1] / 2, L[2] / 2])) is None            # far from every edge
    assert sc.pick_vertex(*at([L[0], L[1], L[2]])) == 11
    assert sc.pick_vertex(*at([0.0, 0.0, L[2]])) == 12          # the back top corner is on the outline: visible
    sc.highlight_curves([7])
    sc.highlight_vertices([11, 12])
    assert sc._chl_pd.GetNumberOfLines() == len(front) - 1 and sc._vhl_pd.GetNumberOfVerts() == 2
    sc.highlight_curves([])
    assert sc._chl_pd.GetNumberOfLines() == 0
    rw.RemoveRenderer(sc.renderer)
    rw.Finalize()

    v = VtkViewer()                                              # the click goes by the pick mode
    v.resize(400, 300)
    v.scene.set_surface(surf)
    v.scene.pick_curve = lambda x, y, tol: 7
    v.scene.pick_vertex = lambda x, y, tol: 11
    got = []
    v.edgePicked.connect(lambda c, s: got.append(("edge", c, s)))
    v.vertexPicked.connect(lambda p, s: got.append(("point", p, s)))
    v.facePicked.connect(lambda f, p, s: got.append(("face", f, s)))
    for mode, mods in (("edge", Qt.KeyboardModifier.ShiftModifier), ("point", Qt.KeyboardModifier.NoModifier)):
        v.set_pick_mode(mode)
        QTest.mouseClick(v.iren, Qt.MouseButton.LeftButton, mods, QPoint(5, 5))
    assert got == [("edge", 7, True), ("point", 11, False)] and v.pick_mode == "point"
    with pytest.raises(ValueError):
        v.set_pick_mode("volume")


def test_mesh_surface_carries_the_curves_and_points():
    """surface_triangles: two segments per line3 of a geometry curve, the geometry points; a hidden part keeps its own out."""
    from feab.mesh import Mesh
    m = box_mesh(L, (1, 1, 2))
    X = m.nodes
    ids = np.nonzero((np.abs(X[:, 0]) < 1e-9) & (np.abs(X[:, 1]) < 1e-9))[0]
    ids = ids[np.argsort(X[ids, 2])]                             # 5 nodes along z: two line3 (end, end, middle)
    m2 = Mesh(m.nodes, m.tets, m.tet_part, m.part_names, m.tris, m.tri_face, m.tri_parts,
              edges=np.array([[ids[0], ids[2], ids[1]], [ids[2], ids[4], ids[3]]]), edge_id=np.array([4, 4], np.int32),
              vertex_node=ids[[0, 4]], vertex_id=np.array([1, 2], np.int32))
    s = surface_triangles(m2)
    assert len(s["curve_segments"]) == 4 and set(s["curve_id"]) == {4} and list(s["vertex_id"]) == [1, 2]
    assert {tuple(sorted(r)) for r in s["curve_segments"].tolist()} == {tuple(sorted(p)) for p in zip(ids[:-1], ids[1:])}
    hidden = surface_triangles(m2, hidden=m2.part_names)
    assert len(hidden["curve_segments"]) == 0 and len(hidden["vertex_node"]) == 0


def test_legend_ticks_and_clipped_range():
    vals, fmt = legend_ticks(0.2223, 14.98, 12)
    assert len(vals) == 13 and vals[0] == 0.2223 and vals[-1] == 14.98 and fmt == "%.2f"      # a label at every band edge
    assert len(legend_ticks(0.0, 1.0, 24)[0]) == 13 and len(legend_ticks(0.0, 1.0, 13)[0]) == 2  # at most 13 on band edges
    assert len(legend_ticks(0.0, 350.0, 0)[0]) == 6 and legend_ticks(0.0, 2e6, 8)[1] == "%.3e"
    assert legend_ticks(1000.0, 1000.5, 8)[1] == "%.3f"                                         # neighbours stay apart
    f = np.r_[np.linspace(0.0, 100.0, 999), 5000.0]                                             # one singular peak
    lo, hi = legend_range(f, clip=99.5)
    assert lo == 0.0 and hi == pytest.approx(np.percentile(f, 99.5)) and hi < 101.0
    assert -101.0 < legend_range(np.r_[-f, f], clip=99.5)[0] < -99.0                               # both ends of a signed field
    assert legend_range(f, (0.0, 50.0), clip=99.5) == (0.0, 50.0)                               # a manual range wins


@pytest.mark.parametrize("supported", [1, 0])
def test_offscreen_window_leaves_the_choice_to_vtk_without_opengl(monkeypatch, supported):
    """On Windows the real window opens first (one start of the driver); without OpenGL 3.2, or when the environment asks for
    another window, the VTK factory chooses. The warnings of VTK are on again afterwards."""
    from feab.ui import vtkwidget

    class Win32:
        def SetOffScreenRendering(self, on): self.offscreen = on
        def Initialize(self): assert not vtkwidget.vtkObject.GetGlobalWarningDisplay()
        def SupportsOpenGL(self): return supported

    class Factory(Win32):
        pass
    monkeypatch.delenv("VTK_DEFAULT_OPENGL_WINDOW", raising=False)
    monkeypatch.setattr(vtkwidget.vtkmodules.vtkRenderingOpenGL2, "vtkWin32OpenGLRenderWindow", Win32, raising=False)
    monkeypatch.setattr(vtkwidget, "vtkRenderWindow", Factory)
    before = vtkwidget.vtkObject.GetGlobalWarningDisplay()
    rw = vtkwidget.offscreen_window()
    assert type(rw) is (Win32 if supported else Factory) and rw.offscreen == 1
    assert vtkwidget.vtkObject.GetGlobalWarningDisplay() == before
    monkeypatch.setenv("VTK_DEFAULT_OPENGL_WINDOW", "vtkOSOpenGLRenderWindow")
    assert type(vtkwidget.offscreen_window()) is Factory


def test_legend_labels_never_overlap_in_a_low_view(scene, tmp_path):
    """The number of the labels follows the height of the view: in a low one every second or third band edge has a value."""
    assert [len(legend_ticks(0.0, 1.0, 12, most)[0]) for most in (13, 12, 7, 6, 2, 0)] == [13, 7, 7, 5, 2, 2]
    assert len(legend_ticks(0.0, 1.0, 0, 4)[0]) == 4
    scene.set_legend(bands=12)
    scene.set_coloring("Result", np.linspace(0.2, 15.0, scene._pts.GetNumberOfPoints()), "von Mises (MPa)")
    counts = []
    for h in (700, 260, 120, 700):
        scene.save_png(tmp_path / "low.png", None, (900, h))
        n = scene._ticks.GetNumberOfValues()
        label = scene._text_size("0", scene.scalar_bar.GetLabelTextProperty())[1]
        assert n == 2 or n * label < scene.scalar_bar.GetHeight() * h
        counts.append(n)
    assert counts[0] == counts[3] == 13 and counts[0] > counts[1] >= counts[2] >= 2
