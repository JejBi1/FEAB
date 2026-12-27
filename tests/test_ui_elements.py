"""Single elements in the window: the drawing over the model, the bar Elements, the rows of the tables and the check that lead to it."""
import os

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6.QtWidgets")
pytest.importorskip("vtkmodules.vtkRenderingCore")

from PySide6.QtCore import QPoint, Qt
from PySide6.QtTest import QTest

from feab.app import Session
from feab.mesh.elements import element_faces, node_normal
from feab.ui.checks_dialog import CheckDialog
from feab.ui.element_bar import ElementBar
from feab.ui.result_columns import place_of, place_rows
from feab.ui.results_panel import NODE_COLUMN, ResultsPanel
from feab.ui.scene import surface_triangles
from feab.ui.tools_dialog import CommandRunnerDialog
from feab.ui.viewer import VtkScene, VtkViewer
from feab.ui.vtkwidget import offscreen_window
from test_mesh_elements import _hex_mesh, _tet_mesh

PINK = (237, 26, 115)                               # the dot at the node


def _near(img, rgb, tol=70):
    return int((np.abs(img.astype(int) - rgb).max(axis=2) < tol).sum())


@pytest.fixture
def viewer(qapp):
    v = VtkViewer()
    v.resize(400, 300)
    yield v
    v.close()


def _shown(mesh, viewer=None):
    scene = viewer.scene if viewer is not None else VtkScene()
    scene.set_surface(surface_triangles(mesh))
    scene.set_view("iso")
    return scene


# ---------------------------------------------------------------------------------------------------- the picture
def test_an_element_behind_the_model_is_drawn_over_it():
    m = _tet_mesh()
    scene = _shown(m)
    scene.set_view("-x")                              # the big tet A lies in front of the flat tet B
    plain = scene.grab(size=(400, 300))
    scene.show_elements(element_faces(m, [1]), 4, "Node 4")
    img = scene.grab(size=(400, 300))
    assert _near(plain, PINK) == 0 and _near(img, PINK) > 60
    amber = lambda i: int(((i[..., 0] > 120) & (i[..., 2] < 80) & (i[..., 0] > i[..., 1] + 20)).sum())
    assert amber(plain) == 0 and amber(img) > 300
    scene.show_elements(None)
    assert np.array_equal(scene.grab(size=(400, 300)), plain)


def test_elements_have_the_colours_of_the_result_and_follow_the_deformation():
    m = _tet_mesh()
    scene = _shown(m)
    scene.show_elements(element_faces(m, [0]), -1, "Element 0")
    assert not scene._el_map.GetScalarVisibility() and scene.values_at([0]) is None
    scene.set_coloring("Result", np.arange(m.n_nodes, dtype=float), "u [mm]")
    assert scene._el_map.GetScalarVisibility() and scene._el_map.GetScalarRange() == scene._surf_map.GetScalarRange()
    title, v = scene.values_at([3, 1])
    assert title == "u [mm]" and v.tolist() == [3.0, 1.0]
    before = np.array(scene._el_place.GetValue())
    scene.update_geometry(m.nodes, np.full((m.n_nodes, 3), 2.0), 1.5)
    assert np.allclose(np.array(scene._el_place.GetValue()) - before, 3.0)            # the label moves with the elements
    scene.set_coloring("Part")
    assert not scene._el_map.GetScalarVisibility() and scene.values_at([0]) is None


def test_another_surface_forgets_the_elements():
    m = _tet_mesh()
    scene = _shown(m)
    scene.show_elements(element_faces(m, [0]), 0, "Node 0")
    scene.set_surface(surface_triangles(m))
    assert not any(a.GetVisibility() for a in (scene.el_actor, scene.eledge_actor, scene.elnode_actor, scene.el_label))
    scene.show_elements(np.array([[0, 1, 2, 3, 4, 999]]), 999, "?")                     # numbers of another mesh: nothing, no crash
    assert not scene.el_actor.GetVisibility() and not scene.el_label.GetVisibility()


def test_points_are_drawn():
    """The markers were spheres of VTK, which some graphics do not draw at all."""
    m = _tet_mesh()
    scene = _shown(m)
    scene.highlight_faces([])
    empty = scene.grab(size=(400, 300))
    scene.set_probe_marker(m.nodes[3])
    assert _near(scene.grab(size=(400, 300)), (255, 255, 255), 12) > _near(empty, (255, 255, 255), 12) + 60


def test_zoom_turns_a_far_side_to_the_viewer():
    m = _tet_mesh()
    scene = _shown(m)
    scene.set_view("-x")                              # from -x: the node 4 is on the far side
    cam = scene.renderer.GetActiveCamera()
    n = node_normal(m, 4)
    was = cam.GetDistance()
    scene.look_at(m.tets[1], n)
    assert np.array(cam.GetDirectionOfProjection()) @ n < -0.5 and cam.GetDistance() < 1.1 * was     # never further than all of it
    seen = np.array(cam.GetDirectionOfProjection())
    scene.look_at(m.tets[0], n)                       # it is seen already: only the zoom
    assert np.allclose(cam.GetDirectionOfProjection(), seen)
    scene.look_at([4])                                # one node alone: close to it
    assert cam.GetDistance() < 0.2 * was and np.allclose(cam.GetFocalPoint(), m.nodes[4])


def test_a_click_gives_the_face_of_an_element():
    m = _tet_mesh()
    scene = _shown(m)
    rw = offscreen_window()
    rw.SetSize(400, 300)
    rw.AddRenderer(scene.renderer)
    scene.set_view("x")                               # from +x: the flat tet B is in front of the big one
    rw.Render()
    at = scene._display(np.array([[0.0, 2.0, 2.0]]))[0]
    hit = scene.pick_element(*at)
    assert scene.pick_element(1, 1) is None
    rw.RemoveRenderer(scene.renderer)
    rw.Finalize()
    assert hit is not None and hit["part"] == 1 and set(hit["corners"]) <= {0, 1, 2, 4} and hit["node"] in m.tets[1]


def test_a_click_in_the_pick_mode_element(viewer):
    viewer.scene.pick_element = lambda x, y: {"corners": [0, 1, 2], "part": 0, "node": 5}
    got = []
    viewer.elementPicked.connect(lambda hit, shift: got.append((hit["node"], shift)))
    viewer.facePicked.connect(lambda *a: got.append(a))
    viewer.set_pick_mode("element")
    for mods in (Qt.KeyboardModifier.ShiftModifier, Qt.KeyboardModifier.NoModifier):        # Qt remembers the last one: none
        QTest.mouseClick(viewer.iren, Qt.MouseButton.LeftButton, mods, QPoint(200, 5))
    assert got == [(5, True), (5, False)]


# ---------------------------------------------------------------------------------------------------- the bar
def test_the_bar_shows_a_node_one_of_its_elements_and_an_element(viewer):
    m = _tet_mesh()
    _shown(m, viewer)
    bar = ElementBar(viewer)
    assert "no mesh" in bar.lbl.text() and not bar.spn_number.isEnabled() and bar.show_node(0)
    bar.set_mesh(m)
    assert bar.show_node(0) == "" and bar.spn_number.value() == 0 and bar.spn_number.maximum() == m.n_nodes - 1
    assert [bar.cmb_around.itemData(i) for i in range(bar.cmb_around.count())] == [-1, 0, 1]
    assert bar.lbl.text() == "Node 0 at 0, 0, 0 mm  |  elements 0, 1" and viewer.scene.el_label.GetInput() == "Node 0"
    faces = viewer.scene._el_pd.GetNumberOfPolys()
    bar.cmb_around.setCurrentIndex(2)
    assert bar.element == 1 and viewer.scene._el_pd.GetNumberOfPolys() == faces // 2 and viewer.scene.el_label.GetInput() == "Node 0, Element 1"
    assert "part B" in bar.lbl.text() and "shape" in bar.lbl.text()
    bar.cmb_what.setCurrentIndex(1)                                                       # elements now: nothing shown until a number
    assert not viewer.scene.el_actor.GetVisibility() and bar.spn_number.maximum() == 1
    bar.spn_number.setValue(1)
    assert (bar.node, bar.element) == (-1, 1) and viewer.scene.el_actor.GetVisibility() and not viewer.scene.elnode_actor.GetVisibility()
    assert not bar.show_node(3) and bar.cmb_what.currentData() == "node"                   # a table can ask for the other kind


def test_the_bar_refuses_numbers_of_another_mesh_and_forgets_them(viewer):
    m = _tet_mesh()
    _shown(m, viewer)
    bar = ElementBar(viewer)
    bar.set_mesh(m)
    assert "no node 99" in bar.show_node(99) and "no element 2" in bar.show_element(2) and bar.node == bar.element == -1
    bar.show_node(4)
    viewer.scene.set_surface(surface_triangles(m))                                         # a hidden part: the same mesh drawn again
    bar.set_mesh(m)
    assert bar.node == 4 and viewer.scene.el_actor.GetVisibility()
    h = _hex_mesh()
    bar.set_mesh(h)
    assert bar.node == -1 and "Click an element" in bar.lbl.text() and not bar.btn_worst.isEnabled()
    assert bar.show_element(1) == "" and "wedge15" in bar.lbl.text()


def test_the_bar_reads_the_shown_field(viewer):
    m = _tet_mesh()
    _shown(m, viewer).set_coloring("Result", np.arange(m.n_nodes, dtype=float), "u [mm]")
    bar = ElementBar(viewer)
    bar.set_mesh(m)
    bar.show_node(3)
    assert "u [mm]: 3" in bar.lbl.text()
    bar.show_element(0)
    assert f"u [mm] at its nodes: 0 to {m.tets[0].max()}" in bar.lbl.text()
    viewer.scene.set_coloring("Result", 2.0 * np.arange(m.n_nodes), "u [mm]")
    bar.refresh()
    assert f"0 to {2 * m.tets[0].max()}" in bar.lbl.text()


def test_the_worst_elements_one_after_another(viewer):
    m = _tet_mesh()
    _shown(m, viewer)
    bar = ElementBar(viewer)
    bar.set_mesh(m)
    order = []
    for _ in range(3):
        bar.btn_worst.click()
        order.append(bar.element)
    assert order == [1, 0, 1]


def test_a_see_through_model_ends_with_the_bar(viewer):
    m = _tet_mesh()
    _shown(m, viewer)
    bar = ElementBar(viewer)
    bar.set_mesh(m)
    bar.show_node(0)
    bar.chk_ghost.setChecked(True)
    assert viewer.scene.surf_actor.GetProperty().GetOpacity() < 0.5
    bar.clear()
    assert viewer.scene.surf_actor.GetProperty().GetOpacity() == 1.0 and not viewer.scene.el_actor.GetVisibility()


# ---------------------------------------------------------------------------------------------------- the tables
def test_where_a_row_is():
    assert place_of({"node": 5, "case": "LC1", "value": 1.0}) == {"node": 5, "case": "LC1"}
    assert place_of({"element": 0, "field": "T [degC]"}) == {"element": 0, "field": "T [degC]"}
    assert place_of({"node": "A"}) is None and place_of({"node": True}) is None and place_of({"nodes": 5}) is None      # a frame, a count
    out = {"analysis": "A", "elements": 9, "cases": {"LC1": {"eta": 0.1, "worst": [{"element": 3, "eta_e": 2.0, "centroid": [1.0, 2.0, 3.0]}]},
                                                     "LC2": {"eta": 0.2, "worst": []}}}
    assert place_rows(out) == [{"item": "LC1", "element": 3, "eta_e": 2.0, "centroid": [1.0, 2.0, 3.0]}]
    assert place_rows({"node": 7, "extreme": 1.5, "governing_cases": [{"case": "a", "nodes": 3}]}) == [{"node": 7, "extreme": 1.5}]


@pytest.fixture
def dialog(qapp, tmp_path):
    s = Session(workdir=tmp_path)
    s.run("add_analysis", name="A", type="static")
    made = []

    def make(cmd, out):
        d = CommandRunnerDialog(s, cmd, "A")
        s.run = lambda *a, **k: out
        got = []
        d.placeChosen.connect(lambda place, zoom: got.append((place, zoom)))
        made.append(d)
        d.show()
        d.run_command()
        return d, got
    yield make
    for d in made:
        d.close()
    s.close()


def test_a_row_of_the_hot_spots_leads_to_its_node(dialog):
    spots = [{"rank": i + 1, "node": n, "xyz": [1.0, 2.0, 3.0], "value": 5.0 - i} for i, n in enumerate((918, 37))]
    d, got = dialog("hotspots", {"analysis": "A", "case": "LC1", "field": "von Mises [MPa]", "time_s": 0.5, "spots": spots})
    assert not got and not d.tabs.isTabVisible(d._places_tab) and "Click a row" in d.lbl_place.text() and d.lbl_place.isVisible()
    assert d.table.item(1, 1).text() == "37" and d.table.item(1, 1).font().underline() and not d.table.item(1, 0).font().underline()
    d.table.setCurrentCell(1, 3)
    place = {"analysis": "A", "case": "LC1", "field": "von Mises [MPa]", "time_s": 0.5, "node": 37, "mesh_key": ""}
    assert got == [(place, False)]
    d.table.cellDoubleClicked.emit(0, 0)
    assert got[-1] == ({**place, "node": 918}, True)
    d.say_place("no")
    assert d.lbl_place.text() == "no"


def test_the_elements_of_the_error_estimate_have_a_table(dialog):
    worst = [{"element": 224, "eta_e": 2.5, "centroid": [1.0, 2.0, 3.0], "part": "P"}]
    d, got = dialog("error_estimate", {"analysis": "A", "elements": 435, "cases": {"LC1": {"eta": 0.05, "worst": worst}}})
    assert d.tabs.isTabVisible(d._places_tab) and d.tabs.currentWidget() is d.table and "Places in the model" in d.lbl_place.text()
    d.table.setCurrentCell(0, 0)
    assert not got                                                                          # a load case is no place
    d.tbl_places.setCurrentCell(0, 0)
    assert got == [({"analysis": "A", "element": 224, "mesh_key": ""}, False)]


def test_a_result_without_places_has_no_hint(dialog):
    d, _ = dialog("hotspots", {"rows": [{"nodes": 3, "value": 1.0}]})
    assert not d.lbl_place.isVisible() and not d.tabs.isTabVisible(d._places_tab)


def test_the_node_of_a_maximum_in_the_result_panel(qapp):
    p, got = ResultsPanel(), []
    p.placeChosen.connect(lambda place, zoom: got.append((place, zoom)))
    p.set_overview({"analysis": "A", "kind": "static", "cases": ["LC1"], "times": [0.0, 1.0], "extremes": [
        {"case": "LC1", "field": "T [degC]", "min": 0.0, "max": 9.0, "min_node": 1, "max_node": 12, "max_time_s": 1.0}]})
    p.tbl_extremes.cellClicked.emit(0, 1)
    assert not got                                                                          # the row only chooses the case and the field
    p.tbl_extremes.cellClicked.emit(0, NODE_COLUMN)
    p.tbl_extremes.cellDoubleClicked.emit(0, 0)
    assert got == [({"node": 12, "time_s": 1.0}, False), ({"node": 12, "time_s": 1.0}, True)]


def test_the_check_offers_its_worst_element(qapp):
    items = [{"level": "warning", "item": "analysis 'A'", "message": "no load"},
             {"level": "error", "item": "mesh 'default'", "message": "6 of 9 elements are inverted; worst element 41 at (1, 2, 3), Jacobian ratio -1"},
             {"level": "warning", "item": "mesh 'default'", "message": "2 elements are poor; worst element 7 at (1, 2, 3), Jacobian ratio 0.05"}]
    d = CheckDialog("A", items, solving=False)
    d.btn_show.click()
    assert d.element == 41 and d.result() == 0
    d = CheckDialog("A", items, solving=True)
    d.table.selectRow(2)
    d.btn_show.click()
    assert d.element == 7
    assert not hasattr(CheckDialog("A", items[:1], solving=False), "btn_show")
