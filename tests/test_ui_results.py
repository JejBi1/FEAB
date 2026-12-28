"""Result widgets offscreen: the result panel (tables, selection signals), the plots (probe curves, bolt forces, time history)
and the animation (mode sine cycle, time steps, play / stop, slider).

A 10 x 10 x 60 mm bar on a structured tet10 mesh: static (2 cases), modal (5 modes), harmonic with a probe (modal basis),
transient step load."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest

pytest.importorskip("vtkmodules.vtkRenderingCore")
pytest.importorskip("PySide6.QtWidgets")

from PySide6.QtWidgets import QApplication

from feab.app.results_api import describe
from feab.ui.animation import AnimationBar, ResultAnimation, ramp_factor, sine_factor, step_of_phase
from feab.ui.plots import CurvePlot, PlotsWidget, axis_label, bolt_series, history_series, probe_series
from feab.ui.results_panel import ResultsPanel, fmt
from feab.ui.scene import surface_triangles
from feab.ui.viewer import VtkViewer
from tests.test_results_api import solved_bar


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication(["feab-test"])


@pytest.fixture(scope="module")
def sess(tmp_path_factory):
    s = solved_bar(tmp_path_factory.mktemp("widgets"), harmonic=True)
    yield s
    s.close()


@pytest.fixture
def viewer(app, sess):
    v = VtkViewer()
    v.scene.set_surface(surface_triangles(sess._mesh))
    yield v
    v.deleteLater()


def view_of(sess, name):
    return describe(sess.results(name), sess._mesh.n_nodes)


# ------------------------------------------------------------------------------------------------ result panel
def test_panel_static_tables_and_signals(app, sess):
    p = ResultsPanel()
    assert not p.tabs.isTabVisible(0) and p.lbl_status.text() == "No result."
    assert p.load(sess, "Static") is True
    assert p.tabs.isTabVisible(p._tabs["extremes"]) and p.tabs.isTabVisible(p._tabs["reactions"]) and p.tabs.isTabVisible(p._tabs["safety"])
    assert not p.tabs.isTabVisible(p._tabs["modes"]) and not p.tabs.isTabVisible(p._tabs["warnings"])
    res = sess.results("Static")
    nf = len(describe(res).fields)
    assert p.tbl_extremes.rowCount() == nf * 2
    rows = {(p.tbl_extremes.item(r, 0).text(), p.tbl_extremes.item(r, 1).text()): r for r in range(p.tbl_extremes.rowCount())}
    r = rows[("Press", "von Mises stress [MPa]")]
    assert float(p.tbl_extremes.item(r, 3).text()) == pytest.approx(res.vm[:, 1].max(), rel=1e-4)
    assert int(p.tbl_extremes.item(r, 4).text()) == int(np.argmax(res.vm[:, 1]))
    assert p.tbl_reactions.rowCount() == 2 and p.tbl_reactions.item(0, 1).text() == "F5"
    assert p.tbl_balance.rowCount() == 2 and p.tbl_balance.item(0, 5).text() == "ok"
    assert p.tbl_safety.rowCount() == 2 and p.tbl_safety.item(0, 1).text() == "Box" and p.tbl_safety.item(0, 4).text() == "235"
    n_re = float(p.tbl_safety.item(0, 5).text())
    assert n_re == pytest.approx(235.0 / res.vm[:, 0].max(), rel=1e-2)
    assert "equilibrium ok" in p.lbl_status.text()
    got = []
    p.caseSelected.connect(lambda k: got.append(("case", k)))
    p.fieldSelected.connect(lambda f: got.append(("field", f)))
    p.tbl_extremes.selectRow(r)
    assert ("case", 1) in got and ("field", "von Mises [MPa]") in got
    got.clear()
    p.tbl_safety.selectRow(0)
    assert got == [("case", 0)]
    p.clear()
    assert p.tbl_extremes.rowCount() == 0 and p.lbl_status.text() == "No result."


def test_panel_modes_warnings_and_failed_balance(app, sess):
    p = ResultsPanel()
    p.load(sess, "Modal")
    assert p.tabs.isTabVisible(p._tabs["modes"]) and not p.tabs.isTabVisible(p._tabs["safety"]) and p.tabs.currentIndex() == p._tabs["modes"]
    assert p.tbl_modes.rowCount() == 5 and p.tbl_modes.horizontalHeaderItem(1).text() == "f [Hz]"
    f0 = sess.results("Modal").frequencies[0]
    assert float(p.tbl_modes.item(0, 1).text()) == pytest.approx(f0, rel=1e-4)
    modes = []
    p.modeSelected.connect(modes.append)
    cases = []
    p.caseSelected.connect(cases.append)
    p.tbl_modes.selectRow(3)
    assert modes == [3] and cases == [3]
    ov = {"analysis": "X", "kind": "static", "cases": ["a"], "times": None, "extremes": [], "safety": [], "modes": [],
          "reactions": [{"case": "a", "support": "S", "components": ["Fx", "Fy", "Fz"], "values": [1.0, 2.0, 3.0]}],
          "balance": [{"case": "a", "sum": [1.0, 2.0, 3.0], "imbalance": 0.5, "ok": False}],
          "warnings": ["w1", "w2"]}
    p._set_status({**ov, "balance": [{"case": "a", "sum": [1.0, 2.0, 3.0], "imbalance": None, "ok": None}]}, [])
    assert "equilibrium not checked" in p.lbl_status.text() and "equilibrium ok" not in p.lbl_status.text()
    p.set_overview(ov)
    assert p.tabs.isTabVisible(p._tabs["warnings"]) and p.tabs.tabText(p._tabs["warnings"]) == "Warnings (2)"
    assert p.txt_warnings.toPlainText() == "w1\nw2" and "EQUILIBRIUM CHECK FAILED" in p.lbl_status.text()
    assert p.tbl_balance.item(0, 5).text() == "CHECK" and not p.tabs.isTabVisible(p._tabs["extremes"])
    assert p.load(sess, "Trans") is True
    assert p.tbl_extremes.item(0, 5).text() != "-"                                # a time result shows the time of the maximum
    p.set_overview({**ov, "extremes": [{"case": "a", "field": "life_blocks", "min": None, "max": None, "min_node": -1, "max_node": -1}]})
    shown = []
    p.placeChosen.connect(lambda place, zoom: shown.append(place))
    p._on_node(0)
    assert p.tbl_extremes.item(0, 4).text() == "-" and not shown                  # no value anywhere: no node to show
    sess.run("add_analysis", name="Unsolved", type="static")
    assert p.load(sess, "Unsolved") is False and p.tbl_extremes.rowCount() == 0
    assert fmt(None) == "-" and fmt(float("nan")) == "-" and fmt(1234.56789) == "1234.6"


# ------------------------------------------------------------------------------------------------ plots
def test_probe_series_of_complex_vector_curves():
    data = {"probe": "P", "kind": "harmonic", "axis": "frequency_Hz", "values": [10.0, 20.0, 30.0],
            "curves": {"u_mm": {"unit": "mm", "components": ["x", "y", "z"],
                                "cases": {"A": {"magnitude": [[1, 2, 3], [4, 5, 6], [7, 8, 9]], "phase_deg": [[0, 0, 0], [10, 10, 10], [20, 20, 20]]},
                                          "B": {"magnitude": [[1, 1, 1]] * 3, "phase_deg": [[5, 5, 5]] * 3}}},
                       "input_g": {"unit": "g", "components": None, "cases": {"A": [1.0, 1.0, 1.0], "B": [2.0, 2.0, 2.0]}}}}
    d = probe_series(data)
    assert d["keys"] == ["u_mm", "input_g"] and set(d["series"]) == {"A x", "A y", "A z", "B x", "B y", "B z"}
    assert np.array_equal(d["series"]["A y"], [2, 5, 8]) and d["xlabel"] == "frequency [Hz]" and d["ylabel"] == "Displacement [mm]"
    ph = probe_series(data, "u_mm", phase=True)
    assert np.array_equal(ph["series"]["A x"], [0, 10, 20]) and ph["ylabel"] == "phase [°]"
    sc = probe_series(data, "input_g")
    assert set(sc["series"]) == {"A", "B"} and np.array_equal(sc["series"]["B"], [2, 2, 2])
    spectrum = {"probe": "P", "kind": "spectrum", "axis": "", "values": [], "curves": {"acc_g": {"unit": "g", "components": ["x"], "cases": {"A": [[3.0]]}}}}
    d = probe_series(spectrum)
    assert d["xlabel"] == "peak" and len(d["x"]) == 1
    with pytest.raises(ValueError):
        probe_series({"curves": {}})
    assert axis_label("time_s") == "time [s]" and axis_label("") == "peak"


def test_bolt_and_history_series():
    comps = ["N", "Vy", "Vz", "T", "My_head", "Mz_head", "My_nut", "Mz_nut", "F_clamp"]
    a = np.arange(27, dtype=float).reshape(3, 9)
    data = {"bolt": "B1", "kind": "transient", "axis": "time_s", "values": [0.0, 1.0, 2.0], "components": comps,
            "units": ["N"] * 9, "cases": {"C": a.tolist()}}
    d = bolt_series(data)
    assert list(d["series"]) == ["Axial force N", "Clamp force"]
    assert np.array_equal(d["series"]["Clamp force"], a[:, 8]) and d["xlabel"] == "time [s]"
    assert list(bolt_series(data, ("Vy",))["series"]) == ["Shear force Vy"]
    out = {"point": [1.0, 2.0, 3.0], "times": [0.0, 1.0], "history": {"S": {"Uz [mm]": [0.0, 2.0], "|U| [mm]": [0.0, 3.0]}}}
    h = history_series(out, "|U| [mm]")
    assert h["xlabel"] == "time [s]" and np.array_equal(h["series"]["Displacement |U| [mm]"], [0.0, 3.0])
    assert "[1.0, 2.0, 3.0]" in h["title"]
    with pytest.raises(ValueError, match="history"):
        history_series({"point": [0, 0, 0]})


def test_curve_plot_series_points(app):
    cp = CurvePlot()
    cp.set_series([1.0, 10.0, 100.0], {"a": [1.0, 4.0, 9.0], "b": [0.0, 1.0, 2.0]}, "f [Hz]", "u [mm]", "T", logx=True, logy=True)
    assert cp.series_names() == ["a", "b"] and np.array_equal(cp.series_points("a"), [[1, 1], [10, 4], [100, 9]])
    assert np.array_equal(cp.series_points("b"), [[10, 1], [100, 2]])               # y = 0 does not exist on a log axis
    assert cp.title() == "T"
    cp.set_series([0.0, 1.0], {"c": [3.0, 3.0]})
    assert cp.series_names() == ["c"]
    cp.set_series([], {})
    assert cp.series_names() == []
    cp.resize(500, 300)
    assert cp.save_png(os.devnull) in (True, False)


def test_plots_widget_probe_and_history(app, sess, tmp_path):
    w = PlotsWidget()
    w.resize(600, 400)
    w.set_session(sess, "H")
    assert w.sources == ["Probe"] and w.cmb_item.currentText() == "Tip" and w.plot.series_names()
    r = sess.results("H")
    assert w.plot.title() == "Probe Tip: Displacement" and w.cmb_qty.shown_text() == "Displacement [mm]"
    assert w.cmb_qty.sizeHint().width() > w.cmb_qty.fontMetrics().horizontalAdvance("Displacement [mm]")      # filled later than shown: not cut off
    mag = sess.run("probe_curves", analysis="H", probe="Tip", quantity="u_mm")["curves"]["u_mm"]["cases"]["Sine"]["magnitude"]
    assert np.allclose(w.plot.series_points("y")[:, 1], np.asarray(mag)[:, 1])
    assert np.allclose(w.plot.series_points("y")[:, 0], r.frequencies)
    w.cmb_qty.setCurrentText("acc_g")
    w.refresh()
    assert w.plot.title() == "Probe Tip: Acceleration"
    w.chk_phase.setChecked(True)
    assert w.plot.ylabel() == "phase [°]"
    w.chk_phase.setChecked(False)
    titles = []
    w.plotted.connect(titles.append)
    w.show_probe("Tip", "transmissibility")
    assert titles[-1] == "Probe Tip: Transmissibility"
    assert w.plot.save_png(str(tmp_path / "plot.png"))
    w.set_session(sess, "Static")
    assert w.sources == [] and w.plot.series_names() == []
    w.set_session(sess, "Trans")
    assert w.sources == ["Point history"] and w.plot.series_names() == []
    got = []
    w.plotted.connect(got.append)
    w.set_point([5.0, 5.0, 60.0])
    tr = sess.results("Trans")
    assert len(w.plot.series_names()) == 1
    pts = w.plot.series_points(w.plot.series_names()[0])
    assert len(pts) == len(tr.times) and np.allclose(pts[:, 0], tr.times) and got and "at [5.0, 5.0, 60.0]" in got[-1]
    d = w.show_point_history([5.0, 5.0, 60.0], "Uy [mm]")
    name = w.plot.series_names()[0]
    assert d["ylabel"] == "Displacement Uy [mm]" and np.allclose(w.plot.series_points(name)[:, 1], d["series"][name])
    w.set_session(sess, "Unsolved-name-that-does-not-exist")
    assert w.sources == []


# ------------------------------------------------------------------------------------------------ animation
def shown(viewer):
    from vtkmodules.util.numpy_support import vtk_to_numpy
    return vtk_to_numpy(viewer.scene._pts.GetData()).copy()


def test_phase_functions():
    assert sine_factor(0.25) == pytest.approx(1.0) and sine_factor(0.75) == pytest.approx(-1.0) and sine_factor(0.0) == pytest.approx(0.0)
    assert ramp_factor(0.0) == pytest.approx(0.0) and ramp_factor(0.5) == pytest.approx(1.0) and ramp_factor(1.0) == pytest.approx(0.0)
    assert [step_of_phase(p, 4) for p in (0.0, 0.26, 0.5, 0.999, 1.0)] == [0, 1, 2, 3, 3]
    assert step_of_phase(0.5, 0) == 0


def test_mode_shape_animation_is_a_sine_of_the_shape(app, sess, viewer):
    view = view_of(sess, "Modal")
    anim = ResultAnimation(viewer)
    assert anim.mode is None and anim.play() is False
    anim.set_result(view, 1)
    assert anim.mode == "mode"
    nodes = sess._mesh.nodes
    disp = view.displacement(1)
    scale = anim._scale
    assert scale > 0
    anim.show_phase(0.25)
    assert np.allclose(shown(viewer), nodes + scale * disp)
    anim.show_phase(0.75)
    assert np.allclose(shown(viewer), nodes - scale * disp)
    anim.show_phase(0.0)
    assert np.allclose(shown(viewer), nodes) and viewer.scene.scale_actor.GetVisibility()        # the scale stays labelled at 0
    events = []
    anim.playingChanged.connect(events.append)
    frames = []
    anim.frameShown.connect(lambda ph, st: frames.append((ph, st)))
    assert anim.play() is True and anim.playing
    anim.set_speed(2.0)
    anim.tick(0.1)
    assert anim.phase == pytest.approx(0.1 * 2.0 / anim.cycle_seconds) and frames[-1][1] == -1
    ph = anim.phase
    anim.tick(0.1)
    assert anim.phase == pytest.approx(ph + 0.1)
    anim.stop()
    assert not anim.playing and events == [True, False]
    assert np.allclose(shown(viewer), nodes + scale * disp)                                       # at rest: full amplitude
    anim.toggle()
    assert anim.playing
    anim.set_result(view, 0)                                                                      # a new result stops it
    assert not anim.playing
    anim.set_speed(1e9)
    assert anim.speed == 20.0


def test_static_deformation_animation_ramps(app, sess, viewer):
    view = view_of(sess, "Static")
    anim = ResultAnimation(viewer)
    anim.set_result(view, 0, scale_mult=2.0)
    assert anim.mode == "static"
    anim.show_phase(0.5)
    assert np.allclose(shown(viewer), sess._mesh.nodes + anim._scale * view.displacement(0))
    anim.show_phase(0.0)
    assert np.allclose(shown(viewer), sess._mesh.nodes)


def test_time_animation_steps_through_the_output_times(app, sess, viewer):
    view = view_of(sess, "Trans")
    tr = sess.results("Trans")
    anim = ResultAnimation(viewer)
    anim.set_result(view, 0, "von Mises [MPa]")
    assert anim.mode == "time" and view.n_steps == len(tr.times)
    sc = viewer.scene
    sc.set_legend(range=(1.0, 2.0))
    anim.play()
    lo, hi = view.value_range("von Mises [MPa]", 0)
    assert sc.legend_opts["range"] == (lo, hi)                                                    # fixed over all times while it runs
    anim.show_phase(0.5)
    j = step_of_phase(0.5, view.n_steps)
    assert np.allclose(sc._surf_values, tr.vm[:, j, 0])
    assert f"step {j + 1} / {view.n_steps}" in sc.time_actor.GetInput() and sc.time_actor.GetVisibility()
    assert np.allclose(shown(viewer), sess._mesh.nodes + anim._scale * tr.U[:, :, j, 0])
    anim.stop()
    assert sc.legend_opts["range"] == (1.0, 2.0)                                                  # the user's range is back
    assert np.allclose(sc._surf_values, tr.vm[:, -1, 0])                                          # at rest: the last output time
    anim.show_step(2)
    assert np.allclose(sc._surf_values, tr.vm[:, 2, 0]) and anim.step == 2
    # the same scale factor at every output time (that of the largest displacement)
    big = max(range(view.n_steps), key=lambda s: np.linalg.norm(tr.U[:, :, s, 0], axis=1).max())
    from feab.ui.scene import auto_scale
    assert anim._scale == pytest.approx(auto_scale(sess._mesh.nodes, tr.U[:, :, big, 0]))
    assert anim.cycle() >= 2.0


def test_harmonic_result_pulses_its_amplitude(app, sess, viewer):
    view = view_of(sess, "H")
    anim = ResultAnimation(viewer)
    anim.set_result(view, 0, "von_mises_MPa")
    assert anim.mode == "pulse" and anim._disp is None
    amp = view.field("von_mises_MPa", 0)
    anim.show_phase(0.5)
    assert np.allclose(viewer.scene._surf_values, amp)
    anim.show_phase(0.0)
    assert np.allclose(viewer.scene._surf_values, 0.0)
    anim.play()
    assert viewer.scene.legend_opts["range"] == (min(0.0, amp.min()), amp.max())
    anim.stop()
    assert viewer.scene.legend_opts["range"] is None


def test_animation_bar_follows_the_result(app, sess, viewer):
    anim = ResultAnimation(viewer)
    bar = AnimationBar(anim)
    assert not bar.btn.isEnabled() and bar.slider.isHidden()
    anim.set_result(view_of(sess, "Modal"), 0)
    assert bar.btn.isEnabled() and bar.slider.isHidden()
    bar.btn.click()
    assert anim.playing and bar.btn.text() == "Stop"
    bar.btn.click()
    assert not anim.playing and bar.btn.text() == "Play"
    bar.spn.setValue(3.0)
    assert anim.speed == 3.0
    tview = view_of(sess, "Trans")
    anim.set_result(tview, 0, "von Mises [MPa]")
    assert not bar.slider.isHidden() and bar.slider.maximum() == tview.n_steps - 1 and bar.slider.value() == tview.n_steps - 1
    bar.slider.setValue(3)                                                                         # the slider shows an output time
    assert anim.step == 3 and np.allclose(viewer.scene._surf_values, sess.results("Trans").vm[:, 3, 0])
    assert "(4/" in bar.lbl.text()
    anim.play()
    anim.tick(0.3)
    assert bar.slider.value() == anim.view.step_index(step_of_phase(anim.phase, tview.n_steps))
    bar.slider.setValue(1)                                                                         # touching the slider stops it
    assert not anim.playing
    anim.set_result(None)
    assert not bar.btn.isEnabled()


def test_the_plies_of_a_laminate_have_a_table(app):
    from feab.ui.result_names import legend_text, quantity_text
    p = ResultsPanel()
    ply = {"case": "Tip", "part": "P", "ply": 1, "material": "CFRP", "angle": 45.0, "criterion": "tsai_wu", "sigma_1_MPa": 120.0, "sigma_2_MPa": 3.0,
           "tau_12_MPa": 1.5, "reserve": 2.5}
    p.set_overview({"analysis": "A", "kind": "static", "cases": ["Tip"], "plies": [ply, {**ply, "ply": 2, "reserve": 0.8}, {**ply, "ply": 3, "reserve": None}]})
    assert p.tabs.isTabVisible(p._tabs["plies"]) and p.tbl_plies.rowCount() == 3 and "Tsai-Wu" in p.lbl_plies.text()
    assert [p.tbl_plies.item(i, 8).text() for i in range(3)] == ["2.5", "0.8", "-"]
    assert p.tbl_plies.item(0, 8).foreground() != p.tbl_plies.item(1, 8).foreground()
    p.set_overview({"analysis": "A", "kind": "static", "cases": ["Tip"]})
    assert not p.tabs.isTabVisible(p._tabs["plies"])
    assert quantity_text("Sxx top [MPa]") in ("Stress Sxx, top face [MPa]", "Napětí Sxx, horní plocha [MPa]")
    assert legend_text("Sxx bottom [MPa]") in ("Sxx, bottom face [MPa]", "Sxx, spodní plocha [MPa]")
