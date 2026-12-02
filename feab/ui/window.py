"""Main desktop window for FEAB (`MainWindow`) driving a `feab.app.Session` via `session.run(...)`.

Layout: the model tree (left dock), the 3D view (centre: face picking, probe mode, setup markers, results) with the animation
bar, the inspector (right dock: the form of the selected item), the result tables / plots / raw summary (bottom dock) and
three toolbars (project and run, view, result display with the legend). Background jobs (mesh, solve) lock everything that
changes the project (`_update_enabled`)."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Callable

from PySide6.QtCore import QSettings, Qt, QTimer, QUrl
from PySide6.QtGui import QAction, QDesktopServices, QKeySequence
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDockWidget,
    QDoubleSpinBox,
    QFileDialog,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QMainWindow,
    QMenu,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QTabWidget,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from feab.app.checks import worst_level
from feab.app.preview import cached_preview_of
from feab.app.results_api import describe
from feab.app.session import CommandError, Session
from feab.mesh.preview import preview_key
from feab.model import DEFAULT_MESH, SchemaError, dump
from feab.ui.animation import AnimationBar, ResultAnimation
from feab.ui.checks_dialog import CheckDialog
from feab.ui.forms import SchemaForm
from feab.ui.inspector import FEATURE_KINDS, Inspector
from feab.ui.jobs import Job, JobBar, JobResult
from feab.ui.materials import MaterialDialog
from feab.ui.plots import PlotsWidget
from feab.ui.projectfile import RecentFiles, project_signature
from feab.ui.report_dialog import ReportDialog
from feab.ui.results_panel import ResultsPanel
from feab.ui import i18n
from feab.ui.scene import frame_lines, probe_text, selection_faces, setup_markers, surface_triangles
from feab.ui.tree import ModelTree
from feab.ui.viewer import VtkViewer

ANALYSIS_KEYED = {"analysis", "supports", "loads", "connections", "probes", "links", "results"}       # key = the analysis name


class CalculatorDialog(QDialog):
    """An analytic calculator (command `calculate`): the form of its kind, the result as JSON under it."""

    def __init__(self, session: Session, kinds: dict, kind: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.session, self.kind = session, kind
        self.setWindowTitle(i18n.tr("Calculator: {kind}", kind=kind))
        self.resize(520, 640)
        lay = QVBoxLayout(self)
        self.form = SchemaForm(kinds[kind])
        scroll = QScrollArea(self)
        scroll.setWidgetResizable(True)
        scroll.setWidget(self.form)
        lay.addWidget(scroll, 3)
        self.btn = QPushButton("Calculate", self)
        self.btn.clicked.connect(lambda _=False: self.calculate())
        lay.addWidget(self.btn)
        self.out = QPlainTextEdit(self)
        self.out.setReadOnly(True)
        lay.addWidget(self.out, 2)
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close, self)
        box.rejected.connect(self.reject)
        lay.addWidget(box)

    def calculate(self) -> dict | None:
        try:
            out = self.session.run("calculate", kind=self.kind, **self.form.values())
        except (CommandError, SchemaError, ValueError) as e:
            self.out.setPlainText(str(e))
            return None
        self.out.setPlainText(json.dumps(out, indent=2, default=str))
        return out


class MainWindow(QMainWindow):
    """FEAB window: model tree, inspector, 3D view with face picking / probe / setup markers / results, result tables."""

    def __init__(self, session: Session | None = None, parent: QWidget | None = None, settings: QSettings | None = None) -> None:
        super().__init__(parent)
        self.session = session or Session()
        self.recent = RecentFiles(settings)
        self._saved_sig = project_signature(self.session.project_data())     # the project as it is in its file (or new)
        self._job: Job | None = None
        self._close_when_done = False
        self._picked: list[int] = []                         # faces, geometry curves and points picked in the view
        self._picked_edges: list[int] = []
        self._picked_points: list[int] = []
        self._highlight: list[int] = []                      # what the view marks: faces, curves, points
        self._hl_curves: list[int] = []
        self._hl_points: list[int] = []
        self._surf: dict | None = None
        self._surf_src: tuple | None = None                  # what _surf shows: ("mesh", key, n) or ("preview", key)
        self._surf_mesh_name = ""                            # the named mesh of a mesh surface
        self._surf_mesh = None                               # its Mesh object (kept for the setup markers of a stale picture)
        self._preview = None                                  # feab.mesh.preview.Preview of the current geometry
        self._preview_failed = ""                             # key of a geometry whose preview failed (not tried again)
        self._shown: dict | None = None                       # the result on screen: analysis, res, view, mesh_key
        self._result_stale = False                            # ... and the model changed after it was made
        self._panel_key: tuple | None = None
        self.last_probe: dict | None = None                   # the last result of the probe mode (command probe_point)
        self._active_analysis: str = ""
        self._active_mesh: str = DEFAULT_MESH
        self._analysis_names: list[str] = [a.name for a in self.session.project_data().analyses]
        self._calcs = self.session.run("calculator_kinds")

        self.setWindowTitle("FEAB")
        self.resize(1280, 800)
        self._build_ui()
        self._build_menu()
        self.refresh_all()
        self._title_timer = QTimer(self)                      # edits made by forms and commands: the '*' follows within a second
        self._title_timer.setInterval(1000)
        self._title_timer.timeout.connect(self._update_title)
        self._title_timer.start()

    # -------------------------------------------------------------------------------- layout
    def _button(self, bar: QToolBar, label: str, slot: Callable[[], Any], *, busy: bool = True, tip: str = "",
                menu: QMenu | None = None, checkable: bool = False) -> QToolButton:
        """A text button of a toolbar (a QToolButton is as wide as its text); with `menu` it opens that menu."""
        btn = QToolButton()
        btn.setText(label)
        btn.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        btn.setCheckable(checkable)
        if menu is not None:
            btn.setMenu(menu)
            btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        else:
            btn.clicked.connect(lambda _=False, f=slot: f())
        if tip:
            btn.setToolTip(tip)
        bar.addWidget(btn)
        if busy:
            self._busy_widgets.append(btn)
        return btn

    def _build_ui(self) -> None:
        self._busy_widgets: list[QWidget] = []               # locked while a job runs
        self._busy_actions: list[QAction] = []

        # --- toolbar 1: project, add, run
        tb = QToolBar("Project", self)
        tb.setObjectName("tb_project")
        self.addToolBar(tb)
        self._button(tb, "New", self.new_project)
        self._button(tb, "Open", self.open_dialog)
        self._button(tb, "Save", self.save_project)
        self._button(tb, "Import STEP", self.import_step_dialog)
        tb.addSeparator()
        self.menu_add = QMenu("&Add", self)
        self.btn_add = self._button(tb, "Add", lambda: None, menu=self.menu_add,
                                    tip="Add a material, selection, mesh, analysis, support, load, ...")
        self._build_add_menu()
        tb.addSeparator()
        self.btn_mesh = self._button(tb, "Mesh", self.run_mesh)
        self.btn_mesh_all = self._button(tb, "Mesh all", self.run_mesh_all)
        self._button(tb, "Check", self.run_check, tip="Check the setup of the analysis (no solve)")
        self._button(tb, "Solve", self.run_solve)
        self._button(tb, "Report", self.run_report)

        # --- toolbar 2: view, probe, export
        self.addToolBarBreak()
        tv = QToolBar("View", self)
        tv.setObjectName("tb_view")
        self.addToolBar(tv)
        for label, orient in (("Fit", "fit"), ("Iso", "iso"), ("X", "x"), ("Y", "y"), ("Z", "z")):
            self._button(tv, label, lambda o=orient: self._set_view(o), busy=False)
        self.chk_edges = QCheckBox("Edges")
        self.chk_edges.setChecked(True)
        self.chk_edges.toggled.connect(self._on_edges)
        tv.addWidget(self.chk_edges)
        self.chk_setup = QCheckBox("Setup")
        self.chk_setup.setChecked(True)
        self.chk_setup.setToolTip("Show the supports, loads and connections of the analysis on the model")
        self.chk_setup.toggled.connect(lambda _on: self._update_setup())
        tv.addWidget(self.chk_setup)
        self.cmb_color = QComboBox()
        for mode in ("Part", "Face", "Result"):                  # shown translated, the data is the mode
            self.cmb_color.addItem(i18n.tr(mode), mode)
        self.cmb_color.currentIndexChanged.connect(lambda _i: self._on_color_mode(self.cmb_color.currentData()))
        tv.addWidget(QLabel(" Color "))
        tv.addWidget(self.cmb_color)
        tv.addSeparator()
        self.btn_probe = self._button(tv, "Probe", lambda: None, busy=False, checkable=True,
                                      tip="Click a point of the model to read the result there")
        self.btn_probe.toggled.connect(self._on_probe_toggled)
        self.menu_export = QMenu("&Export", self)
        self.act_shot = self.menu_export.addAction("Screenshot (PNG)...", lambda: self.export_screenshot())
        self.act_csv = self.menu_export.addAction("Results (CSV)...", lambda: self.export_results("csv"))
        self.act_vtu = self.menu_export.addAction("Results (VTU, ParaView)...", lambda: self.export_results("vtu"))
        self.btn_export = self._button(tv, "Export", lambda: None, menu=self.menu_export)

        # --- toolbar 3: what the result shows (field, case, scale) and the legend
        self.addToolBarBreak()
        tr = QToolBar("Result", self)
        tr.setObjectName("tb_result")
        self.addToolBar(tr)
        self.cmb_field = QComboBox()
        self.cmb_field.setFixedWidth(150)
        self.cmb_field.currentTextChanged.connect(self._on_field_changed)
        self.cmb_case = QComboBox()
        self.cmb_case.setFixedWidth(130)
        self.cmb_case.currentIndexChanged.connect(lambda _i: self.update_scene())
        self.spn_scale = QDoubleSpinBox()
        self.spn_scale.setRange(0.0, 100.0)
        self.spn_scale.setSingleStep(0.5)
        self.spn_scale.setValue(1.0)
        self.spn_scale.setPrefix(i18n.tr("deform x "))
        self.spn_scale.setFixedWidth(138)
        self.spn_scale.setToolTip("Deformation scale: multiple of the automatic one (10 % of the model size); 0 = undeformed")
        self.spn_scale.valueChanged.connect(lambda _v: self.update_scene())
        self.cmb_field.setToolTip("The field the surface is coloured with")
        self.cmb_case.setToolTip("The load case, mode or combination that is shown")
        for w in (self.cmb_field, self.cmb_case, self.spn_scale):
            tr.addWidget(w)
        tr.addSeparator()
        self.chk_auto = QCheckBox("Auto range")
        self.chk_auto.setChecked(True)
        self.spn_lo, self.spn_hi = QDoubleSpinBox(), QDoubleSpinBox()
        for s in (self.spn_lo, self.spn_hi):
            s.setRange(-1e15, 1e15)
            s.setDecimals(6)
            s.setKeyboardTracking(False)
            s.setFixedWidth(132)
            s.setEnabled(False)
            s.valueChanged.connect(lambda _v: self._on_legend_changed())
        self.spn_bands = QSpinBox()
        self.spn_bands.setRange(0, 32)
        self.spn_bands.setSpecialValueText(i18n.tr("smooth"))
        self.spn_bands.setFixedWidth(104)
        self.spn_bands.setPrefix(i18n.tr("bands "))
        self.spn_bands.setToolTip("Number of colour bands (smooth = continuous)")
        self.chk_minmax = QCheckBox("Min/Max")
        self.chk_undef = QCheckBox("Undeformed")
        self.chk_auto.toggled.connect(lambda _on: self._on_legend_changed())
        self.spn_bands.valueChanged.connect(lambda _v: self._on_legend_changed())
        self.chk_minmax.toggled.connect(lambda _on: self._on_legend_changed())
        self.chk_undef.toggled.connect(lambda on: self.viewer.set_undeformed(on))
        self.spn_lo.setPrefix(i18n.tr("min "))
        self.spn_hi.setPrefix(i18n.tr("max "))
        for w in (self.chk_auto, self.spn_lo, self.spn_hi, self.spn_bands, self.chk_minmax, self.chk_undef):
            tr.addWidget(w)
        self._result_widgets = [self.cmb_field, self.cmb_case, self.spn_scale, self.chk_auto, self.spn_bands, self.chk_minmax,
                                self.chk_undef]

        self.jobbar = JobBar(self)
        self.jobbar.cancelRequested.connect(self.cancel_job)
        self.statusBar().addPermanentWidget(self.jobbar)

        # --- the model tree and the inspector
        self.tree = ModelTree(self.session)
        self.tree.activated.connect(self._on_tree_activated)
        self.tree.editRequested.connect(self._on_edit_requested)
        self.tree.addRequested.connect(self.add_item)
        self.tree.modified.connect(self._on_tree_modified)
        self.tree.error.connect(lambda msg: self.statusBar().showMessage(msg, 8000))
        self.inspector = Inspector(self.session)
        self.inspector.modified.connect(self._on_inspector_modified)
        self.inspector.status.connect(lambda msg: self.statusBar().showMessage(msg, 5000))
        self.inspector.error.connect(lambda msg: self.statusBar().showMessage(msg, 8000))

        # --- the view with the pick bar and the animation bar
        self.viewer = VtkViewer(self)
        self.viewer.facePicked.connect(self._on_face_picked)
        self.viewer.edgePicked.connect(lambda c, shift: self._on_item_picked("edge", c, shift))
        self.viewer.vertexPicked.connect(lambda v, shift: self._on_item_picked("point", v, shift))
        self.viewer.pointProbed.connect(self._on_point_probed)
        self.anim = ResultAnimation(self.viewer, self)
        self.anim_bar = AnimationBar(self.anim)
        self.btn_pick_sel = QPushButton("Selection from the picked")
        self.btn_pick_sel.setEnabled(False)
        self.btn_pick_sel.clicked.connect(self._selection_from_picked)
        self.lbl_pick = QLabel("Click a face to pick (Shift adds)")
        self.cmb_pick = QComboBox()
        for mode, text in (("face", "Faces"), ("edge", "Edges"), ("point", "Points")):
            self.cmb_pick.addItem(i18n.tr(text), mode)
        self.cmb_pick.setToolTip(i18n.tr("What a click in the view picks: faces, geometry edges (curves) or geometry points"))
        self.cmb_pick.currentIndexChanged.connect(lambda _i: self.set_pick_mode(self.cmb_pick.currentData()))
        pick_bar = QHBoxLayout()
        pick_bar.setContentsMargins(4, 2, 4, 2)
        pick_bar.addWidget(self.cmb_pick)
        pick_bar.addWidget(self.lbl_pick, 1)
        pick_bar.addWidget(self.btn_pick_sel)
        center = QWidget()
        cv = QVBoxLayout(center)
        cv.setContentsMargins(0, 0, 0, 0)
        cv.addWidget(self.viewer, 1)
        cv.addWidget(self.anim_bar)
        cv.addLayout(pick_bar)
        self.setCentralWidget(center)

        # --- the result tables, the plots and the raw summary
        self.results_panel = ResultsPanel()
        self.results_panel.caseSelected.connect(self._select_case)
        self.results_panel.modeSelected.connect(self._select_case)
        self.results_panel.fieldSelected.connect(self._select_field)
        self.plots = PlotsWidget()
        self.txt_summary = QPlainTextEdit()
        self.txt_summary.setReadOnly(True)
        self.tabs_bottom = QTabWidget()
        self.tabs_bottom.addTab(self.results_panel, "Results")
        self.tabs_bottom.addTab(self.plots, "Plots")
        self.tabs_bottom.addTab(self.txt_summary, "Raw JSON")

        self.dock_tree = self._dock("Model", self.tree, Qt.DockWidgetArea.LeftDockWidgetArea, "dock_tree")
        self.dock_inspector = self._dock("Inspector", self.inspector, Qt.DockWidgetArea.RightDockWidgetArea, "dock_inspector")
        self.dock_results = self._dock("Results", self.tabs_bottom, Qt.DockWidgetArea.BottomDockWidgetArea, "dock_results")
        self.setCorner(Qt.Corner.BottomLeftCorner, Qt.DockWidgetArea.LeftDockWidgetArea)
        self.setCorner(Qt.Corner.BottomRightCorner, Qt.DockWidgetArea.RightDockWidgetArea)
        self.resizeDocks([self.dock_tree, self.dock_inspector], [270, 360], Qt.Orientation.Horizontal)
        self.resizeDocks([self.dock_results], [250], Qt.Orientation.Vertical)

    def _dock(self, title: str, widget: QWidget, area: Qt.DockWidgetArea, name: str) -> QDockWidget:
        d = QDockWidget(title, self)
        d.setObjectName(name)
        d.setWidget(widget)
        d.setFeatures(QDockWidget.DockWidgetFeature.DockWidgetMovable | QDockWidget.DockWidgetFeature.DockWidgetFloatable
                      | QDockWidget.DockWidgetFeature.DockWidgetClosable)
        self.addDockWidget(area, d)
        return d

    def _build_add_menu(self) -> None:
        m = self.menu_add
        m.addAction("Material...", self.add_material_dialog)
        m.addAction("Selection (from the picked faces)", self.add_selection_from_picked)
        m.addAction("Coordinate system", lambda: self.add_item("csys"))
        m.addAction("Mesh", lambda: self.add_item("mesh"))
        m.addAction("Analysis", lambda: self.add_item("analysis"))
        m.addSeparator()
        for kind, text in (("support", "Support"), ("load", "Load"), ("connection", "Connection"), ("probe", "Probe")):
            m.addAction(text, lambda k=kind: self.add_item(k))
        m.addAction("Load case (a new one)", lambda: self.add_item("load", new_case=True))

    # -------------------------------------------------------------------------------- project & run
    def open_project(self, path: str | Path) -> bool:
        """Open a project file (no question about unsaved changes: open_dialog and open_recent ask first)."""
        ok = self._run_cmd(lambda: self.session.run("open", path=str(path)), i18n.tr("Opened {path}", path=path))
        if ok:
            self.recent.add(path)
            self._saved_sig = project_signature(self.session.project_data())
            self._active_analysis, self._active_mesh = "", DEFAULT_MESH
            self._preview = None
            self._rebuild_recent_menu()
        else:
            self.recent.remove(path)
            self._rebuild_recent_menu()
        self._clear_picks()
        self._clear_inspector()
        self.refresh_all(reset_view=True, forget=True)
        return ok

    def open_dialog(self) -> None:
        if not self.maybe_save():
            return
        p, _ = QFileDialog.getOpenFileName(self, i18n.tr("Open FEAB Project"), "", "FEAB (*.feab.json *.json)")
        if p:
            self.open_project(p)

    def open_recent(self, path: str) -> None:
        if self.maybe_save():
            self.open_project(path)

    def new_project(self) -> None:
        """An empty project (after the question about unsaved changes)."""
        if self._job is not None or not self.maybe_save():
            return
        if self._run_cmd(lambda: self.session.run("new_project"), i18n.tr("New project")):
            self._saved_sig = project_signature(self.session.project_data())
            self._active_analysis, self._active_mesh = "", DEFAULT_MESH
            self._clear_picks()
            self._preview = None
            self._clear_inspector()
            self.refresh_all(reset_view=True, forget=True)

    def save_project(self) -> bool:
        if not self.session.path:
            return self.save_as_dialog()
        return self._saved(self._run_cmd(lambda: self.session.run("save"), i18n.tr("Saved")))

    def save_as_dialog(self) -> bool:
        p, _ = QFileDialog.getSaveFileName(self, i18n.tr("Save FEAB Project"), str(self.session.path or ""), "FEAB (*.feab.json)")
        if not p:
            return False
        if not p.lower().endswith(".json"):
            p += ".feab.json"
        return self._saved(self._run_cmd(lambda: self.session.run("save", path=p), i18n.tr("Saved {path}", path=p)))

    def _saved(self, ok: bool) -> bool:
        if ok:
            self._saved_sig = project_signature(self.session.project_data())
            if self.session.path:
                self.recent.add(self.session.path)
                self._rebuild_recent_menu()
            self._update_title()
        return ok

    def is_modified(self) -> bool:
        """The project differs from its file (or from the new empty project)."""
        return project_signature(self.session.project_data()) != self._saved_sig

    def maybe_save(self) -> bool:
        """Ask what to do with unsaved changes before they are lost; False = the user cancelled (or saving failed)."""
        if not self.is_modified():
            return True
        name = self.session.path.name if self.session.path else i18n.tr("the new project")
        box = QMessageBox.StandardButton
        ans = QMessageBox.question(self, "FEAB", i18n.tr("Save the changes of {name}?", name=name), box.Save | box.Discard | box.Cancel, box.Save)
        if ans == box.Save:
            return self.save_project()
        return ans == box.Discard

    def _update_title(self) -> None:
        name = self.session.path.name if self.session.path else i18n.tr("Untitled")
        self.setWindowTitle(f"{name}[*] - FEAB")
        mod = self.is_modified()
        if self.isWindowModified() != mod:
            self.setWindowModified(mod)

    def _build_menu(self) -> None:
        m = self.menuBar().addMenu("&File")
        for text, key, slot in (("&New", "Ctrl+N", self.new_project), ("&Open...", "Ctrl+O", self.open_dialog)):
            act = QAction(text, self)
            act.setShortcut(QKeySequence(key))
            act.triggered.connect(lambda _=False, f=slot: f())
            m.addAction(act)
            self._busy_actions.append(act)
        self.menu_recent = m.addMenu("Open &Recent")
        m.addSeparator()
        for text, key, slot in (("&Save", "Ctrl+S", self.save_project), ("Save &As...", "Ctrl+Shift+S", self.save_as_dialog),
                                ("&Import STEP...", "", self.import_step_dialog)):
            act = QAction(text, self)
            if key:
                act.setShortcut(QKeySequence(key))
            act.triggered.connect(lambda _=False, f=slot: f())
            m.addAction(act)
            self._busy_actions.append(act)
        m.addSeparator()
        m.addAction(self.act_shot)
        m.addAction(self.act_csv)
        m.addAction(self.act_vtu)
        m.addSeparator()
        quit_ = QAction("E&xit", self)
        quit_.triggered.connect(self.close)
        m.addAction(quit_)
        self._rebuild_recent_menu()
        self.menuBar().addMenu(self.menu_add)
        v = self.menuBar().addMenu("&View")
        for d in (self.dock_tree, self.dock_inspector, self.dock_results):
            v.addAction(d.toggleViewAction())
        v.addSeparator()
        lang = v.addMenu("&Language")
        for code, name in i18n.LANGUAGES.items():
            act = QAction(name, self, checkable=True)
            act.setChecked(code == i18n.language())
            act.triggered.connect(lambda _=False, c=code: self.set_language(c))
            lang.addAction(act)
        t = self.menuBar().addMenu("&Tools")
        t.addAction("&Calculators...", self.open_calculator_form)

    def set_language(self, code: str) -> None:
        """Save the language of the window; it applies from the next start (the texts are made when the window is built)."""
        from feab.ui.projectfile import LANGUAGE_KEY, default_settings
        default_settings().setValue(LANGUAGE_KEY, code)
        self.statusBar().showMessage(f"{i18n.LANGUAGES[code]}: " + ("platí od příštího spuštění" if code == "cs"
                                                                   else "applies from the next start"), 6000)

    def _rebuild_recent_menu(self) -> None:
        self.menu_recent.clear()
        paths = self.recent.paths()
        for i, p in enumerate(paths):
            act = QAction(f"&{i + 1}  {Path(p).name}", self)
            act.setToolTip(p)
            act.setStatusTip(p)
            act.triggered.connect(lambda _=False, q=p: self.open_recent(q))
            self.menu_recent.addAction(act)
        if not paths:
            none = QAction("(none)", self)
            none.setEnabled(False)
            self.menu_recent.addAction(none)
        else:
            self.menu_recent.addSeparator()
            clear = QAction("Clear list", self)
            clear.triggered.connect(lambda: (self.recent.clear(), self._rebuild_recent_menu()))
            self.menu_recent.addAction(clear)

    def import_step_dialog(self) -> None:
        p, _ = QFileDialog.getOpenFileName(self, i18n.tr("Import STEP"), "", "STEP (*.step *.stp)")
        if p:
            self._run_cmd(lambda: self.session.run("set_geometry", kind="step", path=p), i18n.tr("Geometry: {name}", name=Path(p).name))
            self._clear_picks()
            self.refresh_all(reset_view=True, forget=True)

    def run_mesh(self, name: str = "") -> None:
        """Mesh ONE named mesh: `name`, or the active mesh (the one of the selected analysis / mesh in the tree)."""
        name = name or self._active_mesh or DEFAULT_MESH
        self._start_job(Job.mesh(self.session, [name], self), lambda _r: self.refresh_all(reset_view=True))

    def run_mesh_all(self) -> None:
        """Mesh every named mesh of the project, one after the other."""
        self._start_job(Job.mesh(self.session, self.session.project_data().mesh_names(), self),
                        lambda _r: self.refresh_all(reset_view=True))

    def run_solve(self) -> None:
        """Solve the current analysis: mesh first when its mesh is not there (the checks of faces and parts need it), then
        check the setup (errors stop, warnings ask), then solve in the background."""
        name = self._current_analysis_name()
        if not name:
            return self.statusBar().showMessage(i18n.tr("Add or select an analysis first"), 4000)
        a = self.session.project_data().analysis(name)
        if not self.session.solves_project(a) and self.session.cached_mesh(a.mesh) is None and self._geometry_ready():
            def _then(res: JobResult) -> None:
                self.refresh_all(reset_view=True)
                if res.ok:
                    self._check_and_solve(name)
            self._start_job(Job.mesh(self.session, [a.mesh], self), _then)
            return
        self._check_and_solve(name)

    def _check_and_solve(self, name: str) -> None:
        try:
            items = self.session.run("check_setup", analysis=name)
        except (CommandError, SchemaError) as e:
            QMessageBox.warning(self, "FEAB", str(e))
            return
        if not self._confirm_checks(name, items):
            return
        self._start_job(Job.solve(self.session, name, self), lambda _r: self.refresh_all(show_result=True))

    def _confirm_checks(self, name: str, items: list[dict]) -> bool:
        """False when the solve must not start: an error, or a warning the user does not accept. Notes only go to the status bar."""
        level = worst_level(items)
        if level in ("error", "warning"):
            return CheckDialog(name, items, solving=True, parent=self).exec() == QDialog.DialogCode.Accepted
        if items:
            self.statusBar().showMessage(i18n.tr("{n} note(s) on the setup of {name!r} (button Check)", n=len(items), name=name), 5000)
        return True

    def run_report(self) -> None:
        """Choose what goes into the calculation report, write it and open it."""
        if not self.session.project_data().analyses:
            return self.statusBar().showMessage(i18n.tr("There is no analysis to report"), 4000)
        dlg = ReportDialog(self.session, self, self._current_analysis_name())
        if dlg.exec() != QDialog.DialogCode.Accepted:
            return
        if not dlg.analyses():
            return self.statusBar().showMessage(i18n.tr("Tick at least one analysis for the report"), 4000)
        self.write_report({**dlg.options(), "max_cases": dlg.max_cases()}, open_after=dlg.open_after())

    def write_report(self, options: dict, open_after: bool = False) -> dict | None:
        """The command `report` with the options, here in the GUI thread (the pictures are rendered with OpenGL)."""
        self.statusBar().showMessage(i18n.tr("Writing the report..."))
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            out = self.session.run("report", **options)
        except (CommandError, SchemaError, ValueError, OSError) as e:
            QMessageBox.warning(self, "FEAB", str(e))
            self.statusBar().showMessage(i18n.tr("Report failed: {e}", e=e), 8000)
            return None
        finally:
            QApplication.restoreOverrideCursor()
        msg = i18n.tr("Report written: {path}", path=out['pdf'] or out['html'])
        if out["problems"]:
            msg += i18n.tr(" ({n} problem(s): {first})", n=len(out['problems']), first=out['problems'][0])
        self.statusBar().showMessage(msg, 10000)
        if open_after:
            QDesktopServices.openUrl(QUrl.fromLocalFile(out["pdf"] or out["html"]))
        return out

    def run_check(self) -> None:
        """Show the check of the setup of the current analysis (every level, no solve)."""
        name = self._current_analysis_name()
        if not name:
            return self.statusBar().showMessage(i18n.tr("Add or select an analysis first"), 4000)
        try:
            items = self.session.run("check_setup", analysis=name)
        except (CommandError, SchemaError) as e:
            QMessageBox.warning(self, "FEAB", str(e))
            return
        CheckDialog(name, items, solving=False, parent=self).exec()

    def _geometry_ready(self) -> bool:
        """The geometry can be meshed (a STEP file exists, or boxes are given)."""
        g = self.session.project_data().geometry
        try:
            g.validate()
        except SchemaError:
            return False
        return g.kind != "step" or (self.session.base / g.path).is_file()

    # -------------------------------------------------------------------------------- background jobs
    def _start_job(self, job: Job, after: Callable[[JobResult], None]) -> bool:
        """Run a job; the tree, the inspector and the toolbar are locked until it ends. One job at a time."""
        if self._job is not None:
            job.deleteLater()
            return False
        self._job = job
        self._update_enabled()
        self.jobbar.attach(job)
        job.progress.connect(lambda text, _f: self.statusBar().showMessage(text))
        job.done.connect(lambda res, j=job: self._job_done(j, res, after))
        job.start()
        return True

    def _job_done(self, job: Job, res: JobResult, after: Callable[[JobResult], None]) -> None:
        self._job = None
        self._update_enabled()
        if res.cancelled:
            self.statusBar().showMessage(i18n.tr("{job}: cancelled", job=job.label), 6000)
        elif res.error:
            self.statusBar().showMessage(i18n.tr("Error: {e}", e=res.error), 8000)
            QMessageBox.warning(self, "FEAB", res.error)
        else:
            self.statusBar().showMessage(i18n.tr("{job}: done in {s:.1f} s", job=job.label, s=res.seconds), 5000)
        try:
            after(res)
        finally:
            job.deleteLater()
            if self._close_when_done:
                self._close_when_done = False
                QTimer.singleShot(0, self.close)

    def cancel_job(self) -> None:
        """Stop the running mesh / solve (the session starts a new compute worker at the next solve)."""
        if self._job is not None:
            self._job.cancel()

    @property
    def _thread(self):
        """The running job (None when idle); kept for scripts that wait for the end of a mesh or a solve."""
        return self._job

    def wait_idle(self, timeout_ms: int = 60_000) -> None:
        """Block (processing events) until the running job ends (used by automated tests)."""
        if self._job is not None:
            self._job.wait(timeout_ms)

    @property
    def _live(self) -> bool:
        """A result of the current model is on screen (nodal fields on a mesh)."""
        sh = self._shown
        return sh is not None and not self._result_stale and bool(sh["view"].cases) and sh["view"].kind != "none"

    def _update_enabled(self) -> None:
        """What can be used now. A job locks everything that changes the project (the tree, the inspector, the toolbar, the file
        menu, the probe and export of results); the display of a result (field, case, legend, view) stays usable."""
        busy = self._job is not None
        for w in (*self._busy_widgets, self.tree, self.inspector):
            w.setEnabled(not busy)
        for a in self._busy_actions:
            a.setEnabled(not busy)
        self.btn_pick_sel.setEnabled(not busy and self._any_picked())
        self.btn_probe.setEnabled(not busy and self._live)
        if self.btn_probe.isChecked() and not self.btn_probe.isEnabled():
            self.btn_probe.setChecked(False)
        for a in (self.act_csv, self.act_vtu):
            a.setEnabled(not busy and self._live)
        self.act_shot.setEnabled(not busy)
        has_view = self._shown is not None and bool(self._shown["view"].cases) and self._shown["view"].kind != "none"
        for w in self._result_widgets:
            w.setEnabled(has_view)
        for w in (self.spn_lo, self.spn_hi):
            w.setEnabled(has_view and not self.chk_auto.isChecked())
        self.cmb_color.setEnabled(True)

    def _run_cmd(self, fn: Callable[[], Any], ok_msg: str = "") -> bool:
        try:
            fn()
        except (CommandError, SchemaError, ValueError, OSError) as e:
            QMessageBox.warning(self, "FEAB", str(e))
            self.statusBar().showMessage(str(e), 6000)
            return False
        if ok_msg:
            self.statusBar().showMessage(ok_msg, 4000)
        return True

    # -------------------------------------------------------------------------------- tree, inspector, adding
    def _current_analysis_name(self) -> str:
        names = [a.name for a in self.session.project_data().analyses]
        if self._active_analysis in names:
            return self._active_analysis
        return names[0] if names else ""

    def _fix_active(self) -> None:
        """The active analysis / mesh after an edit: a renamed analysis stays active (same place in the list), a deleted one
        gives way to the first."""
        p = self.session.project_data()
        names = [a.name for a in p.analyses]
        if self._active_analysis and self._active_analysis not in names:
            old = self._analysis_names
            i = old.index(self._active_analysis) if self._active_analysis in old else -1
            self._active_analysis = names[i] if (0 <= i < len(names) and len(names) == len(old)) else ""
        if not self._active_analysis and names:
            self._active_analysis = names[0]
        self._analysis_names = names
        if self._active_mesh not in p.mesh_names():
            self._active_mesh = DEFAULT_MESH

    def _on_tree_activated(self, kind: str, key: Any) -> None:
        """The current item of the tree changed: it becomes the active analysis / mesh and its form opens in the inspector."""
        analysis = ""
        if kind in ANALYSIS_KEYED:
            analysis = str(key)
        elif kind in ("support", "load", "connection", "probe", "case", "link", "result") and isinstance(key, tuple):
            analysis = key[0]
        p = self.session.project_data()
        if analysis and any(a.name == analysis for a in p.analyses):
            changed = analysis != self._active_analysis
            self._active_analysis = analysis
            self._active_mesh = p.analysis(analysis).mesh
            if changed:
                self._update_mesh_buttons()
                self._load_results_if_ready()
                self.update_scene()
                self._update_setup()
                self._update_results_panel()
                self._update_summary()
                self._update_enabled()
            if kind in ("case", "result") and isinstance(key, tuple) and key[1] in [self.cmb_case.itemText(i) for i in range(self.cmb_case.count())]:
                self.cmb_case.setCurrentText(key[1])
                if kind == "result" and self._live:
                    self.cmb_color.setCurrentText("Result")
        elif kind == "mesh":
            self._active_mesh = str(key)
            self._update_mesh_buttons()
            self.update_scene()
        elif kind == "selection":
            mesh = self.session.cached_mesh(self._active_mesh)
            if mesh is not None:
                sel = self.session.project_data().selection(key)
                self._highlight = selection_faces(mesh, sel) if (sel.faces or not (sel.edges or sel.points)) else []
                self._hl_curves, self._hl_points = list(sel.edges), list(sel.points)
                self.viewer.scene.highlight_faces(self._highlight)
                self.viewer.scene.highlight_curves(self._hl_curves)
                self.viewer.scene.highlight_vertices(self._hl_points)
                self.viewer.render()
        self.inspector.show_item(kind, key)

    def _clear_inspector(self) -> None:
        self.inspector.clear()
        self.inspector.current = None

    def _on_edit_requested(self, kind: str, key: Any) -> None:
        self.inspector.show_item(kind, key)
        self.dock_inspector.show()

    def add_item(self, kind: str, key: Any = "", *, new_case: bool = False) -> None:
        """Open the form of a new item in the inspector (kind: material | selection | mesh | analysis | support | load |
        connection | probe; a feature belongs to the analysis `key`, else to the active one). A material has its own dialog."""
        if kind == "material":
            return self.add_material_dialog()
        initial = None
        if kind in FEATURE_KINDS:
            key = key or self._current_analysis_name()
            if not key:
                return self.statusBar().showMessage(i18n.tr("Add an analysis first"), 4000)
            if kind == "load" and new_case:
                a = self.session.project_data().analysis(key)
                n = len(a.cases) + 1
                names = {c.name for c in a.cases}
                while f"LC{n}" in names:
                    n += 1
                initial = {"case": f"LC{n}"}
        elif kind == "selection" and self._any_picked():
            initial = {k: sorted(v) for k, v in (("faces", self._picked), ("edges", self._picked_edges),
                                                 ("points", self._picked_points)) if v}
        self.inspector.show_new(kind, key, initial)
        self.dock_inspector.show()

    def add_material_dialog(self) -> bool:
        """The material dialog (properties in groups and the library of materials); adds the material to the project."""
        dlg = MaterialDialog(existing=[m.name for m in self.session.project_data().materials], parent=self)
        if dlg.exec() != QDialog.DialogCode.Accepted:
            return False
        v = dlg.values()
        name = v.pop("name")
        if not self._run_cmd(lambda: self.session.run("add_material", name=name, **v), i18n.tr("Added material {name!r}", name=name)):
            return False
        self.refresh_all()
        self.tree.select("material", name)
        return True

    def add_selection_from_picked(self) -> None:
        """The form of a new selection with the faces, edges and points picked in the view."""
        if not self._any_picked():
            self.statusBar().showMessage(i18n.tr("Pick faces in the view first (click, Shift adds)"), 4000)
        self.add_item("selection")

    def _selection_from_picked(self) -> None:
        if self._any_picked():
            self.add_item("selection")

    def _on_inspector_modified(self, action: str, kind: str, key: Any) -> None:
        if action == "add" and kind == "analysis":
            self._active_analysis = str(key)
        self._after_edit(action, kind, key)
        if action == "add":
            self.tree.select(kind, key)

    def _on_tree_modified(self, action: str, kind: str, key: Any) -> None:
        if action in ("delete", "rename"):
            cur = self.inspector.current
            if cur is not None and cur[0] == kind:
                self._clear_inspector()
        self._after_edit(action, kind, key)

    def _after_edit(self, action: str, kind: str, key: Any) -> None:
        """The project was changed by the tree or the inspector: the tree and the view follow, a result that is out of date
        stays on screen with a badge (the geometry itself is the exception: nothing of the old picture is valid)."""
        if kind == "geometry":
            self._clear_picks()
        self.refresh_all(forget=kind == "geometry", reset_view=kind == "geometry")

    # -------------------------------------------------------------------------------- scene sync
    def refresh_all(self, *, reset_view: bool = False, show_result: bool = False, forget: bool = False) -> None:
        """Bring the tree, the view, the tables and the buttons up to date with the session. `forget` = drop the picture of
        the old model (a new project / geometry); otherwise a mesh or result that went out of date stays, marked as such."""
        if forget:
            self._surf, self._surf_src, self._surf_mesh, self._surf_mesh_name = None, None, None, ""
            self._shown, self._result_stale, self._panel_key = None, False, None
            self.viewer.scene.clear()
        self._fix_active()
        self._update_mesh_buttons()
        self.tree.refresh()
        self._load_results_if_ready(switch_color=show_result)
        self.update_scene(reset_view=reset_view)
        self._update_setup()
        if reset_view and self._surf is not None:                   # the arrows of the setup are part of what has to fit
            self.viewer.scene.set_view("iso")
            self.viewer.render()
        self._update_results_panel(show=show_result)
        self._update_summary()
        self._update_title()
        self._update_enabled()
        self._ensure_preview()

    def _update_mesh_buttons(self) -> None:
        """"Mesh" works on the active mesh (named on the button), "Mesh all" on every named mesh."""
        name = self._active_mesh or DEFAULT_MESH
        self.btn_mesh.setText(i18n.tr("Mesh '{name}'", name=name))
        self.btn_mesh.setToolTip(i18n.tr("Mesh the active mesh {name!r} (select another mesh or analysis in the tree to change it)", name=name))
        n = len(self.session.project_data().mesh_names())
        self.btn_mesh_all.setText(i18n.tr("Mesh all ({n})", n=n))
        self.btn_mesh_all.setToolTip(i18n.tr("Mesh every named mesh of the project, one after the other"))

    def _mesh_matches(self, shown: dict, name: str) -> bool:
        """The picture on screen is the mesh the shown result was made on (or that mesh is only out of date)."""
        a = self.session.project_data().analysis(name)
        mesh = self.session.cached_mesh(a.mesh)
        if mesh is not None:
            return shown["mesh_key"] == (mesh.key, mesh.n_nodes) or shown["mesh_key"] is None
        return shown["mesh_key"] is None or (self._surf_src is not None and self._surf_src[0] == "mesh" and self._surf_mesh_name == a.mesh)

    def _load_results_if_ready(self, *, switch_color: bool = False) -> None:
        """The result of the current analysis: a solved one is loaded (fields and cases into the combo boxes); one that went
        out of date stays when it was on screen already (marked); anything else is dropped."""
        name = self._current_analysis_name()
        prev_field, prev_case = self.cmb_field.currentText(), self.cmb_case.currentIndex()
        new_result = False
        if name and self.session.state(name) == "up_to_date":
            a = self.session.project_data().analysis(name)
            res = self.session.results(name)
            mesh = self.session.cached_mesh(a.mesh)
            if self._shown is None or self._shown["res"] is not res:
                view = describe(res, mesh.n_nodes) if mesh is not None else describe(res)
                self._shown = {"analysis": name, "res": res, "view": view, "mesh_key": (mesh.key, mesh.n_nodes) if mesh is not None else None}
                new_result = True
            self._result_stale = False
        elif self._shown is not None and self._shown["analysis"] == name and self._mesh_matches(self._shown, name):
            self._result_stale = True
        else:
            self._shown, self._result_stale = None, False
        if new_result:
            self.anim.step = -1
            self.chk_auto.setChecked(True)
        sh = self._shown
        self.cmb_field.blockSignals(True)
        self.cmb_case.blockSignals(True)
        self.cmb_field.clear()
        self.cmb_case.clear()
        if sh is not None:
            view = sh["view"]
            self.cmb_field.addItems(list(view.fields))
            self.cmb_case.addItems(list(view.cases) or list(getattr(sh["res"], "case_names", [])))
            if prev_field in view.fields:
                self.cmb_field.setCurrentText(prev_field)
            elif view.default_field:
                self.cmb_field.setCurrentText(view.default_field)
            if 0 <= prev_case < self.cmb_case.count() and not new_result:
                self.cmb_case.setCurrentIndex(prev_case)
        self.cmb_field.blockSignals(False)
        self.cmb_case.blockSignals(False)
        if switch_color and sh is not None and sh["view"].kind != "none":
            self._set_color("Result")
        elif sh is None and self.cmb_color.currentData() == "Result":
            self._set_color("Part")

    def _set_color(self, mode: str) -> None:
        """Choose the colouring without drawing; the setup markers go with it (shown without a result, hidden over one)."""
        self.cmb_color.blockSignals(True)
        self.cmb_color.setCurrentIndex(self.cmb_color.findData(mode))
        self.cmb_color.blockSignals(False)
        self.chk_setup.blockSignals(True)
        self.chk_setup.setChecked(mode != "Result")
        self.chk_setup.blockSignals(False)

    def _on_color_mode(self, mode: str) -> None:
        self._set_color(mode)
        self.update_scene()
        self._update_setup()

    # -------------------------------------------------------------------------------- geometry preview
    def _current_preview(self):
        """The surface preview of the current STEP geometry when it is ready, else None."""
        g = self.session.project_data().geometry
        if g.kind != "step" or not g.path:
            return None
        pv = cached_preview_of(self.session)
        if pv is not None and (self._preview is None or self._preview.key != pv.key):
            self._preview = pv
        return pv

    def _ensure_preview(self) -> None:
        """Read the faces of a STEP file in the background when nothing of it is on screen (before the first mesh), so the
        faces can be looked at and picked right after the import."""
        g = self.session.project_data().geometry
        if self._job is not None or g.kind != "step" or not g.path:
            return
        if self.session.cached_mesh(self._active_mesh) is not None or self._current_preview() is not None:
            return
        if self._surf_src is not None and self._surf_src[0] == "mesh":            # an out-of-date mesh is on screen
            return
        try:
            key = preview_key(dump(g), self.session.base)
        except (OSError, SchemaError):
            return
        if key == self._preview_failed:
            return

        def _after(res: JobResult) -> None:
            if res.error:
                self._preview_failed = key
            self.refresh_all(reset_view=not res.error)
        self._start_job(Job.call(self.session, "preview", "Reading the geometry", "geometry_preview", self), _after)

    def update_scene(self, *, reset_view: bool = False) -> None:
        """Draw the model: the mesh (or its out-of-date picture, or the faces of the STEP file before meshing), coloured by
        part / face / the chosen result field; the stale badge."""
        name = self._current_analysis_name()
        project = self.session.project_data()
        mesh_name = project.analysis(name).mesh if name else self._active_mesh
        mesh = self.session.cached_mesh(mesh_name)
        sc = self.viewer.scene
        stale_mesh = mesh is None and self._surf_src is not None and self._surf_src[0] == "mesh" and self._surf_mesh_name == mesh_name
        pv = None if (mesh is not None or stale_mesh) else self._current_preview()
        mode = self.cmb_color.currentData()
        if mesh is not None:
            hidden = tuple(project.hidden_parts)
            if self._surf is None or self._surf_src != ("mesh", mesh.key, mesh.n_nodes, hidden):
                self._surf = surface_triangles(mesh, hidden)
                self._surf_src = ("mesh", mesh.key, mesh.n_nodes, hidden)
                sc.set_surface(self._surf)
            self._surf_mesh, self._surf_mesh_name = mesh, mesh_name
        if mesh is not None or stale_mesh:
            sh = self._shown
            if sh is not None and mode == "Result" and sh["mesh_key"] is not None and sh["view"].cases and sh["view"].kind != "none":
                self._show_result()
            else:
                sc.update_geometry(self._surf["nodes"], None, 0.0)
                sc.set_coloring("Part" if mode == "Result" else mode)
            self._show_highlight()
            sc.set_edges(self.chk_edges.isChecked())
        elif pv is not None:                                     # the geometry before meshing: its faces can be picked already
            if self._surf_src != ("preview", pv.key):
                self._surf = pv.surface()
                self._surf_src = ("preview", pv.key)
                self._surf_mesh, self._surf_mesh_name = None, ""
                sc.set_surface(self._surf)
            sc.update_geometry(pv.nodes, None, 0.0)
            sc.set_coloring("Part" if mode == "Result" else mode)
            self._show_highlight()
            sc.set_edges(self.chk_edges.isChecked())
        else:
            self._surf, self._surf_src, self._surf_mesh, self._surf_mesh_name = None, None, None, ""
            sc.clear()
        res = self._shown["res"] if self._shown is not None else None
        k = max(self.cmb_case.currentIndex(), 0)
        sc.set_frame(frame_lines(project.frame, res, k, self.spn_scale.value() if res is not None else 0.0))
        if reset_view:
            sc.set_view("iso")
        self.viewer.set_stale(stale_mesh or self._result_stale)

    def _show_result(self) -> None:
        """Colour the surface with the chosen field of the chosen case (deformed by the chosen scale) and tell the animation."""
        v = self._shown["view"]
        k = min(max(self.cmb_case.currentIndex(), 0), len(v.cases) - 1)
        field = self.cmb_field.currentText()
        if field not in v.fields:
            field = v.default_field
        step = self.anim.step if (v.times is not None and self.anim.view is v) else -1
        mult = self.spn_scale.value()
        info = self.viewer.show_result(v, k, field, step, mult)
        self.anim.set_result(v, k, field, mult, step)
        if self.chk_auto.isChecked():
            lo, hi = info["range"]
            for s, x in ((self.spn_lo, lo), (self.spn_hi, hi)):
                s.blockSignals(True)
                s.setValue(x)
                s.blockSignals(False)

    def _update_setup(self) -> None:
        """Supports, loads and connections of the active analysis on the model (when the toggle is on and a mesh is shown)."""
        name = self._current_analysis_name()
        mesh = self._surf_mesh
        if not (self.chk_setup.isChecked() and name and mesh is not None and self._surf_src is not None and self._surf_src[0] == "mesh"):
            return self.viewer.clear_setup()
        try:
            markers = setup_markers(self.session.project_data(), mesh, name, None)
        except Exception as e:                                   # noqa: BLE001 - a marker that cannot be drawn must not stop the window
            self.statusBar().showMessage(i18n.tr("Setup markers: {e}", e=e), 5000)
            markers = []
        self.viewer.show_setup(markers)

    def _update_results_panel(self, *, show: bool = False) -> None:
        """The tables and plots of the shown result (read again only for a new result); an out-of-date result says so."""
        name = self._current_analysis_name()
        sh = self._shown
        if sh is None:
            self._panel_key = None
            self.results_panel.clear()
            self.plots.plot.clear()
            return
        if not self._result_stale:
            key = (name, id(sh["res"]), "live")
            if key != self._panel_key:
                self._panel_key = key
                self.results_panel.load(self.session, name)
                self.plots.set_session(self.session, name)
            if show:
                self.dock_results.show()
                self.tabs_bottom.setCurrentWidget(self.results_panel)
        else:
            key = (name, id(sh["res"]), "stale")
            if key != self._panel_key:
                self._panel_key = key
                self.results_panel.lbl_status.setText(i18n.tr("OUT OF DATE (the model changed after this result): ")
                                                      + self.results_panel.lbl_status.text())

    def _update_summary(self) -> None:
        name = self._current_analysis_name()
        if not name:
            self.txt_summary.setPlainText("No analysis yet.")
            return
        st = self.session.state(name)
        if st == "up_to_date":
            self.txt_summary.setPlainText(json.dumps(self.session.run("summary", analysis=name), indent=2))
        elif st == "failed":
            self.txt_summary.setPlainText(f"FAILED ({name}):\n{self.session.failure(name)}")
        else:
            self.txt_summary.setPlainText(f"Analysis {name!r}: {st}")

    def _set_view(self, orient: str) -> None:
        self.viewer.scene.set_view(orient)
        self.viewer.render()

    def _on_edges(self, show: bool) -> None:
        self.viewer.scene.set_edges(show)
        self.viewer.render()

    # -------------------------------------------------------------------------------- result display
    def _select_case(self, k: int) -> None:
        if 0 <= k < self.cmb_case.count():
            self.cmb_case.setCurrentIndex(k)                      # draws through currentIndexChanged
            if self.cmb_color.currentData() != "Result" and self._live:
                self.cmb_color.setCurrentIndex(self.cmb_color.findData("Result"))

    def _select_field(self, name: str) -> None:
        if self.cmb_field.findText(name) >= 0:
            self.cmb_field.setCurrentText(name)
            if self.cmb_color.currentData() != "Result" and self._live:
                self.cmb_color.setCurrentIndex(self.cmb_color.findData("Result"))

    def _on_field_changed(self, _text: str) -> None:
        if not self.chk_auto.isChecked():                          # another field has another unit: the manual range is void
            self.chk_auto.setChecked(True)
        self.update_scene()

    def _on_legend_changed(self) -> None:
        auto = self.chk_auto.isChecked()
        for s in (self.spn_lo, self.spn_hi):
            s.setEnabled(not auto and self._shown is not None)
        rng = None if auto else (self.spn_lo.value(), self.spn_hi.value())
        self.viewer.set_legend(range=rng, bands=self.spn_bands.value(), minmax=self.chk_minmax.isChecked())

    # -------------------------------------------------------------------------------- picking and probing
    def _clear_picks(self) -> None:
        for lst in (self._picked, self._picked_edges, self._picked_points, self._highlight, self._hl_curves, self._hl_points):
            lst.clear()

    def _any_picked(self) -> bool:
        return bool(self._picked or self._picked_edges or self._picked_points)

    def _show_highlight(self) -> None:
        sc = self.viewer.scene
        sc.highlight_faces(self._highlight)
        sc.highlight_curves(self._hl_curves)
        sc.highlight_vertices(self._hl_points)

    def set_pick_mode(self, mode: str) -> None:
        """What a click in the view picks: 'face', 'edge' (geometry curves) or 'point' (geometry points). The picks of the other
        modes stay (a selection takes them all)."""
        self.viewer.set_pick_mode(mode)
        k = self.cmb_pick.findData(mode)
        if k != self.cmb_pick.currentIndex():
            self.cmb_pick.blockSignals(True)
            self.cmb_pick.setCurrentIndex(k)
            self.cmb_pick.blockSignals(False)
        if not self.btn_probe.isChecked():
            self.lbl_pick.setText(self._pick_hint())

    def _pick_hint(self) -> str:
        mode = self.viewer.pick_mode
        return i18n.tr({"face": "Click a face to pick (Shift adds)", "edge": "Click an edge to pick (Shift adds)",
                        "point": "Click a point to pick (Shift adds)"}[mode])

    def _on_item_picked(self, mode: str, item: int, shift: bool) -> None:
        """A geometry curve (mode 'edge') or point ('point') was clicked: the list of that mode, the marks in the view, the line
        under the view, the open selection form."""
        lst = self._picked_edges if mode == "edge" else self._picked_points
        if shift:
            if item in lst:
                lst.remove(item)
            else:
                lst.append(item)
        else:
            lst[:] = [item]
        self._hl_curves, self._hl_points = list(self._picked_edges), list(self._picked_points)
        self._show_highlight()
        self.viewer.render()
        self._pick_label()
        self.inspector.set_picked(edges=self._picked_edges, points=self._picked_points)

    def _pick_label(self, part: str = "") -> None:
        parts = []
        if self._picked:
            parts.append(i18n.tr("faces {items}", items=", ".join(map(str, self._picked))))
        if self._picked_edges:
            parts.append(i18n.tr("edges {items}", items=", ".join(map(str, self._picked_edges))))
        if self._picked_points:
            parts.append(i18n.tr("points {items}", items=", ".join(map(str, self._picked_points))))
        self.lbl_pick.setText(i18n.tr("Picked: {what}", what="; ".join(parts)) if parts else self._pick_hint())
        self.btn_pick_sel.setEnabled(self._any_picked() and self._job is None)

    def _on_face_picked(self, face_id: int, part: str, shift: bool) -> None:
        if shift:
            if face_id in self._picked:
                self._picked.remove(face_id)
            else:
                self._picked.append(face_id)
        else:
            self._picked = [face_id]
        self._highlight = list(self._picked)
        self._hl_curves, self._hl_points = list(self._picked_edges), list(self._picked_points)
        self._show_highlight()
        self.viewer.render()
        info = ""
        face = self._preview.face(self._picked[0]) if (len(self._picked) == 1 and self._preview is not None) else None
        if face is not None:
            info = f" - {i18n.tr(face['type'])}, {face['area']:.4g} mm2"
        if self._picked and not (self._picked_edges or self._picked_points):
            self.lbl_pick.setText(i18n.tr("Picked ({part}): {faces}", part=part, faces=', '.join(map(str, self._picked))) + info)
            self.btn_pick_sel.setEnabled(self._job is None)
        else:
            self._pick_label()
        self.inspector.set_picked(faces=self._picked)

    def _on_probe_toggled(self, on: bool) -> None:
        self.viewer.set_probe_mode(on)
        if on:
            self.lbl_pick.setText(i18n.tr("Probe: click a point of the model to read the result there"))
        else:
            self._pick_label()

    def _on_point_probed(self, xyz) -> None:
        """A click in the probe mode: the values of the shown case at that point (label in the view, line in the status bar) and,
        for a time result, the history of the point in the plots."""
        name = self._current_analysis_name()
        if not self._live or self._job is not None:
            return self.statusBar().showMessage(i18n.tr("The probe needs a solved analysis that is up to date"), 4000)
        try:
            out = self.session.run("probe_point", analysis=name, point=[float(v) for v in xyz], case=self.cmb_case.currentText())
        except (CommandError, SchemaError, ValueError) as e:
            return self.statusBar().showMessage(i18n.tr("Probe: {e}", e=e), 6000)
        self.last_probe = out
        text = probe_text(out)
        self.viewer.show_probe_label(text)
        self.statusBar().showMessage(text, 10000)
        if "Point history" in self.plots.sources:
            self.plots.set_point(xyz)
            self.tabs_bottom.setCurrentWidget(self.plots)

    # -------------------------------------------------------------------------------- export
    def _default_path(self, suffix: str) -> str:
        stem = self.session.path.name.removesuffix(".json").removesuffix(".feab") if self.session.path else "feab"
        name = self._current_analysis_name()
        return str(self.session.base / f"{stem}{'_' + name if name and suffix != '.png' else ''}{suffix}")

    def export_screenshot(self, path: str | None = None) -> str | None:
        """Write what the view shows (with the legend and the badge) to a PNG file."""
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, i18n.tr("Screenshot"), self._default_path(".png"), "PNG (*.png)")
            if not path:
                return None
        try:
            out = self.viewer.save_screenshot(path)
        except (OSError, RuntimeError) as e:
            QMessageBox.warning(self, "FEAB", str(e))
            return None
        self.statusBar().showMessage(i18n.tr("Screenshot: {path}", path=out), 6000)
        return out

    def export_results(self, fmt: str, path: str | None = None) -> dict | None:
        """The nodal values of the shown analysis to a CSV file or a VTU file (ParaView), command `export_results`."""
        name = self._current_analysis_name()
        if not name or not self._live:
            self.statusBar().showMessage(i18n.tr("Solve the analysis first"), 4000)
            return None
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, i18n.tr("Export results ({fmt})", fmt=fmt.upper()), self._default_path(f".{fmt}"),
                                                  f"{fmt.upper()} (*.{fmt})")
            if not path:
                return None
        out: dict = {}
        if not self._run_cmd(lambda: out.update(self.session.run("export_results", analysis=name, path=path, format=fmt)),
                             i18n.tr("Exported {path}", path=path)):
            return None
        return out

    # -------------------------------------------------------------------------------- calculators
    def open_calculator_form(self) -> None:
        kind, ok = QInputDialog.getItem(self, i18n.tr("Analytic Calculator"), i18n.tr("Kind:"), sorted(self._calcs), 0, False)
        if ok:
            CalculatorDialog(self.session, self._calcs, kind, self).exec()

    def closeEvent(self, event) -> None:
        job = self._job
        if job is not None and job.running:
            ans = QMessageBox.question(self, "FEAB", i18n.tr("{job} is still running.\nCancel it and close the window?", job=job.label),
                                       QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No)
            if ans != QMessageBox.StandardButton.Yes:
                event.ignore()
                return
            job.cancel()
            if not job.wait(20_000):                       # a step inside this process cannot be killed: close when it ends
                self._close_when_done = True
                self.statusBar().showMessage(i18n.tr("Waiting for the current step to end, then the window closes..."))
                event.ignore()
                return
        if not self.maybe_save():
            event.ignore()
            return
        self.anim.stop()
        self.session.stop_worker(timeout=2)
        self.viewer.close()
        super().closeEvent(event)
