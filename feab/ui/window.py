"""Main desktop window for FEAB (`MainWindow`) driving a `feab.app.Session` via `session.run(...)`.

Layout: the model tree (left dock), the 3D view (centre: face picking, probe mode, setup markers, results) with the animation
bar, the inspector (right dock: the form of the selected item), the result tables / plots / raw summary (bottom dock) and
three toolbars (project and run, view, result display with the legend). Background jobs (mesh, solve) lock everything that
changes the project (`_update_enabled`)."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Callable

from PySide6.QtCore import QSettings, QSize, Qt, QTimer, QUrl
from PySide6.QtGui import QAction, QActionGroup, QDesktopServices, QKeySequence
from PySide6.QtWidgets import (
    QApplication,
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QDialog,
    QDockWidget,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QMenu,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSlider,
    QSplitter,
    QStackedWidget,
    QTabWidget,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from feab import modules
from feab.app.checks import worst_level
from feab.app.preview import cached_preview_of
from feab.app.results_api import describe, with_csys
from feab.app.session import CAD_FORMATS, MESH_FORMATS, CommandError, Session
from feab.mesh.preview import preview_key
from feab.mesh.quality import node_minimum
from feab.model import DEFAULT_MESH, SchemaError, dump
from feab.ui.animation import AnimationBar, ResultAnimation
from feab.ui.checks_dialog import CheckDialog
from feab.ui.compare import CompareView, common_range
from feab.ui.dialogs import QMessageBox, modal          # plain text: names and errors come from project files
from feab.ui.display_panel import ResultDisplay
from feab.ui.inspector import FEATURE_KINDS, Inspector
from feab.ui.jobs import Job, JobBar, JobResult
from feab.ui.movie import write_animation
from feab.ui.materials import MaterialDialog
from feab.ui.plots import PlotsWidget
from feab.ui.projectfile import RecentFiles, project_signature
from feab.ui.report_dialog import ReportDialog
from feab.ui.results_panel import ResultsPanel
from feab.ui.ribbon import Item, Ribbon, availability
from feab.ui.richtext import literal
from feab.ui import i18n, theme
from feab.ui.calc_window import CalculatorDialog
from feab.ui.scene import frame_lines, probe_text, selection_faces, setup_markers, surface_triangles
from feab.ui.schematic import SchematicWidget
from feab.ui.start_page import StartPage
from feab.ui.tree import ModelTree
from feab.ui.viewer import VtkViewer

IMPORT_FILTER = (f"CAD ({' '.join('*' + e for e in CAD_FORMATS)});;"
                 f"Mesh / STL ({' '.join('*' + e for e in MESH_FORMATS)});;"
                 f"All geometry ({' '.join('*' + e for e in CAD_FORMATS + MESH_FORMATS)})")
RESULT_ASK_S = 30.0             # s: unsaved results that took longer to compute are asked for before they are lost
RIBBON_TEXT = 62                # px of the ribbon besides its icons (label, group caption, scroll bar)
ANALYSIS_KEYED = {"analysis", "supports", "loads", "connections", "probes", "links", "results"}       # key = the analysis name


class MainWindow(QMainWindow):
    """FEAB window: model tree, inspector, 3D view with face picking / probe / setup markers / results, result tables."""

    def __init__(self, session: Session | None = None, parent: QWidget | None = None, settings: QSettings | None = None) -> None:
        super().__init__(parent)
        self.session = session or Session()
        self._project_now = None                                   # the project copy of a running refresh_all
        self.recent = RecentFiles(settings)
        self._saved_sig = project_signature(self._project())     # the project as it is in its file (or new)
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
        self._quality_shown = None                            # (mesh object, node values) of the colouring Mesh quality
        self._shown: dict | None = None                       # the result on screen: analysis, res, view, mesh_key
        self._result_stale = False                            # ... and the model changed after it was made
        self._panel_key: tuple | None = None
        self.last_probe: dict | None = None                   # the last result of the probe mode (command probe_point)
        self._active_analysis: str = ""
        self._result_put_away = False                            # the schematic showed the plain model over a result
        self._active_mesh: str = DEFAULT_MESH
        self._analysis_names: list[str] = [a.name for a in self._project().analyses]
        self._calcs: dict | None = None
        saved_theme = str(self.recent.settings.value("theme", "dark") or "dark")
        self._theme = saved_theme if saved_theme in theme.THEMES else "dark"
        saved_size = str(self.recent.settings.value("icon_size", "medium") or "medium")
        self._icon_size = saved_size if saved_size in theme.ICON_SIZES else "medium"
        self._phase = "model"
        self._open_windows: list[QWidget] = []
        self._solve_times: dict[str, tuple[Any, float]] = {}   # analysis -> (its result, the seconds of its solve)
        self._kept_results: list[Any] = []                     # results that are in a results file
        self._quality_legend = False                           # the legend is that of the mesh quality
        self._undo_stack: list[dict] = []
        self._redo_stack: list[dict] = []
        self._last_snapshot: dict = json.loads(self._project().to_json())
        self._restoring = False

        self.setWindowTitle("FEAB")
        self.setWindowIcon(theme.app_icon())
        self.resize(1280, 800)
        self._build_ui()
        self._build_menu()
        self.set_icon_size(self._icon_size)                       # also draws the icons in the colours of the theme
        self.refresh_all()
        p = self._project()
        if self.session.path is None and not p.analyses and not p.materials and p.frame is None:
            self.show_start()                                     # an empty window starts with the start page
        self._title_timer = QTimer(self)                      # fallback refresh for external edits
        self._title_timer.setInterval(5000)
        self._title_timer.timeout.connect(self._update_title)
        self._title_timer.start()

    # -------------------------------------------------------------------------------- layout
    def _button(self, bar: QToolBar, label: str, slot: Callable[[], Any], *, busy: bool = True, tip: str = "",
                menu: QMenu | None = None, checkable: bool = False, icon_name: str = "", icon_only: bool = False) -> QToolButton:
        """A button of a toolbar; with `menu` it opens that menu."""
        btn = QToolButton()
        btn.setText(label)
        style = (Qt.ToolButtonStyle.ToolButtonIconOnly if (icon_only and icon_name)
                 else Qt.ToolButtonStyle.ToolButtonTextBesideIcon if icon_name
                 else Qt.ToolButtonStyle.ToolButtonTextOnly)
        btn.setToolButtonStyle(style)
        if icon_name:
            btn.setProperty("icon_name", icon_name)
        btn.setCheckable(checkable)
        if menu is not None:
            btn.setMenu(menu)
            btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        else:
            btn.clicked.connect(lambda _=False, f=slot: f())
        btn.setToolTip(tip or label)
        bar.addWidget(btn)
        if busy:
            self._busy_widgets.append(btn)
        return btn

    def _build_ui(self) -> None:
        self._busy_widgets: list[QWidget] = []               # locked while a job runs
        self._busy_actions: list[QAction] = []
        self._busy_menus: list[QWidget] = []                 # menus that change the project or run a command

        # --- toolbar 1: project, add, run
        tb = QToolBar("Project", self)
        tb.setObjectName("tb_project")
        self.addToolBar(tb)
        self._button(tb, "New", self.new_project, icon_name="new", icon_only=True)
        self._button(tb, "Open", self.open_dialog, icon_name="open", icon_only=True)
        self._button(tb, "Save", self.save_project, icon_name="save", icon_only=True)
        self._button(tb, "Import STEP", self.import_step_dialog, icon_name="step")
        tb.addSeparator()
        self.menu_add = QMenu("&Add", self)
        self.btn_add = self._button(tb, "Add", lambda: None, menu=self.menu_add, icon_name="add",
                                    tip="Add a material, selection, mesh, analysis, support, load, ...")
        self._build_add_menu()
        tb.addSeparator()
        self.btn_mesh = self._button(tb, "Mesh", self.run_mesh, icon_name="mesh")
        self.btn_mesh_all = self._button(tb, "Mesh all", self.run_mesh_all, icon_name="mesh")
        self._button(tb, "Check", self.run_check, icon_name="check", tip="Check the setup of the analysis (no solve)")
        btn_solve = self._button(tb, "Solve", self.run_solve, icon_name="solve")
        btn_solve.setObjectName("primaryAction")
        self._button(tb, "Report", self.run_report, icon_name="report")
        tb.hide()

        # --- toolbar 2: view, probe, export (controls live in the viewport header bar)
        self.addToolBarBreak()
        tv = QToolBar("View", self)
        tv.setObjectName("tb_view")
        self.addToolBar(tv)
        self.chk_edges = QCheckBox("Edges")
        self.chk_edges.setChecked(True)
        self.chk_edges.toggled.connect(self._on_edges)
        self.chk_setup = QCheckBox("Setup")
        self.chk_setup.setChecked(True)
        self.chk_setup.setToolTip("Show the supports, loads and connections of the analysis on the model")
        self.chk_setup.toggled.connect(lambda _on: self._update_setup())
        self.cmb_color = QComboBox()
        for mode in ("Part", "Face", "Result", "Mesh quality"):  # shown translated, the data is the mode
            self.cmb_color.addItem(i18n.tr(mode), mode)
        self.cmb_color.currentIndexChanged.connect(lambda _i: self._on_color_mode(self.cmb_color.currentData()))
        self.btn_probe = QToolButton()
        self.btn_probe.setText("Probe")
        self.btn_probe.setProperty("icon_name", "probe")
        self.btn_probe.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.btn_probe.setCheckable(True)
        self.btn_probe.setToolTip("Click a point of the model to read the result there")
        self.btn_probe.toggled.connect(self._on_probe_toggled)
        self.menu_export = QMenu("&Export", self)
        self.act_shot = self.menu_export.addAction("Screenshot (PNG)...", lambda: self.export_screenshot())
        self.act_anim = self.menu_export.addAction("Animation (GIF)...", lambda: self.export_animation())
        self.act_csv = self.menu_export.addAction("Results (CSV)...", lambda: self.export_results("csv"))
        self.act_vtu = self.menu_export.addAction("Results (VTU, ParaView)...", lambda: self.export_results("vtu"))
        self.btn_export = self._button(tv, "Export", lambda: None, menu=self.menu_export)
        tv.hide()

        # --- the result display: field, case, axes, deformation, colour scale, legend, value filter (a dock beside the view)
        self.display = ResultDisplay()
        d = self.display
        for name in ("cmb_field", "cmb_case", "cmb_csys", "spn_scale", "chk_undef", "chk_auto", "spn_lo", "spn_hi", "chk_sym",
                     "chk_surface", "spn_bands", "cmb_cmap", "chk_minmax", "cmb_place", "chk_filter", "spn_flo", "spn_fhi"):
            setattr(self, name, getattr(d, name))                 # the window reads and drives them by these names
        self.cmb_field.currentTextChanged.connect(self._on_field_changed)
        self.cmb_case.currentIndexChanged.connect(lambda _i: self.update_scene())
        self.cmb_csys.currentIndexChanged.connect(lambda _i: self._on_csys_changed())
        self.spn_scale.valueChanged.connect(lambda _v: self.update_scene())
        self.chk_undef.toggled.connect(lambda on: self.viewer.set_undeformed(on))
        for s in (self.spn_lo, self.spn_hi, self.spn_flo, self.spn_fhi):
            s.valueChanged.connect(lambda _v: self._on_legend_changed())
        for c in (self.chk_auto, self.chk_sym, self.chk_surface, self.chk_minmax, self.chk_filter, d.chk_reverse, d.chk_outside):
            c.toggled.connect(lambda _on: self._on_legend_changed())
        self.spn_bands.valueChanged.connect(lambda _v: self._on_legend_changed())
        for c in (self.cmb_cmap, self.cmb_place, d.cmb_clip):
            c.currentIndexChanged.connect(lambda _i: self._on_legend_changed())
        self._result_widgets = d.widgets

        self.jobbar = JobBar(self)
        self.jobbar.cancelRequested.connect(self.cancel_job)
        self.statusBar().addPermanentWidget(self.jobbar)

        # --- the model tree and the inspector
        self.tree = ModelTree(self.session)
        self.tree.setMinimumWidth(280)
        self.tree.activated.connect(self._on_tree_activated)
        self.tree.editRequested.connect(self._on_edit_requested)
        self.tree.addRequested.connect(self.add_item)
        self.tree.modified.connect(self._on_tree_modified)
        self.tree.error.connect(lambda msg: self.statusBar().showMessage(msg, 8000))
        self.inspector = Inspector(self.session)
        self.inspector.setMinimumWidth(300)
        self.inspector.modified.connect(self._on_inspector_modified)
        self.inspector.status.connect(lambda msg: self.statusBar().showMessage(msg, 5000))
        self.inspector.error.connect(lambda msg: self.statusBar().showMessage(msg, 8000))

        # --- the phase bar, left contextual rail, schematic and 3D view
        self.viewer = VtkViewer(self)
        self.viewer.facePicked.connect(self._on_face_picked)
        self.viewer.edgePicked.connect(lambda c, shift: self._on_item_picked("edge", c, shift))
        self.viewer.vertexPicked.connect(lambda v, shift: self._on_item_picked("point", v, shift))
        self.viewer.pointProbed.connect(self._on_point_probed)
        self.viewer.distanceMeasured.connect(self._on_distance_measured)
        self.anim = ResultAnimation(self.viewer, self)
        self.anim_bar = AnimationBar(self.anim)
        self.anim_bar.exportRequested.connect(lambda: self.export_animation())
        self.anim.stepChosen.connect(self._on_step_chosen)
        self.anim.frameShown.connect(self._on_frame_shown)
        self.anim.configured.connect(lambda: self._update_ribbon() if "animation" in self.ribbon.buttons else None)
        self.btn_pick_sel = QPushButton("Selection from the picked")
        self.btn_pick_sel.setEnabled(False)
        self.btn_pick_sel.clicked.connect(self._selection_from_picked)
        self.lbl_pick = QLabel("Click a face to pick (Shift adds)")
        self.lbl_pick.setTextFormat(Qt.TextFormat.PlainText)            # part names come from the STEP file
        self.cmb_pick = QComboBox()
        for mode, text in (("face", "Faces"), ("edge", "Edges"), ("point", "Points")):
            self.cmb_pick.addItem(i18n.tr(text), mode)
        self.cmb_pick.setToolTip(i18n.tr("What a click in the view picks: faces, geometry edges (curves) or geometry points"))
        self.cmb_pick.currentIndexChanged.connect(lambda _i: self.set_pick_mode(self.cmb_pick.currentData()))
        vp_head = QWidget()
        vp_head.setObjectName("vpHeader")
        vh = QHBoxLayout(vp_head)
        vh.setContentsMargins(6, 3, 6, 3)
        vh.setSpacing(6)
        vh.addWidget(self.cmb_pick)
        vh.addWidget(self.lbl_pick, 1)
        vh.addWidget(self.btn_pick_sel)
        vh.addWidget(self.cmb_color)
        vh.addWidget(self.chk_edges)
        vh.addWidget(self.chk_setup)
        btn_fit = QToolButton()
        btn_fit.setText("Fit")
        btn_fit.setProperty("icon_name", "fit")
        btn_fit.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        btn_fit.clicked.connect(lambda _=False: self._set_view("fit"))
        vh.addWidget(btn_fit)
        vh.addWidget(self.btn_probe)
        self.btn_measure = QToolButton()
        self.btn_measure.setText("Measure")
        self.btn_measure.setCheckable(True)
        self.btn_measure.setProperty("icon_name", "measure")
        self.btn_measure.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.btn_measure.setToolTip(i18n.tr("Click two points on the model to measure distance"))
        self.btn_measure.toggled.connect(self._on_measure_toggled)
        vh.addWidget(self.btn_measure)
        self.btn_clip = QToolButton()
        self.btn_clip.setText("Section")
        self.btn_clip.setProperty("icon_name", "section")
        self.btn_clip.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.btn_clip.setCheckable(True)
        self.btn_clip.setToolTip(i18n.tr("Cut the 3D view with a section plane"))
        self.btn_clip.toggled.connect(self._on_clip_toggled)
        vh.addWidget(self.btn_clip)
        self.btn_compare = QToolButton()
        self.btn_compare.setText("Compare")
        self.btn_compare.setProperty("icon_name", "compare")
        self.btn_compare.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.btn_compare.setCheckable(True)
        self.btn_compare.setToolTip(i18n.tr("A second view beside this one: another analysis or case, the same camera and colours"))
        self.btn_compare.toggled.connect(self._on_compare_toggled)
        vh.addWidget(self.btn_compare)

        self.clip_bar = QWidget()
        self.clip_bar.setObjectName("vpHeader")
        ch = QHBoxLayout(self.clip_bar)
        ch.setContentsMargins(6, 2, 6, 2)
        ch.setSpacing(6)
        ch.addWidget(QLabel(i18n.tr("Section plane:")))
        self.cmb_clip_axis = QComboBox()
        self.cmb_clip_axis.addItems(["X", "Y", "Z"])
        self.cmb_clip_axis.currentTextChanged.connect(lambda _t: self._update_clip_plane())
        ch.addWidget(self.cmb_clip_axis)
        self.chk_clip_flip = QCheckBox(i18n.tr("Flip"))
        self.chk_clip_flip.toggled.connect(lambda _b: self._update_clip_plane())
        ch.addWidget(self.chk_clip_flip)
        self.sld_clip = QSlider(Qt.Orientation.Horizontal)
        self.sld_clip.setRange(0, 100)
        self.sld_clip.setValue(50)
        self.sld_clip.valueChanged.connect(lambda _v: self._update_clip_plane())
        ch.addWidget(self.sld_clip, 1)
        self.clip_bar.hide()

        view_page = QWidget()
        vp_lay = QVBoxLayout(view_page)
        vp_lay.setContentsMargins(0, 0, 0, 0)
        vp_lay.setSpacing(0)
        vp_lay.addWidget(vp_head)
        vp_lay.addWidget(self.clip_bar)
        self.compare = CompareView(self.session)
        self.compare.changed.connect(lambda: self.update_scene())
        self.compare.hide()
        self.view_split = QSplitter(Qt.Orientation.Horizontal)
        self.view_split.addWidget(self.viewer)
        self.view_split.addWidget(self.compare)
        vp_lay.addWidget(self.view_split, 1)
        vp_lay.addWidget(self.anim_bar)

        self.schematic = SchematicWidget(self)
        self.schematic.stepActivated.connect(self._on_schematic_step)
        self.schematic.linkRequested.connect(self._on_schematic_link)
        self.schematic.solveRequested.connect(lambda n: (setattr(self, "_active_analysis", n), self.run_solve()))
        self.schematic.checkRequested.connect(lambda n: (setattr(self, "_active_analysis", n), self.run_check()))
        self.schematic.duplicateRequested.connect(self._on_schematic_duplicate)
        self.schematic.deleteRequested.connect(self._on_schematic_delete)
        self.schematic.addRequested.connect(lambda: self.add_item("analysis"))
        self.schematic.statusMessage.connect(lambda msg: self.statusBar().showMessage(msg, 5000))
        self.schematic.modelRequested.connect(self._on_schematic_model)
        self.schematic.meshAssignRequested.connect(self._on_schematic_mesh)
        self.central_stack = QStackedWidget()
        self.central_stack.addWidget(self.schematic)
        self.central_stack.addWidget(view_page)
        self.central_stack.setCurrentIndex(1)
        self.start_page = StartPage()
        self.start_page.newRequested.connect(self.new_project)
        self.start_page.openRequested.connect(self.open_dialog)
        self.start_page.importRequested.connect(self.import_step_dialog)
        self.start_page.recentChosen.connect(self.open_recent)
        self.start_page.exampleChosen.connect(self.open_example)
        self.central_stack.addWidget(self.start_page)

        self.phase_bar = QWidget()
        self.phase_bar.setObjectName("phaseBar")
        pb_lay = QHBoxLayout(self.phase_bar)
        pb_lay.setContentsMargins(6, 0, 6, 0)
        pb_lay.setSpacing(2)
        self._phase_group = QButtonGroup(self)
        self._phase_group.setExclusive(True)
        self._phase_btns: dict[str, QPushButton] = {}
        for key, label, icon_name in (
            ("schematic", "Analysis Schematic", "schematic"),
            ("model", "Model", "model"),
            ("assembly", "Assembly", "assembly"),
            ("setup", "Setup", "setup"),
            ("results", "Results", "results"),
        ):
            b = QPushButton(i18n.tr(label))
            b.setObjectName("phaseTab")
            b.setProperty("icon_name", icon_name)
            b.setCheckable(True)
            b.clicked.connect(lambda _=False, k=key: self.set_phase(k))
            self._phase_group.addButton(b)
            self._phase_btns[key] = b
            pb_lay.addWidget(b)
        self._phase_btns["model"].setChecked(True)
        pb_lay.addStretch(1)
        btn_calc = QPushButton(i18n.tr("Calculators"))
        btn_calc.setProperty("icon_name", "calc")
        btn_calc.clicked.connect(lambda _=False: self.open_calculator_form())
        pb_lay.addWidget(btn_calc)
        btn_run = QPushButton(i18n.tr("Solve"))
        btn_run.setObjectName("primaryAction")
        btn_run.setProperty("icon_name", "solve")
        btn_run.clicked.connect(lambda _=False: self.run_solve())
        self._busy_widgets.append(btn_run)
        pb_lay.addWidget(btn_run)

        self.ribbon = Ribbon()
        self._commands_meta = self.session.commands()
        self.ribbon_area = ribbon_area = QScrollArea()            # a narrow window scrolls the ribbon instead of squeezing it
        ribbon_area.setObjectName("ribbonArea")
        ribbon_area.setWidget(self.ribbon)
        ribbon_area.setWidgetResizable(True)
        ribbon_area.setFrameShape(QScrollArea.Shape.NoFrame)
        ribbon_area.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self._populate_rail("model")

        center = QWidget()
        cv = QVBoxLayout(center)
        cv.setContentsMargins(0, 0, 0, 0)
        cv.setSpacing(0)
        cv.addWidget(self.phase_bar)
        cv.addWidget(ribbon_area)
        cv.addWidget(self.central_stack, 1)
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

        self.setDockOptions(
            QMainWindow.DockOption.AllowNestedDocks
            | QMainWindow.DockOption.AllowTabbedDocks
            | QMainWindow.DockOption.AnimatedDocks
        )
        self.dock_tree = self._dock("Model", self.tree, Qt.DockWidgetArea.RightDockWidgetArea, "dock_tree")
        self.dock_inspector = self._dock("Inspector", self.inspector, Qt.DockWidgetArea.RightDockWidgetArea, "dock_inspector")
        self.splitDockWidget(self.dock_tree, self.dock_inspector, Qt.Orientation.Vertical)
        self.dock_display = self._dock("Result display", self.display, Qt.DockWidgetArea.RightDockWidgetArea, "dock_display")
        self.tabifyDockWidget(self.dock_inspector, self.dock_display)
        self.dock_display.hide()
        self.dock_results = self._dock("Results", self.tabs_bottom, Qt.DockWidgetArea.BottomDockWidgetArea, "dock_results")
        self.setCorner(Qt.Corner.BottomLeftCorner, Qt.DockWidgetArea.LeftDockWidgetArea)
        self.setCorner(Qt.Corner.BottomRightCorner, Qt.DockWidgetArea.RightDockWidgetArea)
        self.resizeDocks([self.dock_tree], [340], Qt.Orientation.Horizontal)
        self.resizeDocks([self.dock_tree, self.dock_inspector], [260, 320], Qt.Orientation.Vertical)
        self.resizeDocks([self.dock_results], [220], Qt.Orientation.Vertical)

    def _dock(self, title: str, widget: QWidget, area: Qt.DockWidgetArea, name: str) -> QDockWidget:
        d = QDockWidget(title, self)
        d.setObjectName(name)
        d.setWidget(widget)
        d.setFeatures(QDockWidget.DockWidgetFeature.DockWidgetMovable | QDockWidget.DockWidgetFeature.DockWidgetFloatable
                      | QDockWidget.DockWidgetFeature.DockWidgetClosable)
        bar = QWidget(d)
        lay = QHBoxLayout(bar)
        lay.setContentsMargins(6, 2, 4, 2)
        lay.setSpacing(4)
        lbl = QLabel(title, bar)
        lbl.setStyleSheet("font-weight: 600;")
        bar.setCursor(Qt.CursorShape.OpenHandCursor)
        lay.addWidget(lbl, 1)
        pop = QToolButton(bar)
        pop.setProperty("icon_name", "popout")
        pop.setToolTip(i18n.tr("Detach or dock this panel"))
        pop.setAutoRaise(True)
        pop.clicked.connect(lambda _=False, dock=d: dock.setFloating(not dock.isFloating()))
        lay.addWidget(pop)
        cls_btn = QToolButton(bar)
        cls_btn.setText("×")
        cls_btn.setAutoRaise(True)
        cls_btn.clicked.connect(d.close)
        lay.addWidget(cls_btn)
        d.setTitleBarWidget(bar)
        self.addDockWidget(area, d)
        return d

    def set_theme(self, name: str) -> None:
        """Apply SolidWorks Light (`light`) or Graphite Dark (`dark`) stylesheet, palette, icons and viewport gradient."""
        self._theme = name if name in theme.THEMES else "dark"
        self.recent.settings.setValue("theme", self._theme)
        pal = theme.qt_palette(self._theme)
        app = QApplication.instance()
        if app is not None:
            app.setPalette(pal)
        self.setPalette(pal)
        self.setStyleSheet(theme.stylesheet(self._theme))
        icon_color, ribbon_color = theme.palette(self._theme)["icon"], theme.palette(self._theme)["ribbon_icon"]
        for btn in self.findChildren(QToolButton) + self.findChildren(QPushButton):
            iname = btn.property("icon_name")
            if iname:
                c = "#ffffff" if btn.objectName() == "primaryAction" else ribbon_color if btn.objectName() == "ribbonBtn"                     else icon_color
                btn.setIcon(theme.svg_icon(iname, color=c, size=max(btn.iconSize().width(), 16)))
        if hasattr(self, "viewer"):
            self.viewer.set_theme(self._theme)
        if hasattr(self, "schematic"):
            self.schematic.set_theme(self._theme)

    def set_icon_size(self, name: str) -> None:
        """Small, medium or large icons (View > Icon size, kept in the settings): the ribbon and its height, the toolbars, the
        view header and the animation bar; the icons are drawn again at that size."""
        self._icon_size = name if name in theme.ICON_SIZES else "medium"
        self.recent.settings.setValue("icon_size", self._icon_size)
        px = theme.ICON_SIZES[self._icon_size]
        bar = theme.bar_icon_px(px)
        for tb in self.findChildren(QToolBar):
            tb.setIconSize(QSize(bar, bar))
        for b in self.findChildren(QToolButton) + self.findChildren(QPushButton):
            if b.property("icon_name") and b.objectName() != "ribbonBtn":
                b.setIconSize(QSize(bar, bar))
        self.ribbon.icon_px = px
        self.ribbon_area.setFixedHeight(px + RIBBON_TEXT)
        for act in getattr(self, "_icon_size_actions", {}).values():
            act.setChecked(act.data() == self._icon_size)
        self.set_theme(self._theme)
        self._populate_rail(self._phase)                          # after the style sheet: it sizes the labels

    def set_phase(self, phase: str) -> None:
        """Switch between Analysis Schematic (`schematic`) and 3D model/setup/results phases."""
        self._phase = phase
        if getattr(self, "_results_hidden_by_start", False):    # leaving the start page: the result panel comes back
            self._results_hidden_by_start = False
            self.dock_results.show()
        if phase in self._phase_btns:
            self._phase_btns[phase].setChecked(True)
        self.central_stack.setCurrentIndex(0 if phase == "schematic" else 1)
        if hasattr(self, "dock_display"):
            self.dock_display.setVisible(phase == "results")
            if phase == "results":
                self.dock_display.raise_()
        self._populate_rail(phase)
        if phase == "results" and self._result_put_away and self._shown is not None and self._shown["view"].kind != "none":
            self._on_color_mode("Result")
        if phase == "schematic":
            self.schematic.set_analysis_types(self.inspector.analysis_types()["types"])
            self.schematic.set_graph(self.session.run("project_graph"))

    def _populate_rail(self, phase: str) -> None:
        """The ribbon of a phase: groups of actions; in the result phase the evaluations of the session commands, offered by
        the result kinds they declare (`@command(results=...)`)."""
        tool = self._ribbon_tool
        groups = {
            "schematic": [("Analysis", [Item("analysis", "Analysis", "add", lambda: self.add_item("analysis")),
                                        Item("mesh_all", "Mesh all", "mesh", self.run_mesh_all),
                                        Item("check", "Check", "check", self.run_check),
                                        Item("solve", "Solve", "solve", self.run_solve)])],
            "model": [("Geometry", [Item("step", "STEP", "step", self.import_step_dialog),
                                    Item("material", "Material", "add", self.add_material_dialog)]),
                      ("Selection", [Item("selection", "Selection", "add", self.add_selection_from_picked),
                                     Item("csys", "CSYS", "csys", lambda: self.add_item("csys"))]),
                      ("Mesh", [Item("mesh", "Mesh", "mesh", self.run_mesh),
                                Item("mesh_all", "Mesh all", "mesh", self.run_mesh_all)])],
            "assembly": [("Assembly", [Item("csys", "CSYS", "csys", lambda: self.add_item("csys")),
                                       Item("connection", "Connection", "bolt", lambda: self.add_item("connection")),
                                       Item("fit", "Fit", "fit", lambda: self._set_view("fit"))])],
            "setup": [("Analysis", [Item("analysis", "Analysis", "add", lambda: self.add_item("analysis")),
                                    Item("support", "Support", "setup", lambda: self.add_item("support")),
                                    Item("load", "Load", "export", lambda: self.add_item("load")),
                                    Item("probe", "Probe", "probe", lambda: self.add_item("probe"))]),
                      ("Run", [Item("check", "Check", "check", self.run_check),
                               Item("solve", "Solve", "solve", self.run_solve)])],
            "results": [("Tools", [Item("probe_point", "Probe", "probe", lambda: self.btn_probe.toggle(),
                                        "Click a point of the model to read the result there"),
                                   tool("hotspots", "Hot spots", "hotspot"), tool("path_results", "Path", "path"),
                                   tool("section_force", "Section force", "cut")]),
                        ("Refine", [tool("error_estimate", "Error", "estimate"), tool("refine_hot_spots", "Refine", "refine"),
                                    tool("adapt_mesh", "Adaptive", "refine"),
                                    tool("convergence", "Convergence", "convergence")]),
                        ("Assess", [tool("plasticity_assessment", "Plasticity", "plasticity"),
                                    tool("en1990_combinations", "EN 1990", "combine"), tool("envelope", "Envelope", "envelope"),
                                    tool("assess_bolts", "Bolts", "bolt"), tool("assess_welds", "Welds", "weld"),
                                    tool("steel_check", "Members", "steel"),
                                    tool("sine_assessment", "Sine", "sine"),
                                    *(tool(t.command, *t.ribbon) for t in modules.tools().values() if t.ribbon)]),
                        ("Output", [Item("report", "Report", "report", self.run_report),
                                    Item("screenshot", "PNG", "camera", lambda: self.export_screenshot(), "Screenshot (PNG)..."),
                                    Item("animation", "Animation", "film", lambda: self.export_animation()),
                                    Item("export_csv", "CSV", "table", lambda: self.export_results("csv")),
                                    Item("export_vtu", "VTU", "export", lambda: self.export_results("vtu"))])],
        }.get(phase, [])
        groups = [(title, kept) for title, items in groups if (kept := [i for i in items if i is not None])]
        self.ribbon.set_groups(groups, theme.palette(self._theme)["ribbon_icon"])
        if phase == "results":
            self._update_ribbon()

    def _ribbon_tool(self, cmd: str, label: str, icon: str) -> Item | None:
        """A ribbon button that opens the dialog of a session command (its help is the tool tip); None for a command that
        does not exist here."""
        if cmd not in self._commands_meta:
            return None
        return Item(cmd, label, icon, lambda: self.open_tool_dialog(cmd), self._tool_title(cmd))

    def _update_ribbon(self) -> None:
        """Grey the result tools that the shown result cannot take, with the reason (`ribbon.availability`)."""
        kind = self.results_panel.kind if self._shown is not None else ""
        solved = self._shown is not None and not self._result_stale
        busy = self._job is not None
        for key in self.ribbon.buttons:
            cmd = {"probe_point": "probe_point", "export_csv": "export_results", "export_vtu": "export_results"}.get(key, key)
            meta = self._commands_meta.get(cmd)
            reason = availability(meta, kind, solved) if meta is not None else ""
            if key == "animation" and not reason and self.anim.mode is None:
                reason = i18n.tr("The shown result cannot be animated")
            self.ribbon.set_available(key, i18n.tr("Wait for the running job") if busy and not reason else reason)

    def _on_schematic_step(self, analysis_name: str, row: str) -> None:
        """A row of an analysis card: its geometry, mesh or setup on the plain model, or its results."""
        self._active_analysis = analysis_name
        self._active_mesh = self._project().analysis(analysis_name).mesh
        self._update_mesh_buttons()
        self._load_results_if_ready(switch_color=row == "results")
        self._update_results_panel()
        self._update_summary()
        self._update_enabled()
        if row == "results":
            self.set_phase("results")
            self.update_scene()
            self._update_setup()
        elif row in ("geometry", "mesh"):
            self._on_schematic_model(row, self._active_mesh)
        else:
            self._show_plain_model(row)
            self._show_in_inspector("analysis", analysis_name)

    def _show_plain_model(self, phase: str) -> None:
        """A phase with the undeformed model without the result colours (they come back with the phase Results)."""
        self.set_phase(phase)
        self.anim.stop()
        if self.cmb_color.currentData() == "Result":
            self._on_color_mode("Part")
            self._result_put_away = True
        else:
            self.update_scene()
            self._update_setup()

    def _show_in_inspector(self, kind: str, key: Any) -> None:
        if self.tree.select(kind, key):
            self.inspector.show_item(kind, key)
            self.dock_inspector.show()
            self.dock_inspector.raise_()

    def _on_schematic_model(self, what: str, mesh: str) -> None:
        """A row or an action of the model card of the schematic: the geometry (import when there is none), the materials,
        a mesh (its form), a new material / mesh, mesh all, a new analysis on a mesh."""
        p = self._project()
        if what == "geometry":
            if p.geometry.path or p.geometry.boxes:
                self._show_plain_model("model")
                self._show_in_inspector("geometry", "")
            else:
                self.import_step_dialog()
        elif what == "material" or (what == "materials" and not p.materials):
            self.add_material_dialog()
        elif what == "materials":
            self._show_plain_model("model")
            self._show_in_inspector("material", p.materials[0].name)      # the others are beside it in the tree
        elif what == "mesh":
            self._active_mesh = mesh
            self._show_plain_model("model")
            self._show_in_inspector("mesh", mesh)
            self._update_mesh_buttons()
        elif what == "add_mesh":
            self.add_item("mesh")
        elif what == "mesh_all":
            self.run_mesh_all()
        elif what == "analysis":
            self.inspector.show_new("analysis", "", {"mesh": mesh or DEFAULT_MESH})
            self.dock_inspector.show()

    def _on_schematic_mesh(self, analysis: str, mesh: str) -> None:
        if self._run_cmd(lambda: self.session.run("set_analysis_mesh", analysis=analysis, mesh=mesh),
                         i18n.tr("{name} uses the mesh {mesh}", name=analysis, mesh=mesh)):
            self.refresh_all()

    def _on_schematic_link(self, source: str, target: str, role: str) -> None:
        if self._run_cmd(lambda: self.session.run("link_analysis", analysis=target, role=role, source=source),
                         i18n.tr("Linked {src} -> {dst} ({role})", src=source, dst=target, role=role)):
            self.refresh_all()

    def _on_schematic_duplicate(self, name: str) -> None:
        if self._run_cmd(lambda: self.session.run("duplicate_analysis", name=name),
                         i18n.tr("Duplicated {name}", name=name)):
            self.refresh_all()

    def _on_schematic_delete(self, name: str) -> None:
        if self.tree.delete_item("analysis", name):                # the same question and the same rules as in the tree
            self.statusBar().showMessage(i18n.tr("Removed {name}", name=name), 4000)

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
            self._close_project_windows()
            self.recent.add(path)
            self._saved_sig = project_signature(self._project())
            self._active_analysis, self._active_mesh = "", DEFAULT_MESH
            self._preview = None
            self._rebuild_recent_menu()
        else:                                         # the open project stays as it is, with its undo and its open form
            self.recent.remove(path)
            self._rebuild_recent_menu()
            return False
        self._clear_picks()
        self._clear_inspector()
        loaded = self._load_results_beside()
        self.refresh_all(reset_view=True, forget=True, show_result=loaded)
        self.set_phase("results" if loaded else "model")
        return True

    # ---------------------------------------------------------------- solving on another computer (feab.app.results_file)
    def _beside_project(self, suffix: str) -> Path | None:
        """`<project><suffix>` beside the project file (None: no file yet, or a copy in the working folder)."""
        from feab.app.results_file import project_stem
        p = self.session.path
        return None if p is None or self._in_workdir() else Path(p).with_name(project_stem(Path(p)) + suffix)

    def _load_results_beside(self) -> bool:
        """Read the results file beside the opened project (`<project>.feabres`, solved on another computer) when there is
        one; a file that does not fit (another version, a changed project) only gives a status message."""
        from feab.app.results_file import SUFFIX
        f = self._beside_project(SUFFIX)
        if f is None or not f.is_file():
            return False
        try:
            out = self.session.run("load_results", path=str(f))
        except Exception as e:                    # noqa: BLE001 - a damaged file must not break opening the project
            self.statusBar().showMessage(i18n.tr("Results file not loaded: {error}", error=e), 10000)
            return False
        return self._took_results(out)

    def _took_results(self, out: dict) -> bool:
        """Status message of a loaded results file; the first loaded analysis becomes the shown one."""
        msg = i18n.tr("Loaded results: {names}", names=", ".join(out["analyses"]) or "-")
        if out["stale"]:
            msg += "; " + i18n.tr("not taken (the project changed since the solve): {names}", names=", ".join(out["stale"]))
        if out["dropped"]:
            msg += "; " + i18n.tr("solve again (their mesh was replaced by the loaded one): {names}",
                                  names=", ".join(out["dropped"]))
        for w in out["warnings"]:
            msg += "; " + w
        self.statusBar().showMessage(msg, 10000)
        if out["analyses"] and self._active_analysis not in out["analyses"]:
            self._active_analysis = out["analyses"][0]
        return bool(out["analyses"])

    def _with_suffix(self, path: str, suffix: str, accepted: tuple[str, ...]) -> str:
        """The chosen file name with `suffix` when it ends with none of `accepted` (a part of the suffix typed is
        completed); "" when the completed name exists and the user does not want it replaced (the dialog asked about the
        typed name only)."""
        if path.lower().endswith(accepted):
            return path
        head = next((suffix[:i] for i in range(len(suffix), 0, -1) if path.lower().endswith(suffix[:i])), "")
        full = path + suffix[len(head):]
        if Path(full).exists():
            box = QMessageBox.StandardButton
            if QMessageBox.question(self, "FEAB", i18n.tr("Replace {path}?", path=full), box.Yes | box.No, box.No) != box.Yes:
                return ""
        return full

    def pack_project_dialog(self) -> dict | None:
        """The project with its geometry files in one ZIP to solve on another computer (command pack_project); an unsaved
        project is saved first (the packed file is the saved project)."""
        from feab.app.results_file import PACK_SUFFIX, SUFFIX
        if self._job is not None:
            return None
        if not self.session.path or self._in_workdir():
            if not self.save_as_dialog():
                return None
        elif self.is_modified() and not self.save_project():
            return None
        p, _ = QFileDialog.getSaveFileName(self, i18n.tr("Pack for Another Computer"), str(self._beside_project(PACK_SUFFIX)),
                                           "ZIP (*.zip)")
        if not p:
            return None
        p = self._with_suffix(p, PACK_SUFFIX, (".zip",))      # `feab run` takes a ZIP by its extension
        if not p:
            return None
        out: dict = {}
        if not self._run_cmd(lambda: out.update(self.session.run("pack_project", path=p))):
            return None
        QMessageBox.information(self, "FEAB", i18n.tr(
            "Packed {path}.\n\nOn the other computer:\n  python -m feab run {name} --save-results\n\nPut the file {results} "
            "it writes beside this project: it is loaded when the project opens (or File > Load Results).",
            path=out["path"], name=Path(out["path"]).name, results=self._beside_project(SUFFIX).name))
        return out

    def save_results_dialog(self) -> dict | None:
        """The up-to-date results in one results file (command save_results)."""
        from feab.app.results_file import SUFFIX
        start = self._beside_project(SUFFIX)
        p, _ = QFileDialog.getSaveFileName(self, i18n.tr("Save Results"), str(start or ""), f"FEAB results (*{SUFFIX})")
        if not p:
            return None
        p = self._with_suffix(p, SUFFIX, (SUFFIX,))
        if not p:
            return None
        out: dict = {}
        if not self._run_cmd(lambda: out.update(self.session.run("save_results", path=p)),
                             i18n.tr("Saved results {path}", path=p)):
            return None
        self._results_kept()
        return out

    def load_results_dialog(self, path: str | None = None) -> dict | None:
        """Read a results file of this project (command load_results); a file of another FEAB version after a question."""
        from feab.app.results_file import SUFFIX
        if self._job is not None:
            return None
        if not path:
            start = str(self.session.path.parent) if self.session.path else ""
            path, _ = QFileDialog.getOpenFileName(self, i18n.tr("Load Results"), start, f"FEAB results (*{SUFFIX})")
            if not path:
                return None
        try:
            out = self.session.run("load_results", path=path)
        except CommandError as e:
            box = QMessageBox.StandardButton
            if "other_version" not in str(e):
                QMessageBox.warning(self, "FEAB", str(e))
                return None
            if QMessageBox.question(self, "FEAB", f"{e}\n\n" + i18n.tr("Load it anyway?"), box.Yes | box.No, box.No) != box.Yes:
                return None
            out = {}
            if not self._run_cmd(lambda: out.update(self.session.run("load_results", path=path, other_version=True))):
                return None
        except Exception as e:                    # noqa: BLE001 - a damaged file
            QMessageBox.warning(self, "FEAB", str(e))
            return None
        took = self._took_results(out)
        if not took:
            QMessageBox.warning(self, "FEAB", self.statusBar().currentMessage())
        if out["meshes"]:                         # a loaded mesh of the same key may be numbered otherwise: draw it anew
            self._forget_picture()
        self.refresh_all(show_result=took)
        if took:
            self._results_kept()
            self.set_phase("results")
        return out

    def show_start(self) -> None:
        """The start page: new / open / import, the recent projects, the gallery of examples."""
        self.start_page.set_recent(self.recent.paths())
        self.central_stack.setCurrentWidget(self.start_page)
        if not self.dock_results.isHidden():                      # the empty result panel gives its room to the page
            self.dock_results.hide()
            self._results_hidden_by_start = True

    def open_example(self, name: str) -> bool:
        """Open a copy of a gallery example (the original stays as it is) and solve its main analysis."""
        e = next((x for x in self.start_page.examples if x["name"] == name), None)
        if e is None or not self.maybe_save():
            return False
        copy = self.session.workdir / Path(e["file"]).name
        copy.write_bytes(Path(e["file"]).read_bytes())
        if not self.open_project(copy):
            return False
        self.recent.remove(str(copy))                             # a copy in the working folder is not a project of the user
        self._rebuild_recent_menu()
        if e["analysis"] in [a.name for a in self._project().analyses]:
            self._active_analysis = e["analysis"]
        self.set_phase("results")
        self.run_solve()
        return True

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
            self._close_project_windows()
            self._saved_sig = project_signature(self._project())
            self._active_analysis, self._active_mesh = "", DEFAULT_MESH
            self._clear_picks()
            self._preview = None
            self._clear_inspector()
            self.refresh_all(reset_view=True, forget=True)
            self.show_start()

    def _in_workdir(self) -> bool:
        """The project file is a copy in the temporary working folder (a gallery example): it is deleted with the window."""
        p = self.session.path
        return p is not None and Path(p).resolve().is_relative_to(Path(self.session.workdir).resolve())

    def save_project(self) -> bool:
        if not self.session.path or self._in_workdir():               # never save into the folder that is deleted on close
            return self.save_as_dialog()
        return self._saved(self._run_cmd(lambda: self.session.run("save"), i18n.tr("Saved")))

    def save_as_dialog(self) -> bool:
        p, _ = QFileDialog.getSaveFileName(self, i18n.tr("Save FEAB Project"),
                                           "" if self._in_workdir() else str(self.session.path or ""), "FEAB (*.feab.json)")
        if not p:
            return False
        p = self._with_suffix(p, ".feab.json", (".json",))
        if not p:
            return False
        return self._saved(self._run_cmd(lambda: self.session.run("save", path=p), i18n.tr("Saved {path}", path=p)))

    def _saved(self, ok: bool) -> bool:
        if ok:
            self._saved_sig = project_signature(self._project())
            if self.session.path:
                self.recent.add(self.session.path)
                self._rebuild_recent_menu()
            self._update_title()
        return ok

    def is_modified(self) -> bool:
        """The project differs from its file (or from the new empty project)."""
        return project_signature(self._project()) != self._saved_sig

    def maybe_save(self) -> bool:
        """Ask what to do with unsaved changes before they are lost; False = the user cancelled (or saving failed)."""
        if not self.is_modified():
            return self._maybe_save_results()
        name = self.session.path.name if self.session.path and not self._in_workdir() else i18n.tr("the new project")
        box = QMessageBox.StandardButton
        ans = QMessageBox.question(self, "FEAB", i18n.tr("Save the changes of {name}?", name=name), box.Save | box.Discard | box.Cancel, box.Save)
        if ans == box.Save:
            return self.save_project() and self._maybe_save_results()
        return ans == box.Discard and self._maybe_save_results()

    def unsaved_results(self) -> list[str]:
        """The analyses whose results are in no results file and took longer than RESULT_ASK_S to compute."""
        return [n for n, (key, seconds) in self._solve_times.items() if seconds > RESULT_ASK_S and key not in self._kept_results
                and any(a.name == n for a in self._project().analyses) and self.session.state(n) == "up_to_date"
                and self.session.stored("result", n) is key]

    def _maybe_save_results(self) -> bool:
        """Ask before long results are lost (the project file does not hold them); False = cancelled."""
        names = self.unsaved_results()
        if not names:
            return True
        box = QMessageBox.StandardButton
        ans = QMessageBox.question(self, "FEAB", i18n.tr("The results of {names} are not saved. Save them to a results file?",
                                                         names=", ".join(names)), box.Save | box.Discard | box.Cancel, box.Save)
        if ans == box.Save:
            return self.save_results_dialog() is not None
        return ans == box.Discard

    def _results_kept(self) -> None:
        """The results of the session are in a file now (saved or read)."""
        self._kept_results = [self.session.stored("result", a.name) for a in self._project().analyses]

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
        self._busy_menus += [self.menu_recent, self.menu_add]
        m.addSeparator()
        for text, key, slot in (("&Save", "Ctrl+S", self.save_project), ("Save &As...", "Ctrl+Shift+S", self.save_as_dialog),
                                ("&Import STEP...", "", self.import_step_dialog),
                                ("Replace &Geometry (STEP)...", "", self.replace_geometry_dialog)):
            act = QAction(text, self)
            if key:
                act.setShortcut(QKeySequence(key))
            act.triggered.connect(lambda _=False, f=slot: f())
            m.addAction(act)
            self._busy_actions.append(act)
        m.addSeparator()
        for text, slot in (("&Pack for Another Computer...", self.pack_project_dialog),
                           ("Save Res&ults...", self.save_results_dialog), ("&Load Results...", self.load_results_dialog)):
            act = QAction(text, self)
            act.triggered.connect(lambda _=False, f=slot: f())
            m.addAction(act)
            self._busy_actions.append(act)
        m.addSeparator()
        m.addAction(i18n.tr("Start page"), self.show_start)
        m.addSeparator()
        m.addAction(self.act_shot)
        m.addAction(self.act_anim)
        m.addAction(self.act_csv)
        m.addAction(self.act_vtu)
        m.addSeparator()
        quit_ = QAction("E&xit", self)
        quit_.triggered.connect(self.close)
        m.addAction(quit_)
        self._rebuild_recent_menu()
        em = self.menuBar().addMenu("&Edit")
        self.act_undo = QAction("&Undo", self)
        self.act_undo.setShortcut(QKeySequence("Ctrl+Z"))
        self.act_undo.triggered.connect(lambda _=False: self.undo())
        self.act_redo = QAction("&Redo", self)
        self.act_redo.setShortcut(QKeySequence("Ctrl+Y"))
        self.act_redo.triggered.connect(lambda _=False: self.redo())
        em.addAction(self.act_undo)
        em.addAction(self.act_redo)
        self.menuBar().addMenu(self.menu_add)
        mat = self.menuBar().addMenu("&Materials")
        mat.addAction("Material &library...", lambda: self.open_material_library())
        mat.addAction("&Compare standards...", lambda: self.open_material_library(compare=True))
        mat.addSeparator()
        mat.addAction("&New material...", self.add_material_dialog)
        self._busy_menus.append(mat)
        v = self.menuBar().addMenu("&View")
        for d in (self.dock_tree, self.dock_inspector, self.dock_results):
            v.addAction(d.toggleViewAction())
        v.addSeparator()
        cam = v.addMenu("&Camera")                                  # the same views as the buttons over the model
        for orient, label, key in (("fit", "Fit", "F"), ("iso", "Iso", "Ctrl+0"), ("x", "View along X", "Ctrl+1"),
                                   ("y", "View along Y", "Ctrl+2"), ("z", "View along Z", "Ctrl+3")):
            act = cam.addAction(label, lambda o=orient: self._set_view(o))
            act.setShortcut(QKeySequence(key))
        v.addSeparator()
        th = v.addMenu(i18n.tr("&Theme"))
        for code, label in (("light", "SolidWorks Light"), ("dark", "Graphite Dark")):
            act = QAction(i18n.tr(label), self, checkable=True)
            act.setChecked(code == self._theme)
            act.triggered.connect(lambda _=False, c=code: self.set_theme(c))
            th.addAction(act)
        sz = v.addMenu(i18n.tr("&Icon size"))
        group = QActionGroup(self)
        self._icon_size_actions = {}
        for code, label in (("small", "Small"), ("medium", "Medium"), ("large", "Large")):
            act = QAction(i18n.tr(label), self, checkable=True)
            act.setData(code)
            act.setChecked(code == self._icon_size)
            act.triggered.connect(lambda _=False, c=code: self.set_icon_size(c))
            group.addAction(act)
            sz.addAction(act)
            self._icon_size_actions[code] = act
        lang = v.addMenu("&Language")
        for code, name in i18n.LANGUAGES.items():
            act = QAction(name, self, checkable=True)
            act.setChecked(code == i18n.language())
            act.triggered.connect(lambda _=False, c=code: self.set_language(c))
            lang.addAction(act)
        t = self.menuBar().addMenu("&Tools")
        t.addAction("&Calculators...", self.open_calculator_form)
        t.addSeparator()
        self._busy_menus += [self._tools_menu(t, title) for title in modules.MENUS]
        t.addSeparator()
        t.addAction("&Optional modules...", lambda: self.open_modules())
        hm = self.menuBar().addMenu("&Help")
        hm.addAction("&Tools...", lambda: self.open_tool_help())
        hm.addAction("&User guide", lambda: self.open_user_guide())
        hm.addAction("&Material library (ČSN, EN ...)", lambda: self.open_user_guide("04_calculators_materials.md"))
        hm.addAction("&Methods and theory", lambda: self.open_user_guide("", methods=True))

    def _tools_menu(self, tools: QMenu, title: str) -> QMenu:
        """One group of the menu Tools: the own commands, then those of the optional modules."""
        own = {"Model Setup": ("set_frame", "set_shell_layup", "set_case_category", "add_combination", "remove_combination", "set_memory_budget"),
               "Post-processing": ("path_results", "section_force", "hotspots", "error_estimate", "plasticity_assessment",
                                   "en1990_combinations", "envelope"),
               "Assessments": ("assess_bolts", "assess_welds", "steel_check", "sine_assessment"),
               "Verification & Study": ("cross_check", "verification", "reproducibility", "convergence", "refine_hot_spots", "adapt_mesh",
                                        "parametric_study", "export_calculix", "import_calculix")}[title]
        menu = tools.addMenu("&" + title.replace("&", "&&"))
        for cmd in (*own, *(x.command for x in modules.tools().values() if x.menu == title)):
            menu.addAction(i18n.tr(self._tool_title(cmd)), lambda c=cmd: self.open_tool_dialog(c))
        return menu

    def open_modules(self) -> None:
        """The list of the optional modules with their switches (menu Tools > Optional modules)."""
        from feab.ui.modules_dialog import ModulesDialog
        ModulesDialog(self).exec()

    def open_tool_help(self, cmd: str = "") -> None:
        """The help window of the tools (menu Help > Tools...)."""
        from feab.ui.tools_dialog import ToolHelpDialog
        dlg = ToolHelpDialog(self, cmd)
        dlg.setWindowFlag(Qt.WindowType.Window, True)
        dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
        self._open_windows.append(dlg)
        dlg.destroyed.connect(lambda _obj=None, w=dlg: self._open_windows.remove(w) if w in self._open_windows else None)
        dlg.show()

    def open_user_guide(self, chapter: str = "", methods: bool = False) -> bool:
        """Open the user guide (docs/guide/<language>/, or the methods docs/methods) in the program of the system; the
        status bar says where it is when the files are not there (an installation without the docs)."""
        lang = "cs" if i18n.language() == "cs" else "en"
        root = Path(__file__).resolve().parents[2] / "docs"
        if methods:
            path = root / "methods" / "README.md"
        elif chapter:
            path = root / "guide" / lang / chapter
        else:
            html_bundle = root / "guide" / ("FEAB_prirucka_cs.html" if lang == "cs" else "FEAB_guide_en.html")
            path = html_bundle if html_bundle.is_file() else root / "guide" / "README.md"
        if not path.is_file():
            self.statusBar().showMessage(i18n.tr("The documentation is not installed: {path}", path=str(path)), 8000)
            return False
        return QDesktopServices.openUrl(QUrl.fromLocalFile(str(path)))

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
            act.setToolTip(literal(p))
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
        p, _ = QFileDialog.getOpenFileName(self, i18n.tr("Import STEP"), "", IMPORT_FILTER)
        if p:
            kind = "mesh" if Path(p).suffix.lower() in MESH_FORMATS else "step"
            self._run_cmd(lambda: self.session.run("set_geometry", kind=kind, path=p), i18n.tr("Geometry: {name}", name=Path(p).name))
            self._clear_picks()
            self.refresh_all(reset_view=True, forget=True)
            self.set_phase("model")

    def replace_geometry_dialog(self) -> None:
        p, _ = QFileDialog.getOpenFileName(self, i18n.tr("Replace Geometry (STEP)"), "", "STEP (*.step *.stp)")
        out: dict = {}
        if p and self._run_cmd(lambda: out.update(self.session.run("replace_geometry", path=p)),
                               i18n.tr("Geometry replaced: {name}", name=Path(p).name)):
            self._clear_picks()
            self.refresh_all(reset_view=True, forget=True)
            if out.get("warning"):
                QMessageBox.warning(self, "FEAB", out["warning"])

    def _on_measure_toggled(self, on: bool) -> None:
        if on and self.btn_probe.isChecked():
            self.btn_probe.setChecked(False)
        self.viewer.set_measure_mode(on)
        if on:
            self.statusBar().showMessage(i18n.tr("Measure: click two points on the model"), 4000)

    def _on_distance_measured(self, p0: list[float], p1: list[float], d: float) -> None:
        dx, dy, dz = p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]
        self.statusBar().showMessage(i18n.tr("Distance: {d:.3f} mm (dx={dx:.3f}, dy={dy:.3f}, dz={dz:.3f})",
                                             d=d, dx=dx, dy=dy, dz=dz), 10000)

    def _on_clip_toggled(self, on: bool) -> None:
        self.clip_bar.setVisible(on)
        self._update_clip_plane()

    def _update_clip_plane(self) -> None:
        if self.btn_clip.isChecked():
            self.viewer.set_clip_plane(self.cmb_clip_axis.currentText(), self.sld_clip.value() / 100.0, self.chk_clip_flip.isChecked())
        else:
            self.viewer.set_clip_plane(None)

    def run_mesh(self, name: str = "") -> None:
        """Mesh ONE named mesh: `name`, or the active mesh (the one of the selected analysis / mesh in the tree)."""
        name = name or self._active_mesh or DEFAULT_MESH
        self._start_job(Job.mesh(self.session, [name], self), lambda _r: self.refresh_all(reset_view=True))

    def run_mesh_all(self) -> None:
        """Mesh every named mesh of the project, one after the other."""
        self._start_job(Job.mesh(self.session, self._project().mesh_names(), self),
                        lambda _r: self.refresh_all(reset_view=True))

    def run_solve(self) -> None:
        """Solve the current analysis: mesh first when its mesh is not there (the checks of faces and parts need it), then
        check the setup (errors stop, warnings ask), then solve in the background."""
        name = self._current_analysis_name()
        if not name:
            return self.statusBar().showMessage(i18n.tr("Add or select an analysis first"), 4000)
        a = self._project().analysis(name)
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
        items += [{"level": "warning", "code": "not_applied", "item": what,
                   "message": i18n.tr("the changes in the panel Properties are not applied: the solve does not use them")}
                  for what in self.inspector.unapplied()]
        if not self._confirm_checks(name, items):
            return
        self._start_job(Job.solve(self.session, name, self), lambda res: self._solved(name, res))

    def _solved(self, name: str, res: JobResult) -> None:
        if res.ok:
            self._solve_times[name] = (self.session.stored("result", name), res.seconds)
        self.refresh_all(show_result=True)

    def _confirm_checks(self, name: str, items: list[dict]) -> bool:
        """False when the solve must not start: an error, or a warning the user does not accept. Notes only go to the status bar."""
        level = worst_level(items)
        if level in ("error", "warning"):
            with modal(CheckDialog(name, items, solving=True, parent=self)) as ok:
                return ok
        if items:
            self.statusBar().showMessage(i18n.tr("{n} note(s) on the setup of {name!r} (button Check)", n=len(items), name=name), 5000)
        return True

    def run_report(self) -> None:
        """Choose what goes into the calculation report, write it and open it."""
        if not self._project().analyses:
            return self.statusBar().showMessage(i18n.tr("There is no analysis to report"), 4000)
        dlg = ReportDialog(self.session, self, self._current_analysis_name())
        with modal(dlg) as ok:
            if not ok:
                return
            if not dlg.analyses():
                return self.statusBar().showMessage(i18n.tr("Tick at least one analysis for the report"), 4000)
            options, open_after = {**dlg.options(), "max_cases": dlg.max_cases()}, dlg.open_after()
        self.write_report(options, open_after=open_after)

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
        with modal(CheckDialog(name, items, solving=False, parent=self)):
            pass

    def _geometry_ready(self) -> bool:
        """The geometry can be meshed (a STEP file exists, or boxes are given)."""
        g = self._project().geometry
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
        for w in (*self._busy_menus, self.schematic, self.start_page, *self._project_windows()):
            w.setEnabled(not busy)
        self.btn_pick_sel.setEnabled(not busy and self._any_picked())
        self.btn_probe.setEnabled(not busy and self._live)
        if self.btn_probe.isChecked() and not self.btn_probe.isEnabled():
            self.btn_probe.setChecked(False)
        for a in (self.act_csv, self.act_vtu):
            a.setEnabled(not busy and self._live)
        self.act_shot.setEnabled(not busy)
        self.act_anim.setEnabled(not busy)
        if hasattr(self, "act_undo"):
            self.act_undo.setEnabled(not busy and bool(self._undo_stack))
            self.act_redo.setEnabled(not busy and bool(self._redo_stack))
        has_view = self._shown is not None and bool(self._shown["view"].cases) and self._shown["view"].kind != "none"
        if "probe_point" in self.ribbon.buttons:
            self._update_ribbon()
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
        names = [a.name for a in self._project().analyses]
        if self._active_analysis in names:
            return self._active_analysis
        return names[0] if names else ""

    def _fix_active(self) -> None:
        """The active analysis / mesh after an edit: a renamed analysis stays active (same place in the list), a deleted one
        gives way to the first."""
        p = self._project()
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
        p = self._project()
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
                    self.cmb_color.setCurrentIndex(self.cmb_color.findData("Result"))
        elif kind == "mesh":
            self._active_mesh = str(key)
            self._update_mesh_buttons()
            self.update_scene()
        elif kind == "selection":
            mesh = self.session.cached_mesh(self._active_mesh)
            if mesh is not None:
                sel = self._project().selection(key)
                self._highlight = selection_faces(mesh, sel) if (sel.faces or not (sel.edges or sel.points)) else []
                self._hl_curves, self._hl_points = list(sel.edges), list(sel.points)
                self.viewer.scene.highlight_faces(self._highlight)
                self.viewer.scene.highlight_curves(self._hl_curves)
                self.viewer.scene.highlight_vertices(self._hl_points)
                self.viewer.render()
        self.inspector.show_item(kind, key)

    def _clear_inspector(self) -> None:
        self.inspector.forget()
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
                a = self._project().analysis(key)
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

    def open_material_library(self, compare: bool = False) -> list[str]:
        """The material library (search, details, designations by other standards, comparison); the materials added to the
        project from it are returned (the tree shows the last one)."""
        from feab.ui.material_library import MaterialLibrary
        dlg = MaterialLibrary(self.session, self, compare=compare)
        with modal(dlg):
            added = list(dlg.added)
        if added:
            self.refresh_all()
            self.tree.select("material", added[-1])
            self.statusBar().showMessage(i18n.tr("Added material {name!r}", name=", ".join(added)), 5000)
        return added

    def add_material_dialog(self) -> bool:
        """The material dialog (properties in groups and the library of materials); adds the material to the project."""
        dlg = MaterialDialog(existing=[m.name for m in self._project().materials], parent=self)
        with modal(dlg) as ok:
            if not ok:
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
            new = self.tree.renamed_to if action == "rename" else None
            self.inspector.item_gone(kind, key, new, self._last_snapshot, json.loads(self.session.project_data().to_json()))
        self._after_edit(action, kind, key)

    def _after_edit(self, action: str, kind: str, key: Any) -> None:
        """The project was changed by the tree or the inspector: the tree and the view follow, a result that is out of date
        stays on screen with a badge (the geometry itself is the exception: nothing of the old picture is valid)."""
        if kind == "geometry":
            self._clear_picks()
        self.refresh_all(forget=kind == "geometry", reset_view=kind == "geometry")

    # -------------------------------------------------------------------------------- scene sync
    def _project(self):
        """The project data (a copy, `Session.project_data`): one copy for a whole `refresh_all`, else a fresh one."""
        return self._project_now if self._project_now is not None else self.session.project_data()

    def refresh_all(self, *, reset_view: bool = False, show_result: bool = False, forget: bool = False) -> None:
        """Bring the tree, the view, the tables and the buttons up to date with the session. `forget` = drop the picture of
        the old model (a new project / geometry); otherwise a mesh or result that went out of date stays, marked as such."""
        outer, self._project_now = self._project_now, self.session.project_data()     # one copy of the project for the refresh
        try:
            self._refresh_all(reset_view, show_result, forget)
        finally:
            self._project_now = outer

    def _forget_picture(self) -> None:
        """Drop the drawn surface and result: the next refresh builds them from the meshes and results of the session."""
        self._surf, self._surf_src, self._surf_mesh, self._surf_mesh_name = None, None, None, ""
        self._shown, self._result_stale, self._panel_key = None, False, None
        self.viewer.scene.clear()
        self.compare.forget()

    def _refresh_all(self, reset_view: bool, show_result: bool, forget: bool) -> None:
        cur_snap = json.loads(self._project().to_json())
        if forget:
            self._undo_stack.clear()
            self._redo_stack.clear()
            self._last_snapshot = cur_snap
        elif not self._restoring and cur_snap != self._last_snapshot:
            self._undo_stack.append(self._last_snapshot)
            if len(self._undo_stack) > 30:
                self._undo_stack.pop(0)
            self._redo_stack.clear()
            self._last_snapshot = cur_snap
        if forget:
            self._forget_picture()
        self._fix_active()
        self._update_mesh_buttons()
        self.tree.refresh()
        self.display.set_csys_names([c.name for c in self._project().coordinate_systems])
        if self.btn_compare.isChecked():
            self._update_compare_sources()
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
        if hasattr(self, "schematic") and self.central_stack.currentWidget() is self.schematic:
            self.schematic.set_analysis_types(self.inspector.analysis_types()["types"])
            self.schematic.set_graph(self.session.run("project_graph"))

    def _update_mesh_buttons(self) -> None:
        """"Mesh" works on the active mesh (named on the button), "Mesh all" on every named mesh."""
        name = self._active_mesh or DEFAULT_MESH
        self.btn_mesh.setText(i18n.tr("Mesh '{name}'", name=name))
        self.btn_mesh.setToolTip(literal(i18n.tr("Mesh the active mesh {name!r} (select another mesh or analysis in the tree to change it)",
                                                 name=name)))
        n = len(self._project().mesh_names())
        self.btn_mesh_all.setText(i18n.tr("Mesh all ({n})", n=n))
        self.btn_mesh_all.setToolTip(i18n.tr("Mesh every named mesh of the project, one after the other"))

    def _mesh_matches(self, shown: dict, name: str) -> bool:
        """The picture on screen is the mesh the shown result was made on (or that mesh is only out of date)."""
        a = self._project().analysis(name)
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
            a = self._project().analysis(name)
            res = self.session.results(name)
            mesh = self.session.cached_mesh(a.mesh)
            if self._shown is None or self._shown["res"] is not res:
                view = describe(res, mesh.n_nodes) if mesh is not None else describe(res)
                self._shown = {"analysis": name, "res": res, "base": view, "view": view,
                               "mesh_key": (mesh.key, mesh.n_nodes) if mesh is not None else None,
                               "nodes": None if mesh is None else mesh.nodes[:mesh.n_nodes]}
                new_result = True
            self._apply_csys()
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

    def _apply_csys(self) -> None:
        """The shown view with the components in the axes chosen in the display (`results_api.with_csys`)."""
        sh = self._shown
        if sh is None:
            return
        cs_name = self.cmb_csys.currentData()
        cs = next((c for c in self._project().coordinate_systems if c.name == cs_name), None) if cs_name else None
        key = (repr(cs), sh["base"])                               # the same axes on the same result: the view stays
        if sh.get("csys_key") is not None and sh["csys_key"][0] == key[0] and sh["csys_key"][1] is key[1]:
            return
        sh["csys_key"] = key
        sh["view"] = sh["base"] if cs is None or sh["nodes"] is None or not sh["base"].cases else             with_csys(sh["base"], sh["nodes"], cs)

    def _on_csys_changed(self) -> None:
        """Other axes: the field list grows or shrinks by their components; the chosen field stays when it still exists."""
        if self._shown is None:
            return
        self._apply_csys()
        field = self.cmb_field.currentText()
        self.cmb_field.blockSignals(True)
        self.cmb_field.clear()
        self.cmb_field.addItems(list(self._shown["view"].fields))
        self.cmb_field.setCurrentText(field if field in self._shown["view"].fields else self._shown["view"].default_field)
        self.cmb_field.blockSignals(False)
        self.update_scene()

    def _set_color(self, mode: str) -> None:
        """Choose the colouring without drawing; the setup markers go with it (shown without a result, hidden over one)."""
        self.cmb_color.blockSignals(True)
        self.cmb_color.setCurrentIndex(self.cmb_color.findData(mode))
        self.cmb_color.blockSignals(False)
        self.chk_setup.blockSignals(True)
        self.chk_setup.setChecked(mode not in ("Result", "Mesh quality"))
        self.chk_setup.blockSignals(False)

    def _on_color_mode(self, mode: str) -> None:
        self._result_put_away = False
        self._set_color(mode)
        self.update_scene()
        self._update_setup()

    # -------------------------------------------------------------------------------- geometry preview
    def _current_preview(self):
        """The surface preview of the current STEP geometry when it is ready, else None."""
        g = self._project().geometry
        if g.kind != "step" or not g.path:
            return None
        pv = cached_preview_of(self.session)
        if pv is not None and (self._preview is None or self._preview.key != pv.key):
            self._preview = pv
        return pv

    def _ensure_preview(self) -> None:
        """Read the faces of a STEP file in the background when nothing of it is on screen (before the first mesh), so the
        faces can be looked at and picked right after the import."""
        g = self._project().geometry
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

    def _quality_values(self, mesh, mesh_name: str):
        """Per node the smallest Jacobian ratio of its elements (command mesh_quality, once per mesh); None for a mesh
        without tets (a hex20 mesh: coloured by part)."""
        if self._quality_shown is not None and self._quality_shown[0] is mesh:
            return self._quality_shown[1]
        try:
            q = self.session.run("mesh_quality", mesh=mesh_name, per_element=True, worst=0)
        except CommandError:
            return None
        vals = node_minimum(q["per_element"]["jacobian_ratio"], mesh.tets, mesh.n_nodes, fill=1.0) if q["elements"] else None
        self._quality_shown = (mesh, vals)
        return vals

    def update_scene(self, *, reset_view: bool = False) -> None:
        """Draw the model: the mesh (or its out-of-date picture, or the faces of the STEP file before meshing), coloured by
        part / face / the chosen result field; the stale badge."""
        name = self._current_analysis_name()
        project = self._project()
        mesh_name = project.analysis(name).mesh if name else self._active_mesh
        mesh = self.session.cached_mesh(mesh_name)
        sc = self.viewer.scene
        stale_mesh = mesh is None and self._surf_src is not None and self._surf_src[0] == "mesh" and self._surf_mesh_name == mesh_name
        pv = None if (mesh is not None or stale_mesh) else self._current_preview()
        mode = self.cmb_color.currentData()
        if (mode == "Mesh quality") != self._quality_legend:
            self._quality_legend = mode == "Mesh quality"
            sc.set_legend(**self._value_limits(), redraw=False)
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
            elif mode == "Mesh quality" and mesh is not None and (qv := self._quality_values(mesh, mesh_name)) is not None:
                sc.update_geometry(self._surf["nodes"], None, 0.0)
                sc.set_coloring("Result", qv, i18n.tr("Jacobian ratio"))
            else:
                sc.update_geometry(self._surf["nodes"], None, 0.0)
                sc.set_coloring("Part" if mode in ("Result", "Mesh quality") else mode)
            self._show_highlight()
            sc.set_edges(self.chk_edges.isChecked())
        elif pv is not None:                                     # the geometry before meshing: its faces can be picked already
            if self._surf_src != ("preview", pv.key):
                self._surf = pv.surface()
                self._surf_src = ("preview", pv.key)
                self._surf_mesh, self._surf_mesh_name = None, ""
                sc.set_surface(self._surf)
            sc.update_geometry(pv.nodes, None, 0.0)
            sc.set_coloring("Part" if mode in ("Result", "Mesh quality") else mode)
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
        if self.btn_clip.isChecked():
            self._update_clip_plane()

    def _on_frame_shown(self, _phase: float, step: int) -> None:
        """Another output time in the main view: the second view shows its nearest time."""
        v = self._shown["view"] if self._shown is not None else None
        if self.btn_compare.isChecked() and v is not None and v.times is not None and self.anim.view is v:
            self.compare.show_time(float(v.times[v.step_index(step)]))

    def _on_step_chosen(self, j: int) -> None:
        """A state of a load path chosen by the slider or the step buttons: it is the shown case (the case box follows
        without drawing again)."""
        if self.anim.mode == "sequence" and 0 <= j < self.cmb_case.count() and self.cmb_case.currentIndex() != j:
            self.cmb_case.blockSignals(True)
            self.cmb_case.setCurrentIndex(j)
            self.cmb_case.blockSignals(False)

    def _shown_step(self) -> int:
        """The output time on screen (-1 = the last one, or a result without times)."""
        v = self._shown["view"]
        return self.anim.step if (v.times is not None and self.anim.view is v) else -1

    def _show_result(self) -> None:
        """Colour the surface with the chosen field of the chosen case (deformed by the chosen scale) and tell the animation."""
        v = self._shown["view"]
        k = min(max(self.cmb_case.currentIndex(), 0), len(v.cases) - 1)
        field = self.cmb_field.currentText()
        if field not in v.fields:
            field = v.default_field
        step = self._shown_step()
        mult = self.spn_scale.value()
        comparing = self.btn_compare.isChecked()
        sc = self.viewer.scene
        if comparing and self.chk_auto.isChecked():             # one range over both views, set before the one drawing
            rng = common_range(sc.auto_range(v.field(field, k, step)),
                               self.compare.data_range(field, sc.legend_opts))
            sc.set_legend(range=rng, redraw=False)
        info = self.viewer.show_result(v, k, field, step, mult)
        self.anim.set_result(v, k, field, mult, step, disp=info["disp"], scale=info["scale"])
        if comparing:
            self.compare.show(field, mult, dict(sc.legend_opts), None if v.times is None else float(v.times[v.step_index(step)]))
        if self.chk_auto.isChecked():
            self.display.set_range(info["range"], info["data"])
        else:
            self.display.set_range((self.spn_lo.value(), self.spn_hi.value()), info["data"])

    def _on_compare_toggled(self, on: bool) -> None:
        """The second view: the solved analyses to choose from, the camera of this view; off = the legend as set again."""
        self.compare.setVisible(on)
        if on:
            self.compare.follow_camera(self.viewer.scene.renderer.GetActiveCamera())
            self._update_compare_sources()
            self.view_split.setSizes([1, 1])
        else:
            self._on_legend_changed()
        self.update_scene()

    def _update_compare_sources(self) -> None:
        solved = [a.name for a in self._project().analyses if self.session.state(a.name) == "up_to_date"]
        self.compare.set_analyses(solved, self._current_analysis_name())

    def _update_setup(self) -> None:
        """Supports, loads and connections of the active analysis on the model (when the toggle is on and a mesh is shown)."""
        name = self._current_analysis_name()
        mesh = self._surf_mesh
        if not (self.chk_setup.isChecked() and name and mesh is not None and self._surf_src is not None and self._surf_src[0] == "mesh"):
            return self.viewer.clear_setup()
        try:
            markers = setup_markers(self._project(), mesh, name, None)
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
        for s in (self.spn_flo, self.spn_fhi):
            s.setEnabled(self.chk_filter.isChecked() and self._shown is not None)
        d = self.display
        d.cmb_clip.setEnabled(auto and self._shown is not None)
        self.viewer.set_legend(**self._value_limits(), bands=self.spn_bands.value(), minmax=self.chk_minmax.isChecked(),
                               colormap=self.cmb_cmap.currentData(), symmetric=self.chk_sym.isChecked(),
                               surface=self.chk_surface.isChecked(), place=self.cmb_place.currentData(),
                               clip=d.cmb_clip.currentData(), reverse=d.chk_reverse.isChecked(),
                               outside=d.chk_outside.isChecked())
        if auto and self._shown is not None:                         # the spin boxes and sliders show the range drawn
            sc = self.viewer.scene
            d.set_range(sc.shown_range, sc.data_range)
        else:
            d.sync_sliders()
        if self.btn_compare.isChecked() and self._shown is not None and self.cmb_color.currentData() == "Result" and self._live:
            self._show_result()                                    # the second view has the same legend

    def _value_limits(self) -> dict:
        """The manual range and the value filter of the legend: they belong to the result, not to the mesh quality."""
        if self.cmb_color.currentData() == "Mesh quality":
            return {"range": None, "filter": None}
        return {"range": None if self.chk_auto.isChecked() else (self.spn_lo.value(), self.spn_hi.value()),
                "filter": (self.spn_flo.value(), self.spn_fhi.value()) if self.chk_filter.isChecked() else None}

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
            out = self.session.run("probe_point", analysis=name, point=[float(v) for v in xyz], case=self.cmb_case.currentText(),
                                   step=self._shown_step())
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

    def export_animation(self, path: str | None = None) -> str | None:
        """The animation of the shown result (one cycle: every output time / state, or the frames of a vibration) to an
        animated GIF or to numbered PNG frames, drawn as the view shows it (legend, labels)."""
        if self.anim.mode is None:
            self.statusBar().showMessage(i18n.tr("The shown result cannot be animated"), 5000)
            return None
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, i18n.tr("Export animation"), self._default_path(".gif"),
                                                  i18n.tr("Animated GIF (*.gif);;PNG frames (*.png)"))
            if not path:
                return None
        try:
            frames = self.anim.record(self.viewer.grab_image)
            fps = len(frames) * self.anim.speed / self.anim.cycle()
            out = str(write_animation(frames, path, fps))
        except (OSError, RuntimeError, ValueError) as e:
            QMessageBox.warning(self, "FEAB", str(e))
            return None
        self.statusBar().showMessage(i18n.tr("Animation: {path} ({n} frames)", path=out, n=len(frames)), 8000)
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
            path = self._with_suffix(path, f".{fmt}", (f".{fmt}",)) if path else ""     # the command takes .csv / .vtu only
            if not path:
                return None
        out: dict = {}
        if not self._run_cmd(lambda: out.update(self.session.run("export_results", analysis=name, path=path, format=fmt)),
                             i18n.tr("Exported {path}", path=path)):
            return None
        return out

    @staticmethod
    def _tool_title(cmd: str) -> str:
        from feab.ui.tools_dialog import tool_title
        return tool_title(cmd)

    def undo(self) -> bool:
        if self._job is not None or not self._undo_stack:
            return False
        prev = self._undo_stack.pop()
        self._redo_stack.append(self._last_snapshot)
        return self._apply_snapshot(prev, i18n.tr("Undo"))

    def redo(self) -> bool:
        if self._job is not None or not self._redo_stack:
            return False
        nxt = self._redo_stack.pop()
        self._undo_stack.append(self._last_snapshot)
        return self._apply_snapshot(nxt, i18n.tr("Redo"))

    def _apply_snapshot(self, snap: dict, msg: str) -> bool:
        self._restoring = True
        try:
            if not self._run_cmd(lambda: self.session.run("restore_project", data=snap), msg):
                return False
            self._last_snapshot = snap
            self._clear_inspector()
            self.refresh_all()
            return True
        finally:
            self._restoring = False

    def open_tool_dialog(self, cmd: str) -> None:
        if cmd == "set_frame":
            from feab.ui.editors import FrameEditorDialog
            dlg: QDialog = FrameEditorDialog(self.session, parent=self)
        elif cmd == "set_shell_layup":
            from feab.ui.editors import LayupEditorDialog
            dlg = LayupEditorDialog(self.session, parent=self)
        else:
            from feab.ui.tools_dialog import CommandRunnerDialog
            dlg = CommandRunnerDialog(self.session, cmd, self._current_analysis_name(), parent=self, runner=self._run_tool)
        dlg.setWindowFlag(Qt.WindowType.Window, True)
        dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
        dlg.executed.connect(lambda _c: self.refresh_all())
        dlg.setProperty("project", True)
        self._open_windows.append(dlg)
        dlg.destroyed.connect(lambda _obj=None, w=dlg: self._open_windows.remove(w) if w in self._open_windows else None)
        dlg.show()

    def _project_windows(self) -> list[QWidget]:
        """The open windows that read or change the project (tools, table editors), not the help and the calculators."""
        return [w for w in self._open_windows if w.property("project")]

    def _close_project_windows(self) -> None:
        """Another project is open: a window with the names and values of the old one must not write them into it."""
        for w in self._project_windows():
            w.close()

    def _run_tool(self, cmd: str, args: dict, done: Callable[[Any, str], None]) -> bool:
        """A long command of a tool window in the background, with the progress and Cancel of the window; `done(result,
        error)` at its end. False when another job runs."""
        def _after(res: JobResult) -> None:
            done(res.value, i18n.tr("cancelled") if res.cancelled else res.error)
            self.refresh_all()                             # the tool may have changed the meshes and the results
        title = i18n.tr(self._tool_title(cmd))
        return self._start_job(Job.call(self.session, "tool", title, cmd, self, **args), _after)

    # -------------------------------------------------------------------------------- calculators
    def open_calculator_form(self) -> None:
        if self._calcs is None:
            self._calcs = self.session.run("calculator_kinds")
        dlg = CalculatorDialog(self.session, self._calcs, parent=self, theme_name=self._theme,
                               icon_px=theme.ICON_SIZES[self._icon_size])
        dlg.setWindowFlag(Qt.WindowType.Window, True)
        dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
        self._open_windows.append(dlg)
        dlg.destroyed.connect(lambda _obj=None, w=dlg: self._open_windows.remove(w) if w in self._open_windows else None)
        dlg.show()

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
        self.compare.close_viewer()
        super().closeEvent(event)
