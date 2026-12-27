"""Two results side by side: a second 3D view beside the main one (another analysis, case or mesh of the same model).

`CompareView` holds its own choice (analysis, case) and a `VtkViewer` that shares the camera of the main view (turning
one turns both). The window gives the field, the deformation scale and the legend options of the main view
(`show(field, scale, legend)`); the colour range of both views is then one: `common_range` of the two shown ranges when
the range is automatic, so the same colour means the same value. The result is read through the session (`results`,
`cached_mesh`, `project_data`) and described by `feab.app.results_api.describe`."""
from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QVBoxLayout, QWidget

from feab.app.results_api import describe
from feab.ui.i18n import tr
from feab.ui.result_names import NamedCombo, case_text
from feab.ui.scene import surface_triangles
from feab.ui.viewer import VtkViewer


def common_range(a: tuple[float, float] | None, b: tuple[float, float] | None) -> tuple[float, float] | None:
    """The range that covers both (None for a missing one)."""
    rs = [r for r in (a, b) if r is not None]
    return (min(r[0] for r in rs), max(r[1] for r in rs)) if rs else None


class CompareView(QWidget):
    """The second view and its choice of result; `changed` when the user picks another analysis or case."""

    changed = Signal()
    turned = Signal()                                           # the user turned the model in this view: the main view follows

    def __init__(self, session, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.session = session
        self.cmb_analysis, self.cmb_case = QComboBox(), NamedCombo(case_text)
        self.cmb_analysis.setToolTip(tr("The solved analysis shown beside the main view"))
        self._viewer: VtkViewer | None = None                   # made when first needed: a VTK view costs seconds to start
        self._view, self._mesh_key, self._observer = None, None, None
        self._theme = "light"
        self._drawn: tuple | None = None                        # (field, scale, legend) of the picture
        self._src: tuple | None = None                          # (result object, nodes) the view describes
        head = QWidget()
        head.setObjectName("vpHeader")
        h = QHBoxLayout(head)
        h.setContentsMargins(6, 3, 6, 3)
        h.addWidget(QLabel(tr("Compare with")))
        h.addWidget(self.cmb_analysis, 1)
        h.addWidget(self.cmb_case, 1)
        self._lay = lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        lay.addWidget(head)
        lay.addStretch(1)                                       # the place of the view until it is made
        self.cmb_analysis.currentTextChanged.connect(self._on_analysis)
        self.cmb_case.currentIndexChanged.connect(lambda _i: self.changed.emit())

    @property
    def viewer(self) -> VtkViewer:
        """The 3D view, made on the first use (the window starts without it: most sessions never compare)."""
        if self._viewer is None:
            self._viewer = VtkViewer(self)
            self._viewer.set_theme(self._theme)
            self._viewer.viewTurned.connect(self.turned)
            stretch = self._lay.takeAt(1)
            del stretch
            self._lay.addWidget(self._viewer, 1)
        return self._viewer

    def set_theme(self, name: str) -> None:
        self._theme = name
        if self._viewer is not None:
            self._viewer.set_theme(name)

    def close_viewer(self) -> None:
        """Close the 3D view when it was made (the window closes)."""
        if self._viewer is not None:
            self._viewer.close()

    def follow_camera(self, camera) -> None:
        """Use the camera of the main view (one camera: both views turn together)."""
        r = self.viewer.scene.renderer
        if r.GetActiveCamera() is camera:
            return
        r.SetActiveCamera(camera)
        self._observer = camera.AddObserver("ModifiedEvent", lambda *_a: self.isVisible() and self.viewer.render())

    def set_analyses(self, names: list[str], prefer: str = "") -> None:
        """The solved analyses to choose from; the chosen one stays, else `prefer`, else the first."""
        keep = self.cmb_analysis.currentText() or prefer
        self.cmb_analysis.blockSignals(True)
        self.cmb_analysis.clear()
        self.cmb_analysis.addItems(names)
        self.cmb_analysis.setCurrentText(keep if keep in names else (names[0] if names else ""))
        self.cmb_analysis.blockSignals(False)
        self._on_analysis(self.cmb_analysis.currentText(), emit=False)

    def forget(self) -> None:
        """Drop the drawn surface and result view: a mesh of the same key may have been replaced (a loaded results file)."""
        self._view, self._src, self._mesh_key = None, None, None
        if self._viewer is not None:
            self._viewer.scene.clear()
            self._viewer.render()

    def _on_analysis(self, name: str, emit: bool = True) -> None:
        view, cases = None, []
        if name and self.session.state(name) == "up_to_date":
            p = self.session.project_data()
            mesh = self.session.cached_mesh(p.analysis(name).mesh)
            if mesh is not None:
                res = self.session.results(name)
                src = (res, mesh.n_nodes)                   # the same result: the same view (the picture is not drawn again)
                if self._view is None or self._src is None or self._src[0] is not res or self._src[1] != src[1]:
                    self._view = describe(res, mesh.n_nodes)
                view, self._src = self._view, src
                cases = list(view.cases)
                if self._mesh_key != (key := (mesh.key, mesh.n_nodes, tuple(p.hidden_parts))):
                    self._mesh_key = key
                    self.viewer.scene.set_surface(surface_triangles(mesh, tuple(p.hidden_parts)))
        self._view = view
        if view is None:
            self._src = None
        k = self.cmb_case.currentIndex()
        self.cmb_case.blockSignals(True)
        self.cmb_case.clear()
        self.cmb_case.addItems(cases)
        self.cmb_case.setCurrentIndex(k if 0 <= k < len(cases) else 0)
        self.cmb_case.blockSignals(False)
        if emit:
            self.changed.emit()

    def _step_at(self, time: float | None) -> int:
        times = None if self._view is None else self._view.times
        return -1 if times is None or time is None else min(range(len(times)), key=lambda j: abs(float(times[j]) - time))

    def data_range(self, field: str, legend: dict) -> tuple[float, float] | None:
        """The automatic range of `field` in the chosen result under the legend options of the main view (surface only,
        symmetric, peaks cut off); None without it."""
        v = self._view
        if v is None or not v.cases or field not in v.fields:
            return None
        return self.viewer.scene.auto_range(v.field(field, max(self.cmb_case.currentIndex(), 0)), legend)

    def show_time(self, time: float, legend: dict) -> None:
        """The same picture at the output time nearest to `time` (the main view shows another one, with this `legend`: the range
        is fixed while it plays)."""
        if self._drawn is not None and self._view is not None and self._view.times is not None:
            self.show(*self._drawn[:2], legend, time)

    def show(self, field: str, scale_mult: float, legend: dict, time: float | None = None) -> bool:
        """Draw the chosen result coloured by `field` (when it has it, else its own default) with the legend options of the
        main view, a time result at the output time nearest to `time` (None: the last); False (nothing drawn) without a
        result."""
        self._drawn = (field, scale_mult, legend)
        v = self._view
        sc = self.viewer.scene
        if v is None or not v.cases:
            sc.set_coloring("Part")
            self.viewer.render()
            return False
        sc.set_legend(**legend, redraw=False)                   # the options of the main view, drawn once by the show
        self.viewer.show_result(v, max(self.cmb_case.currentIndex(), 0), field if field in v.fields else "",
                                self._step_at(time), scale_mult)
        return True
