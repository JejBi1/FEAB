"""The panels round the 3D view: a dock with a title bar and a frame, the pages in the middle, and the sizes of the panels kept
in the settings of the user for the next start."""
from __future__ import annotations

import json

from PySide6.QtCore import QByteArray, QSize, Qt
from PySide6.QtGui import QPainter
from PySide6.QtWidgets import (
    QDockWidget,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QStackedWidget,
    QStyle,
    QStyleOption,
    QToolButton,
    QWidget,
)

from feab.ui import i18n
from feab.ui.projectfile import RecentFiles

PAGE_MIN_H = 160                # px: the 3D view stays usable above a high result panel
SIDE_MIN_W = 180                # px: the model tree and the inspector can be made narrow
LARGEST = 10_000                # px: a saved size over it is damaged


class PanelDock(QDockWidget):
    """Dock with its own title bar (detach, close). Its detached window draws a frame: with such a bar a floating dock has no
    system frame and Qt draws none either, so its edge is lost on a background of the same colour. The frame is the border of
    `QDockWidget` in the style sheet."""

    def __init__(self, title: str, widget: QWidget, name: str, parent: QMainWindow) -> None:
        super().__init__(title, parent)
        self.setObjectName(name)
        self.setWidget(widget)
        self.setFeatures(QDockWidget.DockWidgetFeature.DockWidgetMovable | QDockWidget.DockWidgetFeature.DockWidgetFloatable
                         | QDockWidget.DockWidgetFeature.DockWidgetClosable)
        bar = QWidget(self)
        bar.setCursor(Qt.CursorShape.OpenHandCursor)
        lay = QHBoxLayout(bar)
        lay.setContentsMargins(6, 2, 4, 2)
        lay.setSpacing(4)
        lbl = QLabel(title, bar)
        lbl.setStyleSheet("font-weight: 600;")
        lay.addWidget(lbl, 1)
        pop = QToolButton(bar)
        pop.setProperty("icon_name", "popout")
        pop.setToolTip(i18n.tr("Detach or dock this panel"))
        pop.clicked.connect(lambda: self.setFloating(not self.isFloating()))
        close = QToolButton(bar)
        close.setText("×")
        close.clicked.connect(self.close)
        for b in (pop, close):
            b.setAutoRaise(True)
            lay.addWidget(b)
        self.setTitleBarWidget(bar)

    def paintEvent(self, event) -> None:
        super().paintEvent(event)
        if self.isFloating():
            opt = QStyleOption()
            opt.initFrom(self)
            painter = QPainter(self)
            self.style().drawPrimitive(QStyle.PrimitiveElement.PE_Widget, opt, painter, self)
            painter.end()


class PageStack(QStackedWidget):
    """Pages whose least height is the one of the shown page: a hidden page must not keep the result panel below from growing."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.currentChanged.connect(lambda _index: self.updateGeometry())

    def minimumSizeHint(self) -> QSize:
        hint, page = super().minimumSizeHint(), self.currentWidget()
        if page is None:
            return hint
        return QSize(hint.width(), max(page.minimumSizeHint().height(), page.minimumHeight(), PAGE_MIN_H))


class PanelSizes:
    """The widths and heights of the docks `tree`, `inspector`, `display` (these two share a place) and `results` of a window,
    and the place of the window itself. `waiting`: the saved sizes that are not applied yet."""

    def __init__(self, window: QMainWindow, store: RecentFiles, tree: QDockWidget, inspector: QDockWidget, display: QDockWidget,
                 results: QDockWidget) -> None:
        self.window, self.store = window, store
        self.tree, self.inspector, self.display, self.results = tree, inspector, display, results
        self.waiting = {k: int(v) for k, v in self._saved().items() if isinstance(v, (int, float)) and 0 < v < LARGEST}

    def _saved(self) -> dict:
        saved = self.store.json_value("panels")
        return saved if isinstance(saved, dict) else {}

    def _side(self) -> tuple[QDockWidget, QDockWidget]:
        """The model tree and the panel under it: the inspector or the result display, whichever is in front."""
        shown = self.display if self.display.isVisible() and not self.display.visibleRegion().isEmpty() else None
        return self.tree, shown or self.inspector

    def save(self) -> None:
        """Only what the window shows docked: a hidden or detached panel and one not restored yet keep the size saved before."""
        out = self._saved()
        docked = [d for d in self._side() if d.isVisible() and not d.isFloating()]
        if docked:
            out["side_width"] = docked[0].width()
        if len(docked) == 2:                                      # one panel alone takes the whole height
            out["tree_height"], out["inspector_height"] = (d.height() for d in docked)
        if self.results.isVisible() and not self.results.isFloating():
            out["results_height"] = self.results.height()
        self.store.settings.setValue("panels", json.dumps({**out, **self.waiting}))
        self.store.settings.setValue("window", self.window.saveGeometry())

    def restore_window(self) -> None:
        """The place and size of the window at its last close (maximized too)."""
        saved = self.store.settings.value("window")
        if isinstance(saved, QByteArray):
            self.window.restoreGeometry(saved)

    def free(self) -> None:
        """After the first layout, which gives the side panels a good width: from now on the user can make them narrow. The
        saved sizes apply now, each once and only when its panels are shown: Qt does not size a hidden one (the start page hides
        the results)."""
        self.window.layout().activate()                           # the window takes the width its content needs first
        width = self.tree.width()
        for dock in (self.tree, self.inspector):
            dock.widget().setMinimumWidth(SIDE_MIN_W)
        self.window.resizeDocks([self.tree], [width], Qt.Orientation.Horizontal)       # Qt would shrink it with the minimum
        tree, lower = self._side()
        for docks, keys, way in (([tree], ["side_width"], Qt.Orientation.Horizontal),
                                 ([tree, lower], ["tree_height", "inspector_height"], Qt.Orientation.Vertical),
                                 ([self.results], ["results_height"], Qt.Orientation.Vertical)):
            if all(k in self.waiting for k in keys) and all(d.isVisible() for d in docks):
                self.window.resizeDocks(docks, [self.waiting.pop(k) for k in keys], way)
