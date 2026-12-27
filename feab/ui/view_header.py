"""The bar over the 3D view: its buttons lose their texts when the room is short, so the bar never decides how narrow the window
can be (a laptop screen scaled to 150 % is 1280 px wide)."""
from __future__ import annotations

from PySide6.QtCore import QEvent, QSize, Qt
from PySide6.QtGui import QPainter
from PySide6.QtWidgets import QHBoxLayout, QLabel, QToolButton, QWidget

HINT_W = 90                     # px the hint keeps before the buttons lose their texts
GAP = 4                         # px between the icon and the text of a button (QToolButton.sizeHint; it adds two spaces too)
SLACK = 48                      # px more before the texts come back: the width of the other form is an estimate (no flicker)


class HintLabel(QLabel):
    """A line of text that ends with "..." when it does not fit; the whole text is in its tool tip then."""

    def minimumSizeHint(self) -> QSize:
        return QSize(0, super().minimumSizeHint().height())

    def paintEvent(self, _event) -> None:
        shown = self.fontMetrics().elidedText(self.text(), Qt.TextElideMode.ElideRight, self.width())
        tip = self.text() if shown != self.text() else ""
        if self.toolTip() != tip:
            self.setToolTip(tip)
        QPainter(self).drawText(self.rect(), int(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft), shown)


class ViewHeader(QWidget):
    """The widgets side by side, `hint` among them takes what is left. The tool buttons show icon and text, or only the icon."""

    def __init__(self, widgets: list[QWidget], hint: QLabel) -> None:
        super().__init__()
        self.setObjectName("vpHeader")
        lay = QHBoxLayout(self)
        lay.setContentsMargins(6, 3, 6, 3)
        lay.setSpacing(6)
        for w in widgets:
            lay.addWidget(w, 1 if w is hint else 0)
        self._widgets = [w for w in widgets if w is not hint]
        self._buttons = [w for w in widgets if isinstance(w, QToolButton)]
        self._short = False
        for b in self._buttons:
            if not b.toolTip():
                b.setToolTip(b.text())

    def _width(self, short: bool) -> int:
        """The width the bar needs with the short or the full buttons."""
        lay = self.layout()
        m = lay.contentsMargins()
        out = m.left() + m.right() + lay.spacing() * len(self._widgets)
        for w in self._widgets:
            out += w.sizeHint().width()
            if w in self._buttons and short != self._short:                      # its size hint is of the other form
                text = w.fontMetrics().horizontalAdvance(w.text() + "  ") + GAP
                out += -text if short else text
        return out

    def minimumSizeHint(self) -> QSize:
        return QSize(self._width(True), super().minimumSizeHint().height())

    def _fit(self) -> None:
        short = self.width() < self._width(False) + HINT_W + (SLACK if self._short else 0)
        if short != self._short:
            style = Qt.ToolButtonStyle.ToolButtonIconOnly if short else Qt.ToolButtonStyle.ToolButtonTextBesideIcon
            for b in self._buttons:
                b.setToolButtonStyle(style)
            self._short = short

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._fit()

    def event(self, e: QEvent) -> bool:
        if e.type() == QEvent.Type.LayoutRequest:                 # a text or the font has changed
            self._fit()
        return super().event(e)
