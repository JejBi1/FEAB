"""The ribbon under the phase bar: groups of large buttons (icon over the label, caption under the group) with the actions of
the shown phase.

`Ribbon.set_groups(groups)` builds it from `[(caption, [Item, ...]), ...]`; an `Item` runs a callable or opens the
dialog of a session command. Which commands a result can take is declared by the command itself (`@command(results=...)`,
listed by `Session.commands()`), so `availability(meta, kind, solved)` decides the state of every command button: '' =
available, else the reason that the button shows as its tool tip while it is greyed (`Ribbon.set_available`)."""
from __future__ import annotations

import dataclasses as dc
from typing import Callable

from PySide6.QtCore import QSize, Qt
from PySide6.QtWidgets import QFrame, QHBoxLayout, QLabel, QScrollArea, QSizePolicy, QToolButton, QVBoxLayout, QWidget

from feab.ui import theme
from feab.ui.i18n import enum_title, tr
from feab.ui.richtext import literal

SEP_WIDTH = 3                   # px of a group separator
LABEL_PAD = 26                  # px around the label of a button (padding, border, the style's margins)
ICON_GAP = 6                    # px between an icon and the label beside it


@dc.dataclass(frozen=True)
class Item:
    key: str                              # a session command (opens its dialog) or a name of the window's own action
    label: str
    icon: str
    run: Callable[[], object] | None = None
    tip: str = ""
    checkable: bool = False


def availability(meta: dict, kind: str, solved: bool) -> str:
    """'' when a command with the metadata `meta` (an entry of `Session.commands()`) can run on the shown analysis, else the
    reason. `kind` = the result kind (`result_overview`), `solved` = the analysis has an up-to-date result."""
    kinds = meta.get("results") or []
    if not kinds:
        return ""
    if not solved:
        return tr("Solve the analysis first") if meta.get("solved", True) else ""
    if kind not in kinds:
        return tr("Needs a {kinds} result (this one: {kind})", kinds=" / ".join(enum_title(k, "result") for k in kinds),
                  kind=enum_title(kind, "result") or "-")
    return ""


class Ribbon(QWidget):
    """Groups of tool buttons; `buttons[key]` gives the button of an item."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("ribbon")
        self.buttons: dict[str, QToolButton] = {}
        self.sizes = theme.SIZES["medium"]                        # View > Icon size; applies at the next set_groups
        self._tips: dict[str, str] = {}
        self._lay = QHBoxLayout(self)
        self._lay.setContentsMargins(6, 2, 6, 2)
        self._lay.setSpacing(2)

    def scroll_area(self) -> QScrollArea:
        """The ribbon in a scroll area: a narrow window scrolls it instead of squeezing it."""
        area = QScrollArea()
        area.setObjectName("ribbonArea")
        area.setWidget(self)
        area.setWidgetResizable(True)
        area.setFrameShape(QFrame.Shape.NoFrame)
        area.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        return area

    def set_groups(self, groups: list[tuple[str, list[Item]]], icon_color: str) -> None:
        while self._lay.count():
            it = self._lay.takeAt(0)
            if it.widget() is not None:
                it.widget().hide()                                # it is freed later, the new buttons stand there now
                it.widget().deleteLater()
        self.buttons, self._tips, self._boxes = {}, {}, []
        px, beside = self.sizes.icon, self.sizes.beside
        for gi, (caption, items) in enumerate(groups):
            if gi:
                sep = QFrame()
                sep.setFrameShape(QFrame.Shape.VLine)
                sep.setObjectName("ribbonSep")
                self._lay.addWidget(sep)
            box = QWidget()
            v = QVBoxLayout(box)
            v.setContentsMargins(0, 0, 0, 0)
            v.setSpacing(0)
            row = QHBoxLayout()
            row.setSpacing(1)
            self._boxes.append((box, row.spacing()))
            v.addLayout(row)
            self._lay.addWidget(box)                              # in the window first: its style sheet sizes the labels
            for item in items:
                b = QToolButton()
                b.setObjectName("ribbonBtn")
                b.setText(tr(item.label))
                b.setProperty("icon_name", item.icon)
                b.setIcon(theme.svg_icon(item.icon, color=icon_color, size=px))
                b.setIconSize(QSize(px, px))
                b.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon if beside
                                     else Qt.ToolButtonStyle.ToolButtonTextUnderIcon)
                b.setAutoRaise(True)
                b.setCheckable(item.checkable)
                row.addWidget(b)
                b.ensurePolished()
                label = b.fontMetrics().horizontalAdvance(b.text()) + (px + ICON_GAP if beside else 0)
                b.setMinimumWidth(max(self.sizes.ribbon_width, label + LABEL_PAD))                    # never an elided label
                b.setSizePolicy(QSizePolicy.Policy.Minimum, QSizePolicy.Policy.Fixed)                # a narrow window scrolls
                self._tips[item.key] = tr(item.tip or item.label)
                b.setToolTip(self._tips[item.key])
                if item.run is not None:
                    b.clicked.connect(lambda _=False, f=item.run: f())
                self.buttons[item.key] = b
            cap = QLabel(tr(caption).upper())
            cap.setObjectName("ribbonCaption")
            cap.setAlignment(Qt.AlignmentFlag.AlignCenter)
            cap.setVisible(not beside)
            v.addWidget(cap)
        self._lay.addStretch(1)
        # the scroll area keeps this width (the new buttons are not shown yet, so the layout cannot tell): a narrow window
        # scrolls the ribbon instead of squeezing the labels
        m = self._lay.contentsMargins()
        width = m.left() + m.right() + sum(sum(b.minimumWidth() for b in self.buttons.values() if b.parentWidget() is box)
                                           + row_gap * (len(box.findChildren(QToolButton)) - 1) for box, row_gap in self._boxes)
        self.setMinimumWidth(width + (2 * len(self._boxes) - 1) * (self._lay.spacing() + SEP_WIDTH))

    def set_available(self, key: str, reason: str) -> None:
        """Grey a button with the reason as its tool tip ('' = available, the tool tip of the item)."""
        b = self.buttons.get(key)
        if b is not None:
            b.setEnabled(not reason)
            b.setToolTip(literal(reason) if reason else self._tips.get(key, ""))      # a reason may quote a result kind
