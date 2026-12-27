"""The result of `check_setup` in a dialog: errors block the solve, warnings ask, notes only inform."""
from __future__ import annotations

import re

from PySide6.QtGui import QBrush, QColor
from PySide6.QtWidgets import (QAbstractItemView, QDialog, QDialogButtonBox, QHeaderView, QLabel, QTableWidget, QTableWidgetItem,
                               QVBoxLayout, QWidget)

from feab.app.checks import worst_level
from feab.ui import i18n
from feab.ui.i18n import tr
from feab.ui.tips import kind_title

_COLOR = {"error": "#c62828", "warning": "#b26a00", "info": "#37474f"}
COUNT = {"error": ("{n} error", "{n} errors"), "warning": ("{n} warning", "{n} warnings"), "info": ("{n} note", "{n} notes")}
LEVEL = {"error": "error", "warning": "warning", "info": "note"}
_WORST = re.compile(r"\bworst element (\d+) at ")
_ITEM = re.compile(r"(mesh|selection|setting|link|analysis|part|load case|material) ('.*)", re.DOTALL)
_FEATURE = re.compile(r"(support|load|connection|probe) (\w+)(.*?)( \(case '.*'\))?", re.DOTALL)


def item_text(item: str) -> str:
    """What a row of the check is about, in the language of the window: "mesh 'default'", "load pressure 'P' (case 'LC1')"."""
    if i18n.language() == "en":
        return item
    if m := _ITEM.fullmatch(item):
        return f"{tr(m[1])} {m[2]}"
    if m := _FEATURE.fullmatch(item):
        case = f" ({tr('load case')}{m[4][6:]}" if m[4] else ""
        return f"{tr(m[1])} {kind_title(m[2])}{m[3]}{case}"
    return tr(item)


def message_text(message: str) -> str:
    """The message of a row in the language of the window; the codes of analyses, supports and loads in it get their names."""
    def value(v: str) -> str:
        names = [kind_title(x) for x in v.split(" / ")]        # "sine_base / random_base"
        if names != v.split(" / "):
            return " / ".join(names)
        return out if (out := item_text(v)) != v else i18n.phrase(v)
    return message if i18n.language() == "en" else i18n.sentence(message, value)


class CheckDialog(QDialog):
    """Lists the items of `check_setup`. With an error only Close is offered; with warnings 'Solve anyway' / 'Cancel';
    otherwise OK (`exec()` is accepted = go on)."""

    def __init__(self, analysis: str, items: list[dict], *, solving: bool = True, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.items = items
        self.element = -1                       # the element to show in the model after the dialog is closed
        self.level = worst_level(items)
        self.setWindowTitle(tr("Check of the setup: {analysis}", analysis=analysis))
        self.resize(820, 380)
        lay = QVBoxLayout(self)
        n = {lv: sum(1 for i in items if i["level"] == lv) for lv in ("error", "warning", "info")}
        if not items:
            head = tr("Nothing to report: the setup looks complete.")
        else:
            head = ", ".join(tr(COUNT[lv][n[lv] != 1], n=n[lv]) for lv in n if n[lv])
            if self.level == "error" and solving:
                head += tr(" - fix the errors before solving.")
            elif self.level == "warning" and solving:
                head += tr(" - solve anyway?")
        lay.addWidget(QLabel(head))
        self.table = QTableWidget(len(items), 3)
        self.table.setHorizontalHeaderLabels([tr("Level"), tr("Item"), tr("Message")])
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setWordWrap(True)
        for r, it in enumerate(items):
            for c, text in enumerate((tr(LEVEL[it["level"]]), item_text(it["item"]), message_text(it["message"]))):
                cell = QTableWidgetItem(text)
                cell.setForeground(QBrush(QColor(_COLOR[it["level"]])))
                self.table.setItem(r, c, cell)
        hh = self.table.horizontalHeader()
        hh.setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        hh.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        hh.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        hh.sectionResized.connect(lambda *_: self.table.resizeRowsToContents())   # the height belongs to the final width
        self.table.resizeRowsToContents()
        lay.addWidget(self.table, 1)
        box = QDialogButtonBox()
        self._worst = [int(m[1]) if (m := _WORST.search(i["message"])) else -1 for i in items]
        if max(self._worst, default=-1) >= 0:
            self.btn_show = box.addButton(tr("Show the worst element in the model"), QDialogButtonBox.ButtonRole.ActionRole)
            self.btn_show.setToolTip(tr("Close this window and zoom to the element: the one of the chosen row, else the first one"))
            self.btn_show.setAutoDefault(False)
            self.btn_show.clicked.connect(lambda _=False: self._show_worst())
        if solving and self.level == "error":
            box.addButton(QDialogButtonBox.StandardButton.Close)
            box.rejected.connect(self.reject)
        elif solving and self.level == "warning":
            ok = box.addButton("Solve anyway", QDialogButtonBox.ButtonRole.AcceptRole)
            ok.setDefault(False)
            box.addButton(QDialogButtonBox.StandardButton.Cancel).setDefault(True)
            box.accepted.connect(self.accept)
            box.rejected.connect(self.reject)
        else:
            box.addButton(QDialogButtonBox.StandardButton.Ok)
            box.accepted.connect(self.accept)
        lay.addWidget(box)

    def _show_worst(self) -> None:
        chosen = [self._worst[i.row()] for i in self.table.selectedItems()] + self._worst
        self.element = next(e for e in chosen if e >= 0)
        self.reject()
