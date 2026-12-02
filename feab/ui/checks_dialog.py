"""The result of `check_setup` in a dialog: errors block the solve, warnings ask, notes only inform."""
from __future__ import annotations

from PySide6.QtGui import QBrush, QColor
from PySide6.QtWidgets import (QAbstractItemView, QDialog, QDialogButtonBox, QHeaderView, QLabel, QTableWidget, QTableWidgetItem,
                               QVBoxLayout, QWidget)

from feab.app.checks import worst_level
from feab.ui.i18n import tr

_COLOR = {"error": "#c62828", "warning": "#b26a00", "info": "#37474f"}
COUNT = {"error": ("{n} error", "{n} errors"), "warning": ("{n} warning", "{n} warnings"), "info": ("{n} note", "{n} notes")}


class CheckDialog(QDialog):
    """Lists the items of `check_setup`. With an error only Close is offered; with warnings 'Solve anyway' / 'Cancel';
    otherwise OK (`exec()` is accepted = go on)."""

    def __init__(self, analysis: str, items: list[dict], *, solving: bool = True, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.items = items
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
            for c, text in enumerate((it["level"], it["item"], it["message"])):
                cell = QTableWidgetItem(text)
                cell.setForeground(QBrush(QColor(_COLOR[it["level"]])))
                self.table.setItem(r, c, cell)
        hh = self.table.horizontalHeader()
        hh.setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        hh.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        hh.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        self.table.resizeRowsToContents()
        lay.addWidget(self.table, 1)
        box = QDialogButtonBox()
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
