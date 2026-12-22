"""The list of the installed optional modules with a switch for each (menu Tools > Optional modules). The choice is saved for the
window, the MCP server and the command line and holds from their next start (`feab.modules.set_disabled`)."""
from __future__ import annotations

import os

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QCheckBox, QDialog, QDialogButtonBox, QGridLayout, QLabel, QVBoxLayout, QWidget

from feab import modules
from feab.ui import i18n
from feab.ui.i18n import tr


class ModulesDialog(QDialog):
    """One row per module: its switch and what it is for."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle(tr("Optional modules"))
        self.setMinimumWidth(560)
        lay = QVBoxLayout(self)
        head = QLabel(tr("Modules add tools, loads, analyses and calculators. A change applies from the next start of FEAB."), self)
        head.setWordWrap(True)
        lay.addWidget(head)
        off = modules.disabled()
        grid = QGridLayout()
        self.boxes: dict[str, QCheckBox] = {}
        for r, m in enumerate(modules.installed()):
            box = QCheckBox(m.name, self)
            box.setChecked("all" not in off and m.name not in off)
            text = QLabel(m.titles.get(i18n.language(), m.title), self)
            text.setWordWrap(True)
            grid.addWidget(box, r, 0, Qt.AlignmentFlag.AlignTop)
            grid.addWidget(text, r, 1)
            self.boxes[m.name] = box
        grid.setColumnStretch(1, 1)
        lay.addLayout(grid)
        if not self.boxes:
            lay.addWidget(QLabel(tr("No optional module is installed."), self))
        self.fixed = modules.DISABLED_ENV in os.environ
        if self.fixed:
            lay.addWidget(QLabel(tr("The choice is given by the environment variable {name}.", name=modules.DISABLED_ENV), self))
            for box in self.boxes.values():
                box.setEnabled(False)
        self.message = QLabel(self)
        self.message.setWordWrap(True)
        self.message.setTextFormat(Qt.TextFormat.PlainText)           # an error with a path
        self.message.hide()
        lay.addWidget(self.message)
        lay.addStretch(1)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel, self)
        buttons.button(QDialogButtonBox.StandardButton.Cancel).setText(tr("Cancel"))
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay.addWidget(buttons)

    def accept(self) -> None:
        if not self.fixed and self.boxes:
            gone = {n for n in modules.disabled() if n not in self.boxes and n != "all"}       # not installed now: the choice stays
            try:
                modules.set_disabled(gone | {n for n, box in self.boxes.items() if not box.isChecked()})
            except OSError as e:
                self.message.setText(tr("The choice cannot be saved: {error}", error=e))
                self.message.show()
                return
        super().accept()
