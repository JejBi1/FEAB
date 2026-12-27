"""The sizes of the icons and buttons in px (menu View > Icon size > Custom sizes): every change shows in the window at once,
Cancel puts the sizes back. `SizesDialog.sizes()` gives the chosen `theme.Sizes`."""
from __future__ import annotations

import dataclasses as dc
from typing import Callable

from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QCheckBox, QDialog, QDialogButtonBox, QFormLayout, QSpinBox, QVBoxLayout, QWidget

from feab.ui import theme
from feab.ui.i18n import tr

ROWS = (("icon", "Icons of the ribbon"), ("bar_icon", "Icons of the other buttons"),
        ("height", "Height of buttons and fields"), ("side", "Space beside the text of a button"),
        ("ribbon_width", "Least width of a ribbon button"))
APPLY_MS = 120                  # ms after the last change: a held arrow does not restyle the window at every step


class SizesDialog(QDialog):
    """One number per size and the switch of the low ribbon; `apply` shows the sizes in the window."""

    def __init__(self, sizes: theme.Sizes, apply: Callable[[theme.Sizes], None], parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle(tr("Sizes of icons and buttons"))
        self._apply = apply
        self._first = self._shown = sizes
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(APPLY_MS)
        self._timer.timeout.connect(self._show)
        form = QFormLayout()
        self.spins: dict[str, QSpinBox] = {}
        for key, label in ROWS:
            spin = QSpinBox(self)
            spin.setRange(*theme.SIZE_LIMITS[key])
            spin.setSuffix(" px")
            spin.valueChanged.connect(lambda _v: self._timer.start())
            form.addRow(tr(label), spin)
            self.spins[key] = spin
        self.chk_beside = QCheckBox(tr("Low ribbon: labels beside the icons"), self)
        self.chk_beside.toggled.connect(lambda _on: self._timer.start())
        form.addRow(self.chk_beside)
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel, self)
        box.button(QDialogButtonBox.StandardButton.Ok).setText("OK")
        box.button(QDialogButtonBox.StandardButton.Cancel).setText(tr("Cancel"))
        self.btn_reset = box.addButton(tr("Reset"), QDialogButtonBox.ButtonRole.ResetRole)
        self.btn_reset.clicked.connect(lambda _=False: self.set_sizes(theme.SIZES["medium"]))
        box.accepted.connect(self.accept)
        box.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(box)
        self.set_sizes(sizes)

    def sizes(self) -> theme.Sizes:
        return theme.Sizes(beside=self.chk_beside.isChecked(), **{k: s.value() for k, s in self.spins.items()})

    def set_sizes(self, sizes: theme.Sizes) -> None:
        for key, spin in self.spins.items():
            spin.setValue(dc.asdict(sizes)[key])
        self.chk_beside.setChecked(sizes.beside)

    def _show(self) -> None:
        if self.sizes() != self._shown:
            self._shown = self.sizes()
            self._apply(self._shown)

    def accept(self) -> None:
        self._timer.stop()
        self._show()
        super().accept()

    def reject(self) -> None:
        self._timer.stop()
        if self._shown != self._first:
            self._apply(self._first)
        super().reject()
