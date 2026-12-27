"""The list "Quality" above the form of a mesh: coarse to very fine. A choice fills the element size, the smallest size and the elements
around round shapes with values that fit the model (`feab.mesh.sizing`); they stay in the form and can be changed. Values that are
those of no quality are "own values"."""
from __future__ import annotations

from collections.abc import Callable
from typing import Any

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QApplication, QComboBox, QHBoxLayout, QLabel, QVBoxLayout, QWidget

from feab.mesh.sizing import QUALITIES
from feab.ui import i18n
from feab.ui.i18n import enum_title
from feab.ui.model_preview import FILLS

EVEN_MESH = ("hex20",)                      # element types that take the size only


def count_text(n: int) -> str:
    """260000 -> '260 000'."""
    return f"{n:,}".replace(",", " ")


class MeshQuality(QWidget):
    """`known()` = the presets when they are at hand (quality -> values), else {}; `find()` works them out (it may read the
    geometry first). `chosen` carries the values for the form."""

    chosen = Signal(dict)
    failed = Signal(str)

    def __init__(self, known: Callable[[], dict], find: Callable[[], dict], errors: tuple = (Exception,), parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._find, self._errors = find, errors
        self._presets: dict[str, dict] = known()
        self._even = False
        self.combo = QComboBox()
        self.combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.combo.setMinimumContentsLength(10)
        self.combo.setToolTip(i18n.tr("Fills the element size and the values that go with it by the walls and the round shapes of the model. "
                                      "You can change them below."))
        self.combo.addItem(i18n.tr("own values"), "")
        for q in QUALITIES:
            self.combo.addItem(enum_title(q, "display_quality"), q)
        self.info = QLabel()
        self.info.setWordWrap(True)
        self.info.setStyleSheet("color: gray;")
        row = QHBoxLayout()
        row.addWidget(QLabel(i18n.tr("Quality (fineness)")))
        row.addWidget(self.combo, 1)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 4)
        lay.addLayout(row)
        lay.addWidget(self.info)
        self.combo.activated.connect(self._activated)
        self._name_items()
        self.show_values({})

    def _values(self, quality: str) -> dict[str, Any]:
        """What a quality puts into the form."""
        p = self._presets[quality]
        return {"size": p["size"]} if self._even else {k: p[k] for k in FILLS}

    def _name_items(self) -> None:
        """The names with the size: 'Fine: 2.9 mm'."""
        for i, q in enumerate(QUALITIES, start=1):
            name = enum_title(q, "display_quality")
            if q in self._presets:
                name = f"{name}: {self._presets[q]['size']:g} mm"
                self.combo.setItemData(i, i18n.tr("Roughly {n} elements.", n=count_text(self._presets[q]["elements"])), Qt.ItemDataRole.ToolTipRole)
            self.combo.setItemText(i, name)
        view = self.combo.view()
        view.setTextElideMode(Qt.TextElideMode.ElideNone)
        view.setMinimumWidth(view.sizeHintForColumn(0) + 24)

    def show_values(self, values: dict) -> None:
        """The form has these values now: the list shows the quality they belong to."""
        self._even = values.get("element") in EVEN_MESH
        same = next((q for q in self._presets if values and all(abs(float(values.get(k) or 0) - v) <= 1e-9 * max(abs(v), 1.0)
                                                              for k, v in self._values(q).items())), "")
        self.combo.setCurrentIndex(self.combo.findData(same))
        if same and not self._even:
            self.info.setText(i18n.tr("Roughly {n} elements.", n=count_text(self._presets[same]["elements"])))
        self.info.setVisible(bool(same) and not self._even)

    def _activated(self, index: int) -> None:
        q = self.combo.itemData(index)
        if q and not self._presets:
            QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
            try:
                self._presets = self._find()
            except self._errors as e:
                self.combo.setCurrentIndex(0)
                self.failed.emit(i18n.problem(e))
                return
            finally:
                QApplication.restoreOverrideCursor()
            self._name_items()
        if not q or q not in self._presets:
            self.combo.setCurrentIndex(0)
            return
        self.chosen.emit(self._values(q))
