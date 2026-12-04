"""The panel "Result display": every option of how the shown result is drawn, in one place (a dock beside the view).

What: field, case / mode / state, coordinate system of the components. Deformation: scale, undeformed outline. Colour
scale: automatic or fixed range, symmetric about 0, range and min / max of the surface only, bands, colour map, min / max
markers, where the legend card stands. Value filter: draw only what reaches into a range. Reset puts the defaults back.

The panel only holds the widgets; the window connects them (it owns the result and the view), so the panel can be tested
and laid out on its own. `reset()` sets the defaults through the widgets (their signals redraw)."""
from __future__ import annotations

from PySide6.QtWidgets import (QCheckBox, QComboBox, QDoubleSpinBox, QFormLayout, QGroupBox, QHBoxLayout, QPushButton,
                               QSpinBox, QVBoxLayout, QWidget)

from feab.ui.colormaps import COLORMAPS, DEFAULT as DEFAULT_COLORMAP
from feab.ui.i18n import tr

CMAP_LABELS = {"rainbow": "Rainbow", "jet": "Jet", "turbo": "Turbo", "viridis": "Viridis", "coolwarm": "Blue-white-red",
               "grey": "Grey"}
PLACES = (("right", "Right"), ("left", "Left"), ("hidden", "Hidden"))
GLOBAL = ""                          # data of the global coordinate system in the csys box


def _spin(prefix: str = "", lo: float = -1e15, hi: float = 1e15) -> QDoubleSpinBox:
    s = QDoubleSpinBox()
    s.setRange(lo, hi)
    s.setDecimals(6)
    s.setKeyboardTracking(False)
    s.setPrefix(tr(prefix) if prefix else "")
    return s


class ResultDisplay(QWidget):
    """The widgets of the result display (see the module text); attribute names are those the window uses."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.cmb_field, self.cmb_case, self.cmb_csys = QComboBox(), QComboBox(), QComboBox()
        self.cmb_field.setToolTip(tr("The field the surface is coloured with"))
        self.cmb_case.setToolTip(tr("The load case, mode or combination that is shown"))
        self.cmb_csys.setToolTip(tr("Components of displacements and stresses also in the axes of a coordinate system"))
        self.spn_scale = _spin("deform x ", 0.0, 100.0)
        self.spn_scale.setDecimals(2)
        self.spn_scale.setSingleStep(0.5)
        self.spn_scale.setToolTip(tr("Deformation scale: multiple of the automatic one (10 % of the model size); 0 = undeformed"))
        self.chk_undef = QCheckBox(tr("Undeformed"))
        self.chk_auto = QCheckBox(tr("Auto range"))
        self.spn_lo, self.spn_hi = _spin("min "), _spin("max ")
        self.chk_sym = QCheckBox("±0")
        self.chk_sym.setToolTip(tr("Colour scale symmetric about 0 (signed fields: stress components, mode shapes)"))
        self.chk_surface = QCheckBox(tr("Surface only"))
        self.chk_surface.setToolTip(tr("Range and min / max of the surface nodes only (what can be seen)"))
        self.spn_bands = QSpinBox()
        self.spn_bands.setRange(0, 32)
        self.spn_bands.setSpecialValueText(tr("smooth"))
        self.spn_bands.setPrefix(tr("bands "))
        self.spn_bands.setToolTip(tr("Number of colour bands (smooth = continuous)"))
        self.cmb_cmap = QComboBox()
        for name in COLORMAPS:                                   # shown translated, the data is the name of the map
            self.cmb_cmap.addItem(tr(CMAP_LABELS[name]), name)
        self.cmb_cmap.setToolTip(tr("Colour map of the legend"))
        self.chk_minmax = QCheckBox(tr("Min/Max"))
        self.cmb_place = QComboBox()
        for key, label in PLACES:
            self.cmb_place.addItem(tr(label), key)
        self.cmb_place.setToolTip(tr("Where the legend stands in the view"))
        self.chk_filter = QCheckBox(tr("Show only from"))
        self.chk_filter.setToolTip(tr("Draw only the surface that reaches into the value range"))
        self.spn_flo, self.spn_fhi = _spin(), _spin("to ")
        self.btn_reset = QPushButton(tr("Reset"))
        self.btn_reset.clicked.connect(self.reset)

        def group(title: str, rows: list) -> QGroupBox:
            g = QGroupBox(tr(title))
            f = QFormLayout(g)
            f.setContentsMargins(6, 4, 6, 4)
            for row in rows:
                if isinstance(row, tuple):
                    f.addRow(tr(row[0]), row[1])
                else:
                    f.addRow(row)
            return g

        def pair(*ws) -> QWidget:
            w = QWidget()
            h = QHBoxLayout(w)
            h.setContentsMargins(0, 0, 0, 0)
            for x in ws:
                h.addWidget(x)
            return w

        lay = QVBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        lay.addWidget(group("Result", [("Field", self.cmb_field), ("Case", self.cmb_case), ("Axes", self.cmb_csys)]))
        lay.addWidget(group("Deformation", [pair(self.spn_scale, self.chk_undef)]))
        lay.addWidget(group("Colour scale", [pair(self.chk_auto, self.chk_sym, self.chk_surface), pair(self.spn_lo, self.spn_hi),
                                             pair(self.spn_bands, self.cmb_cmap), ("Legend", pair(self.cmb_place, self.chk_minmax))]))
        lay.addWidget(group("Value filter", [self.chk_filter, pair(self.spn_flo, self.spn_fhi)]))
        lay.addWidget(self.btn_reset)
        lay.addStretch(1)
        self.chk_auto.setChecked(True)
        self.spn_scale.setValue(1.0)
        self.set_csys_names([])

    @property
    def widgets(self) -> list[QWidget]:
        """The controls that need a shown result."""
        return [self.cmb_field, self.cmb_case, self.cmb_csys, self.spn_scale, self.chk_undef, self.chk_auto, self.chk_sym,
                self.chk_surface, self.spn_bands, self.cmb_cmap, self.chk_minmax, self.cmb_place, self.chk_filter, self.btn_reset]

    def set_csys_names(self, names: list[str]) -> None:
        """The coordinate systems of the project (the global one first); the chosen one stays when it still exists."""
        keep = self.cmb_csys.currentData()
        self.cmb_csys.blockSignals(True)
        self.cmb_csys.clear()
        self.cmb_csys.addItem(tr("Global"), GLOBAL)
        for n in names:
            self.cmb_csys.addItem(n, n)
        i = self.cmb_csys.findData(keep)
        self.cmb_csys.setCurrentIndex(max(i, 0))
        self.cmb_csys.blockSignals(False)

    def reset(self) -> None:
        """The default display: automatic range, smooth rainbow, no markers, legend right, no filter, scale 1."""
        self.chk_auto.setChecked(True)
        self.chk_sym.setChecked(False)
        self.chk_surface.setChecked(False)
        self.spn_bands.setValue(0)
        self.cmb_cmap.setCurrentIndex(self.cmb_cmap.findData(DEFAULT_COLORMAP))
        self.chk_minmax.setChecked(False)
        self.cmb_place.setCurrentIndex(0)
        self.chk_filter.setChecked(False)
        self.chk_undef.setChecked(False)
        self.spn_scale.setValue(1.0)
