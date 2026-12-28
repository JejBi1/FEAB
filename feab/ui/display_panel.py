"""The panel "Result display": every option of how the shown result is drawn, in one place (a dock beside the view).

What: field, case / mode / state, coordinate system of the components. Deformation: scale, undeformed outline. Colour
scale: automatic or fixed range (spin boxes or two sliders over the data range), singular peaks cut off by a percentile,
symmetric about 0, range and min / max of the surface only, bands, colour map (also reversed), values out of the range
grey, min / max markers, where the legend card stands. Value filter: draw only what reaches into a range. Reset puts the defaults back.

The panel only holds the widgets; the window connects them (it owns the result and the view), so the panel can be tested
and laid out on its own. `reset()` sets the defaults through the widgets (their signals redraw)."""
from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (QCheckBox, QComboBox, QFormLayout, QGroupBox, QHBoxLayout, QPushButton,
                               QSlider, QSpinBox, QVBoxLayout, QWidget)

from feab.ui.colormaps import COLORMAPS, DEFAULT as DEFAULT_COLORMAP, DEFAULT_BANDS
from feab.ui.field_editors import SciSpin
from feab.ui.i18n import tr
from feab.ui.result_names import NamedCombo, case_text, quantity_text
from feab.ui.richtext import symbol_tip

CMAP_LABELS = {"rainbow": "Rainbow", "jet": "Jet", "turbo": "Turbo", "viridis": "Viridis", "coolwarm": "Blue-white-red",
               "grey": "Grey"}
PLACES = (("right", "Right"), ("left", "Left"), ("hidden", "Hidden"))
GLOBAL = ""                          # data of the global coordinate system in the csys box
CLIPS = ((0.0, "No cut"), (99.9, "Cut 0.1 % peaks"), (99.5, "Cut 0.5 % peaks"), (99.0, "Cut 1 % peaks"),
         (98.0, "Cut 2 % peaks"), (95.0, "Cut 5 % peaks"))
FIELD_W = 88                         # px: the least width of a number or a list
STEPS = 1000                         # positions of a range slider over the data range


def _spin(prefix: str = "", lo: float = -1e15, hi: float = 1e15) -> SciSpin:
    """A number of any size (strains of 1e-7 too), written with a decimal point or a comma."""
    s = SciSpin(lo, hi)
    s.setRange(lo, hi)
    s.setKeyboardTracking(False)
    s.setPrefix(tr(prefix) if prefix else "")
    return s


class ResultDisplay(QWidget):
    """The widgets of the result display (see the module text); attribute names are those the window uses."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.cmb_field, self.cmb_case, self.cmb_csys = NamedCombo(quantity_text), NamedCombo(case_text), QComboBox()
        self.cmb_field.setToolTip(tr("The field the surface is coloured with"))
        self.cmb_case.setToolTip(tr("The load case, mode or combination that is shown"))
        self.cmb_csys.setToolTip(tr("Components of displacements and stresses also in the axes of a coordinate system"))
        self.spn_scale = _spin("deform x ", 0.0, 100.0)
        self.spn_scale.setStepType(SciSpin.StepType.DefaultStepType)
        self.spn_scale.setSingleStep(0.5)
        self.spn_scale.setToolTip(tr("Deformation scale: multiple of the automatic one (10 % of the model size); 0 = undeformed"))
        self.chk_undef = QCheckBox(tr("Undeformed"))
        self.chk_auto = QCheckBox(tr("Auto range"))
        self.spn_lo, self.spn_hi = _spin("min "), _spin("max ")
        self._data = (0.0, 1.0)                                  # the data range the sliders run over
        self.sld_lo, self.sld_hi = (QSlider(Qt.Orientation.Horizontal) for _ in range(2))
        for s, tip, at in ((self.sld_lo, "Lower end of the colour scale within the data range", 0),
                           (self.sld_hi, "Upper end of the colour scale within the data range (pull down to see past a peak)",
                            STEPS)):
            s.setRange(0, STEPS)
            s.setValue(at)
            s.setToolTip(tr(tip))
            s.valueChanged.connect(self._slid)
        self.cmb_clip = QComboBox()
        for p, label in CLIPS:
            self.cmb_clip.addItem(tr(label), p)
        self.cmb_clip.setToolTip(symbol_tip(tr("Automatic range without the highest (and lowest) values: singular peaks at corners, "
                                               "point loads and supports turn grey and the rest gets the whole colour scale")))
        self.chk_reverse = QCheckBox(tr("Reverse"))
        self.chk_reverse.setToolTip(tr("Colour map upside down (high values blue)"))
        self.chk_outside = QCheckBox(tr("Grey outside"))
        self.chk_outside.setToolTip(tr("Values above or below the colour range grey (else the end colours)"))
        self.chk_outside.setChecked(True)
        self.chk_sym = QCheckBox("±0")
        self.chk_sym.setToolTip(tr("Colour scale symmetric about 0 (signed fields: stress components, mode shapes)"))
        self.chk_surface = QCheckBox(tr("Surface only"))
        self.chk_surface.setToolTip(tr("Range and min / max of the surface nodes only (what can be seen)"))
        self.spn_bands = QSpinBox()
        self.spn_bands.setRange(0, 32)
        self.spn_bands.setValue(DEFAULT_BANDS)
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

        for x in (self.spn_scale, self.spn_lo, self.spn_hi, self.spn_flo, self.spn_fhi, self.spn_bands, self.cmb_cmap, self.cmb_clip):
            x.setMinimumWidth(FIELD_W)                           # they ask for the longest text: a narrow panel would cut the rows off
        lay = QVBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        lay.addWidget(group("Result", [("Field", self.cmb_field), ("Case", self.cmb_case), ("Axes", self.cmb_csys)]))
        lay.addWidget(group("Deformation", [pair(self.spn_scale, self.chk_undef)]))
        lay.addWidget(group("Colour scale", [pair(self.chk_auto, self.chk_surface), ("Peaks", self.cmb_clip),
                                             pair(self.spn_lo, self.spn_hi), ("Max", self.sld_hi), ("Min", self.sld_lo),
                                             pair(self.spn_bands, self.cmb_cmap), pair(self.chk_reverse, self.chk_sym, self.chk_outside),
                                             ("Legend", pair(self.cmb_place, self.chk_minmax))]))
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
                self.chk_surface, self.spn_bands, self.cmb_cmap, self.chk_minmax, self.cmb_place, self.chk_filter, self.btn_reset,
                self.sld_lo, self.sld_hi, self.cmb_clip, self.chk_reverse, self.chk_outside]

    @property
    def frame_widgets(self) -> list[QWidget]:
        """Those of them that a frame of beams has too: the field, the case, the scale of the deformation and the colours."""
        return [self.cmb_field, self.cmb_case, self.spn_scale, self.chk_auto, self.chk_sym, self.spn_bands, self.cmb_cmap, self.cmb_place, self.btn_reset,
                self.sld_lo, self.sld_hi, self.cmb_clip, self.chk_reverse, self.chk_outside]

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

    def set_range(self, shown: tuple[float, float], data: tuple[float, float]) -> None:
        """The range of the colour scale now (the spin boxes) and the data range the sliders run over (no signals)."""
        self._data = (float(data[0]), float(data[1]))
        for s, x in ((self.spn_lo, shown[0]), (self.spn_hi, shown[1])):
            s.blockSignals(True)
            s.setValue(x)
            s.blockSignals(False)
        self.sync_sliders()

    def sync_sliders(self) -> None:
        lo, hi = self._data
        span = hi - lo if hi > lo else 1.0
        for s, x in ((self.sld_lo, self.spn_lo.value()), (self.sld_hi, self.spn_hi.value())):
            s.blockSignals(True)
            s.setValue(round(min(max((x - lo) / span, 0.0), 1.0) * STEPS))
            s.blockSignals(False)

    def _slid(self, _v: int) -> None:
        """A slider moved: a fixed range at that place of the data range (the spin boxes follow and redraw)."""
        lo, hi = self._data
        a, b = sorted((self.sld_lo.value(), self.sld_hi.value()))
        b = max(b, a + 1)
        for s, x in ((self.spn_lo, lo + (hi - lo) * a / STEPS), (self.spn_hi, lo + (hi - lo) * b / STEPS)):
            s.blockSignals(True)
            s.setValue(x)
            s.blockSignals(False)
        if self.chk_auto.isChecked():
            self.chk_auto.setChecked(False)                         # its signal redraws with the range of the sliders
        else:
            self.spn_hi.valueChanged.emit(self.spn_hi.value())

    def reset(self) -> None:
        """The default display: automatic range, rainbow in DEFAULT_BANDS bands, no markers, legend right, no filter, scale 1."""
        self.chk_auto.setChecked(True)
        self.chk_sym.setChecked(False)
        self.chk_surface.setChecked(False)
        self.spn_bands.setValue(DEFAULT_BANDS)
        self.cmb_cmap.setCurrentIndex(self.cmb_cmap.findData(DEFAULT_COLORMAP))
        self.cmb_clip.setCurrentIndex(0)
        self.chk_reverse.setChecked(False)
        self.chk_outside.setChecked(True)
        self.chk_minmax.setChecked(False)
        self.cmb_place.setCurrentIndex(0)
        self.chk_filter.setChecked(False)
        self.chk_undef.setChecked(False)
        self.spn_scale.setValue(1.0)
