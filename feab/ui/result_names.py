"""Readable names of the quantities and cases of a result (both languages) and the combo box that shows them.

A result names its fields with codes: 'Sxx [MPa]', 'T [degC]', 'contact_pressure', 'von_mises_rms_MPa', in the axes of a
coordinate system 'Srr [MPa] (CS1)'. The commands, the tests and the other windows need the codes, so the widgets keep them and
only show the names: `quantity_text('contact_pressure')` -> 'Contact pressure [MPa]'. The names are in `feab.ui.field_labels.VALUES`
under "quantity.<code without its unit>"; an optional module gives those of its own fields in its ENUMS.

`legend_text` is the short form for the colour bar of the 3D view (a symbol stays a symbol; the font of the view has no Greek
letters, so there are none in these names).

`NamedCombo(name_of)` is a combo box whose items keep the codes (`currentText`, `itemText`, `findText`) and show the names."""
from __future__ import annotations

import re
from collections.abc import Callable

from PySide6.QtCore import QSize, Qt
from PySide6.QtWidgets import QComboBox, QStyle, QStyledItemDelegate, QStyleOptionComboBox, QStylePainter

from feab.ui.i18n import enum_title, language, lookup, tr
from feab.ui.numbers import unit_text

_FIELD_RE = re.compile(r"(.*?)(?: \[([^\]]*)\])?(?: \((.*)\))?")                       # stem, [unit], (coordinate system)
_CODE_UNIT_RE = re.compile(r"(\w+)_(mm2Hz|g2Hz|MPa2Hz|mm|MPa|g|Hz|s)")               # the unit at the end of 'u_psd_mm2Hz'
_CODE_UNITS = {"mm2Hz": "mm^2/Hz", "g2Hz": "g^2/Hz", "MPa2Hz": "MPa^2/Hz"}
_UNITS = {"contact_pressure": "MPa", "contact_shear": "MPa", "contact_opening": "mm", "contact_slip": "mm"}
_COMPONENTS = (("U", "Displacement {name}"), ("V", "Velocity {name}"), ("S", "Stress {name}"))
_SYMBOL_RE = re.compile(r"von Mises|Tresca|\|?(?:[A-Z][A-Za-z0-9]{0,3}|[aqu]|dT)\|?")      # |U|, Sxx, dT, PEEQ: in every language
_FACE_RE = re.compile(r"(.*) (top|bottom)")                                               # a face of a shell: 'Sxx top'
_FACES = {"top": "{name}, top face", "bottom": "{name}, bottom face"}
_CASES = {"(no load)": re.compile(r"\(no load\)"),
          "Mode {n}": re.compile(r"Mode (?P<n>\d+)"),
          "Mode {n} ({value})": re.compile(r"Mode (?P<n>\d+) \((?P<value>.*)\)"),
          "step {n} (load factor {value})": re.compile(r"step (?P<n>\d+) \(load factor (?P<value>.*)\)"),
          "Step {n}: {name} x{factor} (t = {t})": re.compile(r"Step (?P<n>\d+): (?P<name>.*) x(?P<factor>[-+.\de]+) \(t = (?P<t>[-+.\de]+)\)", re.DOTALL),
          "Step {n}: {name} x{factor}": re.compile(r"Step (?P<n>\d+): (?P<name>.*) x(?P<factor>[-+.\de]+)", re.DOTALL)}      # the cases FEAB names itself


def _parts(code: str) -> tuple[str, str, str]:
    """(stem, unit, coordinate system) of the code of a field."""
    stem, unit, cs = _FIELD_RE.fullmatch(code).groups()
    if unit is None and (m := _CODE_UNIT_RE.fullmatch(stem)):
        stem, unit = m.group(1), _CODE_UNITS.get(m.group(2), m.group(2))
    return stem, unit if unit is not None else _UNITS.get(stem, ""), cs or ""


def _with_unit(name: str, unit: str, cs: str) -> str:
    u = unit_text(unit)
    return name + (f" [{u}]" if u else "") + (f" ({cs})" if cs else "")


def quantity_name(code: str, lang: str = "") -> str:
    """The name of a quantity without its unit: 'von_mises_MPa' -> 'von Mises stress'; the code itself when it has none. `lang`:
    another language than that of the window."""
    stem = _parts(code)[0]
    if m := _FACE_RE.fullmatch(stem):
        return lookup(_FACES[m[2]], lang or language()).format(name=quantity_name(m[1], lang))
    name = enum_title(stem, "quantity", lang)
    if name != stem:
        return name
    if re.fullmatch(r"[UVS][xyzrt123]{1,2}|\|[UV]\|", stem):
        return lookup(next(t for c, t in _COMPONENTS if c in stem[:2]), lang or language()).format(name=stem)
    return stem


def quantity_text(code: str) -> str:
    """The name of a field with its unit in the language of the window: 'T [degC]' -> 'Temperature T [°C]'."""
    return _with_unit(quantity_name(code), *_parts(code)[1:]) if code else ""


def legend_text(code: str, lang: str = "") -> str:
    """The title of the colour bar: 'T [degC]' -> 'T [°C]'; a code in words gets its name ('contact_pressure')."""
    stem, unit, cs = _parts(code)
    if m := _FACE_RE.fullmatch(stem):
        return _with_unit(lookup(_FACES[m[2]], lang or language()).format(name=legend_text(m[1], lang)), unit, cs)
    return _with_unit(stem if _SYMBOL_RE.fullmatch(stem) else quantity_name(code, lang), unit, cs)


def case_text(name: str) -> str:
    """A case of a result: 'Mode 2 (113 Hz)' in the language of the window; the name of a load case stays."""
    for text, pattern in _CASES.items():
        if m := pattern.fullmatch(name):
            return tr(text, **m.groupdict())
    return name


class NameDelegate(QStyledItemDelegate):
    """Shows the names of the codes in the cells (`name_of`); the cells keep the codes."""

    def __init__(self, name_of: Callable[[str], str], parent) -> None:
        super().__init__(parent)
        self._name_of = name_of

    def displayText(self, value, _locale) -> str:
        return self._name_of(str(value))


class NamedCombo(QComboBox):
    """See the module text."""

    def __init__(self, name_of: Callable[[str], str], parent=None) -> None:
        super().__init__(parent)
        self.name_of = name_of
        self.setItemDelegate(NameDelegate(name_of, self))

    def shown_text(self) -> str:
        """What the user reads: the name of the current item."""
        return self.name_of(self.currentText())

    def _wider(self, size: QSize) -> QSize:
        """`size` made for the codes, changed for the names."""
        fm, codes = self.fontMetrics(), [self.itemText(i) for i in range(self.count())]
        if codes:
            names = max(fm.horizontalAdvance(self.name_of(c)) for c in codes)
            size.setWidth(size.width() + names - max(fm.horizontalAdvance(c) for c in codes))
        return size

    def sizeHint(self) -> QSize:
        return self._wider(super().sizeHint())

    def showPopup(self) -> None:
        self.view().setMinimumWidth(self.view().sizeHintForColumn(0) + 2 * self.style().pixelMetric(QStyle.PixelMetric.PM_ScrollBarExtent))
        super().showPopup()

    def paintEvent(self, _event) -> None:
        p, opt = QStylePainter(self), QStyleOptionComboBox()
        self.initStyleOption(opt)
        opt.currentText = self.fontMetrics().elidedText(self.shown_text(), Qt.TextElideMode.ElideRight, self.width() - 24)
        p.drawComplexControl(QStyle.ComplexControl.CC_ComboBox, opt)
        p.drawControl(QStyle.ControlElement.CE_ComboBoxLabel, opt)
