"""The section picker: the type of the section as a row of buttons with a small sketch (I, U, L, T, rectangle, circle, tube,
hollow rectangle, bent C), then an EN profile from the tables of its families (IPE, HEA, ..., UPN, L, CHS, SHS, RHS) or the
own dimensions of the parametric shape, and a line with the area and the second moments of what is chosen.

`SectionEditor` is the editor of a field `{profile, shape, dims}` of the forms (`feab.ui.forms`), its value
{"profile": name} or {"shape": s, "dims": {...}}; `SectionDialog` the same in a dialog (the sections of the frame editor).
"""
from __future__ import annotations

import inspect
from functools import lru_cache
from typing import Any

from PySide6.QtCore import QByteArray, QRectF, QSize, Qt, Signal
from PySide6.QtGui import QIcon, QPainter, QPixmap
from PySide6.QtWidgets import (QComboBox, QDialog, QDialogButtonBox, QFormLayout, QHBoxLayout, QLabel, QLineEdit,
                               QToolButton, QVBoxLayout, QWidget)

from feab.analytic import profiles, shapes
from feab.analytic.section import SectionError
from feab.ui import i18n
from feab.ui.richtext import symbol_html

# the types in the order of the buttons: (shape of `shapes.SHAPES`, title, sketch path in a 24 x 24 box, fill rule)
TYPES: list[tuple[str, str, str]] = [
    ("i", "I section", "M4,4H20V7H13.5V17H20V20H4V17H10.5V7H4Z"),
    ("channel", "U channel", "M6,4H18V7H9.2V17H18V20H6Z"),
    ("angle", "L angle", "M6,4H9.2V16.8H19V20H6Z"),
    ("tee", "T section", "M4,4H20V7.2H13.6V20H10.4V7.2H4Z"),
    ("rect", "Rectangle", "M6,4H18V20H6Z"),
    ("circle", "Circle", "M12,4A8,8 0 1 1 11.99,4Z"),
    ("tube", "Tube", "M12,4A8,8 0 1 1 11.99,4Z M12,7A5,5 0 1 0 12.01,7Z"),
    ("rhs", "Hollow rectangle (SHS, RHS)", "M5,4H19V20H5Z M8,7V17H16V7Z"),
    ("sheet_channel", "Bent C (sheet)", "M18,4H7V20H18V18.4H8.6V5.6H18Z"),
]
TYPE_TITLE = {k: t for k, t, _p in TYPES}
FAMILY_PREFIX = {"i": ("IPE", "HE"), "channel": ("UP",), "angle": ("L",), "tube": ("CHS",), "rhs": ("SHS", "RHS")}
OPTIONAL_DIMS = {"i": ("r", "b2", "tf2"), "channel": ("r",), "angle": ("b", "r1", "r2"), "tee": ("r",), "rhs": ("b", "ro", "ri"),
                 "sheet_channel": ("ri",)}
DIM_TITLES = {"h": "Height h", "b": "Width b", "tw": "Web thickness t_w", "tf": "Flange thickness t_f", "t": "Thickness t",
              "d": "Diameter d", "D": "Outer diameter D", "r": "Root radius r", "b2": "Bottom flange width b_2",
              "tf2": "Bottom flange thickness t_f2", "ro": "Outer corner radius r_o", "ri": "Inner radius r_i",
              "r1": "Root radius r_1", "r2": "Toe radius r_2"}
OWN = "Own dimensions"


def required_dims(shape: str) -> list[str]:
    return [n for n, p in inspect.signature(shapes.SHAPES[shape]).parameters.items()
            if p.default is inspect.Parameter.empty]


@lru_cache(maxsize=1)
def families_by_type() -> dict[str, list[tuple[str, list[str]]]]:
    """{type: [(family title, [profile names])]} of the EN tables."""
    out: dict[str, list] = {}
    for title, names in profiles.families().items():
        first = names[0] if names else ""
        for typ, prefixes in FAMILY_PREFIX.items():
            if any(first.startswith(p) for p in prefixes):
                out.setdefault(typ, []).append((title, names))
                break
    return out


def type_of_profile(name: str) -> tuple[str, str] | None:
    """(type, family title) of an EN profile name of the tables; None when it is not there."""
    for typ, fams in families_by_type().items():
        for title, names in fams:
            if name in names:
                return typ, title
    return None


def sketch_icon(path: str, color: str, px: int = 28) -> QIcon:
    """The sketch of a type: the outline filled lightly, drawn in `color`."""
    from PySide6.QtSvg import QSvgRenderer
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24"><path d="{path}" fill="{color}" fill-opacity="0.22" '
           f'fill-rule="evenodd" stroke="{color}" stroke-width="1.3" stroke-linejoin="round"/></svg>')
    pm = QPixmap(px, px)
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    QSvgRenderer(QByteArray(svg.encode())).render(p, QRectF(0, 0, px, px))
    p.end()
    return QIcon(pm)


def _num(text: str) -> float | None:
    text = text.strip().replace(",", ".")
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        raise ValueError(i18n.tr("{text!r} is not a number", text=text)) from None


class SectionEditor(QWidget):
    """Type buttons with sketches, EN family and size or the own dimensions, and a line with A, I_y, I_z."""

    changed = Signal()

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._type = ""
        self._extra: dict = {}                       # dimensions the form does not show (kept as they came)
        self._busy = False
        color = self.palette().windowText().color().name()
        bar = QHBoxLayout()
        bar.setContentsMargins(0, 0, 0, 0)
        bar.setSpacing(2)
        self.buttons: dict[str, QToolButton] = {}
        for typ, title, path in TYPES:
            b = QToolButton(self)
            b.setCheckable(True)
            b.setAutoRaise(True)
            b.setIcon(sketch_icon(path, color))
            b.setIconSize(QSize(28, 28))
            b.setToolTip(i18n.tr(title))
            b.clicked.connect(lambda _=False, t=typ: self.set_type(t))
            bar.addWidget(b)
            self.buttons[typ] = b
        bar.addStretch(1)
        self.cmb_source = QComboBox(self)
        self.cmb_source.currentIndexChanged.connect(lambda _i: self._source_changed())
        self.cmb_size = QComboBox(self)
        self.cmb_size.setEditable(True)
        self.cmb_size.setMaxVisibleItems(20)
        self.cmb_size.currentTextChanged.connect(lambda _t: self._emit())
        self.dims_box = QWidget(self)
        self.dims_form = QFormLayout(self.dims_box)
        self.dims_form.setContentsMargins(0, 0, 0, 0)
        self.dim_edits: dict[str, QLineEdit] = {}
        self.lbl_props = QLabel(self)
        self.lbl_props.setStyleSheet("color: gray;")
        self.lbl_props.setWordWrap(True)
        self.lbl_type = QLabel(self)
        self.lbl_type.setStyleSheet("font-weight: 600;")
        top = QFormLayout()
        top.setContentsMargins(0, 0, 0, 0)
        self.lbl_source = QLabel(i18n.tr("Profile"), self)
        self.lbl_size = QLabel(i18n.tr("Size"), self)
        top.addRow(self.lbl_source, self.cmb_source)
        top.addRow(self.lbl_size, self.cmb_size)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(3)
        lay.addLayout(bar)
        lay.addWidget(self.lbl_type)
        lay.addLayout(top)
        lay.addWidget(self.dims_box)
        lay.addWidget(self.lbl_props)
        self._show_parts()

    # ---------------------------------------------------------------- building
    def set_type(self, typ: str, *, source: str | None = None) -> None:
        """Choose the type: its families (or the own dimensions only) and its dimension fields."""
        self._busy = True
        self._type = typ
        for t, b in self.buttons.items():
            b.setChecked(t == typ)
        self.lbl_type.setText(i18n.tr(TYPE_TITLE.get(typ, "")))
        self.cmb_source.clear()
        for title, _names in families_by_type().get(typ, []):
            self.cmb_source.addItem(i18n.tr(title), title)
        self.cmb_source.addItem(i18n.tr(OWN), OWN)
        if source is not None:
            i = self.cmb_source.findData(source)
            self.cmb_source.setCurrentIndex(max(i, 0))
        self._build_dims(typ)
        self._fill_sizes()
        self._busy = False
        self._show_parts()
        self._emit()

    def _build_dims(self, typ: str) -> None:
        while self.dims_form.rowCount():
            self.dims_form.removeRow(0)
        self.dim_edits = {}
        if typ not in shapes.SHAPES:
            return
        req = required_dims(typ)
        for name in (*req, *OPTIONAL_DIMS.get(typ, ())):
            ed = QLineEdit(self.dims_box)
            if name not in req:
                ed.setPlaceholderText(i18n.tr("(default)"))
            ed.textChanged.connect(lambda _t: self._emit())
            title = QLabel(symbol_html(i18n.tr(DIM_TITLES.get(name, name))) + (" *" if name in req else ""), self.dims_box)
            title.setTextFormat(Qt.TextFormat.RichText)
            unit = QLabel("mm", self.dims_box)
            unit.setStyleSheet("color: gray;")
            row = QHBoxLayout()
            row.addWidget(ed, 1)
            row.addWidget(unit)
            self.dims_form.addRow(title, row)
            self.dim_edits[name] = ed

    def _fill_sizes(self) -> None:
        src = self.cmb_source.currentData()
        self.cmb_size.blockSignals(True)
        self.cmb_size.clear()
        for title, names in families_by_type().get(self._type, []):
            if title == src:
                self.cmb_size.addItems(names)
        self.cmb_size.blockSignals(False)

    def _source_changed(self) -> None:
        if self._busy:
            return
        self._fill_sizes()
        self._show_parts()
        self._emit()

    def _own(self) -> bool:
        return self.cmb_source.currentData() == OWN

    def _show_parts(self) -> None:
        chosen = bool(self._type)
        for w in (self.lbl_source, self.cmb_source, self.lbl_type):
            w.setVisible(chosen)
        en = chosen and not self._own()
        self.lbl_size.setVisible(en)
        self.cmb_size.setVisible(en)
        self.dims_box.setVisible(chosen and self._own())
        if not chosen:
            self.lbl_props.setText(i18n.tr("Choose the type of the section"))

    def _emit(self) -> None:
        if self._busy:
            return
        self._update_props()
        self.changed.emit()

    def _update_props(self) -> None:
        try:
            v = self.get()
            p = profiles.get(v["profile"]) if v.get("profile") else shapes.parametric(v["shape"], **v["dims"])
            self.lbl_props.setTextFormat(Qt.TextFormat.RichText)
            self.lbl_props.setText(symbol_html(f"A = {p.A:.5g} mm², I_y = {p.Iy:.5g} mm⁴, I_z = {p.Iz:.5g} mm⁴, I_t = {p.J:.5g} mm⁴"))
        except (ValueError, SectionError, TypeError, KeyError) as e:
            self.lbl_props.setTextFormat(Qt.TextFormat.PlainText)    # an error quotes the values of the section
            self.lbl_props.setText(str(e) if self._type else i18n.tr("Choose the type of the section"))

    # ---------------------------------------------------------------- value
    def get(self) -> dict:
        if not self._type:
            raise ValueError(i18n.tr("choose the type of the section"))
        if not self._own():
            name = self.cmb_size.currentText().strip()
            if not name:
                raise ValueError(i18n.tr("choose the size of the profile"))
            return {"profile": name}
        dims = dict(self._extra)
        req = required_dims(self._type)
        for k, ed in self.dim_edits.items():
            v = _num(ed.text())
            if v is None:
                if k in req:
                    raise ValueError(i18n.tr("dimension {k} is missing", k=k))
                dims.pop(k, None)
            else:
                dims[k] = v
        return {"shape": self._type, "dims": dims}

    def set(self, value: Any) -> None:
        value = value or {}
        prof, shape, dims = str(value.get("profile") or ""), str(value.get("shape") or ""), dict(value.get("dims") or {})
        self._extra = {}
        if prof:
            hit = type_of_profile(prof)
            if hit is None:                                  # a name the tables write differently: try the parser
                try:
                    p = profiles.get(prof)
                    hit = type_of_profile(p.name)
                    prof = p.name if hit else prof
                except SectionError:
                    pass
            typ, fam = hit or ("i", None)
            self.set_type(typ, source=fam)
            self._busy = True
            if self.cmb_size.findText(prof) < 0:
                self.cmb_size.addItem(prof)
            self.cmb_size.setCurrentText(prof)
            self._busy = False
        elif shape in shapes.SHAPES:
            self.set_type(shape, source=OWN)
            self._busy = True
            for k, v in dims.items():
                if k in self.dim_edits:
                    self.dim_edits[k].setText(f"{v:g}" if isinstance(v, (int, float)) else str(v))
                else:
                    self._extra[k] = v
            self._busy = False
        else:
            self._busy = True
            self._type = ""
            for b in self.buttons.values():
                b.setChecked(False)
            self._busy = False
            self._show_parts()
        self._emit()


class SectionDialog(QDialog):
    """The section picker in a dialog; `value()` after accept."""

    def __init__(self, value: dict | None = None, parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle(i18n.tr("Cross-section"))
        self.editor = SectionEditor(self)
        self.editor.set(value or {})
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel, self)
        box.accepted.connect(self._ok)
        box.rejected.connect(self.reject)
        self.lbl_err = QLabel(self)
        self.lbl_err.setStyleSheet("color: #d9534f;")
        self.lbl_err.setTextFormat(Qt.TextFormat.PlainText)
        lay = QVBoxLayout(self)
        lay.addWidget(self.editor)
        lay.addWidget(self.lbl_err)
        lay.addWidget(box)

    def _ok(self) -> None:
        try:
            self.editor.get()
        except ValueError as e:
            self.lbl_err.setText(str(e))
            return
        self.accept()

    def value(self) -> dict:
        return self.editor.get()
