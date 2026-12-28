"""The editors of the forms for one value (`feab.ui.forms`): a number, a name from the project, a vector, a list, JSON; the buttons
that take what is picked in the view; the names, the units and the defaults of the fields."""
from __future__ import annotations

import copy
import json
import math
import re
from dataclasses import dataclass, field as dc_field
from typing import Any, Callable

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QValidator
from PySide6.QtWidgets import (
    QAbstractSpinBox, QCheckBox, QComboBox, QDoubleSpinBox, QGridLayout, QHBoxLayout, QLabel, QLineEdit, QListWidget,
    QListWidgetItem, QPlainTextEdit, QPushButton, QSpinBox, QVBoxLayout, QWidget,
)

from feab.ui.richtext import symbol_html
from feab.ui import i18n
from feab.ui.numbers import fmt, number, numbers, plain, unit_text
from feab.ui.tips import tip_html

BIG = 1e300
INT_MAX = 2_000_000_000
RED = "#d9534f"
INVALID_QSS = "QLineEdit, QAbstractSpinBox, QComboBox, QTableWidget, QPlainTextEdit, QListWidget, QGroupBox {border: 1px solid #d9534f;}"
ROLE_CONTEXT = {"selection": "selections", "selections": "selections", "material": "materials", "case": "cases",
                "analysis": "analyses", "part": "parts", "parts": "parts", "node": "nodes", "member": "members", "members": "members",
                "csys": "csys"}
AXES = ("x", "y", "z")
VEC_SPIN_W = 58                 # px: least width of a number of a vector, three of them fit a narrow panel
ZERO_TEXT = {"min_size": "0 = no limit", "curvature_elements": "0 = off"}       # beside the field


@dataclass
class FormContext:
    """The names a form can offer (what exists in the project)."""
    selections: list[str] = dc_field(default_factory=list)
    materials: list[str] = dc_field(default_factory=list)
    cases: list[str] = dc_field(default_factory=list)
    analyses: list[str] = dc_field(default_factory=list)
    parts: list[str] = dc_field(default_factory=list)
    nodes: list[str] = dc_field(default_factory=list)
    members: list[str] = dc_field(default_factory=list)
    csys: list[str] = dc_field(default_factory=list)
    names: dict[str, str] = dc_field(default_factory=dict)      # code -> shown name of the form (`feab.ui.tips`), for the tool tips
    picked: Callable[[], int] | None = None                     # how many faces, edges and points are picked in the view
    new_selection: Callable[[], str] | None = None              # makes a selection of them, gives its name ('' = none made)
    row_start: Callable[[], dict[str, Any]] | None = None       # values of a new table row: "table.column" (a mapping: "table")

    def choices(self, role: str) -> list[str]:
        return list(getattr(self, ROLE_CONTEXT.get(role, ""), []) or [])


def default_for(spec: dict) -> Any:
    """The starting value of a field: its default, else the neutral value of its type (the lowest allowed number, the first
    choice, an empty list, the defaults of the members of an object)."""
    if "default" in spec:
        return copy.deepcopy(spec["default"])
    if spec.get("nullable"):
        return None
    if spec.get("enum"):
        return spec["enum"][0]
    tp = spec.get("type")
    if tp in ("number", "integer"):
        lo, hi = spec.get("minimum"), spec.get("maximum")
        v = 0.0 if (lo is None or lo <= 0) and (hi is None or hi >= 0) else (lo if lo is not None else hi)
        return int(v) if tp == "integer" else float(v)
    if tp == "boolean":
        return False
    if tp == "string":
        return ""
    if tp == "array":
        n = spec.get("minItems") or 0
        return [default_for(spec.get("items") or {}) for _ in range(n)]
    if tp == "object":
        props = spec.get("properties")
        return {k: default_for(s) for k, s in props.items()} if props else {}
    return None


def required_fields(schema: dict) -> set[str]:
    """The fields that must be given: the `required` list of a schema made by `describe` (a field with a default factory is
    optional), else - a hand-written schema - the fields without a default that are not nullable."""
    props = schema.get("properties") or {}
    if "required" in schema or "additionalProperties" in schema:
        return set(schema.get("required") or [])
    return {n for n, sp in props.items() if "default" not in sp and not sp.get("nullable")}


def settings_schema(meta: dict, *, mesh_names: list[str] | None = None, mesh: str = "default") -> dict:
    """The form schema of the settings of an analysis type from the `analysis_types` entry: numbers, choices (combos), texts
    and switches (check boxes), with their help texts and units; a setting without a default is required before the solve
    (empty value = not set).
    `mesh_names` adds the field `mesh`."""
    props: dict[str, dict] = {}
    if mesh_names:
        props["mesh"] = {"type": "string", "enum": list(mesh_names), "x-names": True, "default": mesh,
                         "description": "The mesh that the analysis uses."}
    texts, units = meta.get("settings_help", {}), meta.get("settings_units", {})
    for k, dv in meta.get("settings", {}).items():
        if k in meta.get("choices", {}):
            props[k] = {"type": "string", "enum": list(meta["choices"][k]), "default": dv, **({"nullable": True} if dv is None else {})}
        elif k in meta.get("text", ()) or isinstance(dv, str):
            props[k] = {"type": "string", "default": dv or ""}
        elif k in meta.get("switches", ()):
            props[k] = {"type": "boolean", "default": float(dv), "x-number": True}
        else:
            props[k] = {"type": "number", "default": dv, "nullable": dv is None, **({"x-required": True} if dv is None else {})}
        if k in texts:
            props[k]["description"] = texts[k]
        if k in units:
            props[k]["unit"] = units[k]
    return {"type": "object", "properties": props, "x-scope": "settings"}


# ================================================================================================ names and tool tips

def field_name(name: str, spec: dict, parent: str = "") -> str:
    """The readable name of a field: the title in its schema, else the one of `feab.ui.field_labels` (`parent`: what holds it)."""
    return str(spec.get("title") or i18n.field_title(name, parent))


def field_tip(name: str, spec: dict, names: dict[str, str] | None = None) -> str:
    """The tool tip of a field: what it means, the allowed values, its name in the commands (HTML). `names`: `FormContext.names`."""
    lo, hi, unit = spec.get("minimum"), spec.get("maximum"), unit_text(spec.get("unit", ""))
    unit = f" {unit}" if unit and "," not in unit else ""
    allowed = "" if lo is None and hi is None else i18n.tr("At most {hi}", hi=fmt(hi) + unit) if lo is None else \
        i18n.tr("At least {lo}", lo=fmt(lo) + unit) if hi is None else i18n.tr("From {lo} to {hi}", lo=fmt(lo), hi=fmt(hi) + unit)
    values = spec if spec.get("enum") else (spec.get("items") or {}) if spec.get("type") == "array" else {}
    own = {str(c): value_name(c, name, values) for c in values.get("enum") or [] if len(str(c)) > 2}
    return tip_html(str(spec.get("description") or ""), allowed, i18n.tr("Name in commands: {name}", name=name),
                    names={**(names or {}), **own})


def value_name(value: Any, name: str, spec: dict) -> str:
    """The text of a value of the field `name` with a list of values (a name of the project stays as it is)."""
    label = (spec.get("x-labels") or {}).get(value)              # labels of the schema (tools)
    return i18n.tr(label) if label else str(value) if spec.get("x-names") else i18n.enum_title(value, name)


def field_label(name: str, spec: dict, parent: str, names: dict[str, str], required: bool = False) -> QLabel:
    """The label of a field with its tool tip: indices as subscripts, Greek letters, * = it must be given."""
    label = QLabel(symbol_html(field_name(name, spec, parent)) + (" *" if required and spec.get("type") != "boolean" else ""))
    label.setTextFormat(Qt.TextFormat.RichText)
    label.setToolTip(field_tip(name, spec, names))
    return label


def unit_label(spec: dict, name: str = "") -> QLabel | None:
    """The unit next to the editor of a number or a vector, with the meaning of 0 (`ZERO_TEXT`)."""
    unit = unit_text(spec.get("unit", "")) if spec.get("type") in ("number", "integer") or is_vec(spec) else ""
    if name in ZERO_TEXT:
        unit = f"{unit}  ({i18n.tr(ZERO_TEXT[name])})".strip()
    if not unit:
        return None
    label = QLabel(unit)
    label.setStyleSheet("color: gray; padding-left: 4px;")
    return label


# ================================================================================================ editors

class Editor(QWidget):
    """One input. `get()` returns the JSON value or raises ValueError (the message is shown under the field)."""

    changed = Signal()

    def get(self) -> Any:
        raise NotImplementedError

    def set(self, value: Any) -> None:
        raise NotImplementedError

    def _box(self, *widgets: QWidget, stretch: int = 0, vertical: bool = False) -> QHBoxLayout | QVBoxLayout:
        """The layout of the editor (no margins) holding `widgets`."""
        lay = (QVBoxLayout if vertical else QHBoxLayout)(self)
        lay.setContentsMargins(0, 0, 0, 0)
        for w in widgets:
            lay.addWidget(w, stretch)
        return lay


def check_count(spec: dict, out, what: str = "item(s)"):
    """`out` when its length is within minItems .. maxItems of `spec`, else ValueError."""
    lo, hi = spec.get("minItems"), spec.get("maxItems")
    if lo is not None and len(out) < lo or hi is not None and len(out) > hi:
        need = lo if lo == hi else f"{lo or 0} - {'...' if hi is None else hi}"
        raise ValueError(i18n.tr("{need} " + what + " required, got {n}", need=need, n=len(out)))
    return out


class BoolEditor(Editor):
    """A check box; with `x-number` in the schema its value is 1.0 or 0.0 (a switch among the settings of an analysis)."""

    def __init__(self, spec: dict, parent=None) -> None:
        super().__init__(parent)
        self.number = bool(spec.get("x-number"))
        self.box = QCheckBox(self)
        self._box(self.box).addStretch(1)
        self.box.toggled.connect(lambda _=False: self.changed.emit())

    def get(self) -> bool | float:
        return float(self.box.isChecked()) if self.number else self.box.isChecked()

    def set(self, value: Any) -> None:
        self.box.setChecked(bool(value))


class EnumEditor(Editor):
    """One of the values of the schema, shown by their names (`value_name`); the data of an item is the value."""

    def __init__(self, name: str, spec: dict, parent=None) -> None:
        super().__init__(parent)
        self.combo = QComboBox(self)
        self.combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)   # a long name does not
        self.combo.setMinimumContentsLength(8)                                                             # widen the panel
        if spec.get("nullable"):
            self.combo.addItem("", None)
        for c in spec["enum"]:
            text = value_name(c, name, spec)
            self.combo.addItem(text, c)
            if text != str(c):
                self.combo.setItemData(self.combo.count() - 1, i18n.tr("Value in commands: {value}", value=repr(c)),
                                       Qt.ItemDataRole.ToolTipRole)
        self._box(self.combo, stretch=1)
        self.combo.currentIndexChanged.connect(lambda _=0: self.changed.emit())

    def get(self) -> Any:
        return self.combo.currentData()

    def set(self, value: Any) -> None:
        if value is None:                           # nothing given: the blank of an optional enum, else the first choice
            self.combo.setCurrentIndex(0)
            return
        i = self.combo.findData(value)
        if i < 0:                                   # a value that the schema does not list (an old file): keep it visible
            self.combo.addItem(str(value), value)
            i = self.combo.count() - 1
        self.combo.setCurrentIndex(i)


class SciSpin(QDoubleSpinBox):
    """A spin box for any size of number: the text is 7.85e-09 or 210000 (not a fixed number of decimals), a decimal comma is
    taken as the point, the arrows change by a tenth of the leading digit and stop at the limits `lo`, `hi`. A typed value
    out of the limits stays as it is and `problem()` names it: it is never replaced by another number."""

    def __init__(self, lo: float | None = None, hi: float | None = None, parent=None) -> None:
        super().__init__(parent)
        self.lo, self.hi = lo, hi
        self.setDecimals(300)
        self.setRange(-BIG, BIG)
        self.setStepType(QAbstractSpinBox.StepType.AdaptiveDecimalStepType)
        self.setKeyboardTracking(True)
        self.setMinimumWidth(70)
        self.setGroupSeparatorShown(False)

    def textFromValue(self, v: float) -> str:
        return fmt(v)

    def _bare(self, text: str) -> str:
        """The number in the text of the box, without its prefix and suffix."""
        return plain(text.removeprefix(self.prefix()).removesuffix(self.suffix()))

    def valueFromText(self, text: str) -> float:
        try:
            return float(self._bare(text))
        except ValueError:
            return self.value()

    def validate(self, text: str, pos: int):
        t = self._bare(text)
        try:
            v = float(t)
        except ValueError:
            ok = re.fullmatch(r"[+-]?(\d*\.?\d*)([eE][+-]?\d*)?", t) is not None
            return (QValidator.State.Intermediate if ok else QValidator.State.Invalid), text, pos
        return (QValidator.State.Acceptable if math.isfinite(v) else QValidator.State.Invalid), text, pos

    def stepBy(self, steps: int) -> None:
        super().stepBy(steps)
        lo, hi = -BIG if self.lo is None else self.lo, BIG if self.hi is None else self.hi
        self.setValue(min(max(self.value(), lo), hi))

    def problem(self) -> str:
        """Why the value cannot be used ('' = it can)."""
        return out_of_range(self.value(), self.lo, self.hi)


def out_of_range(v: float, lo: float | None, hi: float | None) -> str:
    if lo is not None and v < lo:
        return i18n.tr("{v} is below the minimum {lo}", v=fmt(v), lo=fmt(lo))
    if hi is not None and v > hi:
        return i18n.tr("{v} is above the maximum {hi}", v=fmt(v), hi=fmt(hi))
    return ""


class IntSpin(QSpinBox):
    """A spin box of whole numbers that keeps a typed value out of the limits and names it (see `SciSpin`)."""

    def __init__(self, lo: float | None = None, hi: float | None = None, parent=None) -> None:
        super().__init__(parent)
        self.lo, self.hi = lo, hi
        self.setRange(-INT_MAX, INT_MAX)

    def stepBy(self, steps: int) -> None:
        super().stepBy(steps)
        self.setValue(int(min(max(self.value(), -INT_MAX if self.lo is None else self.lo), INT_MAX if self.hi is None else self.hi)))

    problem = SciSpin.problem


class NumberEditor(Editor):
    """A number: a spin box (unit text next to it is drawn by the form), or a text box that may stay empty (None) when the
    schema allows it."""

    def __init__(self, spec: dict, parent=None) -> None:
        super().__init__(parent)
        self.integer = spec.get("type") == "integer"
        self.lo, self.hi = spec.get("minimum"), spec.get("maximum")
        self.nullable = bool(spec.get("nullable"))
        lay = self._box()
        if self.nullable:
            self.edit = QLineEdit(self)
            self.edit.setPlaceholderText(i18n.tr("(required)") if spec.get("x-required") else i18n.tr("(not set)"))
            self.edit.textChanged.connect(lambda _t: self.changed.emit())
            lay.addWidget(self.edit)
            self.spin = None
        else:
            self.spin = (IntSpin if self.integer else SciSpin)(self.lo, self.hi, self)
            self.spin.valueChanged.connect(lambda _v: self.changed.emit())
            lay.addWidget(self.spin)
            self.edit = None

    def get(self) -> Any:
        if self.spin is not None:
            if why := self.spin.problem():
                raise ValueError(why)
            return int(self.spin.value()) if self.integer else float(self.spin.value())
        t = self.edit.text().strip()
        if not t:
            return None
        try:
            v = int(t) if self.integer else number(t)
        except ValueError:
            raise ValueError(i18n.tr("{text!r} is not a whole number" if self.integer else "{text!r} is not a number", text=t)) from None
        if not math.isfinite(v):
            raise ValueError(i18n.tr("a finite number is required"))
        if why := out_of_range(v, self.lo, self.hi):
            raise ValueError(why)
        return v

    def set(self, value: Any) -> None:
        if self.spin is not None:
            self.spin.setValue(default_for({"type": "integer" if self.integer else "number", "minimum": self.lo, "maximum": self.hi})
                               if value is None else value)
        else:
            self.edit.setText("" if value is None else fmt(value))


class TextEditor(Editor):
    def __init__(self, spec: dict, required: bool = False, parent=None) -> None:
        super().__init__(parent)
        self.nullable = bool(spec.get("nullable"))
        self.required = required and not self.nullable
        self.edit = QLineEdit(self)
        self._box(self.edit)
        self.edit.textChanged.connect(lambda _t: self.changed.emit())

    def get(self) -> str | None:
        t = self.edit.text()
        if t.strip() == "" and self.required:
            raise ValueError(i18n.tr("required"))
        return None if (t == "" and self.nullable) else t

    def set(self, value: Any) -> None:
        self.edit.setText("" if value is None else str(value))


class PickButton(QPushButton):
    """Makes a selection of what is picked in the view and gives its name to `use`; the number of the picked items is on it."""

    TEXT = "Use the picked ({n})"
    TIP = "Makes a selection of the faces, edges and points picked in the model and uses it here"

    def __init__(self, ctx: FormContext, use: Callable[[str], None], parent=None) -> None:
        super().__init__(parent)
        self.ctx, self.use = ctx, use
        self.setToolTip(i18n.tr(self.TIP))
        self.clicked.connect(lambda _=False: self._make())
        self.show_picked()

    def show_picked(self) -> None:
        """The button follows what is picked in the view."""
        n = self.ctx.picked() if self.ctx.picked is not None else 0
        self.setText(i18n.tr(self.TEXT, n=n))
        self.setMinimumWidth(self.sizeHint().width())
        self.setEnabled(n > 0)

    def _make(self) -> None:
        if name := self.ctx.new_selection():
            self.use(name)


class AttachButton(PickButton):
    """Fills the origin and the axes of a coordinate system from the faces, edges and points picked in the view."""

    TEXT = "Attach to the picked ({n})"
    TIP = "Takes the origin and the axes from the faces, edges and points picked in the model"

    def __init__(self, ctx: FormContext, attach: Callable[[], None], parent=None) -> None:
        super().__init__(ctx, lambda _name: None, parent)
        self._make = attach


def _no_selection_hint(parent: QWidget, shown: bool) -> QLabel:
    """How to make the first selection, for a field that has none to offer."""
    label = QLabel(i18n.tr("No selection yet. Click a face in the model (Shift adds more), then the button."), parent)
    label.setWordWrap(True)
    label.setStyleSheet("color: gray;")
    label.setVisible(shown)
    return label


class ChoiceEditor(Editor):
    """A name from the existing ones of the project, EMPTY at the start. `free` lets a new name be typed (a load case). A field
    of a selection can make one of what is picked in the view (`ctx.new_selection`). The schema key `x-empty` = what the
    empty line says (the default that is used then)."""

    def __init__(self, spec: dict, choices: list[str], required: bool, free: bool = False, parent=None, what: str = "",
                 ctx: FormContext | None = None) -> None:
        super().__init__(parent)
        self.required, self.nullable, self.what = required and not spec.get("nullable"), bool(spec.get("nullable")), what
        self.combo = QComboBox(self)
        self.combo.setEditable(free)
        self.combo.addItem(spec.get("x-empty", ""))
        self.combo.addItems([c for c in choices if c])
        if free:
            self.combo.setInsertPolicy(QComboBox.InsertPolicy.NoInsert)
            self.combo.setCompleter(None)                          # it would turn a new LC1 into the existing LC10
        self.ctx, self.btn_picked = ctx, None
        if what == "selection" and ctx is not None and ctx.new_selection is not None:
            self._picked_row()
        else:
            self._box(self.combo, stretch=1)
        self.combo.currentTextChanged.connect(lambda _t: self.changed.emit())
        self.combo.setCurrentIndex(0)

    def _picked_row(self) -> None:
        """The list with the button of the picked items beside it and, while the project has no selection, how to make one."""
        self.btn_picked = PickButton(self.ctx, self._use, self)
        self.lbl_hint = _no_selection_hint(self, self.combo.count() < 2)
        row = QHBoxLayout()
        row.addWidget(self.combo, 1)
        row.addWidget(self.btn_picked)
        lay = self._box(vertical=True)
        lay.setSpacing(2)
        lay.addLayout(row)
        lay.addWidget(self.lbl_hint)

    def add_choice(self, name: str) -> None:
        """A selection made while the form is open."""
        if self.combo.findText(name) < 0:
            self.combo.addItem(name)
        if self.btn_picked is not None:
            self.lbl_hint.hide()

    def _use(self, name: str) -> None:
        self.add_choice(name)
        self.set(name)

    def get(self) -> str | None:
        t = self.combo.currentText().strip()
        if not t or (self.combo.currentIndex() == 0 and not self.combo.isEditable()):
            if self.required:
                n = self.combo.count() - 1
                what = i18n.field_title(self.what).lower()
                raise ValueError(i18n.tr("choose {what}" if n else "choose {what} (none exists yet)", what=what))
            return None if self.nullable else ""
        return t

    def set(self, value: Any) -> None:
        t = "" if value is None else str(value)
        if t and self.combo.findText(t) < 0:       # a name that is not (yet) in the project: show it, the error comes from the model
            self.combo.addItem(t)
        self.combo.setCurrentIndex(self.combo.findText(t) if t else 0)
        if self.combo.isEditable():
            self.combo.setCurrentText(t)


def components(name: str, parent: str, n: int) -> tuple[str, ...]:
    """The names of the components of a vector: x y z, or the ones of `field_labels.COLUMNS`."""
    return i18n.columns(name, parent) or tuple(AXES[i] if n <= 3 else str(i + 1) for i in range(n))


class VecEditor(Editor):
    """n numbers (x y z) in rows of three spin boxes, each after the name of its component (an axis in its colour of the view,
    `theme`); an optional vector has a switch."""

    def __init__(self, spec: dict, names: tuple[str, ...] = AXES, parent=None) -> None:
        super().__init__(parent)
        self.n = int(spec["minItems"])
        self.nullable = bool(spec.get("nullable"))
        item = spec.get("items") or {}
        lo, hi = item.get("minimum", spec.get("minimum")), item.get("maximum", spec.get("maximum"))
        lay = self._box()
        self.switch = QCheckBox(self) if self.nullable else None
        if self.switch is not None:
            self.switch.toggled.connect(self._enable)
            lay.addWidget(self.switch)
        self.spins = [SciSpin(lo, hi, self) for _ in range(self.n)]
        self.labels = [QLabel(names[i], self) for i in range(self.n)]
        grid = QGridLayout()
        grid.setHorizontalSpacing(4)
        lay.addLayout(grid, 1)
        for i, (s, lab) in enumerate(zip(self.spins, self.labels)):
            lab.setTextFormat(Qt.TextFormat.PlainText)
            if names[i] in AXES:
                lab.setProperty("axis", names[i])                 # the style sheet gives the colour
            s.setMinimumWidth(VEC_SPIN_W)
            s.valueChanged.connect(lambda _v: self.changed.emit())
            grid.addWidget(lab, i // 3, 2 * (i % 3))
            grid.addWidget(s, i // 3, 2 * (i % 3) + 1)
            grid.setColumnStretch(2 * (i % 3) + 1, 1)
        if self.switch is not None:
            self._enable(False)

    def _enable(self, on: bool) -> None:
        for w in (*self.spins, *self.labels):
            w.setEnabled(on)
        self.changed.emit()

    def get(self) -> list[float] | None:
        if self.switch is not None and not self.switch.isChecked():
            return None
        if why := next((w for s in self.spins if (w := s.problem())), ""):
            raise ValueError(why)
        return [float(s.value()) for s in self.spins]

    def set(self, value: Any) -> None:
        if self.switch is not None:
            self.switch.setChecked(value is not None)
        if value is not None:
            for s, v in zip(self.spins, value):
                s.setValue(float(v))


class _TextListBase(Editor):
    """A list written in one line (1, 2, 5-8 / a, b)."""

    PLACEHOLDER = ""

    def __init__(self, spec: dict, parent=None) -> None:
        super().__init__(parent)
        self.spec = spec
        self.edit = QLineEdit(self)
        self.edit.setPlaceholderText(i18n.tr(self.PLACEHOLDER) if self.PLACEHOLDER else "")
        self._box(self.edit)
        self.edit.textChanged.connect(lambda _t: self.changed.emit())

    def _tokens(self) -> list[str]:
        return [t for t in re.split(r"[,;\s]+", self.edit.text().strip()) if t]


class IntListEditor(_TextListBase):
    """Face numbers: `1, 2, 5-8`."""

    PLACEHOLDER = "numbers, ranges: 3, 5, 8-12"

    def get(self) -> list[int]:
        out: list[int] = []
        for t in self._tokens():
            m = re.fullmatch(r"(-?\d+)-(\d+)", t)
            try:
                lo, hi = sorted((int(m[1]), int(m[2]))) if m else (int(t), int(t))
                out += range(lo, hi + 1)
            except ValueError:
                raise ValueError(i18n.tr("{text!r} is not a whole number", text=t)) from None
        return check_count(self.spec, out)

    def set(self, value: Any) -> None:
        vals = [int(v) for v in (value or [])]
        if vals != sorted(set(vals)):                              # not increasing: shown as it is
            self.edit.setText(", ".join(map(str, vals)))
            return
        parts, i = [], 0
        while i < len(vals):
            j = i
            while j + 1 < len(vals) and vals[j + 1] == vals[j] + 1:
                j += 1
            parts += [f"{vals[i]}-{vals[j]}"] if j - i >= 2 else [str(v) for v in vals[i:j + 1]]
            i = j + 1
        self.edit.setText(", ".join(parts))


class NumberListEditor(_TextListBase):
    PLACEHOLDER = "numbers separated by commas or semicolons"

    def get(self) -> list[float]:
        return check_count(self.spec, numbers(self.edit.text()))

    def set(self, value: Any) -> None:
        self.edit.setText(", ".join(fmt(v) for v in (value or [])))


class NameListEditor(_TextListBase):
    """Names in one line. `shown` = {code: name} of a list with fixed values (Top, Bottom, Both): the names are shown and read, the
    codes are read too."""

    PLACEHOLDER = "names separated by commas"

    def __init__(self, spec: dict, shown: dict[str, str] | None = None, parent=None) -> None:
        super().__init__(spec, parent)
        self.shown = shown or {}
        if shown:
            self.edit.setPlaceholderText(", ".join(shown.values()))

    def get(self) -> list[str]:
        out = [t.strip() for t in self.edit.text().split(",") if t.strip()]
        if self.shown:
            codes = {t.lower(): code for code, name in self.shown.items() for t in (code, name)}
            if bad := [t for t in out if t.lower() not in codes]:
                raise ValueError(i18n.tr("{text!r} is not one of {names}", text=bad[0], names=", ".join(self.shown.values())))
            out = [codes[t.lower()] for t in out]
        return check_count(self.spec, out)

    def set(self, value: Any) -> None:
        self.edit.setText(", ".join(self.shown.get(v, str(v)) for v in (value or [])))


class ChecklistEditor(Editor):
    """Several names out of the existing ones (selections of an enclosure, parts) or out of fixed values (`shown` = {code: name}):
    a list with check boxes. With `ctx` (a list of selections) a button adds one made of what is picked in the view."""

    def __init__(self, spec: dict, choices: list[str], shown: dict[str, str] | None = None, parent=None,
                 ctx: FormContext | None = None) -> None:
        super().__init__(parent)
        self.spec = spec
        self.list = QListWidget(self)
        self.list.setMaximumHeight(96)
        self.fixed = bool(shown)
        for c in choices:
            self._add(c, False, (shown or {}).get(c, c))
        if shown:                                                              # a short fixed list is shown whole
            self.list.setFixedHeight(self.list.sizeHintForRow(0) * len(choices) + 2 * self.list.frameWidth() + 2)
        lay = self._box(self.list, vertical=True)
        self.btn_picked = self.lbl_hint = None
        if ctx is not None:
            self.btn_picked, self.lbl_hint = PickButton(ctx, self._use, self), _no_selection_hint(self, not choices)
            self.list.setVisible(bool(choices))
            lay.setSpacing(2)
            lay.addWidget(self.btn_picked, 0, Qt.AlignmentFlag.AlignLeft)
            lay.addWidget(self.lbl_hint)
        self.list.itemChanged.connect(lambda _i: self.changed.emit())

    def add_choice(self, name: str) -> None:
        """A selection made while the form is open."""
        if name not in [v for _it, v in self._items()]:
            self._add(name, False)
        self.list.show()
        self.lbl_hint.hide()

    def _use(self, name: str) -> None:
        self.add_choice(name)
        next(it for it, v in self._items() if v == name).setCheckState(Qt.CheckState.Checked)      # the others stay checked

    def _add(self, value: str, checked: bool, name: str = "") -> None:
        it = QListWidgetItem(name or value, self.list)
        it.setData(Qt.ItemDataRole.UserRole, value)
        it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
        it.setCheckState(Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked)

    def _items(self) -> list[tuple[QListWidgetItem, str]]:
        return [(it, it.data(Qt.ItemDataRole.UserRole)) for it in map(self.list.item, range(self.list.count()))]

    def get(self) -> list[str]:
        return check_count(self.spec, [v for it, v in self._items() if it.checkState() == Qt.CheckState.Checked])

    def set(self, value: Any) -> None:
        """Check these names. They come first, in their order: other fields can hold one value for each of them (the emissivities of
        a cavity)."""
        want = list(value or [])
        have = {v for _it, v in self._items()}
        for w in want:
            if w not in have:
                self._add(w, True)
        if want:
            self.list.show()
        for k, w in enumerate([] if self.fixed else want):
            at = next(i for i, (_it, v) in enumerate(self._items()) if v == w)
            if at != k:
                self.list.insertItem(k, self.list.takeItem(at))
        for it, v in self._items():
            it.setCheckState(Qt.CheckState.Checked if v in want else Qt.CheckState.Unchecked)


class PairEditor(Editor):
    """A fixed number of names in a row of combos (a part pair (A, B), the two selections of a weld edge)."""

    def __init__(self, spec: dict, choices: list[str], parent=None) -> None:
        super().__init__(parent)
        self.n = int(spec["minItems"])
        self.combos = []
        lay = self._box()
        for i in range(self.n):
            cb = QComboBox(self)
            cb.setEditable(not choices)
            cb.addItem("")
            cb.addItems(choices)
            cb.setCurrentIndex(0)
            cb.currentTextChanged.connect(lambda _t: self.changed.emit())
            lay.addWidget(cb, 1)
            self.combos.append(cb)

    def get(self) -> list[str]:
        out = [c.currentText().strip() for c in self.combos]
        if not all(out):
            raise ValueError(i18n.tr("{n} names are required", n=self.n))
        return out

    def set(self, value: Any) -> None:
        for cb, v in zip(self.combos, list(value or [])):
            if cb.findText(str(v)) < 0:
                cb.addItem(str(v))
            cb.setCurrentIndex(cb.findText(str(v)))


class JsonEditor(Editor):
    """The fallback for a schema that has no widget: the value as JSON text, checked as JSON."""

    def __init__(self, spec: dict, parent=None) -> None:
        super().__init__(parent)
        self.spec = spec
        self.edit = QPlainTextEdit(self)
        self.edit.setMaximumHeight(72)
        self.edit.setPlaceholderText("JSON")
        self._box(self.edit, vertical=True)
        self.edit.textChanged.connect(lambda: self.changed.emit())

    def get(self) -> Any:
        s = self.edit.toPlainText().strip()
        if not s:
            return default_for({k: v for k, v in self.spec.items() if k != "default"}) if not self.spec.get("nullable") else None
        try:
            return json.loads(s)
        except json.JSONDecodeError as e:
            raise ValueError(i18n.tr("invalid JSON ({why}, position {pos})", why=e.msg, pos=e.pos)) from None

    def set(self, value: Any) -> None:
        self.edit.setPlainText("" if value is None else json.dumps(value, ensure_ascii=False))


def is_vec(spec: dict) -> bool:
    return spec.get("type") == "array" and spec.get("minItems") == spec.get("maxItems") and (spec.get("minItems") or 0) in range(2, 7) \
        and (spec.get("items") or {}).get("type") == "number"
