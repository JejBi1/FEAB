"""Schema-driven Qt forms: one editor per field, chosen from the schema of the field (`feab.model.schema.describe`).

`SchemaForm(schema, initial=..., selections=..., cases=...)` builds the form of a feature, a material, the mesh settings, an
analysis (`settings_schema`) or any schema of the same shape; `values()` returns the JSON data for a session command.

- a field that names a selection / material / load case / analysis / part is a combo of the existing ones. A selection field
  starts EMPTY (nothing is chosen silently); a load case may also be typed (a new case is created by the command);
- enums are combos, booleans check boxes, numbers spin boxes that show the unit, vectors n spin boxes, lists of numbers /
  faces / names compact editors, lists of tuples or objects (face refinements, spheres, curve points, `part_sizes`) small
  editable tables, nested objects (`plane`, `box`, `curve`) a group with a switch when they are optional;
- every editor reports an invalid value inline (red frame and a message under the field); `errors()` lists them,
  `validator` (a callable on the values, raising on a bad model, for example `feab.model.schema.load_feature`) adds the
  message of the schema of the whole object; signals `changed` and `validityChanged`.
Only a field whose schema this module cannot draw (nested lists of vectors, unions) is a JSON text box.
"""
from __future__ import annotations

import copy
import json
import math
import re
from dataclasses import dataclass, field as dc_field
from typing import Any, Callable

from PySide6.QtCore import QModelIndex, Qt, Signal
from PySide6.QtGui import QValidator
from PySide6.QtWidgets import (
    QAbstractItemView, QAbstractSpinBox, QCheckBox, QComboBox, QDoubleSpinBox, QFormLayout, QGroupBox, QHBoxLayout, QHeaderView,
    QLabel, QLineEdit, QListWidget, QListWidgetItem, QPlainTextEdit, QSpinBox, QStyledItemDelegate, QTableWidget, QTableWidgetItem,
    QToolButton, QVBoxLayout, QWidget,
)

from feab.model import field_role
from feab.ui.richtext import symbol_html
from feab.ui import i18n
from feab.ui.numbers import fmt, number, numbers, plain

BIG = 1e300
INT_MAX = 2_000_000_000
RED = "#d9534f"
INVALID_QSS = "QLineEdit, QAbstractSpinBox, QComboBox, QTableWidget, QPlainTextEdit, QListWidget, QGroupBox {border: 1px solid #d9534f;}"
ROLE_CONTEXT = {"selection": "selections", "selections": "selections", "material": "materials", "case": "cases",
                "analysis": "analyses", "part": "parts", "parts": "parts", "node": "nodes", "member": "members", "members": "members",
                "csys": "csys"}
TABLE_ROLES = {"edges": "selection", "part_sizes": "part", "face_sizes.selection": "selection"}       # a column of a table by field name
AXES = ("x", "y", "z")
MAX_TABLE_ROWS_SHOWN = 6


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
    """The form schema of the settings of an analysis type from the `analysis_types` entry: numbers, choices (combos) and texts;
    a setting without a default is required before the solve (empty value = not set). `mesh_names` adds the field `mesh`."""
    props: dict[str, dict] = {}
    if mesh_names:
        props["mesh"] = {"type": "string", "enum": list(mesh_names), "default": mesh, "description": "Named mesh of the analysis"}
    for k, dv in meta.get("settings", {}).items():
        if k in meta.get("choices", {}):
            props[k] = {"type": "string", "enum": list(meta["choices"][k]), "default": dv, **({"nullable": True} if dv is None else {})}
        elif k in meta.get("text", ()) or isinstance(dv, str):
            props[k] = {"type": "string", "default": dv or ""}
        else:
            props[k] = {"type": "number", "default": dv, "nullable": dv is None,
                        **({"description": "required before the solve"} if dv is None else {})}
    return {"type": "object", "properties": props}


# ================================================================================================ editors

class Editor(QWidget):
    """One input. `get()` returns the JSON value or raises ValueError (the message is shown under the field)."""

    changed = Signal()

    def get(self) -> Any:
        raise NotImplementedError

    def set(self, value: Any) -> None:
        raise NotImplementedError


class BoolEditor(Editor):
    def __init__(self, spec: dict, parent=None) -> None:
        super().__init__(parent)
        self.box = QCheckBox(self)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.box)
        lay.addStretch(1)
        self.box.toggled.connect(lambda _=False: self.changed.emit())

    def get(self) -> bool:
        return self.box.isChecked()

    def set(self, value: Any) -> None:
        self.box.setChecked(bool(value))


_ENUM_LABELS = {
    (1, 4, 10): {1: "1 – Delaunay (tet10)", 4: "4 – Frontal (tet10)", 10: "10 – HXT (tet10)"},
    (1, 5, 6, 8): {1: "1 – MeshAdapt (tri6)", 5: "5 – Delaunay (tri6)", 6: "6 – Frontal-Delaunay (tri6)", 8: "8 – Frontal-Quads"},
    (0, 1, 2): {0: "0 – vypnuto", 1: "1 – elastická optimalizace", 2: "2 – rychlá elastická"},
}


class EnumEditor(Editor):
    def __init__(self, spec: dict, parent=None) -> None:
        super().__init__(parent)
        self.combo = QComboBox(self)
        if spec.get("nullable"):
            self.combo.addItem("", None)
        labels = {**_ENUM_LABELS.get(tuple(spec["enum"]), {}),
                  **{k: i18n.tr(v) for k, v in (spec.get("x-labels") or {}).items()}}   # labels of the schema (tools)
        for c in spec["enum"]:
            self.combo.addItem(labels.get(c, i18n.enum_title(c)), c)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.combo, 1)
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

    def textFromValue(self, v: float) -> str:        # noqa: N802 (Qt name)
        return fmt(v)

    def _bare(self, text: str) -> str:
        """The number in the text of the box, without its prefix and suffix."""
        return plain(text.removeprefix(self.prefix()).removesuffix(self.suffix()))

    def valueFromText(self, text: str) -> float:     # noqa: N802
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

    def stepBy(self, steps: int) -> None:            # noqa: N802
        super().stepBy(steps)
        lo, hi = -BIG if self.lo is None else self.lo, BIG if self.hi is None else self.hi
        self.setValue(min(max(self.value(), lo), hi))

    def problem(self) -> str:
        """Why the value cannot be used ('' = it can)."""
        return out_of_range(self.value(), self.lo, self.hi)


def out_of_range(v: float, lo: float | None, hi: float | None) -> str:
    if lo is not None and v < lo:
        return f"{fmt(v)} is below the minimum {fmt(lo)}"
    if hi is not None and v > hi:
        return f"{fmt(v)} is above the maximum {fmt(hi)}"
    return ""


class IntSpin(QSpinBox):
    """A spin box of whole numbers that keeps a typed value out of the limits and names it (see `SciSpin`)."""

    def __init__(self, lo: float | None = None, hi: float | None = None, parent=None) -> None:
        super().__init__(parent)
        self.lo, self.hi = lo, hi
        self.setRange(-INT_MAX, INT_MAX)

    def stepBy(self, steps: int) -> None:            # noqa: N802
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
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        if self.nullable:
            self.edit = QLineEdit(self)
            desc = spec.get("x-description-en", spec.get("description", ""))
            self.edit.setPlaceholderText(i18n.tr("(not set)") if desc.find("required") < 0 else i18n.tr("(required)"))
            self.edit.textChanged.connect(lambda _t: self.changed.emit())
            lay.addWidget(self.edit)
            self.spin = None
        elif self.integer:
            self.spin = IntSpin(self.lo, self.hi, self)
            self.spin.valueChanged.connect(lambda _v: self.changed.emit())
            lay.addWidget(self.spin)
            self.edit = None
        else:
            self.spin = SciSpin(self.lo, self.hi, self)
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
            raise ValueError(f"{t!r} is not a {'whole number' if self.integer else 'number'}") from None
        if not math.isfinite(v):
            raise ValueError("a finite number is required")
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
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.edit)
        self.edit.textChanged.connect(lambda _t: self.changed.emit())

    def get(self) -> str | None:
        t = self.edit.text()
        if t.strip() == "" and self.required:
            raise ValueError("required")
        return None if (t == "" and self.nullable) else t

    def set(self, value: Any) -> None:
        self.edit.setText("" if value is None else str(value))


class ChoiceEditor(Editor):
    """A name from the existing ones of the project, EMPTY at the start. `free` lets a new name be typed (a load case)."""

    def __init__(self, spec: dict, choices: list[str], required: bool, free: bool = False, parent=None, what: str = "") -> None:
        super().__init__(parent)
        self.required, self.nullable, self.what = required and not spec.get("nullable"), bool(spec.get("nullable")), what
        self.combo = QComboBox(self)
        self.combo.setEditable(free)
        self.combo.addItem("")
        self.combo.addItems([c for c in choices if c])
        if free:
            self.combo.setInsertPolicy(QComboBox.InsertPolicy.NoInsert)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.combo, 1)
        self.combo.currentTextChanged.connect(lambda _t: self.changed.emit())
        self.combo.setCurrentIndex(0)

    def get(self) -> str | None:
        t = self.combo.currentText().strip()
        if not t:
            if self.required:
                n = self.combo.count() - 1
                raise ValueError(f"choose {self.what or 'one'}" + ("" if n else f" (no {self.what or 'name'} exists yet)"))
            return None if self.nullable else ""
        return t

    def set(self, value: Any) -> None:
        t = "" if value is None else str(value)
        if t and self.combo.findText(t) < 0:       # a name that is not (yet) in the project: show it, the error comes from the model
            self.combo.addItem(t)
        self.combo.setCurrentIndex(self.combo.findText(t))
        if self.combo.isEditable():
            self.combo.setCurrentText(t)


class VecEditor(Editor):
    """n numbers (x y z) in a row of spin boxes; an optional vector has a switch."""

    def __init__(self, spec: dict, parent=None) -> None:
        super().__init__(parent)
        self.n = int(spec["minItems"])
        self.nullable = bool(spec.get("nullable"))
        item = spec.get("items") or {}
        lo, hi = item.get("minimum", spec.get("minimum")), item.get("maximum", spec.get("maximum"))
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.switch = QCheckBox(self) if self.nullable else None
        if self.switch is not None:
            self.switch.toggled.connect(self._enable)
            lay.addWidget(self.switch)
        self.spins = [SciSpin(lo, hi, self) for _ in range(self.n)]
        for i, s in enumerate(self.spins):
            if self.n <= 3:
                s.setPrefix(f"{AXES[i]} ")
            s.valueChanged.connect(lambda _v: self.changed.emit())
            lay.addWidget(s, 1)
        if self.switch is not None:
            self._enable(False)

    def _enable(self, on: bool) -> None:
        for s in self.spins:
            s.setEnabled(on)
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
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.edit)
        self.edit.textChanged.connect(lambda _t: self.changed.emit())

    def _tokens(self) -> list[str]:
        return [t for t in re.split(r"[,;\s]+", self.edit.text().strip()) if t]

    def _count(self, out: list) -> list:
        lo, hi = self.spec.get("minItems"), self.spec.get("maxItems")
        if lo is not None and len(out) < lo or hi is not None and len(out) > hi:
            raise ValueError(f"{lo if lo == hi else f'{lo or 0} to {hi}'} item(s) required, got {len(out)}")
        return out


class IntListEditor(_TextListBase):
    """Face numbers: `1, 2, 5-8`."""

    PLACEHOLDER = "numbers, ranges: 3, 5, 8-12"

    def get(self) -> list[int]:
        out: list[int] = []
        for t in self._tokens():
            m = re.fullmatch(r"(-?\d+)-(\d+)", t)
            try:
                out += list(range(int(m.group(1)), int(m.group(2)) + 1)) if m else [int(t)]
            except ValueError:
                raise ValueError(f"{t!r} is not a whole number") from None
        return self._count(out)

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
        return self._count(numbers(self.edit.text()))

    def set(self, value: Any) -> None:
        self.edit.setText(", ".join(fmt(v) for v in (value or [])))


class NameListEditor(_TextListBase):
    PLACEHOLDER = "names separated by commas"

    def get(self) -> list[str]:
        return self._count([t.strip() for t in self.edit.text().split(",") if t.strip()])

    def set(self, value: Any) -> None:
        self.edit.setText(", ".join(str(v) for v in (value or [])))


class ChecklistEditor(Editor):
    """Several names out of the existing ones (selections of an enclosure, parts): a list with check boxes."""

    def __init__(self, spec: dict, choices: list[str], parent=None) -> None:
        super().__init__(parent)
        self.spec = spec
        self.list = QListWidget(self)
        self.list.setMaximumHeight(96)
        for c in choices:
            self._add(c, False)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.list)
        self.list.itemChanged.connect(lambda _i: self.changed.emit())

    def _add(self, name: str, checked: bool) -> None:
        it = QListWidgetItem(name, self.list)
        it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
        it.setCheckState(Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked)

    def get(self) -> list[str]:
        out = [self.list.item(i).text() for i in range(self.list.count())
               if self.list.item(i).checkState() == Qt.CheckState.Checked]
        lo, hi = self.spec.get("minItems"), self.spec.get("maxItems")
        if lo is not None and len(out) < lo or hi is not None and len(out) > hi:
            raise ValueError(f"{lo if lo == hi else f'{lo or 0} to {hi}'} item(s) required, got {len(out)}")
        return out

    def set(self, value: Any) -> None:
        want = list(value or [])
        have = {self.list.item(i).text() for i in range(self.list.count())}
        for w in want:
            if w not in have:
                self._add(w, True)
        for i in range(self.list.count()):
            it = self.list.item(i)
            it.setCheckState(Qt.CheckState.Checked if it.text() in want else Qt.CheckState.Unchecked)


class PairEditor(Editor):
    """A fixed number of names in a row of combos (a part pair (A, B), the two selections of a weld edge)."""

    def __init__(self, spec: dict, choices: list[str], parent=None) -> None:
        super().__init__(parent)
        self.n = int(spec["minItems"])
        self.combos = []
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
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
            raise ValueError(f"{self.n} names are required")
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
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.edit)
        self.edit.textChanged.connect(lambda: self.changed.emit())

    def get(self) -> Any:
        s = self.edit.toPlainText().strip()
        if not s:
            return default_for({k: v for k, v in self.spec.items() if k != "default"}) if not self.spec.get("nullable") else None
        try:
            return json.loads(s)
        except json.JSONDecodeError as e:
            raise ValueError(f"invalid JSON ({e.msg}, position {e.pos})") from None

    def set(self, value: Any) -> None:
        self.edit.setPlainText("" if value is None else json.dumps(value))


# ------------------------------------------------------------------------------------------------ tables

@dataclass
class _Col:
    title: str
    kind: str = "number"          # number | int | text | choice
    choices: list[str] = dc_field(default_factory=list)
    lo: float | None = None
    hi: float | None = None
    nullable: bool = False         # an empty cell of a number column = not given (None)


class _ComboDelegate(QStyledItemDelegate):
    def __init__(self, items: list[str], parent=None) -> None:
        super().__init__(parent)
        self.items = items

    def createEditor(self, parent, option, index):           # noqa: N802
        cb = QComboBox(parent)
        cb.setEditable(not self.items)
        cb.addItems(self.items)
        return cb

    def setEditorData(self, editor, index: QModelIndex) -> None:   # noqa: N802
        editor.setCurrentText(str(index.data() or ""))

    def setModelData(self, editor, model, index: QModelIndex) -> None:   # noqa: N802
        model.setData(index, editor.currentText())


class TableEditor(Editor):
    """A list of rows in a small table. `codec` turns a value into cells and back:
    rows of numbers [[t, a], ...], rows of objects [{center, radius, size}] (a vector is flattened into x y z columns), pairs of
    names, or a mapping {name: number}."""

    def __init__(self, cols: list[_Col], decode: Callable[[Any], list[str]], encode: Callable[[list[str]], Any],
                 new_row: Callable[[], list[str]], spec: dict, mapping: bool = False, parent=None) -> None:
        super().__init__(parent)
        self.cols, self.decode, self.encode, self.new_row, self.spec, self.mapping = cols, decode, encode, new_row, spec, mapping
        self.table = QTableWidget(0, len(cols), self)
        self.table.setHorizontalHeaderLabels(["\n".join(i18n.tr(ln) for ln in c.title.split("\n")) for c in cols])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)   # whole headers and values
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setDefaultSectionSize(24)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        for i, c in enumerate(cols):
            if c.kind == "choice":
                self.table.setItemDelegateForColumn(i, _ComboDelegate(c.choices, self.table))
        add, rem = QToolButton(self), QToolButton(self)
        add.setText("+")
        add.setToolTip("Add a row")
        rem.setText("-")
        rem.setToolTip("Remove the selected rows (or the last one)")
        add.clicked.connect(lambda _=False: self.add_row())
        rem.clicked.connect(lambda _=False: self.remove_rows())
        bar = QHBoxLayout()
        bar.setContentsMargins(0, 0, 0, 0)
        bar.addStretch(1)
        bar.addWidget(add)
        bar.addWidget(rem)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        lay.addWidget(self.table)
        lay.addLayout(bar)
        self.table.itemChanged.connect(lambda _i: self.changed.emit())
        self._fit()

    def _fit(self) -> None:
        rows = min(max(self.table.rowCount(), 2), MAX_TABLE_ROWS_SHOWN)
        self.table.setFixedHeight(self.table.horizontalHeader().height() + rows * self.table.verticalHeader().defaultSectionSize() + 4)

    def _put(self, cells: list[str]) -> None:
        r = self.table.rowCount()
        self.table.insertRow(r)
        for c, text in enumerate(cells):
            it = QTableWidgetItem(text)
            if self.cols[c].kind in ("number", "int"):
                it.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            self.table.setItem(r, c, it)

    def add_row(self, cells: list[str] | None = None) -> None:
        self._put(cells if cells is not None else self.new_row())
        self._fit()
        self.changed.emit()

    def remove_rows(self) -> None:
        rows = sorted({i.row() for i in self.table.selectedIndexes()}, reverse=True) or ([self.table.rowCount() - 1] if self.table.rowCount() else [])
        for r in rows:
            self.table.removeRow(r)
        self._fit()
        self.changed.emit()

    def get(self) -> Any:
        rows = []
        for r in range(self.table.rowCount()):
            cells = [(self.table.item(r, c).text().strip() if self.table.item(r, c) else "") for c in range(len(self.cols))]
            for i, (col, text) in enumerate(zip(self.cols, cells)):
                try:
                    if col.kind in ("number", "int") and not (col.nullable and not text):
                        try:
                            v = number(text)
                        except ValueError:
                            raise ValueError("not a number") from None
                        cells[i] = plain(text)                          # the codecs of the columns read a decimal point
                        if not math.isfinite(v) or (col.kind == "int" and v != int(v)):
                            raise ValueError("not a whole number" if col.kind == "int" else "not a finite number")
                        if (col.lo is not None and v < col.lo) or (col.hi is not None and v > col.hi):
                            raise ValueError(f"outside {'' if col.lo is None else fmt(col.lo)} .. {'' if col.hi is None else fmt(col.hi)}")
                    elif col.kind == "choice" and not text and not self.mapping:
                        raise ValueError("empty")
                except ValueError as e:
                    raise ValueError(f"row {r + 1}, {col.title}: {text!r} ({e})") from None
            rows.append(cells)
        out = self.encode_rows(rows)
        lo, hi = self.spec.get("minItems"), self.spec.get("maxItems")
        if lo is not None and len(out) < lo or hi is not None and len(out) > hi:
            raise ValueError(f"{lo if lo == hi else f'{lo or 0} to {hi}'} row(s) required, got {len(out)}")
        return out

    def encode_rows(self, rows: list[list[str]]) -> Any:
        if self.mapping:
            d: dict = {}
            for r, cells in enumerate(rows):
                if not cells[0]:
                    raise ValueError(f"row {r + 1}: a name is required")
                if cells[0] in d:
                    raise ValueError(f"row {r + 1}: {cells[0]!r} is listed twice")
                d[cells[0]] = self.encode(cells)[1]
            return d
        return [self.encode(c) for c in rows]

    def set(self, value: Any) -> None:
        self.table.blockSignals(True)
        self.table.setRowCount(0)
        items = list(value.items()) if self.mapping and isinstance(value, dict) else list(value or [])
        for v in items:
            self._put(self.decode(v))
        self.table.blockSignals(False)
        self._fit()
        self.changed.emit()


def _unit_parts(unit: str, n: int) -> list[str]:
    parts = [p.strip() for p in (unit or "").split(",")]
    return parts if len(parts) == n else [""] * n


def _titled(name: str, unit: str) -> str:
    return f"{name} [{unit}]" if unit else name


HEAD_WIDTH = 12                     # characters per line of a table header (a readable title wraps, it is not clipped)


def _head(name: str, unit: str) -> str:
    """The header of a table column: the title wrapped at spaces, the unit on its own line."""
    lines: list[str] = []
    for word in name.split():
        if lines and len(lines[-1]) + 1 + len(word) <= HEAD_WIDTH:
            lines[-1] += " " + word
        else:
            lines.append(word)
    return "\n".join(lines + ([f"[{unit}]"] if unit else []))


def _is_vec(spec: dict) -> bool:
    return spec.get("type") == "array" and spec.get("minItems") == spec.get("maxItems") and (spec.get("minItems") or 0) in range(2, 7) \
        and (spec.get("items") or {}).get("type") == "number"


def _table_for(name: str, spec: dict, ctx: FormContext) -> TableEditor | None:
    """A table for a list of rows (numbers, name pairs, objects) or a mapping name -> number; None = not a table shape."""
    items = spec.get("items") or {}
    if spec.get("type") == "object" and not spec.get("properties") and isinstance((spec.get("additionalProperties") or {}), dict) \
            and (spec.get("additionalProperties") or {}).get("type") in ("number", "integer"):
        role = TABLE_ROLES.get(name, "")
        choices = ctx.choices(role)
        cols = [_Col("name" if role != "part" else "part", "choice", choices), _Col(_head("value", spec.get("unit", "")))]
        return TableEditor(cols, lambda kv: [str(kv[0]), fmt(kv[1])], lambda cells: (cells[0], float(cells[1])),
                           lambda: ["", "0"], spec, mapping=True)
    if spec.get("type") != "array":
        return None
    if _is_vec(items):                                                         # rows of numbers [t, a]
        n = int(items["minItems"])
        titles = _unit_parts(spec.get("unit", ""), n)
        cols = [_Col(titles[i] or (AXES[i] if n <= 3 else str(i + 1))) for i in range(n)]
        return TableEditor(cols, lambda row: [fmt(v) for v in row], lambda cells: [float(c) for c in cells],
                           lambda: ["0"] * n, spec)
    if items.get("type") == "array" and items.get("minItems") == items.get("maxItems") and (items.get("items") or {}).get("type") == "string":
        n = int(items["minItems"])
        choices = ctx.choices(TABLE_ROLES.get(name, ""))
        cols = [_Col(chr(ord("A") + i), "choice", choices) for i in range(n)]
        return TableEditor(cols, lambda row: [str(v) for v in row], lambda cells: list(cells), lambda: [""] * n, spec)
    if items.get("type") == "object" and items.get("properties"):
        flat: list[tuple[str, int | None, _Col]] = []                           # (property, component of a vector or None, column)
        for k, s in items["properties"].items():
            role = TABLE_ROLES.get(f"{name}.{k}", "") or field_role(k)
            head = str(s.get("title") or k)
            if s.get("enum"):
                flat.append((k, None, _Col(_head(head, s.get("unit", "")), "choice", [str(c) for c in s["enum"]])))
            elif s.get("type") in ("number", "integer"):
                flat.append((k, None, _Col(_head(head, s.get("unit", "")), "int" if s["type"] == "integer" else "number",
                                           lo=s.get("minimum"), hi=s.get("maximum"), nullable=bool(s.get("nullable")))))
            elif s.get("type") == "string" and not s.get("nullable"):
                flat.append((k, None, _Col(head, "choice" if role in ROLE_CONTEXT else "text", ctx.choices(role) if role in ROLE_CONTEXT else [])))
            elif _is_vec(s) and not s.get("nullable"):
                n = int(s["minItems"])
                flat += [(k, i, _Col(_head(f"{k}.{AXES[i] if n <= 3 else i + 1}", s.get("unit", "") if i == n - 1 else ""))) for i in range(n)]
            else:
                return None
        props = items["properties"]

        def decode(row: dict) -> list[str]:
            out = []
            for k, comp, col in flat:
                v = row.get(k, default_for(props[k]))
                out.append(fmt(v[comp]) if comp is not None else "" if v is None else
                           (fmt(v) if col.kind in ("number", "int") else str(v)))
            return out

        enum_value = {k: {str(c): c for c in s["enum"]} for k, s in props.items() if s.get("enum")}   # text of a cell -> value

        def encode(cells: list[str]) -> dict:
            row: dict = {}
            for (k, comp, col), text in zip(flat, cells):
                v = None if col.nullable and not text else (int(float(text)) if col.kind == "int" else float(text)) if col.kind in ("number", "int") \
                    else enum_value[k].get(text, text) if k in enum_value else text
                if comp is None:
                    row[k] = v
                else:
                    row.setdefault(k, [None] * int(props[k]["minItems"]))[comp] = v
            return row

        def new_row() -> list[str]:
            return decode({k: default_for(s) for k, s in props.items()})
        return TableEditor([c for _, _, c in flat], decode, encode, new_row, spec)
    return None


# ------------------------------------------------------------------------------------------------ objects and the factory

class ObjectEditor(Editor):
    """A nested object (plane, box, curve): its members in a group; an optional object has a switch (off = None)."""

    def __init__(self, name: str, spec: dict, ctx: FormContext, parent=None) -> None:
        super().__init__(parent)
        self.nullable = bool(spec.get("nullable"))
        self.props = dict(spec["properties"])
        self.required = required_fields(spec)
        self.box = QGroupBox(self)
        self.box.setCheckable(self.nullable)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.box)
        form = QFormLayout(self.box)
        form.setContentsMargins(6, 4, 6, 4)
        self.fields: dict[str, tuple[Editor, QLabel]] = {}
        req = required_fields(spec)
        for k, s in self.props.items():
            ed = make_editor(k, s, ctx, required=k in req)
            ed.set(default_for(s))
            ed.changed.connect(self.changed)
            name = str(s.get("title") or k)
            lab = QLabel(_titled(name, s.get("unit", "")) if s.get("type") not in ("array",) else name)
            if s.get("description"):
                lab.setToolTip(str(s["description"]))
            form.addRow(lab, ed)
            self.fields[k] = (ed, lab)
        if self.nullable:
            self.box.setChecked(False)
            self.box.toggled.connect(lambda _on: self.changed.emit())

    def get(self) -> dict | None:
        if self.nullable and not self.box.isChecked():
            return None
        out = {}
        for k, (ed, _l) in self.fields.items():
            try:
                v = ed.get()
            except ValueError as e:
                raise ValueError(f"{k}: {e}") from None
            if v is not None or k in self.required:
                out[k] = v
        return out

    def set(self, value: Any) -> None:
        if self.nullable:
            self.box.setChecked(value is not None)
        for k, (ed, _l) in self.fields.items():
            ed.set((value or {}).get(k, default_for(self.props[k])))


SECTION_FIELDS = ("profile", "shape", "dims")


def is_section(props: dict) -> bool:
    """The fields of a section (`SectionInput`: an EN profile or a parametric shape with its dimensions)."""
    return set(SECTION_FIELDS) <= set(props) and (props.get("dims") or {}).get("type") == "object"


class SectionFieldEditor(Editor):
    """A section: the picker of `feab.ui.section_picker` (type buttons with sketches, EN profile or own dimensions); an
    optional one in a group with a switch (off = None). `spread`: the value is the fields of the form themselves
    (a calculator whose schema IS the section), see `SchemaForm`."""

    def __init__(self, spec: dict, spread: bool = False, parent=None) -> None:
        super().__init__(parent)
        from feab.ui.section_picker import SectionEditor
        self.nullable, self.spread = bool(spec.get("nullable")), spread
        self.picker = SectionEditor()
        self.picker.changed.connect(self.changed)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        if self.nullable:
            self.box = QGroupBox(self)
            self.box.setCheckable(True)
            self.box.setChecked(False)
            QVBoxLayout(self.box).addWidget(self.picker)
            self.box.toggled.connect(lambda _on: self.changed.emit())
            lay.addWidget(self.box)
        else:
            lay.addWidget(self.picker)

    def get(self) -> dict | None:
        if self.nullable and not self.box.isChecked():
            return None
        return self.picker.get()

    def set(self, value: Any) -> None:
        if self.nullable:
            self.box.setChecked(value is not None)
        self.picker.set(value)


def make_editor(name: str, spec: dict, ctx: FormContext, *, required: bool = False) -> Editor:
    """The editor of one field: from the schema `spec` and the name of the field (names of selections, materials, load cases...)."""
    tp, role = spec.get("type"), field_role(name)
    if spec.get("enum"):
        return EnumEditor(spec)
    if tp == "boolean":
        return BoolEditor(spec)
    if tp in ("number", "integer"):
        return NumberEditor(spec)
    if tp == "string":
        if role in ROLE_CONTEXT and role not in ("selections", "parts", "members"):
            return ChoiceEditor(spec, ctx.choices(role), required, free=(role == "case"), what=role)
        return TextEditor(spec, required)
    if tp == "array":
        items = spec.get("items") or {}
        itp = items.get("type")
        if _is_vec(spec):
            return VecEditor(spec) if int(spec["minItems"]) <= 6 else NumberListEditor(spec)
        if itp == "number":
            return NumberListEditor(spec)
        if itp == "integer":
            return IntListEditor(spec)
        if itp == "string":
            choices = ctx.choices(role)
            if spec.get("minItems") and spec.get("minItems") == spec.get("maxItems") and spec["minItems"] <= 3:
                return PairEditor(spec, choices)
            return ChecklistEditor(spec, choices) if choices else NameListEditor(spec)
        t = _table_for(name, spec, ctx)
        return t if t is not None else JsonEditor(spec)
    if tp == "object":
        if is_section(spec.get("properties") or {}):
            return SectionFieldEditor(spec)
        if spec.get("properties"):
            return ObjectEditor(name, spec, ctx)
        t = _table_for(name, spec, ctx)
        return t if t is not None else JsonEditor(spec)
    return JsonEditor(spec)


class CollapsibleBox(QWidget):
    """A titled section that opens and closes."""

    def __init__(self, title: str, expanded: bool = True, parent=None) -> None:
        super().__init__(parent)
        self.button = QToolButton(self)
        self.button.setStyleSheet("QToolButton {border: none; font-weight: bold;}")
        self.button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.button.setCheckable(True)
        self.title = i18n.tr(title)                     # shown in the language of the window (each toggle sets the text)
        self.body = QWidget(self)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 2, 0, 2)
        lay.setSpacing(0)
        lay.addWidget(self.button)
        lay.addWidget(self.body)
        self.button.toggled.connect(self._toggle)
        self.button.setChecked(expanded)
        self._toggle(expanded)

    def _toggle(self, on: bool) -> None:
        self.button.setArrowType(Qt.ArrowType.DownArrow if on else Qt.ArrowType.RightArrow)
        self.button.setText(self.title)
        self.body.setVisible(on)

    def set_expanded(self, on: bool) -> None:
        self.button.setChecked(on)

    def is_expanded(self) -> bool:
        return self.button.isChecked()


class _Row:
    def __init__(self, name: str, spec: dict, editor: Editor, label: QLabel, err: QLabel) -> None:
        self.name, self.spec, self.editor, self.label, self.err = name, spec, editor, label, err
        self.default = default_for(spec)


class SchemaForm(QWidget):
    """The form of a schema (`{"properties": {name: spec}}` as `feab.model.schema.describe` gives it).

    `initial` = the values to show (missing = the default), `selections / materials / cases / parts / analyses / nodes / members`
    = the names to offer (or `context=FormContext(...)`), `groups` = [(title, [field names])] for sections (fields that are in
    no group follow in "Other"; a section opens when it holds a non-default value, the first always), `validator` = a callable on
    the values that raises when the model refuses them (its message is shown under the form), `disabled` = fields that cannot
    be edited. `auto_group`: a form of a feature with many options shows the required fields first and the options in a
    section that is closed unless one of them has a non-default value."""

    changed = Signal()
    validityChanged = Signal(bool)

    def __init__(self, schema: dict, *, initial: dict | None = None, selections=(), materials=(), cases=(), parts=(), analyses=(),
                 nodes=(), members=(), context: FormContext | None = None, groups: list[tuple[str, list[str]]] | None = None,
                 validator: Callable[[dict], Any] | None = None, disabled=(), auto_group: bool = True,
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        schema = i18n.schema(schema)                    # descriptions and titles in the language of the window
        self.ctx = context or FormContext(list(selections), list(materials), list(cases), list(analyses), list(parts), list(nodes),
                                          list(members))
        self.validator = validator
        self._props: dict[str, dict] = dict(schema.get("properties") or {})
        self._section_of: dict[str, str] = {}           # a field of the section picker -> its row (a section at the top level)
        if is_section(self._props):                     # one picker in place of profile, shape, dims
            row = SECTION_FIELDS[0]
            self._props = {(row if k == row else k): ({"type": "object", "title": i18n.tr("Cross-section"), "x-section": True}
                                                      if k == row else v)
                           for k, v in self._props.items() if k not in SECTION_FIELDS[1:]}
            self._section_of = dict.fromkeys(SECTION_FIELDS, row)
        self.required = required_fields(schema)
        self.rows: dict[str, _Row] = {}
        self._valid = True
        self._busy = True
        self._touched: set[str] = set()                 # fields the user changed: only their errors show up at once
        self._show_all = False
        init = dict(initial or {})
        outer = QVBoxLayout(self)
        outer.setContentsMargins(4, 4, 4, 4)
        outer.setSpacing(4)
        names = list(self._props)
        if groups is None and auto_group and len(names) > 8:
            req = [n for n in names if n in self.required]
            opt = [n for n in names if n not in req]
            groups = [("Parameters", req), ("Options", opt)] if req and opt else None
        self.boxes: dict[str, CollapsibleBox] = {}
        if groups is None:
            outer.addWidget(self._section(names, init))
        else:
            listed = {n for _t, ns in groups for n in ns}
            rest = [n for n in names if n not in listed]
            for i, (title, ns) in enumerate([*groups, *([("Other", rest)] if rest else [])]):
                ns = [n for n in ns if n in self._props]
                if not ns:
                    continue
                box = CollapsibleBox(title, expanded=False)
                form = self._section(ns, init)
                QVBoxLayout(box.body).addWidget(form)
                box.body.layout().setContentsMargins(0, 0, 0, 0)
                changed = any(n in init and init[n] != self.rows[n].default for n in ns)
                box.set_expanded(i == 0 or changed)
                self.boxes[title] = box
                outer.addWidget(box)
        self.lbl_error = QLabel(self)
        self.lbl_error.setWordWrap(True)
        self.lbl_error.setTextFormat(Qt.TextFormat.PlainText)        # errors quote values and names of the project
        self.lbl_error.setStyleSheet(f"color: {RED};")
        self.lbl_error.hide()
        outer.addWidget(self.lbl_error)
        outer.addStretch(1)
        for n in disabled:
            if n in self.rows:
                self.rows[n].editor.setEnabled(False)
        self._busy = False
        self.validate()

    # ---------------------------------------------------------------- building
    def _section(self, names: list[str], init: dict) -> QWidget:
        w = QWidget(self)
        lay = QFormLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        for name in names:
            spec = self._props[name]
            required = name in self.required
            if spec.get("x-section"):
                ed = SectionFieldEditor({}, spread=True)
                ed.set({k: init[k] for k in SECTION_FIELDS if k in init})
                required = True
            else:
                ed = make_editor(name, spec, self.ctx, required=required)
                ed.set(init[name] if name in init else default_for(spec))
            unit = spec.get("unit", "") if spec.get("type") in ("number", "integer") or _is_vec(spec) else ""
            title = str(spec.get("title") or i18n.field_title(name)) + (" *" if required and spec.get("type") != "boolean" else "")
            label = QLabel(symbol_html(title))                  # indices as subscripts, Greek letters
            label.setTextFormat(Qt.TextFormat.RichText)
            tip = str(spec.get("description") or "")
            if spec.get("title") or i18n.field_title(name) != name:   # a readable label: the field name (commands, MCP) in the tip
                tip = f"{name}: {tip}" if tip else name
            lo, hi = spec.get("minimum"), spec.get("maximum")
            if lo is not None or hi is not None:
                tip += f"{' ' if tip else ''}[{'' if lo is None else fmt(lo)} .. {'' if hi is None else fmt(hi)}]"
            if tip:
                label.setToolTip(tip)
                ed.setToolTip(tip)
            err = QLabel()
            err.setWordWrap(True)
            err.setTextFormat(Qt.TextFormat.PlainText)
            err.setStyleSheet(f"color: {RED}; font-size: 11px;")
            err.hide()
            cell = QWidget()
            col = QVBoxLayout(cell)
            col.setContentsMargins(0, 0, 0, 0)
            col.setSpacing(0)
            line = QHBoxLayout()
            line.setContentsMargins(0, 0, 0, 0)
            line.addWidget(ed, 1)
            if unit:
                ul = QLabel(unit)
                ul.setStyleSheet("color: gray; padding-left: 4px;")
                line.addWidget(ul)
            col.addLayout(line)
            col.addWidget(err)
            if isinstance(ed, (TableEditor, SectionFieldEditor)):   # a table gets the whole width, its title above it
                lay.addRow(label)
                lay.addRow(cell)
            else:
                lay.addRow(label, cell)
            self.rows[name] = _Row(name, spec, ed, label, err)
            ed.changed.connect(lambda n=name: self._on_changed(n))
        return w

    # ---------------------------------------------------------------- values and validation
    def _on_changed(self, name: str = "") -> None:
        if self._busy:
            return
        if name:
            self._touched.add(name)
        self.validate()
        self.changed.emit()

    def field_editor(self, name: str) -> Editor:
        return self.rows[name].editor

    def values(self, *, omit_none: bool = True) -> dict:
        """The JSON data of the form. A field with an invalid value raises ValueError (message `field: reason`). A nullable field
        that is None (or an empty list where the default is None) is left out unless `omit_none` is False (a command that changes
        a feature needs the None to clear it)."""
        out = {}
        for name, row in self.rows.items():
            try:
                v = row.editor.get()
            except ValueError as e:
                self._show_all = True                    # a refused Apply shows every error
                self.validate()
                raise ValueError(f"{name}: {e}") from None
            if omit_none and row.spec.get("nullable") and (v is None or (v == [] and row.spec.get("default") is None)):
                continue                                 # an empty list of a field whose default is None = not given
            if getattr(row.editor, "spread", False):
                out.update(v)
                continue
            out[name] = v
        return out

    def quiet_values(self) -> dict:
        """The values that are valid now, without showing an error (the fields being typed are left out)."""
        out = {}
        for name, row in self.rows.items():
            try:
                v = row.editor.get()
            except (ValueError, TypeError):
                continue
            if getattr(row.editor, "spread", False):
                out.update(v)
            else:
                out[name] = v
        return out

    def set_values(self, values: dict) -> None:
        """Show values (fields that are not in `values` keep what they show)."""
        self._busy = True
        sec = {k: v for k, v in values.items() if k in self._section_of}
        if sec:                                          # the picker takes the whole section at once
            row = self._section_of[next(iter(sec))]
            self.rows[row].editor.set(sec if any(sec.get(k) for k in SECTION_FIELDS) else {})
        for name, v in values.items():
            if name in self.rows and name not in self._section_of:
                self.rows[name].editor.set(v)
        self._busy = False
        self.validate()
        self.changed.emit()

    def reset(self) -> None:
        """Back to the defaults of the schema."""
        self.set_values({n: ({} if n in self._section_of else r.default) for n, r in self.rows.items()})

    def errors(self) -> dict[str, str]:
        """The current errors: field -> message; the key '' = the message of the validator about the whole object."""
        errs: dict[str, str] = {}
        vals: dict = {}
        for name, row in self.rows.items():
            try:
                v = row.editor.get()
                if getattr(row.editor, "spread", False):
                    vals.update(v)
                elif v is not None or not row.spec.get("nullable"):
                    vals[name] = v
            except ValueError as e:
                errs[name] = str(e)
        if not errs and self.validator is not None:
            try:
                self.validator(vals)
            except Exception as e:                       # noqa: BLE001 - SchemaError, CommandError, ValueError: the text is for the user
                errs[""] = str(e)
        return errs

    def validate(self, show_all: bool = False) -> bool:
        """Show the errors under the fields and under the form (the fields the user has not touched only with `show_all`, or
        after a refused `values()`); True when there are none."""
        self._show_all = self._show_all or show_all
        errs = self.errors()
        for name, row in self.rows.items():
            msg = errs.get(name, "") if (self._show_all or name in self._touched) else ""
            row.err.setText(msg)
            row.err.setVisible(bool(msg))
            row.editor.setStyleSheet(INVALID_QSS if msg else "")
        self.lbl_error.setText(errs.get("", ""))
        self.lbl_error.setVisible(bool(errs.get("")) and (self._show_all or bool(self._touched)))
        ok = not errs
        if ok != self._valid:
            self._valid = ok
            self.validityChanged.emit(ok)
        return ok

    def is_valid(self) -> bool:
        return not self.errors()
