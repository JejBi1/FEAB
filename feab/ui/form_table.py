"""The small editable tables of the forms (`feab.ui.forms`): lists of tuples or objects, a mapping (`part_sizes`)."""
from __future__ import annotations

import math
from dataclasses import dataclass, field as dc_field
from typing import Any, Callable

from PySide6.QtCore import QModelIndex, Qt, Signal
from PySide6.QtGui import QPainter, QPalette
from PySide6.QtWidgets import (
    QAbstractItemView, QComboBox, QHBoxLayout, QHeaderView, QStyledItemDelegate, QTableWidget, QTableWidgetItem, QToolButton,
)

from feab.model import field_role
from feab.ui.richtext import RichHeader
from feab.ui import i18n
from feab.ui.field_editors import (ROLE_CONTEXT, Editor, FormContext, PickButton, check_count, components, default_for,
                                   field_name, field_tip, is_vec, out_of_range, value_name)
from feab.ui.numbers import fmt, number, plain, unit_text

TABLE_ROLES = {"edges": "selection", "part_sizes": "part", "face_sizes.selection": "selection"}       # a column of a table by field name
MAX_TABLE_ROWS_SHOWN = 6
MIN_COLUMN_W = 48               # px: a column of a table can be clicked also when its title is short


@dataclass
class _Col:
    title: str
    kind: str = "number"          # number | int | text | choice
    choices: list[str] = dc_field(default_factory=list)
    lo: float | None = None
    hi: float | None = None
    nullable: bool = False         # an empty cell of a number column = not given (None)
    tip: str = ""                  # the tool tip of the header (HTML)


class _ComboDelegate(QStyledItemDelegate):
    def __init__(self, items: list[str], parent=None) -> None:
        super().__init__(parent)
        self.items = items

    def createEditor(self, parent, option, index):
        cb = QComboBox(parent)
        cb.setEditable(not self.items)
        cb.addItems(self.items)
        return cb

    def setEditorData(self, editor, index: QModelIndex) -> None:
        text = str(index.data() or "")
        if self.items and text and editor.findText(text) < 0:      # a name that is not in the project: it stays until another is chosen
            editor.insertItem(0, text)
        editor.setCurrentText(text)

    def setModelData(self, editor, model, index: QModelIndex) -> None:
        model.setData(index, editor.currentText())


class _RowTable(QTableWidget):
    """A table that says how to begin while it is empty: a click into it adds the first row (signal `rowWanted`)."""

    rowWanted = Signal()

    def paintEvent(self, event) -> None:
        super().paintEvent(event)
        if self.rowCount() == 0:
            p = QPainter(self.viewport())
            p.setPen(self.palette().color(QPalette.ColorRole.PlaceholderText))
            p.drawText(self.viewport().rect(), Qt.AlignmentFlag.AlignCenter, i18n.tr("Click to add a row"))
            p.end()

    def mousePressEvent(self, event) -> None:
        if self.rowCount() == 0 and event.button() == Qt.MouseButton.LeftButton:
            self.rowWanted.emit()
        else:
            super().mousePressEvent(event)


class TableEditor(Editor):
    """A list of rows in a small table. `codec` turns a value into cells and back:
    rows of numbers [[t, a], ...], rows of objects [{center, radius, size}] (a vector is flattened into x y z columns), pairs of
    names, or a mapping {name: number}."""

    def __init__(self, cols: list[_Col], decode: Callable[[Any], list[str]], encode: Callable[[list[str]], Any],
                 new_row: Callable[[], list[str]], spec: dict, mapping: bool = False, parent=None) -> None:
        super().__init__(parent)
        self.cols, self.decode, self.encode, self.new_row, self.spec, self.mapping = cols, decode, encode, new_row, spec, mapping
        self.table = _RowTable(0, len(cols), self)
        self.table.rowWanted.connect(self._first_row)
        self.table.setHorizontalHeader(RichHeader(self.table))
        self.table.setHorizontalHeaderLabels([c.title for c in cols])
        for i, c in enumerate(cols):
            self.table.horizontalHeaderItem(i).setToolTip(c.tip)
        self.table.horizontalHeader().setMinimumSectionSize(MIN_COLUMN_W)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch if len(cols) <= 2      # equal columns
                                                           else QHeaderView.ResizeMode.ResizeToContents)   # whole headers and values
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setDefaultSectionSize(24)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        for i, c in enumerate(cols):
            if c.kind == "choice":
                self.table.setItemDelegateForColumn(i, _ComboDelegate(c.choices, self.table))
        add, rem = QToolButton(self), QToolButton(self)
        add.setText("+")
        add.setToolTip(i18n.tr("Add a row"))
        rem.setText("-")
        rem.setToolTip(i18n.tr("Remove the selected rows (or the last one)"))
        add.clicked.connect(lambda _=False: self.add_row())
        rem.clicked.connect(lambda _=False: self.remove_rows())
        self.pick_col: int | None = None
        self.bar = bar = QHBoxLayout()
        bar.setContentsMargins(0, 0, 0, 0)
        bar.addStretch(1)
        bar.addWidget(add)
        bar.addWidget(rem)
        lay = self._box(vertical=True)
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

    def add_pick_button(self, ctx: FormContext, col: int) -> None:
        """A button that adds a row with a selection of what is picked in the view in the column `col`."""
        self.pick_col = col
        self.bar.insertWidget(0, PickButton(ctx, self._picked_row, self))

    def add_choice(self, name: str) -> None:
        """A selection made while the form is open."""
        choices = self.cols[self.pick_col].choices
        if name not in choices:
            choices.append(name)                                      # the list of the combo in the cells too

    def _picked_row(self, name: str) -> None:
        self.add_choice(name)
        cells = self.new_row()
        cells[self.pick_col] = name
        self.add_row(cells)
        r, c = self.table.rowCount() - 1, min(self.pick_col + 1, len(self.cols) - 1)
        self.table.setCurrentCell(r, c)
        self.table.editItem(self.table.item(r, c))                    # the number that belongs to it comes next

    def _first_row(self) -> None:
        self.add_row()
        self.table.setCurrentCell(0, 0)
        self.table.editItem(self.table.item(0, 0))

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
                            raise ValueError(i18n.tr("not a number")) from None
                        cells[i] = plain(text)                          # the codecs of the columns read a decimal point
                        if not math.isfinite(v) or (col.kind == "int" and v != int(v)):
                            raise ValueError(i18n.tr("not a whole number") if col.kind == "int" else i18n.tr("not a finite number"))
                        if (col.lo is not None and v < col.lo) or (col.hi is not None and v > col.hi):
                            raise ValueError(out_of_range(v, col.lo, col.hi))
                    elif col.kind == "choice" and not text and not self.mapping:
                        raise ValueError(i18n.tr("empty"))
                except ValueError as e:
                    raise ValueError(i18n.tr("row {r}, {column}: {text!r} ({why})", r=r + 1, column=col.title.replace("\n", " "),
                                             text=text, why=e)) from None
            rows.append(cells)
        return check_count(self.spec, self.encode_rows(rows), "row(s)")

    def encode_rows(self, rows: list[list[str]]) -> Any:
        if self.mapping:
            d: dict = {}
            for r, cells in enumerate(rows):
                if not cells[0]:
                    raise ValueError(i18n.tr("row {r}: a name is required", r=r + 1))
                if cells[0] in d:
                    raise ValueError(i18n.tr("row {r}: {name!r} is listed twice", r=r + 1, name=cells[0]))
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
    """The units of n columns: one for each ("s, -"), else the same for all."""
    parts = [p.strip() for p in (unit or "").split(",")]
    return parts if len(parts) == n else [unit or ""] * n


HEAD_WIDTH, HEAD_LINES = 12, 3      # a table header wraps at 12 characters; a longer line only to stay within three lines


def _head(name: str, unit: str) -> str:
    """The header of a table column: the title wrapped at spaces, the unit on its own line."""
    for width in range(HEAD_WIDTH, max(HEAD_WIDTH, len(name)) + 1):
        lines: list[str] = []
        for word in name.split():
            if lines and (len(lines[-1]) + 1 + len(word) <= width or len(word) <= 2 or "_" in word):   # a symbol stays with its name
                lines[-1] += " " + word
            else:
                lines.append(word)
        if len(lines) <= HEAD_LINES:
            break
    unit = unit_text(unit)
    return "\n".join(lines + ([f"[{unit}]"] if unit else []))


def table_for(name: str, spec: dict, ctx: FormContext, parent: str = "") -> TableEditor | None:
    """A table for a list of rows (numbers, name pairs, objects) or a mapping name -> number; None = not a table shape."""
    items = spec.get("items") or {}
    titles = i18n.columns(name, parent)
    if spec.get("type") == "object" and not spec.get("properties") and isinstance((spec.get("additionalProperties") or {}), dict) \
            and (spec.get("additionalProperties") or {}).get("type") in ("number", "integer"):
        key, value = titles or (i18n.tr("Name"), i18n.tr("Value"))
        keys = {c: i18n.enum_title(c, name) for c in (spec.get("propertyNames") or {}).get("enum") or []}             # fixed names
        codes = {shown: c for c, shown in keys.items()}
        cols = [_Col(key, "choice", list(codes) or ctx.choices(TABLE_ROLES.get(name, ""))), _Col(_head(value, spec.get("unit", "")))]
        return TableEditor(cols, lambda kv: [keys.get(kv[0], str(kv[0])), fmt(kv[1])],
                           lambda cells: (codes.get(cells[0], cells[0]), float(cells[1])),
                           lambda: ["", fmt((ctx.row_start() if ctx.row_start else {}).get(name, 0))], spec, mapping=True)
    if spec.get("type") != "array":
        return None
    if is_vec(items):                                                         # rows of numbers [t, a]
        n = int(items["minItems"])
        titles = titles or components(name, parent, n)
        cols = [_Col(_head(titles[i], u)) for i, u in enumerate(_unit_parts(spec.get("unit", ""), n))]
        return TableEditor(cols, lambda row: [fmt(v) for v in row], lambda cells: [float(c) for c in cells],
                           lambda: ["0"] * n, spec)
    if items.get("type") == "array" and items.get("minItems") == items.get("maxItems") and (items.get("items") or {}).get("type") == "string":
        n = int(items["minItems"])
        choices = ctx.choices(TABLE_ROLES.get(name, ""))
        cols = [_Col(titles[i] if titles else chr(ord("A") + i), "choice", choices) for i in range(n)]
        return TableEditor(cols, lambda row: [str(v) for v in row], lambda cells: list(cells), lambda: [""] * n, spec)
    if items.get("type") == "object" and items.get("properties"):
        flat: list[tuple[str, int | None, _Col]] = []                           # (property, component of a vector or None, column)
        for k, s in items["properties"].items():
            role = TABLE_ROLES.get(f"{name}.{k}", "") or field_role(k)
            title, unit, tip = field_name(k, s, name), s.get("unit", ""), field_tip(k, s, ctx.names)
            if s.get("enum"):
                flat.append((k, None, _Col(_head(title, unit), "choice", [value_name(c, k, s) for c in s["enum"]], tip=tip)))
            elif s.get("type") in ("number", "integer"):
                flat.append((k, None, _Col(_head(title, unit), "int" if s["type"] == "integer" else "number",
                                           lo=s.get("minimum"), hi=s.get("maximum"), nullable=bool(s.get("nullable")), tip=tip)))
            elif s.get("type") == "string" and not s.get("nullable"):
                named = role in ROLE_CONTEXT
                flat.append((k, None, _Col(_head(title, ""), "choice" if named else "text", ctx.choices(role) if named else [], tip=tip)))
            elif is_vec(s) and not s.get("nullable"):
                n = int(s["minItems"])
                flat += [(k, i, _Col(_head(f"{title} {c}", unit), tip=tip)) for i, c in enumerate(components(k, name, n))]
            else:
                return None
        props = items["properties"]

        def decode(row: dict) -> list[str]:
            out = []
            for k, comp, col in flat:
                v = row.get(k, default_for(props[k]))
                out.append(fmt(v[comp]) if comp is not None else "" if v is None else
                           fmt(v) if col.kind in ("number", "int") else value_name(v, k, props[k]) if props[k].get("enum") else str(v))
            return out

        enum_value = {k: {**{str(c): c for c in s["enum"]}, **{value_name(c, k, s): c for c in s["enum"]}}
                      for k, s in props.items() if s.get("enum")}                                      # text of a cell -> value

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
            start = ctx.row_start() if ctx.row_start else {}
            return decode({k: start.get(f"{name}.{k}", default_for(s)) for k, s in props.items()})
        table = TableEditor([c for _, _, c in flat], decode, encode, new_row, spec)
        pick = [i for i, (k, _c, _col) in enumerate(flat) if (TABLE_ROLES.get(f"{name}.{k}", "") or field_role(k)) == "selection"]
        if len(pick) == 1 and ctx.new_selection is not None:
            table.add_pick_button(ctx, pick[0])
        return table
    return None
