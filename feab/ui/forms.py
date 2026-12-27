"""Schema-driven Qt forms: one editor per field, chosen from the schema of the field (`feab.model.schema.describe`). The editors
of one value are in `feab.ui.field_editors`, the tables in `feab.ui.form_table`.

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
The label of a field is the title in its schema, else its name in `feab.ui.field_labels` (looked up with the kind of the feature,
the object or the list that holds it); the tool tip has the description, the allowed values and the name for the commands.
Only a field whose schema this module cannot draw (nested lists of vectors, unions) is a JSON text box.
"""
from __future__ import annotations

from dataclasses import replace
from typing import Any, Callable

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QFormLayout, QGroupBox, QHBoxLayout, QLabel, QToolButton, QVBoxLayout, QWidget,
)

from feab.model import field_role
from feab.ui import form_layout, i18n
from feab.ui.field_editors import (INVALID_QSS, RED, ROLE_CONTEXT, BoolEditor, ChecklistEditor, ChoiceEditor, Editor, EnumEditor,
                                   FormContext, IntListEditor, JsonEditor, NameListEditor, NumberEditor, NumberListEditor,
                                   PairEditor, TextEditor, VecEditor, components, default_for, field_label, field_name, is_vec,
                                   required_fields, unit_label, value_name)
from feab.ui.form_table import TableEditor, table_for
from feab.ui.tips import names_of

QWIDGETSIZE_MAX = 16_777_215     # of Qt: no limit of the height
# an optional object: the text of its switch, and the members that count for a value of its first one (the others are hidden)
SWITCH_TEXT = {"curve": "Set (only for calculations over time)"}
SHOWN_FOR = {"curve": ("shape", {"table": ("points", "period"), "ramp": ("start", "duration"),
                                 "sine": ("start", "duration", "frequency"), "half_sine": ("start", "duration")})}


def _switched_body(box: QGroupBox, text: str) -> QWidget:
    """The content of a group; with a switch (a checkable group, titled `text`) it shows only while the switch is on: fields
    that are off looked like fields that do not react."""
    body = QWidget(box)
    lay = QVBoxLayout(box)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.addWidget(body)
    if box.isCheckable():
        box.setTitle(i18n.tr(text))

        def show(on: bool) -> None:
            body.setVisible(on)
            box.setMaximumHeight(QWIDGETSIZE_MAX if on else max(box.fontMetrics().height(), 16) + 4)   # no empty frame below it
        box.toggled.connect(show)
        show(box.isChecked())
    return body


class ObjectEditor(Editor):
    """A nested object (plane, box, curve): its members in a group; an optional object has a switch (off = None)."""

    def __init__(self, name: str, spec: dict, ctx: FormContext, parent=None) -> None:
        super().__init__(parent)
        self.name, self.nullable = name, bool(spec.get("nullable"))
        self.props = dict(spec["properties"])
        self.required = required_fields(spec)
        self.box = QGroupBox(self)
        self.box.setCheckable(self.nullable)
        self._box(self.box, vertical=True)
        self.body = _switched_body(self.box, SWITCH_TEXT.get(name, "Set"))
        self.form = form = QFormLayout(self.body)
        form.setContentsMargins(6, 4, 6, 4)
        form.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)
        self.fields: dict[str, tuple[Editor, QLabel]] = {}
        for k, s in self.props.items():
            ed = make_editor(k, s, ctx, required=k in self.required, parent=name)
            ed.set(default_for(s))
            ed.changed.connect(self.changed)
            lab = field_label(k, s, name, ctx.names, k in self.required)
            ed.setToolTip(lab.toolTip())
            if (unit := unit_label(s)) is None:
                form.addRow(lab, ed)
            else:
                line = QHBoxLayout()
                line.addWidget(ed, 1)
                line.addWidget(unit)
                form.addRow(lab, line)
            self.fields[k] = (ed, lab)
        if self.nullable:
            self.box.setChecked(False)
            self.box.toggled.connect(lambda _on: self.changed.emit())
        key, shown = SHOWN_FOR.get(name, ("", {}))
        self.shape = key if {k for ks in shown.values() for k in ks} | {key} == set(self.fields) else ""
        if self.shape:
            self.changed.connect(self._show_members)
            self._show_members()

    def _used(self) -> list[str]:
        """The members that count: all of them, or those of the chosen shape (`SHOWN_FOR`)."""
        if not self.shape:
            return list(self.fields)
        used = SHOWN_FOR[self.name][1].get(self.fields[self.shape][0].get(), tuple(self.fields))
        return [k for k in self.fields if k == self.shape or k in used]

    def _show_members(self) -> None:
        used = self._used()
        for row, k in enumerate(self.fields):
            self.form.setRowVisible(row, k in used)

    def get(self) -> dict | None:
        if self.nullable and not self.box.isChecked():
            return None
        out = {}
        for k in self._used():                                    # what was typed for another shape waits in its hidden field
            ed = self.fields[k][0]
            try:
                v = ed.get()
            except ValueError as e:
                raise ValueError(f"{field_name(k, self.props[k], self.name)}: {i18n.problem(e)}") from None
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
        lay = self._box(vertical=True)
        if self.nullable:
            self.box = QGroupBox(self)
            self.box.setCheckable(True)
            self.box.setChecked(False)
            QVBoxLayout(_switched_body(self.box, "Set")).addWidget(self.picker)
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


def make_editor(name: str, spec: dict, ctx: FormContext, *, required: bool = False, parent: str = "") -> Editor:
    """The editor of one field: from the schema `spec` and the name of the field (names of selections, materials, load cases...);
    `parent` = what holds the field (`field_name`)."""
    tp, role = spec.get("type"), field_role(name)
    if spec.get("enum"):
        return EnumEditor(name, spec)
    if tp == "boolean":
        return BoolEditor(spec)
    if tp in ("number", "integer"):
        return NumberEditor(spec)
    if tp == "string":
        if role in ROLE_CONTEXT and role not in ("selections", "parts", "members"):
            return ChoiceEditor(spec, ctx.choices(role), required, free=(role == "case"), what=role, ctx=ctx)
        return TextEditor(spec, required)
    if tp == "array":
        items = spec.get("items") or {}
        itp = items.get("type")
        if is_vec(spec):
            return VecEditor(spec, components(name, parent, int(spec["minItems"])))
        if itp == "number":
            return NumberListEditor(spec)
        if itp == "integer":
            return IntListEditor(spec)
        if itp == "string" and items.get("enum"):
            shown = {c: value_name(c, name, items) for c in items["enum"]}
            return ChecklistEditor(spec, list(shown), shown) if spec.get("uniqueItems") else NameListEditor(spec, shown)
        if itp == "string":
            choices = ctx.choices(role)
            if spec.get("minItems") and spec.get("minItems") == spec.get("maxItems") and spec["minItems"] <= 3:
                return PairEditor(spec, choices)
            if role == "selections" and ctx.new_selection is not None:
                return ChecklistEditor(spec, choices, ctx=ctx)
            return ChecklistEditor(spec, choices) if choices else NameListEditor(spec)
    if tp == "object" and spec.get("properties"):
        return SectionFieldEditor(spec) if is_section(spec["properties"]) else ObjectEditor(name, spec, ctx)
    t = table_for(name, spec, ctx, parent)               # None = not a table shape
    return t if t is not None else JsonEditor(spec)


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

    def set_title(self, title: str) -> None:
        """Another title, already in the language of the window."""
        self.title = title
        self.button.setText(title)

    def set_expanded(self, on: bool) -> None:
        self.button.setChecked(on)

    def is_expanded(self) -> bool:
        return self.button.isChecked()


ADVANCED = "Advanced settings"
EMPTY = (None, "", [], {})               # nothing given, whatever the type of the field


def _hint_label(text: str) -> QLabel:
    label = QLabel(i18n.tr(text))
    label.setWordWrap(True)
    label.setStyleSheet("color: gray;")
    return label


class _Row:
    def __init__(self, name: str, spec: dict, editor: Editor, label: QLabel, err: QLabel, form: QFormLayout,
                 widgets: tuple[QWidget, ...]) -> None:
        self.name, self.spec, self.editor, self.label, self.err = name, spec, editor, label, err
        self.form, self.widgets = form, widgets                # the widgets of its lines in the layout
        self.default = default_for(spec)

    def set_visible(self, on: bool) -> None:
        for w in self.widgets:
            self.form.setRowVisible(w, on)


class SchemaForm(QWidget):
    """The form of a schema (`{"properties": {name: spec}}` as `feab.model.schema.describe` gives it).

    `initial` = the values to show (missing = the default), `selections / materials / cases / parts / analyses / nodes / members`
    = the names to offer (or `context=FormContext(...)`), `layout` = the key of the form in `feab.ui.form_layout` (none = the kind of
    a support, load, connection): which fields wait in the closed section "Advanced settings"; its title counts those that differ
    from the default. A form with many fields that is not listed there keeps the required ones in sight. `basic` = fields that
    stay in sight here all the same. `validator` = a callable on the values that raises when the model refuses them (its message
    is shown under the form), `disabled` = fields that cannot be edited, `head` = a widget above the first field (a button)."""

    changed = Signal()
    validityChanged = Signal(bool)

    def __init__(self, schema: dict, *, initial: dict | None = None, selections=(), materials=(), cases=(), parts=(), analyses=(),
                 nodes=(), members=(), context: FormContext | None = None, layout: str = "", basic=(),
                 validator: Callable[[dict], Any] | None = None, disabled=(), head: QWidget | None = None,
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        schema = i18n.schema(schema)                    # descriptions and titles in the language of the window
        self.ctx = context or FormContext(list(selections), list(materials), list(cases), list(analyses), list(parts), list(nodes),
                                          list(members))
        self.validator = validator
        self.scope = str(schema.get("x-scope") or schema.get("x-kind") or "")      # what the fields belong to (their labels)
        self.ctx = replace(self.ctx, names=names_of(schema, self.scope))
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
        self.layout_key = layout or (str(schema.get("x-kind", "")) if schema.get("x-domain") else "")
        self.boxes: dict[str, CollapsibleBox] = {}                    # by their English titles
        self._boxes_of: dict[str, list[CollapsibleBox]] = {}          # field -> the sections around it, the outer one first
        names = list(self._props)
        groups = form_layout.groups_of(self.layout_key, basic)
        if groups is None:                              # not listed: a long form keeps the required fields in sight
            more = [n for n in names if n not in self.required and n not in basic]
            groups = [("", more, "")] if len(names) > 8 and len(more) < len(names) else []
        groups = [(t, there, hint) for t, ns, hint in groups if (there := [n for n in ns if n in self._props])]
        self._advanced = [n for _t, ns, _h in groups for n in ns]
        if hint := form_layout.HINTS.get(self.layout_key):
            outer.addWidget(_hint_label(hint))
        if head is not None:
            outer.addWidget(head)
        outer.addWidget(self._section([n for n in names if n not in self._advanced], init))
        if groups:
            box = self.boxes[ADVANCED] = CollapsibleBox(ADVANCED, expanded=False)
            inside = QVBoxLayout(box.body)
            inside.setContentsMargins(12, 0, 0, 0)
            for title, ns, hint in groups:
                around, lay = [box], inside
                if title:
                    part = self.boxes[title] = CollapsibleBox(title, expanded=False)
                    inside.addWidget(part)
                    lay = QVBoxLayout(part.body)
                    lay.setContentsMargins(0, 0, 0, 0)
                    around.append(part)
                if hint:
                    lay.addWidget(_hint_label(hint))
                lay.addWidget(self._section(ns, init))
                self._boxes_of.update(dict.fromkeys(ns, around))
                if title:                               # what is set shows as soon as the advanced part opens
                    part.set_expanded(any(self._differs(n) for n in ns))
            box.set_expanded(self.layout_key in form_layout.OPENED)
            box.button.clicked.connect(self._keep_open)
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
        self._shown_if = {n: by for n, by in form_layout.SHOWN_IF.get(self.layout_key, {}).items()
                          if n in self.rows and by[0] in self.rows}
        self._busy = False
        self._show_rows()
        self._count_changed()
        self.validate()

    def _differs(self, name: str) -> bool:
        """The field holds something else than its default."""
        row = self.rows[name]
        try:
            v = row.editor.get()
        except ValueError:                                            # being typed
            return True
        return v != row.default and not (v in EMPTY and row.default in EMPTY)

    def _count_changed(self) -> None:
        """The title of the advanced section says how many of its fields differ from the default: none is overlooked."""
        if ADVANCED in self.boxes:
            n = sum(map(self._differs, self._advanced))
            self.boxes[ADVANCED].set_title(i18n.tr("Advanced settings (changed: {n})", n=n) if n else i18n.tr(ADVANCED))

    def open_sections(self, names) -> None:
        """Open the closed sections around these fields."""
        for name in names:
            for box in self._boxes_of.get(name, ()):
                box.set_expanded(True)

    def _keep_open(self, on: bool) -> None:
        """The user opened or closed the advanced section: the next form of this kind starts the same way."""
        (form_layout.OPENED.add if on else form_layout.OPENED.discard)(self.layout_key)

    # ---------------------------------------------------------------- building
    def _section(self, names: list[str], init: dict) -> QWidget:
        w = QWidget(self)
        lay = QFormLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        lay.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)   # in a narrow panel the field goes under a long name
        for name in names:
            spec = self._props[name]
            required = name in self.required
            if spec.get("x-section"):
                ed = SectionFieldEditor({}, spread=True)
                ed.set({k: init[k] for k in SECTION_FIELDS if k in init})
                required = True
            else:
                ed = make_editor(name, spec, self.ctx, required=required, parent=self.scope)
                ed.set(init[name] if name in init else default_for(spec))
            label = field_label(name, spec, self.scope, self.ctx.names, required)
            ed.setToolTip(label.toolTip())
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
            if (unit := unit_label(spec, name)) is not None:
                line.addWidget(unit)
            col.addLayout(line)
            col.addWidget(err)
            if isinstance(ed, (TableEditor, SectionFieldEditor)):   # a table gets the whole width, its title above it
                lay.addRow(label)
                lay.addRow(cell)
                lines: tuple[QWidget, ...] = (label, cell)
            else:
                lay.addRow(label, cell)
                lines = (cell,)
            self.rows[name] = _Row(name, spec, ed, label, err, lay, lines)
            ed.changed.connect(lambda n=name: self._on_changed(n))
        return w

    def _show_rows(self) -> None:
        """The fields that count (`form_layout.SHOWN_IF`)."""
        for name, (other, values) in self._shown_if.items():
            self.rows[name].set_visible(self._differs(name) or self.rows[other].editor.get() in values)

    # ---------------------------------------------------------------- values and validation
    def _on_changed(self, name: str = "") -> None:
        if self._busy:
            return
        if any(name == other for other, _v in self._shown_if.values()):
            self._show_rows()
        self._count_changed()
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
                raise ValueError(f"{field_name(name, row.spec, self.scope)}: {i18n.problem(e)}") from None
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
        self._show_rows()
        self._count_changed()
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
                errs[name] = i18n.problem(e)
        if not errs and self.validator is not None:
            try:
                self.validator(vals)
            except Exception as e:                       # SchemaError, CommandError, ValueError: the text is for the user
                errs[""] = i18n.problem(e)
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
            if msg:
                self.open_sections([name])                            # an error in a closed section would not be seen
            row.editor.setStyleSheet(INVALID_QSS if msg else "")
        self.lbl_error.setText(i18n.sentence(errs.get("", "")))
        self.lbl_error.setVisible(bool(errs.get("")) and (self._show_all or bool(self._touched)))
        ok = not errs
        if ok != self._valid:
            self._valid = ok
            self.validityChanged.emit(ok)
        return ok

    def is_valid(self) -> bool:
        return not self.errors()
