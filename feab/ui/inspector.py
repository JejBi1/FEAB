"""The inspector: the right panel that shows the schema form of the item selected in the model tree and applies it through
the session commands (`update_feature`, `add_material`, `add_selection`, `set_mesh`, `set_settings`, `add_*`).

    inspector = Inspector(session)
    tree.editRequested.connect(inspector.show_item)        # edit an existing item: (kind, key) of the tree
    tree.addRequested.connect(inspector.show_new)          # a new item: kind material | selection | mesh | analysis | support |
                                                           #   load | connection | probe, key = the analysis of a feature
    inspector.modified.connect(refresh_everything)         # (action, kind, key) after a command succeeded

The forms come from the schemas of the session (`feature_kinds`, `analysis_types`, `feab.model.schema.describe`), so a new
feature kind needs no code here. The Apply button is enabled while the form is valid; the message of a refused command is
shown under the form.
"""
from __future__ import annotations

import json
from typing import Any, Callable

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QPlainTextEdit, QPushButton, QScrollArea, QVBoxLayout, QWidget

from feab import modules
from feab.app.preview import cached_preview_of, presets_of
from feab.app.session import CommandError, Session
from feab.model import (DEFAULT_MESH, CoordinateSystem, Geometry, MeshSettings, SchemaError, Selection, describe, dump, load,
                        load_feature)
from feab.ui import i18n
from feab.ui.field_editors import AttachButton, ChecklistEditor, ChoiceEditor, FormContext, PickButton, settings_schema
from feab.ui.form_table import TableEditor
from feab.ui.forms import SchemaForm
from feab.ui.materials import MaterialEditor
from feab.ui.mesh_quality import MeshQuality
from feab.ui.tips import kind_title, names_of, readable_text, tip_html
from feab.ui.tree import add_text

FEATURE_KINDS = ("support", "load", "connection", "probe")
GROUP_HINT = {"materials": "material", "selections": "selection", "coordinate_systems": "csys", "meshes": "mesh", "analyses": "analysis", "supports": "support",
              "loads": "load", "connections": "connection", "probes": "probe"}
ERRORS = (CommandError, SchemaError, ValueError, KeyError, IndexError)
# the named items with a page of their own: kind -> (model, noun, project list, command); Project.<kind>(name) reads one
NAMED = {"selection": (Selection, "selection", "selections", "add_selection"),
         "csys": (CoordinateSystem, "coordinate system", "coordinate_systems", "add_coordinate_system")}
CSYS_INFO = "Origin, z axis and x axis (made normal to z). Cylindrical: r, θ, z about the z axis."
NAME_HELP = "The name under which the other pages and the results show it."


def _features(project: dict, kind: str, key: tuple) -> list:
    """The list of features (as data) that holds the feature with this key; empty when its analysis or case is gone."""
    a = next((a for a in project.get("analyses") or [] if a["name"] == key[0]), {})
    if kind == "load":
        a = next((c for c in a.get("cases") or [] if c["name"] == key[1]), {})
    return a.get(kind + "s") or []


def _moved_key(kind: str, key: Any, adding: bool, gone_kind: str, gone: Any, new_name: str | None, before: dict,
               after: dict) -> tuple[str, Any] | None:
    """(kind, key) of an item after the item (gone_kind, gone) was deleted or renamed; None = it is that item or went with it."""
    if not adding and (kind, key) == (gone_kind, gone):
        return None
    if not isinstance(key, tuple) or not key:
        return kind, key
    if new_name is not None:
        if gone_kind == "analysis" and key[0] == gone:                    # the features of an analysis
            return kind, (new_name, *key[1:])
        if gone_kind == "case" and kind == "load" and key[:2] == gone:     # the loads of a load case
            return kind, (key[0], new_name, *key[2:])
        return kind, key
    if kind not in FEATURE_KINDS:
        return kind, key
    j, left = 0, _features(after, kind, key)                              # what is left is the old list without the deleted ones
    for i, f in enumerate(_features(before, kind, key)):
        same = j < len(left) and left[j] == f
        if i == key[-1]:
            return (kind, (*key[:-1], j)) if same else None
        j += same
    return None


NOTHING_SELECTED = ("Nothing is selected. Click an item in the model tree (a part, a material, the mesh, a support, a load...): its "
                    "values open here, change them and press Apply. A new item is added by a right click in the tree or from the ribbon.")


class Inspector(QWidget):
    modified = Signal(str, str, object)       # action (add | update), kind, key
    status = Signal(str)
    error = Signal(str)
    axesShown = Signal(object)                # the coordinate system in the open form (its values), None = another page

    def __init__(self, session: Session, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.session = session
        self.picked: Callable[[], dict[str, list[int]]] = dict        # what is picked in the view: faces, edges, points
        self.picked_axes: Callable[[dict], dict] | None = None        # their origin and axes (`feab.mesh.attach.attached_axes`)
        self._fschemas: dict = session.run("feature_kinds")
        self._atypes: dict | None = None
        self._apply: Callable[[], tuple[str, str, Any]] | None = None
        self.form: SchemaForm | None = None
        self.editor: MaterialEditor | None = None
        self.current: tuple[str, Any] | None = None
        self.adding = False
        lay = QVBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        self.lbl_title = QLabel(self)
        f = self.lbl_title.font()
        f.setBold(True)
        self.lbl_title.setFont(f)
        self.lbl_title.setWordWrap(True)
        lay.addWidget(self.lbl_title)
        self.lbl_info = QLabel(self)
        self.lbl_info.setWordWrap(True)
        self.lbl_info.setStyleSheet("color: gray;")
        lay.addWidget(self.lbl_info)
        self.row_kind = QWidget(self)                    # the kind of a new support / load / connection
        kl = QHBoxLayout(self.row_kind)
        kl.setContentsMargins(0, 0, 0, 0)
        kl.addWidget(QLabel("Kind:"))
        self.cmb_kind = QComboBox(self.row_kind)
        kl.addWidget(self.cmb_kind, 1)
        self.row_kind.hide()
        self._new_context: tuple[str, str, dict | None] = ("", "", None)
        self._start: dict = {}                           # the values of the form when it was opened or applied
        self._just_added = False                         # the page shows the item it added: what is picked now is for the next one
        self._drafts: dict[tuple, tuple[str, dict]] = {}       # (kind, key, adding) -> (title, values) left without Apply
        self.cmb_kind.currentIndexChanged.connect(lambda _i: self._kind_changed())
        lay.addWidget(self.row_kind)
        self.scroll = QScrollArea(self)
        self.scroll.setWidgetResizable(True)
        lay.addWidget(self.scroll, 1)
        self.lbl_message = QLabel(self)
        self.lbl_message.setWordWrap(True)
        lay.addWidget(self.lbl_message)
        for lbl in (self.lbl_title, self.lbl_info, self.lbl_message):     # names and errors come from project files
            lbl.setTextFormat(Qt.TextFormat.PlainText)
            lbl.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignLeft)
        row = QHBoxLayout()
        self.btn_apply = QPushButton("Apply", self)
        self.btn_revert = QPushButton("Revert", self)
        row.addStretch(1)
        row.addWidget(self.btn_revert)
        row.addWidget(self.btn_apply)
        lay.addLayout(row)
        self.btn_apply.clicked.connect(lambda _=False: self.apply())
        self.btn_revert.clicked.connect(lambda _=False: self.revert())
        self.clear()

    # ---------------------------------------------------------------- the pages
    def clear(self, text: str = NOTHING_SELECTED) -> None:
        self._set_page(None, "", text, None)

    def _set_page(self, widget: QWidget | None, title: str, info: str, apply: Callable | None) -> None:
        old = self.scroll.takeWidget()
        if old is not None:
            old.deleteLater()
        self.form, self.editor = None, None
        if isinstance(widget, SchemaForm):
            self.form = widget
        elif isinstance(widget, MaterialEditor):
            self.editor = widget
            self.form = widget.form
        self.scroll.setWidget(QWidget() if widget is None else widget)     # an empty page: takeWidget keeps the old scroll bar
        self.scroll.setVisible(widget is not None)                         # a low panel has room for the text of an empty page
        self.row_kind.hide()
        title, info = i18n.tr(title), i18n.tr(info)          # a fixed text; texts with values come translated
        self.lbl_title.setText(title)
        self.lbl_title.setToolTip("")
        self.lbl_title.setVisible(bool(title))
        self.lbl_info.setText(info)
        self.lbl_info.setVisible(bool(info))
        self.lbl_message.setText("")
        self._apply = apply
        self.btn_apply.setEnabled(False)
        self.btn_apply.setVisible(apply is not None)
        self.btn_revert.setVisible(apply is not None)
        if self.form is not None:
            self.form.validityChanged.connect(self._validity)
            self.form.changed.connect(lambda: self.lbl_message.setText(""))
            if self.form.layout_key == "csys":
                self.form.changed.connect(self.show_axes)
            self._validity(self.form.is_valid())
        elif apply is not None:
            self.btn_apply.setEnabled(True)
        self.show_axes()

    def show_axes(self) -> None:
        """Tell the view the coordinate system of the open form as it is now."""
        form = self.form if self.form is not None and self.form.layout_key == "csys" else None
        self.axesShown.emit(None if form is None else form.quiet_values())

    def _attach(self) -> None:
        """The origin and the axes of the open coordinate system from what is picked in the view; the line under the form says what
        they were taken from."""
        try:
            axes = self.picked_axes(self.form.quiet_values())
        except ERRORS as e:
            return self._message(str(e), ok=False)
        self.form.set_values({k: axes[k] for k in ("origin", "z", "x")})
        self._message(i18n.tr("Origin: {origin}. Axis z: {z}. Axis x: {x}.", **{k: i18n.tr(v) for k, v in axes["from"].items()}), ok=True)

    def _validity(self, ok: bool) -> None:
        self.btn_apply.setEnabled(ok and self._apply is not None)

    def context(self, analysis: str = "") -> FormContext:
        """The names a form of this project offers; `analysis` adds its load cases and the cases of the analyses it takes."""
        p = self.session.project_data()
        parts: list[str] = next((m.part_names for m in (self.session.cached_mesh(n) for n in p.mesh_names()) if m is not None), [])
        if not parts and (seen := cached_preview_of(self.session)) is not None:       # not meshed yet: the parts of the picture
            parts = seen.part_names
        cases: list[str] = []
        if analysis:
            a = p.analysis(analysis)
            for src in [a.name, *a.links.values()]:
                cases += [c.name for c in p.analysis(src).cases if c.name not in cases]
        fr = p.frame
        return FormContext(selections=[s.name for s in p.selections], materials=[m.name for m in p.materials], cases=cases,
                           analyses=[a.name for a in p.analyses if a.name != analysis], parts=list(parts),
                           nodes=[n.name for n in fr.nodes] if fr else [], members=[m.name for m in fr.members] if fr else [],
                           csys=[c.name for c in p.coordinate_systems],
                           picked=lambda: sum(map(len, self.picked().values())), new_selection=self.selection_from_picked)

    # -- edits that were not applied
    def is_dirty(self) -> bool:
        """The open form holds other values than when it was opened (or last applied)."""
        return self.form is not None and self._apply is not None and self.form.quiet_values() != self._start

    def _remember(self) -> None:
        """Another page opens: keep the values of the form that were not applied, they come back with its item."""
        if self.current is None or self.adding and self.current[0] in FEATURE_KINDS:
            return
        if self.is_dirty():
            self._drafts[(*self.current, self.adding)] = (self.lbl_title.text(), self.form.quiet_values())
            self.status.emit(i18n.tr("{item}: the changes are not applied, they wait in the form", item=self.lbl_title.text()))

    def _restore(self) -> None:
        self._start = {} if self.form is None else self.form.quiet_values()
        draft = self._drafts.pop((*self.current, self.adding), None) if self.current is not None else None
        if draft is not None and self.form is not None:
            self.form.set_values(draft[1])
            self._message("These changes are not applied yet.", ok=False)

    def unapplied(self) -> list[str]:
        """The titles of the items with changes that were not applied."""
        return [t for t, _v in self._drafts.values()] + ([self.lbl_title.text()] if self.is_dirty() else [])

    def item_gone(self, kind: str, key: Any, new_name: str | None, before: dict, after: dict) -> None:
        """An item was deleted, or renamed to `new_name`: close its page and drop its changes that were not applied. Those of
        the other items stay, under their new keys (a deleted item moves the later features up, also when it took features
        with it; a renamed analysis or load case renames theirs). `before`, `after` = the project as data."""
        def moved(k: str, at: Any, adding: bool) -> tuple[str, Any] | None:
            return _moved_key(k, at, adding, kind, key, new_name, before, after)
        self._remember()
        was_open = None if self.current is None or self.adding else (*self.current, False)
        self._drafts = {(*to, adding): v for (k, at, adding), v in self._drafts.items()
                        if (to := moved(k, at, adding)) is not None}
        if was_open is None:
            return
        at = moved(*was_open)
        if at is None:
            self.current = None
            self.clear()
        elif at != self.current:                          # the open page has its item's old key: open it again
            self.current = None
            self.show_item(*at)
        else:
            self._drafts.pop((*at, False), None)          # the page stays open with its changes

    def forget(self) -> None:
        """Close the page and drop every edit that was not applied (another project, an undo, a deleted item)."""
        self._drafts.clear()
        self.current = None
        self.clear()

    def show_item(self, kind: str, key: Any) -> None:
        """Show an item of the project for editing (kind, key as the model tree gives them)."""
        self._remember()
        self.current, self.adding, self._just_added = (kind, key), False, False
        try:
            getattr(self, f"_edit_{kind}", self._edit_none)(kind, key)
            self._restore()
        except ERRORS as e:                              # the item is gone (deleted meanwhile)
            self.clear(f"{i18n.tr(kind)}: {i18n.problem(e)}")

    def show_new(self, kind: str, key: Any = "", initial: dict | None = None) -> None:
        """Show the form of a new item. kind: material | selection | mesh | analysis | support | load | connection | probe (key = the
        analysis of a feature; the active analysis when empty). `initial` = values to start with (for example the picked faces)."""
        kind = GROUP_HINT.get(kind, kind)
        if kind == "selection" and self._only_picks():
            self._start = self.form.quiet_values()         # the picks are for the new selection, the open one keeps its faces
        self._remember()
        self.current, self.adding, self._just_added = (kind, key), True, False
        try:
            if kind in FEATURE_KINDS:
                names = [a.name for a in self.session.project_data().analyses]
                self._new_feature(kind, key or (names[0] if names else ""), initial)
            elif hasattr(self, f"_new_{kind}"):
                getattr(self, f"_new_{kind}")(kind, key, initial)
            else:
                self._edit_none(kind, key)
            if initial is None:
                self._restore()
            else:
                self._start = {} if self.form is None else self.form.quiet_values()
        except ERRORS as e:
            self.clear(f"{i18n.tr(kind)}: {i18n.problem(e)}")

    def picks_changed(self) -> None:
        """Other items are picked in the view: the buttons of the selection fields follow."""
        for b in self.form.findChildren(PickButton) if self.form is not None else []:
            b.show_picked()

    def selection_from_picked(self) -> str:
        """A selection of what is picked in the view, for the open form; gives its name. The one that already holds just these
        items is taken again. '' = nothing is picked or the command was refused (the message is under the form)."""
        items = {k: sorted(v) for k, v in self.picked().items() if v}
        if not items:
            return ""
        have = self.session.project_data().selections
        want = dump(Selection(name="", **items))
        name = next((s.name for s in have if {**dump(s), "name": ""} == want), "")
        if not name:
            one = {"faces": "Face {ids}", "edges": "Edge {ids}", "points": "Point {ids}"}
            many = {"faces": "Faces {ids}", "edges": "Edges {ids}", "points": "Points {ids}"}
            base = name = " - ".join(i18n.tr((one if len(v) == 1 else many)[k], ids=" ".join(map(str, v[:4]))
                                             + (f" +{len(v) - 4}" if len(v) > 4 else "")) for k, v in items.items())
            n = 1
            while any(s.name == name for s in have):
                n += 1
                name = f"{base} ({n})"
            try:
                self.session.run("add_selection", name=name, **items)
            except ERRORS as e:
                self._message(str(e), ok=False)
                return ""
            self.modified.emit("update", "selection", name)           # not 'add': the tree would open its page over this form
            self.status.emit(i18n.tr("Added selection {name!r}", name=name))
        for e in self.form.findChildren(ChoiceEditor) if self.form is not None else []:
            if e.what == "selection":
                e.add_choice(name)
        for e in self.form.findChildren(ChecklistEditor) if self.form is not None else []:
            if e.btn_picked is not None:
                e.add_choice(name)
        for t in self.form.findChildren(TableEditor) if self.form is not None else []:
            if t.pick_col is not None:
                t.add_choice(name)
        return name

    def _only_picks(self) -> bool:
        """The open selection differs from the project by nothing but what is picked in the view."""
        if self.current is None or self.current[0] != "selection" or self.adding or not self.is_dirty():
            return False
        now, picked = self.form.quiet_values(), self.picked()
        changed = [k for k in now.keys() | self._start.keys() if now.get(k) != self._start.get(k)]
        return all(k in picked and (now.get(k) or []) == sorted(picked[k]) for k in changed)

    def set_picked(self, **items: list[int]) -> bool:
        """Put what was picked in the viewer (faces=, edges=, points=: geometry numbers) into those fields of the open
        selection form; False when none is open, or when it shows the selection that was just added (the next picks are for
        another one; a click on it in the tree opens it for a change)."""
        if self.form is None or self._just_added or not all(k in self.form.rows for k in items):
            return False
        self.form.set_values({k: sorted(v) for k, v in items.items()})
        return True

    # -- information pages
    def _edit_none(self, kind: str, key: Any) -> None:
        self._set_page(None, i18n.tr(kind.replace("_", " ").capitalize()),
                       i18n.tr("Right-click it in the tree: {action}", action=i18n.tr(add_text(kind))) if kind in GROUP_HINT else "", None)

    def _edit_geometry(self, kind: str, key: Any) -> None:
        form = SchemaForm(describe(Geometry), initial=dump(self.session.project_data().geometry), layout="geometry",
                          validator=lambda v: load(Geometry, v, "geometry"))

        def apply():
            v = self.form.values()
            self.session.run("set_geometry", **v)
            return "update", "geometry", ""
        self._set_page(form, "Geometry", "A STEP file must exist (a relative path is read from the folder of the project).", apply)

    def _edit_parts(self, kind: str, key: Any) -> None:
        def build():
            now = self.session.project_data().default_material
            schema = {"properties": {"material": {"type": "string", "default": "", "nullable": True, "title": "Default material",
                                                  "description": "The material of every part without a material of its own"}}}
            return SchemaForm(schema, initial={"material": now}, context=self.context())

        def apply():
            self.session.run("assign_material", part="*", material=self.form.values(omit_none=False)["material"] or "")
            return "update", "parts", key
        self._set_page(build(), "Parts", "The default material. A part has its own material on its page.", apply)

    def _edit_part(self, kind: str, key: Any) -> None:
        def build():
            p = self.session.project_data()                 # a snapshot read when the page is built (again after an apply)
            default = i18n.tr("(default: {name})", name=p.default_material) if p.default_material else ""
            schema = {"properties": {"material": {"type": "string", "default": p.assignment.get(key, ""), "nullable": True, "x-empty": default,
                                                  "description": "The material of this part; empty = the default material (page Parts)"},
                                     "shell_thickness": {"type": "number", "unit": "mm", "minimum": 0.0, "default": p.shell_thickness.get(key, 0.0),
                                                         "description": "Surface parts of the shell analyses; 0 = not a shell"},
                                     "shell_offset": {"type": "number", "default": p.shell_offset.get(key, 0.0),
                                                      "description": "Mesh surface in the wall, in units of the thickness: 0 mid, 0.5 top, -0.5 bottom"}}}
            return SchemaForm(schema, initial={"material": p.assignment.get(key, "")}, context=self.context())

        def apply():
            v = self.form.values(omit_none=False)
            if v["material"] or key in self.session.project_data().assignment:       # an empty one takes it away
                self.session.run("assign_material", part=key, material=v["material"] or "")
            if v["shell_thickness"] > 0 or key in self.session.project_data().shell_thickness:
                self.session.run("set_shell_thickness", part=key, thickness=v["shell_thickness"], offset=v["shell_offset"])
            return "update", "part", key
        self._set_page(build(), i18n.tr("Part {name}", name=key), "Material and, for a surface part, the shell thickness.", apply)

    def _edit_result(self, kind: str, key: Any) -> None:
        name = key[0] if isinstance(key, tuple) else key
        try:
            text = json.dumps(self.session.run("summary", analysis=name), indent=1, default=str, ensure_ascii=False)
        except ERRORS as e:
            text = i18n.problem(e)
        box = QPlainTextEdit(text[:20000])
        box.setReadOnly(True)
        self._set_page(box, i18n.tr("Results of {name}", name=name), "Summary of the solved analysis.", None)

    def _edit_case(self, kind: str, key: Any) -> None:
        a = self.session.project_data().analysis(key[0])
        lc = next(c for c in a.cases if c.name == key[1])
        self._set_page(None, i18n.tr("Load case {name}", name=key[1]),
                       i18n.tr("Analysis {a}: {n} load(s): {kinds}. Rename it from the context menu of the tree.", a=key[0],
                               n=len(lc.loads), kinds=", ".join(kind_title(f.KIND) for f in lc.loads)), None)

    def _edit_link(self, kind: str, key: Any) -> None:
        a = self.session.project_data().analysis(key[0])
        role = i18n.role_title(key[1])
        self._set_page(None, i18n.tr("Link: {name}", name=role),
                       i18n.tr("Analysis {a} takes the results of {source} ({name}).", a=key[0], source=a.links[key[1]], name=role), None)

    # -- forms of the model
    def _edit_material(self, kind: str, key: Any) -> None:
        def build():
            p = self.session.project_data()
            return MaterialEditor(dump(p.material(key)), existing=[m.name for m in p.materials], editing=True)

        def apply():
            v = self.editor.values()
            name = v.pop("name")
            self.session.run("add_material", name=name, **v)
            return "update", "material", name
        self._set_page(build(), i18n.tr("Material {name}", name=key), "Rename it from the context menu of the tree.", apply)

    def _new_material(self, kind: str, key: Any, initial: dict | None) -> None:
        def build():
            return MaterialEditor(initial, existing=[m.name for m in self.session.project_data().materials])

        def apply():
            v = self.editor.values()
            name = v.pop("name")
            self.session.run("add_material", name=name, **v)
            return "add", "material", name
        self._set_page(build(), "New material", "", apply)

    def _named_page(self, kind: str, name: str | None, initial: dict | None, title: str, info: str) -> None:
        """The page of a selection or a coordinate system (`NAMED`): a new one (name None) or an existing one (name fixed)."""
        cls, noun, group, command = NAMED[kind]
        adding = name is None

        def build():
            init = {"name": ""} if adding else dump(getattr(self.session.project_data(), kind)(name))
            init.update(initial or {})
            ctx = self.context()
            return SchemaForm(describe(cls), initial=init, context=ctx, layout=kind, disabled=() if adding else ("name",),
                              validator=lambda v: load(cls, v, noun),
                              head=AttachButton(ctx, self._attach) if kind == "csys" and self.picked_axes is not None else None)

        def apply():
            v = self.form.values()
            nm = v.pop("name")
            if not nm:
                raise ValueError("name: a name is required")
            if adding and any(x.name == nm for x in getattr(self.session.project_data(), group)):
                raise ValueError(f"name: the {noun} {nm!r} exists (it would be replaced)")
            self.session.run(command, name=nm, **v)
            return ("add" if adding else "update"), kind, nm
        self._set_page(build(), title, info, apply)

    def _edit_selection(self, kind: str, key: Any) -> None:
        self._named_page("selection", key, None, i18n.tr("Selection {name}", name=key), "Rename it from the context menu of the tree.")

    def _new_selection(self, kind: str, key: Any, initial: dict | None) -> None:
        self._named_page("selection", None, initial, "New selection", "Faces, parts, a plane or a box; every given rule must hold.")

    def _edit_csys(self, kind: str, key: Any) -> None:
        self._named_page("csys", key, None, i18n.tr("Coordinate system {name}", name=key), CSYS_INFO)

    def _new_csys(self, kind: str, key: Any, initial: dict | None) -> None:
        self._named_page("csys", None, initial, "New coordinate system", CSYS_INFO)

    def _mesh_page(self, name: str | None, initial: dict | None) -> None:
        adding = name is None

        def build():
            p = self.session.project_data()
            schema = describe(MeshSettings)
            init = dump(p.mesh_settings(name or DEFAULT_MESH))
            init.update(initial or {})
            if adding:
                new = {"name": {"type": "string", "default": f"mesh {len(p.mesh_names()) + 1}", "description": NAME_HELP},
                       "copy_from": {"type": "string", "enum": p.mesh_names(), "x-names": True, "default": DEFAULT_MESH,
                                     "description": "The mesh whose settings the form takes over."}}
                schema = {**schema, "properties": {**new, **schema["properties"]}, "required": []}
            context = self.context()
            context.row_start = finer
            quality = MeshQuality(presets, lambda: self.session.run("mesh_presets", mesh=name or DEFAULT_MESH), ERRORS)
            form = SchemaForm(schema, initial=init, context=context, layout="mesh", head=quality, validator=lambda v: load(
                MeshSettings, {k: x for k, x in v.items() if k not in ("name", "copy_from")}, "mesh"))
            quality.chosen.connect(form.set_values)
            quality.failed.connect(lambda text: self._message(text, ok=False))
            source = [DEFAULT_MESH]

            def copied() -> None:
                """Another mesh to copy from: the form shows its settings."""
                wanted = form.quiet_values().get("copy_from", source[0])
                if wanted != source[0]:
                    source[0] = wanted
                    form.set_values(dump(self.session.project_data().mesh_settings(wanted)))
            form.changed.connect(copied)
            form.changed.connect(lambda: quality.show_values(form.quiet_values()))
            quality.show_values(form.quiet_values())
            return form

        def presets() -> dict:
            """The settings of the qualities when the shape of the model is known already (no waiting for the page)."""
            p, pv = self.session.project_data(), cached_preview_of(self.session)
            at = name or DEFAULT_MESH
            return {} if pv is None or p.mesh_settings(at).geometry is not None else presets_of(p, at, pv)

        def finer() -> dict:
            """A new local refinement begins at half of the element size."""
            try:
                half = self.form.field_editor("size").get() / 2
            except ValueError:                               # being typed
                return {}
            return {"part_sizes": half, "face_sizes.size": half, "spheres.size": half}

        def apply():
            v = self.form.values(omit_none=False)            # an emptied field is taken away
            if adding:
                self.session.run("add_mesh", **v)
                return "add", "mesh", v["name"]
            self.session.run("set_mesh", mesh=name, **v)
            return "update", "mesh", name
        self._set_page(build(), "New mesh" if adding else i18n.tr("Mesh {name}", name=name),
                       "Only the analyses on this mesh become out of date." if not adding else "", apply)

    def _edit_mesh(self, kind: str, key: Any) -> None:
        self._mesh_page(key, None)

    def _new_mesh(self, kind: str, key: Any, initial: dict | None) -> None:
        self._mesh_page(None, initial)

    def analysis_types(self) -> dict:
        if self._atypes is None:
            self._atypes = self.session.run("analysis_types")
        return self._atypes

    def _edit_analysis(self, kind: str, key: Any) -> None:
        a = self.session.project_data().analysis(key)
        meta = self.analysis_types()["types"].get(a.type)
        if meta is None:                                     # the type of a missing optional module
            self._inactive_page(i18n.tr("Analysis {name} ({type})", name=key, type=a.type), a.type)
            return

        def build():
            p = self.session.project_data()
            a = p.analysis(key)
            schema = settings_schema(meta, mesh_names=p.mesh_names(), mesh=a.mesh)
            return SchemaForm(schema, initial={"mesh": a.mesh, **a.settings}, context=self.context(key), layout=f"settings.{a.type}")

        def apply():
            v = self.form.values(omit_none=False)            # an emptied field is not set any more
            mesh = v.pop("mesh")
            if mesh != self.session.project_data().analysis(key).mesh:
                self.session.run("set_analysis_mesh", analysis=key, mesh=mesh)
            if v:
                self.session.run("set_settings", analysis=key, **v)
            return "update", "analysis", key
        links = ", ".join(f"{i18n.role_title(r)} ← {s}" for r, s in a.links.items())
        self._set_page(build(), i18n.tr("Analysis {name} ({type})", name=key, type=kind_title(a.type)),
                       (readable_text(i18n.tr(meta.get("help", ""))) + (i18n.tr("\nLinks: {links}", links=links) if links else "")).strip(),
                       apply)

    def _new_analysis(self, kind: str, key: Any, initial: dict | None) -> None:
        def build():
            p = self.session.project_data()
            schema = {"properties": {"name": {"type": "string", "default": f"Analysis_{len(p.analyses) + 1}", "description": NAME_HELP},
                                     "type": {"type": "string", "enum": list(self.analysis_types()["types"]), "default": "static",
                                              "description": "What is calculated. The type of an analysis cannot be changed later."},
                                     "mesh": {"type": "string", "enum": p.mesh_names(), "x-names": True, "default": DEFAULT_MESH,
                                              "description": "The mesh that the analysis uses."}}}
            return SchemaForm(schema, initial=initial)

        def apply():
            v = self.form.values()
            self.session.run("add_analysis", **v)
            return "add", "analysis", v["name"]
        self._set_page(build(), "New analysis", "The settings come after it is added.", apply)

    def _inactive_page(self, title: str, kind: str) -> None:
        """A part of the project whose optional module is missing: shown with the reason, not editable (it can be removed)."""
        self._set_page(None, title, modules.missing_text(repr(kind), self.session.project_data().modules.get(kind, "")), None)

    # -- features
    def _feature_state(self, kind: str, key: Any) -> tuple[str, str, int, Any]:
        """(analysis, case, index, feature) of a support / load / connection / probe item."""
        a = self.session.project_data().analysis(key[0])
        if kind == "load":
            return key[0], key[1], key[2], next(c for c in a.cases if c.name == key[1]).loads[key[2]]
        return key[0], "", key[1], getattr(a, kind + "s")[key[1]]

    def _edit_feature(self, kind: str, key: Any) -> None:
        analysis, case, index, f = self._feature_state(kind, key)
        domain = "probe" if kind == "probe" else kind
        if f.KIND not in self._fschemas:                     # a feature of a missing optional module
            self._inactive_page(f"{f.KIND} ({i18n.tr(kind)})", f.KIND)        # its title is in the missing module
            return

        def build():
            cur = self._feature_state(kind, key)[3]
            return SchemaForm(self._fschemas[cur.KIND], initial=dump(cur), context=self.context(analysis), basic=self._over_time(analysis),
                              validator=lambda v: load_feature({"kind": cur.KIND, **v}, cur.KIND, "tool" if kind == "probe" else kind))

        def apply():
            v = self.form.values(omit_none=False)
            self.session.run("update_feature", analysis=analysis, domain=domain, index=index, in_case=case, **v)
            return "update", kind, key
        self._set_page(build(), f"{kind_title(f.KIND)} ({i18n.tr(kind)})", i18n.tr("Analysis {name}", name=analysis)
                       + (i18n.tr(", load case {case}", case=case) if case else ""), apply)
        self.lbl_title.setToolTip(self._kind_tip(f.KIND))

    _edit_support = _edit_load = _edit_connection = _edit_probe = _edit_feature

    def _over_time(self, analysis: str) -> tuple[str, ...]:
        """The fields of a load that matter only in a calculation over time: there they stay in sight."""
        meta = self.analysis_types()["types"].get(self.session.project_data().analysis(analysis).type) or {}
        return ("curve", "follow_source_time") if "end_time" in meta.get("settings", {}) else ()

    def _kind_tip(self, kind: str) -> str:
        """The tool tip of a kind of support, load, connection: what it does, its name in the commands."""
        return tip_html(i18n.tr(self._fschemas[kind].get("description", "")), i18n.tr("Name in commands: {name}", name=kind),
                        names=names_of(self._fschemas[kind], kind))

    def _kinds_for(self, analysis: str, domain: str) -> list[str]:
        p = self.session.project_data()
        a = p.analysis(analysis)
        atypes = self.analysis_types()["types"]
        meta = atypes.get(a.type)
        if meta is None:
            return []
        src = a.links.get(meta.get("shell_basis", ""))             # a response on a shell_modal basis takes shell features
        on_shell = any(x.name == src and x.type == "shell_modal" for x in p.analyses)
        physics = "shell" if on_shell else meta["physics"]         # as feab.analyses.physics_of, without loading the solver
        all_exc = {e for t in atypes.values() for e in t["excitations"]}
        if domain == "probe":
            return ["probe"] if meta["probes"] else []
        return [k for k, s in self._fschemas.items()
                if s["x-domain"] == domain and (s["x-physics"] == physics or k in meta["extra_features"] or k in meta["excitations"])
                and (k in meta["excitations"] or k not in all_exc)]

    def _new_feature(self, domain: str, analysis: str, initial: dict | None) -> None:
        kinds = self._kinds_for(analysis, domain)
        if not kinds:
            a = self.session.project_data().analysis(analysis)
            text = i18n.tr("The analysis type {type} takes none of: {what}.", type=kind_title(a.type),
                           what=i18n.tr(f"{domain}s".capitalize()).lower())
            if domain == "probe":
                text = i18n.tr("Probes record a quantity over time or frequency; the analysis type {type} has no such results. A value at a "
                               "point of its results shows the button Probe over the model.", type=kind_title(a.type))
            self._set_page(None, i18n.tr(f"New {domain}"), text, None)
            return
        self.row_kind.show()
        self.cmb_kind.blockSignals(True)
        self.cmb_kind.clear()
        for i, k in enumerate(kinds):
            self.cmb_kind.addItem(kind_title(k), k)
            self.cmb_kind.setItemData(i, self._kind_tip(k), Qt.ItemDataRole.ToolTipRole)
        self.cmb_kind.blockSignals(False)
        self._new_context = (domain, analysis, initial)
        self._feature_form(domain, analysis, initial)

    def _kind_changed(self) -> None:
        domain, analysis, initial = self._new_context
        if domain and self.cmb_kind.currentData():
            self._feature_form(domain, analysis, initial)

    def _feature_form(self, domain: str, analysis: str, initial: dict | None) -> None:
        kind = self.cmb_kind.currentData()
        self.cmb_kind.setToolTip(self._kind_tip(kind))
        schema = dict(self._fschemas[kind])
        ctx = self.context(analysis)
        a = self.session.project_data().analysis(analysis)
        if domain == "load":
            # the load case of add_load comes first; a feature field `case` (temperature_field: the case of its source) is not
            # reachable through add_load, so it is not offered
            props = {k: v for k, v in schema["properties"].items() if k != "case"}
            first = a.cases[0].name if a.cases else "LC1"
            schema["properties"] = {"case": {"type": "string", "default": first, "description": "Load case: an existing one or a new name"},
                                    **props}
            ctx.cases = [c.name for c in a.cases]

        def check(v: dict) -> None:
            data = {k: x for k, x in v.items() if not (domain == "load" and k == "case")}
            load_feature({"kind": kind, **data}, kind, "tool" if domain == "probe" else domain)

        def build():
            return SchemaForm(schema, initial=initial, context=ctx, basic=self._over_time(analysis), validator=check)

        def apply():
            v = self.form.values()
            if domain == "load":
                case = v.pop("case")
                self.session.run("add_load", analysis=analysis, case=case, kind=kind, **v)
                a2 = self.session.project_data().analysis(analysis)
                lc = next(c for c in a2.cases if c.name == case)
                return "add", "load", (analysis, case, len(lc.loads) - 1)
            cmd = {"support": "add_support", "connection": "add_connection", "probe": "add_probe"}[domain]
            args = dict(v) if domain == "probe" else {"kind": kind, **v}
            self.session.run(cmd, analysis=analysis, **args)
            return "add", domain, (analysis, len(getattr(self.session.project_data().analysis(analysis), domain + "s")) - 1)
        self._set_page(build(), f"{i18n.tr(f'New {domain}')} ({analysis})", "", apply)
        self.row_kind.show()

    # ---------------------------------------------------------------- apply and revert
    def apply(self) -> bool:
        """Run the command of the open form. True when it succeeded; the message of a refusal is shown under the form."""
        if self._apply is None:
            return False
        if self.form is not None and not self.form.validate(show_all=True):
            self._message("Fix the marked fields first.", ok=False)
            return False
        try:
            action, kind, key = self._apply()
        except ERRORS as e:
            self._message(str(e), ok=False)
            self.error.emit(i18n.problem(e))
            return False
        self._start = {} if self.form is None else self.form.quiet_values()
        self._message("Added." if action == "add" else "Applied.", ok=True)
        done = i18n.tr("Added." if action == "add" else "Applied.")
        self.status.emit(f"{done} {i18n.tr(kind)} {key if not isinstance(key, tuple) else ''}".strip())
        self.modified.emit(action, kind, key)
        if action == "add":                                # show the new item for editing
            self.show_item(kind, key)
            if kind == "selection":
                self._just_added = True
                self._message("Added. Faces picked now are for the next selection; click this one in the tree to change it.", ok=True)
        return True

    def revert(self) -> None:
        """Show the values of the project again (or the empty form of a new item)."""
        if self.current is None:
            return
        self._start = {} if self.form is None else self.form.quiet_values()       # not kept as an unapplied edit
        if self.adding:
            self.show_new(*self.current)
        else:
            self.show_item(*self.current)

    def _message(self, text: str, *, ok: bool) -> None:
        self.lbl_message.setStyleSheet("color: #4caf50;" if ok else "color: #d9534f;")
        self.lbl_message.setText(i18n.problem(text))
