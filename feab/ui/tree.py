"""The model tree: geometry, parts, materials, selections, meshes and the analyses with their cases, supports, loads,
connections, probes, links and results; columns name / kind / state; a context menu that edits, renames, duplicates and
deletes through the session commands.

`ModelTree(session)` is a widget (it holds a `QTreeWidget` as `.view`). Every item is addressed by `(kind, key)`:

    kind            key
    geometry        ""                    parts / materials / selections / coordinate_systems / meshes / analyses (groups) ""
    part            part name             material, selection, csys, mesh, analysis                          name
    supports / loads / connections / probes / links / results (groups of an analysis)                       analysis name
    support, connection, probe              (analysis, index)         load     (analysis, case, index)
    case                                    (analysis, case)          link     (analysis, role)
    result                                  (analysis, case)

Signals: `activated(kind, key)` (the current item changed), `editRequested(kind, key)` (double click, Enter, menu),
`addRequested(kind, key)` (menu of a group: kind = material, selection, mesh, analysis, support, load, connection, probe),
`modified(action, kind, key)` (the tree ran a session command: remove, rename, duplicate), `error(message)`.
With `act_directly=False` the tree runs nothing itself: it emits `deleteRequested`, `renameRequested`, `duplicateRequested`
(kind, key) and the owner decides.
"""
from __future__ import annotations

from typing import Any, Callable

from PySide6.QtCore import QPoint, Qt, Signal
from PySide6.QtGui import QBrush, QColor
from PySide6.QtWidgets import (
    QAbstractItemView, QHeaderView, QInputDialog, QMenu, QTreeWidget, QTreeWidgetItem, QVBoxLayout, QWidget,
)

from feab import modules
from feab.app.preview import cached_preview_of
from feab.app.session import CommandError, Session
from feab.model import DEFAULT_MESH, SchemaError, dump, field_role
from feab.model.schema import InactiveFeature
from feab.ui.dialogs import QMessageBox                    # plain text: names come from project files
from feab.ui.i18n import enum_title, problem, role_title, sentence, tr
from feab.ui.result_names import case_text
from feab.ui.richtext import literal
from feab.ui.tips import kind_title

ROLE = Qt.ItemDataRole.UserRole
NAME_SHARE = 0.6                     # of the width of the columns Name and Kind
STATE_TEXT = {"up_to_date": "solved", "needs_update": "stale", "failed": "error", "input_missing": "incomplete"}
STATE_COLOR = {"solved": "#4caf50", "meshed": "#4caf50", "ok": "", "stale": "#e0a030", "not meshed": "#e0a030", "incomplete": "#e0a030",
               "error": "#e05555"}
EDITABLE = {"material", "selection", "csys", "mesh", "analysis", "support", "load", "connection", "probe", "part", "case"}
RENAMABLE = {"material", "selection", "csys", "mesh", "analysis", "case", "connection", "probe"}
DUPLICABLE = {"material", "selection", "mesh", "analysis"}
DELETABLE = {"material", "selection", "csys", "mesh", "analysis", "support", "load", "connection", "probe", "case", "link"}
ADD_KIND = {"materials": "material", "selections": "selection", "coordinate_systems": "csys", "meshes": "mesh", "analyses": "analysis",
            "supports": "support",
            "loads": "load", "connections": "connection", "probes": "probe"}
LABEL = {"material": "material", "selection": "selection", "csys": "coordinate system", "mesh": "mesh", "analysis": "analysis", "support": "support",
         "load": "load", "connection": "connection", "probe": "probe", "case": "load case"}


def add_text(group: str) -> str:
    """The menu entry (English) that adds an item to a group of the tree: "Add coordinate system..."."""
    return f"Add {LABEL[ADD_KIND[group]]}..."


class _View(QTreeWidget):
    keyPressed = Signal(int)
    clickedAgain = Signal(object)               # a left click on the item that was the current one before
    resized = Signal()

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._before: QTreeWidgetItem | None = None
        self.itemClicked.connect(lambda it, _c: self.clickedAgain.emit(it) if it is self._before else None)

    def resizeEvent(self, e) -> None:
        super().resizeEvent(e)
        self.resized.emit()

    def mousePressEvent(self, e) -> None:
        self._before = self.currentItem()
        super().mousePressEvent(e)

    def keyPressEvent(self, e) -> None:
        self.keyPressed.emit(e.key())
        super().keyPressEvent(e)


def _target(f: Any) -> str:
    """What a feature points at, for its row: the first selection / node / member / source of it, else its name."""
    for k in ("selection", "head", "slave", "node", "member", "source", "name"):
        v = getattr(f, k, "")
        if v:
            return str(v)
    for k in ("selections", "members", "parts"):
        v = getattr(f, k, None)
        if v:
            return ", ".join(map(str, v))
    return ""


class ModelTree(QWidget):
    activated = Signal(str, object)
    editRequested = Signal(str, object)
    addRequested = Signal(str, object)
    deleteRequested = Signal(str, object)
    renameRequested = Signal(str, object)
    duplicateRequested = Signal(str, object)
    modified = Signal(str, str, object)
    error = Signal(str)

    def __init__(self, session: Session, parent: QWidget | None = None, *, act_directly: bool = True) -> None:
        super().__init__(parent)
        self.session = session
        self.act_directly = act_directly
        self.renamed_to = ""                            # the new name of the last rename (signal modified)
        # the questions are attributes so a test (or another front end) can answer them without a dialog
        self.ask_text: Callable[[str, str, str], str | None] = self._ask_text
        self.ask_yes: Callable[[str, str], bool] = self._ask_yes
        self.report: Callable[[str], None] = self._report
        self._seen: set[tuple] = set()
        self.view = _View(self)
        self.view.setColumnCount(3)
        self.view.setHeaderLabels([tr("Name"), tr("Kind"), tr("State")])
        self.view.setUniformRowHeights(True)
        self.view.setIndentation(14)
        self.view.setTextElideMode(Qt.TextElideMode.ElideMiddle)
        self.view.setWordWrap(False)
        self.view.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self.view.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.view.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        hdr = self.view.header()
        hdr.setStretchLastSection(False)
        hdr.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)           # long names are elided in the middle, not cut
        hdr.setSectionResizeMode(1, QHeaderView.ResizeMode.Fixed)             # `_fit_columns`
        hdr.setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)
        hdr.setMinimumSectionSize(40)
        self.view.resized.connect(self._fit_columns)
        self.view.itemExpanded.connect(lambda _it: self._fit_columns())
        self.view.itemCollapsed.connect(lambda _it: self._fit_columns())
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.view)
        self.setMinimumWidth(240)
        self.view.currentItemChanged.connect(self._on_current)
        self.view.clickedAgain.connect(lambda it: self._on_current(it, None))        # its form comes back after another one
        self.view.itemDoubleClicked.connect(lambda it, _c: self._edit(it))
        self.view.customContextMenuRequested.connect(self._menu)
        self.view.keyPressed.connect(self._key)
        self.refresh()

    # ---------------------------------------------------------------- building
    def _fit_columns(self) -> None:
        """The column Kind takes what its texts need, but the names keep `NAME_SHARE` of the width: in a narrow panel a long kind is
        elided, not the names."""
        v = self.view
        room = v.viewport().width() - v.header().sectionSize(2)
        need = max(v.sizeHintForColumn(1), v.header().sectionSizeHint(1))
        v.header().resizeSection(1, max(min(need, int(room * (1 - NAME_SHARE))), v.header().minimumSectionSize()))

    def refresh(self) -> None:
        """Rebuild the tree from the session (what is open stays open, the current item stays current)."""
        expanded = {self._tag(it) for it in self._items() if it.isExpanded()}
        current = self.current()
        v = self.view
        v.blockSignals(True)
        v.clear()
        p = self.session.project_data()
        st = self.session.run("status")
        states = {n: a["state"] for n, a in st["analyses"].items()}
        sel_names = {s.name for s in p.selections}

        g = dump(p.geometry)
        self._add(v, "geometry", "", tr("Geometry"), enum_title(g["kind"], "kind"), "",
                  detail=tr("{n} box(es)", n=len(g["boxes"])) if g["kind"] == "boxes" else g["path"])

        names = next((m.part_names for m in (self.session.cached_mesh(n) for n in p.mesh_names()) if m is not None), [])
        if not names and (seen := cached_preview_of(self.session)) is not None:       # not meshed yet: the parts of the picture
            names = seen.part_names
        names = [*names, *(x for x in p.ignored_parts if x not in names)]       # an ignored part is not in the mesh
        parts = self._group(v, "parts", "Parts", count=len(names))
        for pn in names:
            th = p.shell_thickness.get(pn)
            mat = p.assignment.get(pn) or p.default_material or "-"
            state = "ignored" if pn in p.ignored_parts else "hidden" if pn in p.hidden_parts else ""
            self._add(parts, "part", pn, pn, mat, state, detail=tr("material {name}", name=mat)
                      + (", " + tr("thickness {t} mm", t=f"{th:g}") if th else "") + (f", {tr(state)}" if state else ""))

        mats = self._group(v, "materials", "Materials", count=len(p.materials))
        for m in p.materials:
            self._add(mats, "material", m.name, m.name, f"E {m.E:g}", "", detail=f"E = {m.E:g} MPa, ν = {m.nu:g}")

        sels = self._group(v, "selections", "Selections", count=len(p.selections))
        for s in p.selections:
            self._add(sels, "selection", s.name, s.name, tr("{n} face(s)", n=len(s.faces)) if s.faces else tr("rule"), "")

        css = self._group(v, "coordinate_systems", "Coordinate systems", count=len(p.coordinate_systems))
        for c in p.coordinate_systems:
            self._add(css, "csys", c.name, c.name, enum_title(c.kind, "kind"), "",
                      detail=tr("origin {o}, z {z}, x {x}", o=tuple(c.origin), z=tuple(c.z), x=tuple(c.x)))

        meshes = self._group(v, "meshes", "Meshes", count=len(p.mesh_names()))
        for mn in p.mesh_names():
            cm = self.session.cached_mesh(mn)
            users = [a.name for a in p.analyses if a.mesh == mn]
            self._add(meshes, "mesh", mn, mn, tr("size {h}", h=f"{p.mesh_settings(mn).size:g}"),
                      "meshed" if cm is not None else "not meshed",
                      detail=(tr("{n} nodes", n=cm.n_nodes) + "; " if cm is not None else "")
                      + "".join(sentence(x) + "; " for x in (cm.notes if cm is not None else []))
                      + (tr("used by {names}", names=", ".join(users)) if users else tr("not used by any analysis")))

        anas = self._group(v, "analyses", "Analyses", count=len(p.analyses))
        for a in p.analyses:
            state = STATE_TEXT.get(states.get(a.name, ""), states.get(a.name, ""))
            ait = self._add(anas, "analysis", a.name, a.name, enum_title(a.type), state,
                            detail=tr("{type} on the mesh {mesh}", type=enum_title(a.type), mesh=a.mesh)
                            + (f"; {tr('error')}: {problem(self.session.failure(a.name))}" if state == "error" else ""))
            self._analysis(ait, a, sel_names, state)

        for it in self._items():
            tag = self._tag(it)
            if tag not in self._seen:
                self._seen.add(tag)
                it.setExpanded(True)
            elif tag in expanded:
                it.setExpanded(True)
        if current is not None:
            self.select(*current)
        v.blockSignals(False)
        self._fit_columns()

    def _analysis(self, ait: QTreeWidgetItem, a, sel_names: set[str], state: str) -> None:
        name = a.name
        p_modules = self.session.project_data().modules

        def check(f) -> tuple[str, str]:
            """('ok' | 'error', the reason) of a feature: a selection it names must exist, its optional module
            must be there."""
            if isinstance(f, InactiveFeature):
                return "error", tr("inactive") + ": " + modules.missing_text(repr(f.KIND), p_modules.get(f.KIND, ""))
            bad = []
            for fld in f.__dataclass_fields__:
                role, val = field_role(fld), getattr(f, fld)
                if role == "selection" and val and val not in sel_names:
                    bad.append(tr("unknown selection {name!r}", name=val))
                elif role == "selections":
                    bad += [tr("unknown selection {name!r}", name=x) for x in val if x not in sel_names]
            return ("error", "; ".join(bad)) if bad else ("ok", "")

        def row(parent, kind: str, key: tuple, f) -> None:
            """The row of a feature: what it is and where ("Fixed support → Root"); its name in the commands is in the tool tip."""
            state, why = check(f)
            title, target = kind_title(f.KIND), _target(f)
            self._add(parent, kind, key, f"{title} → {target}" if target else title, tr(kind), state,
                      detail="\n".join(x for x in (why, tr("Name in commands: {name}", name=f.KIND)) if x))

        if a.links:
            grp = self._group(ait, "links", "Links", name, len(a.links))
            for role, src in a.links.items():
                self._add(grp, "link", (name, role), role_title(role), src, "ok", detail=f"{role_title(role)} ← {src}")
        for kind, attr, title in (("support", "supports", "Supports"), ("connection", "connections", "Connections"),
                                  ("probe", "probes", "Probes")):
            items = getattr(a, attr)
            if not items:
                continue
            grp = self._group(ait, attr, title, name, len(items))
            for i, f in enumerate(items):
                row(grp, kind, (name, i), f)
        if a.cases:
            grp = self._group(ait, "loads", "Load cases", name, len(a.cases))
            for c in a.cases:
                cit = self._add(grp, "case", (name, c.name), c.name, tr("{n} load(s)", n=len(c.loads)), "")
                for i, f in enumerate(c.loads):
                    row(cit, "load", (name, c.name, i), f)
        if state == "solved":
            res = self.session.results(name)
            cases = list(getattr(res, "case_names", None) or [])
            grp = self._group(ait, "results", "Results", name, len(cases) or 1)
            for c in cases or [""]:
                self._add(grp, "result", (name, c), case_text(c) or tr("Results"), tr("result"), "solved")

    def _group(self, parent, kind: str, title: str, key: Any = "", count: int = 0) -> QTreeWidgetItem:
        """A group row (bold) with the number of its items in the column Kind."""
        it = self._add(parent, kind, key, tr(title), str(count), "")
        f = it.font(0)
        f.setBold(True)
        it.setFont(0, f)
        return it

    def _add(self, parent, kind: str, key: Any, text: str, kindtext: str, state: str, detail: str = "") -> QTreeWidgetItem:
        it = QTreeWidgetItem(parent, [text, kindtext, tr(state)])        # the colour goes by the English state
        it.setData(0, ROLE, (kind, key))
        tip = literal(f"{text}" + (f"\n{detail}" if detail else ""))        # a name that looks like HTML is not HTML
        for c in range(3):
            it.setToolTip(c, tip if c != 1 or not kindtext else literal(f"{kindtext}\n{text}" + (f"\n{detail}" if detail else "")))
        col = STATE_COLOR.get(state, "")
        if col:
            it.setForeground(2, QBrush(QColor(col)))
        if state == "error":
            it.setForeground(0, QBrush(QColor(STATE_COLOR["error"])))
        return it

    def _items(self) -> list[QTreeWidgetItem]:
        out, stack = [], [self.view.topLevelItem(i) for i in range(self.view.topLevelItemCount())]
        while stack:
            it = stack.pop(0)
            out.append(it)
            stack += [it.child(i) for i in range(it.childCount())]
        return out

    @staticmethod
    def _tag(it: QTreeWidgetItem) -> tuple:
        kind, key = it.data(0, ROLE) or ("", "")
        return (kind, tuple(key) if isinstance(key, (list, tuple)) else key)

    # ---------------------------------------------------------------- selection
    def current(self) -> tuple[str, Any] | None:
        it = self.view.currentItem()
        return tuple(it.data(0, ROLE)) if it is not None and it.data(0, ROLE) else None

    def select(self, kind: str, key: Any) -> bool:
        """Make the item the current one (without the signal `activated`); False when it is not in the tree."""
        want = (kind, tuple(key) if isinstance(key, (list, tuple)) else key)
        for it in self._items():
            if self._tag(it) == want:
                blocked = self.view.blockSignals(True)
                self.view.setCurrentItem(it)
                self.view.blockSignals(blocked)
                return True
        return False

    def item_texts(self, kind: str, key: Any) -> list[str] | None:
        """[name, kind, state] of an item (for tests and the status bar), None when missing."""
        want = (kind, tuple(key) if isinstance(key, (list, tuple)) else key)
        for it in self._items():
            if self._tag(it) == want:
                return [it.text(0), it.text(1), it.text(2)]
        return None

    def _on_current(self, cur: QTreeWidgetItem | None, _prev) -> None:
        if cur is not None and cur.data(0, ROLE):
            kind, key = cur.data(0, ROLE)
            self.activated.emit(kind, key)

    def _edit(self, it: QTreeWidgetItem | None) -> None:
        if it is not None and it.data(0, ROLE):
            kind, key = it.data(0, ROLE)
            if kind in EDITABLE:
                self.editRequested.emit(kind, key)

    def _key(self, key: int) -> None:
        cur = self.current()
        if cur is None:
            return
        if key == Qt.Key.Key_Delete and cur[0] in DELETABLE:
            self.delete_item(*cur)
        elif key == Qt.Key.Key_F2 and cur[0] in RENAMABLE:
            self.rename_item(*cur)
        elif key in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
            self._edit(self.view.currentItem())

    # ---------------------------------------------------------------- context menu
    def _menu(self, pos: QPoint) -> None:
        it = self.view.itemAt(pos)
        if it is None or not it.data(0, ROLE):
            return
        menu = self.build_menu(*it.data(0, ROLE))
        if not menu.isEmpty():
            menu.exec(self.view.viewport().mapToGlobal(pos))

    def build_menu(self, kind: str, key: Any) -> QMenu:
        """The context menu of an item: Edit / Rename / Duplicate / Delete as far as they apply, "Add ..." on a group."""
        menu = QMenu(self)
        for text, ok, fn in (("Edit...", kind in EDITABLE, lambda: self.editRequested.emit(kind, key)),
                             ("Rename...", self._renamable(kind, key), lambda: self.rename_item(kind, key)),
                             ("Duplicate", kind in DUPLICABLE, lambda: self.duplicate_item(kind, key)),
                             ("Delete", self._deletable(kind, key), lambda: self.delete_item(kind, key))):
            if ok:
                menu.addAction(text, fn)
        if kind in ADD_KIND:
            menu.addAction(tr(add_text(kind)), lambda: self.addRequested.emit(ADD_KIND[kind], key))
        if kind == "part":                                     # hide / ignore without editing the geometry
            p = self.session.project_data()
            now = "ignored" if key in p.ignored_parts else "hidden" if key in p.hidden_parts else "shown"
            for text, state in (("Show", "shown"), ("Hide", "hidden"), ("Ignore (do not mesh or solve)", "ignored")):
                if state != now:
                    menu.addAction(text, lambda s=state: self.set_part_state(key, s))
        return menu

    def set_part_state(self, part: str, state: str) -> None:
        """Show, hide or ignore a part (`set_part_state`) and redraw the tree."""
        self.session.run("set_part_state", part=part, state=state)
        self.refresh()
        self.modified.emit("part_state", "part", part)

    @staticmethod
    def _renamable(kind: str, key: Any) -> bool:
        return kind in RENAMABLE and not (kind == "mesh" and key == DEFAULT_MESH)

    def _deletable(self, kind: str, key: Any) -> bool:
        return kind in DELETABLE and not (kind == "mesh" and key == DEFAULT_MESH)

    # ---------------------------------------------------------------- actions through the session
    def _title(self, kind: str, key: Any) -> str:
        """The name of an item as a person reads it ('"Force" of the case 'Down'')."""
        if kind in ("material", "selection", "csys", "mesh", "analysis"):
            return f"{tr(LABEL[kind])} {key!r}"
        a = self.session.project_data().analysis(key[0]) if isinstance(key, tuple) and key else None
        if kind == "case":
            return tr("load case {case!r} of {analysis!r}", case=key[1], analysis=key[0])
        if kind == "link":
            return tr("link {role!r} of {analysis!r}", role=key[1], analysis=key[0])
        if a is not None and kind in ("support", "connection", "probe"):
            return tr('"{kind}" of {analysis!r}', kind=kind_title(getattr(a, kind + "s")[key[1]].KIND), analysis=key[0])
        if a is not None and kind == "load":
            load = next(c for c in a.cases if c.name == key[1]).loads[key[2]]
            return tr('"{kind}" of the case {case!r}', kind=kind_title(load.KIND), case=key[1])
        return f"{kind} {key!r}"

    def _feature_name(self, kind: str, key: tuple) -> str:
        a = self.session.project_data().analysis(key[0])
        return str(getattr(getattr(a, kind + "s")[key[1]], "name", "") or "")

    def delete_item(self, kind: str, key: Any, *, confirm: bool = True) -> bool:
        """Remove an item with its session command, after a question. An item that other things use is refused by the command
        with the list of the users: the tree shows it and asks whether to remove those too (force). True when removed."""
        if not self.act_directly:
            self.deleteRequested.emit(kind, key)
            return False
        if not self._deletable(kind, key):
            return False
        try:
            title = self._title(kind, key)
            if confirm and not self.ask_yes(tr("Delete"), tr("Delete the {what}?", what=title)):
                return False
            cmd, args = self._delete_command(kind, key)
            try:
                self.session.run(cmd, **args)
            except CommandError as e:
                if "force=true" not in str(e):
                    raise
                why = problem(e).removeprefix(f"{cmd}: ").split(" (force")[0]
                if not self.ask_yes(tr("Delete"), why + "\n\n" + tr("Delete it with those anyway?")):
                    return False
                self.session.run(cmd, **args, force=True)
        except (CommandError, SchemaError, KeyError, IndexError) as e:
            self._fail(str(e))
            return False
        self.refresh()
        self.modified.emit("delete", kind, key)
        return True

    @staticmethod
    def _delete_command(kind: str, key: Any) -> tuple[str, dict]:
        if kind in ("material", "selection", "analysis", "mesh"):
            return f"remove_{kind}", {"name": key}
        if kind == "csys":
            return "remove_coordinate_system", {"name": key}
        if kind == "case":
            return "remove_feature", {"analysis": key[0], "domain": "case", "in_case": key[1]}
        if kind == "link":
            return "link_analysis", {"analysis": key[0], "role": key[1], "source": ""}
        if kind == "load":
            return "remove_feature", {"analysis": key[0], "domain": "load", "in_case": key[1], "index": key[2]}
        return "remove_feature", {"analysis": key[0], "domain": kind, "index": key[1]}

    def rename_item(self, kind: str, key: Any, new_name: str | None = None) -> bool:
        """Rename an item (a question for the new name unless `new_name` is given); the command rewrites every reference."""
        if not self.act_directly:
            self.renameRequested.emit(kind, key)
            return False
        if not self._renamable(kind, key):
            return False
        try:
            old, analysis = key, ""
            if kind == "case":
                analysis, old = key
            elif kind in ("connection", "probe"):
                analysis, old = key[0], self._feature_name(kind, key)
                if not old:
                    raise CommandError(tr("this item has no name: give it one in its form"))
            new = new_name if new_name is not None else self.ask_text(
                tr("Rename"), tr("New name of the {what}:", what=self._title(kind, key)), old)
            if not new or new == old:
                return False
            self.session.run("rename", kind=kind, name=old, new_name=new, analysis=analysis)
        except (CommandError, SchemaError, KeyError, IndexError) as e:
            self._fail(str(e))
            return False
        self.refresh()
        self.renamed_to = new
        self.modified.emit("rename", kind, key)
        return True

    def duplicate_item(self, kind: str, key: Any) -> str | None:
        """Copy a material, selection, mesh or analysis under a new name (`<name> copy`); returns the new name."""
        if not self.act_directly:
            self.duplicateRequested.emit(kind, key)
            return None
        if kind not in DUPLICABLE:
            return None
        p = self.session.project_data()
        taken = {"material": [m.name for m in p.materials], "selection": [s.name for s in p.selections],
                 "mesh": p.mesh_names(), "analysis": [a.name for a in p.analyses]}[kind]
        new, n = f"{key} copy", 1
        while new in taken:
            n += 1
            new = f"{key} copy {n}"
        try:
            if kind == "analysis":
                self.session.run("duplicate_analysis", name=key, new_name=new)
            elif kind == "material":
                self.session.run("add_material", name=new, **{k: v for k, v in dump(p.material(key)).items() if k != "name"})
            elif kind == "selection":
                self.session.run("add_selection", name=new, **{k: v for k, v in dump(p.selection(key)).items() if k != "name"})
            else:
                self.session.run("add_mesh", name=new, copy_from=key)
        except (CommandError, SchemaError) as e:
            self._fail(str(e))
            return None
        self.refresh()
        self.select(kind, new)
        self.modified.emit("duplicate", kind, new)
        return new

    # ---------------------------------------------------------------- dialogs (replaceable)
    def _fail(self, msg: str) -> None:
        self.error.emit(problem(msg))
        self.report(msg)

    def _report(self, msg: str) -> None:
        QMessageBox.warning(self, "FEAB", msg)

    def _ask_text(self, title: str, label: str, text: str) -> str | None:
        v, ok = QInputDialog.getText(self, title, literal(label), text=text)
        return v.strip() if ok else None

    def _ask_yes(self, title: str, text: str) -> bool:
        return QMessageBox.question(self, title, text) == QMessageBox.StandardButton.Yes
