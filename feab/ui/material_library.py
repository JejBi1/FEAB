"""The material library window (menu Materials): the built-in library (`list_materials`) in a table to search and filter
(a part of the name, W.Nr., ASTM, CSN, JIS ... designation; a group), the details of one entry (properties, source, the
designations by other standards, Re / Rm by them) and the chosen entries side by side (`compare_materials`). "Add to
project" puts the chosen entries into the project (`add_library_material`). The window only shows: what the library
holds and how entries compare is decided by `feab.model.library` behind the session commands."""
from __future__ import annotations

import html
import re

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (QAbstractItemView, QComboBox, QDialog, QDialogButtonBox, QHBoxLayout, QHeaderView, QLabel,
                               QLineEdit, QSplitter, QTableWidget, QTableWidgetItem, QTabWidget, QTextBrowser, QVBoxLayout,
                               QWidget)

from feab.model.library import search_key, search_text
from feab.ui.i18n import language, phrase, tr
from feab.ui.richtext import RichDelegate, RichHeader, symbol_html
from feab.ui.tips import tip_html

# property -> (label, factor from the units of Material to the shown unit, shown unit)
SHOWN = {"E": ("E", 1.0, "MPa"), "nu": ("nu", 1.0, ""), "rho": ("rho", 1e12, "kg/m³"), "alpha": ("alpha", 1e6, "10⁻⁶/K"),
         "k": ("lambda", 1.0, "W/(m·K)"), "cp": ("c_p", 1.0, "J/(kg·K)"), "Re": ("R_e", 1.0, "MPa"), "Rm": ("R_m", 1.0, "MPa")}
COLUMNS = ("name", "group", "W.Nr.", "E", "Re", "Rm", "rho")
SECTIONS = {"designation": "Designation by standard", "property": "Properties", "standard": "Re / Rm by the standard of the grade"}

# the Czech words in the names, notes and sources of the ČSN steels, for the English window
CZECH = {"přibližně": "approximately", "neověřeno": "not verified", "nejbližší v": "the nearest in", "nejbližší": "the nearest",
         "blízká": "near",
         "TŽ AISI neuvádí": "TŽ gives no AISI", "zdroj neuvádí": "not given by the source", "uvádí": "gives", "dle": "after",
         "také": "also",
         "neuvedeno": "not given", "výkovky": "forgings", "tyče": "bars", "tyč válcovanou za tepla": "hot rolled bar",
         "ploché výrobky": "flat products",
         "ploché": "flat products", "plech": "plate", "odděleně litá zkušební tyč": "separately cast test bar",
         "tloušťka stěny": "wall thickness",
         "až": "to", "i více": "and more", "letecká varianta": "aircraft grade", "rozměr neuveden": "size not given",
         "list VUT pro": "sheet of VUT for",
         "prokalitelnost v oleji do": "hardenable in oil to", "zušlechtěné díly do": "quenched and tempered parts to",
         "zušlechtění do": "quenched and tempered to", "zřejmě překlep": "probably a misprint", "pro tloušťku": "for the thickness",
         "desky": "plates", "prokalitelnost tyčí do 90 mm na": "hardenable in bars to 90 mm at", "prokalitelnost": "hardenable in"}
_CZECH_RE = re.compile(r"(?<!\w)(" + "|".join(sorted(map(re.escape, CZECH), key=len, reverse=True)) + r")(?!\w)")


def shown_text(text: str) -> str:
    """A name, a designation or a note of the library in the language of the window (the name of the material in the project is the
    `id` of the entry, not this text)."""
    return _CZECH_RE.sub(lambda m: CZECH[m.group(1)], text) if language() == "en" else phrase(text)


def shown(prop: str, value) -> str:
    """A property in the unit of the window ('' when not given)."""
    if value is None or value == "":
        return ""
    v = float(f"{float(value) * SHOWN[prop][1]:.4g}")          # 4 significant digits, written without an exponent
    return f"{v:g}" if abs(v) < 1e6 else f"{v:.0f}"


def head(prop: str) -> str:
    label, _f, unit = SHOWN[prop]
    return f"{label} [{unit}]" if unit else label


class MaterialLibrary(QDialog):
    """See the module text. `compare` = open on the comparison tab."""

    def __init__(self, session, parent: QWidget | None = None, *, compare: bool = False) -> None:
        super().__init__(parent)
        self.session = session
        self.setWindowTitle(tr("Material library"))
        self.resize(1180, 720)
        data = session.run("list_materials")
        self.entries = {m["id"]: m for m in data["materials"]}
        self.added: list[str] = []
        self.edit = QLineEdit(self)
        self.edit.setPlaceholderText(tr("Search: name, W.Nr., ASTM, ČSN, JIS ..."))
        self.edit.setClearButtonEnabled(True)
        self.cmb_group = QComboBox(self)
        self.cmb_group.addItem(tr("All groups"), "")
        for grp in data["groups"]:
            self.cmb_group.addItem(tr(grp), grp)
        self.cmb_family = QComboBox(self)
        for text, code in (("All standards", ""), ("EN and others", "EN"), ("ČSN (Czech steels with states)", "ČSN")):
            self.cmb_family.addItem(tr(text), code)
        self.cmb_family.setToolTip(tip_html(tr("ČSN: each steel with its states of heat treatment (.1 normalized, .3 soft annealed, "
                                               ".6 quenched and tempered ...)")))
        top = QHBoxLayout()
        top.addWidget(self.edit, 1)
        top.addWidget(self.cmb_group)
        top.addWidget(self.cmb_family)

        self.table = QTableWidget(len(self.entries), len(COLUMNS), self)
        self.table.setHorizontalHeader(RichHeader(self.table))
        self.table.setHorizontalHeaderLabels([head(c) if c in SHOWN else tr(c.capitalize()) if c != "W.Nr." else c
                                              for c in COLUMNS])
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.verticalHeader().hide()
        for r, m in enumerate(self.entries.values()):
            cells = (shown_text(m["name"]), tr(m["group"]), shown_text(m.get("standards", {}).get("W.Nr.", m["designation"])),
                     *(m["props"].get(p) for p in COLUMNS[3:]))
            for c, v in enumerate(cells):
                it = QTableWidgetItem()
                if c >= 3:
                    it.setData(Qt.ItemDataRole.DisplayRole, float(shown(COLUMNS[c], v)) if v is not None else None)
                    it.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                else:
                    it.setText(str(v))
                if c == 0:
                    it.setData(Qt.ItemDataRole.UserRole, m["id"])
                self.table.setItem(r, c, it)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSortIndicator(-1, Qt.SortOrder.AscendingOrder)   # the order of the file (by group)
        self.table.setSortingEnabled(True)                                                 # until a header is clicked

        self.details = QTextBrowser(self)
        self.compare = QTableWidget(0, 0, self)
        self.compare.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.compare.setItemDelegate(RichDelegate(self.compare))
        self.compare.verticalHeader().hide()
        self.tabs = QTabWidget(self)
        self.tabs.addTab(self.details, tr("Details"))
        self.tabs.addTab(self.compare, tr("Compare"))
        left = QWidget(self)
        lv = QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 0, 0)
        lv.addLayout(top)
        lv.addWidget(self.table, 1)
        hint = QLabel(tr("Ctrl or Shift + click chooses more materials to compare."), left)
        hint.setObjectName("hint")
        lv.addWidget(hint)
        split = QSplitter(Qt.Orientation.Horizontal, self)
        split.addWidget(left)
        split.addWidget(self.tabs)
        split.setSizes([620, 560])
        self.note = QLabel(tr("Typical values for a first design; the equivalent grades are approximate: check the standard."),
                           self)
        self.note.setToolTip(tip_html(tr(data["note"])))                 # the whole note (units, limits of the values)
        self.note.setWordWrap(True)
        self.note.setObjectName("hint")
        self.buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close, self)
        self.btn_add = self.buttons.addButton(tr("Add to project"), QDialogButtonBox.ButtonRole.ActionRole)
        self.btn_add.clicked.connect(lambda _=False: self.add_selected())
        self.buttons.rejected.connect(self.reject)
        root = QVBoxLayout(self)
        root.addWidget(split, 1)
        root.addWidget(self.note)
        root.addWidget(self.buttons)

        self.edit.textChanged.connect(lambda _t: self.apply_filter())
        self.cmb_group.currentIndexChanged.connect(lambda _i: self.apply_filter())
        self.cmb_family.currentIndexChanged.connect(lambda _i: self.apply_filter())
        self.details.anchorClicked.connect(lambda url: self.show_entry(url.toString().removeprefix("entry:")))
        self.details.setOpenLinks(False)
        self.table.itemSelectionChanged.connect(self._update)
        self.tabs.currentChanged.connect(lambda _i: self._update())
        self.tabs.setCurrentIndex(1 if compare else 0)
        if self.entries:
            self.table.selectRow(0)
        self._update()

    # ---------------------------------------------------------------------------------------------------- table
    def apply_filter(self) -> int:
        """Show the rows of the search text and the group; returns how many are shown."""
        q, grp = search_key(self.edit.text()), self.cmb_group.currentData() or ""
        fam = self.cmb_family.currentData() or ""
        n = 0
        for r in range(self.table.rowCount()):
            m = self.entries[self.table.item(r, 0).data(Qt.ItemDataRole.UserRole)]
            text = search_text(m) + search_key(shown_text(m["name"]) + tr(m["group"]))
            hide = (bool(grp) and m["group"] != grp) or (bool(q) and q not in text) or \
                (bool(fam) and m.get("family", "EN") != fam)
            self.table.setRowHidden(r, hide)
            n += not hide
        return n

    def show_entry(self, key: str) -> None:
        """Select one entry (a link of the details: another state of a ČSN steel); the filters are reset when it is hidden."""
        rows = [r for r in range(self.table.rowCount()) if self.table.item(r, 0).data(Qt.ItemDataRole.UserRole) == key]
        if not rows:
            return
        if self.table.isRowHidden(rows[0]):
            self.edit.clear()
            self.cmb_group.setCurrentIndex(0)
            self.cmb_family.setCurrentIndex(0)
        self.table.clearSelection()
        self.table.selectRow(rows[0])
        self.table.scrollToItem(self.table.item(rows[0], 0))

    def selected(self) -> list[str]:
        """The ids of the chosen rows in the order of the table."""
        rows = sorted({i.row() for i in self.table.selectedItems()})
        return [self.table.item(r, 0).data(Qt.ItemDataRole.UserRole) for r in rows if not self.table.isRowHidden(r)]

    def select(self, keys: list[str]) -> None:
        self.table.clearSelection()
        mode = self.table.selectionMode()
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.MultiSelection)
        for r in range(self.table.rowCount()):
            if self.table.item(r, 0).data(Qt.ItemDataRole.UserRole) in keys:
                self.table.selectRow(r)
        self.table.setSelectionMode(mode)

    # ---------------------------------------------------------------------------------------------------- views
    def _update(self) -> None:
        """Fill only the tab that is shown (the other is filled when it is opened)."""
        keys = self.selected()
        self.btn_add.setEnabled(bool(keys))
        if self.tabs.currentIndex() == 0:
            self.details.setHtml(self.details_html(keys[0]) if keys else "")
        else:
            self.fill_compare(keys)

    def details_html(self, key: str) -> str:
        m = self.entries[key]
        e = html.escape
        rows = "".join(f"<tr><td>{symbol_html(head(p))}</td><td align='right'><b>{shown(p, v)}</b></td></tr>"
                       for p, v in ((p, m["props"].get(p)) for p in SHOWN) if v is not None)
        std = "".join(f"<tr><td>{e(tr(k))}</td><td><b>{e(shown_text(v))}</b></td></tr>" for k, v in m.get("standards", {}).items())
        vals = "".join(f"<tr><td>{e(v['standard'])}</td><td align='right'>{v['Re']:g}</td><td align='right'>{v['Rm']:g}</td>"
                       f"<td>{e(shown_text(v.get('note', '')))}</td></tr>" for v in m.get("standard_values", []))
        out = [f"<h3>{e(shown_text(m['name']))}</h3><p>{e(tr(m['group']))} · {e(shown_text(m['designation']))}</p>"]
        csn = m.get("csn")
        if csn:
            lang = language()
            pick = lambda d: (d or {}).get(lang) or (d or {}).get("en", "")
            out.append(f"<p><b>{e(tr('State'))} {e(csn['state'])}</b>: {e(pick(csn['state_text']))}</p>")
            for label, text in ((tr("Use"), pick(csn.get("use"))), (tr("Weldability"), pick(csn.get("weldability")))):
                if text:
                    out.append(f"<p><b>{e(label)}</b>: {e(text)}</p>")
            if csn.get("HB_max"):
                out.append(f"<p>HB max: <b>{csn['HB_max']:g}</b></p>")
            states = []
            for v in csn["variants"]:
                o = self.entries.get(v)
                if o is None:
                    continue
                cur = v == key
                link = f"<b>{e(o['csn']['state'])}</b>" if cur else f"<a href='entry:{e(v)}'>{e(o['csn']['state'])}</a>"
                states.append(f"<tr><td>{link}</td><td>{e(pick(o['csn']['state_text']))}</td>"
                              f"<td align='right'>{shown('Re', o['props']['Re'])}</td>"
                              f"<td align='right'>{shown('Rm', o['props']['Rm'])}</td>"
                              f"<td>{e(shown_text(o['standard_values'][0]['note']))}</td></tr>")
            out.append(f"<h4>{e(tr('States of the steel (supplementary number of ČSN)'))}</h4>"
                       f"<table cellspacing='0' cellpadding='3'><tr><th></th><th align='left'>{e(tr('State'))}</th>"
                       f"<th>R<sub>e</sub> [MPa]</th><th>R<sub>m</sub> [MPa]</th><th></th></tr>{''.join(states)}</table>")
            rel = csn.get("related")
            if rel and rel in self.entries:
                out.append(f"<p>{e(tr('Nearest EN grade in the library'))}: <a href='entry:{e(rel)}'>{e(rel)}</a></p>")
        out.append(f"<h4>{e(tr('Properties'))}</h4><table cellspacing='0' cellpadding='3'>{rows}</table>")
        if std:
            out.append(f"<h4>{e(tr('Designation by standard'))}</h4><table cellspacing='0' cellpadding='3'>{std}</table>")
        if vals:
            out.append(f"<h4>{symbol_html(tr('Re / Rm by the standard of the grade'))}</h4><table cellspacing='0' cellpadding='3'>"
                       f"<tr><th align='left'>{e(tr('Standard'))}</th><th>R<sub>e</sub></th><th>R<sub>m</sub></th>"
                       f"<th></th></tr>{vals}</table>")
        out.append(f"<p style='color: gray'>{e(tr('Source'))}: {e(m['source'] if language() == 'en' else phrase(m['source']))}</p>")
        return "".join(out)

    def fill_compare(self, keys: list[str]) -> None:
        """The chosen entries side by side (`compare_materials`): a heading row per section, then its rows."""
        t = self.compare
        t.clear()
        t.clearSpans()
        if not keys:
            t.setRowCount(0)
            t.setColumnCount(0)
            return
        out = self.session.run("compare_materials", keys=keys)
        t.setColumnCount(1 + len(out["materials"]))
        t.setHorizontalHeaderLabels(["", *map(shown_text, out["materials"])])
        rows: list[tuple[str, list[str], bool]] = []
        section = ""
        for row in out["rows"]:
            if row["section"] != section:
                section = row["section"]
                rows.append((tr(SECTIONS[section]), [], True))
            if section == "property":
                rows.append((head(row["label"]), [shown(row["label"], v) for v in row["values"]], False))
            else:
                rows.append((tr(row["label"]), [shown_text(str(v)) for v in row["values"]], False))
        t.setRowCount(len(rows))
        for r, (label, values, heading) in enumerate(rows):
            it = QTableWidgetItem(label)
            if heading:
                f = it.font()
                f.setBold(True)
                it.setFont(f)
                t.setSpan(r, 0, 1, t.columnCount())
            t.setItem(r, 0, it)
            for c, v in enumerate(values, 1):
                cell = QTableWidgetItem(v)
                cell.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                t.setItem(r, c, cell)
        t.resizeColumnsToContents()

    # ---------------------------------------------------------------------------------------------------- add
    def add_selected(self) -> list[str]:
        """Add the chosen entries to the project (named by their ids); returns the names added."""
        for k in self.selected():
            self.added.append(self.session.run("add_library_material", key=k)["name"])
        return self.added
