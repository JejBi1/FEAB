"""Result panel: the numbers of a solved analysis as tables (instead of the raw JSON summary).

Tabs: Extremes (min / max of every field per case), Reactions (reactions of the supports and the equilibrium check), Safety
(largest von Mises stress per part against Re / Rm of its material), Modes (frequencies / load factors and effective masses),
Load path (the states of an arc-length or nonlinear static analysis: load factor, largest |u|, convergence, limit points)
and Warnings (the solver warnings). Tabs without content are hidden. The data come from the session command
`result_overview` (`feab.app.results_api`); `ResultsPanel.load(session, analysis)` runs it, `set_overview(dict)` shows any
such dict.

Selecting a row emits `caseSelected(case index)` (also `modeSelected(mode index)` in the modes table and `fieldSelected(name)`
in the extremes table) so the viewer can show that case / mode / field. A click on the node of a maximum emits `placeChosen`:
the node and its elements are shown in the model."""
from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QBrush, QColor, QGuiApplication
from PySide6.QtWidgets import (QAbstractItemView, QHeaderView, QLabel, QPlainTextEdit, QTableWidget, QTableWidgetItem,
                               QTabWidget, QVBoxLayout, QWidget)

from feab.ui.i18n import enum_title, problem, tr
from feab.ui.result_names import case_text, quantity_text
from feab.ui.richtext import RichHeader

_RED, _AMBER, _GREEN = QColor(200, 60, 50), QColor(205, 150, 30), QColor(60, 150, 80)
PATH_HEADERS = {"arc": ["State", "Load factor", "Max |u| [mm]", "Negative pivots", "Limit point"],
                "steps": ["Step", "Load case", "Load factor", "Max |u| [mm]", "Increments", "Iterations", "Cutbacks"]}
NODE_COLUMN = 4              # of the table of the extremes
SAFETY_WARN = 1.5            # a safety factor below this is amber, below 1 red
SINGULARITY_NOTE = ("Peak stresses at supports, sharp inner corners and point loads are singularities: they grow with the mesh "
                    "refinement. Judge the safety on the stress away from them (hot spots / refined mesh).")


def fmt(x, digits: int = 5) -> str:
    """A number for a table cell ('-' for None / NaN)."""
    if x is None:
        return "-"
    try:
        if x != x:
            return "-"
        return f"{x:.{digits}g}"
    except (TypeError, ValueError):
        return str(x)


def _table(headers: list[str]) -> QTableWidget:
    t = QTableWidget(0, len(headers))
    t.setHorizontalHeader(RichHeader(t))                          # "Re [MPa]" with a subscript
    t.setHorizontalHeaderLabels([tr(h) for h in headers])
    t.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
    t.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
    t.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
    t.verticalHeader().setVisible(False)
    t.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
    t.horizontalHeader().setStretchLastSection(False)
    return t


def _item(text: str, *, right: bool = False, color: QColor | None = None, tip: str = "") -> QTableWidgetItem:
    """A table cell (also of `feab.ui.calc_result`): right aligned, coloured text, a tool tip."""
    it = QTableWidgetItem(text)
    if right:
        it.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
    if color is not None:
        it.setForeground(QBrush(color))
    if tip:
        it.setToolTip(tip)
    return it


def as_link(item: QTableWidgetItem, tip: str) -> QTableWidgetItem:
    """A number of a node or an element that a click shows in the model."""
    font = item.font()
    font.setUnderline(True)
    item.setFont(font)
    item.setForeground(QGuiApplication.palette().link())
    item.setToolTip(tip)
    return item


def _fill(table: QTableWidget, rows: list[list]) -> None:
    """rows of cells: str, (str, QColor) for a coloured cell, or a ready item; numeric-looking cells are right aligned."""
    table.setRowCount(len(rows))
    for r, row in enumerate(rows):
        for c, cell in enumerate(row):
            text, color = cell if isinstance(cell, tuple) else (cell, None)
            table.setItem(r, c, cell if isinstance(cell, QTableWidgetItem) else
                          _item(text, right=c > 0 and text[:1] in "-0123456789", color=color))


def _coded(code: str, name_of) -> QTableWidgetItem:
    """A cell with the name of a field or a case; the code stays in it (`_code`)."""
    it = _item(name_of(code))
    it.setData(Qt.ItemDataRole.UserRole, code)
    return it


def _code(item: QTableWidgetItem) -> str:
    return item.data(Qt.ItemDataRole.UserRole) or item.text()


class ResultsPanel(QWidget):
    """Tables of a result; see the module text."""

    caseSelected = Signal(int)
    modeSelected = Signal(int)
    fieldSelected = Signal(str)
    placeChosen = Signal(object, bool)          # the node of a maximum: {'node', 'time_s'}, zoom to it

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._cases: list[str] = []
        self._overview: dict = {}
        self.lbl_status = QLabel("No result.")
        self.lbl_status.setWordWrap(True)
        self.lbl_status.setTextFormat(Qt.TextFormat.PlainText)       # "<analysis>: ...": names come from the project file
        self.tabs = QTabWidget()

        self.tbl_extremes = _table(["Case", "Field", "Min", "Max", "Max at node", "Max at time [s]"])
        self.tbl_extremes.itemSelectionChanged.connect(self._on_extremes)
        self.tbl_extremes.cellClicked.connect(lambda row, col: self._on_node(row) if col == NODE_COLUMN else None)
        self.tbl_extremes.cellDoubleClicked.connect(lambda row, _col: self._on_node(row, True))
        self.tbl_reactions = _table(["Case", "Support", "Fx / Q", "Fy", "Fz", "Mx", "My", "Mz"])
        self.tbl_reactions.itemSelectionChanged.connect(lambda: self._emit_case(self.tbl_reactions))
        self.tbl_balance = _table(["Case", "Sum Fx / Q", "Sum Fy", "Sum Fz", "Imbalance", "Check"])
        self.tbl_balance.itemSelectionChanged.connect(lambda: self._emit_case(self.tbl_balance))
        rx = QWidget()
        lay = QVBoxLayout(rx)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(QLabel("Reactions of the supports (N, N mm; heat flows W)"))
        lay.addWidget(self.tbl_reactions, 3)
        lay.addWidget(QLabel("Equilibrium check: sum of the reactions and the imbalance of the free DOFs"))
        lay.addWidget(self.tbl_balance, 2)

        self.tbl_safety = _table(["Case", "Part", "Material", "Max von Mises [MPa]", "Re [MPa]", "n (Re)", "Rm [MPa]", "n (Rm)"])
        self.tbl_safety.itemSelectionChanged.connect(lambda: self._emit_case(self.tbl_safety))
        sf = QWidget()
        lay = QVBoxLayout(sf)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.tbl_safety)
        note = QLabel(tr(SINGULARITY_NOTE))
        note.setWordWrap(True)
        lay.addWidget(note)

        self.tbl_modes = _table(["Mode", "f [Hz] / factor", "Rigid", "Eff. mass x [%]", "y [%]", "z [%]", "Cum. x [%]", "y [%]", "z [%]"])
        self.tbl_modes.itemSelectionChanged.connect(self._on_modes)
        self.tbl_path = _table(PATH_HEADERS["arc"])
        self.tbl_path.itemSelectionChanged.connect(lambda: self._emit_case(self.tbl_path))
        self.tbl_plies = _table(["Case", "Part", "Ply", "Material", "Angle [°]", "|sigma_1| [MPa]", "|sigma_2| [MPa]", "|tau_12| [MPa]", "Reserve R"])
        self.tbl_plies.itemSelectionChanged.connect(lambda: self._emit_case(self.tbl_plies))
        self.lbl_plies = QLabel("")
        self.lbl_plies.setWordWrap(True)
        pl = QWidget()
        lay = QVBoxLayout(pl)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.lbl_plies)
        lay.addWidget(self.tbl_plies)
        self.txt_warnings = QPlainTextEdit()
        self.txt_warnings.setReadOnly(True)

        self._tabs = {"extremes": self.tabs.addTab(self.tbl_extremes, "Extremes"), "reactions": self.tabs.addTab(rx, "Reactions"),
                      "safety": self.tabs.addTab(sf, "Safety"), "plies": self.tabs.addTab(pl, tr("Plies")),
                      "modes": self.tabs.addTab(self.tbl_modes, "Modes"),
                      "path": self.tabs.addTab(self.tbl_path, "Load path"),
                      "warnings": self.tabs.addTab(self.txt_warnings, "Warnings")}
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.lbl_status)
        lay.addWidget(self.tabs, 1)
        self.clear()

    # ------------------------------------------------------------------------------------------------ data
    @property
    def kind(self) -> str:
        """The result kind of the shown overview ('' without one)."""
        return str(self._overview.get("kind", "")) if self._overview else ""

    def load(self, session, analysis: str) -> bool:
        """Fill the tables from the session (command `result_overview`); False (panel cleared) when it has no result."""
        from feab.app import CommandError
        try:
            self.set_overview(session.run("result_overview", analysis=analysis))
        except CommandError:
            self.clear()
            return False
        return True

    def clear(self) -> None:
        self._cases, self._overview = [], {}
        for t in (self.tbl_extremes, self.tbl_reactions, self.tbl_balance, self.tbl_safety, self.tbl_plies, self.tbl_modes, self.tbl_path):
            t.setRowCount(0)
        self.txt_warnings.clear()
        for i in self._tabs.values():
            self.tabs.setTabVisible(i, False)
        self.tabs.setTabText(self._tabs["warnings"], tr("Warnings"))
        self.lbl_status.setText(tr("No result."))

    def set_overview(self, ov: dict) -> None:
        """Show an overview dict (the output of `result_overview`)."""
        self.clear()
        self._overview = ov
        self._cases = list(ov.get("cases", []))
        has_t = bool(ov.get("times"))
        _fill(self.tbl_extremes, [[_coded(r["case"], case_text), _coded(r["field"], quantity_text), fmt(r["min"]), fmt(r["max"]),
                                   as_link(_item(str(r["max_node"]), right=True), tr("Show it in the model")) if r["max_node"] >= 0 else "-",
                                   fmt(r.get("max_time_s")) if has_t else "-"] for r in ov.get("extremes", [])])
        self.tabs.setTabVisible(self._tabs["extremes"], bool(ov.get("extremes")))

        rx = ov.get("reactions", [])
        _fill(self.tbl_reactions, [[_coded(r["case"], case_text), r["support"], *[fmt(v) for v in r["values"]],
                                    *["-"] * (6 - len(r["values"]))] for r in rx])
        rows = []
        for b in ov.get("balance", []):
            ok = b.get("ok")
            tot = b.get("sum") or []
            rows.append([_coded(b["case"], case_text), *[fmt(v) for v in tot[:3]], *["-"] * (3 - len(tot[:3])), fmt(b.get("imbalance"), 3),
                         (tr("ok") if ok else tr("CHECK"), _GREEN if ok else _RED) if ok is not None else "-"])
        _fill(self.tbl_balance, rows)
        self.tabs.setTabVisible(self._tabs["reactions"], bool(rx or rows))

        srows = []
        for r in ov.get("safety", []):
            srows.append([_coded(r["case"], case_text), r["part"], r["material"], fmt(r["max_von_mises_MPa"]), fmt(r["Re"] or None),
                          self._safety_cell(r["safety_Re"]), fmt(r["Rm"] or None), self._safety_cell(r["safety_Rm"])])
        _fill(self.tbl_safety, srows)
        self.tabs.setTabVisible(self._tabs["safety"], bool(srows))

        plies = ov.get("plies") or []
        _fill(self.tbl_plies, [[_coded(r["case"], case_text), r["part"], str(r["ply"]), r["material"], fmt(r["angle"]),
                                *[fmt(r[k]) for k in ("sigma_1_MPa", "sigma_2_MPa", "tau_12_MPa")], self._safety_cell(r["reserve"])] for r in plies])
        if plies:
            self.lbl_plies.setText(tr("Ply 1 is at the bottom. Reserve R: the multiple of the load at which the first ply fails ({criterion}).",
                                      criterion=enum_title(plies[0]["criterion"], "failure_criterion")))
        self.tabs.setTabVisible(self._tabs["plies"], bool(plies))

        mrows = []
        for m in ov.get("modes", []):
            em, cum = m.get("effective_mass_ratio"), m.get("cumulative")
            val = m.get("frequency_Hz", m.get("load_factor"))
            mrows.append([str(m["mode"]), fmt(val), tr("yes") if m.get("rigid") else "",
                          *[fmt(100 * em[d], 3) if em else "-" for d in "xyz"], *[fmt(100 * cum[d], 3) if cum else "-" for d in "xyz"]])
        _fill(self.tbl_modes, mrows)
        self.tabs.setTabVisible(self._tabs["modes"], bool(mrows))
        self.tbl_modes.horizontalHeaderItem(1).setText(tr("Load factor") if str(ov.get("kind", "")).endswith("buckling") else "f [Hz]")

        path = ov.get("path") or []
        arc = bool(path) and "negative_pivots" in path[0]
        heads = PATH_HEADERS["arc" if arc else "steps"]
        self.tbl_path.setColumnCount(len(heads))
        self.tbl_path.setHorizontalHeaderLabels([tr(h) for h in heads])
        if arc:
            prows = [[_coded(r["case"], case_text), fmt(r["load_factor"]), fmt(r["max_u_mm"]), str(r["negative_pivots"]),
                      (tr(r["limit"]), _AMBER) if r.get("limit") else ""] for r in path]
        else:
            prows = [[_coded(r["case"], case_text), str(r.get("load_case", "")), fmt(r["load_factor"]), fmt(r["max_u_mm"]),
                      *["-" if r.get(k) is None else str(r[k]) for k in ("increments", "iterations")],
                      ("-", None) if r.get("cutbacks") is None else (str(r["cutbacks"]), _AMBER if r["cutbacks"] else None)]
                     for r in path]
        _fill(self.tbl_path, prows)
        self.tabs.setTabVisible(self._tabs["path"], bool(prows))

        warns = ov.get("warnings", [])
        self.txt_warnings.setPlainText("\n".join(map(problem, warns)))
        self.tabs.setTabVisible(self._tabs["warnings"], bool(warns))
        self.tabs.setTabText(self._tabs["warnings"], tr("Warnings ({n})", n=len(warns)) if warns else tr("Warnings"))
        self._set_status(ov, warns)
        first = next((i for i in self._tabs.values() if self.tabs.isTabVisible(i)), 0)
        self.tabs.setCurrentIndex(self._tabs["modes"] if mrows else self._tabs["path"] if prows else first)

    @staticmethod
    def _safety_cell(n):
        if n is None:
            return "-"
        return fmt(n, 3), (_RED if n < 1.0 else _AMBER if n < SAFETY_WARN else _GREEN)

    def _set_status(self, ov: dict, warns: list[str]) -> None:
        parts = [tr("{analysis}: {kind}, {n} case(s)", analysis=ov.get("analysis", ""), kind=enum_title(ov.get("kind", ""), "result"),
                    n=len(self._cases))]
        bad = [b["case"] for b in ov.get("balance", []) if b.get("ok") is False]
        if bad:
            parts.append(tr("EQUILIBRIUM CHECK FAILED in {cases}", cases=', '.join(bad)))
        elif any(b.get("ok") for b in ov.get("balance", [])):
            parts.append(tr("equilibrium ok"))
        elif ov.get("balance"):
            parts.append(tr("equilibrium not checked"))
        weak = [r for r in ov.get("safety", []) if r["safety_Re"] is not None and r["safety_Re"] < 1.0]
        if weak:
            parts.append(tr("stress above Re in {n} row(s)", n=len(weak)))
        if warns:
            parts.append(tr("{n} warning(s)", n=len(warns)))
        self.lbl_status.setText("; ".join(parts))

    # ------------------------------------------------------------------------------------------------ selection
    def _case_of_row(self, table: QTableWidget) -> int | None:
        rows = table.selectionModel().selectedRows()
        if not rows:
            return None
        name = _code(table.item(rows[0].row(), 0))
        return self._cases.index(name) if name in self._cases else None

    def _emit_case(self, table: QTableWidget) -> None:
        k = self._case_of_row(table)
        if k is not None:
            self.caseSelected.emit(k)

    def _on_extremes(self) -> None:
        rows = self.tbl_extremes.selectionModel().selectedRows()
        if not rows:
            return
        self._emit_case(self.tbl_extremes)
        self.fieldSelected.emit(_code(self.tbl_extremes.item(rows[0].row(), 1)))

    def _on_node(self, row: int, zoom: bool = False) -> None:
        """A click on the node of a maximum (a double-click anywhere in the row): show it in the model."""
        ext = self._overview.get("extremes", [])
        if 0 <= row < len(ext) and ext[row]["max_node"] >= 0:            # a field without a value anywhere has no such node
            t = ext[row].get("max_time_s")
            self.placeChosen.emit({"node": int(ext[row]["max_node"]), **({} if t is None else {"time_s": t})}, zoom)

    def _on_modes(self) -> None:
        rows = self.tbl_modes.selectionModel().selectedRows()
        if rows:
            k = rows[0].row()
            self.modeSelected.emit(k)
            self.caseSelected.emit(k)
