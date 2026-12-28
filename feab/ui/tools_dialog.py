"""Dialog for running session post-processing, assessment, verification, and study commands from the GUI.

Every field of a tool has a readable title and a description (English here, Czech in `feab/ui/data/cs.json`), every tool
has a help text (`feab.ui.tool_help`): the short summary at the top of the dialog, the whole text behind the button Help.
"""
from __future__ import annotations

import json
from typing import Any, Callable

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QHBoxLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QTextBrowser,
    QVBoxLayout,
    QWidget,
)

from shiboken6 import isValid

from feab.app.session import CommandError, Session
from feab.model import DEFAULT_MESH, SchemaError
from feab.ui import i18n, result_columns, tool_help
from feab.ui.dialogs import QMessageBox                    # plain text: errors quote the values of the form
from feab.ui.field_editors import FormContext
from feab.ui.forms import SchemaForm
from feab.ui.plots import CurvePlot, tool_plots
from feab.ui.results_panel import as_link
from feab.ui.richtext import RichDelegate, RichHeader
from feab.ui.tool_schemas import analysis_schema, is_long, needs_analysis, tool_title


def _extract_rows(out: Any) -> list[dict]:
    """Find the primary list of dict rows in a command output for table display."""
    if isinstance(out, list) and all(isinstance(x, dict) for x in out):
        return out
    if isinstance(out, dict):
        if out.get("linearization"):
            return result_columns.path_rows(out)
        for k in ("rows", "parts", "benchmarks", "levels", "added", "governing_cases", "resonances",
                  "results", "items", "combinations", "cases", "points", "members", "welds", "bolts"):
            v = out.get(k)
            if isinstance(v, list) and v and all(isinstance(x, dict) for x in v):
                return v
            if isinstance(v, dict) and v:
                flat = [{"case": kk, **r} for kk, lst in v.items() if isinstance(lst, list)
                        for r in lst if isinstance(r, dict)]
                if flat:
                    return flat
                if all(isinstance(lst, list) for lst in v.values()):                   # nothing found in any case: say it
                    return [{"case": kk, "result": i18n.tr("nothing found")} for kk in v]
                return [{"item": kk, **(vv if isinstance(vv, dict) else {"value": vv})} for kk, vv in v.items()]
        for v in out.values():                          # any other list of rows (spots, peaks, ...)
            if isinstance(v, list) and v and all(isinstance(x, dict) for x in v):
                return v
        scalars = {k: v for k, v in out.items() if isinstance(v, (int, float, str, bool)) or v is None}
        if scalars:                                     # a flat result (memory budget, reproducibility): one row per value
            return [{"item": k, "value": v} for k, v in scalars.items()]
    return []


class HelpBrowser(QTextBrowser):
    """The help text of a tool (Markdown) in the language of the window; links open in the system browser."""

    def __init__(self, cmd: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setOpenExternalLinks(True)
        self.setMarkdown(tool_help.help_markdown(cmd, i18n.language()))


class CommandRunnerDialog(QDialog):
    """Run a session command with a schema form and show its table, curve plot, and JSON output."""

    executed = Signal(str)
    placeChosen = Signal(object, bool)          # a row with a node or an element (`result_columns.place_of`), zoom to it

    def __init__(self, session: Session, cmd: str, active_analysis: str = "", parent: QWidget | None = None,
                 runner: Callable[[str, dict, Callable[[Any, str], None]], bool] | None = None) -> None:
        """`runner(command, arguments, done(result, error))` runs a LONG command in the background (False = busy)."""
        super().__init__(parent)
        self.session = session
        self.cmd = cmd
        self._runner = runner
        self.setWindowTitle(i18n.tr(tool_title(cmd)))
        self.resize(900, 680)

        p = session.project_data()
        analyses = [a.name for a in p.analyses]
        an = active_analysis if active_analysis in analyses else (analyses[0] if analyses else "")

        lay = QVBoxLayout(self)
        summary = QLabel(tool_help.summary(cmd, i18n.language()), self)
        summary.setWordWrap(True)
        summary.setTextFormat(Qt.TextFormat.RichText)
        summary.setObjectName("hint")
        self.btn_help = QPushButton(i18n.tr("Help"), self)
        self.btn_help.setCheckable(True)
        self.btn_help.setToolTip(i18n.tr("Show or hide the help of this tool: what it does, the fields, how to read the result"))
        head = QHBoxLayout()
        head.addWidget(summary, 1)
        head.addWidget(self.btn_help, 0, Qt.AlignmentFlag.AlignTop)
        lay.addLayout(head)

        self.lbl_missing = QLabel(i18n.tr("The project has no analysis yet. Add and solve an analysis first."), self)
        self.lbl_missing.setWordWrap(True)
        self.lbl_missing.setStyleSheet("color: #b00020; font-weight: bold;")
        self.missing_analysis = not analyses and needs_analysis(cmd)
        self.lbl_missing.setVisible(self.missing_analysis)
        lay.addWidget(self.lbl_missing)

        self._analysis = an
        sc, ctx = self._schema(an)
        top = QWidget(self)
        tl = QVBoxLayout(top)
        tl.setContentsMargins(0, 0, 0, 0)
        if sc.get("properties"):
            self.form: SchemaForm | None = SchemaForm(sc, context=ctx, layout=f"tool.{cmd}")
            self.form.changed.connect(self._follow_analysis)
            self._scroll = scroll = QScrollArea(self)
            scroll.setWidgetResizable(True)
            scroll.setWidget(self.form)
            scroll.setMinimumHeight(min(90 + 34 * len(sc["properties"]), 260))
            tl.addWidget(scroll, 1)
        else:
            self.form = None
            tl.addWidget(QLabel(i18n.tr("No parameters required — click Run."), self))

        row = QHBoxLayout()
        self.btn_run = QPushButton(i18n.tr("Run"), self)
        self.btn_run.setObjectName("primaryAction")
        self.btn_run.clicked.connect(lambda _=False: self.run_command())
        self.btn_run.setEnabled(not self.missing_analysis)
        row.addWidget(self.btn_run)
        row.addStretch(1)
        tl.addLayout(row)

        self.tabs = QTabWidget(self)
        self._rich = RichDelegate(self)
        self._places: dict[QTableWidget, list[dict | None]] = {}     # table -> where each of its rows is in the model
        self._mesh_key = ""                                          # of the mesh with the numbers of the tables
        self._asked: dict[str, Any] = {}                             # the arguments of the last run
        self._where: dict[str, str] = {}                             # its analysis or mesh
        self.table, self.tbl_places, self.tbl_summary = self._result_table(), self._result_table(), self._result_table()
        self.plot = CurvePlot(self)
        self._plots: list[dict] = []                                 # the charts of the output, one of them is shown
        self.cmb_plot = QComboBox(self)
        self.cmb_plot.currentIndexChanged.connect(lambda i: 0 <= i < len(self._plots) and self.plot.show_data(self._plots[i]))
        page = QWidget(self)
        pl = QVBoxLayout(page)
        pl.addWidget(self.cmb_plot, 0, Qt.AlignmentFlag.AlignLeft)
        pl.addWidget(self.plot, 1)
        self.txt = QPlainTextEdit(self)
        self.txt.setReadOnly(True)
        self.tabs.addTab(self.table, i18n.tr("Table"))
        self._summary_tab = self.tabs.addTab(self.tbl_summary, i18n.tr("Summary"))
        self.tabs.setTabVisible(self._summary_tab, False)
        self._places_tab = self.tabs.addTab(self.tbl_places, i18n.tr("Places in the model"))
        self.tabs.setTabVisible(self._places_tab, False)
        self._plot_tab = self.tabs.addTab(page, i18n.tr("Plot"))
        self.tabs.setTabVisible(self._plot_tab, False)
        self.tabs.addTab(self.txt, i18n.tr("Raw JSON"))

        left = QSplitter(Qt.Orientation.Vertical, self)
        left.addWidget(top)
        below = QWidget(self)
        bl = QVBoxLayout(below)
        bl.setContentsMargins(0, 0, 0, 0)
        self.lbl_place = QLabel(below)
        self.lbl_place.setObjectName("hint")
        self.lbl_place.setWordWrap(True)
        self.lbl_place.hide()
        bl.addWidget(self.tabs, 1)
        bl.addWidget(self.lbl_place)
        left.addWidget(below)
        left.setStretchFactor(1, 1)
        self.help = HelpBrowser(cmd, self)
        self.help.setMinimumWidth(320)
        self.split = QSplitter(Qt.Orientation.Horizontal, self)
        self.split.addWidget(left)
        self.split.addWidget(self.help)
        self.split.setSizes([560, 380])
        self.help.hide()
        self.btn_help.toggled.connect(self._show_help)
        lay.addWidget(self.split, 1)

        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close, self)
        box.button(QDialogButtonBox.StandardButton.Close).setText(i18n.tr("Close"))
        box.rejected.connect(self.reject)
        lay.addWidget(box)

    # ------------------------------------------------------------------------------------------------ places in the model
    def _result_table(self) -> QTableWidget:
        t = QTableWidget(self)
        t.setHorizontalHeader(RichHeader(t))
        t.itemSelectionChanged.connect(lambda t=t: t.selectedItems() and self._choose_place(t, t.currentRow()))
        t.cellClicked.connect(lambda row, _c, t=t: self._choose_place(t, row))
        t.cellDoubleClicked.connect(lambda row, _c, t=t: self._choose_place(t, row, True))
        return t

    def _choose_place(self, table: QTableWidget, row: int, zoom: bool = False) -> None:
        places = self._places.get(table, [])
        if 0 <= row < len(places) and places[row] is not None:
            self.placeChosen.emit({**places[row], "mesh_key": self._mesh_key}, zoom)

    def say_place(self, text: str) -> None:
        """Under the table: what a click on a row does, or why the place cannot be shown."""
        self.lbl_place.setText(text or i18n.tr("Click a row to show its node or element in the model; a double-click zooms to it."))
        self.lbl_place.setVisible(any(self._places.values()))

    def _key_of_mesh(self, kw: dict) -> str:
        """The key of the mesh whose nodes and elements the command numbers ('' when it is not in memory)."""
        p = self.session.project_data()
        an = str(kw.get("analysis") or "")
        self._where = {"analysis": an} if an in [a.name for a in p.analyses] else {"mesh": str(kw.get("mesh") or DEFAULT_MESH)}
        m = self.session.cached_mesh(p.analysis(an).mesh if "analysis" in self._where else self._where["mesh"])
        return m.key if m is not None else ""

    def _show_help(self, on: bool) -> None:
        self.help.setVisible(on)
        if on and self.width() < 1100:
            self.resize(1200, max(self.height(), 680))

    def _schema(self, an: str) -> tuple[dict, FormContext]:
        """The fields of the tool with the load cases, combinations and probes of the analysis `an`, and the names they offer."""
        p = self.session.project_data()
        a = p.analysis(an) if an else None
        cases = [c.name for c in a.cases] if a else []
        combos = [c.name for c in getattr(a, "combinations", [])] if a else []
        probes = [pr.name for pr in a.probes if getattr(pr, "name", "")] if a else []
        parts = list(next((m.part_names for m in (self.session.cached_mesh(n) for n in p.mesh_names()) if m is not None), []))
        analyses = [x.name for x in p.analyses]
        ctx = FormContext(selections=[s.name for s in p.selections], materials=[m.name for m in p.materials], cases=cases,
                          analyses=analyses, parts=parts)
        return analysis_schema(self.cmd, analyses, an, cases, probes, combos, a.type if a else ""), ctx

    def _follow_analysis(self) -> None:
        """Another analysis was chosen: the form offers its cases, combinations and probes. A value that was typed stays when
        the new fields allow it."""
        old = self.form.quiet_values()
        an = old.get("analysis", self._analysis)
        if an == self._analysis or an not in [a.name for a in self.session.project_data().analyses]:
            return
        before, _ = self._schema(self._analysis)
        self._analysis = an
        sc, ctx = self._schema(an)
        new = sc["properties"]
        typed = {k: v for k, v in old.items() if k in new and v != before["properties"].get(k, {}).get("default")
                 and v in new[k].get("enum", [v])}
        self.form = SchemaForm(sc, context=ctx, layout=f"tool.{self.cmd}")
        self.form.set_values({**typed, "analysis": an})
        self.form.changed.connect(self._follow_analysis)
        was = self._scroll.takeWidget()                  # its signal is being handled: deleted later
        self._scroll.setWidget(self.form)
        was.deleteLater()

    def _ran(self, out: Any, error: str) -> None:
        """The end of a command that ran in the background."""
        if not isValid(self):                            # the window was closed meanwhile
            return
        if error:
            self._show_error(error)
        else:
            self._show_output(out)

    def _show_error(self, text: str) -> None:
        self.txt.setPlainText(i18n.problem(text))
        self.tabs.setCurrentWidget(self.txt)

    def run_command(self) -> Any:
        """Run the tool with the values of the form: its result, or None after an error and while it runs in the background."""
        try:
            kw = self.form.values() if self.form is not None else {}
            if self.cmd == "parametric_study":
                try:
                    kw = {"parameters": json.loads(kw.get("parameters_json", "{}")),
                          "watch": json.loads(kw.get("watch_json", "[]"))}
                except json.JSONDecodeError as e:
                    QMessageBox.warning(self, "FEAB", str(e))
                    return None
            elif self.cmd == "add_combination":
                factors = json.loads(kw.pop("factors_json", "{}"))               # taken out before the rest is copied
                kw = {**kw, "factors": factors}
            elif self.cmd == "set_memory_budget" and kw.get("gb") == 0:
                kw = {"gb": None}
            elif self.cmd == "convergence":
                kw.pop("mode" if kw.get("quantity") != "frequency" else "case", None)
                if not kw.get("case"):
                    kw.pop("case", None)
            self._mesh_key = self._key_of_mesh(kw)                          # before the run: a command may change the mesh
            self._asked = kw
            if self._runner is not None and is_long(self.cmd):
                self._show_error(i18n.tr("Running. The progress and the button Cancel are at the bottom of the main window."))
                if not self._runner(self.cmd, kw, self._ran):
                    self._show_error(i18n.tr("Another job is running, wait for its end."))
                return None
            out = self.session.run(self.cmd, **kw)
        except (CommandError, SchemaError, ValueError, KeyError, json.JSONDecodeError) as e:
            self._show_error(str(e))
            return None
        return self._show_output(out)

    def _show_output(self, out: Any) -> Any:
        self.txt.setPlainText(json.dumps(out, indent=2, default=str, ensure_ascii=False))
        rows = _extract_rows(out)
        self._fill(self.table, rows)
        places = [] if any(result_columns.place_of(r) for r in rows) else result_columns.place_rows(out)
        self._fill(self.tbl_places, places)
        self.tabs.setTabVisible(self._places_tab, bool(places))
        summary = result_columns.summary_rows(out, self._asked) if rows else []
        self._fill(self.tbl_summary, summary)
        self.tabs.setTabVisible(self._summary_tab, bool(summary))
        self.tabs.setCurrentWidget(self.table if rows else self.tbl_places if places else self.txt)
        self._mesh_key = self._mesh_key or self._key_of_mesh(self._asked)
        whole = {k: out[k] for k in ("case", "field", "time_s") if out.get(k) is not None} if isinstance(out, dict) else {}
        for t, its in ((self.table, rows), (self.tbl_places, places)):
            found = [result_columns.place_of(r) for r in its]
            self._places[t] = [None if p is None else {**self._where, **whole, **p} for p in found] if any(found) else []
        self.say_place(i18n.tr("The tab {tab} lists the nodes or elements; a click on a row shows it in the model.",
                               tab=self.tabs.tabText(self._places_tab)) if places and rows else "")

        self.plot.clear()
        self._plots = tool_plots(out)
        self.cmb_plot.clear()
        self.cmb_plot.addItems([d["title"] for d in self._plots])          # shows the first one
        self.cmb_plot.setVisible(len(self._plots) > 1)
        self.tabs.setTabVisible(self._plot_tab, bool(self._plots))
        self.executed.emit(self.cmd)
        return out

    def _fill(self, table: QTableWidget, rows: list[dict]) -> None:
        """The rows of a command output with readable names; the number of a node or an element looks like a link."""
        self._places[table] = []                                           # the selection of the old rows shows nothing any more
        table.clear()
        table.setRowCount(len(rows))
        if not rows:
            return table.setColumnCount(0)
        cols, data = result_columns.table(rows)
        single = cols == ["item", "value"]                                 # one row per value of a flat result
        table.setColumnCount(len(cols))
        table.setHorizontalHeaderLabels([result_columns.column_title(c) for c in cols])
        for j, c in enumerate(cols):                                        # symbols in a check, not in a name of the project
            table.setItemDelegateForColumn(j, self._rich if c in ("title", "note") else None)
            table.horizontalHeaderItem(j).setToolTip(i18n.tr("Name in commands: {name}", name=c))
        for i, r in enumerate(data):
            link = next(iter(result_columns.place_of(rows[i]) or {}), "")
            for j, (c, v) in enumerate(zip(cols, r)):
                txt = (result_columns.item_title(v) if c == "item" and (single or table is self.tbl_places)
                       else result_columns.cell_text(str(r[0]) if single else c, v))
                it = QTableWidgetItem(txt)
                if isinstance(v, (int, float)) and not isinstance(v, bool):
                    it.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                it.setFlags(it.flags() & ~Qt.ItemFlag.ItemIsEditable)
                if c == link:
                    as_link(it, i18n.tr("Show it in the model"))
                table.setItem(i, j, it)
        table.resizeColumnsToContents()


class ToolHelpDialog(QDialog):
    """The help of every tool in one window (menu Help): the list of the tools on the left, the text on the right."""

    def __init__(self, parent: QWidget | None = None, cmd: str = "") -> None:
        from PySide6.QtWidgets import QListWidget, QListWidgetItem
        super().__init__(parent)
        self.setWindowTitle(i18n.tr("Help: tools"))
        self.resize(1050, 720)
        lang = i18n.language()
        self.list = QListWidget(self)
        self.text = QTextBrowser(self)
        self.text.setOpenExternalLinks(True)
        intro = QListWidgetItem(i18n.tr("Overview"))
        intro.setData(Qt.ItemDataRole.UserRole, "")
        self.list.addItem(intro)
        for group, cmds in tool_help.groups():
            head = QListWidgetItem(i18n.tr(group))
            head.setFlags(Qt.ItemFlag.NoItemFlags)
            f = head.font()
            f.setBold(True)
            head.setFont(f)
            self.list.addItem(head)
            for c in cmds:
                it = QListWidgetItem("   " + i18n.tr(tool_title(c)))
                it.setData(Qt.ItemDataRole.UserRole, c)
                self.list.addItem(it)
        self.list.currentItemChanged.connect(
            lambda it, _prev: it is not None and self.text.setMarkdown(
                tool_help.help_markdown(it.data(Qt.ItemDataRole.UserRole), lang) if it.data(Qt.ItemDataRole.UserRole)
                else tool_help.intro_markdown(lang)))
        split = QSplitter(Qt.Orientation.Horizontal, self)
        split.addWidget(self.list)
        split.addWidget(self.text)
        split.setSizes([300, 750])
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close, self)
        box.button(QDialogButtonBox.StandardButton.Close).setText(i18n.tr("Close"))
        box.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addWidget(split, 1)
        lay.addWidget(box)
        self.show_tool(cmd)

    def show_tool(self, cmd: str) -> None:
        for i in range(self.list.count()):
            if self.list.item(i).data(Qt.ItemDataRole.UserRole) == cmd and self.list.item(i).flags() != Qt.ItemFlag.NoItemFlags:
                self.list.setCurrentRow(i)
                return
