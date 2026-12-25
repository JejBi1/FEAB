"""The result of an analytic calculator for people (instead of the raw JSON of `calculate`).

Pure functions (tested without a window):
- `flatten(results)`: the scalar results as (path, value, at) rows; nested dicts give 'reactions / R_A', a short list of
  numbers one row; an extreme {'value': v, 'x': x} is one row with its position `at`; long numeric lists are curves.
- `label(kind, path)`: the readable name of a result path in the language of the window (`calc_labels.result_title` of
  every part, translated; a part without a name is written as a symbol).
- `symbol(name)`: a key written as a symbol: Greek names become letters, the part after '_' an index ('sigma_theta_max'
  -> 'σ θ,max', 'F_M_zul' -> 'F M,zul').
- `unit_of(path, units)`: the unit of a result from the `units` of the calculator (keys may end with '*': 'R_*').
- `curves(results)`: [(title, x name, x, {name: y})] of every dict that holds an abscissa ('x', 'r', 's') and numeric lists
  of the same length (beam diagrams, plate profiles, the shear along a bonded overlap).

`CalcResultView` shows them: a status line (self-check, the worst utilization), tabs Results (quantity, value, unit),
Checks (utilization with a coloured bar, demand, limit, note), Curves (one chart per quantity), Notes (warnings, method,
validity) and JSON (everything, for copying)."""
from __future__ import annotations

import json
import re

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QAbstractItemView, QHeaderView, QLabel, QPlainTextEdit, QProgressBar, QScrollArea, QTableWidget,
                               QTabWidget, QTextEdit, QVBoxLayout, QWidget)

from feab.ui import results_panel
from feab.ui.calc_labels import result_title
from feab.ui.i18n import enum_title, phrase, sentence, tr
from feab.ui.numbers import unit_text
from feab.ui.plots import CurvePlot
from feab.ui.results_panel import _item
from feab.ui.richtext import GREEK, RichDelegate, greek, symbol_html, symbol_tip, symbol_width

ABSCISSAE = ("x", "r", "s", "t", "f")
CURVE_MIN = 6                       # a numeric list at least this long is a curve, not a table row
LOG_RANGE = 1e3                     # an abscissa over more than this range is logarithmic (cycles of an S-N curve)
CHECK_WIDTH = 380                   # px, the widest column of the names of the checks when there are notes
VALUE_WIDTH = 220                   # px, the widest column of the values: a long text (it has a tool tip) does not push the numbers away
_GREEN, _AMBER, _RED = QColor(46, 160, 90), QColor(214, 150, 20), QColor(210, 60, 50)


def symbol(name: str) -> str:
    """'sigma_theta_max' -> 'σ_θ,max': the first part a symbol (Greek letter when it is one), the rest its index after one
    '_' (`richtext.symbol_html` writes it as a subscript)."""
    parts = [greek(p) for p in str(name).split("_") if p != ""]
    if len(parts) <= 1:
        return parts[0] if parts else str(name)
    return f"{parts[0]}_{','.join(parts[1:])}"


def _is_curve(v) -> bool:
    return isinstance(v, list) and len(v) >= CURVE_MIN and all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in v)


def flatten(results, prefix: str = "") -> list[tuple[str, object, object]]:
    """(path, value, position) of the scalar results in their order; a short list of plain values is one row (joined); an
    extreme {'value': v, 'x': x} (or 'r') is one row with its position."""
    rows: list[tuple[str, object, object]] = []
    if isinstance(results, dict):
        for k, v in results.items():
            path = f"{prefix} / {k}" if prefix else str(k)
            if isinstance(v, dict) and "value" in v and len(v) == 2 and ({"x", "r"} & set(v)):
                rows.append((path, v["value"], v.get("x", v.get("r"))))
            elif isinstance(v, dict):
                rows += flatten(v, path)
            elif _is_curve(v):
                continue
            elif isinstance(v, list):
                if v and all(isinstance(x, dict) for x in v):
                    for i, x in enumerate(v, 1):
                        rows += flatten(x, f"{path} [{i}]")
                elif v and all(not isinstance(x, (dict, list)) for x in v):
                    rows.append((path, v, None))
            else:
                rows.append((path, v, None))
    return rows


def label(kind: str, path: str) -> str:
    """'reactions / R_A' -> 'Support reactions · Reaction R_A' (in the language of the window)."""
    out = []
    for part in (p.strip() for p in path.split("/")):
        key, idx = re.match(r"(.*?)(\s*\[\d+\])?$", part).groups()
        t = result_title(kind, key)
        out.append((tr(t) if t else symbol(key)) + (idx or ""))
    return " · ".join(out)


def unit_of(path: str, units: dict) -> str:
    """The unit of a result: its key (the last part of the path) or a pattern 'R_*' of the calculator's units; the units of a group
    of results may be a dict of their own ({"weld": {"a": "mm"}})."""
    keys = [re.sub(r"\s*\[\d+\]$", "", p.strip()) for p in path.split("/")]
    for i in reversed(range(len(keys))):
        u = (units or {}).get(keys[i]) or next((u for pat, u in (units or {}).items()
                                                if pat.endswith("*") and keys[i].startswith(pat[:-1])), "")
        if u and (text := unit_of(" / ".join(keys[i + 1:]), u) if isinstance(u, dict) else str(u)):
            return text
    return ""


def curves(results, prefix: str = "") -> list[tuple[str, str, np.ndarray, dict[str, np.ndarray]]]:
    """Plots of the results: per dict with an abscissa list ('x', 'r', ...) the other lists of its length against it."""
    out = []
    if not isinstance(results, dict):
        return out
    ax = next((k for k in ABSCISSAE if _is_curve(results.get(k))), None)
    if ax is not None:
        x = np.asarray(results[ax], float)
        ys = {k: np.asarray(v, float) for k, v in results.items() if k != ax and _is_curve(v) and len(v) == len(x)}
        if ys:
            out.append((prefix, ax, x, ys))
    for k, v in results.items():
        if isinstance(v, dict):
            out += curves(v, f"{prefix} / {k}" if prefix else str(k))
    return out


def fmt(v) -> str:
    if isinstance(v, bool):
        return tr("yes") if v else tr("no")
    if isinstance(v, float):
        return f"{v:.5g}"
    if isinstance(v, list):
        return ", ".join(fmt(x) for x in v)
    return "-" if v is None else str(v)


def text_of(path: str, v) -> str:
    """A result as it is shown: a number, or a text of the calculator ("rolled", "outer surface") in the language of the window."""
    if not isinstance(v, str):
        return fmt(v)
    name = enum_title(v, re.sub(r"\s*\[\d+\]$", "", path.split("/")[-1].strip()))
    return name if name != v else phrase(v)


def unit_shown(unit) -> str:
    """'mm^2' -> 'mm²'; the remark of a unit in the language of the window: 'mm (positive down)'."""
    return unit_text(phrase(str(unit or "")))


def validity_name(key: str) -> str:
    """The heading of a remark on validity: 'shear_areas' -> 'Shear areas'; a symbol ('D_A', 'chi') stays."""
    return key if key in GREEK or any(c.isupper() for c in key) else tr(key.replace("_", " ").capitalize())


def worst(checks: list[dict]) -> float | None:
    us = [c["utilization"] for c in checks or [] if isinstance(c.get("utilization"), (int, float))]
    return max(us) if us else None


def _table(headers: list[str]) -> QTableWidget:
    t = results_panel._table(headers)
    t.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)   # several rows at once
    t.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)       # the name gets the room
    return t


class CalcResultView(QWidget):
    """The result of `calculate` as tables, coloured checks and curves (see the module text)."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.lbl_status = QLabel("")
        self.lbl_status.setObjectName("calcStatus")
        self.lbl_status.setWordWrap(True)
        self.tabs = QTabWidget()
        self.tbl_results = _table(["Quantity", "Value", "Unit", "Position"])
        self.tbl_checks = _table(["Check", "Utilization", "Demand", "Limit", "Unit", "Note"])
        self._rich = RichDelegate(self)                              # F_M,max -> F with the subscript M,max
        for t, cols in ((self.tbl_results, (0, 1)), (self.tbl_checks, (0, 5))):
            for c in cols:
                t.setItemDelegateForColumn(c, self._rich)
        self.curve_box = QWidget()
        self._curve_lay = QVBoxLayout(self.curve_box)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(self.curve_box)
        self.txt_notes = QTextEdit()
        self.txt_notes.setReadOnly(True)
        self.txt_json = QPlainTextEdit()
        self.txt_json.setReadOnly(True)
        self._tabs = {"results": self.tabs.addTab(self.tbl_results, tr("Results")), "checks": self.tabs.addTab(self.tbl_checks, tr("Checks")),
                      "curves": self.tabs.addTab(scroll, tr("Curves")), "notes": self.tabs.addTab(self.txt_notes, tr("Notes")),
                      "json": self.tabs.addTab(self.txt_json, "JSON")}
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.lbl_status)
        lay.addWidget(self.tabs, 1)
        self.plots: list[CurvePlot] = []
        self.clear()

    def clear(self, message: str = "") -> None:
        self.tbl_results.setRowCount(0)
        self.tbl_checks.setRowCount(0)
        for p in self.plots:
            p.deleteLater()
        self.plots = []
        self.txt_notes.setPlainText(message)
        self.txt_json.clear()
        for k, i in self._tabs.items():
            self.tabs.setTabVisible(i, k == "notes" and bool(message))
        self.lbl_status.setText(message and tr("Not calculated"))
        self.lbl_status.setStyleSheet(f"color: {_RED.name()}; font-weight: 600;" if message else "")

    def _fit_checks(self, notes: bool) -> None:
        """The name of a check gets the room; when there are notes, they get what the names leave."""
        h = self.tbl_checks.horizontalHeader()
        h.setSectionResizeMode(0, QHeaderView.ResizeMode.Interactive if notes else QHeaderView.ResizeMode.Stretch)
        h.setSectionResizeMode(5, QHeaderView.ResizeMode.Stretch if notes else QHeaderView.ResizeMode.ResizeToContents)
        if notes:
            titles = [self.tbl_checks.item(r, 0).text() for r in range(self.tbl_checks.rowCount())]
            self.tbl_checks.setColumnWidth(0, min(CHECK_WIDTH, 12 + int(max(symbol_width(self.tbl_checks.font(), t) for t in titles))))

    def set_output(self, out: dict) -> None:
        """Show the dict that `calculate` returned."""
        self.clear()
        res, units = out.get("results") or {}, out.get("units") or {}
        rows = flatten(res)
        kind = str(out.get("kind", ""))
        self.tbl_results.setRowCount(len(rows))
        for r, (path, v, at) in enumerate(rows):
            self.tbl_results.setItem(r, 0, _item(label(kind, path), tip=tr("Name in commands: {name}", name=path)))
            value = text_of(path, v)
            self.tbl_results.setItem(r, 1, _item(value, right=isinstance(v, (int, float)),
                                                 tip=symbol_tip(value) if len(value) > 24 else ""))
            self.tbl_results.setItem(r, 2, _item(unit_shown(unit_of(path, units))))
            ux = unit_shown(unit_of("x", units)) or "mm"
            self.tbl_results.setItem(r, 3, _item("" if at is None else f"x = {fmt(at)} {ux}"))
        h = self.tbl_results.horizontalHeader()
        h.setSectionResizeMode(1, QHeaderView.ResizeMode.Interactive)
        self.tbl_results.setColumnWidth(1, min(VALUE_WIDTH, max(self.tbl_results.sizeHintForColumn(1), h.sectionSizeHint(1)) + 8))
        checks = out.get("checks") or []
        self.tbl_checks.setRowCount(len(checks))
        for r, c in enumerate(checks):
            u = c.get("utilization")
            color = None if u is None else (_GREEN if u <= 0.9 else _AMBER if u <= 1.0 else _RED)
            title = phrase(str(c.get("title") or c.get("key", ""))).replace("<=", "≤").replace(">=", "≥")
            self.tbl_checks.setItem(r, 0, _item(title, tip=symbol_tip(title)))
            bar = QProgressBar()
            bar.setRange(0, 100)
            bar.setValue(int(min(max(u or 0.0, 0.0), 1.0) * 100))
            bar.setFormat(f"{100 * u:.0f} %" if u is not None else "-")
            bar.setAlignment(Qt.AlignmentFlag.AlignCenter)
            chunk = f"QProgressBar::chunk {{ background: {color.name()}; }}" if color is not None else ""
            bar.setStyleSheet(f"QProgressBar {{ border: none; background: transparent; }} {chunk}")    # no groove through the text
            self.tbl_checks.setCellWidget(r, 1, bar)
            for col, key in ((2, "demand"), (3, "limit"), (4, "unit"), (5, "note")):
                value = unit_shown(c.get(key)) if key == "unit" else phrase(str(c.get(key) or "")) if key == "note" else fmt(c.get(key))
                self.tbl_checks.setItem(r, col, _item(value, right=col in (2, 3), tip=symbol_tip(value) if key == "note" else ""))
        self._fit_checks(any(c.get("note") for c in checks))
        shown = curves(res)
        for group, ax, x, ys in shown:
            head = f"{label(kind, group)} · " if len({g for g, *_ in shown}) > 1 else ""
            for name, y in ys.items():
                p = CurvePlot()
                p.setMinimumHeight(150)
                uy, ux = (unit_shown(unit_of(f"{group} / {k}", units)) for k in (name, ax))
                xs = result_title(kind, f"{group}.{ax}") or symbol(ax)                       # what the abscissa of this curve is
                title = head + label(kind, name)
                p.set_series(x, {title: y}, xlabel=f"{xs} [{ux}]" if ux else xs, ylabel=f"{symbol(name)} [{uy}]" if uy else symbol(name),
                             title=title, logx=bool(x.min() > 0 and x.max() > LOG_RANGE * x.min()), symbols=True)
                self._curve_lay.addWidget(p)
                self.plots.append(p)
        notes = ([f"⚠ {sentence(w)}" for w in out.get("warnings") or []] + [f"• {sentence(m)}" for m in out.get("method") or []]
                 + [f"{validity_name(k)}: {text_of(k, v)}" for k, v in (out.get("validity") or {}).items()])
        bad_self = [s for s in out.get("self_check") or [] if not s.get("ok")]
        notes += [f"✗ {tr('Self-check failed')}: {s.get('name')} = {fmt(s.get('value'))}" for s in bad_self]
        self.txt_notes.setHtml("<br>".join(symbol_html(n) for n in notes))
        self.txt_json.setPlainText(json.dumps(out, indent=2, default=str, ensure_ascii=False))
        for k, show in (("results", bool(rows)), ("checks", bool(checks)), ("curves", bool(self.plots)), ("notes", bool(notes)),
                        ("json", True)):
            self.tabs.setTabVisible(self._tabs[k], show)
        self.tabs.setCurrentIndex(self._tabs["checks"] if checks else self._tabs["results"])
        u = worst(checks)
        ok = out.get("ok", True) and not bad_self
        text = [tr("Calculated") if ok else tr("Calculated, but the self-check failed")]
        if u is not None:
            text.append(tr("highest utilization {u} %", u=f"{100 * u:.0f}"))
        if out.get("warnings"):
            text.append(tr("{n} warning(s)", n=len(out["warnings"])))
        color = _RED if not ok or (u is not None and u > 1.0) else _AMBER if (u is not None and u > 0.9) or out.get("warnings") else _GREEN
        self.lbl_status.setText(" · ".join(text))
        self.lbl_status.setStyleSheet(f"color: {color.name()}; font-weight: 600;")
