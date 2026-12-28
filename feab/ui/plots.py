"""Curve plots (QPainter): probe curves, bolt section forces and the time history of a field at a point.

`CurvePlot` plots named series; the pure functions `probe_series`, `bolt_series` and `history_series` turn the JSON of the
session commands (`probe_curves`, `bolt_curves`, `probe_point(history=True)`) into series. `PlotsWidget` adds the choice of
the source and quantity and runs the commands on a session."""
from __future__ import annotations

import numpy as np
from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFontMetrics, QPainter, QPainterPath, QPalette, QPen
from PySide6.QtWidgets import QCheckBox, QComboBox, QHBoxLayout, QLabel, QVBoxLayout, QWidget

from feab.app.results_api import describe
from feab.ui.i18n import enum_title, problem, tr
from feab.ui.numbers import unit_text
from feab.ui.result_names import NamedCombo, case_text, quantity_name, quantity_text
from feab.ui.richtext import draw_symbols, symbol_width

DEFAULT_BOLT_COMPONENTS = ("N", "F_clamp")
N_TICKS = 5


# ------------------------------------------------------------------------------------------------ pure: JSON -> series
def _amp(v, phase: bool = False) -> np.ndarray:
    """Array of a curve JSON value: a list, or {'magnitude', 'phase_deg'} of a complex response (phase=True: the phase)."""
    if isinstance(v, dict):
        v = v["phase_deg" if phase else "magnitude"]
    return np.asarray(v, dtype=float)


def _columns(a: np.ndarray, comps) -> dict[str, np.ndarray]:
    """{component: (n,)} of a (n,) or (n, ncomp) array."""
    if a.ndim == 1:
        return {"": a}
    return {(comps[j] if comps and j < len(comps) else str(j)): a[:, j] for j in range(a.shape[1])}


def axis_label(axis: str) -> str:
    """'frequency_Hz' -> 'frequency [Hz]', '' -> 'peak' (a response spectrum has peak values, no axis)."""
    if not axis:
        return tr("peak")
    name, _, unit = axis.rpartition("_")
    return f"{tr(name)} [{unit}]" if name else tr(axis)


def probe_series(data: dict, key: str = "", phase: bool = False) -> dict:
    """Series of a `probe_curves` result for one key (empty = the first): {'x', 'series': {name: y}, 'xlabel', 'ylabel',
    'title', 'keys'}. Components give one series each, several cases are prefixed with the case name."""
    curves = data["curves"]
    keys = list(curves)
    if not keys:
        raise ValueError("the probe has no curves")
    k = key if key in curves else keys[0]
    c = curves[k]
    cases = c["cases"]
    series: dict[str, np.ndarray] = {}
    n = 0
    for case, v in cases.items():
        for comp, y in _columns(_amp(v, phase), c.get("components")).items():
            series[" ".join(x for x in ((case if len(cases) > 1 else ""), comp) if x) or quantity_name(k)] = y
            n = len(y)
    x = np.asarray(data.get("values") or [], float)
    peaks = not len(x)                                      # response spectrum: peak values without an axis
    if peaks:
        x = np.arange(1, n + 1, dtype=float)
    unit = unit_text(c.get("unit", ""))
    ylab = f"{quantity_name(k)} [{unit}]" if unit else quantity_name(k)
    return {"x": x, "series": series, "xlabel": axis_label("" if peaks else data.get("axis") or ""),
            "ylabel": tr("phase [°]") if phase else ylab,
            "title": tr("Probe {name}: {quantity}", name=data.get("probe", ""), quantity=quantity_name(k)), "keys": keys}


def bolt_force(component: str) -> str:
    """The name of a section force of a bolt: 'Vy' -> 'Shear force Vy'."""
    return enum_title(component, "bolt_force")


def bolt_series(data: dict, components: tuple[str, ...] = DEFAULT_BOLT_COMPONENTS, phase: bool = False) -> dict:
    """Series of a `bolt_curves` result for the given section force components."""
    comps = list(data.get("components") or [])
    sel = [c for c in components if c in comps] or comps[:1]
    series: dict[str, np.ndarray] = {}
    cases = data["cases"]
    for case, v in cases.items():
        a = _amp(v, phase)
        for c in sel:
            series[" ".join(x for x in ((case if len(cases) > 1 else ""), bolt_force(c)) if x)] = a[:, comps.index(c)]
    x = np.asarray(data.get("values") or [], float)
    if not len(x):
        x = np.arange(1, len(next(iter(series.values()))) + 1, dtype=float) if series else x
    return {"x": x, "series": series, "xlabel": axis_label(data.get("axis") or ""),
            "ylabel": tr("phase [°]") if phase else ", ".join(map(bolt_force, sel)),
            "title": tr("Bolt {name}", name=data.get("bolt", "")), "components": comps}


def history_series(out: dict, field: str = "") -> dict:
    """Series of a `probe_point(history=True)` result: the field at the point over the output times, one series per case."""
    hist = out.get("history")
    if not hist:
        raise ValueError("the result has no time history (probe_point with history=True on a time-dependent result)")
    cases = list(hist)
    fields = list(hist[cases[0]])
    f = field if field in fields else fields[0]
    series = {(case if len(cases) > 1 else quantity_text(f)): np.asarray(hist[case][f], float) for case in cases}
    p = [round(float(v), 3) for v in out["point"]]
    return {"x": np.asarray(out["times"], float), "series": series, "xlabel": axis_label("time_s"), "ylabel": quantity_text(f),
            "title": tr("{quantity} at {point}", quantity=quantity_text(f), point=p), "fields": fields}


_PATH_GROUPS = (("Stress", ("von Mises", "Tresca", "S1", "S2", "S3")), ("Stress components", ("Sxx", "Syy", "Szz", "Sxy", "Sxz", "Syz")),
                ("Displacement", ("|U|", "Ux", "Uy", "Uz")))


def tool_plots(out) -> list[dict]:
    """The charts of the output of a tool, each like `probe_series`: the fields along a path (one chart per kind of field), the
    growth of a crack, the value of a convergence study over the size of the mesh."""
    if not isinstance(out, dict):
        return []
    s, values, grow, levels = out.get("s_mm"), out.get("values"), out.get("growth"), out.get("levels")
    if isinstance(s, list) and len(s) >= 2 and isinstance(values, dict):
        left = {k: v for k, v in values.items() if isinstance(v, list) and len(v) == len(s) and all(isinstance(x, (int, float)) for x in v)}
        groups = [(tr(name), [k for k in left if k.split(" [")[0] in stems]) for name, stems in _PATH_GROUPS]
        known = {k for _, ks in groups for k in ks}
        groups += [(quantity_text(k), [k]) for k in left if k not in known]
        return [{"x": s, "series": {quantity_text(k): left[k] for k in ks}, "xlabel": "s [mm]",
                 "ylabel": quantity_text(ks[0]) if len(ks) == 1 else f"{name} [{ks[0].split(' [')[-1]}", "title": name} for name, ks in groups if ks]
    if isinstance(grow, dict) and len(grow.get("x") or []) >= 2:
        return [{"x": grow["x"], "series": {tr("Depth a"): grow["a"], tr("Half length c"): grow["c"]}, "xlabel": tr("Load cycles"),
                 "ylabel": "a, c [mm]", "title": tr("Growth of the crack")}]
    if isinstance(levels, list) and len(levels) >= 2 and all(isinstance(r, dict) and isinstance(r.get("value"), (int, float)) and r.get("nodes") for r in levels):
        x = [r["nodes"] for r in levels]
        far = out.get("extrapolated")
        series = {tr("Computed"): [r["value"] for r in levels], **({tr("Extrapolated"): [far] * len(x)} if isinstance(far, (int, float)) else {})}
        name = enum_title(str(out.get("quantity") or ""), "quantity")
        return [{"x": x, "series": series, "xlabel": tr("Nodes of the mesh"), "ylabel": name, "title": name}]
    return []


# ------------------------------------------------------------------------------------------------ the chart
_CURVE_COLORS = ("#3b82f6", "#ef4444", "#10b981", "#f59e0b", "#8b5cf6", "#06b6d4", "#ec4899", "#84cc16")


class CurvePlot(QWidget):
    """A line chart of named series with axis titles drawn with QPainter; `series_points(name)` reads back what is plotted."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMinimumHeight(140)
        self._series: dict[str, np.ndarray] = {}
        self.clear()

    def title(self) -> str:
        return self._title

    def ylabel(self) -> str:
        return self._ylabel

    def clear(self) -> None:
        self._series.clear()
        self._xlabel = ""
        self._ylabel = ""
        self._title = ""
        self._logx = False
        self._logy = False
        self._symbols = False
        self._xrange: tuple[float, float] = (0.0, 1.0)
        self._yrange: tuple[float, float] = (0.0, 1.0)
        self.update()

    def set_series(self, x, series: dict[str, np.ndarray], xlabel: str = "", ylabel: str = "", title: str = "",
                   logx: bool = False, logy: bool = False, symbols: bool = False) -> None:
        """Plot `series` {name: y} over x. Log axes drop the points that are not positive. `symbols`: the texts have engineering
        symbols (F_M,max is drawn with a subscript); names from a project are drawn as they are."""
        self.clear()
        self._symbols = symbols
        x = np.asarray(x, float)
        xs, ys = [], []
        for name, y in series.items():
            y = np.asarray(y, float)
            xv = x[:len(y)]
            ok = np.isfinite(xv) & np.isfinite(y) & ((xv > 0) if logx else True) & ((y > 0) if logy else True)
            pts = np.column_stack([xv[ok], y[ok]]) if ok.any() else np.zeros((0, 2), float)
            self._series[name] = pts
            if len(pts):
                xs.append(pts[:, 0])
                ys.append(pts[:, 1])
        self._xlabel, self._ylabel, self._title = xlabel, ylabel, title
        self._logx, self._logy = logx, logy
        allx = np.concatenate(xs) if xs else np.zeros(0)
        ally = np.concatenate(ys) if ys else np.zeros(0)
        if len(allx):
            xlo, xhi = float(allx.min()), float(allx.max())
            if logx:
                self._xrange = (xlo, xhi if xhi > xlo else xlo * 10.0)
            else:
                self._xrange = (xlo, xhi if xhi > xlo else xlo + 1.0)
        elif logx:
            self._xrange = (1.0, 10.0)
        if len(ally):
            lo, hi = float(ally.min()), float(ally.max())
            if logy:
                self._yrange = (lo, hi if hi > lo else lo * 10.0)
            else:
                pad = 0.05 * (hi - lo) if hi > lo else (abs(lo) * 0.05 or 1.0)
                self._yrange = (lo - pad, hi + pad)
        elif logy:
            self._yrange = (1.0, 10.0)
        self.update()

    def series_names(self) -> list[str]:
        return list(self._series)

    def series_points(self, name: str) -> np.ndarray:
        """(n, 2) points of a plotted series."""
        return self._series[name].copy()

    def show_data(self, d: dict, **kw) -> None:
        """Plot the dict of `probe_series` / `bolt_series` / `history_series`."""
        self.set_series(d["x"], d["series"], d["xlabel"], d["ylabel"], d["title"], **kw)

    def save_png(self, path: str) -> bool:
        return self.grab().save(str(path), "PNG")

    @staticmethod
    def _frac(v: np.ndarray, rng: tuple[float, float], log: bool) -> np.ndarray:
        """Position 0..1 of the values v on an axis of this range (log10 on a log axis)."""
        lo, hi = rng
        if log:
            lo, hi, v = np.log10(lo), np.log10(hi), np.log10(v)
        return (v - lo) / (hi - lo or 1.0)

    @staticmethod
    def _value_at(t: float, rng: tuple[float, float], log: bool) -> float:
        """The value at the position t (0..1) of an axis."""
        lo, hi = rng
        return 10 ** (np.log10(lo) + t * (np.log10(hi) - np.log10(lo))) if log else lo + t * (hi - lo)

    def _text(self, p: QPainter, rect: QRectF, text: str, left: bool = False) -> None:
        if self._symbols:
            draw_symbols(p, rect, text, left)
        else:
            p.drawText(rect, Qt.AlignmentFlag.AlignVCenter | (Qt.AlignmentFlag.AlignLeft if left else Qt.AlignmentFlag.AlignHCenter), text)

    def paintEvent(self, event) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        pal = self.palette()
        bg = pal.color(QPalette.ColorRole.Base)
        fg = pal.color(QPalette.ColorRole.Text)
        grid_col = QColor(fg)
        grid_col.setAlpha(35)
        axis_col = QColor(fg)
        axis_col.setAlpha(140)
        p.fillRect(self.rect(), bg)

        fm = QFontMetrics(self.font())
        top_pad = (fm.height() + 10) if self._title else 12
        legend = list(self._series) != [self._title]                 # one curve under its own name needs no legend
        leg_h = (fm.height() + 10) if self._series and legend else 0
        bot_pad = fm.height() * 2 + 12 + leg_h
        n_x = N_TICKS
        x_ticks = [f"{self._value_at(i / n_x, self._xrange, self._logx):.4g}" for i in range(n_x + 1)]
        right_pad = max(16, fm.horizontalAdvance(x_ticks[-1]) // 2 + 6)                    # half of the last number is outside the chart
        height = max(30.0, self.height() - top_pad - bot_pad)
        n_y = max(1, min(N_TICKS, int(height / (1.4 * fm.height()))))          # a low chart has fewer numbers
        y_ticks = [f"{self._value_at(i / n_y, self._yrange, self._logy):.4g}" for i in range(n_y + 1)]
        name_w = fm.height() + 6 if self._ylabel else 0                                    # the upright name, then the numbers
        left_pad = max(68, name_w + max(map(fm.horizontalAdvance, y_ticks)) + 10)
        plot = QRectF(left_pad, top_pad, max(40.0, self.width() - left_pad - right_pad), height)

        if self._title:
            p.setPen(fg)
            f = p.font()
            f.setBold(True)
            p.setFont(f)
            self._text(p, QRectF(left_pad, 2, plot.width(), fm.height() + 6), self._title)
            f.setBold(False)
            p.setFont(f)

        # grid and ticks
        has_pts = any(len(pts) for pts in self._series.values())
        for i in range(n_x + 1):
            gx = plot.left() + i / n_x * plot.width()
            p.setPen(QPen(grid_col, 1.0))
            p.drawLine(QPointF(gx, plot.top()), QPointF(gx, plot.bottom()))
            if has_pts:
                p.setPen(fg)
                p.drawText(QRectF(gx - 40, plot.bottom() + 2, 80, fm.height()), Qt.AlignmentFlag.AlignCenter, x_ticks[i])
        for i, text in enumerate(y_ticks):
            gy = plot.bottom() - i / n_y * plot.height()
            p.setPen(QPen(grid_col, 1.0))
            p.drawLine(QPointF(plot.left(), gy), QPointF(plot.right(), gy))
            if has_pts:
                p.setPen(fg)
                p.drawText(QRectF(name_w, gy - fm.height() / 2, left_pad - 6 - name_w, fm.height()),
                           Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter, text)

        p.setPen(QPen(axis_col, 1.0))
        p.drawRect(plot)

        p.setPen(fg)
        if self._xlabel:
            self._text(p, QRectF(plot.left(), plot.bottom() + fm.height() + 4, plot.width(), fm.height()), self._xlabel)
        if self._ylabel:
            p.save()
            p.translate(fm.height() / 2 + 3, plot.center().y())
            p.rotate(-90)
            self._text(p, QRectF(-plot.height() / 2, -fm.height() / 2, plot.height(), fm.height()), self._ylabel)
            p.restore()

        p.save()
        p.setClipRect(plot.adjusted(-1, -1, 1, 1))
        for idx, (name, pts) in enumerate(self._series.items()):
            if not len(pts):
                continue
            col = QColor(_CURVE_COLORS[idx % len(_CURVE_COLORS)])
            p.setPen(QPen(col, 1.8))
            xs = plot.left() + self._frac(pts[:, 0], self._xrange, self._logx) * plot.width()
            ys = plot.bottom() - self._frac(pts[:, 1], self._yrange, self._logy) * plot.height()
            if len(pts) == 1:
                p.drawEllipse(QPointF(float(xs[0]), float(ys[0])), 3.0, 3.0)
            else:
                path = QPainterPath(QPointF(float(xs[0]), float(ys[0])))
                for px, py in zip(xs[1:], ys[1:]):
                    path.lineTo(float(px), float(py))
                p.drawPath(path)
        p.restore()

        if self._series and legend:
            lx = plot.left()
            ly = self.height() - fm.height() - 4
            for idx, name in enumerate(self._series):
                col = QColor(_CURVE_COLORS[idx % len(_CURVE_COLORS)])
                p.setPen(QPen(col, 2.5))
                p.drawLine(QPointF(lx, ly + fm.height() / 2), QPointF(lx + 14, ly + fm.height() / 2))
                p.setPen(fg)
                tw = (symbol_width(p.font(), name) if self._symbols else fm.horizontalAdvance(name)) + 12
                self._text(p, QRectF(lx + 18, ly, tw, fm.height()), name, left=True)
                lx += 18 + tw
                if lx > self.width() - 40:
                    break


class PlotsWidget(QWidget):
    """Plots of a solved analysis: a probe (probe_curves), an FE bolt (bolt_curves) or the history of a field at a point of a
    time-dependent result (probe_point). Choose the source with the combo boxes or call `show_probe`, `show_bolt`,
    `show_point_history` directly; `set_point(xyz)` (connect it to `VtkViewer.pointProbed`) plots the history at a
    clicked point. Signal `plotted(title)` after every successful plot."""

    plotted = Signal(str)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.session = None
        self.analysis = ""
        self._point: list[float] | None = None
        self.cmb_source, self.cmb_item = NamedCombo(tr), NamedCombo(tr)
        self.cmb_qty, self.cmb_case = NamedCombo(self._quantity), NamedCombo(self._case)
        self.chk_phase, self.chk_logx = QCheckBox("phase"), QCheckBox("log f")
        self.lbl = QLabel("")
        self.lbl.setTextFormat(Qt.TextFormat.PlainText)              # errors name the items of the project
        self.plot = CurvePlot()
        for c in (self.cmb_source, self.cmb_item, self.cmb_qty, self.cmb_case):
            c.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)      # filled only later: the name must not be cut off
        row = QHBoxLayout()
        for w in (QLabel("Plot"), self.cmb_source, self.cmb_item, self.cmb_qty, self.cmb_case, self.chk_phase, self.chk_logx):
            row.addWidget(w)
        row.addStretch(1)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addLayout(row)
        lay.addWidget(self.lbl)
        lay.addWidget(self.plot, 1)
        self.cmb_source.currentIndexChanged.connect(self._source_changed)
        for w in (self.cmb_item, self.cmb_qty, self.cmb_case):
            w.activated.connect(lambda _i: self.refresh())
        self.chk_phase.toggled.connect(lambda _b: self.refresh())
        self.chk_logx.toggled.connect(lambda _b: self.refresh())

    def _quantity(self, code: str) -> str:
        return bolt_force(code) if self.cmb_source.currentText() == "Bolt" else quantity_text(code)

    @staticmethod
    def _case(name: str) -> str:
        return case_text(name) if name else tr("(all cases)")

    # ------------------------------------------------------------------------------------------------ session
    def set_session(self, session, analysis: str) -> None:
        """Choose the analysis: lists its probes, its FE bolts and, for a time-dependent result, the point history."""
        self.session, self.analysis = session, analysis
        self.plot.clear()
        self.cmb_source.blockSignals(True)
        self.cmb_source.clear()
        self._sources: dict[str, list[str]] = {}
        try:
            a = session.project_data().analysis(analysis)
            probes = [p.name for p in a.probes if getattr(p, "name", "")]
            res = session.results(analysis)
        except Exception:
            probes, res = [], None
        if probes and hasattr(res, "probe_curves"):
            self._sources["Probe"] = probes
        if res is not None and getattr(res, "bolts", None):
            self._sources["Bolt"] = list(res.bolts)
        if res is not None and describe(res).times is not None:
            self._sources["Point history"] = ["(click a point)"]
        self.cmb_source.addItems(list(self._sources))
        self.cmb_source.blockSignals(False)
        self._source_changed()

    @property
    def sources(self) -> list[str]:
        return list(getattr(self, "_sources", {}))

    def _source_changed(self, *_a) -> None:
        src = self.cmb_source.currentText()
        self.cmb_item.clear()
        self.cmb_item.addItems(self._sources.get(src, []) if src else [])
        self.cmb_qty.clear()
        self.cmb_case.clear()
        self.chk_phase.setVisible(src in ("Probe", "Bolt"))
        self.chk_logx.setVisible(src in ("Probe", "Bolt"))
        self.refresh()

    def refresh(self) -> None:
        """Plot what the combo boxes select."""
        src, item = self.cmb_source.currentText(), self.cmb_item.currentText()
        try:
            if src == "Probe" and item:
                self.show_probe(item, self.cmb_qty.currentText(), self.cmb_case.currentText())
            elif src == "Bolt" and item:
                self.show_bolt(item, self.cmb_case.currentText(), self.cmb_qty.currentText())
            elif src == "Point history" and self._point is not None:
                self.show_point_history(self._point, self.cmb_qty.currentText(), self.cmb_case.currentText())
            else:
                self.plot.clear()
                self.lbl.setText(tr("Click a point on the model in probe mode.") if src == "Point history" else "")
        except Exception as e:                              # a plot of what the session cannot give: say it
            self.plot.clear()
            self.lbl.setText(problem(e))

    def _fill(self, combo: QComboBox, items: list[str]) -> None:
        cur = combo.currentText()
        combo.blockSignals(True)
        combo.clear()
        combo.addItems(items)
        if cur in items:
            combo.setCurrentText(cur)
        combo.blockSignals(False)

    # ------------------------------------------------------------------------------------------------ plots
    def show_probe(self, probe: str, quantity: str = "", case: str = "") -> dict:
        """Plot `probe_curves` of a probe; quantity = a quantity or key (empty = the first key)."""
        data = self.session.run("probe_curves", analysis=self.analysis, probe=probe, quantity="", case=case)
        d = probe_series(data, quantity, self.chk_phase.isChecked())
        self._fill(self.cmb_qty, d["keys"])
        self._fill(self.cmb_case, ["", *self._cases_of(data["curves"])])
        self.lbl.setText("")
        self.plot.show_data(d, logx=self.chk_logx.isChecked() and data["kind"] in ("harmonic", "random") and bool(len(d["x"])) and d["x"].min() > 0)
        self.plotted.emit(d["title"])
        return d

    def show_bolt(self, bolt: str, case: str = "", component: str = "") -> dict:
        data = self.session.run("bolt_curves", analysis=self.analysis, bolt=bolt, case=case)
        comps = list(data["components"])
        d = bolt_series(data, (component,) if component in comps else DEFAULT_BOLT_COMPONENTS, self.chk_phase.isChecked())
        self._fill(self.cmb_qty, comps)
        self._fill(self.cmb_case, ["", *list(data["cases"])])
        self.lbl.setText("")
        self.plot.show_data(d, logx=self.chk_logx.isChecked() and data["kind"] in ("harmonic", "random") and bool(len(d["x"])) and d["x"].min() > 0)
        self.plotted.emit(d["title"])
        return d

    def show_point_history(self, point, field: str = "", case: str = "") -> dict:
        """Plot a field over the output times at a point (command `probe_point` with history)."""
        out = self.session.run("probe_point", analysis=self.analysis, point=list(map(float, point)), case=case, field="", history=True)
        d = history_series(out, field)
        self._point = [float(v) for v in point]
        self._fill(self.cmb_qty, d["fields"])
        self._fill(self.cmb_case, ["", *list(out["history"])])
        self.lbl.setText("")
        self.plot.show_data(d)
        self.plotted.emit(d["title"])
        return d

    def set_point(self, xyz) -> None:
        """Slot for `VtkViewer.pointProbed`: plot the history at the clicked point (source 'Point history' when it exists)."""
        self._point = [float(v) for v in xyz]
        if "Point history" in self.sources:
            self.cmb_source.setCurrentText("Point history")
            self.refresh()

    @staticmethod
    def _cases_of(curves: dict) -> list[str]:
        return list(next(iter(curves.values()))["cases"]) if curves else []
