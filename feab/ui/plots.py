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
from feab.ui.i18n import tr

DEFAULT_BOLT_COMPONENTS = ("N", "F_clamp")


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
        return "peak"
    name, _, unit = axis.rpartition("_")
    return f"{name} [{unit}]" if name else axis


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
            series[" ".join(x for x in ((case if len(cases) > 1 else ""), comp) if x) or k] = y
            n = len(y)
    x = np.asarray(data.get("values") or [], float)
    peaks = not len(x)                                      # response spectrum: peak values without an axis
    if peaks:
        x = np.arange(1, n + 1, dtype=float)
    unit = c.get("unit", "")
    ylab = f"{k} [{unit}]" if unit else k
    return {"x": x, "series": series, "xlabel": axis_label("" if peaks else data.get("axis") or ""),
            "ylabel": "phase [deg]" if phase else ylab, "title": f"Probe {data.get('probe', '')}: {k}", "keys": keys}


def bolt_series(data: dict, components: tuple[str, ...] = DEFAULT_BOLT_COMPONENTS, phase: bool = False) -> dict:
    """Series of a `bolt_curves` result for the given section force components."""
    comps = list(data.get("components") or [])
    sel = [c for c in components if c in comps] or comps[:1]
    series: dict[str, np.ndarray] = {}
    cases = data["cases"]
    for case, v in cases.items():
        a = _amp(v, phase)
        for c in sel:
            series[" ".join(x for x in ((case if len(cases) > 1 else ""), c) if x)] = a[:, comps.index(c)]
    x = np.asarray(data.get("values") or [], float)
    if not len(x):
        x = np.arange(1, len(next(iter(series.values()))) + 1, dtype=float) if series else x
    return {"x": x, "series": series, "xlabel": axis_label(data.get("axis") or ""), "ylabel": "phase [deg]" if phase else ", ".join(sel),
            "title": f"Bolt {data.get('bolt', '')}", "components": comps}


def history_series(out: dict, field: str = "") -> dict:
    """Series of a `probe_point(history=True)` result: the field at the point over the output times, one series per case."""
    hist = out.get("history")
    if not hist:
        raise ValueError("the result has no time history (probe_point with history=True on a time-dependent result)")
    cases = list(hist)
    fields = list(hist[cases[0]])
    f = field if field in fields else fields[0]
    series = {(case if len(cases) > 1 else f): np.asarray(hist[case][f], float) for case in cases}
    p = [round(float(v), 3) for v in out["point"]]
    return {"x": np.asarray(out["times"], float), "series": series, "xlabel": "time [s]", "ylabel": f,
            "title": f"{f} at {p}", "fields": fields}


# ------------------------------------------------------------------------------------------------ the chart
_CURVE_COLORS = ("#3b82f6", "#ef4444", "#10b981", "#f59e0b", "#8b5cf6", "#06b6d4", "#ec4899", "#84cc16")


class CurvePlot(QWidget):
    """A line chart of named series with axis titles drawn with QPainter; `series_points(name)` reads back what is plotted."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMinimumHeight(140)
        self._series: dict[str, np.ndarray] = {}
        self._xlabel = ""
        self._ylabel = ""
        self._title = ""
        self._logx = False
        self._logy = False
        self._xrange: tuple[float, float] = (0.0, 1.0)
        self._yrange: tuple[float, float] = (0.0, 1.0)

    def title(self) -> str:
        return self._title

    def xlabel(self) -> str:
        return self._xlabel

    def ylabel(self) -> str:
        return self._ylabel

    def clear(self) -> None:
        self._series.clear()
        self._xlabel = ""
        self._ylabel = ""
        self._title = ""
        self._logx = False
        self._logy = False
        self._xrange = (0.0, 1.0)
        self._yrange = (0.0, 1.0)
        self.update()

    def set_series(self, x, series: dict[str, np.ndarray], xlabel: str = "", ylabel: str = "", title: str = "",
                   logx: bool = False, logy: bool = False) -> None:
        """Plot `series` {name: y} over x. Log axes drop the points that are not positive."""
        self.clear()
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

    def _map_x(self, v: np.ndarray, rect: QRectF) -> np.ndarray:
        lo, hi = self._xrange
        if self._logx:
            lo, hi = np.log10(lo), np.log10(hi)
            val = np.log10(v)
        else:
            val = v
        span = hi - lo or 1.0
        return rect.left() + (val - lo) / span * rect.width()

    def _map_y(self, v: np.ndarray, rect: QRectF) -> np.ndarray:
        lo, hi = self._yrange
        if self._logy:
            lo, hi = np.log10(lo), np.log10(hi)
            val = np.log10(v)
        else:
            val = v
        span = hi - lo or 1.0
        return rect.bottom() - (val - lo) / span * rect.height()

    def paintEvent(self, event) -> None:                      # noqa: N802 (Qt name)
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
        leg_h = (fm.height() + 10) if self._series else 0
        bot_pad = fm.height() * 2 + 12 + leg_h
        left_pad = 68
        right_pad = 16
        plot = QRectF(left_pad, top_pad, max(40.0, self.width() - left_pad - right_pad),
                      max(30.0, self.height() - top_pad - bot_pad))

        if self._title:
            p.setPen(fg)
            f = p.font()
            f.setBold(True)
            p.setFont(f)
            p.drawText(QRectF(left_pad, 2, plot.width(), fm.height() + 6), Qt.AlignmentFlag.AlignCenter, self._title)
            f.setBold(False)
            p.setFont(f)

        # grid and ticks
        has_pts = any(len(pts) for pts in self._series.values())
        n_ticks = 5
        for i in range(n_ticks + 1):
            t = i / n_ticks
            gx = plot.left() + t * plot.width()
            gy = plot.bottom() - t * plot.height()
            p.setPen(QPen(grid_col, 1.0))
            p.drawLine(QPointF(gx, plot.top()), QPointF(gx, plot.bottom()))
            p.drawLine(QPointF(plot.left(), gy), QPointF(plot.right(), gy))
            if has_pts:
                xv = (10 ** (np.log10(self._xrange[0]) + t * (np.log10(self._xrange[1]) - np.log10(self._xrange[0])))
                      if self._logx else self._xrange[0] + t * (self._xrange[1] - self._xrange[0]))
                yv = (10 ** (np.log10(self._yrange[0]) + t * (np.log10(self._yrange[1]) - np.log10(self._yrange[0])))
                      if self._logy else self._yrange[0] + t * (self._yrange[1] - self._yrange[0]))
                p.setPen(fg)
                p.drawText(QRectF(gx - 34, plot.bottom() + 2, 68, fm.height()), Qt.AlignmentFlag.AlignCenter, f"{xv:.4g}")
                p.drawText(QRectF(4, gy - fm.height() / 2, left_pad - 10, fm.height()),
                           Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter, f"{yv:.4g}")

        p.setPen(QPen(axis_col, 1.0))
        p.drawRect(plot)

        p.setPen(fg)
        if self._xlabel:
            p.drawText(QRectF(plot.left(), plot.bottom() + fm.height() + 4, plot.width(), fm.height()),
                       Qt.AlignmentFlag.AlignCenter, self._xlabel)
        if self._ylabel:
            p.save()
            p.translate(14, plot.center().y())
            p.rotate(-90)
            p.drawText(QRectF(-plot.height() / 2, -fm.height() / 2, plot.height(), fm.height()),
                       Qt.AlignmentFlag.AlignCenter, self._ylabel)
            p.restore()

        p.save()
        p.setClipRect(plot.adjusted(-1, -1, 1, 1))
        for idx, (name, pts) in enumerate(self._series.items()):
            if not len(pts):
                continue
            col = QColor(_CURVE_COLORS[idx % len(_CURVE_COLORS)])
            p.setPen(QPen(col, 1.8))
            xs = self._map_x(pts[:, 0], plot)
            ys = self._map_y(pts[:, 1], plot)
            if len(pts) == 1:
                p.drawEllipse(QPointF(float(xs[0]), float(ys[0])), 3.0, 3.0)
            else:
                path = QPainterPath(QPointF(float(xs[0]), float(ys[0])))
                for px, py in zip(xs[1:], ys[1:]):
                    path.lineTo(float(px), float(py))
                p.drawPath(path)
        p.restore()

        if self._series:
            lx = plot.left()
            ly = self.height() - fm.height() - 4
            for idx, name in enumerate(self._series):
                col = QColor(_CURVE_COLORS[idx % len(_CURVE_COLORS)])
                p.setPen(QPen(col, 2.5))
                p.drawLine(QPointF(lx, ly + fm.height() / 2), QPointF(lx + 14, ly + fm.height() / 2))
                p.setPen(fg)
                tw = fm.horizontalAdvance(name) + 12
                p.drawText(QRectF(lx + 18, ly, tw, fm.height()), Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, name)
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
        self.cmb_source, self.cmb_item, self.cmb_qty, self.cmb_case = QComboBox(), QComboBox(), QComboBox(), QComboBox()
        self.chk_phase, self.chk_logx = QCheckBox("phase"), QCheckBox("log f")
        self.lbl = QLabel("")
        self.lbl.setTextFormat(Qt.TextFormat.PlainText)              # errors name the items of the project
        self.plot = CurvePlot()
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
            self.lbl.setText(str(e))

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
