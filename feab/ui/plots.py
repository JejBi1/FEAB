"""Curve plots (Qt Charts): probe curves, bolt section forces and the time history of a field at a point.

`CurvePlot` plots named series; the pure functions `probe_series`, `bolt_series` and `history_series` turn the JSON of the
session commands (`probe_curves`, `bolt_curves`, `probe_point(history=True)`) into series. `PlotsWidget` adds the choice of
the source and quantity and runs the commands on a session."""
from __future__ import annotations

import numpy as np
from PySide6.QtCharts import QChart, QChartView, QLineSeries, QLogValueAxis, QValueAxis
from PySide6.QtCore import QPointF, Qt, Signal
from PySide6.QtGui import QPainter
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
class CurvePlot(QWidget):
    """A line chart of named series with axis titles; `series_points(name)` reads back what is plotted."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.chart = QChart()
        self.chart.legend().setVisible(True)
        self.chart.legend().setAlignment(Qt.AlignmentFlag.AlignBottom)
        self.view = QChartView(self.chart)
        self.view.setRenderHint(QPainter.RenderHint.Antialiasing)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.view)
        self._series: dict[str, QLineSeries] = {}

    def clear(self) -> None:
        self.chart.removeAllSeries()
        for ax in self.chart.axes():
            self.chart.removeAxis(ax)
        self._series.clear()
        self.chart.setTitle("")

    def set_series(self, x, series: dict[str, np.ndarray], xlabel: str = "", ylabel: str = "", title: str = "",
                   logx: bool = False, logy: bool = False) -> None:
        """Plot `series` {name: y} over x. Log axes drop the points that are not positive."""
        self.clear()
        x = np.asarray(x, float)
        xs, ys = [], []
        for name, y in series.items():
            y = np.asarray(y, float)
            s = QLineSeries()
            s.setName(name)
            ok = np.isfinite(x[:len(y)]) & np.isfinite(y) & ((x[:len(y)] > 0) if logx else True) & ((y > 0) if logy else True)
            s.replace([QPointF(float(a), float(b)) for a, b in zip(x[:len(y)][ok], y[ok])])
            self.chart.addSeries(s)
            self._series[name] = s
            xs.append(x[:len(y)][ok])
            ys.append(y[ok])
        ax = QLogValueAxis() if logx else QValueAxis()
        ay = QLogValueAxis() if logy else QValueAxis()
        ax.setTitleText(xlabel)
        ay.setTitleText(ylabel)
        if not logx:
            ax.setLabelFormat("%.4g")
        if not logy:
            ay.setLabelFormat("%.4g")
        self.chart.addAxis(ax, Qt.AlignmentFlag.AlignBottom)
        self.chart.addAxis(ay, Qt.AlignmentFlag.AlignLeft)
        for s in self._series.values():
            s.attachAxis(ax)
            s.attachAxis(ay)
        allx = np.concatenate(xs) if xs else np.zeros(0)
        ally = np.concatenate(ys) if ys else np.zeros(0)
        if len(allx):
            ax.setRange(float(allx.min()), float(allx.max()) if allx.max() > allx.min() else float(allx.min()) + 1.0)
        if len(ally):
            lo, hi = float(ally.min()), float(ally.max())
            pad = 0.05 * (hi - lo) if hi > lo else (abs(lo) * 0.05 or 1.0)
            ay.setRange(lo if logy else lo - pad, hi if logy else hi + pad)
        self.chart.setTitle(title)

    def series_names(self) -> list[str]:
        return list(self._series)

    def series_points(self, name: str) -> np.ndarray:
        """(n, 2) points of a plotted series."""
        return np.array([[p.x(), p.y()] for p in self._series[name].points()]).reshape(-1, 2)

    def show_data(self, d: dict, **kw) -> None:
        """Plot the dict of `probe_series` / `bolt_series` / `history_series`."""
        self.set_series(d["x"], d["series"], d["xlabel"], d["ylabel"], d["title"], **kw)

    def save_png(self, path: str) -> bool:
        return self.view.grab().save(str(path), "PNG")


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
