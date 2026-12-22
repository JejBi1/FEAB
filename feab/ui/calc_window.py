"""The window of the analytic calculators (command `calculate`).

A ribbon of the calculators in groups (`GROUPS`) above; under it
on the left the title, what it computes, an animated schematic (`calc_diagrams.diagram_svg` in a QSvgWidget, the static
picture without it; it follows the form, redrawn 250 ms after the last change, and after Calculate shows the result), the
form (fields with readable names, units, help) with the buttons Example (the worked example of
the calculator: schema "x-example") and Calculate; on the right the result for people (`calc_result.CalcResultView`).
A calculator that is not in `GROUPS` (a newer one) gets a group "Other", so nothing registered is lost."""
from __future__ import annotations

import json

from PySide6.QtCore import QByteArray, QSize, Qt, QTimer
from PySide6.QtWidgets import (QDialog, QHBoxLayout, QLabel, QPushButton, QScrollArea, QSplitter, QVBoxLayout, QWidget)

from feab import modules
from feab.app.session import CommandError
from feab.model import SchemaError
from feab.ui import calc_diagrams, i18n, theme
from feab.ui.calc_result import CalcResultView
from feab.ui.forms import SchemaForm
from feab.ui.ribbon import Item, Ribbon
from feab.ui.richtext import symbol_html

# (group caption, [(kind, short label, icon)]) in the order of the ribbon
GROUPS: list[tuple[str, list[tuple[str, str, str]]]] = [
    ("Sections and beams", [("section", "Cross-section", "steel"), ("beam", "Beam", "beam"),
                            ("continuous_beam", "Continuous beam", "cbeam"), ("curved_beam", "Curved bar", "curved"),
                            ("ring", "Ring", "ring"), ("torsion_section", "Torsion", "torsion"),
                            ("beam_torsion", "Bending + torsion", "shaft")]),
    ("Stability", [("column", "Column", "column")]),
    ("Joints", [("bolt_joint", "Bolted joint", "bolt"), ("bolt_group", "Bolt group", "boltgroup"), ("weld", "Welds", "weld"),
                ("bonded_lap", "Bonded joint", "lap"), ("press_fit", "Press fit", "pressfit"), ("snap_fit", "Snap-fit", "snap"),
                ("key_spline", "Key, spline", "key"), ("pin", "Pin", "pin"), ("rivet", "Rivets", "rivet"),
                ("flange", "Flange", "flange")]),
    ("Plates", [("plate", "Plate", "plate")]),
    ("Dynamics", [("natural_frequency", "Frequencies", "sine"), ("damping", "Damping", "damping"),
                  ("critical_speed", "Critical speed", "rotor")]),
    ("Machine parts", [("friction", "Friction", "friction"), ("helical_spring", "Springs", "spring"), ("shaft", "Shaft", "shaft"),
                       ("rolling_bearing", "Bearings", "bearing")]),
    ("Materials", [("hardness", "Hardness", "hardness")]),
]
DIAGRAM_SIZE = QSize(400, 170)
REDRAW_MS = 250                     # the schematic follows the form this long after the last change


def ribbon_groups(kinds: dict) -> list[tuple[str, list[tuple[str, str, str]]]]:
    """`GROUPS` of the registered calculators with those of the optional modules, the others in a group 'Other' (a calculator is
    never hidden)."""
    groups = {c: list(items) for c, items in GROUPS}
    for k, view in modules.calculators().items():
        groups.setdefault(view.group, []).append((k, view.label, view.icon))
    listed = {k for items in groups.values() for k, _l, _i in items}
    out = [(c, [x for x in items if x[0] in kinds]) for c, items in groups.items()]
    rest = [(k, str(kinds[k].get("title") or k), "calc") for k in sorted(kinds) if k not in listed]
    return [g for g in out if g[1]] + ([("Other", rest)] if rest else [])


class CalculatorDialog(QDialog):
    """The calculators (see the module text). `kind` = the calculator shown first."""

    def __init__(self, session, kinds: dict, kind: str = "", parent: QWidget | None = None, theme_name: str = "dark",
                 icon_px: int = 0) -> None:
        super().__init__(parent)
        self.session, self.kinds, self._theme_name = session, kinds, theme_name
        self.setWindowTitle(i18n.tr("Analytic Calculator"))
        self.resize(1180, 760)
        self.ribbon = Ribbon(self)
        if icon_px:
            self.ribbon.icon_px = icon_px
        self.ribbon.set_groups([(cap, [Item(k, label, icon, lambda k=k: self.select(k), str(kinds[k].get("title") or k), True)
                                       for k, label, icon in items]) for cap, items in ribbon_groups(kinds)],
                               theme.palette(theme_name)["ribbon_icon"])
        ribbon_area = QScrollArea(self)
        ribbon_area.setObjectName("ribbonArea")
        ribbon_area.setWidget(self.ribbon)
        ribbon_area.setWidgetResizable(True)
        ribbon_area.setFrameShape(QScrollArea.Shape.NoFrame)
        ribbon_area.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        ribbon_area.setFixedHeight(self.ribbon.icon_px + 62)

        left = QWidget(self)
        lv = QVBoxLayout(left)
        lv.setContentsMargins(6, 4, 6, 4)
        self.lbl_title = QLabel("", left)
        self.lbl_title.setObjectName("calcTitle")
        self.lbl_title.setStyleSheet("font-weight: 600; font-size: 12pt;")
        self.lbl_about = QLabel("", left)
        self.lbl_about.setWordWrap(True)
        self.lbl_about.setTextFormat(Qt.TextFormat.RichText)
        self.lbl_about.setObjectName("calcAbout")
        self.diagram = self._diagram_widget(left)
        self.scroll = QScrollArea(left)
        self.scroll.setWidgetResizable(True)
        self.btn_example = QPushButton(i18n.tr("Example"), left)
        self.btn_example.setToolTip(i18n.tr("Fill the form with a worked example"))
        self.btn_example.clicked.connect(lambda _=False: self.fill_example())
        self.btn = QPushButton(i18n.tr("Calculate"), left)
        self.btn.setObjectName("primaryAction")
        self.btn.clicked.connect(lambda _=False: self.calculate())
        buttons = QHBoxLayout()
        buttons.addWidget(self.btn_example)
        buttons.addStretch(1)
        buttons.addWidget(self.btn)
        for w in (self.lbl_title, self.lbl_about, self.diagram):
            lv.addWidget(w)
        lv.addWidget(self.scroll, 1)
        lv.addLayout(buttons)
        self.result = CalcResultView(self)
        split = QSplitter(Qt.Orientation.Horizontal, self)
        split.addWidget(left)
        split.addWidget(self.result)
        split.setSizes([520, 660])
        root = QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 6)
        root.addWidget(ribbon_area)
        root.addWidget(split, 1)
        self.kind = ""
        self.form: SchemaForm | None = None
        self._result: dict | None = None             # the result shown in the schematic (cleared by a change of the form)
        self._drawn = ""                             # what the schematic shows now (no redraw of the same)
        self._redraw_timer = QTimer(self)
        self._redraw_timer.setSingleShot(True)
        self._redraw_timer.setInterval(REDRAW_MS)
        self._redraw_timer.timeout.connect(self.redraw_diagram)
        first = kind if kind in kinds else next((k for _c, items in ribbon_groups(kinds) for k, _l, _i in items), "")
        if first:
            self.select(first)

    def _diagram_widget(self, parent: QWidget) -> QWidget:
        """An animated SVG view when the schematics have `diagram_svg`, else a label with the static picture."""
        if hasattr(calc_diagrams, "diagram_svg"):
            from PySide6.QtSvgWidgets import QSvgWidget
            w = QSvgWidget(parent)
        else:
            w = QLabel(parent)
            w.setAlignment(Qt.AlignmentFlag.AlignCenter)
        w.setFixedSize(DIAGRAM_SIZE)
        return w

    def select(self, kind: str) -> None:
        """Show a calculator: its button checked, title, description, schematic, a new form, no result."""
        if kind not in self.kinds:
            return
        self.kind = kind
        for k, b in self.ribbon.buttons.items():
            b.setChecked(k == kind)
        sc = i18n.schema(self.kinds[kind])
        self.lbl_title.setText(str(sc.get("title") or kind))
        self.lbl_about.setText(symbol_html(str(sc.get("description") or "")))        # S_D -> S with the subscript D
        self.form = SchemaForm(sc)
        self.form.changed.connect(self._form_changed)
        self.scroll.setWidget(self.form)
        self.btn_example.setEnabled("x-example" in self.kinds[kind])
        self.result.clear()
        self._result = None
        self._redraw_timer.stop()
        self.redraw_diagram()

    def _form_changed(self) -> None:
        self._result = None                           # the result no longer belongs to the input
        self._redraw_timer.start()

    def redraw_diagram(self) -> None:
        """The schematic of the calculator with the values of the form (and the result after Calculate); nothing is drawn
        again when they are what it shows."""
        if not self.kind:
            return
        values = self.form.quiet_values() if self.form is not None else {}   # a field being typed is left out
        key = json.dumps([self.kind, values, self._result is not None], sort_keys=True, default=str)
        if key == self._drawn:
            return
        self._drawn = key
        if hasattr(self.diagram, "load"):
            svg = calc_diagrams.diagram_svg(self.kind, self._theme_name, values, self._result, self.kinds[self.kind])
            self.diagram.load(QByteArray(svg.encode("utf-8")))
        else:
            self.diagram.setPixmap(calc_diagrams.render_diagram(self.kind, self._theme_name, DIAGRAM_SIZE.width(),
                                                                DIAGRAM_SIZE.height()))

    def fill_example(self) -> bool:
        """Put the worked example of the calculator into the form (False without one)."""
        ex = self.kinds.get(self.kind, {}).get("x-example")
        if self.form is None or not ex:
            return False
        self.form.reset()
        self.form.set_values(dict(ex))
        for box in self.form.boxes.values():                      # open the sections the example fills
            box.set_expanded(True)
        return True

    def calculate(self) -> dict | None:
        if self.form is None or not self.kind:
            return None
        try:
            out = self.session.run("calculate", kind=self.kind, **self.form.values())
        except (CommandError, SchemaError, ValueError) as e:
            self.result.clear(str(e))
            return None
        self.result.set_output(out)
        self._redraw_timer.stop()
        self._result = out
        self.redraw_diagram()
        return out
