"""Visual table editors for Frame (`set_frame`) and Shell Layup (`set_shell_layup`)."""
from __future__ import annotations

import json
import math

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from feab.app.session import CommandError, Session
from feab.model import SchemaError, dump
from feab.ui import i18n
from feab.ui.dialogs import QMessageBox, modal          # plain text: names and errors come from project files
from feab.ui.forms import SciSpin
from feab.ui.numbers import fmt, number, numbers


def _cell(text: str) -> QTableWidgetItem:
    return QTableWidgetItem(str(text))


def _vec(text: str) -> list[float] | None:
    """'x, y, z' (also spaces or ';') -> [x, y, z]; an empty text = None."""
    out = numbers(text)
    if not out:
        return None
    if len(out) != 3:
        raise ValueError(f"{text!r}: three numbers x, y, z are expected")
    return out


ARC_SIDES = {"+Z": (0, 0, 1), "-Z": (0, 0, -1), "+Y": (0, 1, 0), "-Y": (0, -1, 0), "+X": (1, 0, 0), "-X": (-1, 0, 0)}


def arc_through(a, b, rise: float, side) -> list[float]:
    """The middle point of a circular arc from `a` to `b` whose middle lies `rise` from the chord towards `side` (the part of
    `side` across the chord). ValueError when `side` runs along the chord."""
    ch = [b[i] - a[i] for i in range(3)]
    L = math.sqrt(sum(c * c for c in ch))
    if L == 0:
        raise ValueError("start and end are the same point")
    u = [c / L for c in ch]
    d = sum(side[i] * u[i] for i in range(3))
    n = [side[i] - d * u[i] for i in range(3)]
    nl = math.sqrt(sum(c * c for c in n))
    if nl < 1e-9:
        raise ValueError("the direction of the bulge runs along the chord: choose another one")
    return [(a[i] + b[i]) / 2 + rise * n[i] / nl for i in range(3)]


class ArcDialog(QDialog):
    """A curved member: start and end node, the rise of its middle above the chord (or the radius) and the side it bulges to."""

    def __init__(self, nodes: dict[str, list[float]], parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.nodes = nodes
        self.setWindowTitle(i18n.tr("Curved member (arc)"))
        self.cmb_start, self.cmb_end = QComboBox(self), QComboBox(self)
        for c in (self.cmb_start, self.cmb_end):
            c.addItems(list(nodes))
        if len(nodes) > 1:
            self.cmb_end.setCurrentIndex(1)
        self.cmb_by = QComboBox(self)
        self.cmb_by.addItem(i18n.tr("Rise of the middle f"), "rise")
        self.cmb_by.addItem(i18n.tr("Radius R"), "radius")
        self.cmb_by.addItem(i18n.tr("Semicircle"), "half")
        self.spn = SciSpin(0.001, 1e9, self)
        self.spn.setRange(0.001, 1e9)
        self.spn.setValue(200.0)
        self.spn.setSuffix(" mm")
        self.cmb_side = QComboBox(self)
        self.cmb_side.addItems(list(ARC_SIDES))
        self.cmb_long = QComboBox(self)
        self.cmb_long.addItem(i18n.tr("shorter arc"), False)
        self.cmb_long.addItem(i18n.tr("longer arc"), True)
        self.cmb_by.currentIndexChanged.connect(lambda _i: self._by_changed())
        form = QFormLayout()
        form.addRow(i18n.tr("Start"), self.cmb_start)
        form.addRow(i18n.tr("End"), self.cmb_end)
        form.addRow(i18n.tr("Given by"), self.cmb_by)
        form.addRow("", self.spn)
        form.addRow(i18n.tr("Bulges towards"), self.cmb_side)
        form.addRow("", self.cmb_long)
        self.lbl = QLabel(self)
        self.lbl.setStyleSheet("color: gray;")
        self.lbl.setWordWrap(True)
        self.lbl.setTextFormat(Qt.TextFormat.PlainText)              # errors name the nodes of the project
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel, self)
        box.accepted.connect(self._ok)
        box.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(self.lbl)
        lay.addWidget(box)
        for w in (self.cmb_start, self.cmb_end, self.cmb_side, self.cmb_long):
            w.currentIndexChanged.connect(lambda _i: self._preview())
        self.spn.valueChanged.connect(lambda _v: self._preview())
        self._by_changed()

    def _by_changed(self) -> None:
        by = self.cmb_by.currentData()
        self.spn.setVisible(by != "half")
        self.cmb_long.setVisible(by == "radius")
        self._preview()

    def rise(self) -> float:
        a, b = self.nodes[self.cmb_start.currentText()], self.nodes[self.cmb_end.currentText()]
        c = math.dist(a, b)
        by, v = self.cmb_by.currentData(), self.spn.value()
        if by == "half":
            return c / 2
        if by == "radius":
            if 2 * v < c:
                raise ValueError(i18n.tr("the radius is smaller than half of the chord ({c})", c=f"{c / 2:g} mm"))
            s = math.sqrt(max(v * v - c * c / 4, 0.0))
            return v + s if self.cmb_long.currentData() else v - s
        return v

    def through(self) -> list[float]:
        a, b = self.nodes[self.cmb_start.currentText()], self.nodes[self.cmb_end.currentText()]
        return arc_through(a, b, self.rise(), ARC_SIDES[self.cmb_side.currentText()])

    def _preview(self) -> None:
        try:
            a, b = self.nodes[self.cmb_start.currentText()], self.nodes[self.cmb_end.currentText()]
            f, c = self.rise(), math.dist(a, b)
            R = (c * c / 4 + f * f) / (2 * f)
            ang = math.degrees(2 * math.atan2(c / 2, R - f)) if R != f else 180.0
            t = self.through()
            self.lbl.setText(i18n.tr("radius R = {R}, angle {a}, middle point {p}", R=f"{R:.4g} mm", a=f"{ang:.4g}°",
                                     p=", ".join(f"{v:g}" for v in t)))
        except (ValueError, KeyError) as e:
            self.lbl.setText(str(e))

    def _ok(self) -> None:
        try:
            if self.cmb_start.currentText() == self.cmb_end.currentText():
                raise ValueError(i18n.tr("start and end are the same node"))
            self.through()
        except (ValueError, KeyError) as e:
            self.lbl.setText(str(e))
            return
        self.accept()


class LayupEditorDialog(QDialog):
    """Table editor for layered shell sections (`set_shell_layup`)."""

    executed = Signal(str)

    def __init__(self, session: Session, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.session = session
        self.setWindowTitle(i18n.tr("Shell Layup (PCOMP)..."))
        self.resize(640, 440)
        p = session.project_data()
        parts = next((m.part_names for m in (session.cached_mesh(n) for n in p.mesh_names()) if m is not None), [])
        mats = [m.name for m in p.materials]

        lay = QVBoxLayout(self)
        top = QHBoxLayout()
        top.addWidget(QLabel(i18n.tr("Part:"), self))
        self.cmb_part = QComboBox(self)
        self.cmb_part.setEditable(True)
        self.cmb_part.addItems(list(parts))
        top.addWidget(self.cmb_part, 1)
        top.addWidget(QLabel(i18n.tr("Reference X:"), self))
        self.edt_ref = QLineEdit("1.0, 0.0, 0.0", self)
        top.addWidget(self.edt_ref, 1)
        lay.addLayout(top)

        self.tbl = QTableWidget(0, 3, self)
        self.tbl.setHorizontalHeaderLabels([i18n.tr("Material"), i18n.tr("Thickness [mm]"), i18n.tr("Angle [deg]")])
        lay.addWidget(self.tbl, 1)

        btns = QHBoxLayout()
        b_add = QPushButton(i18n.tr("Add ply"), self)
        b_del = QPushButton(i18n.tr("Remove ply"), self)
        b_add.clicked.connect(lambda _=False: self._add_row(mats[0] if mats else "Steel", 0.2, 0.0))
        b_del.clicked.connect(lambda _=False: self._del_row())
        btns.addWidget(b_add)
        btns.addWidget(b_del)
        btns.addStretch(1)
        lay.addLayout(btns)

        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Apply | QDialogButtonBox.StandardButton.Close, self)
        box.button(QDialogButtonBox.StandardButton.Apply).clicked.connect(lambda _=False: self.apply())
        box.rejected.connect(self.reject)
        lay.addWidget(box)

        self.cmb_part.currentTextChanged.connect(lambda _t: self._load_part())
        self._first_material, self._shown = (mats[0] if mats else "Steel"), False    # _shown: the rows are the layup of a part
        self._load_part()
        if self.tbl.rowCount() == 0:
            self._add_row(mats[0] if mats else "Steel", 0.2, 0.0)

    def _load_part(self) -> None:
        p = self.session.project_data()
        part = self.cmb_part.currentText().strip()
        layup = (getattr(p, "shell_layups", {}) or {}).get(part)
        if not layup and self._shown:                        # the plies of another part must not stay for this one
            self.tbl.setRowCount(0)
            self.edt_ref.setText("1.0, 0.0, 0.0")
            self._add_row(self._first_material, 0.2, 0.0)
        self._shown = bool(layup)
        if layup:
            def val(obj, key, default):                  # a ShellLayup / Ply of the project, or the same as a dict
                return obj.get(key, default) if isinstance(obj, dict) else getattr(obj, key, default)
            self.tbl.setRowCount(0)
            ref = val(layup, "reference", None) or [1.0, 0.0, 0.0]
            self.edt_ref.setText(", ".join(fmt(float(x)) for x in ref))
            for ply in val(layup, "plies", []):
                self._add_row(val(ply, "material", ""), float(val(ply, "thickness", 0.2)), float(val(ply, "angle", 0.0)))

    def _add_row(self, mat: str, th: float, ang: float) -> None:
        r = self.tbl.rowCount()
        self.tbl.insertRow(r)
        self.tbl.setItem(r, 0, _cell(mat))
        self.tbl.setItem(r, 1, _cell(fmt(th)))
        self.tbl.setItem(r, 2, _cell(fmt(ang)))

    def _del_row(self) -> None:
        r = self.tbl.currentRow()
        if r < 0:
            r = self.tbl.rowCount() - 1
        if r >= 0:
            self.tbl.removeRow(r)

    def apply(self) -> bool:
        try:
            part = self.cmb_part.currentText().strip()
            ref = _vec(self.edt_ref.text()) or [1.0, 0.0, 0.0]
            plies = []
            for r in range(self.tbl.rowCount()):
                mat = (self.tbl.item(r, 0).text() if self.tbl.item(r, 0) else "").strip()
                th = number(self.tbl.item(r, 1).text() if self.tbl.item(r, 1) else "0")
                ang = number(self.tbl.item(r, 2).text() if self.tbl.item(r, 2) else "0")
                plies.append({"material": mat, "thickness": th, "angle": ang})
            self.session.run("set_shell_layup", part=part, plies=plies, reference=ref)
        except (CommandError, SchemaError, ValueError) as e:
            QMessageBox.warning(self, "FEAB", str(e))
            return False
        self.executed.emit("set_shell_layup")
        return True


class FrameEditorDialog(QDialog):
    """Table editor for Frame nodes, sections, and members (`set_frame`)."""

    executed = Signal(str)

    def __init__(self, session: Session, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.session = session
        self.setWindowTitle(i18n.tr("Frame Editor (Nodes & Members)..."))
        self.resize(760, 520)

        p = session.project_data()
        mats = [m.name for m in p.materials]
        default_mat = mats[0] if mats else "Steel"
        fr = dump(p.frame) if p.frame is not None else {
            "nodes": [{"name": "A", "xyz": [0.0, 0.0, 0.0]}, {"name": "B", "xyz": [1000.0, 0.0, 0.0]}],
            "sections": [{"name": "S1", "material": default_mat, "profile": "IPE 120"}],
            "members": [{"name": "M1", "start": "A", "end": "B", "section": "S1", "kind": "beam"}],
        }

        lay = QVBoxLayout(self)
        tabs = QTabWidget(self)

        # Nodes tab
        w_nodes = QWidget(self)
        ln = QVBoxLayout(w_nodes)
        self.tbl_nodes = QTableWidget(0, 4, w_nodes)
        self.tbl_nodes.setHorizontalHeaderLabels([i18n.tr("Name"), "X [mm]", "Y [mm]", "Z [mm]"])
        ln.addWidget(self.tbl_nodes, 1)
        rn = QHBoxLayout()
        bn_add = QPushButton(i18n.tr("Add node"), w_nodes)
        bn_del = QPushButton(i18n.tr("Remove"), w_nodes)
        bn_add.clicked.connect(lambda _=False: self._add_node(f"N{self.tbl_nodes.rowCount() + 1}", 0.0, 0.0, 0.0))
        bn_del.clicked.connect(lambda _=False: self._del_row(self.tbl_nodes))
        rn.addWidget(bn_add)
        rn.addWidget(bn_del)
        rn.addStretch(1)
        ln.addLayout(rn)
        tabs.addTab(w_nodes, i18n.tr("Nodes"))

        # Sections tab
        w_sec = QWidget(self)
        ls = QVBoxLayout(w_sec)
        self.tbl_sec = QTableWidget(0, 5, w_sec)
        self.tbl_sec.setHorizontalHeaderLabels([i18n.tr("Name"), i18n.tr("Material"), i18n.tr("EN Profile"),
                                                i18n.tr("Shape"), i18n.tr("Dims JSON")])
        ls.addWidget(self.tbl_sec, 1)
        rs = QHBoxLayout()
        bs_add = QPushButton(i18n.tr("Add section"), w_sec)
        bs_del = QPushButton(i18n.tr("Remove"), w_sec)
        bs_add.clicked.connect(lambda _=False: self._add_sec(f"S{self.tbl_sec.rowCount() + 1}", default_mat, "IPE 120", "", "{}"))
        bs_del.clicked.connect(lambda _=False: self._del_row(self.tbl_sec))
        bs_pick = QPushButton(i18n.tr("Choose..."), w_sec)
        bs_pick.setToolTip(i18n.tr("Choose the section of the selected row"))
        bs_pick.clicked.connect(lambda _=False: self.choose_section())
        self.tbl_sec.cellDoubleClicked.connect(lambda r, c: self.choose_section(r) if c in (2, 3, 4) else None)
        rs.addWidget(bs_add)
        rs.addWidget(bs_pick)
        rs.addWidget(bs_del)
        rs.addStretch(1)
        ls.addLayout(rs)
        tabs.addTab(w_sec, i18n.tr("Sections"))

        # Members tab
        w_mem = QWidget(self)
        lm = QVBoxLayout(w_mem)
        self.tbl_mem = QTableWidget(0, 6, w_mem)
        self.tbl_mem.setHorizontalHeaderLabels([i18n.tr("Name"), i18n.tr("Start"), i18n.tr("End"), i18n.tr("Section"), i18n.tr("Kind"),
                                                i18n.tr("Arc through x, y, z [mm]")])
        self.tbl_mem.horizontalHeaderItem(5).setToolTip(i18n.tr("A point of a curved member between its ends (empty = straight)"))
        lm.addWidget(self.tbl_mem, 1)
        rm = QHBoxLayout()
        bm_add = QPushButton(i18n.tr("Add member"), w_mem)
        bm_del = QPushButton(i18n.tr("Remove"), w_mem)
        bm_add.clicked.connect(lambda _=False: self._add_mem(f"M{self.tbl_mem.rowCount() + 1}", "A", "B", "S1", "beam"))
        bm_del.clicked.connect(lambda _=False: self._del_row(self.tbl_mem))
        bm_arc = QPushButton(i18n.tr("Add arc..."), w_mem)
        bm_arc.setToolTip(i18n.tr("A curved member between two nodes: rise, radius or a semicircle"))
        bm_arc.clicked.connect(lambda _=False: self.add_arc())
        rm.addWidget(bm_add)
        rm.addWidget(bm_arc)
        rm.addWidget(bm_del)
        rm.addStretch(1)
        lm.addLayout(rm)
        tabs.addTab(w_mem, i18n.tr("Members"))

        lay.addWidget(tabs, 1)
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Apply | QDialogButtonBox.StandardButton.Close, self)
        box.button(QDialogButtonBox.StandardButton.Apply).clicked.connect(lambda _=False: self.apply())
        box.rejected.connect(self.reject)
        lay.addWidget(box)

        for n in fr.get("nodes", []):
            x, y, z = (n.get("xyz") or [0.0, 0.0, 0.0])[:3]
            self._add_node(n.get("name", ""), x, y, z)
        for s in fr.get("sections", []):
            self._add_sec(s.get("name", ""), s.get("material", ""), s.get("profile", ""),
                          s.get("shape", ""), json.dumps(s.get("dims") or {}))
            self._mark(self.tbl_sec)
        for m in fr.get("members", []):
            self._add_mem(m.get("name", ""), m.get("start", ""), m.get("end", ""), m.get("section", ""), m.get("kind", "beam"),
                          m.get("through"))
            self._mark(self.tbl_mem)
        self._extra = {m.get("name", ""): {k: v for k, v in m.items() if k not in ("name", "start", "end", "section", "kind", "through")}
                       for m in fr.get("members", [])}        # the other settings of a member (up, releases...) are kept
        self._sec_extra = {s.get("name", ""): {k: v for k, v in s.items() if k not in ("name", "material", "profile", "shape", "dims")}
                           for s in fr.get("sections", [])}   # ... and of a section (given properties, rotation)

    @staticmethod
    def _mark(tbl: QTableWidget) -> None:
        """The last row remembers the name it was opened with: its other settings follow it when it is renamed."""
        it = tbl.item(tbl.rowCount() - 1, 0)
        it.setData(Qt.ItemDataRole.UserRole, it.text())

    def _add_node(self, name: str, x: float, y: float, z: float) -> None:
        r = self.tbl_nodes.rowCount()
        self.tbl_nodes.insertRow(r)
        for c, v in enumerate((name, fmt(x), fmt(y), fmt(z))):
            self.tbl_nodes.setItem(r, c, _cell(v))

    def _add_sec(self, name: str, mat: str, prof: str, shape: str, dims: str) -> None:
        r = self.tbl_sec.rowCount()
        self.tbl_sec.insertRow(r)
        for c, v in enumerate((name, mat, prof, shape, dims)):
            self.tbl_sec.setItem(r, c, _cell(v))

    def _add_mem(self, name: str, st: str, en: str, sec: str, kind: str, through=None) -> None:
        r = self.tbl_mem.rowCount()
        self.tbl_mem.insertRow(r)
        thr = ", ".join(fmt(v) for v in through) if through else ""
        for c, v in enumerate((name, st, en, sec, kind, thr)):
            self.tbl_mem.setItem(r, c, _cell(v))

    def _nodes(self) -> dict[str, list[float]]:
        out = {}
        for r in range(self.tbl_nodes.rowCount()):
            try:
                out[self.tbl_nodes.item(r, 0).text().strip()] = [number(self.tbl_nodes.item(r, c).text()) for c in (1, 2, 3)]
            except (AttributeError, ValueError):
                continue
        return out

    def add_arc(self, dialog: "ArcDialog | None" = None) -> bool:
        """A curved member from the arc dialog (its middle point in the column 'Arc through')."""
        nodes = self._nodes()
        if len(nodes) < 2:
            QMessageBox.information(self, "FEAB", i18n.tr("Add the two end nodes of the arc first"))
            return False
        if dialog is None:
            dlg = ArcDialog(nodes, self)
            with modal(dlg) as ok:
                return ok and self.add_arc(dlg)
        sec = self.tbl_sec.item(0, 0).text().strip() if self.tbl_sec.rowCount() and self.tbl_sec.item(0, 0) else ""
        self._add_mem(f"M{self.tbl_mem.rowCount() + 1}", dialog.cmb_start.currentText(), dialog.cmb_end.currentText(), sec,
                      "beam", dialog.through())
        return True

    def choose_section(self, row: int | None = None) -> bool:
        """The section of a row from the picker with sketches (EN profile or own dimensions)."""
        from feab.ui.section_picker import SectionDialog
        r = self.tbl_sec.currentRow() if row is None else row
        if r < 0:
            if not self.tbl_sec.rowCount():
                return False
            r = self.tbl_sec.rowCount() - 1
        txt = [(self.tbl_sec.item(r, c).text().strip() if self.tbl_sec.item(r, c) else "") for c in (2, 3, 4)]
        try:
            dims = json.loads(txt[2] or "{}")
        except json.JSONDecodeError:
            dims = {}
        dlg = SectionDialog({"profile": txt[0], "shape": txt[1], "dims": dims}, self)
        with modal(dlg) as ok:
            if not ok:
                return False
            v = dlg.value()
        for c, t in zip((2, 3, 4), (v.get("profile", ""), v.get("shape", ""), json.dumps(v["dims"]) if "dims" in v else "{}")):
            self.tbl_sec.setItem(r, c, _cell(t))
        return True

    @staticmethod
    def _del_row(tbl: QTableWidget) -> None:
        r = tbl.currentRow()
        if r < 0:
            r = tbl.rowCount() - 1
        if r >= 0:
            tbl.removeRow(r)

    def apply(self) -> bool:
        try:
            nodes = []
            for r in range(self.tbl_nodes.rowCount()):
                nm = self.tbl_nodes.item(r, 0).text().strip()
                xyz = [number(self.tbl_nodes.item(r, c).text()) for c in (1, 2, 3)]
                nodes.append({"name": nm, "xyz": xyz})
            sections = []
            for r in range(self.tbl_sec.rowCount()):
                nm = self.tbl_sec.item(r, 0).text().strip()
                mat = self.tbl_sec.item(r, 1).text().strip()
                prof = self.tbl_sec.item(r, 2).text().strip()
                shape = self.tbl_sec.item(r, 3).text().strip()
                dims = json.loads(self.tbl_sec.item(r, 4).text().strip() or "{}")
                sec = {**self._sec_extra.get(self.tbl_sec.item(r, 0).data(Qt.ItemDataRole.UserRole), {}), "name": nm, "material": mat}
                if prof:
                    sec["profile"] = prof
                else:
                    sec["shape"] = shape
                    sec["dims"] = dims
                sections.append(sec)
            members = []
            for r in range(self.tbl_mem.rowCount()):
                name = self.tbl_mem.item(r, 0).text().strip()
                m = {**self._extra.get(self.tbl_mem.item(r, 0).data(Qt.ItemDataRole.UserRole), {}),
                     "name": name,
                     "start": self.tbl_mem.item(r, 1).text().strip(),
                     "end": self.tbl_mem.item(r, 2).text().strip(),
                     "section": self.tbl_mem.item(r, 3).text().strip(),
                     "kind": (self.tbl_mem.item(r, 4).text().strip() or "beam")}
                thr = _vec(self.tbl_mem.item(r, 5).text() if self.tbl_mem.item(r, 5) else "")
                if thr is not None:
                    m["through"] = thr
                members.append(m)
            self.session.run("set_frame", nodes=nodes, sections=sections, members=members)
        except (CommandError, SchemaError, ValueError, AttributeError, json.JSONDecodeError) as e:
            QMessageBox.warning(self, "FEAB", str(e))
            return False
        self.executed.emit("set_frame")
        return True
