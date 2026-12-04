"""Visual table editors for Frame (`set_frame`) and Shell Layup (`set_shell_layup`)."""
from __future__ import annotations

import json

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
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


def _cell(text: str) -> QTableWidgetItem:
    return QTableWidgetItem(str(text))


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
        self._load_part()
        if self.tbl.rowCount() == 0:
            self._add_row(mats[0] if mats else "Steel", 0.2, 0.0)

    def _load_part(self) -> None:
        p = self.session.project_data()
        part = self.cmb_part.currentText().strip()
        layup = (getattr(p, "shell_layups", {}) or {}).get(part)
        if layup:
            self.tbl.setRowCount(0)
            ref = layup.get("reference") or [1.0, 0.0, 0.0]
            self.edt_ref.setText(", ".join(f"{float(x):g}" for x in ref))
            for ply in layup.get("plies", []):
                self._add_row(ply.get("material", ""), ply.get("thickness", 0.2), ply.get("angle", 0.0))

    def _add_row(self, mat: str, th: float, ang: float) -> None:
        r = self.tbl.rowCount()
        self.tbl.insertRow(r)
        self.tbl.setItem(r, 0, _cell(mat))
        self.tbl.setItem(r, 1, _cell(f"{th:g}"))
        self.tbl.setItem(r, 2, _cell(f"{ang:g}"))

    def _del_row(self) -> None:
        r = self.tbl.currentRow()
        if r < 0:
            r = self.tbl.rowCount() - 1
        if r >= 0:
            self.tbl.removeRow(r)

    def apply(self) -> bool:
        try:
            part = self.cmb_part.currentText().strip()
            ref = [float(x.strip()) for x in self.edt_ref.text().split(",") if x.strip()]
            plies = []
            for r in range(self.tbl.rowCount()):
                mat = (self.tbl.item(r, 0).text() if self.tbl.item(r, 0) else "").strip()
                th = float((self.tbl.item(r, 1).text() if self.tbl.item(r, 1) else "0").strip())
                ang = float((self.tbl.item(r, 2).text() if self.tbl.item(r, 2) else "0").strip())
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
        rs.addWidget(bs_add)
        rs.addWidget(bs_del)
        rs.addStretch(1)
        ls.addLayout(rs)
        tabs.addTab(w_sec, i18n.tr("Sections"))

        # Members tab
        w_mem = QWidget(self)
        lm = QVBoxLayout(w_mem)
        self.tbl_mem = QTableWidget(0, 5, w_mem)
        self.tbl_mem.setHorizontalHeaderLabels([i18n.tr("Name"), i18n.tr("Start"), i18n.tr("End"), i18n.tr("Section"), i18n.tr("Kind")])
        lm.addWidget(self.tbl_mem, 1)
        rm = QHBoxLayout()
        bm_add = QPushButton(i18n.tr("Add member"), w_mem)
        bm_del = QPushButton(i18n.tr("Remove"), w_mem)
        bm_add.clicked.connect(lambda _=False: self._add_mem(f"M{self.tbl_mem.rowCount() + 1}", "A", "B", "S1", "beam"))
        bm_del.clicked.connect(lambda _=False: self._del_row(self.tbl_mem))
        rm.addWidget(bm_add)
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
        for m in fr.get("members", []):
            self._add_mem(m.get("name", ""), m.get("start", ""), m.get("end", ""), m.get("section", ""), m.get("kind", "beam"))

    def _add_node(self, name: str, x: float, y: float, z: float) -> None:
        r = self.tbl_nodes.rowCount()
        self.tbl_nodes.insertRow(r)
        for c, v in enumerate((name, f"{x:g}", f"{y:g}", f"{z:g}")):
            self.tbl_nodes.setItem(r, c, _cell(v))

    def _add_sec(self, name: str, mat: str, prof: str, shape: str, dims: str) -> None:
        r = self.tbl_sec.rowCount()
        self.tbl_sec.insertRow(r)
        for c, v in enumerate((name, mat, prof, shape, dims)):
            self.tbl_sec.setItem(r, c, _cell(v))

    def _add_mem(self, name: str, st: str, en: str, sec: str, kind: str) -> None:
        r = self.tbl_mem.rowCount()
        self.tbl_mem.insertRow(r)
        for c, v in enumerate((name, st, en, sec, kind)):
            self.tbl_mem.setItem(r, c, _cell(v))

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
                xyz = [float(self.tbl_nodes.item(r, c).text().strip()) for c in (1, 2, 3)]
                nodes.append({"name": nm, "xyz": xyz})
            sections = []
            for r in range(self.tbl_sec.rowCount()):
                nm = self.tbl_sec.item(r, 0).text().strip()
                mat = self.tbl_sec.item(r, 1).text().strip()
                prof = self.tbl_sec.item(r, 2).text().strip()
                shape = self.tbl_sec.item(r, 3).text().strip()
                dims = json.loads(self.tbl_sec.item(r, 4).text().strip() or "{}")
                sec = {"name": nm, "material": mat}
                if prof:
                    sec["profile"] = prof
                else:
                    sec["shape"] = shape
                    sec["dims"] = dims
                sections.append(sec)
            members = []
            for r in range(self.tbl_mem.rowCount()):
                members.append({
                    "name": self.tbl_mem.item(r, 0).text().strip(),
                    "start": self.tbl_mem.item(r, 1).text().strip(),
                    "end": self.tbl_mem.item(r, 2).text().strip(),
                    "section": self.tbl_mem.item(r, 3).text().strip(),
                    "kind": (self.tbl_mem.item(r, 4).text().strip() or "beam"),
                })
            self.session.run("set_frame", nodes=nodes, sections=sections, members=members)
        except (CommandError, SchemaError, ValueError, AttributeError, json.JSONDecodeError) as e:
            QMessageBox.warning(self, "FEAB", str(e))
            return False
        self.executed.emit("set_frame")
        return True
