"""Dialog of the calculation report: which analyses, which result fields for the pictures, the language, the output file."""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (QCheckBox, QComboBox, QDialog, QDialogButtonBox, QFileDialog, QFormLayout, QHBoxLayout, QLabel,
                               QLineEdit, QListWidget, QListWidgetItem, QPushButton, QSpinBox, QVBoxLayout, QWidget)

from feab.app.session import Session
from feab.ui.i18n import tr
from feab.ui.result_names import quantity_text

LANG_NAMES = (("cs", "Čeština"), ("en", "English"))


def default_report_path(session: Session) -> str:
    stem = session.path.with_suffix("").with_suffix("") if session.path else Path.cwd() / "feab"
    return f"{stem}_report.html"


def result_fields(session: Session, name: str) -> list[str]:
    """Names of the result fields that can be drawn for a solved analysis ([] when it is not solved)."""
    if session.state(name) != "up_to_date":
        return []
    from feab.app.results_api import describe
    mesh = session.cached_mesh(session.project_data().analysis(name).mesh)
    return list(describe(session.results(name), mesh.n_nodes if mesh is not None else 0).fields)


class ReportDialog(QDialog):
    """Collects the arguments of the command `report` (`options()`)."""

    def __init__(self, session: Session, parent: QWidget | None = None, current: str = "") -> None:
        super().__init__(parent)
        self.session = session
        self.setWindowTitle(tr("Calculation report"))
        self.resize(560, 640)
        lay = QVBoxLayout(self)
        lay.addWidget(QLabel("Analyses in the report (an analysis that is not solved is reported by its setup only):"))
        self.lst_analyses = QListWidget()
        for a in session.project_data().analyses:
            solved = session.state(a.name) == "up_to_date"
            it = QListWidgetItem(a.name + ("" if solved else "  " + tr("(not solved)")))
            it.setData(Qt.ItemDataRole.UserRole, a.name)
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            it.setCheckState(Qt.CheckState.Checked if solved or a.name == current else Qt.CheckState.Unchecked)
            self.lst_analyses.addItem(it)
        self.lst_analyses.itemChanged.connect(lambda _i: self._fill_fields())
        lay.addWidget(self.lst_analyses, 1)
        lay.addWidget(QLabel("Fields for the pictures (none ticked: von Mises, |U| and the main field):"))
        self.lst_fields = QListWidget()
        lay.addWidget(self.lst_fields, 2)
        form = QFormLayout()
        self.spn_cases = QSpinBox()
        self.spn_cases.setRange(1, 30)
        self.spn_cases.setValue(4)
        form.addRow("Pictures for the first N cases:", self.spn_cases)
        self.cmb_lang = QComboBox()
        for code, name in LANG_NAMES:
            self.cmb_lang.addItem(name, code)
        form.addRow("Language:", self.cmb_lang)
        self.edt_title = QLineEdit()
        self.edt_title.setPlaceholderText(tr("(default)"))
        form.addRow("Title:", self.edt_title)
        lay.addLayout(form)
        self.chk_images = QCheckBox("Pictures of the setup and of the results")
        self.chk_images.setChecked(True)
        self.chk_pdf = QCheckBox("Also write a PDF")                 # Qt runs in this process, so the PDF can be written
        self.chk_open = QCheckBox("Open the report when it is written")
        self.chk_open.setChecked(True)
        for w in (self.chk_images, self.chk_pdf, self.chk_open):
            lay.addWidget(w)
        row = QHBoxLayout()
        self.edt_path = QLineEdit(default_report_path(session))
        btn = QPushButton("Browse...")
        btn.clicked.connect(self._browse)
        row.addWidget(QLabel("File:"))
        row.addWidget(self.edt_path, 1)
        row.addWidget(btn)
        lay.addLayout(row)
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        box.button(QDialogButtonBox.StandardButton.Ok).setText("Write report")
        box.accepted.connect(self.accept)
        box.rejected.connect(self.reject)
        lay.addWidget(box)
        self._fill_fields()

    def analyses(self) -> list[str]:
        return [self.lst_analyses.item(i).data(Qt.ItemDataRole.UserRole) for i in range(self.lst_analyses.count())
                if self.lst_analyses.item(i).checkState() == Qt.CheckState.Checked]

    def _fill_fields(self) -> None:
        ticked = set(self.fields())
        self.lst_fields.clear()
        seen: set[str] = set()
        for name in self.analyses():
            for f in result_fields(self.session, name):
                if f in seen:
                    continue
                seen.add(f)
                it = QListWidgetItem(quantity_text(f))
                it.setData(Qt.ItemDataRole.UserRole, f)                    # the name of the field in the commands
                it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
                it.setCheckState(Qt.CheckState.Checked if f in ticked else Qt.CheckState.Unchecked)
                self.lst_fields.addItem(it)

    def fields(self) -> list[str]:
        return [self.lst_fields.item(i).data(Qt.ItemDataRole.UserRole) for i in range(self.lst_fields.count())
                if self.lst_fields.item(i).checkState() == Qt.CheckState.Checked]

    def _browse(self) -> None:
        p, _ = QFileDialog.getSaveFileName(self, tr("Report file"), self.edt_path.text(), "HTML (*.html)")
        if p:
            self.edt_path.setText(p if p.lower().endswith((".html", ".htm")) else p + ".html")

    def options(self) -> dict:
        """The arguments of the session command `report` (a typed file name without a report suffix gets .html: the command
        writes .html, .htm, .pdf and .docx files only)."""
        path = self.edt_path.text().strip()
        if path and not path.lower().endswith((".html", ".htm", ".pdf", ".docx")):
            path += ".html"
        return {"analysis": ",".join(self.analyses()), "path": path, "lang": self.cmb_lang.currentData(),
                "fields": self.fields() or None, "images": self.chk_images.isChecked(), "pdf": self.chk_pdf.isChecked(),
                "title": self.edt_title.text().strip(), "cases": None}

    def max_cases(self) -> int:
        return self.spn_cases.value()

    def open_after(self) -> bool:
        return self.chk_open.isChecked()
