"""The material dialog: the properties in groups (elastic, density, thermal, strength, fatigue, plasticity, orthotropic, temperature
dependence) and a picker of
the built-in library (`feab.model.library`: steels, aluminium, cast iron, titanium, copper, POM, PA6) in the project units.

`MaterialEditor` is the widget (also for the inspector panel), `MaterialDialog` puts it in a dialog.
`values()` is the data for the session command `add_material(name, **props)` (it replaces a material of the same name).
"""
from __future__ import annotations

from typing import Any

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QComboBox, QDialog, QDialogButtonBox, QHBoxLayout, QLabel, QPushButton, QScrollArea, QVBoxLayout, QWidget,
)

from feab.model import Material, SchemaError, describe, dump, load
from feab.model.project import hyper_initial
from feab.model.library import library_groups, library_material, library_materials, library_note
from feab.ui.forms import SchemaForm, default_for
from feab.ui.i18n import tr

GROUPS: list[tuple[str, list[str]]] = [
    ("Identification", ["name"]),
    ("Elastic", ["E", "nu"]),
    ("Density", ["rho"]),
    ("Thermal", ["alpha", "k", "cp"]),
    ("Strength", ["Re", "Rm"]),
    ("Fatigue S-N curve", ["fatigue_SD", "fatigue_ND", "fatigue_k", "fatigue_k2"]),
    ("Fatigue strain-life", ["en_sigma_f", "en_b", "en_eps_f", "en_c", "en_K", "en_n",
                             "en_tau_f", "en_b0", "en_gamma_f", "en_c0", "en_k_fs", "en_sigma_y", "en_bm_s"]),
    ("Plasticity", ["plastic_Et", "plastic_curve", "plastic_hardening", "plastic_kinematic_share"]),
    ("Hyperelasticity", ["hyperelastic", "hyper_C10", "hyper_C01", "hyper_C20", "hyper_C30", "hyper_mu", "hyper_alpha", "hyper_D1"]),
    ("Creep", ["creep_A", "creep_n", "creep_m"]),
    ("Orthotropic", ["model", "E2", "E3", "nu13", "nu23", "G12", "G13", "G23", "k2", "k3", "orientation"]),
    ("Ply strength", ["ply_Xt", "ply_Xc", "ply_Yt", "ply_Yc", "ply_S"]),
    ("Temperature dependence", ["temperature_table"]),
]
NEW_MATERIAL = {"name": "Steel", "E": 210000.0, "nu": 0.3, "rho": 7.85e-9}


def _check(values: dict) -> None:
    try:
        load(Material, values, "material")
    except SchemaError as e:
        raise ValueError(str(e)) from None


def material_hints(values: dict, existing: list[str], editing: bool) -> list[str]:
    """Soft warnings about a material that is valid but probably mistyped (the units are MPa, t/mm^3, ...)."""
    out = []
    E, rho = values.get("E"), values.get("rho")
    hyper = hyper_initial(values) if values.get("hyperelastic") and (values.get("hyper_D1") or 0) > 0 else None
    if isinstance(E, (int, float)) and 0 < E < 1000 and not hyper:
        out.append("E is in MPa: steel 210000, aluminium 70000.")
    if hyper and hyper[2] > 0 and isinstance(E, (int, float)) and abs(E - hyper[2]) > 0.01 * hyper[2]:
        out.append(f"Hyperelastic: the constants give E0 = {hyper[2]:.4g} MPa, nu0 = {hyper[3]:.4g} at small strain; the "
                   "linear analyses use E and nu.")
    if isinstance(rho, (int, float)) and rho > 1e-6:
        out.append("rho is in t/mm^3: steel 7.85e-9 (7850 kg/m^3).")
    if isinstance(rho, (int, float)) and rho == 0:
        out.append("rho = 0: no mass (modal, dynamic, gravity and thermal inertia need a density).")
    Re, Rm = values.get("Re"), values.get("Rm")
    if isinstance(Re, (int, float)) and isinstance(Rm, (int, float)) and Rm and Re > Rm:
        out.append("Re is above Rm.")
    if not editing and values.get("name") in existing:
        out.append(f"A material {values['name']!r} exists: it will be replaced.")
    return out


class MaterialEditor(QWidget):
    """Library picker + grouped property form. `initial` = a material as data (name and properties); `existing` = the names in the
    project (to warn about a replacement); `editing` = an existing material (its name is fixed: use the command rename)."""

    changed = Signal()

    def __init__(self, initial: dict | None = None, *, existing: list[str] = (), editing: bool = False,
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.existing, self.editing = list(existing), editing
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        # the library
        row = QHBoxLayout()
        row.addWidget(QLabel("Library:"))
        self.cmb_library = QComboBox(self)
        self.cmb_library.addItem(tr("(choose a material)"), "")
        for g in library_groups():
            for m in library_materials(group=g):
                self.cmb_library.addItem(f"{m['name']}  -  {tr(g)}", m["id"])
        self.cmb_library.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.cmb_library.setMinimumContentsLength(18)
        row.addWidget(self.cmb_library, 1)
        self.btn_library = QPushButton("Use values", self)
        self.btn_library.setToolTip("Fill the properties from the library material (the name is kept when editing)")
        row.addWidget(self.btn_library)
        lay.addLayout(row)
        self.lbl_source = QLabel(self)
        self.lbl_source.setWordWrap(True)
        self.lbl_source.setTextFormat(Qt.TextFormat.PlainText)
        self.lbl_source.setStyleSheet("color: gray; font-size: 11px;")
        self._show_note()
        lay.addWidget(self.lbl_source)
        self.cmb_library.currentIndexChanged.connect(self._library_changed)
        self.btn_library.clicked.connect(lambda _=False: self.apply_library(self.cmb_library.currentData() or ""))
        # the properties
        schema = describe(Material)
        schema["properties"]["temperature_table"]["title"] = "Temperature table"
        init = {**{n: default_for(s) for n, s in schema["properties"].items()}, **(initial or NEW_MATERIAL)}
        self.form = SchemaForm(schema, initial=init, groups=GROUPS, validator=_check, disabled=("name",) if editing else (),
                               parent=self)
        self.form.boxes["Identification"].set_expanded(True)
        self.form.boxes["Elastic"].set_expanded(True)
        self.form.changed.connect(self._on_changed)
        self.form.validityChanged.connect(lambda _ok: self._on_changed())
        lay.addWidget(self.form)
        self.lbl_hint = QLabel(self)
        self.lbl_hint.setWordWrap(True)
        self.lbl_hint.setTextFormat(Qt.TextFormat.PlainText)         # "A material '<name>' exists"
        self.lbl_hint.setStyleSheet("color: #c9a227;")
        lay.addWidget(self.lbl_hint)
        self._update_hints()

    def _show_note(self) -> None:
        """A short line under the picker; the whole note of the library (units, limits of the values) in its tooltip."""
        self.lbl_source.setText(tr("Typical values for a first design; the equivalent grades are approximate: check the standard."))
        self.lbl_source.setToolTip(tr(library_note()))

    def _library_changed(self, _i: int) -> None:
        key = self.cmb_library.currentData() or ""
        if not key:
            self._show_note()
            return
        m = library_material(key)
        self.lbl_source.setText(f"{m['name']} ({m['designation']}): {m['source']}")

    def _on_changed(self) -> None:
        self._update_hints()
        self.changed.emit()

    def _update_hints(self) -> None:
        try:
            hints = material_hints(self.form.values(), self.existing, self.editing)
        except ValueError:
            hints = []
        self.lbl_hint.setText("\n".join(hints))
        self.lbl_hint.setVisible(bool(hints))

    def apply_library(self, key: str) -> dict:
        """Fill the form from a library material: every property is replaced (the ones the entry does not give return to their
        defaults); the name becomes the id of the entry unless an existing material is being edited. Returns the entry."""
        m = library_material(key)
        schema = self.form._props
        vals = {n: default_for(s) for n, s in schema.items() if n != "name"}
        vals.update(m["props"])
        if not self.editing:
            vals["name"] = m["id"]
        self.form.set_values(vals)
        self.lbl_source.setText(f"{m['name']} ({m['designation']}): {m['source']}")
        i = self.cmb_library.findData(m["id"])
        if i >= 0:
            self.cmb_library.blockSignals(True)
            self.cmb_library.setCurrentIndex(i)
            self.cmb_library.blockSignals(False)
        return m

    def values(self) -> dict[str, Any]:
        """{name, E, nu, ...} for `add_material(name=..., **props)`; ValueError names an invalid field."""
        v = self.form.values()
        _check(v)
        return v

    def is_valid(self) -> bool:
        return self.form.is_valid()

    @staticmethod
    def material_data(m: Material) -> dict:
        """The editor data of a `Material` of the project."""
        return dump(m)


class MaterialDialog(QDialog):
    """Add or edit a material: `MaterialDialog(existing=[names], initial=dump(material), editing=True, parent=window)`;
    after `exec()` accepted, `values()` is the data for `add_material`."""

    def __init__(self, *, existing: list[str] = (), initial: dict | None = None, editing: bool = False,
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle(tr("Edit material") if editing else tr("Add material"))
        self.resize(520, 640)
        lay = QVBoxLayout(self)
        self.editor = MaterialEditor(initial, existing=existing, editing=editing)
        scroll = QScrollArea(self)
        scroll.setWidgetResizable(True)
        scroll.setWidget(self.editor)
        lay.addWidget(scroll, 1)
        self.buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel, self)
        self.buttons.accepted.connect(self._accept)
        self.buttons.rejected.connect(self.reject)
        lay.addWidget(self.buttons)
        self.editor.form.validityChanged.connect(self.buttons.button(QDialogButtonBox.StandardButton.Ok).setEnabled)
        self.buttons.button(QDialogButtonBox.StandardButton.Ok).setEnabled(self.editor.is_valid())

    def _accept(self) -> None:
        try:
            self.editor.values()
        except ValueError:
            return                                       # the error is shown under the field
        self.accept()

    def values(self) -> dict[str, Any]:
        return self.editor.values()
