"""The schema forms and the material dialog (Qt offscreen): a form for every feature kind and analysis type, the widgets of the fields."""
import os

import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication, QDoubleSpinBox, QLabel, QTableWidget

from feab.app import Session
from feab.model import field_role
from feab.model import Material, MeshSettings, Selection, SchemaError, describe, load, load_feature
from feab.ui import field_editors, form_table, forms
from feab.ui.field_editors import default_for, settings_schema
from feab.ui.forms import SchemaForm
from feab.ui.materials import MaterialDialog, MaterialEditor

app = QApplication.instance() or QApplication([])
NAMES = {"selection": "A", "case": "C", "analysis": "X", "node": "N1", "member": "M1", "part": "P", "material": "Steel"}
CTX = dict(selections=["A", "B"], cases=["C"], parts=["P", "Q"], analyses=["X"], nodes=["N1"], members=["M1"], materials=["Steel"])


def norm(x):
    if isinstance(x, (list, tuple)):
        return [norm(i) for i in x]
    if isinstance(x, dict):
        return {a: norm(b) for a, b in x.items()}
    return x


def filled(schema: dict) -> dict:
    """The defaults of a schema, with an existing name in every field that names a selection, case, part ..."""
    out = {}
    for n, sp in schema["properties"].items():
        v, r = default_for(sp), field_role(n)
        if r in NAMES and sp.get("type") == "string" and v in ("", None):
            v = NAMES[r]
        if r == "parts" and sp.get("minItems"):
            v = ["P", "Q"][:sp["minItems"]]
        if n in schema.get("required", ()) and sp.get("type") == "string" and v == "":
            v = "n1"                                                     # a required text (the name of a probe)
        out[n] = v
    return out


@pytest.fixture(scope="module")
def session():
    return Session(in_process=True)


def test_a_form_for_every_feature_kind_round_trips_its_defaults(session):
    kinds = session.run("feature_kinds")
    assert len(kinds) >= 38
    for kind, schema in kinds.items():
        sample = filled(schema)
        form = SchemaForm(schema, initial=sample, **CTX)
        assert norm(form.values(omit_none=False)) == norm(sample), kind
        # the same form with the schema of the whole feature as validator: only the model's own rules can refuse the defaults
        form.validator = lambda v, kind=kind: load_feature({"kind": kind, **v}, kind)
        errs = form.errors()
        assert set(errs) <= {""}, (kind, errs)                         # no field editor refuses a default value
        if errs:
            with pytest.raises(SchemaError):
                load_feature({"kind": kind, **sample}, kind)            # and then the model itself refuses the sample too


def test_a_valid_sample_of_each_kind_is_accepted_with_no_error(session):
    good = {
        "fixed": {"selection": "A"}, "force": {"selection": "A", "F": [0, -1, 0]}, "pressure": {"selection": "A", "value": 1.0},
        "displacement": {"selection": "A", "ux": 0.0}, "acceleration": {"a": [0, 0, -9810]},
        "contact": {"slave": "A", "master": "B", "mu": 0.2}, "probe": {"name": "P1", "point": [1, 2, 3], "selection": "", "quantities": ["displacement"]},
        "bolt": {"head": "A", "nut": "B", "d": 8.0, "preload": 10000.0},
        "weld": {"parts": ["P", "Q"], "a": 4.0, "lines": [[[0, 0, 0], [10, 0, 0]]]},
        "temperature": {"selection": "A", "value": 80.0, "curve": {"shape": "ramp", "start": 0.0, "duration": 10.0}},
    }
    kinds = session.run("feature_kinds")
    for kind, vals in good.items():
        form = SchemaForm(kinds[kind], initial={**filled(kinds[kind]), **vals}, **CTX,
                          validator=lambda v, kind=kind: load_feature({"kind": kind, **v}, kind))
        assert form.errors() == {}, (kind, form.errors())
        load_feature({"kind": kind, **form.values()}, kind)             # what the form returns is accepted by the model


def test_a_form_for_every_analysis_type_gives_settings_the_session_accepts(session):
    at = session.run("analysis_types")
    groups, types = at["groups"], at["types"]
    assert len(types) >= 20
    for t, meta in types.items():
        assert meta["group"] in groups and t in groups[meta["group"]]["types"], (t, meta["group"])
        schema = settings_schema(meta, mesh_names=["default"])
        form = SchemaForm(schema)
        values = form.values()
        assert values.pop("mesh") == "default"
        for k, dv in meta["settings"].items():
            if dv is None:
                assert k not in values and form.values(omit_none=False)[k] is None        # required, empty
            elif k in meta["choices"] or isinstance(dv, str):
                assert values[k] == dv or (dv == "" and values[k] == "") or values[k] in meta["choices"][k]
            else:
                assert values[k] == pytest.approx(dv), (t, k)
        for k in meta["choices"]:
            assert isinstance(form.field_editor(k), field_editors.EnumEditor)
        for k in meta["switches"]:                                      # on / off: a check box, in the project the number 1 or 0
            e = form.field_editor(k)
            assert isinstance(e, field_editors.BoolEditor) and meta["settings"][k] in (0.0, 1.0)
            e.set(1.0 - e.get())
            assert form.values()[k] == 1.0 - meta["settings"][k] and isinstance(form.values()[k], float)
        s = Session(in_process=True)
        s.run("add_analysis", name="A", type=t, **values)                # the session takes every default the form shows
        s.run("set_settings", analysis="A", **values)


def test_a_selection_field_is_a_combo_of_the_selections_and_starts_empty():
    schema = describe(__import__("feab.model.schema", fromlist=["features"]).features()["force"])
    form = SchemaForm(schema, selections=["Root", "Tip"])
    ed = form.field_editor("selection")
    assert isinstance(ed, field_editors.ChoiceEditor) and ed.combo.currentText() == "" and not ed.combo.isEditable()
    assert [ed.combo.itemText(i) for i in range(ed.combo.count())] == ["", "Root", "Tip"]
    with pytest.raises(ValueError, match="Selection: choose selection"):
        form.values()                                                    # nothing was chosen silently
    assert not form.is_valid() and "selection" in form.errors()
    assert not form.rows["selection"].err.isHidden()                     # a refused values() shows the message under the field
    ed.combo.setCurrentText("Tip")
    assert form.values()["selection"] == "Tip"
    assert form.errors().get("selection") is None


def test_a_selection_that_is_not_in_the_project_is_kept_visible():
    schema = describe(__import__("feab.model.schema", fromlist=["features"]).features()["fixed"])
    form = SchemaForm(schema, initial={"selection": "Gone"}, selections=["Root"])
    assert form.values() == {"selection": "Gone"}


def test_case_field_is_a_combo_of_the_cases_that_also_takes_a_new_name():
    form = SchemaForm({"properties": {"load_case": {"type": "string", "default": ""}}}, cases=["Down", "Side"])
    ed = form.field_editor("load_case")
    assert [ed.combo.itemText(i) for i in range(ed.combo.count())] == ["", "Down", "Side"] and ed.combo.currentText() == ""
    assert ed.combo.isEditable()                                          # the case may belong to the source analysis or be new
    schema = {"properties": {"case": {"type": "string", "default": "LC1"}}}
    form = SchemaForm(schema, cases=["Down"])
    assert form.field_editor("case").combo.isEditable() and form.values() == {"case": "LC1"}
    form.field_editor("case").combo.setCurrentText("Brand new")
    assert form.values() == {"case": "Brand new"}


def test_enum_bool_vector_and_unit_widgets():
    form = SchemaForm(describe(MeshSettings), initial={"algorithm": 4, "size": 2.5})
    alg = form.field_editor("algorithm")
    assert isinstance(alg, field_editors.EnumEditor) and [alg.combo.itemData(i) for i in range(alg.combo.count())] == [1, 4, 10]
    assert form.values()["algorithm"] == 4 and form.values()["size"] == 2.5
    alg.combo.setCurrentIndex(0)
    assert form.values()["algorithm"] == 1
    from feab.model.schema import features
    bolt = SchemaForm(describe(features()["bolt"]), initial={"head": "A", "nut": "B", "d": 8.0}, selections=["A", "B"])
    assert isinstance(bolt.field_editor("washer_head"), field_editors.BoolEditor)
    bolt.field_editor("washer_head").box.setChecked(True)
    assert bolt.values()["washer_head"] is True
    force = SchemaForm(describe(features()["force"]), initial={"selection": "A", "F": [1, 2, 3]}, selections=["A"])
    vec = force.field_editor("F")
    assert isinstance(vec, field_editors.VecEditor) and len(vec.spins) == 3 and all(isinstance(s, QDoubleSpinBox) for s in vec.spins)
    vec.spins[1].setValue(-2.5)
    assert force.values()["F"] == [1.0, -2.5, 3.0]
    # the unit is shown next to the field
    mat = SchemaForm(describe(Material))
    units = {w.text() for w in mat.findChildren(QLabel)}
    assert {"MPa", "t/mm³", "1/K", "W/(m K)", "J/(kg K)"} <= units


def test_spin_box_shows_and_keeps_numbers_of_any_size():
    sb = field_editors.SciSpin()
    for v in (7.85e-9, 210000.0, 0.3, 1.2e-5, 1e-12, -3.5e7):
        sb.setValue(v)
        assert sb.value() == v and float(sb.text()) == pytest.approx(v)
    sb.lineEdit().setText("2e-3")
    assert sb.value() == pytest.approx(2e-3)
    assert sb.validate("1e", 2)[0].name == "Intermediate" and sb.validate("abc", 3)[0].name == "Invalid"
    low = field_editors.SciSpin(lo=0.0)                                             # typed, kept and reported
    low.lineEdit().setText("-1")
    assert low.value() == -1.0 and "below the minimum 0" in low.problem()


def test_selection_form_tables_lists_and_optional_groups():
    form = SchemaForm(describe(Selection), initial={"name": "S", "faces": [1, 2, 3, 4, 7], "parts": ["Q"],
                                                    "plane": {"point": [0, 0, 5], "normal": [0, 0, 1], "tol": 0.01}}, parts=["P", "Q"])
    assert form.field_editor("faces").edit.text() == "1-4, 7"
    assert isinstance(form.field_editor("parts"), field_editors.ChecklistEditor)
    vals = form.values()
    assert vals["faces"] == [1, 2, 3, 4, 7] and vals["parts"] == ["Q"] and vals["plane"]["point"] == [0.0, 0.0, 5.0]
    assert "box" not in vals                                             # an optional object that is switched off is None
    form.field_editor("faces").edit.setText("2, 5-8, x")
    with pytest.raises(ValueError, match="Faces: 'x' is not a whole number"):
        form.values()
    form.field_editor("faces").edit.setText("2, 5-8")
    assert form.values()["faces"] == [2, 5, 6, 7, 8]
    form.field_editor("box").box.setChecked(True)
    assert form.values()["box"] == {"lo": [0.0, 0.0, 0.0], "hi": [0.0, 0.0, 0.0]}
    load(Selection, {"name": "S", **form.values()})                      # the model takes it
    plane = form.field_editor("plane")
    plane.box.setChecked(False)
    assert "plane" not in form.values() and form.values(omit_none=False)["plane"] is None


def test_mesh_form_tables_for_spheres_face_sizes_and_part_sizes():
    sph = {"center": [1, 2, 3], "radius": 5.0, "size": 1.0, "transition": 2.0}
    form = SchemaForm(describe(MeshSettings), initial={"part_sizes": {"P": 2.0}, "spheres": [sph],
                                                       "face_sizes": [{"selection": "A", "size": 1.5, "transition": 0.0}]},
                      selections=["A", "B"], parts=["P", "Q"])
    for name in ("spheres", "face_sizes", "part_sizes"):
        assert isinstance(form.field_editor(name), form_table.TableEditor)
        assert isinstance(form.field_editor(name).table, QTableWidget)
    sp = form.field_editor("spheres")
    assert [c.title for c in sp.cols][:3] == ["Centre x\n[mm]", "Centre y\n[mm]", "Centre z\n[mm]"] and sp.table.rowCount() == 1
    assert form.values() == {"size": 5.0, "min_size": 0.0, "part_sizes": {"P": 2.0}, "algorithm": 10,
                             "algorithm_2d": 6, "curvature_elements": 0, "high_order_optimize": 0,
                             "second_order_linear": False, "threads": 1, "spheres": [sph],
                             "face_sizes": [{"selection": "A", "size": 1.5, "transition": 0.0}], "parts": [], "imprints": [], "cracks": [],
                             "element": "tet10", "hex_full_integration": False}
    sp.add_row()
    assert sp.table.rowCount() == 2 and form.values()["spheres"][1] == {"center": [0.0, 0.0, 0.0], "radius": 0.0, "size": 1e-06, "transition": 0.0}
    sp.table.item(1, 3).setText("abc")
    with pytest.raises(ValueError, match="spheres: row 2, Radius"):
        form.values()
    sp.remove_rows()
    assert sp.table.rowCount() == 1 and form.is_valid()
    face = form.field_editor("face_sizes")
    assert face.cols[0].kind == "choice" and face.cols[0].choices == ["A", "B"]
    form.field_editor("part_sizes").add_row(["Q", "3"])
    assert form.values()["part_sizes"] == {"P": 2.0, "Q": 3.0}
    form.field_editor("part_sizes").add_row(["Q", "4"])
    with pytest.raises(ValueError, match="listed twice"):
        form.values()


def test_curve_points_and_nested_object_of_a_load():
    from feab.model.schema import features
    schema = describe(features()["force"])
    curve = {"shape": "table", "points": [[0.0, 0.0], [1.0, 1.0]]}
    form = SchemaForm(schema, initial={"selection": "A", "F": [0, 0, 1], "curve": curve}, selections=["A"])
    c = form.field_editor("curve")
    assert isinstance(c, forms.ObjectEditor) and isinstance(c.fields["points"][0], form_table.TableEditor)
    assert form.values()["curve"]["points"] == [[0.0, 0.0], [1.0, 1.0]]
    c.fields["shape"][0].combo.setCurrentIndex(c.fields["shape"][0].combo.findData("ramp"))
    assert form.values()["curve"] == {"shape": "ramp", "start": 0.0, "duration": 0.0}        # only what the shape uses
    assert not c.form.isRowVisible(1) and c.form.isRowVisible(2)
    c.fields["shape"][0].combo.setCurrentIndex(c.fields["shape"][0].combo.findData("table"))
    assert form.values()["curve"]["points"] == [[0.0, 0.0], [1.0, 1.0]]                      # what was typed is still there


def test_the_axes_of_a_vector_have_the_colours_of_the_view():
    from feab.model.schema import features
    from feab.ui import theme
    form = SchemaForm(describe(features()["force"]), initial={"selection": "A", "F": [1, 2, 3]}, selections=["A"])
    vec = form.field_editor("F")
    assert [lab.text() for lab in vec.labels] == ["x", "y", "z"] and [s.text() for s in vec.spins] == ["1", "2", "3"]
    for name in theme.THEMES:
        form.setStyleSheet(theme.stylesheet(name))
        form.show()
        colours = [lab.palette().color(lab.foregroundRole()) for lab in vec.labels]
        assert [c.name() for c in colours] == [theme.palette(name)[f"axis_{a}"] for a in "xyz"]
        assert [max("red green blue".split(), key=lambda ch: getattr(c, ch)()) for c in colours] == ["red", "green", "blue"]
    form.close()


def test_an_optional_object_shows_its_fields_only_when_it_is_on():
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from feab.model.schema import features
    form = SchemaForm(describe(features()["force"]), initial={"selection": "A", "F": [0, 0, 1]}, selections=["A"], basic=("curve",))
    form.resize(500, 500)
    form.show()
    c = form.field_editor("curve")
    assert form.values().get("curve") is None and not c.body.isVisible() and c.box.title() and c.box.height() < 40
    c.box.setChecked(True)
    table = c.fields["points"][0].table
    assert c.body.isVisible() and table.isEnabled() and table.rowCount() == 0
    QTest.mouseClick(table.viewport(), Qt.MouseButton.LeftButton)                             # an empty table takes its first row
    assert table.rowCount() == 1 and form.values()["curve"]["points"] == [[0.0, 0.0]]
    QTest.mouseClick(table.viewport(), Qt.MouseButton.LeftButton)                             # and no more by a click
    assert table.rowCount() == 1
    form.close()


def test_an_invalid_value_is_shown_inline_and_the_validator_speaks_for_the_whole_object():
    from feab.model.schema import features
    cls = features()["bolt"]
    form = SchemaForm(describe(cls), initial={"head": "A", "nut": "A", "d": 8.0}, selections=["A", "B"],
                      validator=lambda v: load_feature({"kind": "bolt", **v}, "bolt"))
    assert not form.is_valid() and "head and the nut" in form.errors()[""]
    assert form.lbl_error.isHidden()                                     # nothing touched yet: no red text on a form just opened
    seen = []
    form.validityChanged.connect(seen.append)
    form.field_editor("nut").combo.setCurrentText("B")
    assert form.is_valid() and seen[-1] is True and form.lbl_error.isHidden()
    form.field_editor("nut").combo.setCurrentText("A")
    assert not form.lbl_error.isHidden() and "head and the nut" in form.lbl_error.text() and seen[-1] is False
    # a number with a range: a spin box clamps, an optional one reports
    pitch = form.field_editor("pitch")
    assert isinstance(pitch, field_editors.NumberEditor) and pitch.edit is not None
    pitch.edit.setText("abc")
    assert "pitch" in form.errors() and not form.rows["pitch"].err.isHidden()
    pitch.edit.setText("")
    assert pitch.get() is None


def test_advanced_fields_wait_in_a_closed_section():
    from feab.model.schema import features
    bolt = describe(features()["bolt"])
    form = SchemaForm(bolt, selections=["A"])
    more = form.boxes["Advanced settings"]
    assert list(form.boxes) == ["Advanced settings", "Shape and mass of the bolt", "Checks of the joint", "Preload case"]
    assert not more.is_expanded() and more.button.text() == "Advanced settings"
    assert all(form.field_editor(n).isVisibleTo(form) for n in ("head", "nut", "d", "bolt_class", "preload"))
    assert not form.field_editor("washer_head").isVisibleTo(form)
    form = SchemaForm(bolt, initial={"washer_head": True}, selections=["A"])            # the title counts what differs from the default
    assert form.boxes["Advanced settings"].button.text() == "Advanced settings (changed: 1)"
    assert form.boxes["Shape and mass of the bolt"].is_expanded() and not form.boxes["Checks of the joint"].is_expanded()
    form.field_editor("mu_T").edit.setText("0.2")
    assert form.boxes["Advanced settings"].button.text() == "Advanced settings (changed: 2)"
    form.reset()
    assert form.boxes["Advanced settings"].button.text() == "Advanced settings"
    assert SchemaForm(describe(features()["fixed"]), selections=["A"]).boxes == {}      # nothing advanced: one plain form
    schema = {"required": ["r"], "properties": {k: {"type": "number", **({} if k == "r" else {"default": 0.0})} for k in "rabcdefgh"}}
    form = SchemaForm(schema)                                                           # a long form that is not listed
    assert list(form.boxes) == ["Advanced settings"] and form.field_editor("r").isVisibleTo(form)
    assert not form.field_editor("a").isVisibleTo(form)


def test_the_advanced_section_stays_as_the_user_left_it(monkeypatch):
    from feab.model.schema import features
    from feab.ui import form_layout
    monkeypatch.setattr(form_layout, "OPENED", set())
    force = describe(features()["force"])
    more = SchemaForm(force).boxes["Advanced settings"]
    more.button.click()
    assert SchemaForm(force).boxes["Advanced settings"].is_expanded()
    assert not SchemaForm(describe(features()["pressure"])).boxes["Advanced settings"].is_expanded()
    more.button.click()
    assert not SchemaForm(force).boxes["Advanced settings"].is_expanded()
    form = SchemaForm(force, basic=("curve",))                                          # a calculation over time
    assert form.boxes == {} and form.field_editor("curve").isVisibleTo(form)


def test_the_layout_of_the_forms_names_what_exists():
    """Every form and field of the layout exists, no required field is hidden, every title and hint has a Czech text."""
    from feab import modules
    from feab.model import Geometry
    from feab.ui import form_layout, i18n
    from feab.ui.field_editors import required_fields
    from feab.ui.tool_schemas import TOOL_TITLES, analysis_schema
    s = Session(in_process=True)
    schemas = {"mesh": describe(MeshSettings), "geometry": describe(Geometry), "material": describe(Material), "selection": describe(Selection),
               **s.run("feature_kinds"), **{f"calc.{k}": v for k, v in s.run("calculator_kinds").items()}}
    schemas |= {f"settings.{k}": settings_schema(v) for k, v in s.run("analysis_types")["types"].items()}
    schemas |= {f"tool.{c}": analysis_schema(c, ["A"], "A", ["L"], ["P"]) for c in [*TOOL_TITLES, *modules.tools()]
                if c not in ("set_shell_layup", "set_frame")}                           # they have dialogs of their own
    s.close()
    czech = {**i18n.CS, **i18n.help_catalog("cs")}
    listed = {**form_layout.ADVANCED, **modules.advanced()}
    assert set(listed) <= set(schemas) and set(form_layout.SHOWN_IF) <= set(schemas)
    for key in listed:
        groups = form_layout.groups_of(key)
        names = [n for _t, ns, _h in groups for n in ns]
        assert len(names) == len(set(names)) and set(names) <= set(schemas[key]["properties"]), key
        assert not set(names) & required_fields(schemas[key]), key
        assert all(x in czech for title, _ns, hint in groups for x in (title, hint) if x), key
    for key, rules in form_layout.SHOWN_IF.items():
        for name, (other, values) in rules.items():
            assert name in schemas[key]["properties"] and set(values) <= set(schemas[key]["properties"][other]["enum"]), (key, name)


def test_set_values_and_reset():
    form = SchemaForm(describe(MeshSettings))
    form.set_values({"size": 9.0, "part_sizes": {"P": 1.0}})
    assert form.values()["size"] == 9.0 and form.values()["part_sizes"] == {"P": 1.0}
    form.reset()
    assert form.values()["size"] == 5.0 and form.values()["part_sizes"] == {}


def test_the_form_without_widget_falls_back_to_json():
    from feab.model.schema import features
    form = SchemaForm(describe(features()["weld"]), initial={"parts": ["P", "Q"], "lines": [[[0, 0, 0], [1, 0, 0]]]}, parts=["P", "Q"])
    ed = form.field_editor("lines")
    assert isinstance(ed, field_editors.JsonEditor) and form.values()["lines"] == [[[0, 0, 0], [1, 0, 0]]]
    ed.edit.setPlainText("[[1, 2")
    with pytest.raises(ValueError, match="lines: invalid JSON"):
        form.values()


# ------------------------------------------------------------------------------------------------ materials

def test_material_editor_groups_and_library():
    ed = MaterialEditor(existing=["Steel"])
    assert list(ed.form.boxes) == ["Advanced settings", "Thermal", "Fatigue S-N curve", "Fatigue strain-life", "Plasticity", "Hyperelasticity",
                                   "Creep", "Orthotropic", "Ply strength", "Temperature dependence"]
    assert not ed.form.boxes["Advanced settings"].is_expanded()
    assert all(ed.form.field_editor(n).isVisibleTo(ed.form) for n in ("name", "E", "nu", "rho", "Re", "Rm"))
    assert ed.values()["E"] == 210000.0 and "will be replaced" in ed.lbl_hint.text()
    m = ed.apply_library("6082-T6")
    v = ed.values()
    assert v["name"] == "6082-T6" and v["E"] == 70000.0 and v["Re"] == 250.0 and v["rho"] == 2.7e-9 and v["k"] == 170.0
    assert "EN 755-2" in ed.lbl_source.text() and m["group"] == "Aluminium"
    ed.apply_library("S355J2")
    assert ed.values()["Re"] == 355.0 and ed.values()["alpha"] == 1.2e-5
    load(Material, ed.values())
    ed.form.field_editor("E").spin.setValue(210.0)
    assert "E is in MPa" in ed.lbl_hint.text()
    # a material of the project: the name is fixed and a library entry keeps it
    ed2 = MaterialEditor({"name": "Plate", "E": 200000.0, "nu": 0.3, "rho": 7.9e-9}, editing=True)
    assert not ed2.form.field_editor("name").isEnabled()
    ed2.apply_library("1.4301")
    assert ed2.values()["name"] == "Plate" and ed2.values()["Rm"] == 540.0


def test_material_dialog_returns_values_for_add_material(session):
    dlg = MaterialDialog(existing=[])
    dlg.editor.apply_library("42CrMo4")
    assert dlg.buttons.button(dlg.buttons.StandardButton.Ok).isEnabled()
    vals = dlg.values()
    s = Session(in_process=True)
    name = vals.pop("name")
    out = s.run("add_material", name=name, **vals)
    assert out["name"] == "42CrMo4" and out["Re"] == 750.0 and s.project.default_material == "42CrMo4"


def test_required_fields_follow_the_schema_not_the_absence_of_a_default():
    from feab.model.schema import features
    assert SchemaForm(describe(Selection)).required == {"name"}              # lists with a default factory are optional
    assert SchemaForm(describe(features()["bolt"]), selections=["A"]).required == {"head", "nut", "d"}
    assert SchemaForm({"properties": {"a": {"type": "string"}, "b": {"type": "string", "default": ""},
                                      "c": {"type": "number", "nullable": True}}}).required == {"a"}
    form = SchemaForm(describe(Selection))
    assert form.rows["name"].label.text().endswith("*") and not form.rows["faces"].label.text().endswith("*")


def test_an_enum_without_a_value_shows_the_first_choice_or_a_blank_when_optional():
    form = SchemaForm({"properties": {"k": {"type": "string", "enum": ["a", "b"], "default": None},
                                      "o": {"type": "string", "enum": ["a", "b"], "default": None, "nullable": True}}})
    assert form.values(omit_none=False) == {"k": "a", "o": None} and form.values() == {"k": "a"}
    form.set_values({"o": "b", "k": "zz"})                                 # a value the schema does not list stays visible
    assert form.values() == {"k": "zz", "o": "b"}


def test_groups_with_a_hint_and_fields_that_count_only_for_a_value(monkeypatch):
    from feab.ui import form_layout
    monkeypatch.setitem(form_layout.ADVANCED, "x", (("Second", ("only_a", "rows"), "What it is for"),))
    monkeypatch.setitem(form_layout.SHOWN_IF, "x", {"only_a": ("kind", ("a",))})
    schema = {"properties": {"kind": {"type": "string", "enum": ["a", "b"], "default": "a"},
                             "only_a": {"type": "integer", "default": 0, "maximum": 5}, "rows": {"type": "array", "default": [], "items": {
                                 "type": "object", "properties": {"size": {"type": "number", "minimum": 1e-6}}, "required": ["size"]}}}}
    form = SchemaForm(schema, layout="x", context=field_editors.FormContext(row_start=lambda: {"rows.size": 2.5}))
    a, second = form.field_editor("only_a"), form.boxes["Second"]
    assert any(x.text() == "What it is for" for x in second.findChildren(QLabel)) and not second.is_expanded()
    assert a.isVisibleTo(second.body)
    form.field_editor("kind").set("b")
    assert not a.isVisibleTo(second.body) and form.values() == {"kind": "b", "only_a": 0, "rows": []}
    form.set_values({"only_a": 3})                                         # a value of its own is never hidden
    assert a.isVisibleTo(second.body)
    a.spin.lineEdit().setText("9")                                         # an error opens the closed sections around it
    assert "only_a" in form.errors() and second.is_expanded() and form.boxes["Advanced settings"].is_expanded()
    form.field_editor("rows").add_row()
    form.set_values({"only_a": 0})
    assert form.values()["rows"] == [{"size": 2.5}] and not a.isVisibleTo(second.body)


def test_a_decimal_comma_is_a_decimal_point_and_never_dropped():
    from feab.ui.numbers import number, numbers
    assert number("2,5") == 2.5 and number("-1,2e-3") == -1.2e-3 and number(" 3 ") == 3.0
    assert numbers("1, 2.5, 3") == numbers("1 2.5 3") == numbers("1; 2,5; 3") == [1.0, 2.5, 3.0] and numbers("1,2,3") == [1, 2, 3]
    for text in ("0,5 1,5", "1,5"):                                       # two meanings: asked, not guessed
        with pytest.raises(ValueError, match="two meanings"):
            numbers(text)
    sb = field_editors.SciSpin()
    sb.setPrefix("x ")
    sb.lineEdit().setText("x 2,5")
    assert sb.value() == 2.5 and sb.validate("2,5,", 4)[0].name == "Invalid"
    ed = field_editors.NumberListEditor({})
    ed.edit.setText("0,5; 1,5")
    assert ed.get() == [0.5, 1.5]
    curve = forms.make_editor("points", {"type": "array", "items": {"type": "array", "minItems": 2, "maxItems": 2,
                                                                    "items": {"type": "number"}}}, field_editors.FormContext())
    curve.set([[0.0, 1.0]])
    curve.table.item(0, 1).setText("2,5")
    assert curve.get() == [[0.0, 2.5]]


def test_a_value_out_of_the_range_is_reported_not_replaced():
    form = SchemaForm(describe(Material), initial={"name": "A", "E": 70000.0, "nu": 0.3})
    nu = form.field_editor("nu")
    nu.spin.lineEdit().setText("0,7")
    assert nu.spin.value() == pytest.approx(0.7) and "nu" in form.errors() and "maximum" in form.errors()["nu"]
    nu.spin.lineEdit().setText("0,33")
    assert "nu" not in form.errors() and form.values()["nu"] == pytest.approx(0.33)
    sb = field_editors.SciSpin(lo=0.0, hi=1.0)
    sb.setValue(0.95)
    sb.stepBy(9)
    assert sb.value() == 1.0 and not sb.problem()
    whole = field_editors.NumberEditor({"type": "integer", "minimum": 1, "maximum": 20})
    whole.spin.lineEdit().setText("500")
    with pytest.raises(ValueError, match="above the maximum 20"):
        whole.get()


def test_small_ranges_of_the_colour_scale_keep_their_digits():
    from feab.ui.display_panel import ResultDisplay
    d = ResultDisplay()
    d.set_range((1.25e-7, 3.5e-7), (0.0, 4e-7))
    assert d.spn_lo.value() == 1.25e-7 and d.spn_hi.value() == 3.5e-7
    d.spn_hi.lineEdit().setText(d.spn_hi.prefix() + "2.5")
    d.spn_hi.interpretText()
    assert d.spn_hi.value() == 2.5
