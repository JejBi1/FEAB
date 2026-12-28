"""Every form of the window has readable names and working tool tips, in English and in Czech: each field of each schema (features,
settings of the analyses, models, calculators, tools) has a label and a description, each value of a combo box a name. A raw name
of the code ("feature_angle") in the window is a mistake: name it in `feab/ui/field_labels.py` or in the module that brings it."""
import os
import re

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QComboBox, QLabel

from feab import modules
from feab.app import Session
from feab.model import CoordinateSystem, Geometry, Material, MeshSettings, Selection, describe
from feab.model.schema import features
from feab.ui import field_labels, i18n
from feab.ui.field_editors import field_tip, settings_schema, value_name
from feab.ui.forms import SchemaForm
from feab.ui.numbers import unit_text
from feab.ui.richtext import symbol_html
from feab.ui.tips import names_of, readable_html, tip_html

app = QApplication.instance() or QApplication([])
CODE = re.compile(r"[a-z]{3,}|[A-Za-z0-9.-]+(?:_[A-Za-z0-9.-]+)+")      # half_sine; not a designation (8.8, S235, IPE, x), shown as it is


@pytest.fixture(scope="module")
def schemas() -> dict[str, dict]:
    """{where: schema} of every form."""
    from feab.ui.tool_schemas import TOOL_TITLES, analysis_schema
    s = Session(in_process=True)
    out = {f"feature {k}": v for k, v in s.run("feature_kinds").items()}
    out |= {f"analysis {k}": settings_schema(m, mesh_names=["default"]) for k, m in s.run("analysis_types")["types"].items()}
    out |= {f"model {c.__name__}": describe(c) for c in (Geometry, Selection, CoordinateSystem, MeshSettings, Material)}
    out |= {f"calculator {k}": v for k, v in s.run("calculator_kinds").items()}
    out |= {f"tool {t}": analysis_schema(t, ["Static"], "Static", ["Load"], ["P1"], ["ULS_1"])
            for t in [*TOOL_TITLES, *modules.tools()]}
    s.close()
    return out


@pytest.fixture(params=["en", "cs"])
def lang(request, monkeypatch) -> str:
    monkeypatch.setattr(i18n, "_lang", request.param)
    return request.param


def fields(schema: dict, parent: str = ""):
    """(path, name, parent, spec) of every field, the members of the objects and of the rows of the lists too."""
    parent = parent or schema.get("x-scope") or schema.get("x-kind") or ""

    def walk(props: dict, parent: str, path: str):
        for k, v in (props or {}).items():
            yield path + k, k, parent, v
            yield from walk(v.get("properties"), k, f"{path}{k}.")
            yield from walk((v.get("items") or {}).get("properties"), k, f"{path}{k}[].")
    yield from walk(schema.get("properties"), parent, "")


def test_every_field_has_a_name(schemas, lang):
    index = 0 if lang == "en" else 1
    missing = []
    for where, schema in schemas.items():
        for path, name, parent, spec in fields(schema):
            keys = (f"{parent}.{name}", name)
            named = next((field_labels.FIELDS[k][index] for k in keys if k in field_labels.FIELDS), "") \
                or next((t for k in keys if (t := modules.fields(lang).get(k))), "")
            if not (spec.get("title") or named):
                missing.append(f"{where}: {path}")
    assert not missing, f"{len(missing)} field(s) without a name: {missing[:20]}"


def test_every_field_has_a_description(schemas):
    missing = [f"{where}: {path}" for where, schema in schemas.items() for path, _n, _p, spec in fields(schema)
               if not str(spec.get("description") or "").strip()]
    assert not missing, f"{len(missing)} field(s) without a description (the tool tip): {missing[:20]}"


def test_every_value_of_a_combo_box_has_a_name(schemas, lang):
    raw = sorted({f"{name}.{v}" for schema in schemas.values() for _path, name, _p, spec in fields(schema)
                  for v in spec.get("enum") or (spec.get("items") or {}).get("enum") or [] if not spec.get("x-names")
                  and isinstance(v, str) and value_name(v, name, spec) == v and CODE.fullmatch(v)})
    assert not raw, f"{len(raw)} value(s) without a name: {raw[:40]}"


def test_a_module_does_not_rename_the_values_of_other_forms(schemas, lang, monkeypatch):
    """"type.roller" of a bearing calculator would also name the roller support of a shell."""
    own = {w: s for w, s in schemas.items() if w.split()[0] in ("model", "analysis") or w.split()[0] == "feature"
           and features()[w.split()[1]].__module__.startswith("feab_plugins.")}

    def names() -> dict[str, str]:
        return {f"{w}: {path}.{v}": value_name(v, name, spec) for w, s in own.items() if not modules.analysis_owner(w.split()[1])
                for path, name, _p, spec in fields(s) for v in spec.get("enum") or [] if not spec.get("x-names")}
    with_modules = names()
    monkeypatch.setattr(modules, "enums", lambda lang: {})
    assert with_modules == names() and len(own) > 40


def test_the_columns_of_every_table_of_numbers_are_named(schemas, lang):
    missing = []
    for where, schema in schemas.items():
        for path, name, parent, spec in fields(schema):
            row = spec.get("items") or {}
            if spec.get("type") == "array" and row.get("type") == "array" and (row.get("items") or {}).get("type") in ("number", "string") \
                    and row.get("minItems") == row.get("maxItems") and row.get("minItems") and not i18n.columns(name, parent):
                missing.append(f"{where}: {path}")
    assert not missing, missing


def test_the_names_are_complete_and_in_use(schemas):
    """Both languages are given and a name without a field is not left behind."""
    for table in (field_labels.FIELDS, field_labels.VALUES):
        assert all(en.strip() and cs.strip() for en, cs in table.values())
    assert all(len(en) == len(cs) for en, cs in field_labels.COLUMNS.values())
    used = {key for schema in schemas.values() for _path, name, parent, _s in fields(schema) for key in (name, f"{parent}.{name}")}
    own = {"material", "shell_thickness", "shell_offset", "name", "copy_from", "type", "mesh", "case"}       # forms made in `inspector`
    roles = {"selection", "selections", "analysis", "part", "parts", "node", "member", "members", "csys"}    # "choose {what}"
    left = sorted(set(field_labels.FIELDS) - used - own - roles)
    assert not left, f"names of fields that do not exist: {left}"


def test_a_form_shows_the_names_the_units_and_the_tool_tips(monkeypatch):
    """The form of the picture that started this: Geometry in Czech, with no raw name and no wrong subscript."""
    monkeypatch.setattr(i18n, "_lang", "cs")
    form = SchemaForm(describe(Geometry))
    labels = [r.label.text() for r in form.rows.values()]
    assert "Soubor" in " ".join(labels) and "Úhel dělení ploch" in labels and not any("<sub>" in t or "_" in t for t in labels)
    kind = form.field_editor("kind").combo
    assert isinstance(kind, QComboBox) and "Kvádry" in [kind.itemText(i) for i in range(kind.count())]
    assert [kind.itemData(i) for i in range(kind.count())] == describe(Geometry)["properties"]["kind"]["enum"]     # codes are the data
    head = form.field_editor("boxes").table
    assert [head.horizontalHeaderItem(i).text() for i in range(6)] == [f"{c}\n[mm]" for c in ("x", "y", "z", "dx", "dy", "dz")]
    tip = form.rows["feature_angle"].label.toolTip()
    assert "feature_angle" in tip and i18n.tr(describe(Geometry)["properties"]["feature_angle"]["description"]) in tip
    assert any(w.text() == "°" for w in form.findChildren(QLabel))


def test_tool_tips_wrap_and_do_not_run_html():
    text = "Yield strength R_e < 300 of <img src='x'>; the field max_steps, F_K,req and K_t."
    tip = tip_html(text, "Name in commands: gap")
    assert tip.startswith("<p>") and "<img" not in tip and "R<sub>e</sub> &lt; 300" in tip
    assert "max_steps" in tip and "F<sub>K,req</sub>" in tip and "K<sub>t</sub>." in tip and "<small>Name in commands: gap</small>" in tip
    assert "minimum" not in field_tip("a", {}) and field_tip("a", {"minimum": 0.0, "unit": "mm^2"}).count("mm²") == 1


def test_a_tool_tip_names_no_code(schemas, lang):
    """The help texts are shared with the commands and name the codes; the tool tip shows the names of the window."""
    code, raw = re.compile(r"\b(?:None|False|True)\b|\b[a-z]{3,}_[a-z_]+\b"), []
    for where, schema in schemas.items():
        schema = i18n.schema(schema)
        names = names_of(schema, schema.get("x-scope") or schema.get("x-kind") or "")
        for path, name, _p, spec in fields(schema):
            text = field_tip(name, spec, names).split("</p>")[0]
            if name == "shape" and "sheet_channel" in str(spec):                               # drawn by the section picker
                continue
            if (found := code.findall(text)) and not name.endswith("_json"):            # an example of JSON keeps its paths
                raw.append(f"{where}: {path} {found}")
    assert not raw, f"{len(raw)} tool tip(s) with a code: {raw[:20]}"
    curve = {"properties": {"shape": {"type": "string", "enum": ["ramp", "half_sine"]}, "start": {"type": "number"}}}
    text = tip_html("ramp, half_sine: sigma_w after the ramp (None = 0)", names=names_of(curve))
    names = {"en": "<i>Ramp</i>, <i>Half sine</i>: σ<sub>w</sub> after the ramp (empty = 0)",
             "cs": "<i>Náběh</i>, <i>Půlsinus</i>: σ<sub>w</sub> after the ramp (prázdné = 0)"}
    assert text == f"<p>{names[lang]}</p>"
    values = {"rigid": "Rigid body", "nut": "Nut", "none": "None at all"}
    assert readable_html("rigid (the faces stay rigid) | nut, rigid: a nut; 1 = none", values) == \
        "<i>Rigid body</i> (the faces stay rigid) | <i>Nut</i>, <i>Rigid body</i>: a nut; 1 = none"


def test_a_symbol_is_not_read_inside_of_a_word():
    text = readable_html("proti kritickému útlumu, Špičkové napětí, lambda^2, DeltaT, mu")
    assert text == "Proti kritickému útlumu, Špičkové napětí, λ², ΔT, μ"
    assert symbol_html("kritickému Špičkové") == "kritickému Špičkové"


def test_a_list_of_fixed_values_shows_their_names(schemas, monkeypatch):
    monkeypatch.setattr(i18n, "_lang", "cs")
    form = SchemaForm(schemas["feature probe"])
    kinds = form.field_editor("quantities")
    assert kinds.get() == ["displacement", "acceleration", "von_mises"] and kinds.list.item(0).text() == "Posuv"
    kinds.list.item(3).setCheckState(Qt.CheckState.Checked)
    assert kinds.get()[-1] == "stress"
    sides = SchemaForm(schemas["feature solar_load"]).field_editor("sides")
    sides.set(["top", "both"])
    assert sides.edit.text() == "Horní, Obě" and sides.get() == ["top", "both"]
    sides.edit.setText("bottom, horní")
    assert sides.get() == ["bottom", "top"]
    sides.edit.setText("vedle")
    with pytest.raises(ValueError, match="Horní, Dolní, Obě"):
        sides.get()
    springs = SchemaForm(schemas["feature frame_support"]).field_editor("springs")
    springs.set({"ux": 1000.0})
    assert springs.get() == {"ux": 1000.0} and springs.table.item(0, 0) is None or springs.table.item(0, 0).text() == "Posuv ve směru x"


def test_units_are_printed_as_units():
    assert [unit_text(u) for u in ("t/mm^3", "degC", "deg", "-", "W/(m^2 K)", "N mm", "mm^4", "um", "MPa sqrt(m)")] == \
        ["t/mm³", "°C", "°", "", "W/(m² K)", "N mm", "mm⁴", "µm", "MPa √m"]


def test_a_name_of_the_project_is_not_translated(monkeypatch):
    monkeypatch.setattr(i18n, "_lang", "cs")
    meta = {"settings": {"dt": None}, "settings_help": {"dt": "Time between two steps."}, "settings_units": {"dt": "s"}}
    form = SchemaForm(settings_schema(meta, mesh_names=["static", "default"]))
    assert [form.field_editor("mesh").combo.itemText(i) for i in range(2)] == ["static", "default"]
    assert form.field_editor("dt").edit.placeholderText() == i18n.tr("(required)")
    assert symbol_html("a_b") == "a<sub>b</sub>"


# ------------------------------------------------------------------------------------------------ results
def test_the_quantities_of_a_result_have_names(monkeypatch):
    """The fields of the results, the curves of the probes and the bolt forces: no code in the combo boxes and in the legend."""
    from feab.app.results_api import STRESS_3D, STRESS_AXI
    from feab.post.bolt_dynamics import COMPONENTS
    from feab.post.probes import KEYS
    from feab.ui.plots import bolt_force
    from feab.ui.result_names import case_text, legend_text, quantity_text
    codes = [*STRESS_3D, *STRESS_AXI, *KEYS, "von Mises [MPa]", "|U| [mm]", "Ux [mm]", "Ur [mm] (CS1)", "T [degC]", "|q| [W/m^2]",
             "PEEQ [-]", "|phi|",
             "contact_pressure", "contact_opening", "contact_slip", "contact_shear", "contact_status", "u_rms_mm", "von_mises_rms_MPa",
             "acc_rms_g"]
    for lang in ("en", "cs"):
        monkeypatch.setattr(i18n, "_lang", lang)
        for text in [f(c) for c in codes for f in (quantity_text, legend_text)] + [bolt_force(c) for c in COMPONENTS]:
            assert not re.search(r"_|degC|\^|\[-\]", text), text
    assert quantity_text("T [degC]") == "Teplota T [°C]" and legend_text("T [degC]") == "T [°C]"
    assert quantity_text("Ur [mm] (CS1)") == "Posuv Ur [mm] (CS1)" and quantity_text("acc_psd_g2Hz") == "PSD zrychlení [g²/Hz]"
    assert case_text("Mode 2 (113 Hz)") == "Vlastní tvar 2 (113 Hz)" and case_text("Load_case 1") == "Load_case 1"
    assert case_text("Mode 4") == "Vlastní tvar 4" and case_text("(no load)") == "(bez zatížení)"
    assert case_text("step 3 (load factor 0.5)") == "krok 3 (součinitel zatížení 0.5)"


def test_a_combo_box_with_names_keeps_the_codes():
    from feab.ui.result_names import NamedCombo, quantity_text
    c = NamedCombo(quantity_text)
    c.addItems(["contact_pressure", "von Mises [MPa]"])
    c.setCurrentText("von Mises [MPa]")
    assert c.currentText() == "von Mises [MPa]" and c.shown_text() == "von Mises stress [MPa]"
    assert c.itemDelegate().displayText("contact_pressure", c.locale()) == "Contact pressure [MPa]" and not c.grab().isNull()


def test_the_table_of_a_tool_has_readable_columns(monkeypatch):
    from feab.ui.result_columns import cell_text, column_title, item_title, table
    rows = [{"case": "Mode 2 (113 Hz)", "sigma_MPa": 12.3456789, "neuber": {"stress_MPa": 235.0, "strain": 0.001}, "ok": True,
             "xyz": [1.0, 2.0, 3.0], "deep": {"a": {"b": 1}}, "J_N_mm": 1.0}]
    keys, values = table(rows)
    assert keys == ["case", "sigma_MPa", "neuber / stress_MPa", "neuber / strain", "ok", "xyz", "J_N_mm"]         # 'deep' is in the JSON
    monkeypatch.setattr(i18n, "_lang", "cs")
    assert [column_title(k) for k in keys[:6]] == ["Zatěžovací stav", "Napětí σ [MPa]", "Neuber · Napětí σ [MPa]", "Neuber · Deformace ε",
                                                   "Vyhověl", "x, y, z [mm]"]
    assert [cell_text(k, v) for k, v in zip(keys, values[0])][:6] == ["Vlastní tvar 2 (113 Hz)", "12.346", "235", "0.001", "ano", "1, 2, 3"]
    assert column_title("mesh.order") == "mesh.order" and item_title("numpy") == "numpy"               # a path without a name, a name of the user
    assert cell_text("life", float("inf")) == "∞"
    monkeypatch.setattr(i18n, "_lang", "en")
    assert column_title("share_of_extreme") == "Share of the extreme" and column_title("J_N_mm").endswith("[N/mm]")


def test_the_columns_of_a_parametric_study_have_names():
    """A path into the project or into a summary is named; one with an unknown step stays as the user wrote it."""
    from feab.ui.summary_names import path_title
    names = {"mesh.size": "Velikost prvku [mm]", "materials[Steel].Re": "Mez kluzu Re (Steel)", "mesh.part_sizes.Kryt": "Velikosti podle dílů (Kryt)",
             "analyses[Únava].settings.marin": "Marinův součinitel (Únava)", "shell_thickness.Panel": "Tloušťka skořepiny (Panel)",
             "Static:cases.Tip.max_displacement_mm": "Static · Tip · Největší posuv [mm]", "Modes:modes[0].frequency_Hz": "Modes · Vlastní tvar 1 · Frekvence [Hz]",
             "Únava:cases[Provoz 1.5].min_safety": "Únava · Provoz 1.5 · Nejmenší součinitel bezpečnosti"}
    with i18n.speaking("cs"):
        assert {p: path_title(p) for p in names} == names
        for path in ("analyses[Static].cases[Tip].loads[0].F[2]", "Static:cases.Tip", "Static:cases.Tip.nonsense", "Static:info.dof", "point", "a:"):
            assert path_title(path) == path
    with i18n.speaking("en"):
        assert path_title("materials[Steel].Re") == "Yield strength Re (Steel)"


# ------------------------------------------------------------------------------------------------ vectors, units
def test_the_components_of_a_vector_have_their_names(schemas, lang):
    """x y z is the default; a longer vector and a pair (y, z) or (left, right) say what the numbers are."""
    from feab.ui.field_editors import is_vec
    for where, schema in schemas.items():
        for path, name, parent, spec in fields(schema):
            for s in (spec, spec.get("items") or {}):
                if is_vec(s) and s["minItems"] != 3:
                    cols = i18n.columns(name, parent)
                    assert len(cols) == s["minItems"] and len(set(cols)) == len(cols), f"{where}: {path}"
    editor = SchemaForm(schemas["calculator bolt_group"]).field_editor("centre")
    assert [lab.text() for lab in editor.labels] == ["y", "z"]


def test_the_results_of_the_calculators_have_units():
    """A length, a force or a stress without its unit is a mistake; the numbers without a dimension are listed here."""
    from feab.ui.calc_result import curves, flatten, unit_of
    plain = re.compile(r"(n|w|y|n_origin|tan_phi|iterations|Phi_n|S_[FD]|R_S|C\d|line|side|beta_w|efficiency)")
    s, missing = Session(in_process=True), []
    for kind, schema in s.run("calculator_kinds").items():
        out = s.run("calculate", kind=kind, **schema["x-example"])
        for path, v, _x in flatten(out["results"]):
            key = re.sub(r"\s*\[\d+\]$", "", path.split("/")[-1].strip())
            if isinstance(v, float) and not plain.fullmatch(key) and not unit_of(path, out["units"]):
                missing.append(f"{kind}: {path}")
        missing += [f"{kind}: {group} / {k}" for group, ax, _x, ys in curves(out["results"]) for k in (ax, *ys)
                    if not unit_of(f"{group} / {k}", out["units"])]
    s.close()
    assert not missing, missing[:20]
