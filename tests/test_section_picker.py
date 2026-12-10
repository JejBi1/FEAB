"""The section picker with sketches (forms of the calculators, the frame editor), the arcs of the frame editor and the
translated column titles of the small tables."""
import os

import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication  # noqa: E402

from feab.analytic.registry import kinds  # noqa: E402
from feab.app import Session  # noqa: E402
from feab.ui import i18n  # noqa: E402
from feab.ui.forms import SchemaForm, SectionFieldEditor  # noqa: E402
from feab.ui.section_picker import TYPES, SectionEditor, families_by_type  # noqa: E402

app = QApplication.instance() or QApplication([])


def test_every_type_has_a_sketch_and_the_en_families_are_sorted_in():
    assert {t for t, _n, _p in TYPES} == {"i", "channel", "angle", "tee", "rect", "circle", "tube", "rhs", "sheet_channel"}
    fams = families_by_type()
    assert {"IPE", "HEB"} <= {names[0].split()[0] for _t, names in fams["i"]}
    assert fams["tube"][0][1][0].startswith("CHS") and fams["angle"] and fams["channel"] and fams["rhs"]
    e = SectionEditor()
    assert all(not b.icon().isNull() for b in e.buttons.values())


@pytest.mark.parametrize("value,expect", [
    ({"profile": "IPE 200"}, {"profile": "IPE 200"}),
    ({"profile": "HE 200 B"}, {"profile": "HEB 200"}),                       # the parser finds the name of the tables
    ({"profile": "CHS 60.3x4"}, {"profile": "CHS 60.3x4"}),
    ({"shape": "rect", "dims": {"b": 20, "h": 40}}, {"shape": "rect", "dims": {"b": 20.0, "h": 40.0}}),
    ({"shape": "channel", "dims": {"h": 100, "b": 50, "tw": 5, "tf": 8, "slope": 8.0}},   # a dimension the form hides is kept
     {"shape": "channel", "dims": {"h": 100.0, "b": 50.0, "tw": 5.0, "tf": 8.0, "slope": 8.0}}),
])
def test_picker_round_trip(value, expect):
    e = SectionEditor()
    e.set(value)
    assert e.get() == expect
    assert e.lbl_props.text().startswith("A = ")


def test_picker_refuses_an_incomplete_section():
    e = SectionEditor()
    with pytest.raises(ValueError):
        e.get()
    e.set_type("i", source="Own dimensions")
    e.dim_edits["h"].setText("200")
    with pytest.raises(ValueError, match="b"):
        e.get()


def test_calculator_forms_use_the_picker():
    k = kinds()
    sec = SchemaForm(k["section"])                     # the section fields at the top level: one picker, spread values
    assert isinstance(sec.field_editor("profile"), SectionFieldEditor) and "shape" not in sec.rows
    sec.set_values({"profile": "UPN 200"})
    assert sec.values() == {"profile": "UPN 200", "density": 7.85e-9}
    sec.set_values({"shape": "tube", "dims": {"D": 60, "t": 4}})
    assert sec.values()["shape"] == "tube" and "profile" not in sec.values()
    cb = SchemaForm(k["curved_beam"])
    cb.set_values(k["curved_beam"]["x-example"])
    assert cb.values()["section"] == {"shape": "rect", "dims": {"h": 40.0, "b": 20.0}}
    beam = SchemaForm(k["beam"])                        # an optional section: off = None
    assert "section" not in beam.values() or beam.values()["section"] is None
    beam.set_values({"section": {"profile": "IPE 300"}})
    assert beam.values()["section"] == {"profile": "IPE 300"}


def test_table_titles_in_czech():
    from PySide6.QtWidgets import QTableWidget
    i18n.install(app, "cs")
    try:
        f = SchemaForm({"properties": {"dims": {"type": "object", "additionalProperties": {"type": "number"}, "unit": "mm"}}})
        t = f.findChild(QTableWidget)
        heads = [t.horizontalHeaderItem(i).text() for i in range(t.columnCount())]
        assert heads == ["název", "hodnota\n[mm]"]
    finally:
        i18n.install(app, "en")


def test_frame_editor_arc_and_section_picker(monkeypatch):
    from feab.ui import editors
    from feab.ui.editors import ArcDialog, FrameEditorDialog, arc_through
    assert arc_through([0, 0, 0], [1000, 0, 0], 250, (0, 0, 1)) == pytest.approx([500, 0, 250])
    assert arc_through([0, 0, 0], [0, 0, 1000], 500, (1, 0, 0)) == pytest.approx([500, 0, 500])
    with pytest.raises(ValueError):
        arc_through([0, 0, 0], [1000, 0, 0], 100, (1, 0, 0))
    s = Session(in_process=True)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=7.85e-9)
    fd = FrameEditorDialog(s)
    dlg = ArcDialog(fd._nodes(), fd)
    dlg.cmb_by.setCurrentIndex(dlg.cmb_by.findData("half"))
    assert dlg.through() == pytest.approx([500, 0, 500])
    dlg.cmb_by.setCurrentIndex(dlg.cmb_by.findData("radius"))
    dlg.spn.setValue(1000.0)
    assert dlg.rise() == pytest.approx(1000 - (1000 ** 2 - 500 ** 2) ** 0.5)
    assert fd.add_arc(dlg)

    class Picked:                                    # the section dialog answers with a CHS
        def __init__(self, value, parent):
            self.v = value

        def exec(self):
            return editors.QDialog.DialogCode.Accepted

        def value(self):
            return {"profile": "CHS 60.3x4"}
    monkeypatch.setattr("feab.ui.section_picker.SectionDialog", Picked)
    assert fd.choose_section(0)
    assert fd.apply()
    fr = s.project_data().frame
    assert fr.sections[0].profile == "CHS 60.3x4"
    arc = [m for m in fr.members if m.through is not None]
    assert len(arc) == 1 and len(fr.members) == 2
    fd.close()
    s.close()
