"""The table editors of layups and frames: what they show and write back is the model, digit for digit."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication  # noqa: E402

from feab.app import Session  # noqa: E402
from feab.model import dump  # noqa: E402
from feab.ui.editors import FrameEditorDialog, LayupEditorDialog  # noqa: E402

APP = QApplication.instance() or QApplication([])


def test_the_layup_editor_does_not_carry_the_plies_to_another_part():
    s = Session()
    s.run("add_material", name="Skin", E=70000.0, nu=0.3)
    s.run("set_shell_layup", part="Panel", plies=[{"material": "Skin", "thickness": 1.2345678, "angle": 45.0}] * 3)
    ld = LayupEditorDialog(s)
    ld.cmb_part.setCurrentText("Panel")
    assert ld.tbl.rowCount() == 3 and ld.tbl.item(0, 1).text() == "1.2345678"
    ld.cmb_part.setCurrentText("Rib")
    assert ld.tbl.rowCount() == 1 and ld.tbl.item(0, 2).text() == "0"
    ld.tbl.item(0, 1).setText("0,25")                 # a typed row stays while the name of the part is typed
    ld.cmb_part.setCurrentText("Rib2")
    assert ld.apply() and s.project_data().shell_layups["Rib2"].plies[0].thickness == 0.25
    ld.close()
    s.close()


def test_the_frame_editor_keeps_all_digits_and_the_given_properties():
    s = Session()
    s.run("add_material", name="Steel", E=210000.0, nu=0.3)
    s.run("set_frame", nodes=[{"name": "A", "xyz": [0, 0, 0]}, {"name": "B", "xyz": [1234.5678, 0, 0]}],
          sections=[{"name": "S", "material": "Steel", "profile": "IPE 120", "override": {"A": 1400.25}}],
          members=[{"name": "M", "start": "A", "end": "B", "section": "S"}])
    before = dump(s.project_data().frame)
    fd = FrameEditorDialog(s)
    assert fd.apply() and dump(s.project_data().frame) == before
    fd.close()
    s.close()
