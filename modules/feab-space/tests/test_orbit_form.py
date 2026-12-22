"""The form of the load `orbit_load` in the window (Qt offscreen)."""
import os

import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication, QTableWidget  # noqa: E402

from feab.app import Session  # noqa: E402
from feab.model import load_feature  # noqa: E402
from feab.ui.forms import SchemaForm  # noqa: E402
from tests.test_ui_forms import CTX, filled, norm  # noqa: E402

app = QApplication.instance() or QApplication([])


def test_the_points_of_an_orbit_are_a_table():
    """Rows with directions (vectors) are edited as a table, not as JSON text, and come back unchanged."""
    points = [{"time": t, "to_sun": [1.0, 0.0, 0.5], "to_planet": [0.0, 0.0, -1.0], "distance": 7000.0, "sunlit": s}
              for t, s in ((0.0, 1.0), (60.0, 0.0), (120.0, 1.0))]
    schema = Session(in_process=True).run("feature_kinds")["orbit_load"]
    sample = {**filled(schema), "selections": ["A"], "absorptivity": [0.3], "emissivity": [0.8],
              "points": points, "period": 120.0}
    form = SchemaForm(schema, initial=sample, **CTX, validator=lambda v: load_feature({"kind": "orbit_load", **v}, "orbit_load"))
    assert form.errors() == {} and norm(form.values()["points"]) == points
    assert any(t.rowCount() == 3 for t in form.findChildren(QTableWidget))
