"""Parametric study (feab/app/study.py): paths into the project JSON, grid / zip / explicit points, the watched summary
values (the tip deflection of the cantilever is 1 / E), failed points in the table, the CSV, the project unchanged."""
import csv
from pathlib import Path

import pytest

from feab.app import CommandError, Session
from feab.app.study import get_path, set_path

ROOT = Path(__file__).resolve().parents[1]
WATCH = "Static:cases.Tip force.max_displacement_mm"


def test_paths():
    d = {"materials": [{"name": "S235", "E": 1.0}], "a": {"b": [1, 2, [3, 4]]}}
    assert get_path(d, "materials[S235].E") == 1.0 and get_path(d, "a.b[2][1]") == 4 and get_path(d, "a.b[-1][0]") == 3
    set_path(d, "materials[S235].E", 2.0)
    set_path(d, "a.c", 5)                                   # a new key of a dict
    assert d["materials"][0]["E"] == 2.0 and d["a"]["c"] == 5
    with pytest.raises(CommandError, match="no element named"):
        get_path(d, "materials[S355].E")
    with pytest.raises(CommandError, match="outside"):
        get_path(d, "a.b[7]")


@pytest.fixture
def session(tmp_path):
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("open", path=str(ROOT / "examples" / "cantilever.feab.json"))
    s.run("set_mesh", size=10.0)
    return s


def test_grid_study_of_the_modulus(session, tmp_path):
    before = session.project_data().to_json()
    out = session.run("parametric_study", watch=[WATCH], parameters={"materials[S235].E": [105000.0, 210000.0, 420000.0]},
                      csv_path=str(tmp_path / "study.csv"))
    assert out["points"] == 3 and out["failed"] == 0 and out["columns"] == ["materials[S235].E", WATCH]
    u = [r[WATCH] for r in out["rows"]]
    assert u[0] == pytest.approx(2 * u[1], rel=1e-9) and u[2] == pytest.approx(u[1] / 2, rel=1e-9)   # linear: u ~ 1 / E
    assert session.project_data().to_json() == before                                                # restored
    rows = list(csv.DictReader(open(out["csv"], encoding="utf-8-sig")))
    assert [float(r[WATCH]) for r in rows] == pytest.approx(u) and rows[0]["materials[S235].E"] == "105000.0"


def test_zip_points_and_failures(session):
    out = session.run("parametric_study", watch=[WATCH, "Static:cases.Gravity.max_von_mises_MPa"], mode="zip",
                      parameters={"materials[S235].E": [210000.0, -1.0], "mesh.size": [10.0, 10.0]})
    assert out["points"] == 2 and out["failed"] == 1 and "error" in out["rows"][1] and WATCH in out["rows"][0]
    out = session.run("parametric_study", watch=[WATCH], points=[{"mesh.size": 10.0}, {"mesh.size": 8.0}])
    assert out["failed"] == 0 and out["rows"][1][WATCH] != out["rows"][0][WATCH]                    # another mesh
    with pytest.raises(CommandError, match="no key"):
        session.run("parametric_study", watch=[WATCH], parameters={"mesh.sise": [1.0]})
    tol = "analyses[Static].settings.equilibrium_tol"                                   # a setting that is left on its default
    assert "equilibrium_tol" not in session.project.analysis("Static").settings
    out = session.run("parametric_study", watch=[WATCH], parameters={tol: [1e-6, 1e-5]})
    assert out["failed"] == 0 and [r[tol] for r in out["rows"]] == [1e-6, 1e-5]
    assert "equilibrium_tol" not in session.project.analysis("Static").settings
    with pytest.raises(CommandError, match="no key 'tol' .*equilibrium_tol"):
        session.run("parametric_study", watch=[WATCH], parameters={"analyses[Static].settings.tol": [1.0]})
    with pytest.raises(CommandError, match="same length|one length"):
        session.run("parametric_study", watch=[WATCH], mode="zip", parameters={"mesh.size": [1.0], "materials[S235].E": [1, 2]})
