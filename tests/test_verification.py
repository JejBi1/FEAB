"""Verification gate (feab/app/verification.py): every benchmark within its tolerance (closed forms to rounding, beam
theory and the NAFEMS LE1 / LE10 / T1 / FV32 within the tolerance of the mesh), the CSV, the table in the report."""
import csv
import os
from pathlib import Path

import pytest
pytestmark = pytest.mark.slow

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from feab.app import CommandError, Session
from feab.app.verification import CASES

ROOT = Path(__file__).resolve().parents[1]


def test_every_benchmark_passes(tmp_path):
    s = Session(workdir=tmp_path / "w", in_process=True)
    r = s.run("verification", csv_path=str(tmp_path / "gate.csv"))
    bad = [x for x in r["rows"] if not x["passed"]]
    assert r["all_passed"] and not bad, bad
    assert r["cases"] == len(CASES) and r["total"] >= len(CASES)
    le10 = next(x for x in r["rows"] if x["case"] == "nafems_le10")
    assert le10["reference"] == -5.38 and le10["deviation"] < 0.01                 # measured 0.26 % (size 120 mm)
    t1 = next(x for x in r["rows"] if x["case"] == "nafems_t1")
    assert t1["deviation"] < 0.015                                                 # measured 0.97 % (finite plate: +1 %)
    fv32 = [x for x in r["rows"] if x["case"] == "nafems_fv32"]
    assert len(fv32) == 6 and max(x["deviation"] for x in fv32) < 1e-3              # measured 0.04 %
    rows = list(csv.DictReader(open(r["csv"], encoding="utf-8")))
    assert len(rows) == r["total"] and {"reference", "feab", "deviation"} <= set(rows[0])
    with pytest.raises(CommandError, match="unknown case"):
        s.run("verification", cases=["le99"])


def test_the_table_is_in_the_report(tmp_path):
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("open", path=str(ROOT / "examples" / "cantilever.feab.json"))
    s.run("set_mesh", size=10.0)
    s.run("solve", analysis="Static")
    out = s.run("report", analysis="Static", path=str(tmp_path / "r.html"), images=False, verification=True)
    h = Path(out["html"]).read_text(encoding="utf-8")
    assert "Ověřovací úlohy" in h and "NAFEMS LE10" in h and "Reprodukovatelnost" in h
