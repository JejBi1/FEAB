"""What makes the program wait less (several cores, threads beside the start, stages of a job) changes no result."""
from __future__ import annotations

import json
import os
import sys
import threading
import time
from pathlib import Path

import numpy as np
import pytest

from feab.app import Session
from feab.mesh import sizing, worker
from feab.mesh import preview as pv_mod

ROOT = Path(__file__).resolve().parents[1]
BRACKET = {"kind": "boxes", "boxes": [[0, 0, 0, 40, 20, 4], [0, 0, 4, 4, 20, 30]], "path": ""}
JOBS = {
    "bracket with a finer sphere": (BRACKET, {"size": 5.0, "spheres": [{"center": [2, 10, 4], "radius": 5, "size": 1.5}]}),
    "quarter of an ellipse (LE10)": ({"kind": "step", "path": str(ROOT / "examples/benchmarks/nafems_le10.step")},
                                     {"size": 300, "curvature_elements": 12}),
}


def _meshed(folder: Path, geometry: dict, settings: dict) -> dict[str, np.ndarray]:
    folder.mkdir()
    out = folder / "mesh.npz"
    (folder / "job.json").write_text(json.dumps({"geometry": geometry, "settings": settings, "out": str(out)}), encoding="utf-8")
    assert worker.main(str(folder / "job.json")) == 0
    with np.load(out) as z:
        return {k: z[k] for k in z.files}


@pytest.mark.parametrize("name", JOBS)
def test_the_mesh_is_the_same_on_one_core_and_on_eight(tmp_path, monkeypatch, name):
    """The edges are divided on several cores: no node, element or number may depend on how many there are."""
    monkeypatch.setattr(os, "cpu_count", lambda: 8)
    got = []
    for i, cores in enumerate((1, 8, 8)):
        monkeypatch.setattr(worker, "EDGE_THREADS", cores)
        got.append(_meshed(tmp_path / str(i), *JOBS[name]))
    for other in got[1:]:
        assert set(other) == set(got[0]) and all(np.array_equal(other[k], got[0][k]) for k in other)


def _first_that_fits(m: sizing.Measures, quality: str) -> float:
    """The size of a preset by trying one after another from the smallest (`sizing.suggested` halves the interval)."""
    share, along, circle, least, most = sizing._RULES[quality]
    size, widest = m.diagonal / along, m.diagonal
    if m.wall > 0:
        size, widest = min(size, share * m.wall), sizing.WIDEST * m.wall
    sizes = [size]
    while sizes[-1] * 1.1 <= widest:
        sizes.append(sizes[-1] * 1.1)
    counts = [sizing.elements(m, x, x / least, circle) for x in sizes]
    enough = max(most, 1.25 * min(counts))
    return sizing._rounded(next(x for x, n in zip(sizes, counts) if n <= enough))


@pytest.mark.parametrize("boxes", [[[0, 0, 0, 80, 40, 10]], [[0, 0, 0, 3000, 2000, 1]], [[60 * i, 0, 0, 50, 50, 0.5] for i in range(40)]],
                         ids=["block", "large sheet", "many sheets"])
def test_the_suggested_sizes_are_those_of_the_full_search(tmp_path, boxes):
    pv_mod._MEMORY.clear()
    m = sizing.measures(pv_mod.make_preview({"kind": "boxes", "boxes": boxes}, tmp_path, tmp_path))
    assert {q: v["size"] for q, v in sizing.suggested(m).items()} == {q: _first_that_fits(m, q) for q in sizing.QUALITIES}


def test_reading_a_file_says_what_it_does(tmp_path):
    pytest.importorskip("PySide6.QtCore")
    from feab.ui.jobs import Job
    with Session(workdir=tmp_path / "work") as s:
        job = Job.call(s, "preview", "Reading", "geometry_preview")
        job._wall0 = time.time() - 60
        assert job.describe() == ("Reading...", -1.0)                          # the child process has not begun
        log = s.workdir / "preview_1" / "preview.log"
        log.parent.mkdir()
        log.write_text("stage: reading the file\nInfo: something\nstage: drawing the faces\n", encoding="utf-8")
        assert job.describe() == ("Reading: drawing the faces", -1.0)
        old = time.time() - 3600
        os.utime(log, (old, old))                                              # of a file read before
        assert job.describe() == ("Reading...", -1.0)


def test_a_failed_preview_tells_the_reason_not_its_stage(tmp_path):
    from feab.mesh import child_failed
    log = tmp_path / "preview.log"
    log.write_text("the file has no shape\nstage: drawing the faces\n", encoding="utf-8")
    said = str(child_failed(log, 2, "geometry preview"))
    assert "the file has no shape" in said and "stage" not in said


@pytest.mark.skipif(sys.platform != "win32", reason="the driver of Windows")
def test_the_graphics_driver_is_held_until_the_view_has_it():
    from feab.ui import winshell
    until, answer = threading.Event(), []
    th = threading.Thread(target=lambda: answer.append(winshell.hold_opengl(until)), daemon=True)
    th.start()
    th.join(0.5)
    until.set()
    th.join(20)
    assert not th.is_alive() and answer in ([True], [False])                   # False: a machine without OpenGL


def test_the_start_without_a_screen_begins_no_driver(qapp):
    from PySide6.QtGui import QGuiApplication
    from feab.ui import warmup
    if QGuiApplication.platformName() != "offscreen":
        pytest.skip("this run has a screen")
    before = {t.name for t in threading.enumerate()}
    warmup.early().set()
    assert {t.name for t in threading.enumerate()} == before
