"""The kernel compiled beside the open window (feab.kernel.precompile): the list of functions is the one the analyses call, and the
work is done once per installed copy."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from feab.kernel import precompile
from feab.mesh import child_env

ROOT = Path(__file__).resolve().parents[1]
ANALYSES = """
import json, sys
from pathlib import Path
import numpy as np
from numba.core.registry import CPUDispatcher
from feab.app import Session
from feab.kernel import precompile
from feab.kernel.assembly import assemble
for i, name in enumerate(sys.argv[2:]):
    with Session(workdir=Path(sys.argv[1]) / str(i), in_process=True) as s:
        s.run("open", path=name)
        for a in s.project.analyses:
            s.run("solve", analysis=a.name)
nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [.5, 0, 0], [.5, .5, 0], [0, .5, 0], [0, 0, .5], [.5, 0, .5], [0, .5, .5]], float)
tets = np.asfortranarray(np.tile(np.arange(10), (2, 1)))                    # a table that numpy left in the other order
assemble(nodes, tets, np.zeros(2, np.int64), np.eye(6)[None], np.arange(30) < 6, np.zeros(30))
listed = {}
for name, types in precompile.rows():
    listed.setdefault(name, set()).add(types)
used, more = set(), []
for module, m in list(sys.modules.items()):
    if module.startswith(("feab.kernel.", "feab_fatigue.")):
        for k, f in vars(m).items():
            if isinstance(f, CPUDispatcher) and f.__module__ == module:
                name = f"{module}.{k}"
                called = set(f.signatures)
                if name in listed and called:
                    used.add(name)
                    more += [f"{name} {' '.join(map(str, c))}" for c in called - listed[name]]
print(json.dumps([sorted(used), more]))
"""


def test_every_row_names_a_compiled_function_with_its_arguments():
    from numba.core.registry import CPUDispatcher
    rows = precompile.rows()
    assert len(rows) == len(set(rows)) >= 29
    for name, types in rows:
        f = precompile.function(name)
        assert isinstance(f, CPUDispatcher), name
        assert f.py_func.__code__.co_argcount == len(types), name


@pytest.mark.slow
def test_the_analyses_call_the_functions_as_they_are_listed(tmp_path):
    """Otherwise the first analysis after an installation compiles again what the list has with other types."""
    pytest.importorskip("feab_fatigue")
    ex = ROOT / "examples"
    projects = [ex / "gallery/bracket.feab.json", ex / "gallery/heated_plate.feab.json", ex / "gallery/fatigue_beam.feab.json",
                ex / "gallery/snap_through.feab.json", ex / "benchmarks/plate_buckling.feab.json", ex / "benchmarks/nafems_t3.feab.json"]
    r = subprocess.run([sys.executable, "-P", "-c", ANALYSES, str(tmp_path), *map(str, projects)], capture_output=True, text=True,
                       env=child_env(), cwd=tmp_path, encoding="utf-8")
    assert r.returncode == 0, r.stderr[-2000:]
    used, more = json.loads(r.stdout.strip().splitlines()[-1])
    assert not more
    assert {"feab.kernel." + n for n in ("assembly._node_graph", "assembly.assemble_K", "assembly.dof_pattern", "assembly._thermal_batch",
                                         "recovery._recover_batch", "recovery._recover_scatter", "mass.batch_m", "heat._batch_KM",
                                         "heat._recover_batch", "geometric._batch_KG", "nonlinear._batch_tl")} <= set(used)
    assert "feab_fatigue.rainflow.proportional_nodes" in used


@pytest.fixture
def cache(tmp_path, monkeypatch):
    monkeypatch.setenv("NUMBA_CACHE_DIR", str(tmp_path))
    monkeypatch.setattr(precompile, "KERNEL", "cavity._coprime_stride i\n")         # the smallest one
    monkeypatch.setattr(precompile.modules, "active", lambda: ())
    monkeypatch.setattr(precompile.platform, "processor", lambda: "a processor")   # on Linux it starts `uname -p`: the tests replace Popen
    return tmp_path


def test_it_is_done_once_for_each_version_of_the_code(cache, monkeypatch):
    if os.name != "nt":
        monkeypatch.setattr(os, "nice", lambda n: 0)
    started = []
    monkeypatch.setattr(precompile.subprocess, "Popen", lambda cmd, **k: started.append((cmd, k)) or cmd)
    monkeypatch.setattr(precompile, "usable_cpus", lambda: 16)
    precompile.start()
    assert sorted(c[-1] for c, _ in started) == ["0", "1", "2", "3"]                # four processes, a share each
    assert all(c[1:4] == ["-P", "-m", "feab.kernel.precompile"] and k["cwd"] == str(cache) for c, k in started)
    for part in ("0", "2", "3"):
        assert precompile.main([part]) == 0
    assert precompile.missing() == [1]                                              # a program killed in the middle goes on
    assert precompile.main(["1"]) == 0
    started.clear()
    assert precompile.start() == [] and not started
    monkeypatch.setattr(precompile, "_stamp", lambda: "an update")
    assert precompile.missing() == [0, 1, 2, 3]


def test_a_small_computer_gets_one_process(cache, monkeypatch):
    started = []
    monkeypatch.setattr(precompile.subprocess, "Popen", lambda cmd, **k: started.append(cmd[4:]) or cmd)
    monkeypatch.setattr(precompile, "usable_cpus", lambda: 2)
    precompile.start()
    assert started == [["0", "1", "2", "3"]]


def test_nothing_without_a_cache_folder(monkeypatch):
    monkeypatch.delenv("NUMBA_CACHE_DIR", raising=False)
    assert precompile.missing() == [] and precompile.start() == []


def test_a_function_that_cannot_be_compiled_is_left_to_its_analysis(cache, monkeypatch):
    if os.name != "nt":
        monkeypatch.setattr(os, "nice", lambda n: 0)
    monkeypatch.setattr(precompile, "KERNEL", "cavity.no_such_function i\n")
    assert precompile.main(["0", "1", "2", "3"]) == 0 and precompile.missing() == []
