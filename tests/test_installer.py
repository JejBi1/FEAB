"""installer/install.py: the plan (venv, pip of the extras and modules, launchers), refusals, the launchers' text and
the doctor that finds CalculiX with the installed FEAB code. Nothing is installed (dry run / tmp folders)."""
import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("feab_install", ROOT / "installer" / "install.py")
inst = importlib.util.module_from_spec(spec)
spec.loader.exec_module(inst)


def test_plan_of_a_new_folder(tmp_path):
    p = inst.plan(tmp_path, ["ui", "mcp"], ["nastran"], True)
    cmds = p["commands"]
    assert cmds[0] == [sys.executable, "-m", "venv", str(tmp_path / ".venv")]
    assert cmds[2][-2:] == ["-e", f"{ROOT}[ui,mcp]"]
    assert cmds[3][-1] == str(ROOT / "modules" / "feab-nastran")
    assert all(c[0] == p["python"] for c in cmds[1:])
    assert [Path(x).name for x in p["launchers"]] == ["FEAB.bat", "FEAB MCP.bat", "FEAB shell.bat"]


def test_refusals_and_core_only(tmp_path):
    with pytest.raises(SystemExit, match="unknown extra"):
        inst.plan(tmp_path, ["gui"], [], False)
    with pytest.raises(SystemExit, match="feab-nastran"):
        inst.plan(tmp_path, [], ["abaqus"], False)
    assert inst.plan(tmp_path, [], [], False)["commands"][2][-1] == str(ROOT)


def test_dry_run_changes_nothing(tmp_path, capsys):
    target = tmp_path / "x"
    assert inst.main(["--target", str(target), "--dry-run", "--modules", "nastran"]) == 0
    assert json.loads(capsys.readouterr().out)["target"] == str(target) and not target.exists()


def test_launchers(tmp_path):
    for f in inst.write_launchers(tmp_path):
        t = Path(f).read_bytes().decode("ascii")
        assert t.startswith("@echo off\r\n") and 'set "PYTHONPATH="' in t and "\n" not in t.replace("\r\n", "")
    assert "-m feab.ui" in (tmp_path / "FEAB.bat").read_text() and "-m feab.mcp" in (tmp_path / "FEAB MCP.bat").read_text()


def test_doctor_uses_the_feab_finders():
    d = inst.doctor(ROOT)                      # the development venv of the FEAB folder
    assert set(d) == {"ccx", "mystran"}, d
