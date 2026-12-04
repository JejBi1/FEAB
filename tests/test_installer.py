"""installer/install.py: the plan (venv, pip of the extras and modules, launchers), refusals, the launchers' text and
the doctor that finds CalculiX with the installed FEAB code. Nothing is installed (dry run / tmp folders)."""
import importlib.util
import json
import subprocess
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
    plan = json.loads(capsys.readouterr().out)
    assert plan["target"] == str(target) and not target.exists()
    assert f"{ROOT}[ui,mcp,direct]" in plan["commands"][2]


def test_launchers(tmp_path):
    for f in inst.write_launchers(tmp_path):
        t = Path(f).read_bytes().decode("ascii")
        assert t.startswith("@echo off\r\n") and 'set "PYTHONPATH="' in t and "\n" not in t.replace("\r\n", "")
    assert "-m feab.ui" in (tmp_path / "FEAB.bat").read_text() and "-m feab.mcp" in (tmp_path / "FEAB MCP.bat").read_text()


def test_doctor_uses_the_feab_finders():
    d = inst.doctor(ROOT)                      # the development venv of the FEAB folder
    assert set(d) == {"ccx", "mystran"}, d


def test_uninstall_removes_only_what_the_installation_made(tmp_path, monkeypatch):
    monkeypatch.setenv("APPDATA", str(tmp_path / "appdata"))
    (tmp_path / ".venv" / "Scripts").mkdir(parents=True)
    inst.write_launchers(tmp_path)
    (tmp_path / "project.feab.json").write_text("{}")
    assert len(inst.uninstall(tmp_path, dry_run=True)) == 4 and (tmp_path / ".venv").exists()
    gone = inst.uninstall(tmp_path)
    assert {Path(p).name for p in gone} == {".venv", "FEAB.bat", "FEAB MCP.bat", "FEAB shell.bat"}
    assert sorted(p.name for p in tmp_path.iterdir()) == ["project.feab.json"]
    assert inst.uninstall(tmp_path) == []


def test_package_leaves_out_books_binaries_and_environments(tmp_path):
    pspec = importlib.util.spec_from_file_location("feab_package", ROOT / "installer" / "package.py")
    pkg = importlib.util.module_from_spec(pspec)
    pspec.loader.exec_module(pkg)
    for rel in ("book.pdf", "docs/x.pdf", ".venv/Scripts/python.exe", ".scratch/a.py", "tools/mystran/mystran.exe",
                "feab/__pycache__/a.pyc", "FEAB.bat", "dist/FEAB.zip", "tests/test_checks.py",
                "modules/feab-nastran/tests/test_nastran.py"):
        assert pkg.excluded(rel), rel
    for rel in ("Install FEAB.bat", "feab/report/pdf.py", "installer/install.py", "modules/feab-nastran/pyproject.toml"):
        assert not pkg.excluded(rel), rel
    d = pkg.build(tmp_path, dry_run=True)
    assert "Install FEAB.bat" in d["names"] and "pyproject.toml" in d["names"]
    assert not [n for n in d["names"] if n.lower().endswith(".pdf") or n.startswith(("tools/", ".venv/"))]
    assert not tmp_path.joinpath(Path(d["zip"]).name).exists()


def test_bundle_excludes_static_libs_headers_and_unused_vtk(tmp_path):
    sys.path.insert(0, str(ROOT / "installer"))
    try:
        bspec = importlib.util.spec_from_file_location("feab_bundle", ROOT / "installer" / "bundle.py")
        bnd = importlib.util.module_from_spec(bspec)
        bspec.loader.exec_module(bnd)
    finally:
        sys.path.pop(0)
    for rel in ("Lib/gmsh.dll.lib", "Include/gmsh.h", "Lib/site-packages/PySide6/QtCore.pyi",
                "Lib/site-packages/pytest/__init__.py", "Lib/site-packages/vtkmodules/vtkTestingCore.cp311-win_amd64.pyd"):
        assert bnd.venv_excluded(rel), rel
    for rel in ("Scripts/python.exe", "Lib/gmsh-4.15.dll", "Lib/site-packages/PySide6/Qt6Core.dll"):
        assert not bnd.venv_excluded(rel), rel
    d = bnd.build(tmp_path, dry_run=True)
    assert d["source_files"] > 0 and d["venv_saved_mb"] >= 0.0


@pytest.mark.skipif(sys.platform != "win32", reason="Start menu shortcuts are made on Windows")
def test_uninstall_keeps_the_shortcuts_of_another_copy(tmp_path, monkeypatch):
    monkeypatch.setenv("APPDATA", str(tmp_path / "appdata"))
    here, other = tmp_path / "here", tmp_path / "other"
    for d in (here, other):
        d.mkdir()
        inst.write_launchers(d)
    if not inst.make_shortcuts(here):
        pytest.skip("no PowerShell")
    assert inst._menu_points_to(here) and not inst._menu_points_to(other)
    lnk = inst.start_menu() / "FEAB.lnk"                      # the shortcut shows the icon of FEAB
    got = subprocess.run(["powershell", "-NoProfile", "-Command",
                          f"(New-Object -ComObject WScript.Shell).CreateShortcut('{lnk}').IconLocation"],
                         capture_output=True, text=True).stdout
    assert got.strip().lower().startswith(str(inst.ROOT / inst.APP_ICON).lower())
    inst.uninstall(other)
    assert inst.start_menu().is_dir()                         # the shortcuts of `here` stay
    inst.uninstall(here)
    assert not inst.start_menu().exists()
