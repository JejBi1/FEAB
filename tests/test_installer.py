"""installer/install.py: the plan (venv, pip of the extras and modules, launchers), refusals, the launchers' text and
the doctor that finds CalculiX with the installed FEAB code. Nothing is installed (dry run / tmp folders)."""
import importlib.util
import json
import platform
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("feab_install", ROOT / "installer" / "install.py")
inst = importlib.util.module_from_spec(spec)
spec.loader.exec_module(inst)


def test_plan_of_a_new_folder(tmp_path):
    p = inst.plan(tmp_path, ["ui", "mcp"], ["nastran"], True, posix=False)
    cmds = p["commands"]
    assert cmds[0] == [sys.executable, "-m", "venv", str(tmp_path / ".venv")]
    assert cmds[2][-2:] == ["-e", f"{ROOT}[ui,mcp]"]
    assert cmds[3][-1] == str(ROOT / "modules" / "feab-nastran")
    assert all(c[0] == p["python"] for c in cmds[1:])
    assert [Path(x).name for x in p["launchers"]] == ["FEAB.bat", "FEAB MCP.bat", "FEAB shell.bat"]
    assert p["optional"] == [] and p["shortcuts"]


def test_plan_on_linux_and_the_optional_direct_solver(tmp_path):
    p = inst.plan(tmp_path, ["mcp", "direct"], [], True, posix=True)
    assert p["python"] == str(tmp_path / ".venv" / "bin" / "python")
    assert p["commands"][-1][-2:] == ["-e", f"{ROOT}[mcp]"]                    # the direct solver is not required
    assert p["optional"] == [[p["python"], "-m", "pip", "install", "-c", str(inst.CONSTRAINTS), "rslab"]]   # tested version
    assert [Path(x).name for x in p["launchers"]] == ["feab-cli", "feab-ui", "feab-mcp"]
    assert not p["shortcuts"]                                                    # no window: no menu entry
    assert inst.plan(tmp_path, ["ui"], [], True, posix=True)["shortcuts"]


def test_a_python_without_ensurepip_gets_pip_from_pypa(tmp_path, monkeypatch):
    monkeypatch.setattr(inst, "has_ensurepip", lambda: False)                   # Debian / Ubuntu without python3-venv
    p = inst.plan(tmp_path, ["mcp"], [], False, posix=True)
    pyz = str(tmp_path / ".venv" / "pip.pyz")
    assert p["commands"][0] == [sys.executable, "-m", "venv", "--without-pip", str(tmp_path / ".venv")]
    assert p["commands"][1] == [p["python"], pyz, "install", "pip"]
    assert p["download"] == {inst.PIP_ZIPAPP_URL: {"dest": pyz, "sha256": inst.PIP_ZIPAPP_SHA256}}
    monkeypatch.setattr(inst, "has_ensurepip", lambda: True)
    assert inst.plan(tmp_path, ["mcp"], [], False, posix=True)["download"] == {}


def test_default_extras_follow_the_display(monkeypatch):
    monkeypatch.setattr(inst, "WINDOWS", False)
    monkeypatch.delenv("DISPLAY", raising=False)
    monkeypatch.delenv("WAYLAND_DISPLAY", raising=False)
    assert inst.default_extras() == "mcp,direct"                                 # a server or a cluster node
    monkeypatch.setenv("DISPLAY", ":0")
    assert inst.default_extras() == "ui,mcp,direct"
    monkeypatch.setattr(inst, "WINDOWS", True)
    monkeypatch.delenv("DISPLAY")
    assert inst.default_extras() == "ui,mcp,direct"


def test_refusals_and_core_only(tmp_path):
    with pytest.raises(SystemExit, match="unknown extra"):
        inst.plan(tmp_path, ["gui"], [], False)
    with pytest.raises(SystemExit, match="feab-nastran"):
        inst.plan(tmp_path, [], ["nonexistent"], False)
    assert inst.plan(tmp_path, [], [], False)["commands"][2][-1] == str(ROOT)


def test_the_modules_of_an_installation():
    """The default modules, more of them, one alone; every one exists and is the choice of the offline setup too."""
    assert inst.chosen_modules("") == list(inst.DEFAULT_MODULES)
    assert inst.chosen_modules("nastran, feab-space") == [*inst.DEFAULT_MODULES, "nastran"]
    assert inst.chosen_modules("none") == [] and inst.chosen_modules("none,fatigue") == ["fatigue"]
    assert all((ROOT / "modules" / f"feab-{m}" / "pyproject.toml").is_file() for m in inst.DEFAULT_MODULES)
    text = (ROOT / "installer" / "build_exe.py").read_text(encoding="utf-8")
    line = next(x for x in text.splitlines() if x.startswith("MODULES = "))
    assert eval(line.partition("=")[2].partition("#")[0]) == tuple(f"feab-{m}" for m in inst.DEFAULT_MODULES)


def test_dry_run_changes_nothing(tmp_path, capsys, monkeypatch):
    monkeypatch.setenv("DISPLAY", ":0")                   # a desktop: the window is a default extra on Linux too
    target = tmp_path / "x"
    assert inst.main(["--target", str(target), "--dry-run", "--modules", "nastran"]) == 0
    plan = json.loads(capsys.readouterr().out)
    assert plan["target"] == str(target) and not target.exists()
    assert any(f"{ROOT}[ui,mcp]" in c for c in plan["commands"]) and plan["optional"][0][-1] == "rslab"


def test_launchers(tmp_path):
    for f in inst.write_launchers(tmp_path, posix=False):
        t = Path(f).read_bytes().decode("ascii")
        assert t.startswith("@echo off\r\n") and 'set "PYTHONPATH="' in t and "\n" not in t.replace("\r\n", "")
    assert "-m feab.ui" in (tmp_path / "FEAB.bat").read_text() and "-m feab.mcp" in (tmp_path / "FEAB MCP.bat").read_text()


def test_linux_launchers_and_menu_entry(tmp_path, monkeypatch):
    (tmp_path / "feab").mkdir()                           # the package folder of FEAB: no launcher may take its name
    (tmp_path / "feab" / "__init__.py").write_text("")
    for f in inst.write_launchers(tmp_path, posix=True):
        t = Path(f).read_bytes().decode("ascii")
        assert t.startswith("#!/bin/sh\n") and "\r" not in t and "unset PYTHONHOME PYTHONPATH" in t
        assert t.rstrip().endswith('"$@"') and '"$HERE/.venv/bin/python" -I -m feab' in t
    assert "-m feab.ui" in (tmp_path / "feab-ui").read_text() and "-m feab.mcp" in (tmp_path / "feab-mcp").read_text()
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path / "data"))
    (entry,) = inst.make_shortcuts(tmp_path, posix=True)
    text = Path(entry).read_text(encoding="utf-8")
    assert entry == str(tmp_path / "data" / "applications" / "feab.desktop") and str(tmp_path / "feab-ui") in text
    monkeypatch.setattr(inst, "WINDOWS", False)
    (tmp_path / ".venv").mkdir()
    gone = {Path(p).name for p in inst.uninstall(tmp_path)}
    assert gone == {".venv", "feab-cli", "feab-ui", "feab-mcp", "feab.desktop"}
    assert (tmp_path / "feab" / "__init__.py").is_file()                  # the code stays


def test_linux_install_script_and_package_mode(tmp_path):
    sh = (ROOT / "installer" / "install_linux.sh").read_bytes()
    assert sh.startswith(b"#!/bin/bash\n") and b"installer/install.py" in sh and b">= (3, 11)" in sh
    pspec = importlib.util.spec_from_file_location("feab_package2", ROOT / "installer" / "package.py")
    pkg = importlib.util.module_from_spec(pspec)
    pspec.loader.exec_module(pkg)
    src = tmp_path / "a.sh"
    src.write_bytes(b"#!/bin/bash\r\necho hi\r\n")
    import zipfile
    with zipfile.ZipFile(tmp_path / "p.zip", "w") as z:
        pkg.add(z, src, "FEAB/a.sh")
    with zipfile.ZipFile(tmp_path / "p.zip") as z:
        info = z.getinfo("FEAB/a.sh")
        assert info.external_attr >> 16 == 0o100755 and z.read("FEAB/a.sh") == b"#!/bin/bash\necho hi\n"


def test_doctor_uses_the_feab_finders():
    d = inst.doctor(ROOT)                      # the development venv of the FEAB folder
    assert set(d) == {"gmsh", "solver", "ccx", "mystran"}, d
    assert d["gmsh"] == "ok" and d["solver"] in ("rslab", "scipy (rslab not installed)")


def test_uninstall_removes_only_what_the_installation_made(tmp_path, monkeypatch):
    monkeypatch.setenv("APPDATA", str(tmp_path / "appdata"))
    (tmp_path / ".venv" / "Scripts").mkdir(parents=True)
    inst.write_launchers(tmp_path, posix=False)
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
    desk = tmp_path / "desktop"
    desk.mkdir()
    monkeypatch.setattr(inst, "desktop_dir", lambda: desk)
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
    assert inst._points_to(desk / "FEAB.lnk", here) # the desktop shortcut starts the window of `here`
    inst.uninstall(other)
    assert inst.start_menu().is_dir() and (desk / "FEAB.lnk").is_file()   # the shortcuts of `here` stay
    inst.uninstall(here)
    assert not inst.start_menu().exists() and not (desk / "FEAB.lnk").exists() and desk.is_dir()


def _build_exe():
    sys.path.insert(0, str(ROOT / "installer"))
    try:
        xspec = importlib.util.spec_from_file_location("feab_build_exe", ROOT / "installer" / "build_exe.py")
        mod = importlib.util.module_from_spec(xspec)
        xspec.loader.exec_module(mod)
    finally:
        sys.path.pop(0)
    return mod


def test_setup_exe_trim_launchers_and_versions(tmp_path):
    bx = _build_exe()
    assert bx.numeric_version("0.1.0.dev0") == "0.1.0.0" and bx.numeric_version("2.3") == "2.3.0.0"
    names = {r.split(">")[0].split("=")[0] for r in bx.requirements()}
    assert {"numpy", "gmsh", "rslab", "vtk", "PySide6-Essentials", "mcp"} <= names
    py = tmp_path / "python"
    keep = ("python.exe", "pythonw.exe", "Lib/site-packages/vtkmodules/vtkRenderingCore.pyd", "Lib/gmsh-4.15.dll",
            "Lib/os.py", "share/doc/gmsh/LICENSE.txt", "share/doc/gmsh/CREDITS.txt")     # the licence of Gmsh (GPL) stays
    drop = ("Scripts/pip.exe", "libs/python311.lib", "Lib/site-packages/pip/__init__.py", "Lib/test/test_os.py",
            "Lib/site-packages/vtkmodules/vtkWebCore.pyd", "Lib/gmsh.dll.lib", "Include/Python.h", "Lib/tkinter/__init__.py",
            "share/doc/gmsh/tutorials/t1.geo", "share/man/man1/gmsh.1")
    for rel in keep + drop:
        (py / rel).parent.mkdir(parents=True, exist_ok=True)
        (py / rel).write_bytes(b"x")
    n, _ = bx.trim(py)
    assert n == len(drop)
    assert all((py / r).is_file() for r in keep) and not any((py / r).exists() for r in drop)
    assert not (py / "Scripts").exists() and not (py / "Lib" / "test").exists()
    bx.write_launchers(tmp_path)
    ui = (tmp_path / "FEAB.bat").read_bytes().decode("ascii")
    assert 'python\\pythonw.exe" -I -m feab.ui' in ui and '%~dp0"\r\n' in ui
    assert '%~dp0"\r\n' not in (tmp_path / "FEAB CLI.bat").read_bytes().decode("ascii")   # keeps the caller's folder
    iss = (ROOT / "installer" / "FEAB.iss").read_text(encoding="utf-8")
    assert "PrivilegesRequired=lowest" in iss and "-I -m feab.ui" in iss
    task = next(ln for ln in iss.splitlines() if ln.startswith('Name: "desktopicon"'))
    assert "unchecked" not in task                            # the desktop shortcut is made unless the user unticks it
    ccx_task = next(ln for ln in iss.splitlines() if ln.startswith('Name: "calculix"'))
    assert "unchecked" in ccx_task and "--calculix-only" in iss
    # the shortcuts that start the window carry the AppUserModelID of the window (feab.ui.theme.APP_ID): the taskbar shows
    # the FEAB icon of the shortcut, not the generic icon of pythonw.exe
    import re
    app_id = re.search(r'^APP_ID = "([^"]+)"', (ROOT / "feab" / "ui" / "theme.py").read_text(encoding="utf-8"), re.M).group(1)
    starts = [ln for ln in iss.splitlines() if ln.startswith("Name:") and "-m feab.ui" in ln]
    assert len(starts) == 2 and all(f'AppUserModelID: "{app_id}"' in ln for ln in starts)


def test_optional_calculix_download_and_sha256(tmp_path):
    assert inst.plan(tmp_path, [], [], False, posix=False, calculix=True)["calculix"] == {
        "url": inst.CCX_URL,
        "dest": str(tmp_path / inst.CCX_DEST),
    }
    assert inst.plan(tmp_path, [], [], False, posix=True, calculix=True)["calculix"] is None

    import hashlib, zipfile
    zpath = tmp_path / "ccx.zip"
    payload = b"dummy-ccx-binary"
    with zipfile.ZipFile(zpath, "w") as z:
        z.writestr(inst.CCX_ZIP_MEMBER, payload)
    sha = hashlib.sha256(zpath.read_bytes()).hexdigest()
    target = tmp_path / "app"
    out = inst.install_calculix(target, url=zpath.as_uri(), expected_sha256=sha)
    assert out == target / inst.CCX_DEST and out.read_bytes() == payload

    with pytest.raises(RuntimeError, match="SHA-256"):
        inst.install_calculix(tmp_path / "bad", url=zpath.as_uri(), expected_sha256="0" * 64)



def test_linux_setup_header_and_modes(tmp_path):
    """The .run file: the fields of the script are filled in, LINES is the line of the archive, glibc from the wheel tags."""
    import re
    sys.path.insert(0, str(ROOT / "installer"))
    try:
        import build_linux as bl
    finally:
        sys.path.pop(0)
    raw = (ROOT / "installer" / "linux_setup.sh").read_text(encoding="utf-8")
    head = bl.header(raw, {"VERSION": "1", "COMMIT": "abc", "GLIBC": "2.28", "SIZE_MB": "9", "SHA256": "0" * 64}).decode("utf-8")
    assert head.startswith("#!") and "\r" not in head and not re.search("@[A-Z0-9_]+@", head)
    line = int(re.search(r"tail -n .(\d+)", head).group(1))
    assert (head + "ARCHIVE").split("\n", line - 1)[-1] == "ARCHIVE"
    for i, tags in enumerate(("manylinux_2_17_x86_64", "manylinux_2_34_x86_64.manylinux_2_28_x86_64", "any")):
        (tmp_path / f"w{i}.dist-info").mkdir()
        (tmp_path / f"w{i}.dist-info" / "WHEEL").write_text(f"Tag: cp311-cp311-{tags}")
    assert bl.glibc_of(tmp_path) == "2.28"
    elf = bytes([127]) + b"ELF"
    for name, data, mode in (("feab-ui", b"#!sh", True), ("libx.so", elf, True), ("a.py", b"#!python", False), ("b", b"", False)):
        (tmp_path / name).write_bytes(data)
        assert bl.executable(tmp_path / name) == mode
    assert f"{bl.LIB}/test/*" in bl.TRIM and bl.PYTHON_VERSION == bl.bx.PYTHON_VERSION
    py = tmp_path / "python"                         # the Linux trim keeps the licence of Gmsh (GPL) too
    keep = ("share/doc/gmsh/LICENSE.txt", "share/doc/gmsh/CREDITS.txt", f"{bl.LIB}/os.py", "lib/libgmsh.so.4.15")
    drop = ("share/doc/gmsh/tutorials/t1.geo", "share/man/man1/gmsh.1", "include/python3.11/Python.h", f"{bl.LIB}/test/x.py")
    for rel in keep + drop:
        (py / rel).parent.mkdir(parents=True, exist_ok=True)
        (py / rel).write_bytes(b"x")
    bl.bx.trim(py, bl.TRIM, bl.TRIM_DIRS)
    assert all((py / r).is_file() for r in keep) and not any((py / r).exists() for r in drop)


def test_linux_setup_names_one_folder_the_physical_one():
    """linux_setup.sh: the test of the folder, the deletes, the unpacking and the menu entry name the folder that the
    kernel resolves (a target through a symbolic link and .. must not let the test see one folder and the deletes empty
    another); an update adds its files to the list of the earlier ones."""
    t = (ROOT / "installer" / "linux_setup.sh").read_text(encoding="utf-8")
    un, rest = t.split('if [ "$ACTION" = uninstall ]; then', 1)[1].split("\nfi\n", 1)
    assert (un.index('[ ! -f "$TARGET/$MARK" ]') < un.index('cd -P "$TARGET"') < un.index('TARGET="$(pwd -P)"')
            < un.index("rm -rf") < un.index('Exec=\\"$TARGET/feab-ui'))
    norm = 'TARGET="$(cd -P "$TARGET" && pwd -P)"'
    made = rest.index('mkdir -p "$TARGET"')
    assert (rest.index(norm) < rest.index("is not empty and holds no FEAB") < made < rest.index(norm, made)
            < rest.index('rm -rf "${TARGET:?}') < rest.index("make_desktop_entry"))
    assert 'cat "$TARGET/$MARK"' in rest and 'cd "$TARGET"' not in un
    assert 'sort -u > "$TARGET/$MARK.new" && mv -f "$TARGET/$MARK.new" "$TARGET/$MARK"' in rest
    # the menu entry: by the path as given (an older setup wrote it) for a folder deleted by hand and after the deletes;
    # by the physical path of a deleted folder
    assert un.count('Exec=\\"$GIVEN/feab-ui\\"') == 2 and un.count('Exec=\\"$PHYS/feab-ui\\"') == 1


def _linux_run(folder: Path, files: dict[str, str]) -> Path:
    """A .run of linux_setup.sh with a small archive: the given files (feab-cli and python/bin/python3 that exit 0)."""
    import hashlib
    import io
    import tarfile
    sys.path.insert(0, str(ROOT / "installer"))
    try:
        import build_linux as bl
    finally:
        sys.path.pop(0)
    files = {"feab-cli": "#!/bin/sh\nexit 0\n", "python/bin/python3": "#!/bin/sh\nexit 0\n", **files}
    buf = io.BytesIO()
    folders = sorted({"/".join(n.split("/")[:i]) for n in files for i in range(1, n.count("/") + 1)})
    with tarfile.open(fileobj=buf, mode="w:xz") as tar:
        for name in folders:                             # as pack() of build_linux.py: the folders too
            info = tarfile.TarInfo(name)
            info.type, info.mode = tarfile.DIRTYPE, 0o755
            tar.addfile(info)
        for name, text in sorted(files.items()):
            data = text.encode()
            info = tarfile.TarInfo(name)
            info.size, info.mode = len(data), 0o755 if text.startswith("#!") else 0o644
            tar.addfile(info, io.BytesIO(data))
    archive = buf.getvalue()
    run = folder / f"setup{len(list(folder.glob('setup*.run')))}.run"
    run.write_bytes(bl.header((ROOT / "installer" / "linux_setup.sh").read_text(encoding="utf-8"),
                              {"VERSION": "1", "COMMIT": "abc", "GLIBC": "2.17", "SIZE_MB": "1",
                               "SHA256": hashlib.sha256(archive).hexdigest()}) + archive)
    return run


@pytest.mark.skipif(not sys.platform.startswith("linux") or platform.machine() != "x86_64"
                    or platform.libc_ver()[0] != "glibc"
                    or not all(map(shutil.which, ("sh", "xz", "tar", "sha256sum", "tail", "awk"))),
                    reason="the setup of Linux runs on Linux x86-64 with glibc")
def test_linux_setup_through_a_link_installs_updates_and_removes_only_its_folder(tmp_path):
    import os
    tmp = tmp_path.resolve()
    (tmp / "real" / "sub").mkdir(parents=True)
    (tmp / "home").mkdir()
    (tmp / "home" / "link").symlink_to(tmp / "real" / "sub")
    mine = tmp / "home" / "FEAB"                          # a folder of the user that the text of home/link/../FEAB names
    (mine / "python").mkdir(parents=True)
    (mine / "python" / "mine.txt").write_text("mine")
    data = tmp / "data"
    env = {**os.environ, "XDG_DATA_HOME": str(data), "PWD": str(tmp / "home" / "link")}

    def setup(run, *args, cwd=tmp / "home" / "link"):
        return subprocess.run(["sh", str(run), *args], cwd=cwd, env=env, capture_output=True, text=True)

    # the installation: into real/FEAB, which home/link/../FEAB is, not into home/FEAB
    r = setup(_linux_run(tmp, {"examples/a.json": "{}"}), "--target", "../FEAB", "--no-menu")
    assert r.returncode == 0, r.stdout + r.stderr
    fe = tmp / "real" / "FEAB"
    assert (fe / "examples" / "a.json").is_file() and (fe / "feab-cli").is_file()
    assert (mine / "python" / "mine.txt").is_file() and not (mine / "examples").exists()
    # an update that no longer ships a.json: the list keeps it, so the removal takes it
    r = setup(_linux_run(tmp, {"examples/b.json": "{}"}), "--target", f"{fe}/./", "--no-menu")
    assert r.returncode == 0, r.stdout + r.stderr
    listed = (fe / ".feab-install").read_text().split()
    assert "examples/a.json" in listed and "examples/b.json" in listed
    (fe / "notes.txt").write_text("mine")
    (data / "applications").mkdir(parents=True)
    desktop = data / "applications" / "feab.desktop"
    desktop.write_text(f'[Desktop Entry]\nExec="{fe}/feab-ui" %f\n')
    # the removal through the link: real/FEAB, its menu entry; home/FEAB and the user's file stay
    r = setup(tmp / "setup0.run", "--uninstall", "--target", "../FEAB")
    assert r.returncode == 0, r.stdout + r.stderr
    assert not (fe / "examples").exists() and not (fe / "python").exists() and not (fe / "feab-cli").exists()
    assert (fe / "notes.txt").is_file() and (mine / "python" / "mine.txt").is_file() and not desktop.exists()
    # a menu entry of an older setup, with the path as given
    (fe / "notes.txt").unlink()
    r = setup(_linux_run(tmp, {"examples/c.json": "{}"}), "--target", "../FEAB", "--no-menu")
    assert r.returncode == 0, r.stdout + r.stderr
    desktop.write_text(f'[Desktop Entry]\nExec="{tmp}/home/link/../FEAB/feab-ui" %f\n')
    r = setup(tmp / "setup0.run", "--uninstall", "--target", f"{tmp}/home/link/../FEAB")
    assert r.returncode == 0 and not desktop.exists() and not fe.exists(), r.stdout + r.stderr
    # a folder deleted by hand: --uninstall removes its menu entry, also through a link (the entry: the physical path)
    desktop.write_text(f'[Desktop Entry]\nExec="{tmp}/gone/feab-ui" %f\n')
    r = setup(tmp / "setup0.run", "--uninstall", "--target", f"{tmp}/gone//", cwd=tmp)
    assert r.returncode == 0 and not desktop.exists(), r.stdout + r.stderr
    desktop.write_text(f'[Desktop Entry]\nExec="{fe}/feab-ui" %f\n')
    r = setup(tmp / "setup0.run", "--uninstall", "--target", f"{tmp}/home/link/../FEAB")
    assert r.returncode == 0 and not desktop.exists(), r.stdout + r.stderr
    # a folder of the user that is not FEAB's: refused
    r = setup(tmp / "setup0.run", "--target", str(mine), "--no-menu")
    assert r.returncode == 1 and "holds no FEAB" in r.stderr and (mine / "python" / "mine.txt").is_file()
