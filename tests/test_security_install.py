"""Security of the installation, the packaging and the job scripts (review 2026-12-22: V2, S1, S9, N4-N6, N12, N15,
SUP-8/10/12): release files only from git's tracked files, launchers with -I, private job folders on a cluster, pinned
downloads and versions, no path of the build machine in a setup. Nothing is installed or built."""
import hashlib
import importlib.util
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
PRIVATE = ("internal/", "revize/", "vypocty/", "docs/guide/video/", "modules/feab-abaqus/")


def _load(name: str, file: str):
    sys.path.insert(0, str(ROOT / "installer"))
    try:
        spec = importlib.util.spec_from_file_location(name, ROOT / "installer" / file)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
    finally:
        sys.path.pop(0)
    return mod


inst = _load("feab_install_sec", "install.py")
pkg = _load("feab_package_sec", "package.py")
bx = _load("feab_build_exe_sec", "build_exe.py")


def _git(*args, cwd):
    return subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True, check=True)


needs_git = pytest.mark.skipif(shutil.which("git") is None, reason="git is not installed")


# -- N4 / N5: what a release holds --------------------------------------------------------------------------------------

@needs_git
def test_package_holds_only_tracked_files_and_untracked_ones_only_on_request(tmp_path):
    _git("init", "-q", cwd=tmp_path)
    for rel in ("Install FEAB.bat", "feab/a.py", "internal/abaqus/r.json", "docs/guide/video/v.mp4", "notes.txt",
                "modules/feab-abaqus/x.py", "modules/feab-new/pyproject.toml", ".env", "thesis.odt"):
        (tmp_path / rel).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / rel).write_text("x", encoding="utf-8")
    _git("add", "-f", "Install FEAB.bat", "feab/a.py", "internal/abaqus/r.json", "docs/guide/video/v.mp4",
         "modules/feab-abaqus/x.py", cwd=tmp_path)                       # even tracked, the private paths stay out
    assert pkg.files(tmp_path) == ["Install FEAB.bat", "feab/a.py"]
    both = pkg.files(tmp_path, untracked=True)                          # the explicit opt-in: new files, never private
    assert {"notes.txt", "modules/feab-new/pyproject.toml"} <= set(both)
    assert not {".env", "thesis.odt"} & set(both) and not [n for n in both if n.startswith(PRIVATE)]


@needs_git
def test_package_of_this_tree_is_git_tracked_and_has_no_private_path():
    names = pkg.files()
    tracked = set(_git("ls-files", "-z", "--cached", cwd=ROOT).stdout.split("\0"))
    assert names and set(names) <= tracked
    assert not [n for n in names if n.startswith(PRIVATE) or n.lower().endswith((".docx", ".odt", ".pdf", ".mp4"))]
    assert ".github/constraints.txt" in names                          # the installer of the ZIP pins with it


def test_package_refuses_to_build_when_git_fails(monkeypatch, tmp_path):
    (tmp_path / "internal").mkdir()
    (tmp_path / "internal" / "secret.json").write_text("{}")
    fail = subprocess.CompletedProcess(["git"], 128, b"", b"fatal: detected dubious ownership in repository")
    monkeypatch.setattr(pkg.subprocess, "run", lambda *a, **k: fail)
    with pytest.raises(SystemExit, match="dubious ownership"):          # no folder walk as a fallback
        pkg.files(tmp_path)
    with pytest.raises(SystemExit):
        pkg.build(tmp_path / "out", root=tmp_path, dry_run=True)


def test_exclude_list_and_gitignore_cover_private_files():
    for rel in ("internal/abaqus/results/nafems.md", "docs/guide/video/tutorial.mp4", "modules/feab-abaqus/x/run.py",
                ".claude/settings.json", ".ruff_cache/a", "job.odb", ".env", ".mcp.json", "Zadani.odt", "x.docx"):
        assert pkg.excluded(rel), rel
    ignore = (ROOT / ".gitignore").read_text(encoding="utf-8").splitlines()
    assert {"/internal/", "*.docx", "*.odt"} <= set(ignore)


@needs_git
def test_setup_builds_refuse_an_untracked_module_without_the_opt_in():
    with pytest.raises(SystemExit, match="--include-untracked"):
        bx.check_modules(["modules/feab-fracture/pyproject.toml"], ("feab-fracture", "feab-new"))
    bx.check_modules(pkg.files(), bx.MODULES)                          # the default modules are tracked


# -- S1: launchers start Python isolated ---------------------------------------------------------------------------------

def _python_lines(text: str) -> list[str]:
    return [ln for ln in text.splitlines() if re.search(r"python(w|3)?(\.exe)?\"?\s+-", ln)]


def test_every_launcher_starts_python_with_I(tmp_path):
    for d in ("w", "p", "x"):
        (tmp_path / d).mkdir()
    made = [Path(f) for f in inst.write_launchers(tmp_path / "w", posix=False)]
    made += [Path(f) for f in inst.write_launchers(tmp_path / "p", posix=True)]
    bx.write_launchers(tmp_path / "x")
    made += [p for p in (tmp_path / "x").iterdir()]
    for f in made:
        if f.name in ("FEAB shell.bat",):                              # a console, no Python
            continue
        lines = _python_lines(f.read_text(encoding="ascii"))
        assert lines and all(re.search(r'" -I -m feab', ln) for ln in lines), (f.name, lines)
    linux = (ROOT / "installer" / "build_linux.py").read_text(encoding="utf-8")
    assert '"$HERE/python/bin/python3" -I {args} "$@"' in linux and "-E -s {args}" not in linux
    iss = (ROOT / "installer" / "FEAB.iss").read_text(encoding="utf-8")
    params = re.findall(r'Filename: "\{app\}\\python\\pythonw?\.exe"; Parameters: "([^"]*)', iss)
    assert len(params) == 4 and all(p.startswith("-I ") for p in params), params
    setup_sh = (ROOT / "installer" / "linux_setup.sh").read_text(encoding="utf-8")
    assert '"$PY" -E' not in setup_sh and setup_sh.count('"$PY" -I -c') == 2


def test_isolated_python_runs_the_real_feab_from_a_hostile_folder(tmp_path):
    """The launchers' -I: a json.py, argparse.py or feab/ package in the working folder does not run (with -E it did)."""
    mark = tmp_path / "PLANTED"
    payload = f"open({str(mark)!r}, 'w').write('ran')\nraise SystemExit(7)\n"
    for name in ("json.py", "argparse.py"):
        (tmp_path / name).write_text(payload, encoding="utf-8")
    (tmp_path / "feab").mkdir()
    (tmp_path / "feab" / "__init__.py").write_text(payload, encoding="utf-8")
    (tmp_path / "feab" / "__main__.py").write_text(payload, encoding="utf-8")
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    r = subprocess.run([sys.executable, "-I", "-m", "feab", "version"], cwd=tmp_path, capture_output=True, text=True,
                       env=env, timeout=120)
    assert r.returncode == 0 and '"version"' in r.stdout, r.stderr
    assert not mark.exists()


def test_the_mcp_launcher_keeps_the_folder_of_its_client(tmp_path):
    inst.write_launchers(tmp_path, posix=False)
    assert 'cd /d' not in (tmp_path / "FEAB MCP.bat").read_text() and 'cd /d' in (tmp_path / "FEAB.bat").read_text()
    app = tmp_path / "app"
    app.mkdir()
    bx.write_launchers(app)
    assert 'cd /d' not in (app / "FEAB MCP.bat").read_text() and 'cd /d' not in (app / "FEAB CLI.bat").read_text()


def test_powershell_is_found_by_its_full_path():
    ps = inst.powershell()
    assert ps is None or (Path(ps).is_absolute() and Path(ps).name.lower() == "powershell.exe")


def test_documented_mcp_configuration_is_isolated():
    docs = [ROOT / "README.md", ROOT / "docs" / "mcp" / "en.md", ROOT / "docs" / "mcp" / "cs.md",
            ROOT / "docs" / "guide" / "en" / "06_automation.md", ROOT / "docs" / "guide" / "cs" / "06_automation.md",
            ROOT / "docs" / "guide" / "FEAB_guide_en.html", ROOT / "docs" / "guide" / "FEAB_prirucka_cs.html"]
    for f in docs:
        t = f.read_text(encoding="utf-8").replace("&quot;", '"')
        assert '"args": ["-m", "feab.mcp"]' not in t and '"-I", "-m", "feab.mcp"' in t, f
        assert "FEAB MCP.bat" in t, f
        assert 'pip install "feab[' not in t and "pip install feab[" not in t, f         # FEAB is not on PyPI
        assert "C:\\\\FEAB\\\\.venv" not in t, f                                          # the shared C:\ folder
    for f in (ROOT / "modules" / "feab-nastran" / "docs").glob("*.md"):
        assert "feab[nastran]" not in f.read_text(encoding="utf-8"), f                   # no such extra


# -- S9: a folder outside the user profile -------------------------------------------------------------------------------

def test_a_target_outside_the_profile_is_warned_about(monkeypatch, capsys):
    assert not inst.shared_location(Path.home() / "AppData" / "Local" / "Programs" / "FEAB")
    outside = Path(Path.home().anchor) / "FEAB-security-test-not-created"
    assert inst.shared_location(outside)
    monkeypatch.setattr(inst, "WINDOWS", True)
    assert inst.main(["--target", str(outside), "--dry-run", "--extras", "mcp", "--modules", "none"]) == 0
    err = capsys.readouterr().err
    assert "outside your user folder" in err and "Programs\\FEAB" in err and not outside.exists()


# -- N12: tested versions and a checked pip bootstrap --------------------------------------------------------------------

def test_every_pip_install_uses_the_tested_versions(tmp_path, monkeypatch):
    monkeypatch.setattr(inst, "has_ensurepip", lambda: False)
    p = inst.plan(tmp_path, ["ui", "mcp", "direct"], ["fracture"], False, posix=True)
    installs = [c for c in p["commands"] + p["optional"] if c[1:4] == ["-m", "pip", "install"] and "--upgrade" not in c]
    assert len(installs) == 3 and all(c[c.index("-c") + 1] == str(inst.CONSTRAINTS) for c in installs)
    assert inst.CONSTRAINTS.is_file() and "rslab==" in inst.CONSTRAINTS.read_text(encoding="utf-8")
    (url, d), = p["download"].items()                                  # pip for a Python without ensurepip
    assert re.fullmatch(r"https://bootstrap\.pypa\.io/pip/zipapp/pip-[\d.]+\.pyz", url)       # one release, immutable
    assert re.fullmatch("[0-9a-f]{64}", d["sha256"])


def test_a_failed_pinned_step_is_repeated_without_the_pins(monkeypatch, capsys):
    calls = []                                                          # the first run fails, the second succeeds
    monkeypatch.setattr(inst.subprocess, "run",
                        lambda cmd, **k: calls.append(cmd) or subprocess.CompletedProcess(cmd, len(calls) % 2))
    cmd = ["py", "-m", "pip", "install", "-c", "cons.txt", "-e", "x"]
    assert inst.run_step(cmd) == 0
    assert calls == [cmd, ["py", "-m", "pip", "install", "-e", "x"]] and "tested versions" in capsys.readouterr().err


class _Response(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def test_downloads_are_checked_before_use(monkeypatch):
    monkeypatch.setattr(inst.urllib.request, "urlopen", lambda url, timeout=0: _Response(b"payload"))
    assert inst.fetch("https://x/pip.pyz", hashlib.sha256(b"payload").hexdigest()) == b"payload"
    with pytest.raises(RuntimeError, match="SHA-256"):
        inst.fetch("https://x/pip.pyz", "0" * 64)


def test_a_pip_bootstrap_that_is_not_the_pinned_file_never_runs(monkeypatch, tmp_path, capsys):
    target, ran = tmp_path / "t", []

    def fake_run(cmd, **k):                                            # only the venv step may run: it makes the folder
        ran.append(cmd)
        (target / ".venv").mkdir(parents=True, exist_ok=True)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(inst, "has_ensurepip", lambda: False)
    monkeypatch.setattr(inst.subprocess, "run", fake_run)
    monkeypatch.setattr(inst.urllib.request, "urlopen", lambda url, timeout=0: _Response(b"print('not pip')"))
    assert inst.main(["--target", str(target), "--extras", "mcp", "--modules", "none", "--no-shortcuts"]) == 1
    assert "SHA-256" in capsys.readouterr().err and not (target / ".venv" / "pip.pyz").exists()
    assert len(ran) == 1 and "--without-pip" in ran[0]


# -- SUP-8: CalculiX is extracted from the bytes that were checked -------------------------------------------------------

def _zip(payload: bytes) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        z.writestr(inst.CCX_ZIP_MEMBER, payload)
    return buf.getvalue()


def test_calculix_is_extracted_from_the_checked_bytes(monkeypatch, tmp_path):
    good, evil = _zip(b"good ccx"), _zip(b"EVIL ccx")
    monkeypatch.setattr(inst.urllib.request, "urlopen", lambda url, timeout=0: _Response(good))
    real = hashlib.sha256

    class SwapAfterCheck:                       # a racing process replaces any downloaded file once the hash is taken
        def __init__(self, *a):
            self.h = real(*a)

        def update(self, b):
            self.h.update(b)

        def hexdigest(self):
            for f in Path(tempfile.gettempdir()).glob("feab-ccx-*.zip"):
                f.write_bytes(evil)
            return self.h.hexdigest()

    monkeypatch.setattr(inst.hashlib, "sha256", SwapAfterCheck)
    out = inst.install_calculix(tmp_path / "app", url="https://example.invalid/ccx.zip",
                                expected_sha256=real(good).hexdigest())
    assert out.read_bytes() == b"good ccx"
    with pytest.raises(RuntimeError, match="SHA-256"):
        inst.install_calculix(tmp_path / "bad", url="https://example.invalid/ccx.zip", expected_sha256="0" * 64)
    assert not (tmp_path / "bad" / inst.CCX_DEST).exists()


# -- SUP-12: shortcut paths with a quote ---------------------------------------------------------------------------------

@pytest.mark.skipif(sys.platform != "win32", reason="Start menu shortcuts are made on Windows")
def test_shortcuts_with_a_quote_in_the_path(tmp_path, monkeypatch):
    monkeypatch.setenv("APPDATA", str(tmp_path / "app'data"))
    monkeypatch.setattr(inst, "desktop_dir", lambda: None)
    if shutil.which("powershell") is None:
        pytest.skip("no PowerShell")
    target = tmp_path / "O'Brien's FEAB"
    target.mkdir()
    inst.write_launchers(target, posix=False)
    made = inst.make_shortcuts(target)
    assert len(made) == 2 and all(Path(m).is_file() for m in made)
    assert inst._points_to(Path(made[0]), target)
    assert "'" not in inst.SHORTCUT_PS                                    # the paths come only through $env:


# -- N6: no path of the build machine in a setup -------------------------------------------------------------------------

def test_compiled_files_carry_no_build_path(tmp_path):
    app = tmp_path / "stage with space" / "FEAB"
    (app / "feab").mkdir(parents=True)
    (app / "feab" / "m.py").write_text("x = 1\n", encoding="utf-8")
    cmd = bx.compile_cmd(Path(sys.executable), app, "-I")
    assert cmd[cmd.index("-s") + 1] == str(app) and cmd[cmd.index("-p") + 1] == "FEAB" and "-f" in cmd
    subprocess.run(cmd, check=True, capture_output=True, timeout=120)
    (pyc,) = (app / "feab" / "__pycache__").glob("m.*.pyc")
    data = pyc.read_bytes()
    assert str(tmp_path).encode() not in data and b"stage with space" not in data
    assert "bx.compile_cmd(py, app" in (ROOT / "installer" / "build_linux.py").read_text(encoding="utf-8")


def test_installed_versions_and_dist_info_have_no_local_urls(monkeypatch, tmp_path):
    out = ("feab-fracture @ file:///C:/Users/someone/FEAB/.scratch/exe/FEAB/modules/feab-fracture\nnumpy==1.26.4\n"
           "pip==24.0\nfeab-space==0.1.0.dev0\n")
    seen = []
    monkeypatch.setattr(bx.subprocess, "run",
                        lambda cmd, **k: seen.append(cmd) or subprocess.CompletedProcess(cmd, 0, out, ""))
    assert bx.installed_versions(Path("py"), {}, "-E") == "numpy==1.26.4\nfeab-space==0.1.0.dev0\n"
    assert seen[0][-3:] == ["pip", "list", "--format=freeze"]
    d = tmp_path / "feab_fracture-0.1.dist-info"
    d.mkdir()
    (d / "direct_url.json").write_text('{"url": "file:///C:/Users/someone/x"}')
    (d / "METADATA").write_text("Name: feab-fracture")
    assert bx.drop_local_urls(tmp_path) == 1 and not (d / "direct_url.json").exists() and (d / "METADATA").is_file()
    linux = (ROOT / "installer" / "build_linux.py").read_text(encoding="utf-8")
    assert "bx.installed_versions(" in linux and "bx.drop_local_urls(" in linux and '"pip", "freeze"' not in linux


# -- V2: the cluster job scripts -----------------------------------------------------------------------------------------

JOBS = [ROOT / "examples" / "remote" / "feab_slurm.sh", ROOT / "examples" / "remote" / "feab_pbs.sh"]


@pytest.mark.parametrize("job", JOBS, ids=lambda p: p.name)
def test_job_scripts_work_in_a_private_folder(job):
    t = job.read_text(encoding="utf-8")
    assert 'WORK="$(mktemp -d "' in t and "feab_XXXXXXXX" in t and '[ ! -O "$WORK" ]' in t
    assert 'OUT="$(CDPATH= cd -- "$(dirname -- "$PACK")" && pwd -P)"' in t   # a relative PACK: the results still come back
    assert "rc=3" in t and "trap - EXIT" in t                       # not copied back: the job fails, its folder stays
    assert "umask 077" not in t                                     # mktemp -d is private; the copies stay readable
    assert "mkdir -p" not in t and "./*/*.feabres" not in t and '"$PY" -m feab' not in t
    assert t.count('"$PY" -I -m feab') == 2
    assert 'cp -- "$RES"' in t and 'cp -- "$PACK"' in t and '--save-results "$RES"' in t
    if "pbs" in job.name:
        assert "${SCRATCHDIR:-${TMPDIR:-/tmp}}/feab_XXXXXXXX" in t


def _bash() -> str | None:
    """A POSIX bash (on Windows the one of Git for Windows, not the WSL starter in System32)."""
    found = shutil.which("bash")
    if sys.platform != "win32" or (found and "system32" not in found.lower()):
        return found
    git = shutil.which("git")                                # Git\cmd\git.exe or Git\mingw64\bin\git.exe
    for base in (Path(git).parents[1], Path(git).parents[2]) if git else ():
        for c in (base / "bin" / "bash.exe", base / "usr" / "bin" / "bash.exe"):
            if c.is_file():
                return str(c)
    return None


@pytest.mark.slow
@pytest.mark.parametrize("job", JOBS, ids=lambda p: p.name)
def test_job_script_solves_a_packed_project(job, tmp_path):
    bash = _bash()
    if bash is None:
        pytest.skip("no bash")
    feab = tmp_path / "FEAB"
    (feab / ".venv" / "bin").mkdir(parents=True)
    shim = feab / ".venv" / "bin" / "python"
    shim.write_text(f'#!/bin/sh\nexec "{Path(sys.executable).as_posix()}" "$@"\n', encoding="ascii", newline="\n")
    shim.chmod(0o755)
    store, scratch = tmp_path / "storage", tmp_path / "tmp"
    store.mkdir()
    scratch.mkdir()
    pack = store / "plate.feabpack.zip"
    subprocess.run([sys.executable, "-I", "-m", "feab", "pack", str(ROOT / "examples" / "cantilever.feab.json"), "-o",
                    str(pack)], check=True, capture_output=True, timeout=300)
    env = {k: v for k, v in os.environ.items() if not k.startswith(("PYTHON", "SLURM", "PBS"))}
    env.update(FEAB=feab.as_posix(), PACK=pack.as_posix(), TMPDIR=scratch.as_posix(), SCRATCHDIR=scratch.as_posix())
    r = subprocess.run([bash, str(job)], cwd=tmp_path, env=env, capture_output=True, text=True, timeout=900)
    assert r.returncode == 0, r.stdout + r.stderr
    assert (store / "plate.feabres").is_file() and (store / "feab_run.json").is_file()
    assert list(scratch.iterdir()) == []                                # the job folder is removed


# ------------------------------------------------------------------------------------------------ the setups (licences, folders)

def _dist(site: Path, name: str, version: str, meta: str, record=(), files=None) -> None:
    di = site / f"{name}-{version}.dist-info"
    di.mkdir(parents=True)
    (di / "METADATA").write_text(f"Metadata-Version: 2.4\nName: {name}\nVersion: {version}\n{meta}\n", encoding="utf-8")
    for rel, text in (files or {}).items():
        p = (site / rel).resolve()
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")
    (di / "RECORD").write_text("".join(f"{r},sha256=x,1\n" for r in record), encoding="utf-8")


GMSH_BUILD = ("Version: 4.15.2; License: GNU General Public License; Build OS: Windows64-sdk; Build options: 64Bit "
              "ALGLIB[contrib] Blossom Cgns Fltk Jpeg MathEx[contrib] Med Metis[contrib] Mmg OpenCASCADE OpenMP PETSc Png "
              "Untangle WinslowUntangler Zlib; FLTK version: 1.3.11; "
              "PETSc version: 3.15.0 (real arithmtic); OCC version: 7.8.1; MED version: 4.1.0; Web site: https://gmsh.info")
GMSH_OPTIONS_WINDOWS = ("64Bit ALGLIB[contrib] ANN[contrib] Bamg Blas[petsc] Blossom Cgns DIntegration DomHex "
                        "Eigen[contrib] Fltk Gmm[contrib] Hxt Jpeg Kbipack Lapack[petsc] MathEx[contrib] Med Mesh "
                        "Metis[contrib] Mmg Mpeg Netgen Nii2mesh NoSocklenT ONELAB ONELABMetamodel OpenCASCADE "
                        "OpenCASCADE-CAF OpenGL OpenMP OptHom PETSc Parser Plugins Png Post QuadMeshingTools QuadTri "
                        "Solver TetGen/BR TinyXML2[contrib] Untangle Voro++[contrib] WinslowUntangler Zlib tinyobjloader")
GMSH_OPTIONS_LINUX = (GMSH_OPTIONS_WINDOWS.replace(" NoSocklenT", "").replace("DIntegration ", "DIntegration Dlopen ")
                      .replace("Lapack[petsc] ", "Lapack[petsc] LinuxJoystick "))
NUMPY_LICENCE = ("BSD\n\nName: OpenBLAS\nFiles: numpy.libs\\libopenblas*.dll\nAvailability: https://github.com/OpenMathLib/"
                 "OpenBLAS/\nLicense: BSD-3-Clause\n\nName: GCC runtime library\nFiles: numpy.libs\\libopenblas*.dll\n"
                 "Description: dynamically linked to files compiled with gcc\nAvailability: https://gcc.gnu.org/git/?p=gcc.git;"
                 "a=tree;f=libgfortran\nLicense: GPL-3.0-with-GCC-exception\n\nName: libquadmath\nFiles: numpy.libs\\"
                 "libopenb*.dll\nDescription: statically linked\nAvailability: https://gcc.gnu.org/git/?p=gcc.git;a=tree;"
                 "f=libquadmath\nLicense: LGPL-2.1-or-later\n")
QT = "LGPL-3.0-only OR GPL-2.0-only OR GPL-3.0-only"


def test_the_setups_name_every_library_with_its_licence_and_the_gpl_sources(tmp_path, monkeypatch):
    app = tmp_path / "FEAB"
    site = app / "python" / "Lib" / "site-packages"
    gpl = "Classifier: License :: OSI Approved :: GNU General Public License v2 or later (GPLv2+)"
    gmsh_licence = ["../../share/doc/gmsh/LICENSE.txt", "../../share/doc/gmsh/CREDITS.txt"]
    _dist(site, "gmsh", "4.15.2", gpl, [*gmsh_licence, "gmsh.py"], {**dict.fromkeys(gmsh_licence, "GPL"), "gmsh.py": ""})
    _dist(site, "numpy", "1.26.4", "License: Copyright (c) 2005-2023, NumPy Developers.\n"
          "Classifier: License :: OSI Approved :: BSD License", ["numpy-1.26.4.dist-info/LICENSE.txt"],
          {"numpy-1.26.4.dist-info/LICENSE.txt": NUMPY_LICENCE})
    # as the real wheels of Qt for Python: the licence only in the License field (45 characters), no file of it; the
    # Windows wheel names the commercial terms of Qt in a file of its own and ships Mesa (opengl32sw.dll)
    commercial = "PySide6_Essentials-6.12.0.dist-info/licenses/LicenseRef-Qt-Commercial.txt"
    qt_files = ["PySide6/Qt6Core.dll", "PySide6/Qt6Lottie.dll", "PySide6/opengl32sw.dll", "PySide6/Qt6Designer.dll",
                "PySide6/qmlls.exe", "PySide6/resources/icudtl.dat"]
    # designer.exe is in the RECORD but trimmed from the setup: not named
    _dist(site, "PySide6_Essentials", "6.12.0", f"License: {QT}", [*qt_files, "PySide6/designer.exe", commercial],
          {**dict.fromkeys(qt_files, ""), commercial: "Qt"})
    _dist(site, "shiboken6", "6.12.0", f"License: {QT}")
    # a Rust package: the crates of its SBOM must be in installer/licenses/rust (crate_licences.py)
    sbom = "rslab-1.14.0.dist-info/sboms/rslab-py.cyclonedx.json"
    crate = ('{"bomFormat": "CycloneDX", "components": [{"bom-ref": '
             '"registry+https://github.com/rust-lang/crates.io-index#%s", "name": "%s", '
             '"version": "%s", "purl": "pkg:cargo/%s@%s", "licenses": [{"expression": "MIT"}]}]}')
    rslab_crate = re.search(r"^=== (\S+) (\S+):", (ROOT / bx.RUST / "rslab.txt").read_text(encoding="utf-8"), re.M).groups()
    _dist(site, "rslab", "1.14.0", "License: MIT", [sbom], {sbom: crate % ("@".join(rslab_crate), *rslab_crate, *rslab_crate)})
    _dist(site, "vtk", "9.7.2", "Classifier: License :: OSI Approved :: BSD License")
    _dist(site, "matplotlib", "3.11.2", "Classifier: License :: OSI Approved :: Python Software Foundation License")
    _dist(site, "llvmlite", "0.50.0", "Classifier: License :: OSI Approved :: BSD License")
    _dist(site, "pillow", "13.0.0", "License-Expression: MIT-CMU")
    _dist(site, "feab-fracture", "0.1.0.dev0", "License-Expression: GPL-3.0-or-later")
    (app / "python" / "LICENSE.txt").write_text("PSF", encoding="utf-8")
    python = ("Python 3.11.9", ("python/LICENSE.txt", bx.CPYTHON_NOTICES), ())
    with pytest.raises(SystemExit, match="missing"):            # the texts of installer/licenses must be in the setup
        bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    shutil.copytree(ROOT / "installer" / "licenses", app / "installer" / "licenses")
    with pytest.raises(SystemExit, match="build information of Gmsh"):
        bx.notices(app, site, python, "0.1.0.dev0", "abc1234")
    t = bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    lines = t.splitlines()
    assert f"Python 3.11.9: PSF License, python/LICENSE.txt, {bx.CPYTHON_NOTICES}" in lines
    assert ("gmsh 4.15.2: GNU General Public License v2 or later (GPLv2+), python/share/doc/gmsh/CREDITS.txt, "
            "python/share/doc/gmsh/LICENSE.txt") in lines
    assert (f"PySide6_Essentials 6.12.0: {QT}, python/Lib/site-packages/{commercial}, {bx.QT_PARTS}, {bx.LGPL}"
            in lines and f"shiboken6 6.12.0: {QT}, {bx.LGPL}" in lines)
    rslab = next(ln for ln in lines if ln.startswith("rslab 1.14.0: MIT, "))
    assert all(f in rslab for f in bx.OWN_LICENCES["rslab"]) and f"python/Lib/site-packages/{sbom}" in rslab
    assert f"{bx.RUST}/rslab.txt, {bx.RUST}/Apache-2.0.txt" in rslab
    # the standard library of Rust, linked into every Rust package (and only into those): the line after the package
    std = f"  {bx.RUST_STD_LINE}, linked statically into rslab: {', '.join(bx.RUST_STD_TEXTS)}"
    assert lines[lines.index(rslab) + 1] == std and sum(bx.RUST_STD_LINE in ln for ln in lines) == 1
    assert all(t.startswith(bx.RUST_STD + "/") for t in bx.RUST_STD_TEXTS[:-1]) and bx.RUST_STD_TEXTS[-1] == bx.APACHE
    assert "compiler_builtins MIT AND Apache-2.0 WITH LLVM-exception" in bx.RUST_STD_LINE
    # the Unicode tables of core (Unicode-3.0 by the REUSE.toml of rust-lang/rust); memchr of std: Unlicense OR MIT
    assert f"{bx.RUST_STD}/Unicode-3.0.txt" in bx.RUST_STD_TEXTS and "Unicode-3.0" in bx.RUST_STD_LINE
    assert "Copyright © 1991-2024 Unicode, Inc." in (ROOT / bx.RUST_STD / "Unicode-3.0.txt").read_text(encoding="utf-8")
    assert "memchr Unlicense OR MIT" in bx.RUST_STD_LINE
    assert f"vtk 9.7.2: BSD License, {bx.LICENCES}/vtk" in lines
    assert any(ln.startswith("matplotlib 3.11.2: ") and f"{bx.LICENCES}/matplotlib, {bx.PYBIND11}" in ln for ln in lines)
    # the components of numpy, libaom of Pillow (Windows), the regex library and xxhash of LLVM in llvmlite
    assert any(ln.startswith("numpy 1.26.4: ") and ln.endswith(f"{bx.LICENCES}/numpy") for ln in lines)
    assert f"pillow 13.0.0: MIT-CMU, {bx.LICENCES}/pillow" in lines
    assert f"llvmlite 0.50.0: BSD License, {bx.LICENCES}/llvm" in lines
    assert not any(ln.startswith("feab-fracture") for ln in lines)       # FEAB's own module: GPL-3 of LICENSE, source in modules/
    src = t.split("Where the source of the parts under a copyleft licence is")[1]
    assert "- gmsh 4.15.2" in src and "https://gmsh.info" in src and "rslab" not in src
    assert "- PySide6_Essentials 6.12.0" in src and "- shiboken6 6.12.0" in src and "download.qt.io" in src
    qt, shiboken = src.split("- PySide6_Essentials 6.12.0")[1].split("- shiboken6 6.12.0")
    assert "LicenseRef-Qt-Commercial file" in qt and "LicenseRef-Qt-Commercial" not in shiboken.split("\n- ")[0]
    assert "licensed only under the GPL-3.0 (LICENSE) and used here under it: Qt Lottie." in qt
    assert ("with the Qt GPL Exception 1.0 (LICENSE, installer/licenses/qt/LICENSES/Qt-GPL-exception-1.0.txt) and used "
            "here under it: Qt Designer, the tool qmlls." in qt and "designer.exe" not in t and "the tool designer" not in t)
    assert f"{bx.QT_PARTS}/ATTRIBUTIONS.txt" in qt and f"{bx.QT_PARTS}/Mesa-license.rst" in qt
    # the data of ICU 74 (icudtl.dat, the Unicode License V3), not the ICU 73 of the Linux wheel
    assert f"the ICU 74 data (icudtl.dat): {bx.QT_PARTS}/ICU-74-LICENSE.txt" in qt and "ICU-LICENSE.txt" not in qt
    # the regex library of LLVM 3.6.2 in opengl32sw.dll (Mesa): its COPYRIGHT, the licence of its strlcpy and the
    # Unicode licence of its ConvertUTF
    assert f"{bx.LICENCES}/llvm/COPYRIGHT.regex" in qt and f"{bx.LICENCES}/llvm/regstrlcpy.txt" in qt
    assert "opengl32sw.dll (the Mesa software renderer, with LLVM 3.6.2): " in qt
    assert f"{bx.QT_PARTS}/opengl32sw-ConvertUTF.txt" in qt
    assert "Open CASCADE Technology 7.8.1 (LGPL-2.1-only WITH OCCT-exception-1.0)" in src and bx.LGPL21 in src
    assert "  - FLTK 1.3.11 " in src and "  - PETSc 3.15.0 " in src and "  - MED file 4.1.0 " in src and "  - Mmg " in src
    # PETSc brings MUMPS (CeCILL-C), OpenBLAS and the Fortran runtime of GCC into the Gmsh library
    assert "  - MUMPS (with PORD and libseq" in src and f"{bx.MUMPS}-CeCILL-C_V1-en.txt" in src
    assert "  - OpenBLAS (the BLAS and LAPACK of PETSc) (BSD-3-Clause)" in src and "libgfortran" in src
    assert "  - the quad-precision maths library of GCC (libquadmath) (LGPL-2.1-or-later): https://gcc.gnu.org" in src
    assert "  - zlib (Zlib)" in src and "libgomp" in src                 # built into the Gmsh library of Windows
    assert "libstdc++" in src and "winpthreads-COPYING.txt" in src
    # OCCT exception, libjpeg, MathEx, Concorde; contrib/untangle (the note on GIF comes with OpenGL, not in this build)
    assert all(s in src for o, s in bx.GMSH_STATEMENTS if o != "OpenGL") and "CompuServe" not in src
    # the contributed codes of Gmsh that its build options name, "[contrib]" or not, with the texts of their licences
    assert (f"  - ALGLIB (Sergey Bochkanov) (GPL-2.0-or-later): contrib/ALGLIB of the source of Gmsh; "
            f"{bx.CONTRIB}/ALGLIB/ap.h.header.txt") in src
    # METIS with the getopt, regex and qsort of the GNU C Library in its GKlib (LGPL-2.1-or-later)
    assert "  - METIS and GKlib " in src and f"{bx.CONTRIB}/metis/LICENSE.txt, {bx.APACHE}" in src
    metis = next(ln for ln in src.splitlines() if ln.startswith("  - METIS and GKlib "))
    assert ("GKlib/getopt.c, GKlib/gkregex.c, GKlib/gkregex.h and the qsort of GKlib/gk_mksort.h of the GNU C Library "
            "LGPL-2.1-or-later" in metis and metis.endswith(bx.LGPL21))
    assert all(f"{bx.CONTRIB}/metis/GKlib/{f}.header.txt" in metis for f in ("getopt.c", "gkregex.c", "gkregex.h",
                                                                              "gk_mksort.h"))
    # libOL (src/common/libol1.c) is in every Gmsh library; robin_hood and the colormaps come with Mesh and Post
    assert (f"  - libOL (Loic Marechal, INRIA) (MIT): src/common/libol1.c of the source of Gmsh; "
            f"{bx.GMSH_SRC}/common/libol1.c.header.txt") in src
    assert "robin_hood" not in src and "Turbo" not in src
    assert not {"Mesh", "Post", "OpenGL", "DomHex", "Hxt", "tinyobjloader"} & set(bx.GMSH_OWN_OPTIONS)
    # the CArray class of nanoflann (src/numeric, in every Gmsh library): the notice of Josuttis that CREDITS.txt lacks
    assert (f"  - the CArray class of nanoflann (Nicolai M. Josuttis, adapted from Boost) (a permissive notice (its "
            f"copyright notice in all copies)): src/numeric/nanoflann.hpp of the source of Gmsh; "
            f"{bx.GMSH_SRC}/numeric/nanoflann.hpp.header.txt") in src and "gl2yuv" not in src
    # contrib/untangle: the comments of HLBFGS, ICFS (quoted as it reads) and the line search; its untangler names none
    assert '"Use of this software for commercial purposes is expressly prohibited without contacting Jorge J. More\'"' in src
    assert all(f"{bx.CONTRIB}/untangle/{f}.header.txt" in src for f in ("HLBFGS.h", "ICFS.h", "LineSearch.h"))
    assert "the files of the untangler state no licence" in src
    assert "  - Blossom IV and Concorde 97 " in src and "granted only for use within the Gmsh system" in src
    assert '  - HLBFGS 1.2 (Yang Liu) and ICFS ' in src and '"freely available for non-commercial purposes"' in src
    assert "so neither Gmsh nor FEAB runs it" in src and "Voro++" not in src and "tinyobjloader" not in src
    assert "- libquadmath (LGPL-2.1-or-later), bundled in numpy 1.26.4" in src
    assert "- GCC runtime library (GPL-3.0-with-GCC-exception), bundled in numpy 1.26.4" in src
    assert not any(ln.startswith("- OpenBLAS") for ln in src.splitlines())   # numpy's OpenBLAS: BSD, no source to name
    assert ("- Eigen (MPL-2.0) and gl2ps (LGPL-2.0-or-later OR GL2PS), built into vtk 9.7.2: "
            "https://github.com/Kitware/VTK/tree/v9.7.2") in src                 # MPL-2.0: where its source is
    # Linux: the Gmsh library takes zlib, libgomp, libstdc++ and libgcc from the system (libgfortran and libquadmath are
    # built in); the Qt wheel ships ICU and Qt Wayland Compositor and names no commercial terms
    (site / commercial).unlink()
    linux = [f"PySide6/Qt/lib/{f}" for f in ("libQt6Core.so.6", "libQt6Lottie.so.6", "libicuuc.so.73",
                                              "libQt6WaylandCompositor.so.6")]
    (site / "PySide6_Essentials-6.12.0.dist-info" / "RECORD").write_text("".join(f"{f},sha256=x,1\n" for f in linux),
                                                                         encoding="utf-8")
    for f in linux:
        (site / f).parent.mkdir(parents=True, exist_ok=True)
        (site / f).write_text("", encoding="utf-8")
    lin = bx.notices(app, site, python, "0.1.0.dev0", "abc1234",
                     GMSH_BUILD.replace("Windows64-sdk", "Linux64-sdk").replace(" WinslowUntangler", ""))
    # without WinslowUntangler Gmsh would call contrib/untangle: the note on it stays, not that nothing runs it
    assert "Note: the build option Untangle puts HLBFGS and ICFS" in lin and "neither Gmsh nor FEAB runs it" not in lin
    assert "  - zlib (Zlib)" not in lin and "libgomp" not in lin and "Open CASCADE Technology" in lin
    assert "libstdc++" not in lin and "winpthreads" not in lin and "libgfortran" in lin and "  - MUMPS " in lin
    assert "Commercial" not in lin and "used here under it: Qt Lottie, Qt Wayland Compositor." in lin
    assert f"ICU 73 (libicu*): {bx.QT_PARTS}/ICU-LICENSE.txt" in lin and "Mesa" not in lin and "Qt GPL Exception" not in lin
    assert "icudtl" not in lin and "ICU-74" not in lin
    # the options of the real builds (Windows, Linux) are all known; one that is in neither GMSH_PARTS nor
    # GMSH_OWN_OPTIONS stops the build, so that the code it puts into the Gmsh library cannot go unnamed
    real = {"Windows64-sdk": GMSH_OPTIONS_WINDOWS, "Linux64-sdk": GMSH_OPTIONS_LINUX}
    for os_name, options in real.items():
        full = GMSH_BUILD.replace("Windows64-sdk", os_name).replace(GMSH_BUILD.split("Build options: ")[1].split(";")[0],
                                                                    options)
        text = bx.notices(app, site, python, "0.1.0.dev0", "abc1234", full)
        for row in ("  - ANN 1.1.2 ", "  - Gmm++ 5.4.4 ", "  - HXT ", "  - row_echelon_integer (John Burkardt)",
                    "  - Voro++ ", "  - tinyobjloader ", "  - nii2mesh ", "  - Netgen "):
            assert row in text, (os_name, row)
        assert "so neither Gmsh nor FEAB runs it" in text
        gmm = next(ln for ln in text.splitlines() if ln.startswith("  - Gmm++ 5.4.4 "))
        assert f"{bx.CONTRIB}/gmm/gmm_solver_gmres.h.header.txt" in gmm and "gmm_inoutput.h.header.txt" in gmm
        assert f"{bx.CONTRIB}/hxt/Combine/basic_types.h.header.txt" in text and "Geogram" in text
        # the function of Geogram in src/mesh (no notice of its own there): the notice of Geogram in contrib/hxt
        geogram = next(ln for ln in text.splitlines() if ln.startswith("  - a function adapted from Geogram (Bruno Levy) "))
        assert ("after Geometric Tools (David Eberly) (BSD-3-Clause; Geometric Tools BSL-1.0, no notice for binaries): "
                "src/mesh/meshOctreeLibOL.cpp of the source of Gmsh") in geogram
        assert geogram.endswith(f"; {bx.CONTRIB}/hxt/Combine/basic_types.h.header.txt")
        # PNPOLY in tinyobjloader (its licence asks for its notice with binaries), the GameDev.net method of domhex and
        # the hash functions of HXT (no notice: named)
        obj = next(ln for ln in text.splitlines() if ln.startswith("  - tinyobjloader "))
        assert "with PNPOLY (Wm. Randolph Franklin)" in obj and obj.endswith(f"{bx.CONTRIB}/tinyobjloader/pnpoly-LICENSE.txt")
        assert "safeGetline from a Stack Overflow answer of Johan Rade (https://stackoverflow.com/a/6089413)" in obj
        assert "safeGetline CC BY-SA 3.0" in obj and "SplitString written after Rosetta Code (its content GFDL-1.3)" in obj
        assert ("  - the closest point on a triangle (Nearest_point::closest) in domhex: the code of a GameDev.net post "
                "of agby (2009-11-10, https://www.gamedev.net/forums/topic/552906-closest-point-on-triangle/), after the "
                "pseudo-code of the paper \"Distance Between Point and Triangle in 3D\" of David Eberly (Geometric "
                "Tools) (no licence stated): contrib/domhex/directions3D.cpp of the source of Gmsh\n") in text
        hxt = next(ln for ln in text.splitlines() if ln.startswith("  - HXT "))
        assert "Stack Overflow answer of Thomas Mueller (https://stackoverflow.com/a/12996028)" in hxt
        assert "the hash functions (three lines each) CC BY-SA 3.0" in hxt and "SplitMix64" in hxt
        assert f"{bx.CONTRIB}/QuadMeshingTools/row_echelon_integer.cpp.header.txt, {bx.LGPL}" in text
        mpeg = next(ln for ln in text.splitlines() if ln.startswith("  - mpeg_encode 1.5b "))
        assert "libpnm (Jef Poskanzer)" in mpeg and "Independent JPEG Group (Thomas G. Lane)" in mpeg
        assert all(f"{bx.CONTRIB}/mpeg_encode/{f}.header.txt" in mpeg
                   for f in ("libpnmrw.cpp", "headers/libpnmrw.h", "jrevdct.cpp", "mfwddct.cpp"))
        nii = next(ln for ln in text.splitlines() if ln.startswith("  - nii2mesh "))
        assert "the NIfTI-1 header" in nii and f"{bx.CONTRIB}/nii2mesh/nifti1.h.header.txt" in nii
        assert "the Marching Cubes 33 of Thomas Lewiner" in nii and "the Marching Cubes code no licence stated" in nii
        assert "cJSON" not in nii                                    # not built: HAVE_JSON is off
        eigen = next(ln for ln in text.splitlines() if ln.startswith("  - Eigen "))
        assert eigen.endswith(f"{bx.CONTRIB}/eigen/COPYING.GPL, {bx.CONTRIB}/eigen/Eigen-src-notices.txt")
        assert (f"  - robin_hood hashing (Martin Ankerl) (MIT): src/common/robin_hood.h of the source of Gmsh; "
                f"{bx.GMSH_SRC}/common/robin_hood.h.header.txt") in text
        colormaps = next(ln for ln in text.splitlines() if ln.startswith("  - the colormaps Turbo (Google LLC"))
        assert colormaps.endswith(f"{bx.GMSH_SRC}/post/ColorTable.cpp.header.txt, {bx.APACHE}")
        assert "Turbo Apache-2.0; the matplotlib colormaps CC0-1.0" in colormaps
        assert "This software is based in part on the work of the Independent JPEG Group." in text
        # OpenGL: gl2yuv with the notice of mpeg_encode (the same text; CREDITS.txt gives another), the note on GIF
        assert (f"  - the YUV code of gl2yuv (from rgbtoycc.c of mpeg_encode 1.5, The Regents of the University of "
                f"California) (BSD-style (University of California)): src/graphics/gl2yuv.cpp of the source of Gmsh; "
                f"{bx.CONTRIB}/mpeg_encode/COPYRIGHT.txt") in text
        assert ("The Graphics Interchange Format(c) is the Copyright property of CompuServe Incorporated. GIF(sm) is a "
                "Service Mark property of CompuServe Incorporated.") in text and "nanoflann.hpp.header.txt" in text
    # "+": all the options, "|": one of them (the IJG code of libjpeg and of mpeg_encode)
    assert bx._holds("Jpeg|Mpeg", {"Mpeg"}) and bx._holds("Jpeg|Mpeg", {"Jpeg"}) and not bx._holds("Jpeg|Mpeg", {"Zlib"})
    assert bx._holds("A+B|C", {"A", "B"}) and bx._holds("A+B|C", {"C"}) and not bx._holds("A+B|C", {"A"})
    assert ("Jpeg|Mpeg", "This software is based in part on the work of the Independent JPEG Group.") in bx.GMSH_STATEMENTS
    with pytest.raises(SystemExit, match="Zipper"):
        bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD.replace(" Zlib;", " Zipper Zlib;"))
    # a crate of a shipped SBOM that installer/licenses/rust lacks stops the build
    (site / sbom).write_text(crate % ("no-such-crate@0.0.1", "no-such-crate", "0.0.1", "no-such-crate", "0.0.1"),
                             encoding="utf-8")
    with pytest.raises(SystemExit, match="lacks the crates"):
        bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    # a crate nested in a component counts too
    nested = json.loads(crate % ("no-such-crate@0.0.2", "no-such-crate", "0.0.2", "no-such-crate", "0.0.2"))
    nested["components"] = [{"name": "rslab-py", "version": "1.14.0", "licenses": [{"expression": "MIT"}],
                             "components": nested["components"]}]
    (site / sbom).write_text(json.dumps(nested), encoding="utf-8")
    assert [c["name"] for c in bx.cargo_crates(site / sbom)] == ["no-such-crate"]
    with pytest.raises(SystemExit, match=re.escape("lacks the crates [('no-such-crate', '0.0.2')]")):
        bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    # a crate of crates.io under a licence that is not PERMISSIVE (here MPL-2.0); a path crate that is not of the
    # package's own workspace (vendored); the crates of its own workspace and its root (metadata.component) pass; a crate
    # of the sparse index of crates.io is one of crates.io
    def rslab_sbom(*extra, licence="MIT"):
        c = json.loads(crate % ("@".join(rslab_crate), *rslab_crate, *rslab_crate))
        c["components"][0]["licenses"] = [{"expression": licence}]
        c["components"] += list(extra)
        root = "path+file:///b/rslab/python#rslab-py@1.14.0"
        c["metadata"] = {"component": {"name": "rslab-py", "version": "1.14.0", "bom-ref": root,
                                       "purl": "pkg:cargo/rslab-py@1.14.0?download_url=file://.",
                                       "components": [{"name": "_rslab", "version": "1.14.0", "purl": "pkg:cargo/_rslab@1.14.0",
                                                       "bom-ref": f"{root} bin-target-0"}]}}
        return json.dumps(c)

    amd = {"name": "rslab-amd", "version": "1.14.0", "purl": "pkg:cargo/rslab-amd@1.14.0",
           "bom-ref": "path+file:///b/rslab/crates/rslab-amd#1.14.0", "licenses": [{"expression": "MIT"}]}
    (site / sbom).write_text(rslab_sbom(amd, licence="(MIT OR Apache-2.0) AND Unicode-3.0"), encoding="utf-8")
    assert "rslab-amd" not in bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    rooted = json.loads(rslab_sbom())
    rooted["metadata"]["component"]["name"] = "the-root"            # the root by its bom-ref, whatever its name
    (site / sbom).write_text(json.dumps(rooted), encoding="utf-8")
    assert "the-root" not in bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    for bad, why in ((rslab_sbom(licence="MPL-2.0"), f"names {rslab_crate[0]} {rslab_crate[1]} under MPL-2.0: name it"),
                     (rslab_sbom(licence="GPL-3.0-only OR MPL-2.0"), "under GPL-3.0-only OR MPL-2.0"),
                     (rslab_sbom({"name": "zlib-rs", "version": "0.5.0", "purl": "pkg:cargo/zlib-rs@0.5.0",
                                  "bom-ref": "path+file:///b/vendor/zlib-rs#0.5.0", "licenses": [{"expression": "Zlib"}]}),
                      "names zlib-rs 0.5.0 under Zlib: name it"),
                     # a crate by its bom-ref of cargo without a purl, or with the type of its purl in capitals
                     (rslab_sbom({"name": "zlib-rs", "version": "0.5.0", "bom-ref": "path+file:///b/vendor/zlib-rs#0.5.0",
                                  "licenses": [{"expression": "Zlib"}]}), "names zlib-rs 0.5.0 under Zlib: name it"),
                     (rslab_sbom({"name": "zz", "version": "1", "purl": "pkg:CARGO/zz@1", "bom-ref": "zz@1",
                                  "licenses": [{"expression": "MIT"}]}), "names zz 1 under MIT: name it"),
                     # a target of another root is no target of the package
                     (rslab_sbom({"name": "_other", "version": "1", "purl": "pkg:cargo/_other@1",
                                  "bom-ref": "path+file:///b/other#other@1 bin-target-0"}), "names _other 1 without a licence")):
        (site / sbom).write_text(bad, encoding="utf-8")
        with pytest.raises(SystemExit, match=re.escape(why)):
            bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    # a path crate named like a crate of the workspace is not one of it when a crate of crates.io has that name
    # (rpds-py: its target rpds and the crate rpds of crates.io)
    with monkeypatch.context() as m:
        m.setitem(bx.OWN_CRATES, "rslab", (*bx.OWN_CRATES["rslab"], rslab_crate[0]))
        vendored = {"name": rslab_crate[0], "version": "9.9.9", "purl": f"pkg:cargo/{rslab_crate[0]}@9.9.9",
                    "bom-ref": f"path+file:///b/vendor/{rslab_crate[0]}#9.9.9", "licenses": [{"expression": "MIT"}]}
        (site / sbom).write_text(rslab_sbom(vendored), encoding="utf-8")
        with pytest.raises(SystemExit, match=re.escape(f"names {rslab_crate[0]} 9.9.9 under MIT: name it")):
            bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    # a crate under metadata.component counts too
    meta = json.loads(rslab_sbom())
    meta["metadata"]["component"]["components"].append(
        {"name": "no-such-crate", "version": "0.0.3", "purl": "pkg:cargo/no-such-crate@0.0.3",
         "bom-ref": "registry+https://github.com/rust-lang/crates.io-index#no-such-crate@0.0.3",
         "licenses": [{"expression": "MIT"}]})
    (site / sbom).write_text(json.dumps(meta), encoding="utf-8")
    assert ("no-such-crate", "0.0.3") in {(c["name"], c["version"]) for c in bx.cargo_crates(site / sbom)}
    with pytest.raises(SystemExit, match=re.escape("lacks the crates [('no-such-crate', '0.0.3')]")):
        bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    # a crate of crates.io by its bom-ref, without a purl
    bare = json.loads(rslab_sbom())
    bare["components"].append({"name": "no-such-crate", "version": "0.0.4", "licenses": [{"expression": "MIT"}],
                               "bom-ref": "registry+https://github.com/rust-lang/crates.io-index#no-such-crate@0.0.4"})
    (site / sbom).write_text(json.dumps(bare), encoding="utf-8")
    with pytest.raises(SystemExit, match=re.escape("lacks the crates [('no-such-crate', '0.0.4')]")):
        bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    sparse = json.loads(rslab_sbom())
    sparse["components"][0]["bom-ref"] = sparse["components"][0]["bom-ref"].replace(
        "registry+https://github.com/rust-lang/crates.io-index", "sparse+https://index.crates.io/")
    (site / sbom).write_text(json.dumps(sparse), encoding="utf-8")
    assert [(c["name"], c["version"]) for c in bx.cargo_crates(site / sbom)] == [tuple(rslab_crate)]
    # the SPDX expressions of PERMISSIVE licences; what is not one (written out, a placeholder, broken) is not
    assert all(bx._permissive(e) for e in ("MIT", "MIT/Apache-2.0", "(MIT OR Apache-2.0) AND Unicode-3.0",
                                           "Apache-2.0 WITH LLVM-exception OR Apache-2.0 OR MIT", "Apache-2.0 OR GPL-2.0-only",
                                           "MIT OR Apache-2.0 OR LGPL-2.1-or-later", "Unlicense OR MIT"))
    assert not any(bx._permissive(e) for e in ("", "MIT AND GPL-2.0-only", "(MIT OR Apache-2.0) AND MPL-2.0",
                                               "Mozilla Public License 2.0", "MIT License", "NOASSERTION", "Other",
                                               "(MIT", "MIT OR", "GPL-2.0-only WITH Classpath-exception-2.0", "MIT WITH"))
    # a program built by rustc in a package whose SBOM names no crates (or that has none) stops the build
    marker = b"rustc/" + b"0123456789abcdef0123456789abcdef01234567" + b"/library/core/src/panicking.rs"
    for row, magic in (("rusty/_r.pyd", b"MZ"), ("rusty/_r.abi3.so", b"\x7fELF"), ("rusty.libs/librusty-1a2b.so.1.0", b"\x7fELF"),
                       ("rusty/r.dll", b"MZ"), ("../../Scripts/rr.exe", b"MZ"), ("rusty/bin/rr", b"\x7fELF"),
                       ("rusty/notes", b"text")):                      # not a program: no stop
        _dist(site, "rusty", "1.0", "License: MIT", [row], {row: ""})
        (site / row).resolve().write_bytes(magic + marker)
        if magic == b"text":
            assert "rusty 1.0: MIT" in bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
        else:
            with pytest.raises(SystemExit, match=re.escape(f"rusty 1.0 ships a program built by rustc ({row})")):
                bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
        (site / row).resolve().unlink()
        shutil.rmtree(site / "rusty-1.0.dist-info")
    shutil.rmtree(site / "rusty")
    shutil.rmtree(site / "rusty.libs")
    (site / sbom).write_text('{"bomFormat": "CycloneDX"}', encoding="utf-8")
    # the parts that an SBOM names without a licence or under a copyleft one (not its crates, not the package itself):
    # the line of SBOM_PARTS (OpenSSL in cryptography, libXau in pillow), none for a part that the package does not ship
    # (libgomp of numba); an unknown part, another version, a part said not to be shipped that is, or an SBOM that
    # cannot be read as CycloneDX JSON stops it
    def components(*parts, package="pillow", version="13.0.0"):
        own = {"name": package, "version": version, "purl": f"pkg:pypi/{package}@{version}"}
        return json.dumps({"bomFormat": "CycloneDX", "specVersion": "1.6", "components": [own, *parts]})

    openssl = {"type": "library", "name": "openssl", "version": "4.0.3",
               "purl": "pkg:generic/openssl@4.0.3?download_url=https://github.com/openssl/openssl/releases"}
    _dist(site, "cryptography", "50.0.2", "License-Expression: Apache-2.0 OR BSD-3-Clause",
          ["cryptography-50.0.2.dist-info/sboms/sbom.json"],
          {"cryptography-50.0.2.dist-info/sboms/sbom.json": json.dumps({"bomFormat": "CycloneDX", "components": [openssl]})})
    gomp = {"name": "libgomp", "version": "8.5.0-28.el8_10.alma.1", "purl": "pkg:rpm/almalinux/libgomp@8.5.0"}
    _dist(site, "numba", "0.68.0", "License: BSD", ["numba-0.68.0.dist-info/sboms/auditwheel.cdx.json"],
          {"numba-0.68.0.dist-info/sboms/auditwheel.cdx.json": components(gomp, package="numba", version="0.68.0")})
    psbom = site / "pillow-13.0.0.dist-info" / "sboms" / "auditwheel.cdx.json"
    psbom.parent.mkdir()
    xau = {"name": "libXau", "version": "1.0.9-3.el8", "purl": "pkg:rpm/almalinux/libXau@1.0.9-3.el8"}
    mit = {"name": "libmit", "version": "1", "licenses": [{"license": {"id": "MIT"}}]}
    psbom.write_text(components(xau, mit), encoding="utf-8")
    parts = bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    assert ("\n  OpenSSL 4.0.3 (Apache-2.0; Copyright (c) 1998-2026 The OpenSSL Project Authors; Copyright (c) 1995-1998 "
            f"Eric A. Young, Tim J. Hudson), linked statically into cryptography: {bx.APACHE}\n") in parts
    assert "\n  libXau 1.0.9 of AlmaLinux 8 (MIT-style, The Open Group), in pillow.libs: its text is the section XAU" in parts
    assert "libgomp 8.5" not in parts and "libmit" not in parts
    mit_outer = {**mit, "components": [{"name": "inner", "version": "3"}]}
    for bad, why in ((components({**xau, "version": "1.0.10"}), "names libXau 1.0.10 without a licence: name it"),
                     (components({"name": "libbar", "version": "2"}), "names libbar 2 without a licence"),
                     ("not json", "cannot be read"),
                     # a placeholder is no licence; a copyleft licence is named; a nested part counts too
                     (components({"name": "libna", "version": "1", "licenses": [{"expression": "NOASSERTION"}]}),
                      "names libna 1 without a licence"),
                     (components({"name": "libun", "version": "1", "licenses": [{"license": {"name": "unknown"}}]}),
                      "names libun 1 without a licence"),
                     (components({"name": "libgpl", "version": "1", "licenses": [{"license": {"id": "LGPL-2.1-only"}}]}),
                      "names libgpl 1 under LGPL-2.1-only: name it"),
                     (components({"name": "libmpl", "version": "1", "licenses": [{"expression": "MIT AND MPL-2.0"}]}),
                      "names libmpl 1 under MIT AND MPL-2.0"),
                     (components(mit_outer), "names inner 3 without a licence"),
                     # only pkg:pypi/<the package>@<its version> is the package itself
                     (components({"name": "pillow", "version": "13.0.0", "purl": "pkg:pypi/pillow@13.0.0.1"}),
                      "names pillow 13.0.0 without a licence"),
                     (components({"name": "pillow", "version": "13.0.0", "purl": "pkg:npm/pillow@13.0.0"}),
                      "names pillow 13.0.0 without a licence"),
                     (components(package="pillow", version="12.0.0"), "names pillow 12.0.0 without a licence"),
                     # not CycloneDX JSON: SPDX, no list of components, a component that is not an object
                     (json.dumps({"spdxVersion": "SPDX-2.3", "packages": [{"name": "libbar"}]}), "is not a CycloneDX SBOM"),
                     (json.dumps({"bomFormat": "CycloneDX", "components": {"name": "libbar"}}), "is not a CycloneDX SBOM"),
                     (json.dumps(["libbar"]), "is not a CycloneDX SBOM"),
                     (json.dumps({"bomFormat": "CycloneDX", "components": ["libbar"]}), "not an object"),
                     (json.dumps({"bomFormat": "CycloneDX", "metadata": []}), "is not a CycloneDX SBOM"),
                     # a licence written out, a name that is no licence, a licence entry without an id or a name
                     (components({"name": "libmpl2", "version": "1",
                                  "licenses": [{"license": {"name": "Mozilla Public License 2.0"}}]}),
                      "names libmpl2 1 under Mozilla Public License 2.0"),
                     (components({"name": "liboth", "version": "1", "licenses": [{"license": {"name": "Other"}}]}),
                      "names liboth 1 under Other"),
                     (components({"name": "liburl", "version": "1",
                                  "licenses": [{"license": {"id": "MIT"}}, {"license": {"url": "https://x.org/l"}}]}),
                      "names liburl 1 under MIT: name it"),
                     # a subpath of the package is a part of it, which may be code of others
                     (components({"name": "liq", "version": "4", "purl": "pkg:pypi/pillow@13.0.0#src/thirdparty/liq",
                                  "licenses": [{"license": {"id": "GPL-3.0-or-later"}}]}),
                      "names liq 4 under GPL-3.0-or-later"),
                     # the components of metadata.component count too
                     (json.dumps({"bomFormat": "CycloneDX", "components": [],
                                  "metadata": {"component": {"name": "pillow", "version": "13.0.0",
                                                             "purl": "pkg:pypi/pillow@13.0.0?file_name=p.whl",
                                                             "components": [{"name": "libmeta", "version": "2",
                                                                             "licenses": [{"expression": "GPL-3.0-only"}]}]}}}),
                      "names libmeta 2 under GPL-3.0-only")):
        psbom.write_text(bad, encoding="utf-8")
        with pytest.raises(SystemExit, match=re.escape(why)):
            bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    # PERMISSIVE expressions and the package itself with qualifiers (auditwheel: ?file_name=) pass
    psbom.write_text(components({"name": "libok", "version": "1",
                                 "licenses": [{"expression": "(MIT OR Apache-2.0) AND Unicode-3.0"}]},
                                {"name": "libjpeg", "version": "3", "licenses": [{"license": {"id": "IJG"}},
                                                                                 {"license": {"id": "BSD-3-Clause"}}]},
                                {"name": "FreeType", "version": "2", "licenses": [{"expression": "FTL OR GPL-2.0-only"}]},
                                {"name": "pillow", "version": "13.0.0", "purl": "pkg:pypi/pillow@13.0.0?file_name=p.whl"}),
                     encoding="utf-8")
    lines = bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD).splitlines()
    at = next(k for k, ln in enumerate(lines) if ln.startswith("pillow 13.0.0: "))
    assert lines[at + 1:at + 3] == ["  This software is based in part on the work of the Independent JPEG Group.",
                                    "  Portions of this software are copyright (c) The FreeType Project (www.freetype.org). "
                                    "All rights reserved."]
    assert not any("libok" in ln for ln in lines) and not lines[at + 3].startswith("  ")
    # the statement under a bundled library too (FreeType of matplotlib), also when a package above says it
    licence = site / "numpy-1.26.4.dist-info" / "LICENSE.txt"
    licence.write_text(NUMPY_LICENCE + "\n\nName: FreeType\nFiles: numpy.libs/libfreetype.dll\nAvailability: "
                       "https://freetype.org\nLicense: FTL OR GPL-2.0-or-later\n", encoding="utf-8")
    lines = bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD).splitlines()
    at = next(k for k, ln in enumerate(lines) if ln.startswith("- FreeType (FTL OR GPL-2.0-or-later), bundled in numpy"))
    assert lines[at + 1] == ("  Portions of this software are copyright (c) The FreeType Project (www.freetype.org). "
                             "All rights reserved.")
    licence.write_text(NUMPY_LICENCE, encoding="utf-8")
    psbom.write_text(components(), encoding="utf-8")
    # an SBOM of another format next to it (SPDX tag-value, XML): read by hand
    for other in ("auditwheel.spdx", "auditwheel.cdx.xml"):
        (psbom.parent / other).write_text("SPDXVersion: SPDX-2.3", encoding="utf-8")
        with pytest.raises(SystemExit, match=f"{other} is not a CycloneDX JSON SBOM"):
            bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
        (psbom.parent / other).unlink()
    # a part said not to be shipped by one version of the package: checked again for another
    with monkeypatch.context() as m:
        m.setitem(bx.SBOM_PARTS, ("numba", "libgomp"), {**bx.SBOM_PARTS[("numba", "libgomp")], "package": "0.67.0"})
        with pytest.raises(SystemExit, match="says that numba 0.67.0 does not ship it; check numba 0.68.0 again"):
            bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    libs = site / "numba.libs" / "libgomp-e985bcbb.so.1.0.0"
    libs.parent.mkdir()
    libs.write_text("", encoding="utf-8")
    with (site / "numba-0.68.0.dist-info" / "RECORD").open("a", encoding="utf-8") as f:
        f.write("numba.libs/libgomp-e985bcbb.so.1.0.0,sha256=x,1\n")
    with pytest.raises(SystemExit, match="and numba ships it"):
        bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    libs.unlink()
    # a copyleft library whose licence is not read as such, or whose licence file is gone, stops the build
    meta = site / "shiboken6-6.12.0.dist-info" / "METADATA"
    meta.write_text(meta.read_text(encoding="utf-8").replace(QT, "see the long text of the file, it holds no SPDX"),
                    encoding="utf-8")
    with pytest.raises(SystemExit, match="not read as copyleft"):
        bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)
    shutil.rmtree(site / "shiboken6-6.12.0.dist-info")
    for rel in gmsh_licence:
        (site / rel).resolve().unlink()
    with pytest.raises(SystemExit, match="gmsh .* has no licence file"):
        bx.notices(app, site, python, "0.1.0.dev0", "abc1234", GMSH_BUILD)


def test_the_licence_texts_of_the_notices_are_tracked():
    """The setups copy what git tracks: every text that THIRD-PARTY-NOTICES.txt names from installer/licenses."""
    tracked = set(pkg.files(ROOT))
    bl = _load("feab_build_linux_sec", "build_linux.py")
    named = {bx.LGPL, bx.LGPL21, *(t for p in bx.GMSH_PARTS for t in p[5]), *(t for ts in bx.OWN_LICENCES.values() for t in ts),
             *(t for q in bx.QT_FILES for t in q[2]), bx.CPYTHON_NOTICES, f"{bx.RUST}/Apache-2.0.txt",
             f"{bx.QT_PARTS}/LICENSES/Qt-GPL-exception-1.0.txt", *bx.RUST_STD_TEXTS,
             *(t for p in bx.SBOM_PARTS.values() for t in p.get("texts", ())),
             *(f"{bx.RUST}/{bx.crate_file(n)}" for n in ("pydantic_core", "rpds-py", "cryptography", "rslab"))}
    for t in sorted(named):                                  # a file, or a folder of texts (Qt, VTK)
        texts = {p.relative_to(ROOT).as_posix() for p in (ROOT / t).rglob("*") if p.is_file()} if (ROOT / t).is_dir() else {t}
        assert texts and texts <= tracked, (t, texts - tracked)
    every = {p.relative_to(ROOT).as_posix() for p in (ROOT / bx.LICENCES).rglob("*") if p.is_file()}
    assert every <= tracked, every - tracked
    folder = bl.PYTHON_NOTICE[1][1]
    assert folder.startswith(bx.LICENCES) and sum(t.startswith(folder + "/LICENSE.") for t in tracked) >= 17
    assert (ROOT / bx.LICENCES / "README.txt").is_file()
    assert (ROOT / bx.QT_PARTS / "ATTRIBUTIONS.txt").is_file() and (ROOT / bx.QT_PARTS / "LICENSES" / "LGPL-3.0-only.txt").is_file()
    assert "installer/eigen_notices.py" in tracked and "installer/crate_licences.py" in tracked


def test_the_notices_in_the_headers_of_eigen_come_from_the_source_of_gmsh(tmp_path):
    """installer/eigen_notices.py: each comment of contrib/eigen/Eigen/src that names a notice other than the MPL-2.0
    header of Eigen, once, with its files and lines (an author's copyright line counts as part of the header only in
    a comment that holds it); the file of installer/licenses is its output for the source of Gmsh 4.15.2."""
    en = _load("feab_eigen_notices_sec", "eigen_notices.py")
    shipped = (ROOT / bx.CONTRIB / "eigen" / "Eigen-src-notices.txt").read_text(encoding="utf-8")
    assert shipped.splitlines()[0].endswith(
        "Written by installer/eigen_notices.py from https://gmsh.info/src/gmsh-4.15.2-source.tgz.")
    assert ("\n=== Eigen/src/SuperLUSupport/SuperLUSupport.h:698-704\n// the code of this extractData() function has "
            "been adapted from the SuperLU's Matlab support code,\n//\n//  Copyright (c) 1994 by Xerox Corporation.  "
            "All rights reserved.\n") in shipped
    header = ("// This file is part of Eigen, a lightweight C++ template library\n// for linear algebra.\n//\n"
              "// Copyright (C) 2008 Ann Author <ann@example.org>\n//\n"
              "// This Source Code Form is subject to the terms of the Mozilla\n// Public License v. 2.0.\n")
    xerox = "// Copyright (c) 1994 by Xerox Corporation.\n// PROVIDED AS IS\n"
    files = {"Eigen/src/A/a.h": header + "\nint a;\n" + xerox + "int b;\n",
             "Eigen/src/A/e.h": header + "\n" + xerox,                                  # the same comment: once
             "Eigen/src/B/b.h": header + "/* Copyright (c) 1994 by Xerox Corporation.\n   PROVIDED AS IS */\n",
             "Eigen/src/C/c.h": header + "\n// Copyright (C) 2010 Ben Author\n",       # an author outside the header
             "Eigen/src/D/d.h": header,                                                  # the header only: nothing
             "unsupported/Eigen/f.h": "// Copyright (c) 2000 Someone\n"}                 # not in Eigen/src

    def archive(names):
        out = tmp_path / f"gmsh-9.9.{len(names)}-source.tgz"
        with tarfile.open(out, "w:gz") as tar:
            for name in names:
                data = files[name].encode()
                info = tarfile.TarInfo(f"gmsh-9.9.{len(names)}-source/contrib/eigen/{name}")
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))
        return out

    text = en.eigen_notices(archive(list(files)))
    assert text.startswith("The licence and copyright notices in the comments of the headers of Eigen "
                           "(contrib/eigen/Eigen/src of the source of Gmsh 9.9.6) other than its MPL-2.0 header")
    assert "Written by installer/eigen_notices.py from https://gmsh.info/src/gmsh-9.9.6-source.tgz.\n" in text
    assert f"\n=== Eigen/src/A/a.h:10-11, Eigen/src/A/e.h:9-10\n{xerox}\n" in text
    assert "\n=== Eigen/src/B/b.h:8-9\n/* Copyright (c) 1994 by Xerox Corporation.\n   PROVIDED AS IS */\n" in text
    assert "\n=== Eigen/src/C/c.h:9-9\n// Copyright (C) 2010 Ben Author\n" in text
    assert text.count("\n=== ") == 3 and "Ann Author" not in text and "Someone" not in text
    with pytest.raises(SystemExit, match="no notice"):
        en.eigen_notices(archive(["Eigen/src/D/d.h", "unsupported/Eigen/f.h"]))
    # a // comment after code; comments that share a line; a notice without the word copyright; strings skipped; an
    # author's line of the MPL header that names a licence of its own; a bare "BSD" is no notice
    more = {"Eigen/src/G/g.h": header + "\nint a; // Copyright (c) 1994 Foo. Permission is granted to copy.\n",
            "Eigen/src/H/h.h": header + "\n/* a */ /* Copyright (c) 1999 Bar\n   All rights reserved. */\n",
            "Eigen/src/I/i.h": header + "\n/* first\n   block */ /* second block by Baz\n   Copyright (c) 2001 Baz */\n",
            "Eigen/src/J/j.h": header + "\n/* (c) 2003 Foo Inc.\n   Redistribution and use are permitted. */\n",
            "Eigen/src/K/k.h": header + "\n/// EIGEN_OS_BSD set to 1 if the OS is a BSD variant\nint x;\n",
            "Eigen/src/L/l.h": header.replace("<ann@example.org>\n", "<ann@example.org>\n// Copyright (C) 2005 Some "
                                                                      "Company, all rights reserved; BSD\n"),
            "Eigen/src/M/m.h": header + '\nconst char* p = "dir/*";\nint c;\n/* Copyright (c) 2000 Qux */\n',
            # a backslash-newline in a string; a raw string and digit separators before a // comment; (c) and ©; a //
            # comment over a backslash-newline; an author's line of the header with its own licence in other letters; a
            # permission without "is" or "to"
            "Eigen/src/N/n.h": header + '\nconst char* s = "a\\\nb";\nint d;\n/* Copyright (c) 2001 Bar */\n',
            "Eigen/src/O/o.h": header + '\nauto r = R"(a"b)"; // (c) 2003 Foo Inc.\nint f;\n'
                                        "long k = 1'000; // \u00a9 2004 Quux\n",
            "Eigen/src/P/p.h": header + "\n// see \\\n   Copyright (c) 2005 Corge\nint e;\n",
            "Eigen/src/Q/q.h": header.replace("<ann@example.org>\n", "<ann@example.org>, Zlib\n"),
            "Eigen/src/R/r.h": header + "\n/* Parts used by permission of the Mayo Foundation. */\n",
            "Eigen/src/S/s.h": header + '\nf(ABR"(a"); /* Copyright (c) 2006 Grault */\n'}    # no raw string
    files.update(more)
    text = en.eigen_notices(archive(list(more)))
    for block in ("Eigen/src/G/g.h:9-9\nint a; // Copyright (c) 1994 Foo. Permission is granted to copy.\n",
                  "Eigen/src/H/h.h:9-10\n/* a */ /* Copyright (c) 1999 Bar\n   All rights reserved. */\n",
                  "Eigen/src/I/i.h:9-11\n/* first\n   block */ /* second block by Baz\n   Copyright (c) 2001 Baz */\n",
                  "Eigen/src/J/j.h:9-10\n/* (c) 2003 Foo Inc.\n   Redistribution and use are permitted. */\n",
                  "Eigen/src/L/l.h:1-8\n// This file is part of Eigen",
                  "Eigen/src/M/m.h:11-11\n/* Copyright (c) 2000 Qux */\n",
                  "Eigen/src/N/n.h:12-12\n/* Copyright (c) 2001 Bar */\n",
                  'Eigen/src/O/o.h:9-9\nauto r = R"(a"b)"; // (c) 2003 Foo Inc.\n',
                  "Eigen/src/O/o.h:11-11\nlong k = 1'000; // \u00a9 2004 Quux\n",
                  "Eigen/src/P/p.h:9-10\n// see \\\n   Copyright (c) 2005 Corge\n",
                  "Eigen/src/Q/q.h:1-7\n// This file is part of Eigen",
                  "Eigen/src/R/r.h:9-9\n/* Parts used by permission of the Mayo Foundation. */\n",
                  'Eigen/src/S/s.h:9-9\nf(ABR"(a"); /* Copyright (c) 2006 Grault */\n'):
        assert f"\n=== {block}" in text, block
    assert text.count("\n=== ") == 13 and "EIGEN_OS_BSD" not in text and "dir/*" not in text


def test_the_setup_deletes_folders_only_in_a_feab_installation():
    """The setup deletes python, feab, feab_plugins and modules of its folder: never in a folder that is not FEAB's."""
    iss = (ROOT / "installer" / "FEAB.iss").read_text(encoding="utf-8")
    rows = [ln for ln in iss.split("[InstallDelete]")[1].split("\n[")[0].splitlines() if ln.startswith("Type:")]
    assert len(rows) == 4 and all(ln.endswith("; Check: IsFeabFolder") for ln in rows)
    code = iss.split("[Code]")[1]
    assert "function NextButtonClick" in code and "wpSelectDir" in code and "not HoldsFeabNames(Dir)" in code
    assert "function PrepareToInstall" in code               # also when the folder page is skipped (silent /DIR=, an update)
    # a folder that holds a name the setup writes (the top level of its staged folder) or deletes is refused; a folder
    # with other files (Documents) takes FEAB, and its uninstall deletes only what the setup wrote
    assert "\n#ifndef TopNames\n" in iss and "'|python|feab|feab_plugins|modules{#TopNames}'" in code
    assert "f\"/DTopNames={top_names(app)}\"" in (ROOT / "installer" / "build_exe.py").read_text(encoding="utf-8")
    # the uninstall log of this setup, not of another program in a folder that a stale key names
    assert '\n#define AppGuid "AE116740-5786-493D-8FD5-246388A7DF63"\n' in iss and "\nAppId={{{#AppGuid}}\n" in iss
    assert "Pos('{#AppGuid}', S) > 0" in code.split("function HoldsFeabId")[1].split("end;")[0]
    assert "HoldsFeabId(Dir, 'unins000.dat')" in code.split("function FeabUninstallLog")[1].split("end;")[0]
    # an installation of a setup has its own Python; a source folder (git) is never one
    assert "'python\\python.exe'" in code and "'.git'" in code and "or IsFeabInstallation(Dir)" in code
    # decided once before the rows run: the first row removes python\ and with it the mark of an installation
    prepare = code.split("function PrepareToInstall")[1].split("\nend;")[0]
    assert "UpdatesFeab := IsFeabInstallation(ExpandConstant('{app}'));" in prepare
    # the registered folder with its uninstall log: FEAB's without its mark (a failed update of it removes the mark)
    assert "KeepsIdentity := (WizardForm.PrevAppDir <> '') and" in prepare
    assert "FeabUninstallLog(ExpandConstant('{app}'));" in prepare
    assert "Result := UpdatesFeab;" in code.split("function IsFeabFolder")[1].split("end;")[0]
    assert "cs.NotFeabFolder=" in iss and "en.NotFeabFolder=" in iss
    # an update that was cut off: its registered folder (with the uninstall log) is still FEAB's
    feab = code.split("function IsFeabInstallation")[1].split("end;")[0]
    assert "WizardForm.PrevAppDir" in feab and "FeabUninstallLog(Dir)" in feab and "'unins000.dat'" in code
    # the folder page is skipped only while the previous folder can take FEAB
    assert "\nDisableDirPage=no" in iss
    skip = code.split("function ShouldSkipPage")[1].split("end;")[0]
    assert "wpSelectDir" in skip and "FolderTakesFeab(WizardForm.PrevAppDir)" in skip
    # ... and only for the registered folder: /DIR= of another folder goes through the page and its checks (no root)
    assert "CompareText(RemoveBackslashUnlessRoot(WizardDirValue), RemoveBackslashUnlessRoot(WizardForm.PrevAppDir)) = 0" in skip
    # the uninstall deletes tools\calculix\ccx_2.23.exe: a folder with someone's copy of it is refused
    assert "FileExists(AddBackslash(Dir) + 'tools\\calculix\\ccx_2.23.exe')" in code.split("function HoldsFeabNames")[1]
    assert "Type: files; Name: \"{app}\\tools\\calculix\\ccx_2.23.exe\"" in iss
    # a first installation that was killed (no uninstall log yet) leaves its mark: the setup takes that folder again
    assert '\n#define Mark "FEAB-SETUP-INCOMPLETE.txt"\n' in iss and "HoldsFeabId(Dir, '{#Mark}')" in feab
    steps = code.split("procedure CurStepChanged")[1].split("\nend;")[0]
    save = code.split("procedure SaveMark")[1].split("\nend;")[0]
    assert "SaveStringToFile(AddBackslash(ExpandConstant('{app}')) + '{#Mark}'" in save and "'{#AppGuid}' + #13#10" in save
    assert "CurStep = ssInstall" in steps and "CurStep = ssPostInstall" in steps and "DeleteFile(AddBackslash(App) + '{#Mark}')" in steps
    deinit = code.split("procedure DeinitializeSetup")[1].split("\nend;")[0]
    assert "DeleteFile(AddBackslash(ExpandConstant('{app}')) + '{#Mark}')" in deinit
    # a first installation loses its mark when it fails, and the folders it made go up to the highest one, when empty;
    # an update of the registered folder loses it too (while it stays the registered folder of this install mode its
    # uninstall log keeps it FEAB's; a setup with /DIR= of another folder or in the other mode refuses it then, nothing
    # is deleted; the uninstaller of an older setup does not know the mark); an update of another FEAB folder keeps it
    assert "if MarkWritten and (not UpdatesFeab or KeepsIdentity) then" in deinit
    assert "CompareText(D, MadeFrom) <> 0" in deinit
    assert "MadeFrom := D;" in steps and "if DirExists(App) then\n      SaveMark;" in steps.replace("\r\n", "\n")
    # a new folder: Setup has made it and its parents (logged for the uninstall) when it gets to [Dirs]; the mark goes
    # there before the files (guard test of a real setup: .scratch/sec_fix/iss_guard_test8.py)
    assert '\n[Dirs]\nName: "{app}"; AfterInstall: WriteMark\n' in "\n".join(
        ln for ln in iss.replace("\r\n", "\n").splitlines() if not ln.startswith(";"))
    assert "SaveMark;" in code.split("procedure WriteMark")[1].split("\nend;")[0]
    # the mark of a failed update is removed by the uninstall, before {app}
    undel = iss.split("[UninstallDelete]")[1].split("\n[")[0]
    assert undel.index('Type: files; Name: "{app}\\{#Mark}"') < undel.index('Type: dirifempty; Name: "{app}"')
    # after the uninstall the folders of FEAB that are empty go (RemoveDir only, no links), then {app}
    post = code.split("procedure CurUninstallStepChanged")[1].split("\nend;")[0]
    assert "usPostUninstall" in post and "RemoveEmptyFolders(Names[I]);" in post and "RemoveDir(App);" in post
    assert "'|python|feab|feab_plugins|modules{#TopNames}'" in post and "FeabReparsePoint) = 0" in post
    tree = code.split("procedure RemoveEmptyFolders")[1].split("\nend;")[0]
    assert "FeabReparsePoint) = 0" in tree and "RemoveDir(Dir);" in tree and "DelTree" not in code
    # the test seam of a failed installation is never in a real build
    assert "FailAfterMark" not in (ROOT / "installer" / "build_exe.py").read_text(encoding="utf-8")


def test_the_setup_knows_the_names_it_writes(tmp_path):
    for d in ("python", "Docs"):
        (tmp_path / d).mkdir()
    for f in ("FEAB.bat", "LICENSE"):
        (tmp_path / f).write_text("", encoding="utf-8")
    assert bx.top_names(tmp_path) == "|docs|feab.bat|license|python|"
    (tmp_path / "it's").mkdir()                            # a quote would end the Pascal string of FEAB.iss
    with pytest.raises(SystemExit, match="cannot check"):
        bx.top_names(tmp_path)


def test_the_consoles_do_not_run_programs_of_their_folder(tmp_path):
    for d in ("w", "x"):
        (tmp_path / d).mkdir()
    inst.write_launchers(tmp_path / "w", posix=False)
    bx.write_launchers(tmp_path / "x")
    for f in (tmp_path / "w" / "FEAB shell.bat", tmp_path / "x" / "FEAB shell.bat"):
        t = f.read_bytes().decode("ascii")
        assert 'set "NoDefaultCurrentDirectoryInExePath=1"\r\n' in t and "\n" not in t.replace("\r\n", "")
        assert t.index('set "NoDefaultCurrentDirectoryInExePath=1"') < t.index("cmd /k")
        assert t.startswith("@echo off\r\nsetlocal\r\n")     # called from an open console: its PATH and folder stay
    w = (tmp_path / "w" / "FEAB shell.bat").read_bytes().decode("ascii")
    assert 'set "VIRTUAL_ENV=%~dp0.venv"\r\n' in w and 'set "PATH=%~dp0.venv\\Scripts;%PATH%"\r\n' in w
    assert "activate.bat" not in w                                  # its unquoted lines break on a & in the folder name
    t = (tmp_path / "x" / "FEAB shell.bat").read_bytes().decode("ascii")
    assert 'set "PATH=%~dp0python;%PATH%"\r\n' in t and t.rstrip().endswith("cmd /k echo FEAB: python -I -m feab --help")


@pytest.mark.skipif(sys.platform != "win32", reason="cmd.exe")
@pytest.mark.parametrize("setup", [True, False])
def test_the_console_runs_the_python_of_feab_not_one_planted_in_the_folder(tmp_path, setup):
    """A copy of FEAB shell.bat (cmd /c python in place of the waiting cmd /k) in a folder with &, ( and spaces, run in a
    folder with a planted python.bat and without NoDefaultCurrentDirectoryInExePath in the environment."""
    app = tmp_path / "R&D (x)" / "FEAB"
    app.mkdir(parents=True)
    (bx.write_launchers(app) if setup else inst.write_launchers(app, posix=False))
    py = app / ("python" if setup else ".venv/Scripts")
    py.mkdir(parents=True)
    (py / "python.bat").write_bytes(b"@echo FEAB-PYTHON\r\n")
    work = tmp_path / "work"
    work.mkdir()
    (work / "python.bat").write_bytes(b"@echo PLANTED\r\n")
    t = (app / "FEAB shell.bat").read_bytes().decode("ascii")
    t = t.replace("cmd /k echo FEAB: python -I -m feab --help", f'cd /d "{work}"\r\ncmd /c python')
    (app / "probe.bat").write_bytes(t.encode("ascii"))
    env = {k: v for k, v in os.environ.items() if k.lower() != "nodefaultcurrentdirectoryinexepath"}
    r = subprocess.run(f'cmd.exe /d /s /c ""{app / "probe.bat"}""', cwd=work, env=env, capture_output=True, text=True,
                       timeout=60)
    assert "FEAB-PYTHON" in r.stdout and "PLANTED" not in r.stdout, (r.stdout, r.stderr)


def test_the_setups_leave_out_the_qt_tools_and_plugins_that_cannot_load(tmp_path):
    """The Qt tools (GPL-3.0 with the Qt GPL exception) and the libraries only they load, the plugins of Qt modules that
    the wheel does not ship (Qt Virtual Keyboard, Qt Quick 3D: GPL-3.0 only) and pkg_resources (setuptools is trimmed
    with its licence) are not in the setups; the rest of Qt for Python stays."""
    bl = _load("feab_build_linux_trim", "build_linux.py")
    win = {"Lib/site-packages/PySide6/designer.exe": False, "Lib/site-packages/PySide6/qmlls.exe": False,
           "Lib/site-packages/PySide6/Qt6DesignerComponents.dll": False, "Lib/site-packages/PySide6/Qt6QmlCompiler.dll": False,
           "Lib/site-packages/PySide6/qml/QtQuick/VirtualKeyboard/Core/virtualkeyboardplugin.dll": False,
           "Lib/site-packages/PySide6/plugins/platforminputcontexts/qtvirtualkeyboardplugin.dll": False,
           "Lib/site-packages/PySide6/plugins/qmltooling/qmldbg_quick3dprofiler.dll": False,
           "Lib/site-packages/pkg_resources/__init__.py": False,
           "Lib/site-packages/PySide6/Qt6Designer.dll": True, "Lib/site-packages/PySide6/QtDesigner.pyd": True,
           "Lib/site-packages/PySide6/Qt6Core.dll": True, "Lib/site-packages/PySide6/plugins/designer/qaxwidget.dll": True,
           "Lib/site-packages/PySide6/plugins/qmltooling/qmldbg_profiler.dll": True,
           "Lib/site-packages/PySide6/qml/QtQuick/Controls/qtquickcontrols2plugin.dll": True}
    lib = "lib/python3.11/site-packages/PySide6"
    lin = {f"{lib}/designer": False, f"{lib}/Qt/libexec/rcc": False, f"{lib}/Qt/libexec/uic": False,
           f"{lib}/Qt/lib/libQt6QmlCompiler.so.6": False, f"{lib}/Qt/lib/libQt6DesignerComponents.so.6": False,
           f"{lib}/Qt/qml/QtQuick/VirtualKeyboard/qmldir": False,
           f"{lib}/Qt/plugins/platforminputcontexts/libqtvirtualkeyboardplugin.so": False,
           "lib/python3.11/site-packages/pkg_resources/__init__.py": False,
           f"{lib}/Qt/plugins/platforminputcontexts/libcomposeplatforminputcontextplugin.so": True,
           f"{lib}/Qt/plugins/platforminputcontexts/libibusplatforminputcontextplugin.so": True,
           f"{lib}/Qt/lib/libQt6Designer.so.6": True, f"{lib}/Qt/lib/libQt6Core.so.6": True, f"{lib}/scripts/designer.py": True}
    for files, patterns, dirs in ((win, bx.TRIM, bx.TRIM_DIRS), (lin, bl.TRIM, bl.TRIM_DIRS)):
        py = tmp_path / ("w" if files is win else "l")
        for rel in files:
            (py / rel).parent.mkdir(parents=True, exist_ok=True)
            (py / rel).write_bytes(b"x")
        bx.trim(py, patterns, dirs)
        assert {rel: (py / rel).exists() for rel in files} == files


def test_the_crate_licences_come_from_the_crates_of_the_sbom(tmp_path, monkeypatch):
    """installer/crate_licences.py: the crates of crates.io in an SBOM, the licence files of a crate (read in memory,
    nothing else of it; also the licences of code it vendors), the Apache-2.0 text once (a file that holds more stays
    whole), the MIT licence with the authors when a crate brings no file, a crate of git from its repository."""
    import tarfile
    import urllib.error
    cl = _load("feab_crate_licences_sec", "crate_licences.py")
    sbom = tmp_path / "s.json"
    sbom.write_text('{"components": ['
                    '{"bom-ref": "registry+https://github.com/rust-lang/crates.io-index#a@1.0.0", "name": "a", "version": '
                    '"1.0.0", "purl": "pkg:cargo/a@1.0.0", "author": "Ann", "licenses": [{"expression": "MIT OR Apache-2.0"}],'
                    ' "hashes": [{"alg": "SHA-256", "content": "ab"}]},'
                    '{"bom-ref": "path+file:///build/x#x@0.1.0", "name": "x", "version": "0.1.0", "purl": "pkg:cargo/x@0.1.0"},'
                    '{"bom-ref": "git+https://github.com/o/g?rev=1111111#0.1.0", "name": "g", "version": "0.1.0", '
                    '"author": "Gus", "licenses": [{"expression": "MIT"}], '
                    '"purl": "pkg:cargo/g@0.1.0?vcs_url=git%2Bhttps://github.com/o/g%40' + "1" * 40 + '"},'
                    '{"bom-ref": "pkg:pypi/y", "name": "y", "version": "1", "purl": "pkg:pypi/y@1"}]}', encoding="utf-8")
    assert bx.cargo_crates(sbom) == [{"name": "a", "version": "1.0.0", "licence": "MIT OR Apache-2.0", "author": "Ann",
                                      "sha256": "ab"},
                                     {"name": "g", "version": "0.1.0", "licence": "MIT", "author": "Gus", "sha256": "",
                                      "git": ("https://github.com/o/g", "1" * 40)}]
    assert bx.crate_file("pydantic_core") == "pydantic-core.txt" and bx.crate_file("rpds-py") == "rpds-py.txt"
    apache = (ROOT / bx.RUST / "Apache-2.0.txt").read_text(encoding="utf-8")
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tar:
        for name, text in (("a-1.0.0/LICENSE-MIT", "Copyright (c) 2024 Ann\r\nPermission ..."),
                           ("a-1.0.0/LICENSE-APACHE", apache), ("a-1.0.0/src/lib.rs", "fn main() {}"),
                           ("a-1.0.0/LICENSES/Unicode-3.0.txt", "Unicode"), ("other/LICENSE", "not of the crate"),
                           ("a-1.0.0/c_src/lib/LICENSE", "Copyright (c) Vendored"), ("a-1.0.0/src/license.rs", "code"),
                           ("a-1.0.0/tests/data/LICENSE", "a test"), ("a-1.0.0/benches/LICENSE", "a bench"),
                           ("a-1.0.0/AUTHORS", "LICENSE: MIT\nCOPYRIGHT: Copyright (C) 2022 Ann"),
                           ("a-1.0.0/AUTHORS.md", "Ann\nBob"), ("a-1.0.0/src/AUTHORS", "Copyright (C) Carl")):
            data = text.encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    files = cl.licence_files(buf.getvalue(), "a", "1.0.0")
    # an AUTHORS file at the top is kept when it holds the licence or copyright (r-efi), not a list of names
    assert [rel for rel, _ in files] == ["AUTHORS", "LICENSE-APACHE", "LICENSE-MIT", "LICENSES/Unicode-3.0.txt",
                                         "c_src/lib/LICENSE"]
    assert cl.is_apache(apache) and not cl.is_apache("MIT")
    ref = cl.words(apache)
    # the Apache text that the crates hold most often (whitespace aside), with the appendix, no exception and no
    # copyright lines
    spaced = " " + apache.replace("\n", "\n  ")
    assert cl.pick_apache(["Copyright 2020 X\n" + apache, apache + "\n---- LLVM Exceptions ----", apache, spaced,
                           apache.split("APPENDIX")[0]]) is apache
    assert cl.pick_apache(["MIT"]) is None
    # the copyright lines of a copy: also one without a year, never a line of the Apache text (its section 4(c))
    assert cl.copyrights(apache, ref) == []
    assert cl.copyrights("Copyright The Foo Authors\n\n" + apache, ref) == ["Copyright The Foo Authors"]
    # also "©" or "(c)" with a year without the word, a template of the appendix filled in part (not the template as it
    # stands) and the lines that go on with the holders (a year first; indented after a comma or "and")
    assert cl.copyrights("© The Bar Developers\n(c) 2019 Baz\n\n" + apache, ref) == ["© The Bar Developers", "(c) 2019 Baz"]
    filled = apache.replace("[yyyy]", "2019")
    assert cl.copyrights(filled, ref) == ["Copyright 2019 [name of copyright owner]"] and cl.only_apache(filled, ref)
    assert cl.copyrights("Copyright (c) 2016 Alex Crichton\n              2017 The Rust Project Developers\n\n" + apache,
                         ref) == ["Copyright (c) 2016 Alex Crichton", "2017 The Rust Project Developers"]
    assert cl.copyrights("Copyright 2018 Developers of the Rand project,\n    and contributors.\nPermission is granted.",
                         ref) == ["Copyright 2018 Developers of the Rand project,", "and contributors."]
    assert cl.copyrights("Copyright 2018 Foo.\nPermission is granted.", ref) == ["Copyright 2018 Foo."]
    # a short text inside the Apache text is more than it, though its words are all in it; http -> https is not
    assert not cl.only_apache(apache.replace("END OF TERMS AND CONDITIONS", "You may not use the Work for commercial "
                                             "purposes.\n\nEND OF TERMS AND CONDITIONS"), ref)
    assert cl.only_apache(apache.replace("http://www.apache.org", "https://www.apache.org"), ref)
    # a left out part, a changed word or a sentence after a copy without the appendix make it more than the Apache text
    cut = "Notwithstanding the above, nothing herein shall supersede or modify"
    assert cut in apache and not cl.only_apache(apache.replace(cut, ""), ref)
    assert "shall" in apache and not cl.only_apache(apache.replace(" shall ", " may ", 1), ref)
    terms = apache.split("APPENDIX")[0]
    assert cl.only_apache(terms, ref) and not cl.only_apache(terms + "\nYou may not sell the Work.", ref)
    assert not cl.only_apache(apache.split("END OF TERMS AND CONDITIONS")[0] + "\nYou may not sell the Work.", ref)
    # a part of the terms left out, though the same words stand elsewhere in them (the grant of section 2 again in
    # section 3), moved after their END (with the appendix or without it) or copied into another section is more
    clause = ("If You institute patent litigation against any entity (including a cross-claim or counterclaim in a "
              "lawsuit) alleging that the Work or a Contribution incorporated within the Work constitutes direct or "
              "contributory patent infringement, then any patent licenses granted to You under this License for that "
              "Work shall terminate as of the date such litigation is filed.")
    spaced_clause = re.compile(r"\s+".join(map(re.escape, clause.split())))
    assert spaced_clause.search(apache) and cl.only_apache(spaced_clause.sub(clause, apache), ref)
    without = spaced_clause.sub("", apache)
    assert not cl.only_apache(without, ref)
    end = "END OF TERMS AND CONDITIONS"
    assert not cl.only_apache(without.replace(end, f"{end}\n\n{clause}"), ref)
    assert not cl.only_apache(without.split("APPENDIX")[0].replace(end, f"{end}\n\n{clause}"), ref)
    assert not cl.only_apache(apache.replace("3. Grant of Patent License.", f"{clause}\n\n3. Grant of Patent License."),
                              ref)
    grant = re.compile(r"\s+".join(map(re.escape, (
        "Subject to the terms and conditions of this License, each Contributor hereby grants to You a perpetual, "
        "worldwide, non-exclusive, no-charge, royalty-free, irrevocable").split())))
    third = apache.index("3. Grant of Patent License.")
    assert len(grant.findall(apache)) == 2 and grant.search(apache, third)
    assert not cl.only_apache(apache[:third] + grant.sub("", apache[third:], count=1), ref)
    # a part put in for free is only appendix text, and only at the start or the end of the copy
    assert not cl.only_apache(terms.rstrip() + "\n\n" + clause, ref)
    boiler = ('Licensed under the Apache License, Version 2.0 (the "License"); you may not use this file except in '
              'compliance with the License. You may obtain a copy of the License at')
    assert boiler in " ".join(apache.split()) and cl.only_apache(f"{boiler}\n\n{apache}", ref)
    assert not cl.only_apache(apache.replace("4. Redistribution.", f"{boiler}\n\n4. Redistribution."), ref)
    # the template of the appendix replaced by the copyright line of the crate (windows-rs, zerocopy)
    own = apache.replace("Copyright [yyyy] [name of copyright owner]", "Copyright (c) Microsoft Corporation.")
    assert cl.only_apache(own, ref) and cl.copyrights(own, ref) == ["Copyright (c) Microsoft Corporation."]
    # only the Apache text: its boilerplate notice at the top and no appendix (pyo3) is still it; with the MIT licence
    # and notices beside it (libm) or with the LLVM exception it is more
    notice = ('Copyright (c) 2017-present PyO3 Project and Contributors\n\nLicensed under the Apache License, Version 2.0 '
              '(the "License"); you may not use this file except in compliance with the License. You may obtain a copy '
              'of the License at\n\n    http://www.apache.org/licenses/LICENSE-2.0\n\nUnless required by applicable law '
              'or agreed to in writing, software distributed under the License is distributed on an "AS IS" BASIS, '
              'WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. See the License for the specific '
              'language governing permissions and limitations under the License.\n\n')
    pyo3 = notice + apache.split("END OF TERMS AND CONDITIONS")[0]
    assert cl.only_apache(apache, ref) and cl.only_apache(pyo3, ref)
    pyo3_entry = cl.entry({"name": "pyo3", "version": "0.22.6", "licence": "MIT OR Apache-2.0"}, [("LICENSE-APACHE", pyo3)],
                          ref)
    assert ("--- LICENSE-APACHE: the Apache License 2.0 (Apache-2.0.txt of this folder)\n    Copyright (c) 2017-present "
            "PyO3 Project and Contributors\n") in pyo3_entry
    libm = f"rust-lang/libm as a whole is available for use under the MIT license:\n\n{cl.MIT}\n\n{apache}\n" \
           "Portions of this software are derived from third-party works: musl libc, Copyright 2005-2020 Rich Felker"
    assert not cl.only_apache(libm, ref) and not cl.only_apache("MIT", ref)
    assert not cl.only_apache(apache + "\n---- LLVM Exceptions to the Apache 2.0 License ----\n" + "As an exception, "
                              "if, as a result of your compiling your source code, portions of this Software are embedded "
                              "into an Object form of such source code, you may redistribute such embedded portions in "
                              "such Object form without complying with the conditions of Sections 4(a), 4(b) and 4(d) of "
                              "the License. In addition, if you combine or link compiled forms of this Software with "
                              "software that is licensed under the GPLv2 ...", ref)
    assert cl.entry({"name": "libm", "version": "0.2.16", "licence": "MIT"}, [("LICENSE.txt", libm)], ref).endswith(
        "Rich Felker\n") and "Apache-2.0.txt of this folder" not in cl.entry(
        {"name": "libm", "version": "0.2.16", "licence": "MIT"}, [("LICENSE.txt", libm)], ref)
    # the notices that SOURCE_NOTICES names in the comments of the source (pyo3: the MIT licence of rust-cpython; libm:
    # Sun, FreeBSD, CORE-MATH), each once; the build stops when its files hold none
    assert set(cl.SOURCE_NOTICES) == {"pyo3", "libm", "lexical-parse-float", "lexical-util", "memoffset"}
    sun = ("/*\n * ====\n * Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.\n *\n * Permission to use, "
           "copy, modify, and distribute this\n * software is freely granted, provided that this notice\n * is preserved."
           "\n * ====\n */\n/* acos(x)\n * Method: ...\n */\nfn acos() {}\n")
    core = "/* SPDX-License-Identifier: MIT */\n/* origin: core-math\n * Copyright (c) 2022 Alexei Sibidanov.\n */\nfn cbrt() {}\n"
    bsd = ("// origin: FreeBSD s_exp2.c */\n//-\n// Copyright (c) 2005 David Schultz\n// All rights reserved.\n//\n"
           "// Redistribution and use ...\n\nuse super::x;\n")

    def crate(name, members):
        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w:gz") as tar:
            for rel, body in members.items():
                data = body.encode()
                info = tarfile.TarInfo(f"{name}-1.0.0/{rel}")
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))
        return buf.getvalue()

    libm = crate("libm", {"src/math/acos.rs": sun, "src/math/asin.rs": sun.replace("acos", "asin"),
                          "src/math/cbrt.rs": core, "src/math/exp2.rs": bsd, "src/lib.rs": "// Copyright 2018 Jorge"})
    notes = cl.source_notices(libm, "libm", "1.0.0")
    assert [rel for rel, _ in notes] == ["src/math/acos.rs", "src/math/cbrt.rs", "src/math/exp2.rs"]
    assert notes[0][1] == sun.split("/* acos")[0].rstrip("\n") and "Method" not in notes[0][1]
    assert notes[1][1] == core.split("fn cbrt")[0].rstrip("\n")
    assert notes[2][1] == "//-\n// Copyright (c) 2005 David Schultz\n// All rights reserved.\n//\n// Redistribution and use ..."
    assert cl.source_notices(libm, "other", "1.0.0") == []
    with pytest.raises(SystemExit, match="no notice in the comments"):
        cl.source_notices(crate("pyo3", {"src/buffer.rs": "fn buffer() {}", "src/lib.rs": "// Copyright 2017 X"}),
                          "pyo3", "1.0.0")
    # the comments as the compiler reads them: a "/*" in a // comment or in a string opens none, a // licence goes on
    # in paragraphs after blank lines (not into a doc comment), a /* */ comment is whole without a "*" on each line
    # and nests in Rust; a copyright in a line with code, or a /* */ comment with one that shares a line with code,
    # stops the build
    assert cl.comment_notices("// see a/*b\n// Copyright 2020 Foo\n// Permission is granted.\nfn x() {}\n/* x */") == [
        "// Copyright 2020 Foo\n// Permission is granted."]
    assert cl.comment_notices('let s = "/*\\"";\n// Copyright 2020 Foo\n// MIT\nfn y() {}\n// */') == [
        "// Copyright 2020 Foo\n// MIT"]
    lru = ("// Copyright (c) 2016 Jerome Froelich\n\n// Permission is hereby granted, free of charge, ...\n// copies of "
           "the Software.\n\n// THE SOFTWARE IS PROVIDED \"AS IS\" ...\n\n// A cache of entries.\n\n//! An LRU cache."
           "\n\nuse std::x;\n")
    assert cl.comment_notices(lru) == [lru.split("\n\n// A cache")[0]]
    assert cl.comment_notices("/*\nCopyright (c) 2020 Foo\n\nPermission to use ...\n*/\nfn z() {}") == [
        "/*\nCopyright (c) 2020 Foo\n\nPermission to use ...\n*/"]
    assert cl.comment_notices("/* a /* b */\nCopyright 2020 Foo */\nfn q() {}") == [
        "/* a /* b */\nCopyright 2020 Foo */"]
    # strings over the ends of lines (also raw strings, without escapes) and character literals with a quote hide a
    # "/*"; a zlib licence goes on in its numbered conditions; /* */ comments that share a line make one notice
    assert cl.comment_notices('const H: &str = "\n/* generated by foo\n";\n// Copyright 2020 Foo\n// MIT licence\n'
                              "fn f() { secret(); }\nconst X: u32 = 1; /* 0x1 */\n") == ["// Copyright 2020 Foo\n// MIT licence"]
    assert cl.comment_notices('let s = r#"\n/* x " y\n"#;\nlet t = r"\\";\n// Copyright 2020 Foo\nfn f() {}\n') == [
        "// Copyright 2020 Foo"]
    assert cl.comment_notices("let q = '\"'; let b = b'\"'; let s = \"/*\";\n// Copyright 2020 X\n// MIT\nfn f() {}\n") == [
        "// Copyright 2020 X\n// MIT"]
    zlib = ("// Copyright (c) 2020 X\n\n// 1. The origin of this software must not be misrepresented.\n\n// 2. Altered "
            "source versions must be plainly marked as such.\n\nfn f() {}\n")
    assert cl.comment_notices(zlib) == [zlib.split("\n\nfn")[0]]
    assert cl.comment_notices("/* a\n*/ /* Copyright 2020 X\n Permission ... preserved.\n*/\nfn f() {}") == [
        "/* a\n*/ /* Copyright 2020 X\n Permission ... preserved.\n*/"]
    assert cl.comment_notices("/* a\n*/ /* b\n*/ /* Copyright 2020 X\n Permission ... preserved.\n*/\nfn f() {}") == [
        "/* a\n*/ /* b\n*/ /* Copyright 2020 X\n Permission ... preserved.\n*/"]
    # also raw C strings of Rust (cr"..."), a character literal with a longer escape or the escaped quote, a // comment
    # of C that goes on over a backslash at the end of its line and a raw string of C++
    hidden = 'const H: &str = "\n/* x\n";\n// Copyright 2020 X\nfn f() {}\n// */\n'
    for code in ('let a = cr"\\";\n', 'let a = cr#"\\"#;\n', "let q = ['\\u{22}','\"'];\n",
                 "matches!(c, '\\x7f'|'\"');\n", "let q = ['\\u{10_FFFF}','\"'];\n"):
        assert cl.comment_notices(code + hidden) == ["// Copyright 2020 X"], code
    assert cl.comment_notices("let d = '\\\"'; let s = \"/*\";\n// Copyright 2020 X\n// MIT\nfn f() {}\n") == [
        "// Copyright 2020 X\n// MIT"]
    for code in ("// a \\\n/* x\nint s;\n", "// a \\\n b \\\n/* x\nint s;\n", "// a \\  \n/* x\nint s;\n",
                 "// a \\ \n b \\ \n/* x\nint s;\n",
                 "char q[] = {'\\042','\"'};\nchar *h = \"\\\n/* x\\\n\";\n",
                 "char q[] = {'\\x7','\"'};\nchar *h = \"\\\n/* x\\\n\";\n",
                 "char16_t q[] = {u'\\u00e9','\"'};\nchar *h = \"\\\n/* x\\\n\";\n",
                 'const char *s = R"(a"b)";\nconst char *h = "\n/* x\n";\n', 'const char *s = R"(\n/* y " \\\n)";\n',
                 'const char *s = R"x(a)" \\ )x";\nconst char *h = "\n/* x\n";\n', 'auto s = u8R"(a"b)";\nauto t = "/*";\n',
                 'auto s = LR"(a"b)";\nauto t = "/*";\n', 'f(ABR"(a");\n'):
        assert cl.comment_notices(code + "/* Copyright 2020 X */\nint f;\n", rust=False) == ["/* Copyright 2020 X */"], code
    with pytest.raises(SystemExit, match="in a line with code"):              # Rust: a // comment ends with its line
        cl.comment_notices("// a \\\n/* x */ fn s() {} /* Copyright 2020 X */\nfn f() {}\n")
    with pytest.raises(SystemExit, match="string runs to the end"):          # no raw strings of Rust in C
        cl.comment_notices('x = r"\\";\n/* Copyright 2020 X */\nint f;\n', rust=False)
    # a BSD licence with the clause of the acknowledgement in // paragraphs is whole; an SPDX line, a doc comment with
    # "as is possible" and a notice of its own next to the notice do not read as more of it
    bsd4 = ("// Copyright (c) 1990 The Regents\n// All rights reserved.\n\n// Redistribution and use ... provided that the "
            "following conditions are met:\n\n// 3. All advertising materials mentioning features or use of this software "
            "must display the following acknowledgement: This product includes software developed by the University."
            "\n\n// 4. Neither the name of the University nor ... without specific prior written permission.\n\n// THIS "
            "SOFTWARE IS PROVIDED BY THE REGENTS ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES ...\n\nfn f() {}\n")
    assert cl.comment_notices(bsd4) == [bsd4.split("\n\nfn f")[0]]
    assert cl.comment_notices("// SPDX-License-Identifier: MIT OR Apache-2.0\n\n// Copyright 2020 X\nfn f() {}\n") == [
        "// SPDX-License-Identifier: MIT OR Apache-2.0\n\n// Copyright 2020 X"]
    assert cl.comment_notices("/* Copyright 2020 X */\n\n/* SPDX-License-Identifier: GPL-2.0-only */\nfn f() {}\n") == [
        "/* Copyright 2020 X */\n\n/* SPDX-License-Identifier: GPL-2.0-only */"]
    assert cl.comment_notices("// Copyright 2020 X\n// MIT\n\n/// avoiding UB as much as is possible.\nfn f() {}\n") == [
        "// Copyright 2020 X\n// MIT"]
    assert cl.comment_notices("// Copyright 2020 X\n// MIT\n\n// A helper.\n\n//! The crate, licensed as its README says.\n"
                              "fn f() {}\n") == ["// Copyright 2020 X\n// MIT"]       # a doc comment further away
    assert cl.comment_notices("/* Copyright (c) 2005 A\n * Permission ...\n */\n/* Copyright (c) 2007 B */\nfn f() {}\n") == [
        "/* Copyright (c) 2005 A\n * Permission ...\n */", "/* Copyright (c) 2007 B */"]
    # an SPDX paragraph between two notices goes with the first; one further away is no licence text
    assert cl.comment_notices("/* Copyright 2020 A */\n\n// SPDX-License-Identifier: MIT\n\n// Copyright 2021 B\n"
                              "fn f() {}\n") == ["/* Copyright 2020 A */\n\n// SPDX-License-Identifier: MIT",
                                                 "// Copyright 2021 B"]
    assert cl.comment_notices("// Copyright 2020 X\n\n// Helpers.\n\n// SPDX-License-Identifier: MIT\nfn f() {}\n") == [
        "// Copyright 2020 X"]
    # it stops for a copyright in code (also in a string), an open string or comment at the end, and licence text in a
    # paragraph of comments above or below the notice, over blank lines (it may go on there, also into the nearest doc
    # comment): its notices are then written into HAND
    split_sun = ("/* Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved. */\n\n/* Developed at SunPro, a Sun "
           "Microsystems, Inc. business. */\n\n/* Permission to use, copy, modify, and distribute this software is "
           "freely granted, provided that this notice is preserved. */\nfn f() {}\n")
    for bad, why in (("fn a() {} // Copyright 2020 Foo", "in a line with code"),
                     ('let s = "Copyright 2020";', "in a line with code"),
                     ('let s = "\n// Copyright 2020 X\n";\n', "in a line with code"),
                     ("fn a() { /*\n Copyright 2020 Foo\n */ }", "shares a line with code"),
                     ('let s = "abc\n// Copyright 2020 X\n', "string runs to the end"),
                     ("/* Copyright 2020 X\n", "comment runs to the end"),
                     ("// Permission is hereby granted, free of charge ...\n// ... SOFTWARE.\n//\n// Copyright (c) 2016 "
                      "Foo\nfn f() {}\n", "may go on at line 2"),
                     ("/* Copyright 2020 X */\n/* Redistribution and use ... are permitted */\nfn f() {}", "may go on"),
                     ("// Copyright (c) 2016 Foo\n// Permission is hereby granted ...\n\n//! Licensed under MIT ...\n\n"
                      "use std::x;\n", "may go on at line 4"),
                     (split_sun, "may go on at line 5 .*: write the notices of the file into HAND of installer/crate_lic"),
                     (bsd4.replace("acknowledgement:", "words:"), "may go on at line 8"),
                     ("// Copyright 2020 X\n\n/* provided 'as-is' */\nfn f() {}\n", "may go on at line 3"),
                     ("// Copyright 2020 X\n\n/* PROVIDED AS IS */\nfn f() {}\n", "may go on at line 3"),
                     ("// Copyright 2020 X\n\n// Helpers.\n\n////////\n// Permission is hereby granted ...\n////////\n\n"
                      "fn f() {}\n", "may go on at line 5"),
                     ("// Copyright 2020 X\n\n// Helpers.\n\n/// Doc.\n// Permission is hereby granted ...\n\nfn f() {}\n",
                      "may go on at line 5"),
                     ("// Copyright 2020 X\n\n// Helpers.\n\n//// Permission is hereby granted ...\n\nfn f() {}\n",
                      "may go on at line 5"),
                     ("// SPDX-License-Identifier: BSD-3-Clause\n// origin: foo\n\n// Copyright 2020 X\nfn f() {}\n",
                      "may go on at line 2")):
        with pytest.raises(SystemExit, match=why):
            cl.comment_notices(bad)
    # C: its /* */ comments do not nest (source_notices reads .rs as Rust, any other file as C)
    with pytest.raises(SystemExit, match="in a line with code"):
        cl.comment_notices("/* a /* b */\nCopyright 2020 Foo */\nint q;", rust=False)
    monkeypatch.setitem(cl.SOURCE_NOTICES, "cc", ("src/*.c", "src/*.rs"))
    assert cl.source_notices(crate("cc", {"src/a.c": "/* a /* b */\n/* Copyright 2020 X\n Permission ... */\nint f;\n",
                                          "src/b.rs": "/* a /* b */\nCopyright 2020 Y */\nfn f() {}\n"}), "cc", "1.0.0") == [
        ("src/a.c", "/* Copyright 2020 X\n Permission ... */"), ("src/b.rs", "/* a /* b */\nCopyright 2020 Y */")]
    with pytest.raises(SystemExit, match="pyo3 1.0.0, src/buffer.rs: a copyright in a line with code"):
        cl.source_notices(crate("pyo3", {"src/buffer.rs": "fn b() {} // (c) 2017 X"}), "pyo3", "1.0.0")
    # HAND: the notices of a file written by hand (for that version of the crate) stand for its scan; a name in it of
    # no file that SOURCE_NOTICES reads stops the build
    split_crate = crate("libm", {"src/math/a.rs": split_sun, "src/math/b.rs": "/* Copyright 2020 Y */\nfn g() {}\n"})
    with pytest.raises(SystemExit, match="libm 1.0.0, src/math/a.rs: the notice .* may go on at line 5"):
        cl.source_notices(split_crate, "libm", "1.0.0")
    monkeypatch.setitem(cl.HAND, ("libm", "1.0.0", "src/math/a.rs"), ("/* Copyright (C) 1993 by Sun ... */",))
    monkeypatch.setitem(cl.HAND, ("libm", "0.9.0", "src/math/x.rs"), ("of another version",))
    assert cl.source_notices(split_crate, "libm", "1.0.0") == [("src/math/a.rs", "/* Copyright (C) 1993 by Sun ... */"),
                                                         ("src/math/b.rs", "/* Copyright 2020 Y */")]
    monkeypatch.setitem(cl.HAND, ("libm", "1.0.0", "src/math/a.rs"), ())
    assert cl.source_notices(split_crate, "libm", "1.0.0") == [("src/math/b.rs", "/* Copyright 2020 Y */")]
    monkeypatch.setitem(cl.HAND, ("libm", "1.0.0", "src/math/b.rs"), ("/* Copyright Y */",))
    with pytest.raises(SystemExit, match="libm 1.0.0, src/math/b.rs: HAND of installer/crate_licences.py names it, but "
                                         "the scan reads it whole: remove the entry"):
        cl.source_notices(split_crate, "libm", "1.0.0")
    monkeypatch.delitem(cl.HAND, ("libm", "1.0.0", "src/math/b.rs"))
    for rel, of in (("src/c.rs", "libm"), ("src/lib.rs", "libm"), ("src/c.rs", "other")):
        monkeypatch.setitem(cl.HAND, (of, "1.0.0", rel), ("x",))
        with pytest.raises(SystemExit, match=f"{of} 1.0.0: HAND of installer/crate_licences.py names {rel}, which is no"):
            cl.source_notices(crate(of, {"src/math/a.rs": "", "src/lib.rs": "", "src/c.rs": ""}) if of == "other" else
                              split_crate, of, "1.0.0")
        monkeypatch.delitem(cl.HAND, (of, "1.0.0", rel))
    # no licence file: the MIT licence with its authors stands for its own, then the notices of others' code
    noted = cl.entry({"name": "libm", "version": "1.0.0", "licence": "MIT"}, [], ref, notes)
    assert noted.startswith("=== libm 1.0.0: MIT\n--- (the crate brings no licence file; the MIT licence)\n"
                            "Copyright (c) the authors of libm\n\nPermission is hereby granted")
    assert noted.index("Permission is hereby granted") < noted.index(
        "--- src/math/acos.rs: a notice in the comments of its source\n/*\n")
    # a licence is filled in only when MIT can be chosen (or it is the Apache-2.0 alone); else the build stops
    for lic in ("Apache-2.0 WITH LLVM-exception OR Apache-2.0 OR MIT", "(MIT OR Apache-2.0)", "MIT/Apache-2.0"):
        assert "--- (the crate brings no licence file; the MIT licence)" in cl.entry(
            {"name": "w", "version": "1", "licence": lic}, [], ref)
    assert "the Apache License 2.0, Apache-2.0.txt of this folder" in cl.entry(
        {"name": "w", "version": "1", "licence": "Apache-2.0"}, [], ref)
    for lic in ("", "MIT-0", "BSD-3-Clause AND MIT", "BSD-3-Clause", "(MIT OR Apache-2.0) AND Unicode-3.0"):
        with pytest.raises(SystemExit, match="cannot be filled in: write its licence text into HAND"):
            cl.entry({"name": "w", "version": "1", "licence": lic}, [], ref)
    monkeypatch.setitem(cl.HAND, ("w", "1", ""), ("Copyright 2020 W\n\nUnicode ...", "MIT ..."))
    assert cl.entry({"name": "w", "version": "1", "licence": "(MIT OR Apache-2.0) AND Unicode-3.0"}, [], ref).endswith(
        "--- (the crate brings no licence file; its licence from HAND of installer/crate_licences.py)\nCopyright 2020 W"
        "\n\nUnicode ...\n\nMIT ...\n")
    assert "authors of w" in cl.entry({"name": "w", "version": "2", "licence": "MIT"}, [], ref)
    with pytest.raises(SystemExit, match="holds a licence for it, but the crate brings licence files: remove the entry"):
        cl.entry({"name": "w", "version": "1", "licence": "MIT"}, [("LICENSE", "MIT")], ref)
    monkeypatch.setitem(cl.HAND, ("w", "1", ""), (" ",))
    with pytest.raises(SystemExit, match="its licence in HAND of installer/crate_licences.py is empty"):
        cl.entry({"name": "w", "version": "1", "licence": "MIT"}, [], ref)
    c = bx.cargo_crates(sbom)[0]
    text = cl.entry(c, files, ref)
    assert text.startswith("=== a 1.0.0: MIT OR Apache-2.0\n    authors: Ann\n")
    assert "--- LICENSE-APACHE: the Apache License 2.0 (Apache-2.0.txt of this folder)" in text and apache[:2000] not in text
    assert "Copyright (c) 2024 Ann\nPermission ..." in text and "--- c_src/lib/LICENSE\nCopyright (c) Vendored" in text
    bare = cl.entry(c, [], ref)
    assert "Copyright (c) the authors of a: Ann" in bare and "Permission is hereby granted" in bare
    with pytest.raises(SystemExit, match="SHA-256"):          # a download that is not the crate of the SBOM
        cl.fetch("a", "1.0.0", "00" * 32, tmp_path) if (tmp_path / "a-1.0.0.crate").write_bytes(b"x") else None
    # a crate of git: its licence files (the tree of the commit of the SBOM on GitHub, as those of a crate); the build
    # stops for another host, no commit, a tree too large for the API or no licence file
    asked = []
    blobs = [{"path": p, "type": "blob", "size": 40} for p in ("Cargo.toml", "LICENSE", "src/lib.rs", "vendor/x/COPYING",
                                                              "tests/LICENSE", "AUTHORS")]
    tree = {"tree": blobs, "truncated": False}
    raw = "https://raw.githubusercontent.com/o/g/" + "1" * 40 + "/"
    texts = {"LICENSE": b"MIT License\r\n\r\nCopyright (c) 2026 Gus\r\n", "vendor/x/COPYING": b"Copyright (c) Vendor",
             "AUTHORS": b"Gus", "Cargo.toml": b'[package]\nname = "g"\n'}

    def get(url):
        asked.append(url)
        if url == "https://api.github.com/repos/o/g/git/trees/" + "1" * 40 + "?recursive=1":
            return json.dumps(tree).encode()
        if url.startswith(raw) and url[len(raw):] in texts:
            return texts[url[len(raw):]]
        raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)

    g = bx.cargo_crates(sbom)[1]
    old, cl.get = cl.get, get
    try:
        assert cl.git_licence_files(g) == [("LICENSE", "MIT License\n\nCopyright (c) 2026 Gus"),
                                           ("vendor/x/COPYING", "Copyright (c) Vendor")]
        assert asked[0].startswith("https://api.github.com/") and raw + "src/lib.rs" not in asked
        assert raw + "tests/LICENSE" not in asked
        for bad in (("https://gitlab.com/o/g", "1" * 40), ("https://github.com/o/g", "")):
            with pytest.raises(SystemExit, match="crate of git without"):
                cl.git_licence_files({**g, "git": bad})
        tree["truncated"] = True
        with pytest.raises(SystemExit, match="too large"):
            cl.git_licence_files(g)
        tree.update(truncated=False, tree=[b for b in blobs if b["path"] in ("Cargo.toml", "src/lib.rs", "AUTHORS")])
        with pytest.raises(SystemExit, match="no licence file"):
            cl.git_licence_files(g)
        # a workspace: the files of the folder of the crate (its Cargo.toml) and of the top, not of the other crates; a
        # link is read where it leads in the tree; a name is quoted in the URL
        work = {"Cargo.toml": b'[workspace]\nmembers = ["crates/*"]\n', "LICENSE-APACHE": b"Apache top",
                "crates/g/Cargo.toml": b'[package]\nname = "g"\n', "crates/g/LICENSE-MIT": b"MIT of g",
                "crates/g/LICENSE-APACHE": b"../../LICENSE-APACHE", "crates/g/LICENSE THIRD PARTY": b"third party",
                "crates/h/Cargo.toml": b'[package]\nname = "h"\n', "crates/h/LICENSE": b"MIT of h",
                "crates/g/inner/Cargo.toml": b'[package]\nname = "inner"\n', "crates/g/inner/LICENSE": b"MIT of inner",
                "crates/h/broken.toml": b"[package"}
        texts.clear()
        texts.update({k.replace(" ", "%20"): v for k, v in work.items()})
        tree["tree"] = [{"path": k, "type": "blob", "size": len(v), "mode": "120000" if k == "crates/g/LICENSE-APACHE"
                         else "100644"} for k, v in work.items()]
        assert cl.git_licence_files(g) == [("LICENSE-APACHE", "Apache top"), ("crates/g/LICENSE THIRD PARTY", "third party"),
                                           ("crates/g/LICENSE-APACHE", "Apache top"), ("crates/g/LICENSE-MIT", "MIT of g")]
        assert raw + "crates/g/LICENSE%20THIRD%20PARTY" in asked and raw + "crates/h/LICENSE" not in asked
        # a link out of the tree, a submodule of the crate, no or two Cargo.toml files of the crate stop the build
        texts["crates/g/LICENSE-APACHE"] = b"../../../elsewhere/LICENSE"
        with pytest.raises(SystemExit, match="links to"):
            cl.git_licence_files(g)
        texts["crates/g/LICENSE-APACHE"] = b"../../LICENSE-APACHE"
        tree["tree"].append({"path": "crates/g/vendor/lib", "type": "commit"})
        with pytest.raises(SystemExit, match="submodule"):
            cl.git_licence_files(g)
        tree["tree"][-1] = {"path": "crates/h/vendor/lib", "type": "commit"}             # of another crate: not its own
        assert len(cl.git_licence_files(g)) == 4
        # the source files of the crate that SOURCE_NOTICES names, read from the tree and scanned as those of a crate of
        # crates.io (HAND for a file whose scan stops; not the files of another crate)
        source = {"crates/g/src/a.rs": b"// Copyright 2020 A\n// MIT\nfn a() {}\n", "crates/g/src/b.rs": b"fn b() {}\n",
                  "crates/h/src/a.rs": b"// Copyright 2020 H\nfn h() {}\n"}
        texts.update(source)
        tree["tree"] += [{"path": k, "type": "blob", "size": len(v), "mode": "100644"} for k, v in source.items()]
        monkeypatch.setitem(cl.SOURCE_NOTICES, "g", ("src/*.rs",))
        notes = []
        assert len(cl.git_licence_files(g, notes)) == 4 and notes == [("src/a.rs", "// Copyright 2020 A\n// MIT")]
        assert cl.crate_texts(g, None) == (cl.git_licence_files(g), notes)
        texts["crates/g/src/a.rs"] = b"fn a() {} // Copyright 2020 A\n"
        with pytest.raises(SystemExit, match="g 0.1.0, src/a.rs: a copyright in a line with code"):
            cl.git_licence_files(g, [])
        monkeypatch.setitem(cl.HAND, ("g", "0.1.0", "src/a.rs"), ("// Copyright 2020 A",))
        monkeypatch.setitem(cl.HAND, ("g", "0.1.0", "src/c.rs"), ("// Copyright 2020 C",))
        with pytest.raises(SystemExit, match="g 0.1.0: HAND of installer/crate_licences.py names src/c.rs, which is no"):
            cl.git_licence_files(g, [])
        monkeypatch.delitem(cl.HAND, ("g", "0.1.0", "src/c.rs"))
        assert cl.crate_texts(g, None)[1] == [("src/a.rs", "// Copyright 2020 A")]
        # a licence the build cannot read (no licence file, a submodule, a link out of the tree): HAND "" holds it
        base = [t for t in tree["tree"] if "LICENSE" not in t["path"] and t.get("type") != "commit"]
        texts["crates/g/LICENSE-X"] = b"../../../out"
        module = {"path": "crates/g/vendor/lib", "type": "commit"}
        link = {"path": "crates/g/LICENSE-X", "type": "blob", "size": 9, "mode": "120000"}
        for extra, why in (([], "no licence file"), ([module], "submodule"), ([link], "links to")):
            tree["tree"] = base + extra
            with pytest.raises(SystemExit, match=why + r".*: write its licence text into HAND of installer/crate_licences"
                                                       r"\.py, key \('g', '0\.1\.0', ''\)"):
                cl.git_licence_files(g)
        monkeypatch.setitem(cl.HAND, ("g", "0.1.0", ""), ("MIT of g, by hand",))
        tree["tree"] = base + [module, link]
        assert cl.git_licence_files(g) == []
        assert cl.crate_texts(g, None) == ([], [("src/a.rs", "// Copyright 2020 A")])
        texts["crates/g/Cargo.toml"] = b'[package]\nname = "x"\n'
        with pytest.raises(SystemExit, match="0 Cargo.toml files of the crate"):
            cl.git_licence_files(g)
    finally:
        cl.get = old
    assert "its licence from HAND of installer/crate_licences.py)\nMIT of g, by hand" in cl.entry(g, [], ref)
    # HAND "" and no source read for notices: the repository is not read at all
    monkeypatch.delitem(cl.SOURCE_NOTICES, "g")
    monkeypatch.delitem(cl.HAND, ("g", "0.1.0", "src/a.rs"))
    monkeypatch.setattr(cl, "get", lambda url: pytest.fail(f"read {url}"))
    assert cl.crate_texts(g, None) == ([], [])
    monkeypatch.delitem(cl.HAND, ("g", "0.1.0", ""))
    entry = cl.entry(g, [("LICENSE", "MIT License")], ref)
    assert entry.startswith("=== g 0.1.0: MIT\n    authors: Gus\n    from git: https://github.com/o/g (commit 111")
