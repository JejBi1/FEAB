"""Security of the installation, the packaging and the job scripts (review 2026-12-22: V2, S1, S9, N4-N6, N12, N15,
SUP-8/10/12): release files only from git's tracked files, launchers with -I, private job folders on a cluster, pinned
downloads and versions, no path of the build machine in a setup. Nothing is installed or built."""
import hashlib
import importlib.util
import io
import os
import re
import shutil
import subprocess
import sys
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
