"""Security of the environment: external programs are never taken from the working folder or by a relative path, the
caches never live in a folder of a fixed name in the shared temporary folder, the install advice takes no command from a
project file, the MCP HTTP transport refuses clear text outside loopback, and the expression evaluator turns every bad
number into an ExpressionError."""
from __future__ import annotations

import json
import os
import stat
import subprocess
import sys
import tempfile
import threading
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from feab import modules
from feab.backends import EXE, find_tool, which

ROOT = Path(__file__).resolve().parents[1]
WIN = os.name == "nt"
UP = "." * 2 + os.sep                                     # a parent step, built so that no path is spelled out


def _program(folder: Path, name: str) -> Path:
    """An empty 'program' (executable on POSIX)."""
    folder.mkdir(parents=True, exist_ok=True)
    p = folder / name
    p.write_text("@echo off\r\necho planted\r\n" if name.endswith((".bat", ".cmd")) else "", encoding="ascii")
    if not WIN:
        p.chmod(0o755)
    return p


@pytest.fixture
def clean_private_temp():
    modules.private_temp.cache_clear()
    yield
    modules.private_temp.cache_clear()


# ------------------------------------------------------------------------------------------------ executables (N7)

def test_find_tool_never_takes_the_working_folder(tmp_path, monkeypatch):
    cwd = tmp_path / "project"
    for n in ("ccx.bat", "ccx.cmd", f"ccx_2.23{EXE}", f"ccx{EXE}", "ccx"):
        _program(cwd, n)
    _program(cwd / "rel", f"ccx{EXE}")
    empty = tmp_path / "empty"
    empty.mkdir()
    monkeypatch.chdir(cwd)
    monkeypatch.setenv("FEAB_CCX", "")
    monkeypatch.setenv("PATH", os.pathsep.join(["", ".", "rel", str(empty)]))   # empty, '.' and relative entries
    assert find_tool("FEAB_CCX", "no_such_tools_folder", ["x"], ("ccx_2.23", "ccx")) is None
    assert which("ccx") is None and which("ccx", scripts=True) is None
    monkeypatch.setenv("PATH", str(cwd))                  # the working folder named absolutely: skipped too
    assert which("ccx_2.23") is None and which("ccx") is None


def test_find_tool_returns_an_absolute_path_from_path(tmp_path, monkeypatch):
    bin_ = tmp_path / "bin"
    exe = _program(bin_, f"ccx{EXE}")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("FEAB_CCX", "")
    monkeypatch.setenv("PATH", str(bin_))
    got = find_tool("FEAB_CCX", "no_such_tools_folder", ["x"], ("ccx_2.23", "ccx"))
    assert got is not None and got.is_absolute() and got.resolve() == exe.resolve()


@pytest.mark.skipif(not WIN, reason="batch files and PATHEXT are Windows")
def test_a_batch_file_in_path_only_for_a_tool_that_is_one(tmp_path, monkeypatch):
    bin_ = tmp_path / "bin"
    _program(bin_, "ccx.bat")
    abaqus = _program(bin_, "abaqus.bat")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("PATH", str(bin_))
    monkeypatch.setenv("FEAB_CCX", "")
    monkeypatch.setenv("FEAB_ABAQUS", "")
    assert find_tool("FEAB_CCX", "no_such_tools_folder", ["ccx.exe"], ("ccx",)) is None
    got = find_tool("FEAB_ABAQUS", "no_such_tools_folder", ["abaqus.bat", "abaqus.exe"], ("abaqus",))
    assert got is not None and got.resolve() == abaqus.resolve()


def test_the_folder_above_feab_is_not_searched(tmp_path, monkeypatch):
    import feab.backends as backends
    from feab.backends.calculix.run import find_ccx
    feab_dir = tmp_path / "FEAB"
    feab_dir.mkdir()
    _program(tmp_path / "tools" / "calculix", f"ccx_spooles{EXE}")   # C:\tools\calculix beside C:\FEAB
    empty = tmp_path / "empty"
    empty.mkdir()
    monkeypatch.setattr(backends, "ROOT", feab_dir)
    monkeypatch.setenv("FEAB_CCX", "")
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "local"))
    monkeypatch.setenv("PATH", str(empty))
    monkeypatch.chdir(empty)
    assert find_ccx() is None


def test_an_environment_variable_gives_an_absolute_path(tmp_path, monkeypatch):
    _program(tmp_path, f"myccx{EXE}")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("FEAB_CCX", f"myccx{EXE}")
    got = find_tool("FEAB_CCX", "calculix", ["x"], ())
    assert got is not None and got.is_absolute()


@pytest.mark.skipif(not WIN, reason="taskkill is Windows")
def test_kill_tree_runs_taskkill_by_its_full_path(monkeypatch):
    from feab.app import runctl
    calls = []
    monkeypatch.setattr(runctl.subprocess, "run", lambda cmd, **kw: calls.append(cmd))
    proc = SimpleNamespace(pid=4242, poll=lambda: None, kill=lambda: None)
    runctl.kill_tree(proc)
    exe = calls[0][0]
    assert os.path.isabs(exe) and Path(exe).name.lower() == "taskkill.exe" and Path(exe).parent.name.lower() == "system32"
    monkeypatch.setenv("SystemRoot", "Windows")         # a relative SystemRoot is not used
    assert Path(runctl.taskkill()).is_absolute()


def test_git_is_not_taken_from_the_working_folder(tmp_path, monkeypatch):
    from feab.app import environment
    if not (ROOT / ".git").exists():
        pytest.skip("not a git working copy")
    cwd = tmp_path / "project"
    for n in ("git.exe", "git.bat", "git.cmd", "git"):
        _program(cwd, n)
    empty = tmp_path / "empty"
    empty.mkdir()
    calls = []
    monkeypatch.setattr(environment.subprocess, "run",
                        lambda cmd, **kw: calls.append((cmd, kw)) or SimpleNamespace(returncode=1, stdout=""))
    monkeypatch.chdir(cwd)
    monkeypatch.setenv("PATH", os.pathsep.join(["", ".", str(empty)]))
    assert environment._git_commit() is None and calls == []      # no git in PATH: no commit, nothing run
    git = _program(tmp_path / "bin", f"git{EXE}")
    monkeypatch.setenv("PATH", str(tmp_path / "bin"))
    environment._git_commit()
    assert calls and all(Path(c[0]).is_absolute() and Path(c[0]).resolve() == git.resolve() for c, _ in calls)
    assert all(Path(kw["cwd"]) == ROOT for _, kw in calls)     # started in the FEAB folder, not in the current one


def test_the_version_of_calculix_is_asked_outside_the_working_folder(tmp_path, monkeypatch):
    """`ccx -v` starts in the folder of ccx: the current folder (a project, the folder of an MCP client) comes before
    PATH in the DLL search of a Windows program."""
    from feab.backends.calculix import run
    exe = _program(tmp_path / "ccx", f"ccx{EXE}")
    seen = []
    monkeypatch.setattr(run.subprocess, "run",
                        lambda cmd, **kw: seen.append(kw) or SimpleNamespace(stdout=" Version 2.23\n", stderr=""))
    monkeypatch.chdir(_program(tmp_path / "project", "x.txt").parent)
    run._version.cache_clear()
    try:
        assert run.version_info(exe)["version"] == "2.23"
    finally:
        run._version.cache_clear()
    assert len(seen) == 1 and Path(seen[0]["cwd"]) == exe.parent


# ------------------------------------------------------------------------------------------------ caches (S6)

def test_the_cache_stays_in_localappdata(tmp_path, monkeypatch, clean_private_temp):
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "local"))
    assert modules.cache_root() == tmp_path / "local"


def test_without_a_home_the_cache_is_private_not_the_shared_temp(tmp_path, monkeypatch, clean_private_temp):
    shared = tmp_path / "shared"
    shared.mkdir()
    for v in ("LOCALAPPDATA", "XDG_CACHE_HOME", "HOMEDRIVE", "HOMEPATH"):
        monkeypatch.delenv(v, raising=False)
    monkeypatch.setenv("HOME", str(tmp_path / "no_home"))
    monkeypatch.setenv("USERPROFILE", str(tmp_path / "no_home"))
    monkeypatch.setattr(tempfile, "tempdir", str(shared))
    root = modules.cache_root()
    assert root is not None and root != shared and root.parent == shared and root.is_dir()
    if not WIN:
        assert root.name == f"feab-{os.getuid()}" and stat.S_IMODE(os.lstat(root).st_mode) == 0o700


@pytest.mark.skipif(WIN, reason="POSIX owners and modes")
def test_a_home_or_cache_folder_that_others_can_write_is_not_the_cache(tmp_path, monkeypatch, clean_private_temp):
    shared = tmp_path / "shared"
    shared.mkdir()
    os.chmod(shared, 0o777)                               # HOME=/tmp or XDG_CACHE_HOME=/tmp on a shared machine
    (tmp_path / "t").mkdir()
    monkeypatch.delenv("LOCALAPPDATA", raising=False)
    monkeypatch.setenv("HOME", str(shared))
    monkeypatch.setenv("XDG_CACHE_HOME", str(shared / "xdg"))
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path / "t"))
    root = modules.cache_root()
    assert root is not None and not root.is_relative_to(shared)


@pytest.mark.skipif(WIN, reason="POSIX owners and modes")
def test_a_home_folder_of_a_private_group_is_the_cache(tmp_path, monkeypatch, clean_private_temp):
    home = tmp_path / "home"
    home.mkdir()
    os.chmod(home, 0o775)                                 # umask 002: the group is the private group of the user
    monkeypatch.delenv("LOCALAPPDATA", raising=False)
    monkeypatch.delenv("XDG_CACHE_HOME", raising=False)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    monkeypatch.setattr(modules, "_private_group", lambda gid: True)
    monkeypatch.setattr(modules, "_has_acl", lambda p: False)
    assert modules.cache_root() == home / ".cache"
    monkeypatch.setattr(modules, "_has_acl", lambda p: True)        # an access list: others may write
    assert modules.cache_root() != home / ".cache"
    monkeypatch.setattr(modules, "_has_acl", lambda p: False)
    monkeypatch.setattr(modules, "_private_group", lambda gid: False)
    assert modules.cache_root() != home / ".cache"


def test_the_private_group_of_a_user(monkeypatch):
    groups = {7: SimpleNamespace(gr_name="alice", gr_mem=[]), 8: SimpleNamespace(gr_name="alice", gr_mem=["alice"]),
              9: SimpleNamespace(gr_name="alice", gr_mem=["bob"]), 10: SimpleNamespace(gr_name="users", gr_mem=[])}
    monkeypatch.setitem(sys.modules, "grp", SimpleNamespace(getgrgid=groups.__getitem__))
    monkeypatch.setitem(sys.modules, "pwd", SimpleNamespace(getpwuid=lambda uid: SimpleNamespace(pw_name="alice")))
    monkeypatch.setattr(os, "getuid", lambda: 1000, raising=False)
    for gid, private in ((7, True), (8, True), (9, False), (10, False), (11, False)):
        monkeypatch.setattr(os, "getgid", lambda gid=gid: gid, raising=False)
        assert modules._private_group(gid) is private, gid
    monkeypatch.setattr(os, "getgid", lambda: 99, raising=False)
    assert modules._private_group(7) is False                 # not the primary group of the user


@pytest.mark.skipif(WIN, reason="POSIX owners and modes")
@pytest.mark.parametrize("plant", ["open", "link"])
def test_a_planted_temp_folder_is_refused(tmp_path, monkeypatch, clean_private_temp, plant):
    shared = tmp_path / "shared"
    shared.mkdir()
    fixed = shared / f"feab-{os.getuid()}"
    if plant == "open":                                   # another user's folder would look the same to the check
        fixed.mkdir()
        fixed.chmod(0o777)
    else:
        (tmp_path / "elsewhere").mkdir(mode=0o700)
        fixed.symlink_to(tmp_path / "elsewhere")
    monkeypatch.setattr(tempfile, "tempdir", str(shared))
    got = modules.private_temp()
    assert got is not None and got != fixed and got.parent == shared
    assert stat.S_IMODE(os.lstat(got).st_mode) == 0o700 and modules.is_private(got) and not modules.is_private(fixed)


def test_the_numba_cache_falls_back_to_a_private_folder(tmp_path, monkeypatch):
    import feab.kernel as kernel
    blocked = tmp_path / "file"
    blocked.write_text("", encoding="ascii")              # mkdir below a file fails (a read-only home, a full quota)
    monkeypatch.setattr(kernel, "cache_root", lambda: blocked)
    monkeypatch.setattr(kernel, "private_temp", lambda: tmp_path / "private")
    assert kernel._numba_cache_dir() == tmp_path / "private" / "FEAB" / "numba_cache"
    monkeypatch.setattr(kernel, "private_temp", lambda: blocked)
    assert kernel._numba_cache_dir() is None              # nothing private: Numba's own places, no error at import
    monkeypatch.setattr(kernel, "cache_root", lambda: None)
    monkeypatch.setattr(kernel, "private_temp", lambda: None)
    assert kernel._numba_cache_dir() is None


def test_importing_the_kernel_without_a_home_uses_no_shared_cache(tmp_path):
    shared = tmp_path / "shared"
    shared.mkdir()
    env = {k: v for k, v in os.environ.items() if k not in ("LOCALAPPDATA", "XDG_CACHE_HOME", "NUMBA_CACHE_DIR",
                                                            "HOMEDRIVE", "HOMEPATH")}
    env.update(HOME=str(tmp_path / "no_home"), USERPROFILE=str(tmp_path / "no_home"), TMPDIR=str(shared),
               TEMP=str(shared), TMP=str(shared), PYTHONPATH=str(ROOT))
    r = subprocess.run([sys.executable, "-c", "import os, feab.kernel; print(os.environ['NUMBA_CACHE_DIR'])"],
                       capture_output=True, text=True, cwd=ROOT, env=env, timeout=120)
    assert r.returncode == 0, r.stderr
    got = Path(r.stdout.strip().splitlines()[-1])
    assert got != shared / "FEAB" / "numba_cache"
    assert got.parents[2] == shared and got.parents[1].name.startswith("feab-")


def test_settings_are_written_without_following_a_planted_link(tmp_path, monkeypatch):
    victim = tmp_path / "victim.txt"
    victim.write_text("keep", encoding="utf-8")
    file = tmp_path / "FEAB" / "modules.json"
    file.parent.mkdir()
    planted = file.with_suffix(f".{os.getpid()}.tmp")    # the name the old code wrote to
    try:
        planted.symlink_to(victim)
    except OSError:
        pytest.skip("no permission to make a symbolic link")
    monkeypatch.setattr(modules, "_settings_file", lambda: file)
    monkeypatch.delenv(modules.DISABLED_ENV, raising=False)
    modules.set_disabled(["feab-x"])
    assert victim.read_text(encoding="utf-8") == "keep"
    assert not file.is_symlink() and json.loads(file.read_text(encoding="utf-8")) == {"disabled": ["feab-x"]}
    assert sorted(p.name for p in file.parent.iterdir()) == sorted([file.name, planted.name])   # no temporary file left


def test_write_atomic_replaces_the_file(tmp_path):
    p = tmp_path / "a.json"
    modules.write_atomic(p, "1")
    modules.write_atomic(p, "2")
    assert p.read_text(encoding="utf-8") == "2" and [x.name for x in tmp_path.iterdir()] == ["a.json"]


@pytest.mark.skipif(sys.platform != "win32", reason="only Windows refuses to replace an open file")
def test_a_file_that_another_program_holds_for_a_moment_is_replaced(tmp_path):
    """The synchronisation of a folder and virus scanners open every new file: saving must not fail for that."""
    p = tmp_path / "a.json"
    modules.write_atomic(p, "1")
    held = open(p, encoding="utf-8")
    threading.Timer(0.3, held.close).start()
    modules.write_atomic(p, "2")
    assert p.read_text(encoding="utf-8") == "2"
    with open(p, encoding="utf-8"), pytest.raises(PermissionError):         # held all the time: the error, not an endless wait
        modules.replace_file(_new(tmp_path), p, patience=0.1)
    assert p.read_text(encoding="utf-8") == "2"


def _new(folder):
    f = folder / "new"
    f.write_text("3", encoding="utf-8")
    return f


def test_without_a_private_folder_there_is_no_catalog_cache_and_no_settings(monkeypatch):
    from feab.app import catalog
    monkeypatch.setattr(modules, "cache_root", lambda: None)
    monkeypatch.delenv(modules.DISABLED_ENV, raising=False)
    assert catalog._types_cache_file() is None
    assert modules.disabled() == frozenset()
    with pytest.raises(OSError, match=modules.DISABLED_ENV):
        modules.set_disabled(["feab-x"])


# ------------------------------------------------------------------------------------------------ install advice (N11, N15)

@pytest.mark.parametrize("package", [UP * 2 + "x", "evil; rm -rf ~", "feab-x" + os.sep + UP + "y", "FEAB-Space",
                                     "feab-no-such-module", "git+https://example.invalid/feab-x"])
def test_no_install_command_for_a_module_name_from_a_project(monkeypatch, package):
    monkeypatch.setattr(modules, "installed", lambda: ())
    text = modules.missing_text("the feature 'k'", package)
    assert "pip" not in text and "install -e" not in text and repr(package) in text


def test_an_install_command_for_a_module_that_comes_with_feab(monkeypatch):
    monkeypatch.setattr(modules, "installed", lambda: ())
    found = sorted(p for p in modules.MODULES_FOLDER.glob("feab-*") if (p / "pyproject.toml").is_file())
    if not found:
        pytest.skip("no module folders in this installation")
    text = modules.missing_text("the feature 'k'", found[0].name)
    assert f'-m pip install --no-deps -e "{found[0]}"' in text and "not installed" in text


def test_pip_commands_name_this_python_and_this_folder():
    from feab.mcp.__main__ import install_hint
    hint = install_hint()
    assert str(Path(sys.executable).parent) in hint and "-m pip install" in hint
    assert 'pip install "feab[' not in hint
    if (ROOT / "pyproject.toml").is_file():
        assert f'"{ROOT}[mcp]"' in hint


def test_the_pynastran_hint_names_no_missing_extra(monkeypatch):
    op2 = pytest.importorskip("feab_nastran.op2")
    monkeypatch.setitem(sys.modules, "pyNastran", None)           # as if it were not installed
    with pytest.raises(op2.PyNastranMissing, match="-m pip install pyNastran") as e:
        op2.pynastran()
    assert "feab[nastran]" not in str(e.value)


# ------------------------------------------------------------------------------------------------ MCP HTTP (S5, N14)

class _Server:
    def __init__(self):
        self.feab_host = SimpleNamespace(close=lambda: None)

    def streamable_http_app(self, transport_security, host):
        return "app"


@pytest.fixture
def mcp_main(monkeypatch):
    pytest.importorskip("mcp")
    pytest.importorskip("uvicorn")
    from feab.mcp import __main__ as m
    from feab.mcp import server
    runs = []
    monkeypatch.setattr(server, "build_server", lambda workdir=None, allow_dirs=(): _Server())
    monkeypatch.setattr("uvicorn.run", lambda app, **kw: runs.append(kw))
    monkeypatch.setenv("FEAB_MCP_TOKEN", "t" * 43)
    return m, runs


def test_http_outside_loopback_needs_tls(mcp_main, capsys):
    m, runs = mcp_main
    assert m.main(["--transport", "streamable-http", "--host", "0.0.0.0"]) == 2
    assert not runs and "--ssl-certfile" in capsys.readouterr().err


def test_http_outside_loopback_with_insecure_http_warns(mcp_main, capsys):
    m, runs = mcp_main
    assert m.main(["--transport", "streamable-http", "--host", "0.0.0.0", "--insecure-http"]) == 0
    assert runs and runs[0]["host"] == "0.0.0.0" and "ssl_certfile" not in runs[0]
    err = capsys.readouterr().err
    assert "unencrypted" in err and "reverse proxy" in err


def test_http_outside_loopback_with_certificate(mcp_main, tmp_path):
    m, runs = mcp_main
    cert, key = tmp_path / "cert.pem", tmp_path / "key.pem"
    cert.write_text("x", encoding="ascii")
    key.write_text("x", encoding="ascii")
    assert m.main(["--transport", "streamable-http", "--host", "0.0.0.0", "--ssl-certfile", str(cert),
                   "--ssl-keyfile", str(key)]) == 0
    assert runs[0]["ssl_certfile"] == str(cert) and runs[0]["ssl_keyfile"] == str(key)
    assert m.main(["--transport", "streamable-http", "--host", "0.0.0.0", "--ssl-keyfile", str(key)]) == 2
    assert m.main(["--transport", "streamable-http", "--host", "0.0.0.0", "--ssl-certfile", str(tmp_path / "no.pem")]) == 2
    assert len(runs) == 1


def test_http_on_loopback_stays_plain(mcp_main):
    m, runs = mcp_main
    assert m.main(["--transport", "streamable-http", "--host", "127.0.0.1"]) == 0
    assert runs[0]["host"] == "127.0.0.1" and "ssl_certfile" not in runs[0]


def test_token_on_the_command_line_and_no_token_warn(monkeypatch):
    from feab.mcp import __main__ as m
    monkeypatch.delenv("FEAB_MCP_TOKEN", raising=False)
    tok, note = m.http_token("127.0.0.1", "given", False)
    assert tok == "given" and "FEAB_MCP_TOKEN" in note and "command line" in note
    none, note = m.http_token("127.0.0.1", None, True)
    assert none is None and "other users" in note and "read and write" in note


# ------------------------------------------------------------------------------------------------ expressions

def test_a_huge_integer_is_an_expression_error():
    from feab.kernel.expression import ExpressionError, compile_expression, node_field
    big = "9" * 999
    with pytest.raises(ExpressionError, match="too large"):
        compile_expression(big)
    with pytest.raises(ExpressionError, match="too large"):
        node_field("x + " + "9" * 990, np.zeros((2, 3)))
    assert node_field("9" * 300 + " * 0 + x", np.ones((2, 3)))[0] == 1.0
