"""MCP server: the tools are generated from the session commands (one per command), they run a workflow through an
in-memory client, errors come back with their text, and the start imports no solver."""
import asyncio
import contextlib
import inspect
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from feab.app import Session
from feab.app import session as session_mod
from feab.mcp import tools

ROOT = Path(__file__).resolve().parents[1]


def _var_commands() -> set[str]:
    return {n for n, fn in session_mod._COMMANDS.items()
            if any(p.kind == p.VAR_KEYWORD for p in inspect.signature(fn).parameters.values())}


# ------------------------------------------------------------------------------------------------ generation (no SDK)

def test_every_command_is_a_tool():
    specs = tools.tool_specs()
    assert [s.name for s in specs] == [tools.PREFIX + c for c in Session.commands()]
    assert len(specs) >= 20
    for s in specs:
        assert s.description and s.command in Session.commands()


def test_free_field_commands_get_one_object_parameter():
    assert {"add_support", "add_load", "add_material", "add_selection", "set_settings", "add_analysis", "calculate",
            "set_frame", "set_mesh"} <= _var_commands()
    for spec in tools.tool_specs():
        if spec.command in _var_commands():
            assert spec.var is not None
            p = spec.params[-1]
            assert p.name == spec.var and not p.required and p.description
            assert f"`{spec.var}`" in spec.description
        else:
            assert spec.var is None
    load = next(s for s in tools.tool_specs() if s.command == "add_load")
    assert [p.name for p in load.params] == ["analysis", "case", "kind", "fields"]
    assert "feab_feature_kinds" in load.description
    assert load.split({"analysis": "A", "case": "C", "kind": "force", "fields": {"F": [1, 0, 0]}}) == \
        {"analysis": "A", "case": "C", "kind": "force", "F": [1, 0, 0]}
    with pytest.raises(ValueError, match="pass them directly"):
        load.split({"analysis": "A", "case": "C", "kind": "force", "fields": {"kind": "x"}})


def test_results_are_json_safe_and_compact():
    v = {"a": np.float64(1.0 / 3.0), "b": np.arange(3), "big": np.ones((50, 30)), "nan": float("nan"),
         "inf": float("inf"), "p": Path("x") / "y", "t": (1, 2), "c": 1 + 2j}
    out = json.loads(tools.to_text(v))
    assert out["a"] == pytest.approx(1 / 3, rel=1e-6) and len(str(out["a"])) <= 10
    assert out["b"] == [0, 1, 2]
    assert out["big"] == {"array": [50, 30], "dtype": "float64", "min": 1.0, "max": 1.0}
    assert out["nan"] is None and out["inf"] == "inf"
    assert out["t"] == [1, 2] and out["c"] == {"re": 1.0, "im": 2.0}
    assert tools.to_text(None) == "ok"
    assert len(json.loads(tools.to_text(list(range(tools.MAX_LIST + 3))))) == tools.MAX_LIST + 1


def test_schema_tool_knows_the_free_field_objects():
    for name in tools.schema_names():
        assert tools.schema_of(name)["type"] == "object"
    assert tools.schema_of("material")["properties"]["E"]["unit"] == "MPa"
    with pytest.raises(ValueError, match="unknown schema"):
        tools.schema_of("nonsense")


# ------------------------------------------------------------------------------------------------ server (SDK)

def _run(coro):
    return asyncio.run(coro)


async def _session(srv, fn):
    from mcp import Client
    async with Client(srv, mode="legacy") as c:
        return await fn(c)


def _server(tmp_path, **kw):
    pytest.importorskip("mcp")
    from feab.mcp.server import build_server
    return build_server(workdir=tmp_path / "work", **kw)


def test_server_lists_one_tool_per_command_with_typed_schemas(tmp_path):
    srv = _server(tmp_path)

    async def go(c):
        return {t.name: t for t in (await c.list_tools()).tools}
    listed = _run(_session(srv, go))
    assert set(listed) == {tools.PREFIX + c for c in Session.commands()} | {"feab_schema"}
    solve = listed["feab_solve"].input_schema
    assert solve["required"] == ["analysis"] and solve["properties"]["analysis"]["type"] == "string"
    assert listed["feab_set_memory_budget"].input_schema["properties"]["gb"]["type"] == "number"
    geo = listed["feab_set_geometry"].input_schema["properties"]
    assert geo["kind"] == {"default": "step", "type": "string"} and geo["boxes"]["type"] == "array"
    load = listed["feab_add_load"].input_schema
    assert load["properties"]["fields"]["type"] == "object" and "feab_feature_kinds" in load["properties"]["fields"]["description"]
    assert set(load["required"]) == {"analysis", "case", "kind"}
    assert "title" not in json.dumps(solve)                    # compact listing
    assert listed["feab_solve"].description == " ".join(inspect.getdoc(session_mod._COMMANDS["solve"]).split())


def test_a_new_command_appears_as_a_tool(tmp_path):
    @session_mod.command
    def zz_test_echo(self, text: str, times: int = 2) -> dict:
        """Echo a text (test command)."""
        return {"echo": text * times}
    try:
        assert any(s.name == "feab_zz_test_echo" for s in tools.tool_specs())
        srv = _server(tmp_path)

        async def go(c):
            names = [t.name for t in (await c.list_tools()).tools]
            r = await c.call_tool("feab_zz_test_echo", {"text": "ab", "times": 3})
            bad = await c.call_tool("feab_zz_test_echo", {"text": "ab", "times": "many"})
            return names, r, bad
        names, r, bad = _run(_session(srv, go))
        assert "feab_zz_test_echo" in names
        assert not r.is_error and json.loads(r.content[0].text) == {"echo": "ababab"}
        assert bad.is_error and "times" in bad.content[0].text
    finally:
        session_mod._COMMANDS.pop("zz_test_echo", None)
    assert not any(s.name == "feab_zz_test_echo" for s in tools.tool_specs())


def test_calculator_workflow_and_error_texts(tmp_path):
    srv = _server(tmp_path)

    async def go(c):
        kinds = await c.call_tool("feab_calculator_kinds", {})
        sec = await c.call_tool("feab_calculate", {"kind": "section", "fields": {"profile": "IPE 200"}})
        typo = await c.call_tool("feab_add_analysis", {"name": "A", "typo": 1})
        bad_type = await c.call_tool("feab_add_analysis", {"name": "A", "type": "nonsense"})
        bad_setting = await c.call_tool("feab_add_analysis", {"name": "A", "settings": {"typo": 1}})
        no_mat = await c.call_tool("feab_assign_material", {"part": "*", "material": "Nothing"})
        bad_calc = await c.call_tool("feab_calculate", {"kind": "section", "fields": {"profile": "IPE 200", "shape": "rect"}})
        schema = await c.call_tool("feab_schema", {"name": "selection"})
        return kinds, sec, typo, bad_type, bad_setting, no_mat, bad_calc, schema
    kinds, sec, typo, bad_type, bad_setting, no_mat, bad_calc, schema = _run(_session(srv, go))
    assert not kinds.is_error and "section" in json.loads(kinds.content[0].text)
    assert not sec.is_error
    out = json.loads(sec.content[0].text)
    assert out["ok"] and out["results"]["Iy"] == pytest.approx(1943e4, rel=0.01)     # EN 10365: Iy = 1943 cm^4
    assert typo.is_error and "typo" in typo.content[0].text
    assert bad_type.is_error and "unknown analysis type 'nonsense'" in bad_type.content[0].text
    assert bad_setting.is_error and "no setting" in bad_setting.content[0].text
    assert no_mat.is_error and "Nothing" in no_mat.content[0].text
    assert bad_calc.is_error and "exactly one of" in bad_calc.content[0].text
    assert not schema.is_error and "plane" in json.loads(schema.content[0].text)["properties"]


def test_one_command_at_a_time(tmp_path):
    srv = _server(tmp_path)
    from mcp.server.mcpserver.exceptions import ToolError
    host = srv.feab_host
    spec = next(s for s in tools.tool_specs() if s.command == "set_memory_budget")
    host.lock.acquire()
    host.running = "feab_solve"
    try:
        with pytest.raises(ToolError, match="busy: feab_solve"):
            host.call(spec, {"gb": 2.0})
    finally:
        host.lock.release()
    assert json.loads(host.call(spec, {"gb": 2.0})) == {"memory_budget_gb": 2.0}


READONLY = {"cancel", "check_setup", "status", "state", "project_graph", "summary", "analysis_types", "feature_kinds", "calculator_kinds",
            "calculate", "probe_curves", "bolt_curves", "list_meshes", "result_fields", "result_overview", "probe_point", "hotspots",
            "list_materials", "envelope", "path_results", "section_force", "error_estimate", "plasticity_assessment", "sine_assessment", "steel_check",
            "compare_materials", "mesh_quality",
            "reproducibility"}


def test_read_only_commands_are_marked_in_the_registry():
    own = {n for n, f in session_mod._COMMANDS.items() if f.__module__.startswith("feab.")}    # without the optional modules
    marked = {n for n in own if session_mod.is_readonly(n)}
    assert marked == READONLY
    assert all(s.readonly == (s.command in READONLY) for s in tools.tool_specs() if s.command in own)


def test_read_only_commands_answer_while_a_long_command_runs(tmp_path):
    srv = _server(tmp_path)
    host = srv.feab_host
    host.session.run("add_analysis", name="A", type="static")
    specs = {s.command: s for s in tools.tool_specs()}
    host.lock.acquire()
    host.running = "feab_solve"
    try:
        assert json.loads(host.call(specs["status"], {}))["analyses"]["A"]["type"] == "static"
        assert json.loads(host.call(specs["state"], {"analysis": "A"})) in ("needs_update", "input_missing")
        assert json.loads(host.call(specs["project_graph"], {}))["analyses"][0]["name"] == "A"
        assert "static" in json.loads(host.call(specs["analysis_types"], {}))["types"]
        assert "fixed" in json.loads(host.call(specs["feature_kinds"], {"domain": "support"}))
        assert "section" in json.loads(host.call(specs["calculator_kinds"], {}))
        from mcp.server.mcpserver.exceptions import ToolError
        with pytest.raises(ToolError, match="not solved"):                  # a read-only error is still a tool error
            host.call(specs["summary"], {"analysis": "A"})
        with pytest.raises(ToolError, match="busy"):
            host.call(specs["add_analysis"], {"name": "B"})
    finally:
        host.lock.release()

    async def go(c):
        return {t.name: t for t in (await c.list_tools()).tools}
    listed = _run(_session(srv, go))
    assert listed["feab_status"].annotations.read_only_hint is True
    assert listed["feab_schema"].annotations.read_only_hint is True
    assert listed["feab_solve"].annotations is None or not listed["feab_solve"].annotations.read_only_hint


@pytest.mark.slow
def test_static_cantilever_through_mcp(tmp_path):
    pytest.importorskip("gmsh")
    srv = _server(tmp_path)
    steps = [("feab_set_geometry", {"kind": "boxes", "boxes": [[0, 0, 0, 20, 20, 200]]}),
             ("feab_set_mesh", {"settings": {"size": 5.0}}),
             ("feab_add_material", {"name": "Steel", "props": {"E": 210000.0, "nu": 0.3}}),
             ("feab_add_selection", {"name": "Root", "rules": {"plane": {"point": [0, 0, 0], "normal": [0, 0, 1]}}}),
             ("feab_add_selection", {"name": "Tip", "rules": {"plane": {"point": [0, 0, 200], "normal": [0, 0, 1]}}}),
             ("feab_add_analysis", {"name": "Static"}),
             ("feab_add_support", {"analysis": "Static", "kind": "fixed", "fields": {"selection": "Root"}}),
             ("feab_add_load", {"analysis": "Static", "case": "Down", "kind": "force",
                                "fields": {"selection": "Tip", "F": [0, -100, 0]}})]

    async def go(c):
        for name, args in steps:
            r = await c.call_tool(name, args)
            assert not r.is_error, (name, r.content[0].text)
        solve = await c.call_tool("feab_solve", {"analysis": "Static"})
        graph = await c.call_tool("feab_project_graph", {})
        return solve, graph
    solve, graph = _run(_session(srv, go))
    assert not solve.is_error, solve.content[0].text
    case = json.loads(solve.content[0].text)["cases"]["Down"]
    E, nu, L, b = 210000.0, 0.3, 200.0, 20.0
    exact = 100 * L ** 3 / (3 * E * b ** 4 / 12) + 100 * L / (5 / 6 * E / (2 * (1 + nu)) * b * b)
    assert case["max_displacement_mm"] == pytest.approx(exact, rel=0.02)
    assert case["equilibrium"] < 1e-6
    card = json.loads(graph.content[0].text)["analyses"][0]
    assert card["state"] == "up_to_date"


# ------------------------------------------------------------------------------------------------ start

def _py(code: str, env: dict | None = None) -> subprocess.CompletedProcess:
    e = dict(os.environ, PYTHONPATH=str(ROOT) + os.pathsep + os.environ.get("PYTHONPATH", ""), **(env or {}))
    return subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, cwd=ROOT, env=e, timeout=120)


def test_start_is_fast_and_imports_no_solver():
    pytest.importorskip("mcp")
    r = _py("import json, sys, time\n"
            "t = time.perf_counter()\n"
            "from feab.mcp.server import build_server\n"
            "srv = build_server()\n"
            "heavy = [m for m in ('numba', 'gmsh', 'rslab', 'feab.kernel', 'feab.analyses', 'feab.discrete') if m in sys.modules]\n"
            "print(json.dumps({'s': time.perf_counter() - t, 'heavy': heavy}))\n")
    assert r.returncode == 0, r.stderr
    out = json.loads(r.stdout.strip().splitlines()[-1])
    assert out["heavy"] == []
    assert out["s"] < 20.0                  # ~3 s on a quiet machine (the SDK import); the limit is for a loaded one


def test_without_the_sdk_the_server_says_what_to_install():
    r = _py("import sys\nsys.modules['mcp'] = None\nfrom feab.mcp.__main__ import main\nsys.exit(main([]))\n")
    assert r.returncode == 3 and "not installed" in r.stderr and "-m pip install" in r.stderr and "[mcp]" in r.stderr
    assert 'pip install "feab[mcp]"' not in r.stderr          # FEAB is not on PyPI: the command names this FEAB folder


def test_http_outside_loopback_refuses_no_token(monkeypatch, capsys):
    from feab.mcp import __main__ as m
    monkeypatch.delenv("FEAB_MCP_TOKEN", raising=False)
    pytest.importorskip("mcp")
    assert m.main(["--transport", "streamable-http", "--host", "0.0.0.0", "--insecure-http", "--no-token"]) == 2
    assert "--no-token is refused" in capsys.readouterr().err
    assert m.main(["--transport", "streamable-http", "--host", "0.0.0.0", "--no-token"]) == 2       # no TLS either
    assert m.is_loopback("127.0.0.1") and m.is_loopback("::1") and m.is_loopback("localhost")
    assert not m.is_loopback("0.0.0.0") and not m.is_loopback("192.168.1.10")


def test_http_token_is_required_also_on_loopback(monkeypatch, tmp_path):
    from feab.mcp import __main__ as m
    monkeypatch.delenv("FEAB_MCP_TOKEN", raising=False)
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "local"))
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "xdg"))
    path = m.token_file()
    assert tmp_path in path.parents
    tok, note = m.http_token("127.0.0.1", None, False)                 # no token given: a new one in the user's token file
    assert len(tok) >= 40 and path.read_text(encoding="ascii").strip() == tok and str(path) in note
    if os.name != "nt":
        assert path.stat().st_mode & 0o777 == 0o600
    assert m.http_token("127.0.0.1", None, False)[0] == tok           # the next start reads the same token
    assert m.http_token("0.0.0.0", None, False)[0] == tok
    monkeypatch.setenv("FEAB_MCP_TOKEN", "from-env")
    assert m.http_token("127.0.0.1", None, False) == ("from-env", "")
    given, warn = m.http_token("127.0.0.1", "given", False)            # the command line goes first, with a warning
    assert given == "given" and "FEAB_MCP_TOKEN" in warn
    none, warn = m.http_token("localhost", None, True)
    assert none is None and "--no-token" in warn
    with pytest.raises(ValueError, match="not this computer"):
        m.http_token("192.168.1.10", None, True)


def test_http_outside_loopback_needs_tls_or_insecure_http(tmp_path):
    from feab.mcp import __main__ as m
    assert m.http_tls("127.0.0.1", None, None, False) == ({}, "")                   # loopback: plain HTTP as before
    with pytest.raises(ValueError, match="unencrypted"):
        m.http_tls("192.168.1.10", None, None, False)
    tls, warn = m.http_tls("192.168.1.10", None, None, True)
    assert tls == {} and "reverse proxy" in warn
    cert = tmp_path / "cert.pem"
    cert.write_text("x", encoding="ascii")
    tls = {"ssl_certfile": str(cert), "ssl_keyfile": str(cert)}
    assert m.http_tls("192.168.1.10", str(cert), str(cert), False) == (tls, "")
    with pytest.raises(ValueError, match="needs --ssl-certfile"):
        m.http_tls("192.168.1.10", None, str(cert), False)
    with pytest.raises(ValueError, match="no such file"):
        m.http_tls("192.168.1.10", str(tmp_path / "missing.pem"), None, False)


def test_bearer_token_is_checked():
    from feab.mcp.__main__ import BearerAuth
    seen = []

    async def app(scope, receive, send):
        seen.append(scope["path"])

    async def call(headers):
        sent = []

        async def send(msg):
            sent.append(msg)
        await BearerAuth(app, "secret")({"type": "http", "path": "/mcp", "headers": headers}, None, send)
        return sent
    sent = asyncio.run(call([(b"authorization", b"Bearer wrong")]))
    assert sent[0]["status"] == 401 and not seen
    asyncio.run(call([(b"authorization", b"Bearer secret")]))
    assert seen == ["/mcp"]


def test_docs_in_both_languages_have_the_same_sections_and_free_field_commands():
    heads = {}
    for lang in ("en", "cs"):
        text = (ROOT / "docs" / "mcp" / f"{lang}.md").read_text(encoding="utf-8")
        heads[lang] = [line for line in text.splitlines() if line.startswith("## ")]
        for cmd in _var_commands():
            assert f"`{cmd}`" in text, f"docs/mcp/{lang}.md does not name the free-field command {cmd}"
    assert len(heads["en"]) == len(heads["cs"]) == 5


def test_cli_has_the_mcp_command(monkeypatch):
    from feab import cli
    got = []
    monkeypatch.setattr("feab.mcp.__main__.main", lambda argv: got.append(argv) or 0)
    assert cli.main(["mcp", "--transport", "stdio"]) == 0
    assert got == [["--transport", "stdio"]]


def test_server_shutdown_closes_the_session_it_made_and_not_one_handed_in(tmp_path, monkeypatch):
    pytest.importorskip("mcp")
    import tempfile
    from feab.mcp.server import build_server
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    host = build_server().feab_host                # no workdir: the session is made at the first use, in a temporary folder
    wd = host.session.workdir
    assert wd.is_dir() and wd.parent == tmp_path
    host.close()
    assert not wd.exists()
    mine = Session(in_process=True)                # a session of the caller is not closed by the server
    other = build_server(session=mine).feab_host
    other.close()
    assert mine.workdir.is_dir()
    mine.close()
    assert not mine.workdir.exists()
    build_server().feab_host.close()               # nothing made, nothing to close


class _Gated:
    """A session whose commands wait for an event, to overlap calls of the host in several threads."""

    def __init__(self):
        import threading
        self.entered = {n: threading.Event() for n in ("a", "b", "convergence", "parametric_study")}
        self.release = {n: threading.Event() for n in ("a", "b", "convergence", "parametric_study")}

    def run(self, name, /, **kw):
        import threading
        who = name if name in self.entered else threading.current_thread().name
        if who in self.entered:
            self.entered[who].set()
            assert self.release[who].wait(20)
        return {"command": name}

    def progress(self) -> str:
        return ""


def test_overlapping_calls_leave_stdout_as_it_was(tmp_path):
    """A read-only call and a changing call (or two read-only calls) run in parallel threads; the redirection of stdout
    to stderr is one per process, so the last call out puts it back, not the first."""
    import threading
    pytest.importorskip("mcp")
    from feab.mcp.server import Host
    spec = next(s for s in tools.tool_specs() if s.command == "status")
    fake = _Gated()
    host = Host(session=fake)
    orig = sys.stdout
    threads = {n: threading.Thread(target=host.call, args=(spec, {}), name=n) for n in ("a", "b")}
    threads["a"].start()
    assert fake.entered["a"].wait(20)
    threads["b"].start()
    assert fake.entered["b"].wait(20)
    assert sys.stdout is sys.stderr
    fake.release["a"].set()                        # the call that came first ends first ...
    threads["a"].join(20)
    assert sys.stdout is sys.stderr                # ... and the second one still prints to stderr
    fake.release["b"].set()
    threads["b"].join(20)
    assert sys.stdout is orig


def test_read_only_calls_are_refused_while_convergence_changes_the_project(tmp_path):
    """convergence and parametric_study put temporary settings into the project while they run (restored at the end):
    a read-only command in that time would read them, so it gets a busy error; the other long commands (solve ...) still allow it."""
    import threading
    pytest.importorskip("mcp")
    from mcp.server.mcpserver.exceptions import ToolError
    from feab.mcp.server import Host
    specs = {s.command: s for s in tools.tool_specs()}
    for cmd, args in (("convergence", {"analysis": "A"}), ("parametric_study", {"watch": ["A:x"]})):
        fake = _Gated()
        host = Host(session=fake)
        def call():
            with contextlib.suppress(ToolError):              # it is cancelled below
                host.call(specs[cmd], args)
        t = threading.Thread(target=call, name=cmd)
        t.start()
        assert fake.entered[cmd].wait(20)
        with pytest.raises(ToolError, match=f"busy: feab_{cmd}"):
            host.call(specs["state"], {"analysis": "A"})
        job = json.loads(host.call(specs["status"], {}))["job"]            # only the job, nothing of the project
        assert job["command"] == cmd and job["state"] == "running"
        assert json.loads(host.call(specs["cancel"], {})) == {"command": "cancel"}
        fake.release[cmd].set()
        t.join(20)
        assert host.job["state"] == "cancelled"
        assert json.loads(host.call(specs["status"], {})) == {"command": "status"}


def test_a_study_runs_in_the_background_and_leaves_its_result(monkeypatch):
    """A convergence longer than SOLVE_WAIT returns the job; its table is in the status when it has ended."""
    import time
    pytest.importorskip("mcp")
    from feab.mcp import server
    monkeypatch.setattr(server, "SOLVE_WAIT", 0.05)
    specs = {s.command: s for s in tools.tool_specs()}
    fake = _Gated()
    host = server.Host(session=fake)
    assert json.loads(host.call(specs["convergence"], {"analysis": "A"}))["status"] == "running"
    fake.release["convergence"].set()
    for _ in range(200):
        if host.job["state"] != "running":
            break
        time.sleep(0.02)
    assert host.job_status()["state"] == "done" and host.job_status()["result"] == {"command": "convergence"}


class _SlowSolve:
    """A session whose solve waits for an event (or fails), to run it as a background job of the host."""

    def __init__(self, fail: str = ""):
        import threading
        self.go = threading.Event()
        self.fail = fail
        self.job_info = None
        self.cleared: list[str] = []
        self.path = None

    def run(self, name, /, **kw):
        if name == "solve":
            assert self.go.wait(20)
            if self.fail:
                raise RuntimeError(self.fail)
            return {"cases": {"A": {"max_displacement_mm": 1.0}}}
        if name == "status":
            return {"job": self.job_info() if self.job_info else None}
        return {"command": name}

    def progress(self) -> str:
        return "CalculiX step 1 increment 3, total time 0.3 (5 s)"

    def solve_order(self, name):
        return [name]

    def clear_failure(self, name):
        self.cleared.append(name)


def test_solve_runs_as_a_background_job(monkeypatch):
    """A solve longer than SOLVE_WAIT returns the job at once; status shows its progress and then its outcome; other
    changing commands are busy meanwhile; a cancelled job is no failure of the analysis."""
    import time
    pytest.importorskip("mcp")
    from mcp.server.mcpserver.exceptions import ToolError
    from feab.mcp import server
    monkeypatch.setattr(server, "SOLVE_WAIT", 0.05)
    specs = {s.command: s for s in tools.tool_specs()}
    fake = _SlowSolve()
    host = server.Host(session=fake)
    fake.job_info = host.job_status
    out = json.loads(host.call(specs["solve"], {"analysis": "A"}))
    assert out["status"] == "running" and out["job"] == "solve-1" and "increment 3" in out["progress"]
    job = json.loads(host.call(specs["status"], {}))["job"]
    assert job["state"] == "running" and job["args"] == {"analysis": "A"} and "total time" in job["progress"]
    with pytest.raises(ToolError, match=r"busy: feab_solve is running \(job solve-1"):
        host.call(specs["add_analysis"], {"name": "B"})
    fake.go.set()
    for _ in range(200):
        if host.job["state"] != "running":
            break
        time.sleep(0.02)
    job = json.loads(host.call(specs["status"], {}))["job"]
    assert job["state"] == "done" and "progress" not in job
    assert json.loads(host.call(specs["set_memory_budget"], {"gb": 1.0})) == {"command": "set_memory_budget"}
    # a short solve returns its result directly
    monkeypatch.setattr(server, "SOLVE_WAIT", 20.0)
    assert json.loads(host.call(specs["solve"], {"analysis": "A"}))["cases"]["A"]["max_displacement_mm"] == 1.0
    # failed and cancelled jobs
    monkeypatch.setattr(server, "SOLVE_WAIT", 0.05)
    for fail, cancel, state in (("singular matrix", False, "failed"), ("compute worker ended", True, "cancelled")):
        fake = _SlowSolve(fail)
        host = server.Host(session=fake)
        fake.job_info = host.job_status
        assert json.loads(host.call(specs["solve"], {"analysis": "A"}))["status"] == "running"
        if cancel:
            host.call(specs["cancel"], {})
        fake.go.set()
        for _ in range(200):
            if host.job["state"] != "running":
                break
            time.sleep(0.02)
        job = json.loads(host.call(specs["status"], {}))["job"]
        assert job["state"] == state and fail in job["error"]
        assert fake.cleared == (["A"] if cancel else [])
