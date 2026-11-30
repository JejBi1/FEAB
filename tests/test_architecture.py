"""Architecture rules beyond the layer order (`test_layers.py`), checked on the source (AST):

1. The window (`feab.ui`) and the report (`feab.report`) reach the session only through `Session.run` and the documented read
   methods in `SESSION_API`. The live project (`session.project`), the caches and every `_private` attribute are not part of it.
2. No module imports a `_private` name of another package.
3. Every command is a registered `@command`; no command module of the application is left unlisted.

The first rule is the reason the window stayed in step with the session when it was reworked: a front end that reads
`session._results` breaks silently when the cache changes."""
from __future__ import annotations

import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# What a front end may use of a Session besides `run`: methods that read (`project_data` = a copy), attributes of the session.
SESSION_API = {
    "run", "commands",                                        # the commands
    "project_data",                                           # the project to read (a copy: every change is a command)
    "path", "base", "workdir",                                # where the project file and the working folder are
    "state", "failure", "results", "cached_mesh",             # what is solved / meshed (and why not)
    "solve_order", "solves_project",                          # the plan of a solve; whether an analysis type needs a mesh
    "stored", "clear_failure", "stop_worker", "close",        # progress of a long command, a cancelled run, the end of the window
}
FRONT_ENDS = ("feab/ui", "feab/report")
SESSION_NAMES = {"session", "sess"}                           # names that hold a session; also `<anything>.session` / `._session`


def _is_session_expr(node: ast.AST, aliases: set[str]) -> bool:
    if isinstance(node, ast.Name):
        return node.id in SESSION_NAMES or node.id in aliases
    return isinstance(node, ast.Attribute) and node.attr in ("session", "_session")


def _annotated_session(arg: ast.arg) -> bool:
    ann = arg.annotation
    return (isinstance(ann, ast.Name) and ann.id == "Session") or (isinstance(ann, ast.Constant) and ann.value == "Session")


def _command_function(fn: ast.AST) -> bool:
    return any((isinstance(d, ast.Name) and d.id == "command") or (isinstance(d, ast.Call) and isinstance(d.func, ast.Name) and d.func.id == "command")
               for d in getattr(fn, "decorator_list", []))


def session_accesses(path: Path):
    """(line, attribute) of every attribute read or written on a session in a file: names called session / sess, anything `.session`,
    the parameters annotated `Session` and the first parameter of a `@command` function, and what is assigned from those."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    out: list[tuple[int, str]] = []

    def scan(scope: ast.AST, aliases: set[str]) -> None:
        aliases = set(aliases)
        body = list(ast.walk(scope))
        if isinstance(scope, (ast.FunctionDef, ast.AsyncFunctionDef)):
            args = [*scope.args.posonlyargs, *scope.args.args, *scope.args.kwonlyargs]
            aliases |= {a.arg for a in args if _annotated_session(a)}
            if _command_function(scope) and args:
                aliases.add(args[0].arg)
        for node in body:                                     # `s = self.session`, `sess = session`
            if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
                if _is_session_expr(node.value, aliases):
                    aliases.add(node.targets[0].id)
        for node in body:
            if isinstance(node, ast.Attribute) and _is_session_expr(node.value, aliases):
                out.append((node.lineno, node.attr))

    scan(tree, set())                                         # the module level
    for fn in ast.walk(tree):
        if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
            scan(fn, set())
    return sorted(set(out))


def test_front_ends_use_only_the_public_session_api():
    bad = []
    for sub in FRONT_ENDS:
        for f in sorted((ROOT / sub).rglob("*.py")):
            for line, attr in session_accesses(f):
                if attr not in SESSION_API:
                    bad.append(f"{f.relative_to(ROOT)}:{line}: session.{attr}")
    assert not bad, ("use `session.run(...)` or a method of SESSION_API (add one to Session, documented, when a front end needs more):\n"
                     + "\n".join(bad))


def test_the_checker_sees_what_it_should():
    """The rule is only worth something when it finds a violation: aliases, `@command` functions and annotated parameters."""
    import tempfile
    src = ('class W:\n    def a(self):\n        s = self.session\n        return s._results, self.session.project, self.session.run\n'
           'def b(x: Session):\n    return x.cached_mesh, x._worker\n'
           '@command\ndef c(self):\n    return self.project, self.state\n'
           'def d(sess):\n    return sess._failed\n')
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "m.py"
        f.write_text(src, encoding="utf-8")
        found = {attr for _, attr in session_accesses(f)}
    assert found == {"_results", "project", "run", "cached_mesh", "_worker", "state", "_failed"}


def test_the_public_session_api_exists():
    from feab.app import Session
    with Session(in_process=True) as s:
        missing = [n for n in SESSION_API if not hasattr(s, n)]
    assert not missing, f"SESSION_API names something Session does not have: {missing}"


def test_no_import_of_a_private_name_of_another_package():
    """`from feab.kernel.solver import _Upper` ties the caller to something its owner may change at will: the name is public or
    the caller does not use it (same package: allowed)."""
    bad = []
    for top in ("feab", "feab_plugins"):
        for f in sorted((ROOT / top).rglob("*.py")):
            rel = f.relative_to(ROOT).with_suffix("").parts
            for node in ast.walk(ast.parse(f.read_text(encoding="utf-8"))):
                if not (isinstance(node, ast.ImportFrom) and node.module and node.level == 0 and node.module.split(".")[0] in ("feab", "feab_plugins")):
                    continue
                mod = node.module.split(".")
                same = mod[:2] == list(rel[:2]) if len(rel) > 1 else False
                private = [a.name for a in node.names if a.name.startswith("_") and not a.name.startswith("__")]
                private += [m for m in mod[1:] if m.startswith("_") and not m.startswith("__")]
                if private and not same and not (mod[0] == "feab_plugins" and rel[0] == "feab_plugins"):
                    bad.append(f"{'/'.join(rel)}:{node.lineno}: from {node.module} import {', '.join(private)}")
    assert not bad, "\n".join(bad)


def test_every_command_module_of_the_application_is_imported_by_the_package():
    """A module of feab/app with an `@command` that `feab.app` does not import would register its commands only when something
    else imports it (a command missing in the MCP server)."""
    init = ast.parse((ROOT / "feab/app/__init__.py").read_text(encoding="utf-8"))
    imported = {a.name for n in ast.walk(init) if isinstance(n, ast.ImportFrom) and n.module == "feab.app" for a in n.names}
    for f in sorted((ROOT / "feab/app").glob("*.py")):
        if f.stem in ("__init__", "session", "extensions"):
            continue
        if "@command" in f.read_text(encoding="utf-8"):
            assert f.stem in imported, f"feab/app/{f.name} defines commands but feab/app/__init__.py does not import it"


def test_no_unused_imports_variables_or_arguments():
    """Nothing the code defines for nobody: vulture at 80 % finds unused imports, variables, arguments and unreachable code (functions
    are called by name by the commands, the plugins and Qt, so they are not part of this check). Skipped without vulture
    (pip install vulture); a name that is used in a way vulture cannot see gets `# noqa: V107` with the reason."""
    import importlib.util
    import subprocess
    import sys
    import pytest
    if importlib.util.find_spec("vulture") is None:
        pytest.skip("vulture is not installed")
    r = subprocess.run([sys.executable, "-m", "vulture", "feab", "feab_plugins", "--min-confidence", "80"], capture_output=True,
                       text=True, cwd=ROOT)
    assert r.returncode == 0, r.stdout + r.stderr
