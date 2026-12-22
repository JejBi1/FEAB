"""Architecture rules beyond the layer order (`test_layers.py`), checked on the source (AST):

1. The window (`feab.ui`) and the report (`feab.report`) reach the session only through `Session.run` and the documented read
   methods in `SESSION_API`. The live project (`session.project`), the caches and every `_private` attribute are not part of it.
   The check follows the session into `getattr(session, "...")` and into the functions and classes of the front ends that are
   given it (any parameter name); a function of `feab.app` that is given it must be listed in `SESSION_HELPERS`.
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
    "output_path",                                            # the file a command writes (its file types, the allowed folders)
    "state", "failure", "results", "cached_mesh",             # what is solved / meshed (and why not)
    "solve_order", "solves_project",                          # the plan of a solve; whether an analysis type needs a mesh
    "stored", "clear_failure", "stop_worker", "close",        # progress of a long command, a cancelled run, the end of the window
}
# Functions of the application a front end may hand the session to. They live beside the session and change with it, so they
# may read more than SESSION_API; a new one is a decision (add it here with the reason), not something a front end grows into.
SESSION_HELPERS = {
    "feab.app.checks.Faces": "face numbers of the selections from the cached mesh or the geometry preview (setup check, report)",
    "feab.app.preview.cached_preview_of": "the geometry preview when it is cached (the window asks every redraw; no child process)",
}
FRONT_ENDS = ("feab/ui", "feab/report")
SESSION_NAMES = {"session", "sess"}                           # names that hold a session; also `<anything>.session` / `._session`
GETATTR_FAMILY = ("getattr", "hasattr", "setattr", "delattr")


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


def _functions(tree: ast.AST) -> list:
    return [n for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))]


def _imported_names(tree: ast.AST) -> dict[str, str]:
    """Local name -> qualified name of every `from x import y [as z]` of a file (the lazy ones inside functions included)."""
    out = {}
    for n in ast.walk(tree):
        if isinstance(n, ast.ImportFrom) and n.module and n.level == 0:
            for a in n.names:
                out[a.asname or a.name] = f"{n.module}.{a.name}"
    return out


def _scan(tree: ast.AST, extra: dict[int, set[str]]):
    """Accesses to a session in one file and the calls that pass a session on. `extra` = id(function) -> names of its parameters
    that are given a session by a call somewhere. Returns (accesses [(line, attr)], calls [(call node, position, keyword)])."""
    accesses: list[tuple[int, str]] = []
    calls: list[tuple[ast.Call, int, str]] = []

    def scan(scope: ast.AST, aliases: set[str]) -> None:
        aliases = set(aliases)
        body = list(ast.walk(scope))
        if isinstance(scope, (ast.FunctionDef, ast.AsyncFunctionDef)):
            args = [*scope.args.posonlyargs, *scope.args.args, *scope.args.kwonlyargs]
            aliases |= {a.arg for a in args if _annotated_session(a)} | extra.get(id(scope), set())
            if _command_function(scope) and args:
                aliases.add(args[0].arg)
        for node in body:                                     # `s = self.session`, `sess = session`
            if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
                if _is_session_expr(node.value, aliases):
                    aliases.add(node.targets[0].id)
        for node in body:
            if isinstance(node, ast.Attribute) and _is_session_expr(node.value, aliases):
                accesses.append((node.lineno, node.attr))
            if not isinstance(node, ast.Call):
                continue
            f = node.func
            if isinstance(f, ast.Name) and f.id in GETATTR_FAMILY and len(node.args) >= 2 and _is_session_expr(node.args[0], aliases):
                name = node.args[1]                           # getattr(session, "_x"): the name, or "?" when it is computed
                accesses.append((node.lineno, name.value if isinstance(name, ast.Constant) and isinstance(name.value, str) else "?"))
                continue
            calls.extend((node, i, "") for i, a in enumerate(node.args) if _is_session_expr(a, aliases))
            calls.extend((node, -1, k.arg) for k in node.keywords if k.arg and _is_session_expr(k.value, aliases))

    scan(tree, set())                                         # the module level
    for fn in _functions(tree):
        scan(fn, set())
    return sorted(set(accesses)), calls


def _callee(call: ast.Call) -> tuple[str, bool] | None:
    """(name, called on an object) of a call: f(...) -> ("f", False), x.f(...) -> ("f", True)."""
    f = call.func
    if isinstance(f, ast.Name):
        return f.id, False
    if isinstance(f, ast.Attribute):
        return f.attr, True
    return None


def front_end_report(files: list[Path]):
    """Session use of a set of files, following the session into the functions and classes of these files that it is passed to
    (by position or keyword, any parameter name; matched by name), to a fixed point. Returns (accesses [(file, line, attr)],
    helpers [(file, line, qualified name)]): the helpers are callables imported from `feab.app` that are given the session."""
    trees = {f: ast.parse(f.read_text(encoding="utf-8")) for f in files}
    defs: dict[str, list[tuple[ast.AST, bool]]] = {}         # name -> (function, bound: its first parameter is self / cls)
    for tree in trees.values():
        for fn in _functions(tree):
            defs.setdefault(fn.name, []).append((fn, False))
        for c in ast.walk(tree):                              # a class called with a session: its __init__
            if isinstance(c, ast.ClassDef):
                defs.setdefault(c.name, []).extend((fn, True) for fn in c.body if isinstance(fn, ast.FunctionDef) and fn.name == "__init__")
    extra: dict[int, set[str]] = {}
    grown = True
    while grown:
        grown = False
        for tree in trees.values():
            for call, pos, kw in _scan(tree, extra)[1]:
                ce = _callee(call)
                for fn, bound in defs.get(ce[0], []) if ce else []:
                    params = [a.arg for a in (*fn.args.posonlyargs, *fn.args.args)]
                    if (bound or ce[1]) and params and params[0] in ("self", "cls"):
                        params = params[1:]
                    name = kw or (params[pos] if pos < len(params) else "")
                    if name and name not in extra.setdefault(id(fn), set()):
                        extra[id(fn)].add(name)
                        grown = True
    accesses, helpers = [], []
    for f, tree in trees.items():
        found, calls = _scan(tree, extra)
        accesses += [(f, line, attr) for line, attr in found]
        imported = _imported_names(tree)
        for call, _, _ in calls:
            fn, q = call.func, ""
            if isinstance(fn, ast.Name):
                q = imported.get(fn.id, "")
            elif isinstance(fn, ast.Attribute) and isinstance(fn.value, ast.Name) and fn.value.id in imported:
                q = f"{imported[fn.value.id]}.{fn.attr}"     # from feab.app import checks; checks.Faces(session)
            if q.startswith("feab.app."):
                helpers.append((f, call.lineno, q))
    return sorted(set(accesses)), sorted(set(helpers))


def session_accesses(path: Path) -> list[tuple[int, str]]:
    """(line, attribute) of every attribute read or written on a session in one file (see `front_end_report`)."""
    return [(line, attr) for _, line, attr in front_end_report([path])[0]]


def _front_end_files() -> list[Path]:
    return [f for sub in FRONT_ENDS for f in sorted((ROOT / sub).rglob("*.py"))]


def test_front_ends_use_only_the_public_session_api():
    bad = [f"{f.relative_to(ROOT)}:{line}: session.{attr}" for f, line, attr in front_end_report(_front_end_files())[0]
           if attr not in SESSION_API]
    assert not bad, ("use `session.run(...)` or a method of SESSION_API (add one to Session, documented, when a front end needs more):\n"
                     + "\n".join(bad))


def test_front_ends_hand_the_session_only_to_the_listed_helpers():
    """A function of `feab.app` that a front end calls with the session can read anything of it, so it is a part of the session
    API: it is listed in SESSION_HELPERS (with the reason), or the front end uses a command."""
    bad = [f"{f.relative_to(ROOT)}:{line}: {q}(session, ...)" for f, line, q in front_end_report(_front_end_files())[1]
           if q not in SESSION_HELPERS]
    assert not bad, "list the helper in SESSION_HELPERS or use a command:\n" + "\n".join(bad)


def test_the_session_helpers_exist():
    import importlib
    for q in SESSION_HELPERS:
        mod, name = q.rsplit(".", 1)
        assert hasattr(importlib.import_module(mod), name), f"SESSION_HELPERS names {q}, which does not exist"


def test_the_checker_sees_what_it_should():
    """The rule is only worth something when it finds a violation: aliases, `@command` functions, annotated parameters,
    getattr with a name, a parameter of any name that is given the session, and a helper of the application."""
    import tempfile
    src = ('from feab.app.preview import cached_preview_of\n'
           'class W:\n    def a(self):\n        s = self.session\n        draw(self.session, 1)\n        Panel(owner=s)\n'
           '        cached_preview_of(self.session)\n        return s._results, self.session.project, self.session.run\n'
           'def b(x: Session):\n    return x.cached_mesh, x._worker, getattr(x, "_cache"), hasattr(x, "_jobs")\n'
           '@command\ndef c(self):\n    return self.project, self.state\n'
           'def d(sess):\n    return sess._failed\n'
           'def draw(ctx, n):\n    return ctx._scene\n'
           'class Panel:\n    def __init__(self, owner):\n        self.x = owner._overview\n')
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "m.py"
        f.write_text(src, encoding="utf-8")
        accesses, helpers = front_end_report([f])
    assert {attr for _, _, attr in accesses} == {"_results", "project", "run", "cached_mesh", "_worker", "_cache", "_jobs", "state",
                                                  "_failed", "_scene", "_overview"}
    assert [q for _, _, q in helpers] == ["feab.app.preview.cached_preview_of"]


def test_the_public_session_api_exists():
    from feab.app import Session
    with Session(in_process=True) as s:
        missing = [n for n in SESSION_API if not hasattr(s, n)]
    assert not missing, f"SESSION_API names something Session does not have: {missing}"


def test_no_import_of_a_private_name_of_another_package():
    """`from feab.kernel.solver import _Upper` ties the caller to something its owner may change at will: the name is public or
    the caller does not use it (same package: allowed). The optional modules (modules/*/feab_*) are checked too."""
    bad = []
    tops = [ROOT / "feab", ROOT / "feab_plugins", *sorted(ROOT.glob("modules/*/feab_*"))]
    for top in tops:
        for f in sorted(top.rglob("*.py")):
            rel = f.relative_to(top.parent).with_suffix("").parts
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
    mods = [str(p.relative_to(ROOT)) for p in sorted(ROOT.glob("modules/*/feab_*"))]
    r = subprocess.run([sys.executable, "-m", "vulture", "feab", "feab_plugins", *mods, "--min-confidence", "80"], capture_output=True,
                       text=True, cwd=ROOT)
    assert r.returncode == 0, r.stdout + r.stderr


def test_the_setup_check_knows_every_kind_that_acts_on_faces():
    """checks.py lists the supports that hold a face and the loads on faces by hand: a new kind goes into a list there, or
    here when the check of a load on a held face does not concern it."""
    import dataclasses

    import feab.app  # noqa: F401 - registers the features
    from feab.app import checks
    from feab.model.schema import REGISTRY
    not_concerned = {"convection", "contact_conductance", "radiation", "cavity_radiation", "cyclic_symmetry", "submodel_boundary",
                     "initial_velocity", "remote_displacement", "case_displacement"}
    known = {*checks.SUPPORT_HOLDS, *checks.LOAD_ON_FACES, *not_concerned}
    found = {k for k, c in REGISTRY.items() if c.DOMAIN in ("support", "load") and not c.ON_FACES
             and {f.name for f in dataclasses.fields(c)} & {"selection", "selections"}}
    assert not found - known, f"kinds that feab/app/checks.py does not know: {sorted(found - known)}"
