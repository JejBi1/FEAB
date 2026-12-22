"""Imports only go downwards - every import, also the lazy ones inside functions and the modules named in `importlib.import_module`;
FEAB never imports FEA Studio (the folder must stay separable). The plugins (`feab_plugins`) sit above `post`: they take the
data layers, never an analysis, a backend or the application. `report` (the calculation report, which draws with the viewer's
scene and so needs `ui`) sits above `ui`; its `report` command reaches the application through `feab.app.extensions`."""
import ast
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ORDER = ["model", "analytic", "mesh", "kernel", "discrete", "post", "backends", "analyses", "app", "mcp", "ui", "report", "cli"]
PLUGIN_MAX = ORDER.index("post")


def _layer(mod: str) -> int | None:
    parts = mod.split(".")
    if parts[0] != "feab" or len(parts) < 2:
        return None
    return ORDER.index(parts[1]) if parts[1] in ORDER else None


def _imports(path: Path):
    """Every absolute import of a module, at any depth; `from feab import x` also gives `feab.x`; a module named as the string
    argument of `importlib.import_module(...)` / `__import__(...)` counts as imported too (no way around the layers)."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                yield a.name
        elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
            yield node.module
            for a in node.names:
                yield f"{node.module}.{a.name}"
        elif isinstance(node, ast.Call) and node.args and isinstance(node.args[0], ast.Constant) and isinstance(node.args[0].value, str):
            fn = node.func
            if (isinstance(fn, ast.Attribute) and fn.attr == "import_module") or (isinstance(fn, ast.Name) and fn.id in ("import_module", "__import__")):
                yield node.args[0].value


def test_imports_go_downwards():
    bad = []
    for f in (ROOT / "feab").rglob("*.py"):
        rel = f.relative_to(ROOT).with_suffix("")
        own = _layer(".".join(rel.parts))
        if own is None:
            continue
        for m in _imports(f):
            other = _layer(m)
            if other is not None and other > own:
                bad.append(f"{rel}: imports {m}")
    assert not bad, "\n".join(bad)


def test_plugins_import_only_the_data_layers():
    bad = []
    for f in (ROOT / "feab_plugins").rglob("*.py"):
        for m in _imports(f):
            other = _layer(m)
            if other is not None and other > PLUGIN_MAX:
                bad.append(f"{f.relative_to(ROOT)}: imports {m}")
    assert not bad, "\n".join(bad)


def test_no_fea_studio_import():
    bad = []
    skip = {".venv", ".scratch", ".git", "dist", "__pycache__"}  # environments and scratch copies are not our code; pruned
    files = []                                                  # before the walk enters them (links of other systems)
    for d, dirs, names in os.walk(ROOT):
        dirs[:] = [x for x in dirs if x not in skip]
        files += [Path(d) / n for n in names if n.endswith(".py")]
    for f in files:
        src = f.read_text(encoding="utf-8")
        tree = ast.parse(src)
        for node in ast.walk(tree):
            names = [a.name for a in node.names] if isinstance(node, ast.Import) else \
                [node.module or ""] if isinstance(node, ast.ImportFrom) else []
            if any(n.split(".")[0] in ("fea_core", "fea_gui", "verification") for n in names):
                bad.append(str(f.relative_to(ROOT)))
    assert not bad, bad


def test_every_layer_of_the_order_exists_and_every_package_is_in_it():
    """A new package under feab/ must be given its place in ORDER, else its imports are not checked."""
    packages = {p.name if p.is_dir() else p.stem for p in (ROOT / "feab").iterdir()
                if (p.is_dir() and (p / "__init__.py").exists()) or (p.is_file() and p.suffix == ".py")}
    packages -= {"__init__", "__main__", "plugins", "modules", "__pycache__"}   # the entry stub, the plugin loader and the modules stand outside
    assert packages == set(ORDER), f"not in ORDER: {sorted(packages - set(ORDER))}; in ORDER but missing: {sorted(set(ORDER) - packages)}"


def test_extension_modules_are_above_the_application():
    """`feab.app.extensions` is the one place where the application names modules above it; nothing else may."""
    from feab.app.extensions import EXTENSIONS
    assert EXTENSIONS
    for m in EXTENSIONS:
        assert (_layer(m) or -1) > ORDER.index("app"), f"{m} is not above feab.app: import it normally"


def test_session_has_every_command_with_nothing_else_imported():
    """The report command is registered by `import feab.app` alone (a front end needs no import of the upper package)."""
    import subprocess
    import sys
    code = "from feab.app import Session; import sys; assert 'report' in Session.commands(), 'no report command'"
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, cwd=ROOT)
    assert r.returncode == 0, r.stderr
