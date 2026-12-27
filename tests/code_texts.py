"""The texts of the code read from its source: the errors it raises, its warnings and messages (the tests of the Czech window)."""
from __future__ import annotations

import ast
from collections.abc import Iterator
from pathlib import Path

from feab import modules

ROOT = Path(__file__).resolve().parents[1]
# the window has no Czech for the comparison with other programs and for the orbits of GMAT
NO_CZECH = ("feab_ansys", "feab_abaqus", "gmat", "orbit")


def texts(n: ast.expr, named: dict[str, ast.expr] | None = None, value: str = "{}", inside: bool = True) -> list[str]:
    """Every text the expression can be: `value` for a value put into it, one text for each choice (a if x else b); `named` =
    the expressions of the variables that are followed; inside False: a choice in the {braces} of a text is a value too."""
    if isinstance(n, ast.Constant):
        return [str(n.value)]
    if isinstance(n, ast.IfExp):
        return texts(n.body, named, value, inside) + texts(n.orelse, named, value, inside)
    if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Add):
        return [a + b for a in texts(n.left, named, value, inside) for b in texts(n.right, named, value, inside)]
    if isinstance(n, ast.JoinedStr):
        out = [""]
        for v in n.values:
            of = [str(v.value)] if isinstance(v, ast.Constant) else texts(v.value, named, value) if inside else [value]
            out = [a + b for a in out for b in of]
        return out
    if isinstance(n, ast.Name) and named and n.id in named:
        return texts(named[n.id], named, value, inside)
    return [value]


def named_texts(tree: ast.AST) -> dict[str, ast.expr]:
    """The variables of the file that hold a text or a choice of texts."""
    return {n.targets[0].id: n.value for n in ast.walk(tree) if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)
            and (isinstance(n.value, ast.JoinedStr | ast.IfExp) or isinstance(n.value, ast.Constant) and isinstance(n.value.value, str))}


def sources(*skip: str, window: bool = False) -> Iterator[tuple[Path, ast.Module]]:
    """The files of the engine and of the modules (with the window on request, never the tests)."""
    for folder in ("feab", "feab_plugins", "modules"):
        for f in sorted((ROOT / folder).rglob("*.py")):
            if not ({"tests"} if window else {"tests", "ui"}) & set(f.parts) and not any(s in f.as_posix() for s in skip):
                yield f, ast.parse(f.read_text(encoding="utf-8"))


def raised() -> Iterator[str]:
    """The texts of the errors raised in the code, those of the window too."""
    for _f, tree in sources(window=True):
        for n in ast.walk(tree):
            if isinstance(n, ast.Raise) and isinstance(n.exc, ast.Call) and n.exc.args:
                yield from texts(n.exc.args[0], inside=False)


def warned() -> Iterator[tuple[str, str]]:
    """(place, text) of the warnings the engine and the active modules put into their results: warnings.append(...), [...] of a
    "warnings" key. (A module that is not active brings no Czech texts.)"""
    off = {p.name for p in (ROOT / "modules").glob("feab-*/feab_*")} - {m.package for m in modules.active()}

    def of_warnings(n: ast.AST) -> bool:
        return "warn" in ast.unparse(n).lower()
    for f, tree in sources(*NO_CZECH, "/mcp/", "/report/", *(f"/{package}/" for package in off)):
        named = named_texts(tree)
        for n in ast.walk(tree):
            found: list[ast.expr] = []
            if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr in ("append", "insert", "_add_warning"):
                found = n.args[-1:] if of_warnings(n.func) else []
            elif isinstance(n, ast.Assign | ast.AugAssign) and isinstance(n.value, ast.List):
                found = n.value.elts if any(map(of_warnings, n.targets if isinstance(n, ast.Assign) else [n.target])) else []
            elif isinstance(n, ast.Dict):
                found = [e for k, v in zip(n.keys, n.values) if isinstance(k, ast.Constant) and k.value in ("warnings", "warning")
                         for e in (v.elts if isinstance(v, ast.List) else [v])]
            for e in found:
                yield from ((f"{f.name}:{e.lineno}", t) for t in texts(e, named, "7") if sum(c.isalpha() for c in t) >= 10)
