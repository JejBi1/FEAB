"""Optional modules of FEAB: separate packages (`modules/feab-*`) that add a field of work (spacecraft, fracture, fatigue ...)
or the interface to one other program. FEAB works without any of them and its code names none of them.

A module describes itself by one object, `MODULE = Module(...)` in the `__init__.py` of its package, and names it in its
pyproject.toml:

    [project.entry-points."feab.modules"]
    space = "feab_space:MODULE"

The description only names Python modules; FEAB imports them when it needs them (commands with the session, features with the
plugins, analyses with `feab.analyses`, the window texts with the window), in every process, the compute worker too. So the
`__init__.py` of a module stays light: it imports nothing heavy.

- `commands`: Python modules whose `@command` functions become session commands (window, MCP, command line);
- `features`: Python modules whose `@feature` classes become supports, loads, connections, tools. A load that acts on faces
  sets ON_FACES = True (the setup check then looks for held faces);
- `analyses`: {analysis type: Python module} with the interface of `feab.analyses` (its docstring). The module also gives
  GROUP = (key, title) of the picker, and NO_LOADS = True when the type needs no load;
- `calculators`: Python modules whose `@calculator` classes become calculators;
- `window`: a Python module without Qt that describes the tools for the window: TOOLS (a tuple of `Tool`), STYLES {feature
  kind: (label, colour)}, CATALOGS {language: {English text: translation}}, ENUMS {language: {value: name}}
  (analysis types), FIELDS {language: {field or setting: label}}, CALCULATORS {kind: `Calculator`}; each of them optional. The names of the fields and the worked example of a calculator are no part of
  the window: `feab.analytic.registry.add_texts`.

A module that cannot be imported, or was made for another version of this interface, is left out with a warning. The user
switches a module off with `set_disabled` (window: menu Tools > Optional modules); that holds for the window, the MCP server
and the command line from their next start. The environment variable FEAB_DISABLED_MODULES (names separated by commas, or
"all") goes before the saved choice.

What a module may import from FEAB: `tests/test_module_interface.py`."""
from __future__ import annotations

import functools
import hashlib
import importlib
import json
import os
import tempfile
import warnings
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field
from importlib.metadata import entry_points
from pathlib import Path
from typing import Any

API = 1                                        # version of this interface; a module names the one it was written for
GROUP = "feab.modules"
DISABLED_ENV = "FEAB_DISABLED_MODULES"
MENUS = ("Model Setup", "Post-processing", "Assessments", "Verification & Study")


@dataclass(frozen=True)
class Module:
    """The description of an optional module (see the docstring of this file)."""

    name: str                                  # the name of the package to install ("feab-space")
    title: str                                 # one line for the list of the modules
    api: int = API
    commands: tuple[str, ...] = ()
    features: tuple[str, ...] = ()
    analyses: Mapping[str, str] = field(default_factory=dict)
    calculators: tuple[str, ...] = ()
    window: str = ""
    titles: Mapping[str, str] = field(default_factory=dict)               # the title in other languages

    @property
    def package(self) -> str:
        """The Python package of the module."""
        return self.name.replace("-", "_")


# ------------------------------------------------------------------------------------------------ the tools of the window

@dataclass(frozen=True)
class ToolContext:
    """What the form of a tool can offer: the names of the analyses of the project, the active one, its load cases, and the
    ready fields for them (`analysis`, `case`, `cases`)."""

    analyses: tuple[str, ...]
    active: str
    case_names: tuple[str, ...]
    analysis: dict[str, Any]
    case: dict[str, Any]
    cases: dict[str, Any]


@dataclass(frozen=True)
class Tool:
    """A session command as a tool of the window: menu Tools, ribbon of the results, form and help."""

    command: str
    title: str
    menu: str                                  # one of MENUS
    form: Callable[[ToolContext], dict]        # the JSON schema of the form (`prop`, `vector` make its fields)
    ribbon: tuple[str, str] | None = None      # (short label, icon) of the button among the assessments
    help: Mapping[str, tuple[str, str]] = field(default_factory=dict)      # language -> (summary, Markdown text)
    long: bool = False                         # solves or reads much: runs in the background
    needs_analysis: bool = True


@dataclass(frozen=True)
class Calculator:
    """How the window shows a calculator: its button (group of the ribbon, short label, icon), the names of its results and its
    schematic. The rows of `labels` and `governing` are those of `feab.ui.calc_diagrams` (`_LABELS`, `_GOV`)."""

    group: str
    label: str
    icon: str
    results: Mapping[str, str] = field(default_factory=dict)              # result key -> readable name
    draw: str = ""                             # "python.module:function"; it draws with `feab.ui.calc_draw`, called with the Pen
    labels: tuple[tuple, ...] = ()             # live values: (drawn symbol, field path[, unit, place, shown symbol])
    governing: tuple[tuple[str, str], ...] = ()                           # (result path, symbol) of the result in the corner
    badge_right: bool = False                  # the result in the right upper corner (else the left one)
    still: float = 0.0                         # s, the moment of the still picture (0 = the loads applied)

    def drawing(self) -> Callable[[Any], str]:
        """The function that draws the schematic."""
        name, _, fn = self.draw.partition(":")
        return getattr(importlib.import_module(name), fn)


def prop(tp: str, default: Any, title: str, description: str = "", **kw: Any) -> dict[str, Any]:
    """One field of a tool form: type, default, readable title and description (English; other languages in a catalog)."""
    out: dict[str, Any] = {"type": tp, "default": default, "title": title}
    if description:
        out["description"] = description
    out.update(kw)
    return out


def vector(default: list[float], title: str, description: str, unit: str = "mm") -> dict[str, Any]:
    """A point or a vector (three numbers) of a tool form."""
    return prop("array", default, title, description, items={"type": "number"}, minItems=3, maxItems=3,
                **({"unit": unit} if unit else {}))


# ------------------------------------------------------------------------------------------------ which modules there are

def cache_root() -> Path:
    """LOCALAPPDATA on Windows, else XDG_CACHE_HOME or ~/.cache (kept between the jobs of a cluster user), else the
    temporary folder."""
    if os.environ.get("LOCALAPPDATA"):
        return Path(os.environ["LOCALAPPDATA"])
    if os.name != "nt":
        xdg = os.environ.get("XDG_CACHE_HOME", "")
        if not xdg:
            try:                                          # no HOME and no passwd entry (a container, a batch job)
                home = Path.home()
                xdg = str(home / ".cache") if home.is_dir() else ""
            except (RuntimeError, KeyError, OSError):
                xdg = ""
        if xdg:
            return Path(xdg)
    return Path(tempfile.gettempdir())


def _settings_file() -> Path:
    return cache_root() / "FEAB" / "modules.json"


def disabled() -> frozenset[str]:
    """Names of the modules that are switched off ({"all"} = every one)."""
    env = os.environ.get(DISABLED_ENV)
    if env is not None:
        return frozenset(x.strip() for x in env.split(",") if x.strip())
    try:
        names = json.loads(_settings_file().read_text(encoding="utf-8"))["disabled"]
        return frozenset(x for x in names if isinstance(x, str))
    except (OSError, ValueError, KeyError, TypeError):
        return frozenset()


def set_disabled(names: Iterable[str]) -> None:
    """Save which modules are switched off; it holds from the next start of a program."""
    p = _settings_file()
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps({"disabled": sorted(set(names))}), encoding="utf-8")
    tmp.replace(p)


@functools.cache
def installed() -> tuple[Module, ...]:
    """The installed modules by name (also those that are switched off); one that cannot be used is left out with a warning."""
    out = {}
    for ep in entry_points(group=GROUP):
        try:
            m = ep.load()
            if not isinstance(m, Module):
                raise TypeError(f"{ep.value} is no feab.modules.Module (a module of an older FEAB: install it again)")
            if m.api != API:
                raise ValueError(f"it was made for the module interface {m.api}, this FEAB has {API}")
            if ep.value.partition(":")[0].partition(".")[0] != m.package:
                raise ValueError(f"the module {m.name!r} must be described in the package {m.package}")
            out[m.name] = m
        except Exception as e:                       # a broken optional module must not stop FEAB
            _skipped(ep.name, e)
    return tuple(out[k] for k in sorted(out))


def _skipped(name: str, why: Exception) -> None:
    warnings.warn(f"optional FEAB module {name!r} not loaded: {why}", stacklevel=3)


@functools.cache
def _off() -> frozenset[str]:
    return disabled()


@functools.cache
def active() -> tuple[Module, ...]:
    """The installed modules that are switched on (read once per process)."""
    return () if "all" in _off() else tuple(m for m in installed() if m.name not in _off())


def environment() -> dict[str, str]:
    """The environment that gives a child process the same modules as this process (the saved choice can change meanwhile)."""
    return {DISABLED_ENV: ",".join(sorted(_off()))}


def _import(m: Module, name: str) -> Any:
    try:
        return importlib.import_module(name)
    except Exception as e:
        _skipped(m.name, e)
        return None


def load(what: str) -> None:
    """Import the "commands", "features" or "calculators" of the active modules: they register themselves."""
    for m in active():
        for name in getattr(m, what):
            _import(m, name)


def analysis_modules() -> dict[str, Any]:
    """{analysis type: its Python module} of the active modules (imports them)."""
    found = {kind: _import(m, name) for m in active() for kind, name in m.analyses.items()}
    return {kind: mod for kind, mod in found.items() if mod is not None}


@functools.cache
def _windows() -> tuple[Any, ...]:
    found = (_import(m, m.window) for m in active() if m.window)
    return tuple(w for w in found if w is not None)


@functools.cache
def tools() -> dict[str, Tool]:
    """The tools that the active modules bring to the window, by command."""
    return {t.command: t for w in _windows() for t in getattr(w, "TOOLS", ())}


def tools_of(m: Module) -> tuple[str, ...]:
    """The commands of the tools of one active module."""
    w = _import(m, m.window) if m.window else None
    return tuple(t.command for t in getattr(w, "TOOLS", ()))


@functools.cache
def styles() -> dict[str, tuple[str, tuple[float, float, float]]]:
    """Label and colour of the features of the active modules in the 3D view."""
    return {k: v for w in _windows() for k, v in getattr(w, "STYLES", {}).items()}


@functools.cache
def catalog(lang: str) -> dict[str, str]:
    """The translations that the active modules bring."""
    return {k: v for w in _windows() for k, v in getattr(w, "CATALOGS", {}).get(lang, {}).items()}


@functools.cache
def enums(lang: str) -> dict[str, str]:
    """Names of the values (analysis types ...) that the active modules bring."""
    return {k: v for w in _windows() for k, v in getattr(w, "ENUMS", {}).get(lang, {}).items()}


@functools.cache
def fields(lang: str) -> dict[str, str]:
    """Labels of the fields (settings, features) of the active modules that have no title of their own."""
    return {k: v for w in _windows() for k, v in getattr(w, "FIELDS", {}).get(lang, {}).items()}


@functools.cache
def calculators() -> dict[str, Calculator]:
    """How the window shows the calculators of the active modules, by kind."""
    return {k: v for w in _windows() for k, v in getattr(w, "CALCULATORS", {}).items()}


# ------------------------------------------------------------------------------------------------ what belongs to whom

def owner(python_module: str) -> str:
    """The active module (its name) that a Python module belongs to ('' = FEAB itself)."""
    top = python_module.partition(".")[0]
    return next((m.name for m in active() if m.package == top), "")


def analysis_owner(kind: str) -> str:
    """The active module that brings an analysis type ('' = FEAB itself or nobody)."""
    return next((m.name for m in active() if kind in m.analyses), "")


@functools.cache
def digest(name: str) -> str:
    """A hash of the code of an active module (its .py and .json files without the window texts `window*`, line ends normalised):
    a part of the key of every result that the module had a hand in."""
    m = next(m for m in active() if m.name == name)
    root = Path(importlib.import_module(m.package).__file__).parent
    h = hashlib.sha256()
    for p in sorted(p for p in root.rglob("*") if p.suffix in (".py", ".json") and "__pycache__" not in p.parts
                    and not p.name.startswith("window")):
        h.update(p.relative_to(root).as_posix().encode() + b"\0" + p.read_bytes().replace(b"\r\n", b"\n") + b"\0")
    return h.hexdigest()[:20]


def missing_text(what: str, package: str = "") -> str:
    """Why a part of a project is inactive: its module is not installed or switched off."""
    if not package:
        return f"{what} is unknown here: it can belong to an optional module that is not installed"
    if any(m.name == package for m in installed()):
        return (f"{what} belongs to the optional module {package}, which is switched off or did not load "
                "(menu Tools > Optional modules)")
    return (f"{what} belongs to the optional module {package}, which is not installed here (pip install -e "
            f"modules/{package}, or the installer with that module)")
