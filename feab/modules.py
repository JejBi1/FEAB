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
- `kernels`: the functions of the module that Numba compiles, one on a line with the types of its arguments, as in
  `feab.kernel.precompile` ("rainflow.history_nodes f2 f3 i1 ..."); FEAB compiles them before the first analysis needs them;
- `window`: a Python module without Qt that describes the tools for the window: TOOLS (a tuple of `Tool`), STYLES {feature
  kind: (label, colour)}, CATALOGS {language: {English text: translation}}, ENUMS {language: {value: name}} (analysis
  types and the values of the combo boxes), FIELDS {language: {field: label}} (with the keys of `feab.ui.field_labels`:
  "name", "parent.name", "settings.name"; English "en" and "cs"), CALCULATORS {kind: `Calculator`}, ADVANCED {form: its fields
  under "Advanced settings"} (keys of `feab.ui.form_layout`); each of them optional. The
  names of the fields and the worked example of a calculator are no part of the window: `feab.analytic.registry.add_texts`.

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
import re
import stat
import sys
import tempfile
import time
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
MODULE_NAME = re.compile(r"feab-[a-z0-9-]+")                     # the name of a module package
MODULES_FOLDER = Path(__file__).resolve().parents[1] / "modules"   # the modules that come with FEAB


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
    kernels: str = ""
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

def _home() -> Path | None:
    try:                                                  # no HOME and no passwd entry (a container, a batch job)
        home = Path.home()
        return home if home.is_absolute() and home.is_dir() else None
    except (RuntimeError, KeyError, OSError):
        return None


def cache_root() -> Path | None:
    """The cache folder of this user: LOCALAPPDATA on Windows (else ~/AppData/Local), elsewhere XDG_CACHE_HOME or
    ~/.cache (kept between the jobs of a cluster user); without them `private_temp()`. Never a folder of a fixed name in
    the shared temporary folder, where another user could plant files (the Numba cache holds pickles). None when there is
    no private place at all. On POSIX a folder that another user can write (HOME or XDG_CACHE_HOME in the shared temporary
    folder) is not taken (`_nobody_else_writes`)."""
    local = os.environ.get("LOCALAPPDATA", "")
    if local and Path(local).is_absolute() and _nobody_else_writes(Path(local)):
        return Path(local)
    home = _home()
    if os.name == "nt":
        if home is not None and (home / "AppData" / "Local").is_dir():
            return home / "AppData" / "Local"
    else:
        xdg = os.environ.get("XDG_CACHE_HOME", "")
        if xdg and Path(xdg).is_absolute() and _nobody_else_writes(Path(xdg)):   # a relative XDG path is ignored (XDG spec)
            return Path(xdg)
        if home is not None and _nobody_else_writes(home / ".cache"):
            return home / ".cache"
    return private_temp()


def _nobody_else_writes(path: Path) -> bool:
    """POSIX: `path` - or, while it does not exist, the nearest folder above it, where it would be made - is a folder of
    this user (or of root) that neither the group nor the others can write, so nobody else can put a file or a folder
    into it (a planted Numba cache, modules.json). The group may write when it is the private group of the user (umask
    002 of the distributions that give each user a group of their own, `_private_group`). Windows: True (the per-user
    folders are protected by their access lists)."""
    if os.name == "nt":
        return True
    p = path
    while True:
        try:
            st = os.stat(p)
            break
        except FileNotFoundError:
            if p.parent == p:
                return False
            p = p.parent
        except OSError:
            return False
    return (stat.S_ISDIR(st.st_mode) and st.st_uid in (os.getuid(), 0) and not st.st_mode & 0o002
            and (not st.st_mode & 0o020 or (_private_group(st.st_gid) and not _has_acl(p))))


def _private_group(gid: int) -> bool:
    """POSIX: whether `gid` is the private group of this user: the primary group of the user, of the name of the user,
    with no other member than the user."""
    try:
        import grp
        import pwd
        g = grp.getgrgid(gid)
        name = pwd.getpwuid(os.getuid()).pw_name
        return gid == os.getgid() and set(g.gr_mem) <= {name} and g.gr_name == name
    except (ImportError, KeyError):
        return False


def _has_acl(path: Path) -> bool:
    """Linux: whether `path` has an access list (POSIX ACL): then the group bits of its mode are the mask of the list, and
    other users or groups may write. True when it cannot be told; False where the system has no extended attributes."""
    if not hasattr(os, "listxattr"):
        return False
    import errno
    try:
        return "system.posix_acl_access" in os.listxattr(path)
    except OSError as e:
        return e.errno not in (errno.ENOTSUP, errno.ENODATA, getattr(errno, "EOPNOTSUPP", errno.ENOTSUP))


def is_private(path: Path) -> bool:
    """Whether a folder belongs to this user alone: on POSIX (by `os.lstat`) a real folder, not a link, owned by this user,
    without permissions for the group and the others. On Windows only that it is a folder and not a link (the per-user
    folders are protected by their access lists)."""
    try:
        st = os.lstat(path)
    except OSError:
        return False
    if not stat.S_ISDIR(st.st_mode):                      # a link or a file
        return False
    return os.name == "nt" or (st.st_uid == os.getuid() and not st.st_mode & 0o077)


@functools.cache
def private_temp() -> Path | None:
    """A folder for this user in the temporary folder: on POSIX `<tmp>/feab-<uid>` (made with the mode 0700, used only when
    `is_private`), else - on Windows, or when another user made that folder first - a new folder of this process
    (`tempfile.mkdtemp`, mode 0700). None when the temporary folder cannot be written."""
    try:
        tmp = Path(tempfile.gettempdir())
        if os.name != "nt":
            d = tmp / f"feab-{os.getuid()}"
            try:
                d.mkdir(mode=0o700)
                os.chmod(d, 0o700)                        # the umask may have taken the owner's bits
            except FileExistsError:
                pass
            if is_private(d):
                return d
        return Path(tempfile.mkdtemp(prefix="feab-", dir=tmp))
    except OSError:
        return None


def replace_file(new: Path | str, path: Path | str, patience: float = 2.0) -> None:
    """`os.replace` of a finished file. On Windows a program that looks into every new file (the synchronisation of a folder, a virus
    scanner) can hold the old or the new one for a moment, and the call is refused: it is tried again for `patience` seconds."""
    end, pause = time.monotonic() + patience, 0.01
    while True:
        try:
            return os.replace(new, path)
        except PermissionError:
            if os.name != "nt" or time.monotonic() >= end:
                raise
        time.sleep(pause)
        pause = min(2 * pause, 0.2)


def write_atomic(path: Path, text: str) -> None:
    """Replace a text file at once: a new file with a random name beside it (made exclusively and not through a link,
    `tempfile.mkstemp`), then `replace_file`. A planted `<name>.tmp` link cannot redirect the write."""
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            f.write(text)
        replace_file(tmp, path)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise


def _settings_file() -> Path | None:
    root = cache_root()
    return root / "FEAB" / "modules.json" if root is not None else None


def disabled() -> frozenset[str]:
    """Names of the modules that are switched off ({"all"} = every one)."""
    env = os.environ.get(DISABLED_ENV)
    if env is not None:
        return frozenset(x.strip() for x in env.split(",") if x.strip())
    p = _settings_file()
    try:
        names = json.loads(p.read_text(encoding="utf-8"))["disabled"] if p is not None else []
        return frozenset(x for x in names if isinstance(x, str))
    except (OSError, ValueError, KeyError, TypeError):
        return frozenset()


def set_disabled(names: Iterable[str]) -> None:
    """Save which modules are switched off; it holds from the next start of a program."""
    p = _settings_file()
    if p is None:
        raise OSError("no private folder of this user for the settings (set LOCALAPPDATA, XDG_CACHE_HOME or HOME; "
                      f"or switch modules off with the environment variable {DISABLED_ENV})")
    p.parent.mkdir(parents=True, exist_ok=True)
    write_atomic(p, json.dumps({"disabled": sorted(set(names))}))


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
    """Names of the values (analysis types, combo boxes) that the active modules bring."""
    return {k: v for w in _windows() for k, v in getattr(w, "ENUMS", {}).get(lang, {}).items()}


@functools.cache
def fields(lang: str) -> dict[str, str]:
    """Labels of the fields (settings, features) of the active modules that have no title of their own."""
    return {k: v for w in _windows() for k, v in getattr(w, "FIELDS", {}).get(lang, {}).items()}


@functools.cache
def advanced() -> dict[str, tuple]:
    """The fields under "Advanced settings" in the forms of the active modules (`feab.ui.form_layout`)."""
    return {k: v for w in _windows() for k, v in getattr(w, "ADVANCED", {}).items()}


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


def pip_install(*args: str) -> str:
    """The pip command that installs into the Python running FEAB, with full paths: a bare `pip install feab...` can take
    another Python, or a foreign package of that name from PyPI (FEAB is not published there)."""
    exe = Path(sys.executable)
    console = exe.with_name("python" + exe.suffix)
    if exe.stem.lower() == "pythonw" and console.is_file():   # the window runs pythonw, which prints nothing
        exe = console
    return " ".join((f'"{exe}" -m pip install', *args))


def shipped(package: str) -> Path | None:
    """The folder of a module that comes with this FEAB (`modules/feab-*` with a pyproject.toml), else None. `package`
    may come from a project file: only a plain module name (MODULE_NAME) is looked up."""
    if not MODULE_NAME.fullmatch(package or ""):
        return None
    folder = MODULES_FOLDER / package
    return folder if (folder / "pyproject.toml").is_file() else None


def missing_text(what: str, package: str = "") -> str:
    """Why a part of a project is inactive: its module is not installed or switched off. `package` comes from the project
    file (its map `modules`), so an install command is given only for a module that comes with this FEAB."""
    if not package:
        return f"{what} is unknown here: it can belong to an optional module that is not installed"
    if any(m.name == package for m in installed()):
        return (f"{what} belongs to the optional module {package}, which is switched off or did not load "
                "(menu Tools > Optional modules)")
    folder = shipped(package)
    if folder is None:
        return (f"{what} belongs to the module {package!r}, which is not installed and is none of the modules that come "
                "with this FEAB (no install command is given for it)")
    return (f"{what} belongs to the optional module {package}, which is not installed here ("
            + pip_install("--no-deps", "-e", f'"{folder}"') + ", or the installer with that module)")
