"""Session: the one command set used by the window, MCP, REST and the command line.

A command is a function marked with `@command`: a method of `Session` (the core: project file, geometry, materials, analyses,
features, the cache of meshes and results, the solve) or a free function whose first parameter is the session, named `self` like a
method, in a module of `feab/app` that this package imports (`edit`, `meshes`, `refine`, `catalog`, `checks`, `combine`, `evaluate`, `preview`, `results_file`, `runctl`,
`results_api`) or, above the application, in a module listed in `feab.app.extensions` (`feab.report.command`).
`Session.run(name, **args)` validates the arguments by the signature, and `Session.commands()` describes them (for MCP tools and
the CLI help). Artefacts (mesh, results) are kept in a cache keyed by a hash of their inputs, so the state of an analysis follows
from the keys.
"""
from __future__ import annotations

import contextlib
import contextvars
import copy
import dataclasses
import functools
import hashlib
import inspect
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import Any, Callable

from feab import modules, plugins
from feab.mesh import Mesh, MeshError, child_env, generate, mesh_key
from feab.model import (DEFAULT_MESH, Analysis, Frame, Geometry, LoadCase, Material, MeshSettings, Project, SchemaError, Selection,
                        dump, load, load_feature)
from feab.model.project import CAD_FORMATS, MESH_FORMATS, material_data, remote_path
from feab.model.schema import check_name

# fields of the project in the result key of a mesh analysis (`_result_key`); every field not named here is in it as well
KEYED_FIELDS = frozenset({"geometry", "mesh", "meshes", "ignored_parts",                              # through the mesh key
                          "materials", "assignment", "default_material", "selections", "analyses"})  # by themselves
VIEW_ONLY_FIELDS = frozenset({"version", "hidden_parts", "faces_key", "faces_keys", "modules"})


class CommandError(RuntimeError):
    pass


# links between analyses on different meshes (docs/methods/en/links.md#mesh_transfer): what is interpolated
CROSS_MESH_FEATURES = ("temperature_field", "submodel_boundary")   # nodal temperatures, displacements of a global model
CROSS_MESH_BASE_STATE = ("modal", "buckling")         # the displacements of the static state; K_G on the target elements
CROSS_MESH_REFUSED = {
    "basis": "a modal basis is the set of eigenvectors of one discrete model; interpolated shapes are not eigenvectors "
             "of another mesh",
    "source": "fatigue evaluates the nodal stresses of its source; give the fatigue analysis the mesh of its source",
    "base_state": "the static state of the bolts of a response analysis belongs to the discrete model of its basis",
}


def _texts(data) -> set[str]:
    """Every text value in JSON data (the names it can refer to)."""
    if isinstance(data, str):
        return {data}
    items = data.values() if isinstance(data, dict) else data if isinstance(data, (list, tuple)) else ()
    return set().union(*map(_texts, items))


def _result_checks(res) -> dict:
    """The self-checks of a result in one small dict (worst equilibrium / heat balance, eigen completeness, warnings)."""
    out: dict = {}
    eq = getattr(res, "equilibrium", None)
    if isinstance(eq, dict) and eq:
        vals = [v for v in eq.values() if isinstance(v, (int, float))]
        if vals:
            out["equilibrium"] = max(vals)
    bal = getattr(res, "balance", None)
    if isinstance(bal, dict):
        vals = [v for v in bal.values() if isinstance(v, (int, float))]
        if vals:
            out["heat_balance"] = max(vals)
    info = getattr(res, "info", {}) or {}
    if isinstance(info.get("sturm"), dict):
        out["modes_complete"] = bool(info["sturm"].get("complete", True))
    if info.get("warnings"):
        out["warnings"] = list(info["warnings"])
    return out


_COMMANDS: dict[str, Callable] = {}


NODAL_RESULTS = ("static", "thermal", "transient", "modal", "buckling", "response", "fatigue", "check")   # ResultView kinds
STATIC_RESULTS = ("static",)


def command(fn: Callable | None = None, *, readonly: bool = False, results: tuple[str, ...] = (), tet10: bool = False):
    """Register a session command. `@command(readonly=True)` = the command only reads the session (no change, no
    long calculation), so a server may answer it while another command runs (attribute `readonly` of the function).
    `results` = the kinds of result the command evaluates (`result_overview` kind: a `ResultView` kind such as 'static',
    or 'frame'); empty = it does not need a result. The window offers the command only for those results.
    `tet10` = the command works on tet10 elements: refused (CommandError) when its `analysis` is on a hex20 mesh."""
    def register(f: Callable) -> Callable:
        if tet10:
            f = _tet10_only(f)
        f.readonly = readonly                       # type: ignore[attr-defined]  # read by is_readonly
        f.results = tuple(results)                  # type: ignore[attr-defined]  # read by Session.commands
        old = _COMMANDS.get(f.__name__)
        if old is not None and (old.__module__, old.__qualname__) != (f.__module__, f.__qualname__):
            raise RuntimeError(f"command {f.__name__!r} is defined twice ({old.__module__} and {f.__module__})")
        _COMMANDS[f.__name__] = f
        return f
    return register(fn) if fn is not None else register


def _tet10_only(f: Callable) -> Callable:
    @functools.wraps(f)
    def run(self, *a, **kw):
        name = kw.get("analysis", a[0] if a else None)
        try:
            ms = self.project.mesh_settings(self.project.analysis(name).mesh) if isinstance(name, str) else None
        except Exception:                                  # an unknown analysis: the command says so itself
            ms = None
        if ms is not None and ms.element != "tet10":
            raise CommandError(f"{f.__name__}: analysis {name!r} is on the hex20 mesh {self.project.analysis(name).mesh!r}; "
                               f"{f.__name__} needs a tet10 mesh (set_mesh element=tet10, or add_mesh and set_analysis_mesh)")
        return f(self, *a, **kw)
    return run


def command_functions() -> dict[str, Callable]:
    """The registered command functions by name (the registry itself, not a copy): the MCP server builds its tools from them."""
    return _COMMANDS


def is_readonly(name: str) -> bool:
    """True for a command registered with `@command(readonly=True)`."""
    return bool(getattr(_COMMANDS.get(name), "readonly", False))


def _on_snapshot(fn: Callable) -> Callable:
    """The command works on a copy of the project taken when it starts (see `Session._frozen`)."""
    @functools.wraps(fn)
    def run(self, *a, **kw):
        with self._frozen():
            return fn(self, *a, **kw)
    return run


on_snapshot = _on_snapshot                 # public: the command modules of optional packages (feab.app.extensions)


def _hash(obj: Any) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:20]


# the folders a command may write into while a front end confines the commands (`confined`: the MCP server, whose agent can
# be led by text it reads in files); None = anywhere (the window, the command line, scripts)
_WRITE_ROOTS: contextvars.ContextVar[tuple[Path, ...] | None] = contextvars.ContextVar("feab_write_roots", default=None)


@contextlib.contextmanager
def confined(roots=()):
    """Commands run inside write only into `roots`, the folder of the project file and the work folder of the session, and
    never to a network (UNC) or device path (`Session.output_path`)."""
    token = _WRITE_ROOTS.set(tuple(Path(r).resolve() for r in roots))
    try:
        yield
    finally:
        _WRITE_ROOTS.reset(token)


def is_confined() -> bool:
    return _WRITE_ROOTS.get() is not None


def inside(path: Path, root: Path) -> bool:
    """`path` is `root` or lies in it (both resolved; the case of the letters ignored on Windows)."""
    a, b = os.path.normcase(str(path)), os.path.normcase(str(root)).rstrip("\\/")
    return a == b or a.startswith(b + os.sep)


def too_wide(folder: Path) -> str:
    """Why `folder` is too wide to be a write folder that nobody chose ('' = it is not): the root of a drive or file system,
    the home folder or a folder above it, a folder of the system, the Python of the program or an installed FEAB. A client
    may start the MCP server in such a folder, or open a project file that lies there (`Session.write_roots`)."""
    p = plain_path(folder.resolve())
    same = _identity()                                  # one folder under several names (case, 8.3, \\?\, C$ ...)

    def within(a: Path, b: Path) -> bool:
        return any(same(x, b) for x in (a, *a.parents))

    windows = [Path(d) for d in _windows_drives()]      # Windows drives: the letters, or their mounts in WSL (/mnt/c)
    if p == Path(p.anchor) or any(same(p, d) for d in windows) or _removable_root(p, same):
        return "the root of a drive"
    parents = {*_home_parents(), *(d / "Users" for d in windows)}       # the homes of all users, and each one of them
    net = _network_home()                               # by its name only: a stat would ask its server each time
    if (any(within(h, p) for h in _homes() if h != net) or (net is not None and p in (net, *net.parents))
            or any(same(p, x) or same(p.parent, x) for x in parents)):
        return "the home folder or a folder above it"
    system = [os.environ.get(v, "") for v in ("SystemRoot", "windir", "ProgramFiles", "ProgramW6432", "ProgramFiles(x86)",
                                              "ProgramData")] if os.name == "nt" else []
    system += [str(d / n) for d in windows for n in ("Windows", "Program Files", "Program Files (x86)", "ProgramData")]
    if os.name != "nt":                                 # of /var only its system folders: a home or a job folder may lie there
        system += ["/usr", "/etc", "/bin", "/sbin", "/lib", "/boot", "/dev", "/proc", "/sys", "/System", "/Library",
                   "/Applications", "/run", *(f"/var/{n}" for n in ("lib", "log", "cache", "spool", "db", "mail", "empty", "opt"))]
    media = os.name != "nt" and within(p, Path("/run/media"))      # disks of the user (/run/media/<user>/<disk>/...)
    if any(within(p, Path(s).resolve()) for s in system if s) and not media:
        return "a folder of the system"
    root = Path(__file__).resolve().parents[2]
    program = [sys.prefix, sys.base_prefix, *([root] if not (root / ".git").exists() else [])]   # not a source checkout
    if any(within(p, Path(s).resolve()) for s in program):
        return "a folder of the program"
    return ""


def plain_path(p: Path) -> Path:
    r"""Windows: a verbatim path (\\?\C:\x, \\?\UNC\server\share) in its plain form (C:\x, \\server\share): a client
    may start the server in a folder of that form (Rust's canonicalize gives it), and resolve() keeps it."""
    s = str(p)
    if os.name != "nt" or not s.startswith("\\\\?\\"):
        return p
    if s[4:8].upper() == "UNC\\":
        return Path("\\\\" + s[8:])
    return Path(s[4:]) if s[5:6] == ":" else p


def _identity() -> Callable[[Path, Path], bool]:
    r"""A comparison of folders: equal paths, or one folder by its identity (device and file number; one stat for each
    folder, kept for the comparisons of one call). A disk that ignores the case of the letters (the Windows drives in
    WSL, macOS) or takes short 8.3 names (/mnt/c/PROGRA~1), a verbatim path, an administrative share (\\localhost\C$)
    or a volume name give one folder many names."""
    seen: dict = {}

    def ident(x: Path):
        if x not in seen:
            try:
                st = os.stat(x)
                seen[x] = (st.st_dev, st.st_ino) if st.st_ino else None
            except (OSError, ValueError):
                seen[x] = None
        return seen[x]

    def same(a: Path, b: Path) -> bool:
        return a == b or (ident(a) is not None and ident(a) == ident(b))
    return same


def _windows_drives() -> list[str]:
    """The roots of the Windows drives: on Windows the system drive (a client may give the server few variables); in WSL
    the mounts of the Windows drives (drvfs, usually /mnt/c), where the profile of the user and the system lie too."""
    if os.name == "nt":
        return [(os.environ.get("SystemDrive") or "C:") + "\\"]
    out = []
    try:
        with open("/proc/self/mounts", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                f = line.split()
                if len(f) >= 4 and (f[2] == "drvfs" or (f[2] == "9p" and "aname=drvfs" in f[3])):
                    out.append(f[1].replace("\\040", " "))
    except OSError:
        pass
    return out


def _removable_root(p: Path, same: Callable[[Path, Path], bool] | None = None) -> bool:
    """POSIX: whether `p` is the root of a mounted drive (/mnt/<disk>, /media/<user>/<disk>, /run/media/<user>/<disk>,
    /Volumes/<disk>) or a folder that holds them."""
    if os.name == "nt":
        return False
    same = same or _identity()
    holders = [Path(x) for x in ("/mnt", "/media", "/run/media", "/Volumes")]
    if any(same(p, h) for h in holders) or any(same(p.parent, h) for h in holders[1:3]):
        return True
    return ((any(same(p.parent, h) for h in (holders[0], holders[3])) or any(same(p.parent.parent, h) for h in holders[1:3]))
            and os.path.ismount(p))


@functools.lru_cache(maxsize=1)
def _network_home() -> Path | None:
    """Windows: the network home folder of the user (HOMESHARE, else HOMEDRIVE + HOMEPATH on another drive than the
    system's; from the registry when the client gave no variables), resolved once (a server out of reach would make each
    check wait)."""
    if os.name != "nt":
        return None
    env = {k: os.environ.get(k, "") for k in ("HOMESHARE", "HOMEDRIVE", "HOMEPATH")}
    if not any(env.values()):
        try:
            import winreg
            with winreg.OpenKey(winreg.HKEY_CURRENT_USER, "Volatile Environment") as key:
                for k in env:
                    try:
                        env[k] = str(winreg.QueryValueEx(key, k)[0])
                    except OSError:
                        pass
        except OSError:
            pass
    system = (os.environ.get("SystemDrive") or "C:").lower()
    home = env["HOMESHARE"] or (env["HOMEDRIVE"] + env["HOMEPATH"] if env["HOMEDRIVE"].lower() not in ("", system) else "")
    try:
        return Path(home).resolve() if home else None
    except OSError:
        return None


def _homes() -> list[Path]:
    """The home folder of the user, resolved: by the variables (Path.home) and, as a client may start the server without
    them, by the system (the password database on POSIX, the profile folder on Windows), and a network home folder."""
    out = []
    try:
        out.append(Path.home())
    except (OSError, RuntimeError):
        pass
    if os.name == "nt":
        try:
            import ctypes
            import uuid
            guid = (ctypes.c_byte * 16).from_buffer_copy(uuid.UUID("5E6C858F-0E22-4760-9AFE-EA3317B67173").bytes_le)
            buf = ctypes.c_wchar_p()                    # FOLDERID_Profile: the profile folder of the user of the process
            if ctypes.windll.shell32.SHGetKnownFolderPath(ctypes.byref(guid), 0, None, ctypes.byref(buf)) == 0:
                out.append(Path(buf.value))
            ctypes.windll.ole32.CoTaskMemFree(buf)
        except (OSError, AttributeError, ValueError):
            pass
    else:
        try:
            import pwd
            out.append(Path(pwd.getpwuid(os.getuid()).pw_dir))
        except (ImportError, KeyError):
            pass
    resolved = []
    for h in out:
        try:
            resolved.append(h.resolve())
        except OSError:
            pass
    if _network_home() is not None:                     # resolved once (a server out of reach would make each call wait)
        resolved.append(_network_home())
    return resolved


def _home_parents() -> set[Path]:
    """The folders that hold the home folders of the users: a folder directly in one of them is the home of some user."""
    names = [d + "Users" for d in _windows_drives()] if os.name == "nt" else ["/home", "/Users", "/var/home"]
    out = set()
    for n in names:
        try:
            out.add(Path(n).resolve())
        except OSError:
            pass
    return out


def _nul_argument(value: Any, key: str = "", depth: int = 0) -> str:
    """The name of the first argument whose text, also inside lists and objects, holds a NUL character ('' = none)."""
    if isinstance(value, str):
        return key if "\0" in value else ""
    if depth < 20 and isinstance(value, dict):
        for k, v in value.items():
            name = key or str(k).replace("\0", "\\0")
            if "\0" in str(k) or _nul_argument(v, name, depth + 1):
                return name
        return ""
    if depth < 20 and isinstance(value, (list, tuple)):
        return next((b for v in value if (b := _nul_argument(v, key, depth + 1))), "")
    return ""


def _project_data(data: Any) -> bool:
    """The parsed JSON of a file FEAB wrote: an object with its whole-number file version and its geometry."""
    return isinstance(data, dict) and type(data.get("version")) is int and "geometry" in data


def _is_project_file(p: Path) -> bool:
    """A FEAB project file (`_project_data`): `save` writes over such a file only."""
    try:
        if p.stat().st_size > 256 * 2 ** 20:
            return False
        data = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    return _project_data(data)


def _check_name(name: Any, what: str) -> None:
    """CommandError for a name the project file would refuse (`check_name`: a control character, too long)."""
    if not isinstance(name, str):
        raise CommandError(f"{what}: a name must be a text, got {name!r}")
    try:
        check_name(name, what)
    except SchemaError as e:
        raise CommandError(str(e)) from None


def _absolute(path: str | Path) -> Path:
    """`path` made absolute without following a mapped drive letter or a junction of a folder (resolve() turns a mapped
    drive into the network path of its share): the form the project file is kept in (`Session.path`), and the form a
    geometry path is written in when a project is saved to another drive. That form is kept only when it names the same
    file in the same folder as the resolved path; else (a link of the file itself, a `..` after a link of a folder, which
    the system takes after the link) the resolved path, so that the folder of `Session.path` is where the file lies.
    Relative paths count from the resolved folder (`Session.base`). The name of the file is its real one (not a short
    8.3 name or another case of the letters: the default names of the results file and the ZIP follow it)."""
    a = Path(os.path.abspath(path))
    r = Path(path).resolve()
    return plain_path(a.parent / r.name if a.resolve() == r and a.parent.resolve() == r.parent else r)

# commands that `cancel` ends between their steps (`Session.check_stop`)
STOPPABLE = frozenset({"mesh", "solve", "convergence", "parametric_study", "adapt_mesh", "verification", "cross_check"})


class Session:
    def __init__(self, project: Project | None = None, path: str | Path | None = None, workdir: str | Path | None = None,
                 in_process: bool = False):
        plugins.load()
        self._tls = threading.local()                        # the snapshot of the project of the running command
        self._project = project or Project()
        self.path = _absolute(path) if path else None
        self._own_workdir = not workdir                      # a temporary folder made here is removed by close()
        self.workdir = Path(os.path.abspath(workdir)) if workdir else Path(tempfile.mkdtemp(prefix="feab_"))
        self.workdir.mkdir(parents=True, exist_ok=True)
        self.in_process = in_process
        self._worker: subprocess.Popen | None = None        # compute worker kept for all solves (its matrix cache)
        self._worker_lock = threading.Lock()
        self.memory_budget_gb: float | None = None
        self._meshes: dict[str, Mesh] = {}                 # mesh name -> generated mesh (key = its inputs)
        self._transfers: dict[tuple, Any] = {}             # (source mesh key, target mesh key) -> feab.mesh.transfer.Transfer
        self._results: dict[str, tuple[str, Any]] = {}      # analysis -> (key, results)
        self._failed: dict[str, tuple[str, str]] = {}       # analysis -> (key, message)
        self._dm_cache: tuple[tuple, Any] | None = None     # (key of its inputs, the last discrete model built): `_built`
        self._stop = threading.Event()                       # `cancel` during a STOPPABLE command: `check_stop` ends it
        self._stoppable = 0                                  # how many of them run (nested)
        self.job_info = None            # a callable -> the background job of a host (`feab.mcp.server.Host`), shown by status

    def stop_worker(self, timeout: float = 5.0) -> None:
        """End the compute worker (it ends when its input closes; killed after `timeout` s). The next solve starts a new one."""
        w, self._worker = self._worker, None
        if w is not None:
            try:
                w.stdin.close()
                w.wait(timeout=timeout)
            except (OSError, subprocess.TimeoutExpired):
                from feab.app.runctl import kill_tree
                kill_tree(w)                               # with its children: a running ccx must not outlive it
                w.wait()
            w.stdout.close()

    def close(self) -> None:
        """Stop the compute worker and remove the working folder when the session made it itself (no `workdir` was given); a
        folder given by the caller is left as it is. Calling it again is harmless."""
        self.stop_worker()
        if self._own_workdir:
            for _ in range(20):                    # Windows: a just-ended worker (or its launcher's child) may still hold a file
                shutil.rmtree(self.workdir, ignore_errors=True)
                if not self.workdir.exists():
                    break
                time.sleep(0.1)

    def __enter__(self) -> Session:
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    @property
    def project(self) -> Project:
        """The project. A thread that runs a long command (`solve`, `mesh`, the exports) sees the copy that was taken when
        the command started, so edits made meanwhile (the window, MCP) change this live project and never the one the
        command is working on; the result then belongs to the old inputs and the analysis shows needs_update."""
        snap = getattr(self._tls, "project", None)
        return self._project if snap is None else snap

    @project.setter
    def project(self, p: Project) -> None:
        self._project = p
        self._dm_cache = None                             # a new project (open, undo, a design point): its meshes may go

    # ---------------------------------------------------------------- read access of the front ends
    # What the window and the report may use besides `run` / `commands` (tests/test_architecture.py keeps the list): these methods
    # read, none of them is a command. `project` itself is the live object of the commands; a front end reads `project_data()`.
    def project_data(self) -> Project:
        """A copy of the project to read (names, settings, features). Editing the copy changes nothing: every change of the
        project is a command (`run`). As cheap as the project is small; take it once per redraw, not per row."""
        return copy.deepcopy(self.project)

    def stored(self, kind: str, name: str) -> Any:
        """The object the cache holds for the mesh (`kind` "mesh") or the results (`kind` "result") of a name, up to date or not;
        None when there is none. For comparing identities only: a window follows the progress of a long command by whether
        the object of a name has been replaced (read with `cached_mesh` / `results`)."""
        if kind == "mesh":
            return self._meshes.get(name)
        if kind == "result":
            return self._results.get(name)
        raise ValueError(f"stored: kind 'mesh' or 'result' (got {kind!r})")

    def clear_failure(self, analysis: str) -> None:
        """Forget the failure of an analysis (the error of a solve that was cancelled is no failure of the analysis)."""
        self._failed.pop(analysis, None)

    @contextlib.contextmanager
    def _frozen(self):
        """Run with a deep copy of the project (nested calls keep the first copy). The copy is private to this thread."""
        if getattr(self._tls, "project", None) is not None:
            yield
            return
        for last in (False, False, False, True):              # a change in another thread can break into the copying
            try:
                self._tls.project = copy.deepcopy(self._project)
                break
            except RuntimeError:                             # a dictionary changed its size
                if last:
                    raise
                time.sleep(0.01)
        try:
            yield
        finally:
            self._tls.project = None

    @property
    def _mesh(self) -> Mesh | None:
        """The generated default mesh (kept for the callers that know one mesh only)."""
        return self._meshes.get(DEFAULT_MESH)

    @_mesh.setter
    def _mesh(self, m: Mesh | None) -> None:
        if m is None:
            self._meshes.pop(DEFAULT_MESH, None)
        else:
            self._meshes[DEFAULT_MESH] = m

    # -------------------------------------------------------------------------------- command machinery
    @classmethod
    def commands(cls) -> dict[str, dict]:
        out = {}
        for name, fn in _COMMANDS.items():
            sig = inspect.signature(fn)
            params = {p: {"required": a.default is inspect.Parameter.empty,
                          **({} if a.default is inspect.Parameter.empty else {"default": a.default})}
                      for p, a in sig.parameters.items() if p != "self" and a.kind != a.VAR_KEYWORD}
            out[name] = {"help": inspect.getdoc(fn) or "", "params": params, "results": list(getattr(fn, "results", ()))}
        return out

    def run(self, name: str, /, **args) -> Any:
        fn = _COMMANDS.get(name)
        if fn is None:
            raise CommandError(f"unknown command {name!r}")
        sig = inspect.signature(fn)
        try:
            sig.bind(self, **args)
        except TypeError as e:
            raise CommandError(f"{name}: {e}") from None
        bad = _nul_argument(args)
        if bad:                                         # a path with NUL raises ValueError deep in the system calls
            raise CommandError(f"{name}: the argument {bad!r} holds a control character (NUL)")
        if name not in STOPPABLE:
            return fn(self, **args)
        if self._stoppable == 0:
            self._stop.clear()
        self._stoppable += 1
        try:
            return fn(self, **args)
        finally:
            self._stoppable -= 1

    def check_stop(self) -> None:
        """End the running command when `cancel` was called: between the steps that run in this process, where there is no
        child process to kill (the model is built, the next design point, the next mesh, the next benchmark)."""
        if self._stoppable and self._stop.is_set():
            raise CommandError("cancelled")

    @property
    def base(self) -> Path:
        """The folder relative paths count from: the folder of the project file with its links and junctions followed (the
        folder `_rebase` writes them for; `..` leads out of the folder a junction points to), else the current folder."""
        return plain_path(self.path.parent.resolve() if self.path else Path.cwd())

    def write_roots(self) -> list[Path]:
        """The folders a confined command writes into (`confined`): the given ones, the folder of the project file (not
        when it is `too_wide`: a project file at the root of a drive or in the home folder) and the work folder of the
        session."""
        roots = list(_WRITE_ROOTS.get() or ())
        own = [plain_path(self.path.parent.resolve())] if self.path else []
        return [*roots, *(f for f in own if not too_wide(f)), plain_path(self.workdir.resolve())]

    def output_path(self, path: str | Path, suffixes: tuple[str, ...], what: str) -> Path:
        """The file a command writes for `path` (relative: in the folder of the project file). Its name must end with one
        of `suffixes`: whatever name a command is given, it writes no script, batch file or Python .pth file. In a confined
        command (`confined`: the MCP server) the file must also lie in `write_roots`, and a network (UNC) or device path
        is refused."""
        text = str(path)
        if is_confined() and remote_path(text):
            raise CommandError(f"{what}: a network (UNC) or device path is not written: {text}")
        p = Path(text)
        p = plain_path((p if p.is_absolute() else self.base / p).resolve())
        if not p.name.lower().endswith(tuple(x.lower() for x in suffixes)):
            raise CommandError(f"{what}: the file name must end with {' or '.join(suffixes)}, not {p.name!r}")
        if os.name == "nt" and ":" in p.name:
            raise CommandError(f"{what}: {p.name!r} is not a file name (':' names a stream inside a file)")
        if is_confined():
            roots = self.write_roots()
            if not any(inside(p, r) for r in roots):
                raise CommandError(f"{what}: {p} lies outside the folders this server writes into "
                                   f"({', '.join(map(str, roots))}); more folders: --allow-dir or FEAB_MCP_ALLOW_DIRS")
        shown = self.path.parent if self.path else Path.cwd()   # the form given (a mapped drive letter), when it names p
        given = _absolute(text if Path(text).is_absolute() else shown / text)
        return given if given.resolve() == p else p

    # -------------------------------------------------------------------------------- project
    @command
    def open(self, path: str) -> dict:
        """Open a project file (.feab.json); `notes` lists what was moved in an older file (connections among supports)."""
        if is_confined() and remote_path(path):
            raise CommandError(f"open: a network (UNC) or device path is not read: {path}")
        f = Path(path)
        if not (f.name.lower().endswith(".json") or (f.is_file() and f.resolve().name.lower().endswith(".json"))):
            raise CommandError(f"open: a project file ends with .feab.json, not {f.name!r}")   # (or its short 8.3 name)
        try:
            text = f.read_text(encoding="utf-8")
            data = json.loads(text)
        except json.JSONDecodeError as e:                  # where, never what: no text of the file in the message
            raise CommandError(f"open: {f.name} is not valid JSON ({e.msg}: line {e.lineno} column {e.colno})") from None
        except RecursionError:
            raise CommandError(f"open: {f.name} is not a FEAB project file (nested too deeply)") from None
        except UnicodeDecodeError:
            raise CommandError(f"open: {f.name} is not a FEAB project file (not UTF-8 text)") from None
        if not (isinstance(data, dict) and "geometry" in data):   # another JSON file: none of its keys or values in a
            raise CommandError(f"open: {f.name} is not a FEAB project file")    # message, and its folder is no write folder
        if _nul_argument(data):                            # a path with NUL would fail deep in the system calls
            raise CommandError(f"open: {f.name} is not a FEAB project file (a NUL character)")
        try:
            project = Project.from_json(text)
        except RecursionError:
            raise CommandError(f"open: {f.name} is not a FEAB project file (nested too deeply)") from None
        except (SchemaError, ValueError):
            if not _project_data(data):                    # without its file version (written by hand, or not a project):
                raise CommandError(f"open: {f.name} is not a FEAB project file (one written by hand gets the full "
                                   "message of what is wrong when it holds its \"version\")") from None
            raise
        self.project = project
        self.path = _absolute(f)
        self._forget_artefacts()
        out = self.status()
        if getattr(self.project, "notes", None):
            out["notes"] = list(self.project.notes)
        return out

    def _forget_artefacts(self) -> None:
        """Drop every generated mesh, transfer and result (a new project: nothing of the old one may be reused)."""
        self._meshes.clear()
        self._transfers.clear()
        self._results.clear()
        self._failed.clear()
        self._dm_cache = None


    @command
    def save(self, path: str = "") -> str:
        """Save the project (to `path`, or where it was opened). In another folder the relative paths of the geometry files
        are written anew, so that they lead to the same files."""
        if path:
            p = keep = self.output_path(path, (".json",), "save")     # in the form given when it names that file
        elif self.path is None:
            raise CommandError("save: no path")
        else:
            p = keep = self.path
        if p.exists() and p.resolve() != (self.path.resolve() if self.path else None) and not _is_project_file(p):
            raise CommandError(f"save: {p} is another file than a FEAB project; it is not written over")
        self._note_faces()
        old = self._rebase(keep.parent)
        try:
            self.project.save(p)
        except Exception:
            for g, path0 in old:                             # not saved: the project stays in its folder
                g.path = path0
            raise
        self.path = keep
        return str(p)

    def _rebase(self, folder: Path) -> list[tuple[Any, str]]:
        """Relative geometry paths for a project file in `folder`; returns what was changed as (geometry, old path)."""
        old = []
        p = self.project
        here = plain_path(folder.resolve())                  # as `base`: a verbatim \\?\ form would be another drive
        if here == self.base:
            return old
        shown = self.path.parent if self.path else Path.cwd()   # the folder of the project file as it was opened
        for g in [p.geometry, *(p.mesh_settings(n).geometry for n in p.mesh_names())]:
            if g is None or g.kind not in ("step", "mesh") or not g.path or Path(g.path).is_absolute():
                continue
            f = plain_path((self.base / g.path).resolve())
            if not f.is_file() or any(g is x for x, _ in old):
                continue
            old.append((g, g.path))
            try:
                g.path = Path(os.path.relpath(f, here)).as_posix()
            except ValueError:                               # another drive: absolute; with the drive letter as opened
                a = _absolute(shown / g.path)               # when resolve() gave the network path of a mapped drive
                g.path = str(a if remote_path(str(f)) and a.resolve() == f else f)
        remote = [g.path for g, _ in old if remote_path(g.path)]
        if remote:                                           # a project file never names a network path (it is not read)
            for g, path0 in old:
                g.path = path0
            raise CommandError(f"save: the geometry {remote[0]} lies on a network path, which a project file in another "
                               f"place cannot name; map the share to a drive letter, or copy the geometry beside the project")
        return old

    @command
    def set_geometry(self, kind: str = "step", path: str = "", boxes: list | None = None, feature_angle: float = 40.0) -> dict:
        """Set the geometry: kind 'step' = a CAD file (STEP, IGES, BREP), kind 'mesh' = a mesh file whose boundary becomes
        the solid (STL, MSH, BDF, UNV, VTK, INP; split into faces at `feature_angle`, meshed again), or boxes (x, y, z,
        dx, dy, dz). A file must exist; a relative path is read from the folder of the project file."""
        try:
            g = load(Geometry, {"kind": kind, "path": path, "boxes": boxes or [], "feature_angle": feature_angle}, "geometry")
        except SchemaError as e:
            raise CommandError(f"set_geometry: {e}") from None
        if g.kind in ("step", "mesh"):
            f = Path(g.path)
            f = f if f.is_absolute() else self.base / f
            if not f.is_file():
                raise CommandError(f"set_geometry: the file {f} does not exist")
            ok = CAD_FORMATS if g.kind == "step" else MESH_FORMATS
            if f.suffix.lower() not in ok:
                raise CommandError(f"set_geometry: kind {g.kind!r} takes {', '.join(ok)} files, not {f.suffix!r}")
            if g.kind == "mesh":
                from feab.mesh.from_mesh import mesh_file_problem
                why = mesh_file_problem(f)
                if why:
                    raise CommandError(f"set_geometry: {why}")
        self.project.geometry = g
        return self.status()


    def _put_mesh(self, name: str, ms: MeshSettings, chosen: bool = True) -> None:
        """Set a mesh; `chosen` False = its imprints are not chosen anew (other sizes only: `_note_faces`)."""
        p = self.project
        old = p.mesh_settings(name) if name in p.mesh_names() else None
        kept = not chosen or old is not None and dump(old.imprints) == dump(ms.imprints) and dump(old) != dump(ms)
        if name == DEFAULT_MESH:
            p.mesh = ms
        else:
            p.meshes[name] = ms
        self._note_faces("" if kept else f"mesh:{name}")

    @command
    def add_material(self, name: str, **props) -> dict:
        """Add or replace a material (E, nu, rho, alpha, k, cp, Re, Rm; S-N curve fatigue_SD, fatigue_ND, fatigue_k, fatigue_k2;
        strain-life en_sigma_f, en_b, en_eps_f, en_c, en_K, en_n; strain-based critical plane en_tau_f, en_b0, en_gamma_f,
        en_c0, en_k_fs, en_sigma_y, en_bm_s; orthotropic: model "orthotropic", E = E1, nu = nu12, E2, E3, nu13, nu23, G12, G13,
        G23, k2, k3, orientation = a rectangular coordinate system; temperature_table = rows {T, and any of E, nu, alpha, k, cp,
        Re, Rm}: linear in T, constant beyond the ends, used where the temperature is known)."""
        m = load(Material, {"name": name, **props}, f"material {name}")
        self.project.put_material(m)
        return dump(m)

    @command
    def assign_material(self, part: str, material: str) -> None:
        """Assign a material to a part ("*" = default of all parts); an empty material takes the assignment away."""
        if not material:
            if part == "*":
                self.project.default_material = type(self.project)().default_material
            else:
                self.project.assignment.pop(part, None)
            return
        self.project.material(material)
        if part == "*":
            self.project.default_material = material
        else:
            self.project.assignment[part] = material

    @command
    def set_part_state(self, part: str, state: str = "shown") -> dict:
        """Show, hide or ignore a part without editing the geometry: 'hidden' = not drawn in the viewer (still meshed and
        solved), 'ignored' = left out of every mesh and analysis (a part that is not needed for the calculation),
        'shown' = back to normal. Returns the hidden and the ignored parts."""
        if state not in ("shown", "hidden", "ignored"):
            raise CommandError("set_part_state: state must be shown, hidden or ignored")
        if not part:
            raise CommandError("set_part_state: give a part")
        p = self.project
        p.hidden_parts = [x for x in p.hidden_parts if x != part] + ([part] if state == "hidden" else [])
        p.ignored_parts = [x for x in p.ignored_parts if x != part] + ([part] if state == "ignored" else [])
        return {"hidden_parts": list(p.hidden_parts), "ignored_parts": list(p.ignored_parts)}

    @command
    def set_shell_thickness(self, part: str, thickness: float, offset: float = 0.0) -> dict:
        """Thickness [mm] of a surface part for the shell analyses (shell_static, shell_modal); 0 removes it. `offset` = the
        position of the mesh surface in the wall, in units of the thickness (CalculiX OFFSET): 0 mid-surface, 0.5 the mesh is
        the top face (the side of the surface normal), -0.5 the bottom face."""
        for k, v in (("thickness", thickness), ("offset", offset)):
            if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or (k == "thickness" and v < 0):
                raise CommandError(f"set_shell_thickness: a finite {k}{' >= 0' if k == 'thickness' else ''} is required, got {v!r}")
        self.project.shell_offset.pop(part, None)
        if thickness:
            self.project.shell_thickness[part] = float(thickness)
            if offset:
                self.project.shell_offset[part] = float(offset)
        else:
            self.project.shell_thickness.pop(part, None)
        return dict(self.project.shell_thickness)

    @command
    def set_shell_layup(self, part: str, plies: list | None = None, reference=(1.0, 0.0, 0.0)) -> dict:
        """Layered section (PCOMP) of a flat surface part for the shell analyses: `plies` = [{material, thickness, angle}]
        from the bottom (opposite to the surface normal) to the top, `angle` [deg] about the normal from the `reference`
        direction (projected onto the part); [] or None removes it. The thickness of the part is the sum of the plies."""
        from feab.model.project import ShellLayup
        if not plies:
            self.project.shell_layups.pop(part, None)
            return {"part": part, "layup": None}
        try:
            lay = load(ShellLayup, {"plies": list(plies), "reference": list(reference)}, f"layup of {part}")
            for p in lay.plies:
                self.project.material(p.material)
        except SchemaError as e:
            raise CommandError(f"set_shell_layup: {e}") from None
        self.project.shell_layups[part] = lay
        return {"part": part, "layup": dump(lay), "thickness_mm": lay.thickness}

    @command
    def add_selection(self, name: str, **rules) -> dict:
        """Add or replace a selection: faces, or geometry curves (edges) and points (points); the rules parts, plane {point,
        normal, tol} and box {lo, hi} filter them."""
        s = load(Selection, {"name": name, **rules}, f"selection {name}")
        old = next((x for x in self.project.selections if x.name == name), None)
        kept = old is not None and old.faces == s.faces and dump(old) != dump(s)     # another rule changed, not the faces
        self.project.selections = [x for x in self.project.selections if x.name != name] + [s]
        self._note_faces("" if kept else name)
        return dump(s)

    def _note_faces(self, chosen: str = "") -> None:
        """Remember the geometry that the face numbers of the selections and imprints belong to; a later change of the file
        in place is then seen (`replace_geometry`, the setup check). `chosen` = the selection or `mesh:<name>` whose faces
        were chosen just now, on the present geometry: the numbers of the others can still belong to a former one
        (`Project.faces_key` holds for all but the exceptions in `Project.faces_keys`)."""
        from feab.mesh.preview import faces_key
        p = self.project
        keys = p.face_owners()
        if chosen in keys or not p.faces_key:
            try:
                now = faces_key(dump(p.geometry), self.base) if keys else ""
            except (SchemaError, OSError):
                now = ""                                      # no geometry yet
            keys = {o: now if o == chosen or not k else k for o, k in keys.items()}
        self._store_face_keys(keys)

    def _store_face_keys(self, keys: dict[str, str]) -> None:
        p = self.project
        if p.faces_key not in keys.values():
            p.faces_key = next(iter(keys.values()), "")
        p.faces_keys = {o: k for o, k in keys.items() if k != p.faces_key}

    @command
    def add_coordinate_system(self, name: str, kind: str = "rectangular", origin=(0.0, 0.0, 0.0), z=(0.0, 0.0, 1.0),
                              x=(1.0, 0.0, 0.0)) -> dict:
        """Add or replace a named coordinate system: rectangular (x y z) or cylindrical (r theta z about z through the origin);
        `x` is made normal to `z`. Supports, loads (field `csys`) and orthotropic materials (`orientation`) name it."""
        from feab.model import CoordinateSystem
        cs = load(CoordinateSystem, {"name": name, "kind": kind, "origin": origin, "z": z, "x": x}, f"coordinate system {name}")
        self.project.coordinate_systems = [c for c in self.project.coordinate_systems if c.name != name] + [cs]
        return dump(cs)

    @command
    def set_frame(self, **fields) -> dict:
        """Set or change the frame model (nodes, sections, members, shear, arc_angle); given keys replace the old ones."""
        old = dump(self.project.frame) if self.project.frame is not None else {}
        self.project.frame = load(Frame, {**old, **fields}, "frame")
        return dump(self.project.frame)

    @command
    def add_analysis(self, name: str, type: str = "static", **settings) -> dict:
        """Add an analysis of a type (static, heat, transient_heat) with its settings (see `analysis_types`); the
        setting `mesh` names the mesh it uses (default 'default')."""
        from feab.analyses import TYPES
        if type not in TYPES:
            raise CommandError(f"unknown analysis type {type!r} (known: {', '.join(TYPES)})")
        if any(a.name == name for a in self.project.analyses):
            raise CommandError(f"analysis {name!r} exists")
        _check_name(name, "add_analysis")
        a = Analysis(name=name, type=type)
        mesh = settings.pop("mesh", DEFAULT_MESH)
        if not isinstance(mesh, str):
            raise CommandError(f"add_analysis: the mesh name must be a text, got {mesh!r}")
        try:
            self.project.mesh_settings(mesh)
        except SchemaError as e:
            raise CommandError(f"add_analysis: {e}") from None
        a.mesh = mesh
        self._check_settings(a, settings)
        a.settings.update(settings)
        self.project.analyses.append(a)
        return dump(a)

    @command
    def set_settings(self, analysis: str, **settings) -> dict:
        """Change settings of an analysis (for example end_time, dt, theta, frames, initial_temperature of transient_heat)."""
        a = self.project.analysis(analysis)
        self._check_settings(a, settings)
        a.settings.update(settings)
        return dict(a.settings)

    def _type_of(self, a: Analysis):
        """The module of the type of an analysis (`feab.analyses.TYPES`); CommandError for a type that is not here."""
        from feab.analyses import TYPES
        mod = TYPES.get(a.type)
        if mod is None:
            raise CommandError(f"analysis {a.name!r}: " + modules.missing_text(f"the type {a.type!r}", self.project.modules.get(a.type, "")))
        return mod

    def _active_type_of(self, a: Analysis):
        """`_type_of` for a solve: every feature of the analysis must be active too."""
        mod = self._type_of(a)
        why = self.project.inactive(a)
        if why:
            raise CommandError(f"analysis {a.name!r} cannot be solved: {'; '.join(why)}")
        return mod

    def _check_link_type(self, a, role: str, source: str) -> None:
        """The source of a link must be of a type the input names (`INPUTS`: "modal", "static | random_vibration")."""
        want = getattr(self._type_of(a), "INPUTS", {}).get(role)
        got = self.project.analysis(source).type
        if want is not None and got not in [w.strip() for w in want.split("|")]:
            raise CommandError(f"{a.name!r}: input {role!r} needs a {want} analysis, {source!r} is {got}")

    @command
    def link_analysis(self, analysis: str, role: str, source: str) -> dict:
        """Link an input of an analysis to another analysis (for example role 'basis' -> a modal analysis); an empty source
        takes the link away."""
        a = self.project.analysis(analysis)
        if not source:
            if role not in a.links:
                raise CommandError(f"{analysis!r} has no link {role!r}")
            a.links.pop(role)
            return dict(a.links)
        self.project.analysis(source)
        roles = getattr(self._type_of(a), "INPUTS", {})
        if role not in roles:
            raise CommandError(f"{a.type} has no input {role!r} (inputs: {', '.join(roles) or 'none'})")
        self._check_link_type(a, role, source)
        old = a.links.get(role)
        a.links[role] = source
        try:
            self.solve_order(analysis)                              # refuses a circle at once
        except CommandError:
            if old is None:
                a.links.pop(role)
            else:
                a.links[role] = old
            raise
        return dict(a.links)


    @command(readonly=True)
    def project_graph(self) -> dict:
        """The project schematic as data, for a window or an MCP client: model state, one card per analysis (type, group,
        state, every setting with its value and source entered / default / missing, result checks and warnings) and the
        links between the cards (link roles and features that read another analysis). Nothing is drawn that is not in
        the model, so a link cannot disappear silently."""
        from feab.app.catalog import cached_analysis_types      # not feab.analyses: its import (SciPy, Numba) takes seconds
        types = cached_analysis_types()["types"]
        p = self.project
        meshes = {k: v["state"] for k, v in self.run("list_meshes").items()}
        mesh_state = meshes[DEFAULT_MESH]
        cards, edges = [], []
        memo: dict = {}
        for a in p.analyses:
            meta = types.get(a.type, {})
            defaults = dict(meta.get("settings", {}))
            settings = {k: {"value": a.settings.get(k, v),
                            "source": "entered" if k in a.settings else ("missing" if v is None else "default")}
                        for k, v in defaults.items()}
            state = self._state(a.name, memo)
            card = {"name": a.name, "type": a.type, "group": meta.get("group", "other"), "mesh": a.mesh,
                    "needs_mesh": meta.get("needs_mesh", True), "state": state, "settings": settings,
                    "supports": len(a.supports),
                    "connections": [{"kind": f.KIND, "name": getattr(f, "name", "") or f"{f.KIND} {i + 1}"}
                                    for i, f in enumerate(a.connections)],
                    "cases": [c.name for c in a.cases]}
            if state == "up_to_date":
                card["checks"] = _result_checks(self._results[a.name][1])
            elif state == "failed":
                card["error"] = self._failed[a.name][1]
            cards.append(card)
            for role, src in a.links.items():
                edges.append({"from": src, "to": a.name, "role": role})
            for f in [*a.supports, *a.connections]:
                for src in f.sources():
                    edges.append({"from": src, "to": a.name, "role": f.KIND})
            for c in a.cases:
                for ld in c.loads:
                    for src in ld.sources():
                        edges.append({"from": src, "to": a.name, "role": ld.KIND, "case": c.name})
        return {"model": {"geometry": dump(p.geometry), "mesh_state": mesh_state, "meshes": meshes,
                          "materials": [m.name for m in p.materials],
                          "selections": [s.name for s in p.selections], "frame": p.frame is not None},
                "analyses": cards, "links": edges}

    @staticmethod
    def _check_excitation(a: Analysis, kind: str, case: str) -> None:
        """Refuse a base excitation feature that the analysis type does not use (it would be ignored silently)."""
        from feab.analyses import excitation_kinds, excitations_of, users_of
        if kind in excitation_kinds() and kind not in excitations_of(a.type):
            raise CommandError(f"analysis {a.name!r} ({a.type}), case {case!r}: the {kind} excitation is not used by this "
                               f"analysis type; it belongs to {', '.join(users_of(kind))}")

    def _check_settings(self, a: Analysis, settings: dict) -> None:
        mod = self._type_of(a)
        known = mod.SETTINGS
        bad = sorted(set(settings) - set(known))
        if bad:
            raise CommandError(f"{a.type} has no setting(s) {', '.join(bad)} (known: {', '.join(known) or 'none'})")
        choices = getattr(mod, "CHOICES", {})
        for k, v in settings.items():
            if k in choices:
                if v not in choices[k]:
                    raise CommandError(f"setting {k}: {v!r} is not one of {', '.join(choices[k])}")
            elif k in getattr(mod, "TEXT_SETTINGS", ()):
                if not isinstance(v, str):
                    raise CommandError(f"setting {k}: a text is required, got {v!r}")
            elif isinstance(v, bool) or not isinstance(v, (int, float)):
                raise CommandError(f"setting {k}: a number is required, got {v!r}")
            else:
                settings[k] = float(v)

    @command
    def add_support(self, analysis: str, kind: str, **fields) -> dict:
        """Add a support feature (see `feature_kinds`) to an analysis."""
        return self._add_feature(analysis, kind, fields, "supports", "support")

    @command
    def add_connection(self, analysis: str, kind: str, **fields) -> dict:
        """Add a connection feature (for example `bolt`; see `feature_kinds` with domain connection) to an analysis."""
        return self._add_feature(analysis, kind, fields, "connections", "connection")

    def _add_feature(self, analysis: str, kind: str, fields: dict, attr: str, domain: str) -> dict:
        a = self.project.analysis(analysis)
        f = load_feature({"kind": kind, **fields}, f"{analysis}.{attr}", domain)
        getattr(a, attr).append(f)
        return dump(f)

    @command
    def add_load(self, analysis: str, case: str, kind: str, **fields) -> dict:
        """Add a load feature to a load case of an analysis (the case is created when missing). A base excitation
        (sine_base, random_base, shock_base, base_acceleration_history) is refused when the analysis type does not use it."""
        a = self.project.analysis(analysis)
        self._check_excitation(a, kind, case)
        lc = next((c for c in a.cases if c.name == case), None)
        if lc is None:
            _check_name(case, "add_load")
            lc = LoadCase(name=case)
            a.cases.append(lc)
        f = load_feature({"kind": kind, **fields}, f"{analysis}.{case}", "load")
        lc.loads.append(f)
        return dump(f)

    @command
    def add_probe(self, analysis: str, name: str, point: list[float] | None = None, selection: str = "",
                  quantities: list[str] | None = None, location: str = "interpolate", tolerance: float = 0.0) -> dict:
        """Add a probe (the response at a point, or the mean over the nodes of a selection) to a harmonic,
        random_vibration, response_spectrum, transient or explicit_dynamics analysis. quantities: any of displacement,
        acceleration (absolute, g), von_mises, stress (default the first three). location: interpolate (tet10 shape
        functions at the point) | node (nearest node). The curves: command probe_curves; the peaks are in the summary."""
        from feab.analyses import TYPES
        a = self.project.analysis(analysis)
        if not getattr(TYPES.get(a.type), "PROBES", False):
            users = ", ".join(k for k, m in TYPES.items() if getattr(m, "PROBES", False))
            raise CommandError(f"analysis {analysis!r} ({a.type}) does not record probes; {users} do")
        if any(getattr(p, "name", None) == name for p in a.probes):
            raise CommandError(f"analysis {analysis!r} has a probe {name!r} already")
        data: dict = {"kind": "probe", "name": name, "selection": selection, "location": location, "tolerance": tolerance}
        if point is not None:
            data["point"] = point
        if quantities is not None:
            data["quantities"] = quantities
        f = load_feature(data, f"{analysis}.probes", "tool")
        a.probes.append(f)
        return dump(f)

    # -------------------------------------------------------------------------------- computation
    def _mesh_job(self, name: str = DEFAULT_MESH) -> dict:
        """Settings of a named mesh for the mesher: the face refinements carry the rules of their selections."""
        ms = dump(self.project.mesh_settings(name))
        ms.pop("hex_full_integration", None)                  # the deck's element formulation, not the mesh
        if ms.get("element") == "tet10":                      # the key of a tet10 mesh stays as before
            ms.pop("element")
        if not ms.get("cracks"):                               # the key of a mesh without cracks stays as before
            ms.pop("cracks", None)
        if self.project.ignored_parts:                         # the parts left out of every mesh (set_part_state)
            ms["ignore_parts"] = list(self.project.ignored_parts)
        if ms.get("face_sizes"):
            ms["face_sizes"] = [{**fs, "rule": dump(self.project.selection(fs["selection"]))} for fs in ms["face_sizes"]]
        return ms

    def _mesh_geometry(self, name: str = DEFAULT_MESH) -> dict:
        """The geometry a named mesh is made of: its own (a submodel) or the project geometry."""
        own = self.project.mesh_settings(name).geometry
        return dump(own if own is not None else self.project.geometry)

    def _mesh_key(self, name: str = DEFAULT_MESH) -> str:
        return mesh_key(self._mesh_geometry(name), self._mesh_job(name), self.base)

    def _mesh_for(self, name: str = DEFAULT_MESH) -> Mesh:
        """The generated mesh of a name (meshed again when its key changed)."""
        key = self._mesh_key(name)
        m = self._meshes.get(name)
        if m is None or m.key != key:
            wd = self.workdir / ("mesh" if name == DEFAULT_MESH else f"mesh_{_hash(name)[:8]}")
            if not self.in_process:
                with self._worker_lock:
                    self._start_worker()
            self._dm_cache = None                         # the cached discrete model must not keep the old mesh alive
            m = generate(self._mesh_geometry(name), self._mesh_job(name), self.base, wd)
            self._meshes[name] = m
        return m

    def _inputs(self, a: Analysis) -> dict:
        """Results of the sources of `a`; a source on another mesh is moved onto the mesh of `a` when the link allows it."""
        out = {}
        for src in self.sources(a):
            res = self._results[src][1]
            sa = self.project.analysis(src)
            if sa.mesh == a.mesh or self.solves_project(a) or self.solves_project(sa):
                out[src] = res
                continue
            out[src] = self._transferred(sa, a, res)
        return out

    def _cross_mesh_refusal(self, a: Analysis, src: str) -> str | None:
        """Why the results of `src` (on another mesh) cannot be moved to the mesh of `a`; None = interpolation allowed."""
        for role, s_ in a.links.items():
            if s_ != src:
                continue
            if role == "base_state" and a.type in CROSS_MESH_BASE_STATE:
                continue
            return CROSS_MESH_REFUSED.get(role, f"the link {role!r} needs one discrete model")
        for f in [*a.supports, *a.connections, *(ld for c in a.cases for ld in c.loads)]:
            if src in f.sources() and f.KIND not in CROSS_MESH_FEATURES:
                return f"the feature {f.KIND!r} reads the nodal results of one discrete model"
        if a.links.get("base_state") == src:
            from feab.discrete import split_features
            if a.connections:
                return "this analysis has connections (FE bolts, welds): the prestress state belongs to one discrete model"
            if split_features(self.project, a):
                return ("this analysis copies nodes of a contact or weld root; the prestress state is moved only onto a "
                        "mesh without copied nodes")
        return None

    def _transferred(self, sa: Analysis, a: Analysis, res):
        from feab.mesh.transfer import TransferError, locate
        from feab.post.mesh_transfer import transfer_results
        why = self._cross_mesh_refusal(a, sa.name)
        if why is not None:
            raise CommandError(f"analysis {a.name!r} (mesh {a.mesh!r}) takes the results of {sa.name!r} (mesh {sa.mesh!r}): "
                               f"{why}; use the same mesh for both (command set_analysis_mesh)")
        src_mesh, tgt_mesh = self._mesh_for(sa.mesh), self._mesh_for(a.mesh)
        k = (src_mesh.key, tgt_mesh.key)
        try:
            if k not in self._transfers:
                self._transfers[k] = locate(src_mesh.nodes, src_mesh.tets, tgt_mesh.nodes)
            tr = self._transfers[k]
            report = {"source": sa.name, "source_mesh": sa.mesh, "target_mesh": a.mesh, **tr.info}
            return transfer_results(res, tr, report)
        except TransferError as e:
            raise CommandError(f"analysis {a.name!r}: the results of {sa.name!r} cannot be moved from mesh {sa.mesh!r} to "
                               f"mesh {a.mesh!r}: {e}") from None

    def sources(self, a: Analysis) -> list[str]:
        """Analyses whose results `a` takes (its links and the sources of its features)."""
        out = list(a.links.values())
        for f in [*a.supports, *a.connections, *(ld for c in a.cases for ld in c.loads)]:
            out += f.sources()
        return sorted(set(out))

    def solve_order(self, name: str, seen: tuple = ()) -> list[str]:
        """The analysis and everything it depends on, dependencies first."""
        if name in seen:
            raise CommandError(f"analyses link to each other in a circle: {' -> '.join((*seen, name))}")
        a = self.project.analysis(name)
        out: list[str] = []
        for src in self.sources(a):
            for x in self.solve_order(src, (*seen, name)):
                if x not in out:
                    out.append(x)
        return out + [name]

    def _result_key(self, a: Analysis, _seen: tuple = (), memo: dict | None = None) -> str:
        """Key of the inputs of an analysis. `memo` (one dict per pass over the project) keeps the key of every analysis
        and mesh once, so the analysis graph is walked once however many analyses look at the same source."""
        p = self.project
        if memo is None:
            memo = {}
        hit = memo.get(("r", a.name))
        if hit is not None:
            return hit
        deps = {}
        for src in self.sources(a):
            if src in _seen or src == a.name:
                raise CommandError(f"analyses link to each other in a circle: {' -> '.join((*_seen, a.name, src))}")
            deps[src] = self._result_key(p.analysis(src), (*_seen, a.name), memo)
        if self.solves_project(a):                        # frame types: the frame model instead of the mesh
            key = _hash({"frame": dump(p.frame), "materials": [material_data(m) for m in p.materials], "analysis": dump(a),
                         "budget": self.memory_budget_gb, "inputs": deps, **self._module_digests(a)})
        else:
            mk = memo.get(("m", a.mesh))
            if mk is None:
                mk = memo[("m", a.mesh)] = self._mesh_key(a.mesh)
            # every other field of the project counts, so a new one makes the results old by itself (empty ones are left
            # out: the keys of older files stay); KEYED = in the key above and below, VIEW_ONLY = does not touch a result
            rest = {f.name: v for f in dataclasses.fields(p) if f.name not in KEYED_FIELDS and f.name not in VIEW_ONLY_FIELDS
                    and (v := dump(getattr(p, f.name)))}
            if not a.type.startswith("shell"):                # only the shell models take the members of the frame (beams)
                rest.pop("frame", None)
            if p.mesh_settings(a.mesh).hex_full_integration:              # not in the mesh key: the element of the deck
                rest["hex_full_integration"] = True
            what = {"mesh": mk, "materials": [material_data(m) for m in p.materials], "assignment": p.assignment,
                    "default": p.default_material, "selections": dump(p.selections), "analysis": dump(a), **rest}
            if "coordinate_systems" in what:                 # one that only turns the shown components is no input
                systems = what.pop("coordinate_systems")
                named = _texts([dump(p.materials), what])
                if used := [c for c in systems if c["name"] in named]:
                    what["coordinate_systems"] = used
            key = _hash({**what, "budget": self.memory_budget_gb, "inputs": deps, **self._module_digests(a)})
        memo[("r", a.name)] = key
        return key

    @staticmethod
    def _module_digests(a: Analysis) -> dict:
        """{"modules": {name: hash of its code}} of the optional modules that take part in an analysis (its type, its features),
        {} when none does: a changed module makes the results that it had a hand in old, and no others."""
        used = {modules.analysis_owner(a.type), *(modules.owner(type(f).__module__) for _, _, _, f in a.feature_slots())} - {""}
        return {"modules": {name: modules.digest(name) for name in sorted(used)}} if used else {}

    @staticmethod
    def solves_project(a: Analysis) -> bool:
        """True for an analysis type that solves the project itself (frames, ...) instead of a mesh: it needs no mesh."""
        if "feab.analyses" not in sys.modules:                # opening a project: the catalog, not the import (seconds)
            from feab.app.catalog import cached_analysis_types
            meta = cached_analysis_types()["types"].get(a.type)
            if meta is not None:
                return not meta.get("needs_mesh", True)
        from feab.analyses import TYPES
        return bool(getattr(TYPES.get(a.type), "SOLVES_PROJECT", False))

    @command
    @_on_snapshot
    def mesh(self, name: str = DEFAULT_MESH) -> dict:
        """Mesh the geometry with a named mesh (kept until the geometry, its settings or the selections of its face
        refinements change)."""
        try:
            m = self._mesh_for(name)
        except SchemaError as e:
            raise CommandError(f"mesh: {e}") from None
        out = m.summary()
        if len(getattr(m, "tets", ())):
            from feab.mesh.quality import mesh_quality_of
            flat = int(mesh_quality_of(m).degenerate.sum())
            if flat:                                       # flat tets break the solve: say so at once, not only in check_setup
                out["errors"] = [f"{flat} flat (degenerate) elements: the solve will be inaccurate or fail; check_setup "
                                 "(mesh_degenerate) shows where, mesh_quality lists them"]
        return out

    @command(readonly=True)
    def state(self, analysis: str) -> str:
        """State of an analysis: up_to_date, needs_update, failed."""
        return self._state(analysis)

    def _state(self, analysis: str, memo: dict | None = None) -> str:
        a = self.project.analysis(analysis)
        try:
            key = self._result_key(a, memo=memo)
        except (OSError, SchemaError):
            return "input_missing"
        if analysis in self._results and self._results[analysis][0] == key:
            return "up_to_date"
        if analysis in self._failed and self._failed[analysis][0] == key:
            return "failed"
        return "needs_update"

    @command
    @_on_snapshot
    def solve(self, analysis: str) -> dict:
        """Solve an analysis and the analyses it is linked to (only what is not up to date); returns its summary."""
        for name in self.solve_order(analysis):
            self._solve_one(name)
        return self._results[analysis][1].summary()

    def _solve_one(self, analysis: str) -> None:
        a = self.project.analysis(analysis)
        key = self._result_key(a)
        if analysis in self._results and self._results[analysis][0] == key:
            return
        self.check_stop()
        mod = self._active_type_of(a)
        for c in a.cases:                                  # a project file can hold an excitation that add_load refuses
            for ld in c.loads:
                self._check_excitation(a, ld.KIND, c.name)
        settings = {**mod.SETTINGS, **a.settings}
        missing = [k for k, v in settings.items() if v is None]
        if missing:
            raise CommandError(f"analysis {analysis!r} needs the setting(s) {', '.join(missing)} (command set_settings)")
        roles = getattr(mod, "INPUTS", {})
        missing_links = [r for r in roles if r not in a.links and r not in getattr(mod, "OPTIONAL_INPUTS", ())]
        if missing_links:
            raise CommandError(f"analysis {analysis!r} needs a link {', '.join(missing_links)} -> another analysis "
                               f"(command link_analysis)")
        for role, src in a.links.items():
            self._check_link_type(a, role, src)
        try:
            inputs = self._inputs(a)
            if getattr(mod, "SOLVES_PROJECT", False):       # no mesh: solved from the project in this process
                res = mod.solve_project(self.project, a, settings, inputs, budget_gb=self.memory_budget_gb)
            else:
                res = self._solve_discrete(a, mod, settings, inputs)
        except Exception as e:
            self._failed[analysis] = (key, str(e))
            raise
        self._results[analysis] = (key, res)
        self._failed.pop(analysis, None)

    def _with_inherited_supports(self, a: Analysis, mod) -> Analysis:
        """The analysis as it is discretized: a response uses the basis of its source, so it also uses the source's
        supports (and its connections when it has none of its own: the model of the basis)."""
        if getattr(mod, "INHERIT_SUPPORTS", None) and not a.supports and mod.INHERIT_SUPPORTS in a.links:
            src = self.project.analysis(a.links[mod.INHERIT_SUPPORTS])
            return dataclasses.replace(a, supports=list(src.supports), connections=list(a.connections or src.connections))
        return a

    def _built(self, a: Analysis, mod, inputs: dict | None, settings: dict, for_worker: bool = False):
        """The discrete model of a mesh analysis with the attached linked inputs (a modal basis), as in the solution: a copy
        of the last one built when the project, the mesh and the inputs are the same (the solve and the evaluations of its
        result build it once). One model is kept (its memory is that of the mesh). `inputs` None = `_inputs(a)`.
        `for_worker`: the copy is only saved for the worker, so it shares the arrays and owns its `info` only."""
        from feab.discrete import build
        mesh = self._mesh_for(a.mesh)
        stored = tuple((s, self._results[s][0]) for s in self.sources(a) if s in self._results)   # what `_inputs` takes
        key = (a.name, self._result_key(a), stored, _hash(dump(self.project)), id(mesh), mesh.key)
        hit = self._dm_cache
        if hit is None or hit[0] != key:
            self._dm_cache = None
            inputs = self._inputs(a) if inputs is None else inputs
            dm = getattr(mod, "build", build)(self.project, mesh, self._with_inherited_supports(a, mod), mod.PHYSICS, inputs,
                                              settings, getattr(mod, "REQUIRES_SUPPORT", True))
            roles = getattr(mod, "INPUTS", {})
            if roles:                                      # the linked inputs (a modal basis) as in the solution
                mod.attach(dm, {r: inputs[a.links[r]] for r in roles if r in a.links})
            hit = self._dm_cache = (key, dm)
        if for_worker:                                     # before the save only `info` changes (`_solve_discrete`)
            out = copy.copy(hit[1])
            out.info = copy.deepcopy(hit[1].info)
            return out
        return copy.deepcopy(hit[1])                       # the callers add to it (info, solver state)

    def _solve_discrete(self, a: Analysis, mod, settings: dict, inputs: dict) -> Any:
        from feab.analyses import physics_of
        mesh = self._mesh_for(a.mesh)
        if mesh.is_hex and not getattr(mod, "HEX20", False):
            try:
                mesh.require_tet10(f"analysis {a.name!r} ({a.type})")
            except MeshError as e:
                raise CommandError(str(e)) from None
        if not len(mesh.tets) and not mesh.is_hex and physics_of(self.project, a) not in ("shell", "twod", "thermal"):
            raise CommandError(f"analysis {a.name!r} ({a.type}): the geometry has only surface parts (shells); use "
                               "shell_static, shell_modal or a response analysis on a shell_modal basis (twod_static or twod_modal for a planar 2D section). Solids "
                               "and shells are not mixed in one analysis")
        dm = self._built(a, mod, inputs, settings, for_worker=not self.in_process)   # the linked inputs (roles) attached
        self.check_stop()                                  # cancelled while the model was built: no worker was there to kill
        moved = {k: v.info["mesh_transfer"] for k, v in inputs.items()
                 if self.project.analysis(k).mesh != a.mesh and "mesh_transfer" in (getattr(v, "info", None) or {})}
        if moved:                                          # the result info says which inputs were interpolated
            dm.info["mesh_transfer"] = moved
            warn = [f"{k}: {v['warning']}" for k, v in moved.items() if v.get("warning")]
            if warn:
                dm.info["warnings"] = [*dm.info.get("warnings", []), *warn]
        if getattr(mod, "MATERIAL_DATA", False):           # post-processing types read material fields (fatigue: S-N, Rm, Re)
            dm.info["material_data"] = {nm: material_data(self.project.material(nm)) for nm in dm.info["materials"]}
        if self.in_process:
            return mod.solve(dm, budget_gb=self.memory_budget_gb)
        job = self._job_dir(a)
        dm.save(job / "discrete.npz")
        del dm                                             # only the cached model stays in memory during the solve
        return self._solve_in_worker(a, job)

    def _start_worker(self) -> subprocess.Popen:
        """The compute worker of the session: started at the first mesh (its imports overlap the meshing) or solve, and
        again after a worker ended (out of memory, killed). It ends when the session closes its input."""
        w = self._worker
        if w is None or w.poll() is not None:
            self.workdir.mkdir(parents=True, exist_ok=True)         # the folder of a closed session is made again
            env = child_env(PYTHONIOENCODING="utf-8", **modules.environment())
            with open(self.workdir / "worker.log", "w", encoding="utf-8") as log:
                w = self._worker = subprocess.Popen([sys.executable, "-P", "-m", "feab.analyses.worker"], stdin=subprocess.PIPE,
                                                    stdout=subprocess.PIPE, stderr=log, env=env, text=True, encoding="utf-8",
                                                    cwd=self.workdir,      # not the folder of a project: files read from there
                                                    creationflags=0x08000000 if os.name == "nt" else 0)
        return w

    def _job_dir(self, a: Analysis) -> Path:
        """An empty job folder of an analysis for the worker."""
        job = self.workdir / f"job_{_hash(a.name)[:8]}"
        shutil.rmtree(job, ignore_errors=True)
        job.mkdir(parents=True)
        return job

    def _solve_in_worker(self, a: Analysis, job: Path) -> Any:
        """Solve the discrete model saved in `job` (discrete.npz) in the compute worker."""
        from feab.analyses import TYPES
        (job / "job.json").write_text(json.dumps({"type": a.type, "budget_gb": self.memory_budget_gb}), encoding="utf-8")
        with self._worker_lock:
            w = self._start_worker()
            try:
                w.stdin.write(f"{job}\n")
                w.stdin.flush()
                done = w.stdout.readline().strip() == "done"
            except OSError:
                done = False
            if not done:
                rc = w.wait()
                self._worker = None
                tail = (self.workdir / "worker.log").read_text(encoding="utf-8", errors="replace").strip().splitlines()[-3:]
                raise CommandError(f"the compute worker ended with code {rc}: {' | '.join(tail)}")
        if (job / "error.json").is_file():
            err = json.loads((job / "error.json").read_text(encoding="utf-8"))
            raise CommandError(f"{err['type']}: {err['message']}")
        res = TYPES[a.type].Results.load(job / "results.npz")
        shutil.rmtree(job, ignore_errors=True)
        return res

    def results(self, analysis: str):
        """The results object of a solved analysis (not a command: large arrays)."""
        if self.state(analysis) != "up_to_date":
            raise CommandError(f"analysis {analysis!r} is not solved")
        return self._results[analysis][1]

    def mesh_object(self, name: str = DEFAULT_MESH) -> Mesh:
        """The generated Mesh object of a named mesh (meshes when missing or out of date)."""
        try:
            return self._mesh_for(name)
        except SchemaError as e:
            raise CommandError(f"mesh: {e}") from None

    def cached_mesh(self, name: str = DEFAULT_MESH) -> Mesh | None:
        """Up-to-date Mesh object in memory without triggering Gmsh, or None."""
        try:
            key = self._mesh_key(name)
        except (OSError, SchemaError):
            return None
        m = self._meshes.get(name)
        return m if m is not None and m.key == key else None

    def failure(self, analysis: str) -> str | None:
        """Last failure message of an analysis when its current state is 'failed', else None."""
        return self._failed[analysis][1] if self.state(analysis) == "failed" else None

    def _discrete(self, a: Analysis):
        """The discrete model of a mesh analysis with its settings, the inherited supports and the attached results of its
        sources (sources solved)."""
        mod = self._active_type_of(a)
        return self._built(a, mod, None, {**mod.SETTINGS, **a.settings})

    def discrete_model(self, analysis: str, solve: bool = False) -> tuple:
        """(discrete model, own results or None) of a mesh analysis for the command modules of optional packages (inputs of other
        programs and their comparison). solve = the analysis too; else only its sources (a heat analysis of a temperature field)."""
        if solve:
            self.solve(analysis)
        else:
            for name in self.solve_order(analysis)[:-1]:
                self._solve_one(name)
        return self._discrete(self.project.analysis(analysis)), (self.results(analysis) if solve else None)

    def static_assessment(self, analysis: str, cmd: str, cases):
        """(analysis, mesh, discrete model, case names) of a solved static analysis for the bolt / weld assessments and the
        command modules of optional packages; `cmd` names the command in the error of an analysis that is not static."""
        a = self.project.analysis(analysis)
        if a.type != "static":
            raise CommandError(f"{cmd}: {analysis!r} is a {a.type} analysis (static is required)")
        self.solve(analysis)
        names = [c.strip() for c in cases.split(",") if c.strip()] if isinstance(cases, str) else list(cases)
        return a, self._mesh_for(a.mesh), self._discrete(a), names

    @command(tet10=True)
    @_on_snapshot
    def cross_check(self, analysis: str, backend: str = "calculix", threads: int = 0, keep_files: bool = False) -> dict:
        """Solve the same discrete model of a static or modal analysis in an external program (backend 'calculix', run
        as a separate process) and report the largest relative differences in displacements, von Mises stress,
        reactions or frequencies and MAC against the own results (the analysis is solved first when needed)."""
        from feab.backends import calculix
        if backend != "calculix":
            raise CommandError(f"unknown backend {backend!r} (calculix)")
        a = self.project.analysis(analysis)
        if a.type not in ("static", "modal"):
            raise CommandError(f"cross_check: no CalculiX cross-check for {a.type!r} yet (static, modal)")
        if a.links:
            raise CommandError("cross_check: an analysis with linked inputs (prestress) is not cross-checked yet")
        self.solve(analysis)
        own = self._results[analysis][1]
        dm = self._discrete(a)
        try:
            return calculix.cross_check(dm, own, a.type, self.workdir / f"ccx_{_hash(a.name)[:8]}", title=a.name,
                                        keep_files=keep_files, threads=threads)
        except (calculix.CcxError, calculix.DeckError) as e:
            raise CommandError(f"cross_check: {e}") from None

    @command(results=STATIC_RESULTS, tet10=True)
    @_on_snapshot
    def assess_bolts(self, analysis: str, cases: str = "", per_bolt: dict | None = None,
                     preload_meaning: str = "after_settlement", pairs: list | None = None, **overrides) -> dict:
        """Assess every FE bolt of a static analysis by VDI 2230 (calculator bolt_joint): thread, class and preload from
        the bolt feature, layers, grip and bearing diameters from the mesh, F_A, F_Q and M_b per case from the FE forces
        (force through the joint plane; the calculator gets n = Phi_FE / Phi_K, so its F_SA is the FE value). `cases`:
        comma-separated names ('' = all, with the preload case). Keyword overrides go to the calculator of every bolt
        (for example alpha_A, mu_T, p_G, en1993; n, load_introduction_table or load_introduction 'classic' = the VDI split
        instead of the FE one), `per_bolt` = {bolt name: overrides}. `preload_meaning`: the FE preload F_V is
        'after_settlement' (default: F_M,min = F_V + F_Z, F_M,max = alpha_A F_M,min), 'assembly_max' (F_M,max = F_V) or
        'assembly_mean'. `pairs` = [[case_a, case_b, cycles]] (case_b '' = zero): Miner fatigue sum of the bolt force
        ranges F_SA(a) - F_SA(b). Returns per bolt and case the rows, utilization, warnings, the FE values and their
        origin, Phi_FE against the VDI Phi, and a table bolt x case."""
        from feab.post.bolt_assessment import BoltAssessmentError, assess
        a, mesh, dm, names = self.static_assessment(analysis, "assess_bolts", cases)
        try:
            from feab.mesh.split import model_mesh     # the copied nodes of open weld roots, as in the results
            return assess(self.project, model_mesh(mesh, dm), a, dm, self._results[analysis][1], names, overrides, per_bolt,
                          preload_meaning, pairs)
        except BoltAssessmentError as e:
            raise CommandError(f"assess_bolts: {e}") from None

    @command(results=STATIC_RESULTS, tet10=True)
    @_on_snapshot
    def assess_welds(self, analysis: str, cases: str = "", pairs: list | None = None) -> dict:
        """Assess every FE weld (connection 'weld') of a static analysis: per weld and case the segment table (line
        forces f_n, f_o, f_l [N/mm] from the bonded contact, throat stresses sigma_perp, tau_perp, tau_par, EN 1993-1-8
        directional method / butt weld, optional fatigue and IIW hot-spot stress at the toe, utilization) and the
        governing segment. `cases`: comma-separated names ('' = all). `pairs` = [[case_a, case_b, cycles]] (case_b '' =
        zero) replaces `fatigue.pairs` of the welds: Miner sum of the stress differences of the cases. Open root
        (default): the contact is bonded only in the weld strips; see `limitation` and `open_root` in the result."""
        from feab.post.weld_assessment import WeldError, assess
        a, mesh, dm, names = self.static_assessment(analysis, "assess_welds", cases)
        try:
            return assess(self.project, mesh, a, dm, self._results[analysis][1], names, pairs)
        except WeldError as e:
            raise CommandError(f"assess_welds: {e}") from None

    @command(readonly=True)
    def summary(self, analysis: str) -> dict:
        """Summary of the results of a solved analysis."""
        return self.results(analysis).summary()

    @command(readonly=True)
    def status(self) -> dict:
        """Project overview: geometry, parts, selections, analyses and their states."""
        p = self.project
        memo: dict = {}
        return {"file": str(self.path) if self.path else None, "geometry": dump(p.geometry),
                "parts": self._mesh.part_names if self._mesh else None,
                "materials": [m.name for m in p.materials], "selections": [s.name for s in p.selections],
                "meshes": p.mesh_names(),
                "analyses": {a.name: {"type": a.type, "state": self._state(a.name, memo), "inputs": self.sources(a),
                                      **({} if a.mesh == DEFAULT_MESH else {"mesh": a.mesh})}
                             for a in p.analyses},
                **({"job": job} if self.job_info is not None and (job := self.job_info()) else {})}

    def progress(self) -> str:
        """The last progress line of a running solve: the last "stage: ..." line of the compute worker log (the model, the
        solve, the CalculiX increments), "" when there is none."""
        log = Path(self.workdir) / "worker.log"
        try:
            with open(log, "rb") as f:
                f.seek(0, 2)
                f.seek(max(f.tell() - 4000, 0))
                text = f.read().decode("utf-8", errors="replace")
        except OSError:
            return ""
        stages = [ln[len("stage:"):].strip() for ln in text.splitlines() if ln.startswith("stage:")]
        return stages[-1] if stages else ""

    @command
    def set_memory_budget(self, gb: float | None = None) -> dict:
        """Memory budget of the solver in GB (None or 0 = 80 % of the free memory)."""
        if gb is not None and not math.isfinite(float(gb)):
            raise CommandError("set_memory_budget: the budget is a finite number of GB (0 = automatic)")
        self.memory_budget_gb = None if gb is None or float(gb) <= 0 else float(gb)
        return {"memory_budget_gb": self.memory_budget_gb}
