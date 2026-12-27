"""Where a command may write, and the form in which the path of a project is kept: the folders of a confined front end (the MCP
server), which folders are too wide to be such a folder when nobody chose it (a drive, the home folder, the system), paths over
a mapped drive."""
from __future__ import annotations

import contextlib
import contextvars
import functools
import os
import sys
from pathlib import Path
from typing import Callable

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


def write_folders() -> tuple[Path, ...]:
    """The folders of `confined`; () = the commands write anywhere."""
    return _WRITE_ROOTS.get() or ()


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


def _removable_root(p: Path, same: Callable[[Path, Path], bool]) -> bool:
    """POSIX: whether `p` is the root of a mounted drive (/mnt/<disk>, /media/<user>/<disk>, /run/media/<user>/<disk>,
    /Volumes/<disk>) or a folder that holds them."""
    if os.name == "nt":
        return False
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


def absolute(path: str | Path) -> Path:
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
