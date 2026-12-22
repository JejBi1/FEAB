"""FEAB installer for Windows and Linux (standard library only; no admin rights, everything in one folder).

    python installer/install.py [--target DIR] [--extras ui,mcp,direct] [--modules LIST] [--no-shortcuts] [--dry-run]
    python installer/install.py --uninstall [--target DIR] [--dry-run]

Started by `Install FEAB.bat` (Windows) or `bash installer/install_linux.sh` (Linux). Steps: a virtual environment `.venv`
in the target folder (the FEAB folder by default), `pip install` of FEAB with the extras (ui = the window, mcp = the MCP
server; default all on Windows, without the window on a Linux without a display) and of the optional modules of
`modules/`: `DEFAULT_MODULES` (they need no other program) and those that `--modules` names (e.g. nastran = the Nastran cross-check;
`none` leaves the default ones out, so `none,fatigue` installs one), then the direct solver rslab (extra direct) as an optional step:
when it cannot be installed FEAB solves with SciPy and says so. Launchers: Windows `FEAB.bat` (window), `FEAB MCP.bat`
(MCP server, stdio), `FEAB shell.bat` (a console in the environment), Start menu shortcuts and a desktop shortcut to the window
(PowerShell; skipped without it); Linux `feab-cli` (command line), `feab-ui` (window), `feab-mcp` (MCP server) and, with the window, a menu entry
(`feab.desktop` in the user's applications folder). `doctor`: whether Gmsh starts (on Linux it needs a few X and OpenGL
libraries), the direct solver, and the found CalculiX and MYSTRAN executables (FEAB_CCX / FEAB_MYSTRAN, tools/, an
installed FEA Studio, PATH). `--dry-run` prints the plan as JSON and changes nothing. `--uninstall` removes what the
installation made (`.venv`, the launchers, the shortcuts), never the FEAB files or projects; it must run from a Python
outside that `.venv` (`Uninstall FEAB.bat` takes the base Python of the environment).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import tomllib
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]               # the FEAB folder (pyproject.toml, feab/, modules/)
WINDOWS = os.name == "nt"
EXTRAS = ("ui", "mcp", "direct")
OPTIONAL = ("direct",)                                    # installed after FEAB; a failure is a warning (SciPy solves then)
APP_ICON = Path("feab/ui/data/app.ico")                   # icon of the shortcuts, in the FEAB folder (ROOT)
APP_PNG = Path("feab/ui/data/app.png")                    # icon of the Linux menu entry
LAUNCHERS = {
    "FEAB.bat": 'start "" "%~dp0.venv\\Scripts\\pythonw.exe" -E -m feab.ui %*',
    "FEAB MCP.bat": '"%~dp0.venv\\Scripts\\python.exe" -E -m feab.mcp %*',
    "FEAB shell.bat": 'cmd /k ""%~dp0.venv\\Scripts\\activate.bat""',
}
HEAD = "@echo off\r\nrem FEAB launcher (written by installer/install.py)\r\nset \"PYTHONHOME=\"\r\nset \"PYTHONPATH=\"\r\ncd /d \"%~dp0\"\r\n"
POSIX_LAUNCHERS = {                                       # the working folder stays the caller's (projects, ZIPs)
    "feab-cli": "-m feab",                               # not `feab`: that is the package folder
    "feab-ui": "-m feab.ui",
    "feab-mcp": "-m feab.mcp",
}
POSIX_HEAD = ('#!/bin/sh\n# FEAB launcher (written by installer/install.py)\nunset PYTHONHOME PYTHONPATH\n'
              'HERE="$(cd "$(dirname "$0")" && pwd)"\n')


GET_PIP_URL = "https://bootstrap.pypa.io/get-pip.py"
CCX_URL = "https://www.dhondt.de/calculix_2.23_4win.zip"
CCX_SHA256 = "87fc4e1721df37370ec67d0a244bb14f9bf804b0a95df49e2ae7369d30ec72e8"
CCX_ZIP_MEMBER = "calculix_2.23_4win/ccx_static.exe"
CCX_DEST = Path("tools/calculix/ccx_2.23.exe")


def has_ensurepip() -> bool:
    """Whether `python -m venv` can put pip into the environment (Debian and Ubuntu leave ensurepip out of python3)."""
    import importlib.util
    return importlib.util.find_spec("ensurepip") is not None


def default_extras() -> str:
    """All on Windows; on Linux the window only where a display is (a server or a cluster has none)."""
    if WINDOWS or os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY"):
        return "ui,mcp,direct"
    return "mcp,direct"


def launcher_names(posix: bool = not WINDOWS) -> list[str]:
    return list(POSIX_LAUNCHERS if posix else LAUNCHERS)


def optional_requirements(extra: str) -> list[str]:
    """The requirements of an extra in pyproject.toml (installed by name in the optional step)."""
    return tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["optional-dependencies"][extra]


DEFAULT_MODULES = ("fracture", "space", "fatigue", "machine")       # as `MODULES` of installer/build_exe.py


def chosen_modules(option: str) -> list[str]:
    """The modules of the option `--modules`: the default ones and the named ones; "none" leaves the default ones out."""
    named = [x.strip().removeprefix("feab-") for x in option.split(",") if x.strip()]
    return list(dict.fromkeys([*(() if "none" in named else DEFAULT_MODULES), *(x for x in named if x != "none")]))


def venv_python(target: Path, posix: bool = not WINDOWS) -> Path:
    return target / ".venv" / ("bin/python" if posix else "Scripts/python.exe")


def plan(target: Path, extras: list[str], modules: list[str], shortcuts: bool, posix: bool = not WINDOWS,
         calculix: bool = False) -> dict:
    """The steps of an installation: `commands` must succeed, `optional` may fail (a warning); the launchers and whether
    shortcuts are made."""
    bad = [e for e in extras if e not in EXTRAS]
    if bad:
        raise SystemExit(f"unknown extra(s) {bad} (known: {', '.join(EXTRAS)})")
    mods = []
    for m in modules:
        d = ROOT / "modules" / (m if m.startswith("feab-") else f"feab-{m}")
        if not (d / "pyproject.toml").is_file():
            raise SystemExit(f"unknown module {m!r} (folders of modules/: "
                             f"{', '.join(p.name for p in (ROOT / 'modules').iterdir() if p.is_dir())})")
        mods.append(str(d))
    py = venv_python(target, posix)
    required = [e for e in extras if e not in OPTIONAL]
    spec = f"{ROOT}[{','.join(required)}]" if required else str(ROOT)
    steps = []
    download = {}
    if not py.is_file():
        if has_ensurepip():
            steps.append([sys.executable, "-m", "venv", str(target / ".venv")])
        else:                          # Debian / Ubuntu without python3-venv: the environment without pip, pip from PyPA
            get_pip = target / ".venv" / "get-pip.py"
            steps.append([sys.executable, "-m", "venv", "--without-pip", str(target / ".venv")])
            download[GET_PIP_URL] = str(get_pip)
            steps.append([str(py), str(get_pip)])
    steps.append([str(py), "-m", "pip", "install", "--upgrade", "pip"])
    steps.append([str(py), "-m", "pip", "install", "-e", spec])
    steps += [[str(py), "-m", "pip", "install", "-e", d] for d in mods]
    optional = [[str(py), "-m", "pip", "install", *optional_requirements(e)] for e in extras if e in OPTIONAL]
    return {"target": str(target), "python": str(py), "commands": steps, "optional": optional, "download": download,
            "calculix": {"url": CCX_URL, "dest": str(target / CCX_DEST)} if (calculix and not posix) else None,
            "launchers": [str(target / n) for n in launcher_names(posix)],
            "shortcuts": shortcuts and (not posix or "ui" in extras)}


def install_calculix(target: Path, url: str = CCX_URL, expected_sha256: str = CCX_SHA256) -> Path:
    """Download CalculiX 2.23 for Windows (GPL, dhondt.de), verify SHA-256, and extract ccx_static.exe to tools/calculix/."""
    dest = target / CCX_DEST
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(">", "download", url, flush=True)
    fd, tmp_name = tempfile.mkstemp(prefix="feab-ccx-", suffix=".zip")
    os.close(fd)
    tmp = Path(tmp_name)
    try:
        with urllib.request.urlopen(url, timeout=120) as r, tmp.open("wb") as f:
            shutil.copyfileobj(r, f)
        h = hashlib.sha256()
        with tmp.open("rb") as f:
            for block in iter(lambda: f.read(1 << 20), b""):
                h.update(block)
        digest = h.hexdigest()
        if expected_sha256 and digest != expected_sha256:
            raise RuntimeError(f"CalculiX archive SHA-256 {digest} != expected {expected_sha256}")
        with zipfile.ZipFile(tmp) as z:
            with z.open(CCX_ZIP_MEMBER) as src, dest.open("wb") as out:
                shutil.copyfileobj(src, out)
    finally:
        tmp.unlink(missing_ok=True)
    print("CalculiX installed:", dest, flush=True)
    return dest


def write_launchers(target: Path, posix: bool = not WINDOWS) -> list[str]:
    out = []
    if posix:
        for name, args in POSIX_LAUNCHERS.items():
            p = target / name
            p.write_text(POSIX_HEAD + f'exec "$HERE/.venv/bin/python" -E {args} "$@"\n', encoding="ascii", newline="")
            p.chmod(0o755)
            out.append(str(p))
        return out
    for name, line in LAUNCHERS.items():
        p = target / name
        p.write_text(HEAD + line + "\r\n", encoding="ascii", newline="")
        out.append(str(p))
    return out


def desktop_file() -> Path:
    """The menu entry of FEAB on Linux (freedesktop: XDG_DATA_HOME/applications, default ~/.local/share)."""
    data = os.environ.get("XDG_DATA_HOME") or str(Path.home() / ".local" / "share")
    return Path(data) / "applications" / "feab.desktop"


def make_desktop_entry(target: Path) -> list[str]:
    f = desktop_file()
    f.parent.mkdir(parents=True, exist_ok=True)
    icon = ROOT / APP_PNG
    f.write_text("[Desktop Entry]\nType=Application\nName=FEAB\nComment=Finite element analysis\n"
                 f'Exec="{target / "feab-ui"}" %f\nPath={target}\n' + (f"Icon={icon}\n" if icon.is_file() else "")
                 + "Terminal=false\nCategories=Science;Engineering;\n", encoding="utf-8")
    return [str(f)]


def make_shortcuts(target: Path, posix: bool = not WINDOWS) -> list[str]:
    """Start menu shortcuts to the launchers and a desktop shortcut to the window (PowerShell WScript.Shell) with the icon
    of FEAB (`APP_ICON`, the picture of FEA Studio); [] when PowerShell is not there. On Linux the menu entry
    (`make_desktop_entry`)."""
    if posix:
        return make_desktop_entry(target)
    ps = shutil.which("powershell")
    if ps is None:
        return []
    menu = start_menu()
    menu.mkdir(parents=True, exist_ok=True)
    links = [(menu / (Path(name).stem + ".lnk"), name) for name in ("FEAB.bat", "FEAB MCP.bat")]
    if (desk := desktop_dir()) is not None:
        links.append((desk / "FEAB.lnk", "FEAB.bat"))
    made = []
    for lnk, name in links:
        script = (f"$s=(New-Object -ComObject WScript.Shell).CreateShortcut('{lnk}');"
                  f"$s.TargetPath='{target / name}';$s.WorkingDirectory='{target}';"
                  + (f"$s.IconLocation='{ROOT / APP_ICON},0';" if (ROOT / APP_ICON).is_file() else "") + "$s.Save()")
        if subprocess.run([ps, "-NoProfile", "-Command", script], capture_output=True).returncode == 0:
            made.append(str(lnk))
    return made


def start_menu() -> Path:
    return Path(os.environ.get("APPDATA", "")) / "Microsoft/Windows/Start Menu/Programs/FEAB"


def desktop_dir() -> Path | None:
    """The user's desktop folder (also when it is redirected, e.g. to OneDrive); None when Windows does not give one."""
    if not WINDOWS:
        return None
    import ctypes
    buf = ctypes.create_unicode_buffer(260)
    if ctypes.windll.shell32.SHGetFolderPathW(None, 0x10, None, 0, buf) != 0 or not buf.value:   # CSIDL_DESKTOPDIRECTORY
        return None
    return Path(buf.value)


def _points_to(lnk: Path, target: Path) -> bool:
    """The shortcut starts a launcher of `target` (a .lnk keeps its target path as text)."""
    keys = [str(target).lower().encode(enc) for enc in ("utf-16-le", "mbcs" if os.name == "nt" else "utf-8", "utf-8")]
    return any(k in lnk.read_bytes().lower() for k in keys)


def _menu_points_to(target: Path) -> bool:
    """The Start menu shortcuts of FEAB start the launchers of `target`, so the uninstallation of another copy leaves them."""
    links = list(start_menu().glob("*.lnk"))
    return bool(links) and all(_points_to(lk, target) for lk in links)


def uninstall(target: Path, dry_run: bool = False) -> list[str]:
    """Remove the environment, the launchers and the Start menu folder of an installation; the removed (or, dry run, the
    existing) paths. Refused from the Python of that environment (it cannot delete itself)."""
    venv = target / ".venv"
    if Path(sys.prefix).resolve() == venv.resolve():
        raise SystemExit("run the uninstaller with a Python outside the FEAB environment (Uninstall FEAB.bat does)")
    items = [venv, *(f for n in (*LAUNCHERS, *POSIX_LAUNCHERS) if (f := target / n).is_file())]   # files only
    if WINDOWS and _menu_points_to(target):
        items.append(start_menu())
    if WINDOWS and (desk := desktop_dir()) is not None and (lnk := desk / "FEAB.lnk").is_file() and _points_to(lnk, target):
        items.append(lnk)                                         # the desktop shortcut of this copy only
    if not WINDOWS and desktop_file().is_file() and str(target) in desktop_file().read_text(encoding="utf-8", errors="replace"):
        items.append(desktop_file())
    out = [str(p) for p in items if p.exists()]
    if not dry_run:
        for p in items:
            if p.is_dir() and p in (venv, start_menu()):         # the only folders an installation makes
                shutil.rmtree(p)
            elif p.is_file():
                p.unlink()
    return out


GMSH_CHECK = ("import importlib.util as u\n"
              "try:\n import gmsh; gmsh.initialize(['-noenv'], readConfigFiles=False); gmsh.finalize(); g = 'ok'\n"
              "except BaseException as e:\n g = f'{type(e).__name__}: {e}'\n"
              "r = 'rslab' if u.find_spec('rslab') else 'scipy (rslab not installed)'\n")


def doctor(target: Path) -> dict:
    """What FEAB finds with the code and the Python of the installation: whether Gmsh starts, the direct solver, the
    CalculiX and MYSTRAN executables."""
    py = venv_python(target)
    code = (GMSH_CHECK + "import json; from feab.backends import EXE, find_tool; from feab.backends.calculix.run import find_ccx\n"
            "m = find_tool('FEAB_MYSTRAN', 'mystran', ['mystran' + EXE], ('mystran',))\n"
            "print(json.dumps({'gmsh': g, 'solver': r, 'ccx': str(find_ccx() or ''), 'mystran': str(m or '')}))")
    r = subprocess.run([str(py if py.is_file() else sys.executable), "-c", code], capture_output=True, text=True, cwd=str(ROOT))
    try:
        return json.loads(r.stdout.strip().splitlines()[-1])
    except (IndexError, json.JSONDecodeError):
        return {"error": (r.stderr or r.stdout).strip()[-400:]}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="install.py", description="Install FEAB into a virtual environment.")
    ap.add_argument("--target", default=str(ROOT), help="folder of the installation (default: the FEAB folder)")
    ap.add_argument("--extras", default=None, help=f"comma separated: {', '.join(EXTRAS)} ('' = core only; default "
                    f"{default_extras()!r} here)")
    ap.add_argument("--modules", default="", help="optional modules of modules/ to add, comma separated (e.g. nastran) "
                    f"to the default ones ({', '.join(DEFAULT_MODULES)}); 'none' leaves those out")
    ap.add_argument("--no-shortcuts", action="store_true")
    ap.add_argument("--calculix", action="store_true", help="download CalculiX 2.23 (GPL, dhondt.de) into tools/calculix/ (Windows)")
    ap.add_argument("--no-calculix", action="store_true", help="do not prompt to download CalculiX")
    ap.add_argument("--calculix-only", action="store_true", help="only download CalculiX into --target and exit")
    ap.add_argument("--dry-run", action="store_true", help="print the plan and change nothing")
    ap.add_argument("--uninstall", action="store_true", help="remove the environment, the launchers and the shortcuts")
    a = ap.parse_args(argv)
    if a.calculix_only:
        if not WINDOWS:
            print("automatic CalculiX download is for Windows (on Linux install calculix-ccx)", file=sys.stderr)
            return 1
        try:
            install_calculix(Path(a.target).resolve())
            return 0
        except Exception as e:
            print(f"CalculiX download failed: {e}", file=sys.stderr)
            return 1
    if a.uninstall:
        gone = uninstall(Path(a.target).resolve(), a.dry_run)
        print(("would remove: " if a.dry_run else "removed: ") + (", ".join(gone) or "nothing (not installed)"))
        return 0
    if sys.version_info < (3, 11):
        print(f"FEAB needs Python 3.11 or newer (this is {sys.version.split()[0]})", file=sys.stderr)
        return 1
    target = Path(a.target).resolve()
    extras = default_extras() if a.extras is None else a.extras
    p = plan(target, [x for x in extras.split(",") if x], chosen_modules(a.modules), not a.no_shortcuts,
             calculix=a.calculix)
    if a.dry_run:
        print(json.dumps(p, indent=1))
        return 0
    target.mkdir(parents=True, exist_ok=True)
    for cmd in p["commands"]:
        for url, dest in p["download"].items():          # get-pip.py, after the environment folder exists
            if cmd[-1] == dest and not Path(dest).is_file():
                print(">", "download", url, flush=True)
                import urllib.request
                urllib.request.urlretrieve(url, dest)
        print(">", " ".join(cmd), flush=True)
        if subprocess.run(cmd).returncode != 0:
            print("installation failed at the step above", file=sys.stderr)
            return 1
    for cmd in p["optional"]:
        print(">", " ".join(cmd), flush=True)
        if subprocess.run(cmd).returncode != 0:
            print("warning: the step above failed; FEAB solves with SciPy instead (slower, more memory)", file=sys.stderr)
    print("launchers:", ", ".join(write_launchers(target)))
    if p["shortcuts"]:
        made = make_shortcuts(target)
        print("shortcuts:" if WINDOWS else "menu entry:", ", ".join(made) or "not made (no PowerShell)")
    if a.calculix:
        if WINDOWS:
            try:
                install_calculix(target)
            except Exception as e:
                print(f"warning: CalculiX download failed ({e})", file=sys.stderr)
        else:
            print("note: automatic CalculiX download is for Windows; on Linux install calculix-ccx or conda-forge calculix")
    d = doctor(target)
    if "error" in d:
        print("check failed:", d["error"], file=sys.stderr)
        return 1
    if WINDOWS and not a.calculix and not a.no_calculix and not d.get("ccx") and sys.stdin.isatty():
        try:
            ans = input("CalculiX (ccx) not found. Download CalculiX 2.23 (~59 MB, GPL, dhondt.de) into tools/calculix? [y/N] ").strip().lower()
        except EOFError:
            ans = ""
        if ans in ("y", "yes", "a", "ano"):
            try:
                install_calculix(target)
                d = doctor(target)
            except Exception as e:
                print(f"warning: CalculiX download failed ({e})", file=sys.stderr)
    print("Gmsh:", d["gmsh"] if d["gmsh"] == "ok" else f"does not start ({d['gmsh']})")
    if d["gmsh"] != "ok" and not WINDOWS:
        print("  Gmsh needs the libraries libGLU, libXcursor, libXft, libXinerama (Debian/Ubuntu: apt install libglu1-mesa "
              "libxcursor1 libxft2 libxinerama1); without admin rights ask the administrator, or use a conda Python "
              "(conda install -c conda-forge gmsh python-gmsh)")
    print("solver:", d["solver"])
    print("CalculiX:", d.get("ccx") or "not found (set FEAB_CCX or put it in tools/calculix)")
    print("MYSTRAN:", d.get("mystran") or "not found (optional: tools/mystran)")
    return 0 if d["gmsh"] == "ok" else 2


if __name__ == "__main__":
    sys.exit(main())
