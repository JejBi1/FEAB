"""FEAB installer for Windows (standard library only; no admin rights, everything in one folder).

    python installer/install.py [--target DIR] [--extras ui,mcp,direct] [--modules nastran] [--no-shortcuts] [--dry-run]
    python installer/install.py --uninstall [--target DIR] [--dry-run]

Steps: a virtual environment `.venv` in the target folder (the FEAB folder by default), `pip install` of FEAB with the
extras (ui = the window, mcp = the MCP server, direct = rslab) and of the optional modules of `modules/` (e.g. nastran =
the Nastran cross-check), launchers `FEAB.bat` (window), `FEAB MCP.bat` (MCP server, stdio) and `FEAB shell.bat` (a
console in the environment), Start menu shortcuts (Windows, through PowerShell; skipped when it is not available), and
`doctor`: the found CalculiX and MYSTRAN executables (FEAB_CCX / FEAB_MYSTRAN, tools/, an installed FEA Studio, PATH).
`--dry-run` prints the plan as JSON and changes nothing. `--uninstall` removes what the installation made (`.venv`, the
launchers, the Start menu folder FEAB), never the FEAB files or projects; it must run from a Python outside that `.venv`
(`Uninstall FEAB.bat` takes the base Python of the environment).
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]               # the FEAB folder (pyproject.toml, feab/, modules/)
EXTRAS = ("ui", "mcp", "direct")
APP_ICON = Path("feab/ui/data/app.ico")                   # icon of the shortcuts, in the FEAB folder (ROOT)
LAUNCHERS = {
    "FEAB.bat": 'start "" "%~dp0.venv\\Scripts\\pythonw.exe" -E -m feab.ui %*',
    "FEAB MCP.bat": '"%~dp0.venv\\Scripts\\python.exe" -E -m feab.mcp %*',
    "FEAB shell.bat": 'cmd /k ""%~dp0.venv\\Scripts\\activate.bat""',
}
HEAD = "@echo off\r\nrem FEAB launcher (written by installer/install.py)\r\nset \"PYTHONHOME=\"\r\nset \"PYTHONPATH=\"\r\ncd /d \"%~dp0\"\r\n"


def venv_python(target: Path) -> Path:
    return target / ".venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")


def plan(target: Path, extras: list[str], modules: list[str], shortcuts: bool) -> dict:
    """The steps (commands and files) of an installation."""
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
    py = venv_python(target)
    spec = f"{ROOT}[{','.join(extras)}]" if extras else str(ROOT)
    steps = []
    if not py.is_file():
        steps.append([sys.executable, "-m", "venv", str(target / ".venv")])
    steps.append([str(py), "-m", "pip", "install", "--upgrade", "pip"])
    steps.append([str(py), "-m", "pip", "install", "-e", spec])
    steps += [[str(py), "-m", "pip", "install", "-e", d] for d in mods]
    return {"target": str(target), "python": str(py), "commands": steps,
            "launchers": [str(target / n) for n in LAUNCHERS], "shortcuts": shortcuts and os.name == "nt"}


def write_launchers(target: Path) -> list[str]:
    out = []
    for name, line in LAUNCHERS.items():
        p = target / name
        p.write_text(HEAD + line + "\r\n", encoding="ascii", newline="")
        out.append(str(p))
    return out


def make_shortcuts(target: Path) -> list[str]:
    """Start menu shortcuts to the launchers (PowerShell WScript.Shell) with the icon of FEAB (`APP_ICON`, the picture of
    FEA Studio); [] when PowerShell is not there."""
    ps = shutil.which("powershell")
    if ps is None:
        return []
    menu = start_menu()
    menu.mkdir(parents=True, exist_ok=True)
    made = []
    for name in ("FEAB.bat", "FEAB MCP.bat"):
        lnk = menu / (Path(name).stem + ".lnk")
        script = (f"$s=(New-Object -ComObject WScript.Shell).CreateShortcut('{lnk}');"
                  f"$s.TargetPath='{target / name}';$s.WorkingDirectory='{target}';"
                  + (f"$s.IconLocation='{ROOT / APP_ICON},0';" if (ROOT / APP_ICON).is_file() else "") + "$s.Save()")
        if subprocess.run([ps, "-NoProfile", "-Command", script], capture_output=True).returncode == 0:
            made.append(str(lnk))
    return made


def start_menu() -> Path:
    return Path(os.environ.get("APPDATA", "")) / "Microsoft/Windows/Start Menu/Programs/FEAB"


def _menu_points_to(target: Path) -> bool:
    """The Start menu shortcuts of FEAB start the launchers of `target` (a .lnk keeps its target path as text), so the
    uninstallation of another copy leaves them."""
    links = list(start_menu().glob("*.lnk"))
    keys = [str(target).lower().encode(enc) for enc in ("utf-16-le", "mbcs" if os.name == "nt" else "utf-8", "utf-8")]
    return bool(links) and all(any(k in lk.read_bytes().lower() for k in keys) for lk in links)


def uninstall(target: Path, dry_run: bool = False) -> list[str]:
    """Remove the environment, the launchers and the Start menu folder of an installation; the removed (or, dry run, the
    existing) paths. Refused from the Python of that environment (it cannot delete itself)."""
    venv = target / ".venv"
    if Path(sys.prefix).resolve() == venv.resolve():
        raise SystemExit("run the uninstaller with a Python outside the FEAB environment (Uninstall FEAB.bat does)")
    items = [venv, *(target / n for n in LAUNCHERS), *([start_menu()] if os.name == "nt" and _menu_points_to(target) else [])]
    out = [str(p) for p in items if p.exists()]
    if not dry_run:
        for p in items:
            if p.is_dir():
                shutil.rmtree(p)
            elif p.exists():
                p.unlink()
    return out


def doctor(target: Path) -> dict:
    """The external programs FEAB finds (with the FEAB code of the installation)."""
    py = venv_python(target)
    code = ("import json; from feab.backends import EXE, find_tool; from feab.backends.calculix.run import find_ccx;"
            "m = find_tool('FEAB_MYSTRAN', 'mystran', ['mystran' + EXE], ('mystran',));"
            "print(json.dumps({'ccx': str(find_ccx() or ''), 'mystran': str(m or '')}))")
    r = subprocess.run([str(py if py.is_file() else sys.executable), "-c", code], capture_output=True, text=True, cwd=str(ROOT))
    try:
        return json.loads(r.stdout.strip().splitlines()[-1])
    except (IndexError, json.JSONDecodeError):
        return {"error": (r.stderr or r.stdout).strip()[-400:]}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="install.py", description="Install FEAB into a virtual environment.")
    ap.add_argument("--target", default=str(ROOT), help="folder of the installation (default: the FEAB folder)")
    ap.add_argument("--extras", default="ui,mcp,direct", help=f"comma separated: {', '.join(EXTRAS)} ('' = core only)")
    ap.add_argument("--modules", default="", help="optional modules of modules/ (e.g. nastran)")
    ap.add_argument("--no-shortcuts", action="store_true")
    ap.add_argument("--dry-run", action="store_true", help="print the plan and change nothing")
    ap.add_argument("--uninstall", action="store_true", help="remove the environment, the launchers and the shortcuts")
    a = ap.parse_args(argv)
    if a.uninstall:
        gone = uninstall(Path(a.target).resolve(), a.dry_run)
        print(("would remove: " if a.dry_run else "removed: ") + (", ".join(gone) or "nothing (not installed)"))
        return 0
    if sys.version_info < (3, 11):
        print(f"FEAB needs Python 3.11 or newer (this is {sys.version.split()[0]})", file=sys.stderr)
        return 1
    target = Path(a.target).resolve()
    p = plan(target, [x for x in a.extras.split(",") if x], [x for x in a.modules.split(",") if x], not a.no_shortcuts)
    if a.dry_run:
        print(json.dumps(p, indent=1))
        return 0
    target.mkdir(parents=True, exist_ok=True)
    for cmd in p["commands"]:
        print(">", " ".join(cmd), flush=True)
        if subprocess.run(cmd).returncode != 0:
            print("installation failed at the step above", file=sys.stderr)
            return 1
    print("launchers:", ", ".join(write_launchers(target)))
    if p["shortcuts"]:
        print("Start menu:", ", ".join(make_shortcuts(target)) or "not made (no PowerShell)")
    d = doctor(target)
    print("CalculiX:", d.get("ccx") or "not found (set FEAB_CCX or put it in tools/calculix)")
    print("MYSTRAN:", d.get("mystran") or "not found (optional: tools/mystran)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
