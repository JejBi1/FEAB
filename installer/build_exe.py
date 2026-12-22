"""Build the offline Windows installer dist/FEAB-Setup-<version>-<commit>.exe (Inno Setup; standard library only).

    python installer/build_exe.py [--modules feab-fracture,...] [--out dist] [--stage .scratch/exe] [--iscc PATH] [--no-compile] [--keep]
                                  [--include-untracked]

The setup holds everything, so it installs without internet and without admin rights:
- its own Python (the relocatable CPython of the NuGet package `python`, `PYTHON_VERSION`, checked by `PYTHON_SHA256`;
  the same version as the development `.venv`),
- the libraries of FEAB with the extras ui, mcp and direct (the window, the MCP server, the direct solver rslab), pinned
  to the versions of the local `.venv` (`pip freeze` as constraints) so the setup carries the tested set,
- the FEAB files of the package (`installer/package.py`: what git tracks, without tests, tools/ and the PDFs; a module
  that is not committed yet needs `--include-untracked`).
- the optional modules of MODULES (they need no other program; `--modules` chooses others). The cross-check modules for Nastran and Ansys
  are not among them (as `Install FEAB.bat` without `--modules`). The user switches a module off in the window, Tools > Optional modules.

FEAB runs from its folder, not as an installed wheel (the code finds `examples/`, `tools/` and its code digest by
`parents[2]`), so `python/Lib/site-packages/feab.pth` puts the install folder on `sys.path` by a relative line and the
folder can be anywhere. The launchers and shortcuts start Python with -I (isolated): the working folder is not on
`sys.path`, the user site-packages and the PYTHON* variables are ignored, and feab.pth still finds FEAB. The Python of
the setup is trimmed like `installer/bundle.py` (test and build packages, static `.lib` files, headers, unused VTK
modules) and compiled to `.pyc` (checked hash, valid whatever the file times), so the first start is not slowed down
and an installation into Program Files works without writing `__pycache__`. Nothing in
the setup names the build folder: the .pyc carry `FEAB/...` paths, requirements-installed.txt is `name==version` and the
`direct_url.json` of the modules installed from the stage is removed.

Steps: download Python (cached in the stage), unpack it, pip install, trim, write `feab.pth` and the launchers, a smoke test
of the staged tree (imports, `feab version`, Gmsh starts), then `ISCC installer/FEAB.iss`. Inno Setup 6 is found in the
usual folders, on PATH or by `--iscc` / the environment variable ISCC.
"""
from __future__ import annotations

import argparse
import fnmatch
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import tomllib
import urllib.request
import zipfile
from pathlib import Path

from package import ROOT, files as source_files, stamp, version

PYTHON_VERSION = "3.11.9"
PYTHON_URL = f"https://www.nuget.org/api/v2/package/python/{PYTHON_VERSION}"
PYTHON_SHA256 = "9283876d58c017e0e846f95b490da3bca0fc0a6ee1134b2870677cfb7eec3c67"
EXTRAS = ("ui", "mcp", "direct")
ISS = ROOT / "installer" / "FEAB.iss"

# relative to the Python folder of the setup (the layout of a venv and of the NuGet Python agree below Lib/)
TRIM = (
    "Include/*",
    "libs/*",
    "*.lib",
    "*.a",
    "*.pyi",
    "*/__pycache__/*",
    "*.pyc",
    "share/*",
    "Lib/gmsh.jl",
    "Lib/test/*",
    "Lib/idlelib/*",
    "Lib/tkinter/*",
    "Lib/turtledemo/*",
    "Lib/ensurepip/*",
    "Lib/lib2to3/tests/*",
    "DLLs/_tkinter.pyd",
    "DLLs/tcl86t.dll",
    "DLLs/tk86t.dll",
    "tcl/*",
    "Lib/site-packages/pip*",
    "Lib/site-packages/setuptools*",
    "Lib/site-packages/_distutils_hack*",
    "Lib/site-packages/distutils-precedence.pth",
    "Lib/site-packages/vtkmodules/vtkCharts*",
    "Lib/site-packages/vtkmodules/vtkGeovis*",
    "Lib/site-packages/vtkmodules/vtkInfovis*",
    "Lib/site-packages/vtkmodules/vtkParallel*",
    "Lib/site-packages/vtkmodules/vtkRenderingVR*",
    "Lib/site-packages/vtkmodules/vtkRenderingRayTracing*",
    "Lib/site-packages/vtkmodules/vtkTesting*",
    "Lib/site-packages/vtkmodules/vtkViews*",
    "Lib/site-packages/vtkmodules/vtkWeb*",
    "Lib/site-packages/vtkmodules/vtkIOExportPDF*",
)
# Scripts/ of the NuGet Python holds pip's .exe wrappers with an absolute path of the build machine: dropped
TRIM_DIRS = ("Scripts",)

MODULES = ("feab-fracture", "feab-space", "feab-fatigue", "feab-machine")      # optional modules installed in the setup (folders of modules/)

LAUNCHERS = {   # in the install folder, for the MCP configuration of a client and for a console; the window has shortcuts
    # -I: the caller's folder is not on sys.path (FEAB CLI.bat runs in it), no user site-packages; feab.pth finds FEAB
    "FEAB.bat": 'start "" "%~dp0python\\pythonw.exe" -I -m feab.ui %*',
    "FEAB MCP.bat": '"%~dp0python\\python.exe" -I -m feab.mcp %*',
    "FEAB CLI.bat": '"%~dp0python\\python.exe" -I -m feab %*',
    "FEAB shell.bat": 'cmd /k "set "PATH=%~dp0python;%PATH%" && echo FEAB: python -I -m feab --help"',
}
HEAD = "@echo off\r\nrem FEAB launcher (written by installer/build_exe.py)\r\nset \"PYTHONHOME=\"\r\nset \"PYTHONPATH=\"\r\n"
HEAD_CD = "cd /d \"%~dp0\"\r\n"


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def run(cmd: list[str], **kw) -> None:
    log("  $ " + " ".join(cmd))
    subprocess.run(cmd, check=True, **kw)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def fetch_python(cache: Path) -> Path:
    """The NuGet package of CPython (cached); its hash must be `PYTHON_SHA256` when that is set."""
    pkg = cache / f"python.{PYTHON_VERSION}.nupkg"
    if not pkg.is_file():
        cache.mkdir(parents=True, exist_ok=True)
        log(f"downloading {PYTHON_URL}")
        tmp = pkg.with_suffix(".part")
        with urllib.request.urlopen(PYTHON_URL, timeout=120) as r, tmp.open("wb") as f:
            shutil.copyfileobj(r, f)
        tmp.replace(pkg)
    digest = sha256(pkg)
    if PYTHON_SHA256 and digest != PYTHON_SHA256:
        pkg.unlink()
        raise SystemExit(f"{pkg.name}: SHA-256 {digest} is not the expected {PYTHON_SHA256}")
    log(f"{pkg.name}: SHA-256 {digest}")
    return pkg


def unpack_python(pkg: Path, dest: Path) -> Path:
    """The `tools/` folder of the NuGet package = a complete relocatable Python (python.exe, pythonw.exe, Lib, DLLs)."""
    with zipfile.ZipFile(pkg) as z:
        for info in z.infolist():
            name = info.filename.replace("\\", "/")
            if not name.startswith("tools/") or name.endswith("/"):
                continue
            target = dest / name[len("tools/"):]
            target.parent.mkdir(parents=True, exist_ok=True)
            with z.open(info) as src, target.open("wb") as out:
                shutil.copyfileobj(src, out)
    py = dest / "python.exe"
    if not py.is_file():
        raise SystemExit(f"{pkg.name} has no tools/python.exe")
    return py


def requirements() -> list[str]:
    p = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    req = list(p["dependencies"])
    for e in EXTRAS:
        req += p["optional-dependencies"][e]
    return req


def constraints(path: Path) -> Path | None:
    """`pip freeze` of the local .venv without the editable FEAB packages: the setup installs the versions tested here."""
    venv_py = ROOT / ".venv" / "Scripts" / "python.exe"
    if not venv_py.is_file():
        log("no local .venv: the newest versions of the libraries are installed (no constraints)")
        return None
    r = subprocess.run([str(venv_py), "-m", "pip", "freeze", "--exclude-editable"], capture_output=True, text=True,
                       check=True)
    lines = [ln for ln in r.stdout.splitlines() if ln and not ln.startswith(("-e", "#")) and "@" not in ln]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def installed_versions(py: Path, env: dict, *flags: str) -> str:
    """requirements-installed.txt: `name==version` of each library of the setup's Python. Not `pip freeze`, which writes
    `name @ file:///<stage>` for a module installed from the stage folder (the path of the build machine)."""
    r = subprocess.run([str(py), *flags, "-m", "pip", "list", "--format=freeze"], capture_output=True, text=True, env=env,
                       check=True)
    keep = [ln for ln in r.stdout.splitlines() if re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*==[^\s@/\\]+", ln)
            and ln.split("==")[0].lower() not in ("pip", "setuptools", "wheel")]        # pip and setuptools are trimmed
    return "\n".join(keep) + "\n"


def drop_local_urls(site: Path) -> int:
    """Remove the `direct_url.json` of the packages installed from a folder (the modules): it holds the file:/// URL of
    the stage. Nothing reads it at run time."""
    gone = 0
    for f in site.glob("*.dist-info/direct_url.json"):
        f.unlink()
        gone += 1
    return gone


def compile_cmd(py: Path, app: Path, *flags: str) -> list[str]:
    """compileall of the staged folder: checked-hash .pyc (valid whatever the file times) whose source path is
    `FEAB/...`, not the stage path of the build machine (Python shows the real path at run time anyway); -f rewrites
    the .pyc that the smoke test left."""
    return [str(py), *flags, "-m", "compileall", "-q", "-f", "-j", "0", "--invalidation-mode", "checked-hash",
            "-s", str(app), "-p", "FEAB", str(app)]


def check_modules(names: list[str], modules: tuple) -> None:
    """Every module of the setup is among the package files (a module git does not track needs --include-untracked)."""
    if missing := [m for m in modules if f"modules/{m}/pyproject.toml" not in names]:
        raise SystemExit(f"module(s) {', '.join(missing)} are not among the files git tracks: commit them, or build with "
                         "--include-untracked")


def trim(pydir: Path, patterns: tuple = TRIM, dirs: tuple = TRIM_DIRS) -> tuple[int, int]:
    n = size = 0
    for d in dirs:
        p = pydir / d
        if p.is_dir():
            for f in p.rglob("*"):
                if f.is_file():
                    n += 1
                    size += f.stat().st_size
            shutil.rmtree(p)
    for f in sorted(pydir.rglob("*"), reverse=True):
        rel = f.relative_to(pydir).as_posix()
        if f.is_file() and any(fnmatch.fnmatch(rel, p) for p in patterns):
            n += 1
            size += f.stat().st_size
            f.unlink()
        elif f.is_dir() and not any(f.iterdir()):
            f.rmdir()
    return n, size


def write_launchers(app: Path) -> None:
    for name, line in LAUNCHERS.items():
        head = HEAD if name == "FEAB shell.bat" else HEAD + HEAD_CD
        if name in ("FEAB CLI.bat", "FEAB MCP.bat"):   # the caller's folder stays: projects and ZIPs given relatively, and
            head = HEAD                                 # the MCP server writes into the folder of its client, not into FEAB
        (app / name).write_text(head + line + "\r\n", encoding="ascii", newline="")


def smoke_test(py: Path, app: Path) -> dict:
    """The staged tree works on its own: imports of every library, `feab version`, Gmsh initialises."""
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    # FEAB imports vtkmodules only (never `import vtk`, which needs the trimmed VTK modules)
    code = ("import sys, feab, numpy, scipy, numba, gmsh, rslab, PySide6, PIL, mcp, uvicorn;"
            "import feab.ui.viewer, feab.report.images, feab.mcp, feab.cli;"
            "from vtkmodules.vtkCommonCore import vtkVersion;"
            "from feab.app.results_file import code_digest;"
            "from feab.mesh import GMSH_ARGV; gmsh.initialize(GMSH_ARGV, readConfigFiles=False); gmsh.finalize();"
            "from feab import modules; found = {m.name for m in modules.installed()};"
            f"assert found == set({sorted(MODULES)!r}), found;"
            "from feab.app import Session; Session.commands();"
            "import json; print(json.dumps({'python': sys.version.split()[0], 'prefix': sys.prefix, 'feab': feab.__file__,"
            " 'version': feab.__version__, 'code_digest': code_digest(), 'numpy': numpy.__version__,"
            " 'vtk': vtkVersion.GetVTKVersion(), 'gmsh': gmsh.__version__}))")
    r = subprocess.run([str(py), "-I", "-B", "-c", code], cwd=str(app.parent / "cache"), capture_output=True, text=True,
                       env=env)    # -I as the launchers: FEAB is found through feab.pth alone; -B: no .pyc with the stage path
    if r.returncode != 0:
        raise SystemExit(f"smoke test failed:\n{r.stdout}\n{r.stderr}")
    info = json.loads(r.stdout.strip().splitlines()[-1])
    if not Path(info["feab"]).resolve().is_relative_to(app.resolve()):
        raise SystemExit(f"smoke test imported FEAB from {info['feab']}, not from the staged folder {app}")
    return info


def find_iscc(given: str | None) -> Path:
    cands = [given, os.environ.get("ISCC"), shutil.which("iscc")]
    for base in (os.environ.get("LOCALAPPDATA", "") + r"\Programs", os.environ.get("ProgramFiles(x86)", ""),
                 os.environ.get("ProgramFiles", "")):
        if base:
            cands.append(str(Path(base) / "Inno Setup 6" / "ISCC.exe"))
    for c in cands:
        if c and Path(c).is_file():
            return Path(c)
    raise SystemExit("Inno Setup 6 (ISCC.exe) was not found: winget install JRSoftware.InnoSetup, or --iscc PATH")


def numeric_version(v: str) -> str:
    """0.1.0.dev0 -> 0.1.0.0 (the file version of Windows has four numbers)."""
    nums = []
    for part in v.split("."):
        digits = "".join(ch for ch in part if ch.isdigit())
        nums.append(digits or "0")
    return ".".join((nums + ["0"] * 4)[:4])


def build(out: Path, stage: Path, iscc: str | None, compile_pyc: bool, keep: bool, untracked: bool = False) -> dict:
    t0 = time.time()
    ver, commit = version(), stamp()
    iscc_exe = find_iscc(iscc)
    names = source_files(ROOT, untracked)
    check_modules(names, MODULES)
    app = stage / "FEAB"
    if app.exists():
        shutil.rmtree(app)
    app.mkdir(parents=True)

    log(f"FEAB {ver} ({commit}): copying the package files")
    for n in names:
        dst = app / n
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / n, dst)
    for n in ("Install FEAB.bat", "Uninstall FEAB.bat"):     # the ZIP installation; the setup has its own
        (app / n).unlink(missing_ok=True)

    pydir = app / "python"
    py = unpack_python(fetch_python(stage / "cache"), pydir)
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env["PIP_DISABLE_PIP_VERSION_CHECK"] = "1"
    run([str(py), "-E", "-m", "ensurepip", "--default-pip"], env=env, stdout=subprocess.DEVNULL)
    cons = constraints(stage / "constraints.txt")
    cmd = [str(py), "-E", "-m", "pip", "install", "--no-warn-script-location", "--only-binary=:all:", *requirements()]
    if cons:
        cmd += ["-c", str(cons)]
    run(cmd, env=env)
    for m in MODULES:                                        # a real installation: FEAB finds a module by its entry point
        src = app / "modules" / m
        run([str(py), "-E", "-m", "pip", "install", "--no-deps", "--no-warn-script-location", str(src)], env=env)
        for d in (src / "build", *src.glob("*.egg-info")):
            shutil.rmtree(d, ignore_errors=True)
    freeze = installed_versions(py, env, "-E")
    drop_local_urls(pydir / "Lib" / "site-packages")

    n, size = trim(pydir)
    log(f"trimmed {n} files, {size / 2**20:.0f} MB")
    (pydir / "Lib" / "site-packages" / "feab.pth").write_text("../../..\n", encoding="ascii")
    write_launchers(app)
    (app / "requirements-installed.txt").write_text(freeze, encoding="utf-8")

    info = smoke_test(py, app)
    log(f"smoke test: {info}")
    if compile_pyc:
        log("compiling .pyc")
        subprocess.run(compile_cmd(py, app, "-I"), env=env, stdout=subprocess.DEVNULL)   # a few third-party test files fail

    files = [p for p in app.rglob("*") if p.is_file()]
    raw = sum(p.stat().st_size for p in files)
    log(f"staged {len(files)} files, {raw / 2**20:.0f} MB; running Inno Setup")
    out.mkdir(parents=True, exist_ok=True)
    base = f"FEAB-Setup-{ver}-{commit}"
    built = stage / "setup"                                # not straight into out: a synced folder (Synology Drive, OneDrive)
    built.mkdir(parents=True, exist_ok=True)               # locks the new file while ISCC still writes it ("in use", error 32)
    run([str(iscc_exe), "/Q", f"/DAppVersion={ver}", f"/DAppNumVersion={numeric_version(ver)}",
         f"/DAppCommit={commit}", f"/DSourceDir={app}", f"/DRootDir={ROOT}", f"/DOutputDir={built}",
         f"/DOutputBase={base}", str(ISS)])
    exe = out / f"{base}.exe"
    exe.unlink(missing_ok=True)
    shutil.move(str(built / f"{base}.exe"), str(exe))
    result = {"exe": str(exe), "exe_mb": round(exe.stat().st_size / 2**20, 1), "staged_files": len(files),
              "staged_mb": round(raw / 2**20, 1), "python": info["python"], "code_digest": info["code_digest"],
              "minutes": round((time.time() - t0) / 60, 1)}
    if not keep:
        shutil.rmtree(app)
    return result


def main(argv: list[str] | None = None) -> int:
    global MODULES
    ap = argparse.ArgumentParser(prog="build_exe.py", description="Build the offline Windows installer of FEAB (.exe).")
    ap.add_argument("--out", default=str(ROOT / "dist"), help="output folder (default dist/)")
    ap.add_argument("--stage", default=str(ROOT / ".scratch" / "exe"), help="work folder (default .scratch/exe)")
    ap.add_argument("--iscc", help="path of ISCC.exe (Inno Setup 6)")
    ap.add_argument("--no-compile", action="store_true", help="do not precompile .pyc (smaller, slower first start)")
    ap.add_argument("--keep", action="store_true", help="keep the staged FEAB folder in the work folder")
    ap.add_argument("--modules", default=",".join(MODULES), help="optional modules in the setup, comma separated (default %(default)s)")
    ap.add_argument("--include-untracked", action="store_true",
                    help="also pack the files git does not track yet, e.g. a new module (default: tracked files only)")
    a = ap.parse_args(argv)
    MODULES = tuple(m for m in a.modules.split(",") if m)
    if bad := [m for m in MODULES if not (ROOT / "modules" / m / "pyproject.toml").is_file()]:
        raise SystemExit(f"unknown module(s) {', '.join(bad)} in --modules")
    if os.name != "nt":
        raise SystemExit("the .exe installer is built on Windows")
    res = build(Path(a.out).resolve(), Path(a.stage).resolve(), a.iscc, not a.no_compile, a.keep, a.include_untracked)
    print(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
