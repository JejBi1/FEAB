"""Build the offline Linux installer dist/FEAB-Setup-<version>-<commit>-linux-x86_64.run (standard library only).

    python installer/build_linux.py [--out dist] [--stage .scratch/linux] [--keep] [--include-untracked]

The .run file is the shell script `installer/linux_setup.sh` followed by a tar.xz archive: `sh FEAB-Setup-....run` installs
for the current user without internet, Python or admin rights. The archive holds the same as the Windows setup
(`build_exe.py`): a relocatable CPython (python-build-standalone, `PYTHON_VERSION`, checked by `PYTHON_SHA256`), the
libraries of FEAB with the extras ui, mcp and direct in the versions of the local `.venv`, the modules of `MODULES` and the
FEAB files of the package (tracked by git; `--include-untracked` adds new files). The launchers start Python with -I, the
.pyc carry `FEAB/...` paths and requirements-installed.txt is `name==version`, as in the Windows setup. The libraries are
Linux builds, so the second step runs on Linux; on Windows it is started in
WSL (the default distribution, Python 3.11 or newer; about 1.5 hours, the Windows disk is slow from there). The needed glibc is read from the tags of the installed wheels.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
from pathlib import Path

import build_exe as bx
from package import ROOT, files as source_files, stamp, version

PYTHON_VERSION = "3.11.9"                                # the version of the Windows setup
PYTHON_URL = ("https://github.com/astral-sh/python-build-standalone/releases/download/20240814/"
              f"cpython-{PYTHON_VERSION}%2B20240814-x86_64-unknown-linux-gnu-install_only_stripped.tar.gz")
PYTHON_SHA256 = "daa487c7e73005c4426ac393273117cf0e2dc4ab9b2eeda366e04cd00eea00c9"
LIB = "lib/python3.11"
# python-build-standalone links these libraries into its Python; their licence texts (python/licenses of its full archive
# of the same release) are in installer/licenses/python-build-standalone, its build names their versions and sources
PYTHON_NOTICE = (
    f"Python {PYTHON_VERSION} (CPython, python-build-standalone 20240814, with OpenSSL, libffi, bzip2, xz, zlib, SQLite, "
    "expat, mpdecimal, ncurses, libedit, libuuid, Berkeley DB, Tcl/Tk and X11 built in)",
    (f"python/{LIB}/LICENSE.txt", "installer/licenses/python-build-standalone"),
    ("Berkeley DB (Sleepycat), built into the Python of this setup (the module dbm), and the other libraries built into "
     "it: the versions and their source archives are named in https://github.com/astral-sh/python-build-standalone/blob/"
     "20240814/pythonbuild/downloads.py (the build of this Python: https://github.com/astral-sh/python-build-standalone/"
     "tree/20240814); Python itself: https://www.python.org/downloads/source/",))
TRIM = tuple(p.replace("Lib/", LIB + "/", 1) for p in bx.TRIM) + (
    "include/*", f"{LIB}/lib-dynload/_tkinter*", "lib/libtcl*", "lib/libtk*", "lib/tcl*", "lib/tk*", "lib/itcl*", "lib/thread*",
    # the tools of Qt for Python (on Linux without .exe, partly in Qt/libexec)
    *(f"{LIB}/site-packages/PySide6/{t}" for t in bx.QT_TOOLS),
    *(f"{LIB}/site-packages/PySide6/Qt/libexec/{t}" for t in bx.QT_TOOLS),
    # the Julia API of Gmsh (python/lib/gmsh.jl, not below LIB), Tix (Tcl/Tk is trimmed), the AVIF library of Pillow
    "lib/gmsh.jl", "lib/Tix*", f"{LIB}/site-packages/pillow.libs/libavif*")
KEEP = tuple(p.replace("Lib/", LIB + "/", 1) for p in bx.KEEP)
LIBRARIES = (f"{LIB}/site-packages/PySide6/Qt/lib/*.so*", f"{LIB}/site-packages/PySide6/lib*.so*",
             f"{LIB}/site-packages/vtkmodules/lib*.so*")
# libraries that the wheels ship with their symbol tables (only a debugger reads them; the loader reads .dynsym)
STRIP = (f"{LIB}/site-packages/vtkmodules/lib*.so*", f"{LIB}/site-packages/llvmlite/binding/libllvmlite.so")
# share/ is trimmed by the pattern share/* of bx.TRIM, which keeps the licence of Gmsh (KEEP)
TRIM_DIRS = tuple(p.replace("Lib/", LIB + "/", 1) for p in bx.TRIM_DIRS if p != "Scripts") + ("include",)
LAUNCHERS = {"feab-cli": "-m feab", "feab-ui": "-m feab.ui", "feab-mcp": "-m feab.mcp"}     # with -I: feab.pth finds FEAB
HEAD = ('#!/bin/sh\n# FEAB launcher (written by installer/build_linux.py)\nunset PYTHONHOME PYTHONPATH\n'
        'HERE="$(dirname "$(readlink -f "$0")")"\n')


def stage_sources(stage: Path, untracked: bool = False) -> None:
    """Step 1 (any system with git and the development .venv): the FEAB files, the versions of the libraries, the stamp."""
    names = source_files(ROOT, untracked)
    bx.check_modules(names, bx.MODULES)
    app = stage / "FEAB"
    if app.exists():
        shutil.rmtree(app)
    for n in names:
        if n.endswith(".bat"):
            continue
        dst = app / n
        dst.parent.mkdir(parents=True, exist_ok=True)
        if n.endswith(".sh"):
            dst.write_bytes((ROOT / n).read_bytes().replace(b"\r\n", b"\n"))
        else:
            shutil.copy2(ROOT / n, dst)
    (stage / "constraints.txt").unlink(missing_ok=True)
    bx.constraints(stage / "constraints.txt")
    (stage / "stamp.json").write_text(json.dumps({"version": version(), "commit": stamp()}), encoding="utf-8")


def unpack_python(stage: Path, dest: Path) -> Path:
    pkg = bx.fetch_python(stage / "cache" / f"python-{PYTHON_VERSION}-linux.tar.gz", PYTHON_URL, PYTHON_SHA256)
    with tarfile.open(pkg) as t:                          # share/ has names that differ only in case (terminfo): not needed
        t.extractall(dest.parent, [m for m in t.getmembers() if not m.name.startswith("python/share/")], filter="tar")
    return dest / "bin" / "python3"


def glibc_of(site: Path) -> str:
    """The glibc that all the installed wheels run on: per wheel the oldest manylinux tag, then the newest of them."""
    old = {"1": (2, 5), "2010": (2, 12), "2014": (2, 17)}
    need = (2, 17)
    for w in site.glob("*.dist-info/WHEEL"):
        tags = re.findall(r"manylinux(?:_(\d+)_(\d+)|(1|2010|2014))_x86_64", w.read_text(encoding="utf-8"))
        if tags:
            need = max(need, min((int(a), int(b)) if a else old[c] for a, b, c in tags))
    return f"{need[0]}.{need[1]}"


def executable(p: Path) -> bool:
    with p.open("rb") as f:
        head = f.read(4)
    return head == b"\x7fELF" or (head[:2] == b"#!" and (p.parent.name == "bin" or p.suffix == ".sh" or p.name in LAUNCHERS))


def pack(app: Path, archive: Path) -> None:
    """tar.xz of the folder: owner root, mode 755 for folders and programs, 644 for the rest (the stage may be a Windows disk)."""
    def clean(t: tarfile.TarInfo) -> tarfile.TarInfo:
        t.uid = t.gid = 0
        t.uname = t.gname = "root"
        if not t.issym():
            t.mode = 0o755 if t.isdir() or executable(app / t.name) else 0o644
        return t
    with archive.open("wb") as out:
        xz = subprocess.Popen(["xz", "-T0", "-6"], stdin=subprocess.PIPE, stdout=out)
        with tarfile.open(fileobj=xz.stdin, mode="w|") as t:
            for p in sorted(app.iterdir()):
                t.add(p, p.name, filter=clean)
        xz.stdin.close()
        if xz.wait() != 0:
            raise SystemExit("xz failed")


def header(text: str, values: dict[str, str]) -> bytes:
    """The shell script with its @NAME@ fields filled in; LINES = the line where the archive starts."""
    text = text.replace("\r\n", "\n")
    for k, v in {**values, "LINES": str(text.count("\n") + 1)}.items():
        text = text.replace(f"@{k}@", v)
    return text.encode("utf-8")


def clean_env(stage: Path) -> dict[str, str]:
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env.update(PIP_DISABLE_PIP_VERSION_CHECK="1", PYTHONNOUSERSITE="1", PIP_CACHE_DIR=str(stage / "cache" / "pip"))
    return env


def strip_symbols(pydir: Path) -> int:
    """strip --strip-unneeded of the libraries of STRIP; the bytes saved. Without strip (binutils) they stay as they are."""
    tool = shutil.which("strip")
    files = [p for g in STRIP for p in pydir.glob(g) if p.is_file() and not p.is_symlink()]
    if not tool or not files:
        bx.log("strip (binutils) not found: the libraries of VTK and llvmlite keep their symbol tables" if not tool else
               "no library to strip")
        return 0
    before = sum(p.stat().st_size for p in files)
    bx.run([tool, "--strip-unneeded", *map(str, files)])
    return before - sum(p.stat().st_size for p in files)


def prepare(stage: Path) -> None:
    """Step 2, on Linux: Python, the libraries (without bx.UNUSED_DISTS, uninstalled again) and the modules in the staged
    folder, trimmed, the libraries that nothing loads pruned, those of STRIP stripped, then feab.pth and the launchers."""
    app = stage / "FEAB"
    pydir = app / "python"
    if pydir.exists():
        shutil.rmtree(pydir)
    py = unpack_python(stage, pydir)
    env = clean_env(stage)
    cons = stage / "constraints.txt"
    bx.install_libraries(py, "-s", app, cons if cons.is_file() else None, env)
    (app / "requirements-installed.txt").write_text(bx.installed_versions(py, env, "-s"), encoding="utf-8")
    site = pydir / LIB / "site-packages"
    bx.drop_local_urls(site)
    n, size = bx.trim(pydir, TRIM, TRIM_DIRS, KEEP)
    bx.log(f"trimmed {n} files, {size / 2**20:.0f} MB")
    n, size = bx.prune_libraries(pydir, LIBRARIES)
    bx.log(f"pruned {n} libraries that nothing loads, {size / 2**20:.0f} MB")
    bx.log(f"strip saved {strip_symbols(pydir) / 2**20:.0f} MB")
    for f in (pydir / "bin").iterdir():                   # scripts with the absolute path of this Python (pip, f2py ...)
        if not f.name.startswith("python") or "config" in f.name:
            f.unlink()
    (site / "feab.pth").write_text("../../../..\n", encoding="ascii")
    for name, args in LAUNCHERS.items():
        (app / name).write_text(HEAD + f'exec "$HERE/python/bin/python3" -I {args} "$@"\n', encoding="ascii", newline="")


def finish(out: Path, stage: Path, keep: bool) -> dict:
    """Step 3, on Linux: the smoke test of the staged folder, THIRD-PARTY-NOTICES.txt, .pyc files, the archive and the
    .run file."""
    t0 = time.time()
    st = json.loads((stage / "stamp.json").read_text(encoding="utf-8"))
    app = stage / "FEAB"
    py, env = app / "python" / "bin" / "python3", clean_env(stage)
    glibc = glibc_of(app / "python" / LIB / "site-packages")
    info = bx.smoke_test(py, app)
    bx.log(f"smoke test: {info}")
    (app / "THIRD-PARTY-NOTICES.txt").write_text(
        bx.notices(app, app / "python" / LIB / "site-packages", PYTHON_NOTICE, st["version"], st["commit"],
                   info["gmsh_build"]), encoding="utf-8")
    subprocess.run(bx.compile_cmd(py, app, "-I"), env=env, stdout=subprocess.DEVNULL)
    raw = sum(p.stat().st_size for p in app.rglob("*") if p.is_file() and not p.is_symlink())
    bx.log(f"packing {raw / 2**20:.0f} MB")
    archive = stage / "payload.tar.xz"
    pack(app, archive)
    tmp = stage / "setup.run"
    with tmp.open("wb") as f, archive.open("rb") as a:
        f.write(header((ROOT / "installer" / "linux_setup.sh").read_text(encoding="utf-8"),
                       {"VERSION": st["version"], "COMMIT": st["commit"], "GLIBC": glibc, "SIZE_MB": str(raw // 2**20 + 100),
                        "SHA256": bx.sha256(archive)}))
        shutil.copyfileobj(a, f)
    archive.unlink()
    out.mkdir(parents=True, exist_ok=True)
    run = out / f"FEAB-Setup-{st['version']}-{st['commit']}-linux-x86_64.run"
    run.unlink(missing_ok=True)
    shutil.move(str(tmp), str(run))
    run.chmod(0o755)
    if not keep:
        shutil.rmtree(app)
    return {"run": str(run), "run_mb": round(run.stat().st_size / 2**20, 1), "staged_mb": round(raw / 2**20, 1), "glibc": glibc,
            "code_digest": info["code_digest"], "minutes": round((time.time() - t0) / 60, 1)}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="build_linux.py", description="Build the offline Linux installer of FEAB (.run).")
    ap.add_argument("--out", default="dist", help="output folder, relative to the FEAB folder")
    ap.add_argument("--stage", default=".scratch/linux", help="work folder, relative to the FEAB folder")
    ap.add_argument("--keep", action="store_true", help="keep the staged FEAB folder in the work folder")
    ap.add_argument("--staged", action="store_true", help=argparse.SUPPRESS)      # steps 2 and 3 only (started in WSL)
    ap.add_argument("--finish", action="store_true", help="only pack the folder that an interrupted build has staged (step 3)")
    ap.add_argument("--include-untracked", action="store_true",
                    help="also pack the files git does not track yet, e.g. a new module (default: tracked files only)")
    a = ap.parse_args(argv)
    stage = ROOT / a.stage
    if not a.staged and not a.finish:
        stage_sources(stage, a.include_untracked)
    if os.name == "nt":
        cmd = ["wsl.exe", "--cd", str(ROOT), "--", "python3", "installer/build_linux.py", "--staged", "--out", a.out,
               "--stage", a.stage, *(["--keep"] if a.keep else []),
               *(["--finish"] if a.finish else [])]
        return subprocess.run(cmd).returncode
    if not a.finish:
        prepare(stage)
    print(json.dumps(finish(ROOT / a.out, stage, a.keep), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
