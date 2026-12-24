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
`direct_url.json` of the modules installed from the stage is removed. THIRD-PARTY-NOTICES.txt lists the libraries with
their versions, licences and licence files and says where the source of the copyleft parts is, also of the libraries
built into the Gmsh library (by its build information) and bundled in numpy and scipy; the licence of Gmsh stays
(python/share/doc/gmsh), the texts that the packages do not bring along are in installer/licenses (README.txt there).

Steps: download Python (cached in the stage), unpack it, pip install, pip uninstall of UNUSED_DISTS (matplotlib and what
only it needs), trim, prune the libraries of Qt and VTK that nothing loads, write `feab.pth` and the launchers, a smoke test
of the staged tree (imports, the Qt plugins, numba, FEAB's version, Gmsh starts: `smoke_test`), THIRD-PARTY-NOTICES.txt,
the .pyc (unless --no-compile), then `ISCC installer/FEAB.iss`. Inno Setup 6 is found in the usual folders, on PATH or
by `--iscc` / the environment variable ISCC.
"""
from __future__ import annotations

import argparse
import fnmatch
import hashlib
import json
import os
import re
import shutil
import struct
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
CPYTHON_NOTICES = f"installer/licenses/cpython/license-{PYTHON_VERSION}.rst"   # Doc/license.rst of this version
PYTHON_SHA256 = "9283876d58c017e0e846f95b490da3bca0fc0a6ee1134b2870677cfb7eec3c67"
EXTRAS = ("ui", "mcp", "direct")
ISS = ROOT / "installer" / "FEAB.iss"

# the tools that Qt for Python brings (Qt Designer, Qt Linguist, the QML tools): FEAB runs none of them
QT_TOOLS = ("assistant", "designer", "linguist", "lrelease", "lupdate", "qmlcachegen", "qmlformat", "qmlimportscanner",
            "qmllint", "qmlls", "qmltyperegistrar", "rcc", "svgtoqml", "uic")
# the modules of Qt for Python that FEAB, its plugins and modules import, and the VTK modules (vtkmodules.vtk*) that they
# load: the setups ship no others (the smoke test imports each)
QT_MODULES = ("QtCore", "QtGui", "QtWidgets", "QtSvg", "QtSvgWidgets")
VTK_MODULES = ("vtkCommonCore", "vtkCommonDataModel", "vtkCommonExecutionModel", "vtkCommonMath", "vtkCommonMisc",
               "vtkCommonSystem", "vtkCommonTransforms", "vtkFiltersCore", "vtkFiltersGeneral", "vtkFiltersSources",
               "vtkIOCore", "vtkIOImage", "vtkImagingCore", "vtkInteractionStyle", "vtkInteractionWidgets",
               "vtkRenderingAnnotation", "vtkRenderingContext2D", "vtkRenderingCore", "vtkRenderingFreeType",
               "vtkRenderingHyperTreeGrid", "vtkRenderingLabel", "vtkRenderingOpenGL2", "vtkRenderingUI")
# the plugins of Qt modules and platforms that FEAB does not use (SQL, QML, Qt Designer, TLS, network information, the
# vector images of Qt Quick, the input devices of EGLFS, EGLFS, the Wayland compositor, printing)
QT_PLUGINS = ("sqldrivers", "qmltooling", "designer", "tls", "networkinformation", "vectorimageformats", "generic",
              "egldeviceintegrations", "wayland-graphics-integration-server", "printsupport")
# installed only because vtk requires matplotlib (for vtkRenderingMatplotlib, which FEAB does not load), with what only
# matplotlib requires: uninstalled again before the setup is trimmed
UNUSED_DISTS = ("matplotlib", "contourpy", "cycler", "fonttools", "kiwisolver", "pyparsing", "python-dateutil", "packaging")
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
    "Lib/lib2to3/*",
    "Tools/*",                                   # the scripts and demos of the NuGet Python
    "DLLs/_tkinter.pyd",
    "DLLs/tcl86t.dll",
    "DLLs/tk86t.dll",
    "tcl/*",
    "Lib/site-packages/pip*",
    "Lib/site-packages/setuptools*",
    "Lib/site-packages/pkg_resources*",          # of setuptools, which is trimmed (no licence file would stay)
    "Lib/site-packages/_distutils_hack*",
    "Lib/site-packages/distutils-precedence.pth",
    "Lib/site-packages/*/tests/*",               # the test suites of the packages
    "Lib/site-packages/vtkmodules/vtk[A-Z]*",    # the VTK modules but VTK_MODULES (KEEP); their libraries: LIBRARIES
    # Qt for Python: its tools (GPL-3.0 with the Qt GPL exception), the libraries that only they load, and plugins of Qt
    # modules that the package does not ship, so they cannot load (Qt Virtual Keyboard, Qt Quick 3D; GPL-3.0 only)
    *(f"Lib/site-packages/PySide6/{t}.exe" for t in QT_TOOLS),
    "Lib/site-packages/PySide6/*Qt6DesignerComponents*",
    "Lib/site-packages/PySide6/*Qt6QmlCompiler*",
    "Lib/site-packages/PySide6/*/VirtualKeyboard/*",
    "Lib/site-packages/PySide6/*qtvirtualkeyboardplugin*",
    "Lib/site-packages/PySide6/*qmldbg_quick3dprofiler*",
    # the Qt modules but QT_MODULES (KEEP; their libraries: LIBRARIES), the data that only those modules or the tools
    # read (QML, the translations, which FEAB does not load, the build metadata, the headers and type systems of
    # shiboken, the ICU data of Qt WebEngine), the plugins of QT_PLUGINS and of the platforms Direct2D, EGLFS, linuxfb,
    # VNC and VK_KHR_display, the PDF images of Qt PDF, and the software OpenGL of Qt (FEAB makes no Qt OpenGL context;
    # VTK draws with the OpenGL of the system)
    "Lib/site-packages/PySide6/Qt[A-Z]*",
    *(f"Lib/site-packages/PySide6/{d}/*" for d in ("*qml", "*translations", "*metatypes", "typesystems", "include", "glue",
                                                   "scripts", "resources", "doc", "lib/cmake")),
    *(f"Lib/site-packages/PySide6/*plugins/{d}/*" for d in QT_PLUGINS),
    *(f"Lib/site-packages/PySide6/*plugins/platforms/{p}*" for p in ("qdirect2d", "libqlinuxfb", "libqvnc", "libqvkkhrdisplay",
                                                                     "libqeglfs", "libqminimalegl")),
    "Lib/site-packages/PySide6/*plugins/imageformats/*qpdf*",
    "Lib/site-packages/PySide6/opengl32sw.dll",
    # pywin32: its IDE (Pythonwin), help, demos and tests, and the COM extensions but shell (mcp loads pywintypes,
    # win32api, win32con and win32job, numba win32com.shell)
    *(f"Lib/site-packages/{p}" for p in ("pythonwin/*", "PyWin32.chm", "adodbapi/*", "isapi/*", "win32/Demos/*",
                                          "win32/test/*", "win32/scripts/*", "win32com/test/*", "win32com/demos/*",
                                          "win32com/HTML/*", "win32comext/shell/demos/*", "win32comext/shell/test/*")),
    *(f"Lib/site-packages/win32comext/{d}/*" for d in ("adsi", "authorization", "axcontrol", "axdebug", "axscript", "bits",
                                                        "directsound", "ifilter", "internet", "mapi", "propsys",
                                                        "taskscheduler")),
    "Lib/site-packages/PIL/_avif*",              # the AVIF codec of Pillow: FEAB writes GIF and PNG
    # the files for building extensions with numpy and scipy (numpy.distutils, f2py, headers, Cython and C sources)
    *(f"Lib/site-packages/{p}" for p in ("numpy/distutils/*", "numpy/f2py/*", "numpy/core/include/*",
                                          "numpy/random/_examples/*", "numpy/*.pxd", "numpy/*.pyx", "scipy/*.pxd",
                                          "scipy/*.pyx", "scipy/*.pxi", "scipy/*.h", "scipy/*.c", "scipy/*.cpp")),
)
# Scripts/ of the NuGet Python holds pip's .exe wrappers with an absolute path of the build machine: dropped
TRIM_DIRS = ("Scripts",)
# kept although TRIM names them: the licence of Gmsh (GPL-2.0-or-later, with the text of the GPL) and its credits
# (share/ is trimmed), the Qt and VTK modules that FEAB loads ([!i]: not their .pyi), the licence files of pywin32 and
# numpy in trimmed folders (their RECORD names them)
KEEP = ("share/doc/*/LICENSE*", "share/doc/*/COPYING*", "share/doc/*/CREDITS*",
        *(f"Lib/site-packages/PySide6/{m}.*[!i]" for m in QT_MODULES),
        *(f"Lib/site-packages/vtkmodules/{m}.*[!i]" for m in VTK_MODULES),
        *(f"Lib/site-packages/{p}" for p in ("pythonwin/License.txt", "pythonwin/Scintilla-License.txt",
                                              "pythonwin/pywin/idle/LICENSE.txt", "adodbapi/license.txt",
                                              "win32comext/mapi/MAPIStubLibrary-License.txt", "win32comext/mapi/NOTICE.md",
                                              "numpy/core/include/numpy/random/LICENSE.txt")))
# the libraries of Qt and VTK: those that nothing left loads go (prune_libraries)
LIBRARIES = ("Lib/site-packages/PySide6/*.dll", "Lib/site-packages/shiboken6/*.dll", "Lib/site-packages/vtk.libs/*.dll")
# licence texts that the packages do not bring along (installer/licenses/README.txt names where each comes from)
LICENCES = "installer/licenses"
LGPL = f"{LICENCES}/LGPL-3.0.txt"           # Qt for Python, MED file, Mmg, Gmm++, row_echelon_integer of Gmsh
# Open CASCADE Technology, libquadmath (numpy, scipy, PETSc of Gmsh), Bamg and the GKlib of METIS of Gmsh
LGPL21 = f"{LICENCES}/LGPL-2.1.txt"
# where the source of the parts under the GNU GPL or LGPL is (lower-case distribution name)
QT_SOURCE = ("https://download.qt.io/official_releases/QtForPython/ (PySide6 and Shiboken6 of this version; git: "
             "https://code.qt.io/cgit/pyside/pyside-setup.git) and https://download.qt.io/official_releases/qt/ (Qt)")
SOURCES = {
    "gmsh": "https://gmsh.info (the source archive of this version; git: https://gitlab.onelab.info/gmsh/gmsh)",
    "pyside6-essentials": QT_SOURCE,
    "pyside6_essentials": QT_SOURCE,
    "shiboken6": QT_SOURCE,
}
# copyleft parts built into a package that is not copyleft itself (lower-case distribution name; {version} of the package)
BUNDLED_SOURCES = {
    "vtk": ("Eigen (MPL-2.0) and gl2ps (LGPL-2.0-or-later OR GL2PS), built into vtk {version}: "
            "https://github.com/Kitware/VTK/tree/v{version} (ThirdParty/eigen, ThirdParty/gl2ps; their licences: "
            "installer/licenses/vtk/ThirdParty/eigen, installer/licenses/vtk/ThirdParty/gl2ps)"),
}
# the licence files of libraries whose packages bring none, or not those of the parts they ship (lower-case
# distribution name): rslab, Qt for Python (the third-party parts of Qt), VTK (its third-party libraries), pybind11
# (compiled into contourpy, matplotlib and scipy), matplotlib (Agg, Qhull, its fonts and libraries) and scipy (the
# libraries it bundles); the Rust crates of a package with an SBOM are in installer/licenses/rust (crate_licences.py)
QT_PARTS = f"{LICENCES}/qt"
PYBIND11 = f"{LICENCES}/pybind11/LICENSE.txt"
OWN_LICENCES = {"rslab": (f"{LICENCES}/rslab/LICENSE.txt", f"{LICENCES}/rslab/NOTICE.txt",
                          f"{LICENCES}/rslab/LICENSE-THIRD-PARTY.txt"),
                "pyside6-essentials": (QT_PARTS,), "pyside6_essentials": (QT_PARTS,), "vtk": (f"{LICENCES}/vtk",),
                "contourpy": (PYBIND11,), "matplotlib": (f"{LICENCES}/matplotlib", PYBIND11),
                "scipy": (f"{LICENCES}/scipy", PYBIND11),
                # the licence files and comments of its components (random generators, x86-simd-sort, SVML,
                # libdivide, lapack-lite, pocketfft, Dragon4, the maths of FreeBSD's msun and of Sun)
                "numpy": (f"{LICENCES}/numpy",),
                # libaom, the AV1 encoder in both wheels (PIL/_avif of the Windows wheel, libavif in pillow.libs of
                # the Linux wheel): the LICENSE of the Windows wheel has no section for it, neither has its patent licence;
                # raqm, built into PIL/_imagingft of the Windows wheel, whose LICENSE has no section for it either
                "pillow": (f"{LICENCES}/pillow",),
                # the regex library, xxhash, ConvertUTF (Unicode) and strlcpy of LLVM, in llvmlite's LLVM (its
                # LICENSE.thirdparty names none of them)
                "llvmlite": (f"{LICENCES}/llvm",)}
RUST = f"{LICENCES}/rust"
APACHE = f"{RUST}/Apache-2.0.txt"                 # also the text of the Apache-2.0 of METIS in Gmsh
# the standard library of Rust, linked statically into every package written in Rust (its crates are not in the SBOMs):
# the licence texts of rust-lang/rust (the same at the tags of the rustc versions of the packages, 1.98.1 to 1.100.0)
RUST_STD = f"{LICENCES}/rust-std"
RUST_STD_LINE = ("the standard library of Rust (std, core, alloc, compiler_builtins and the crates built into std, such "
                 "as hashbrown, rustc-demangle and std_detect, on Linux also addr2line, gimli, object, memchr, "
                 "miniz_oxide and adler2; MIT OR Apache-2.0, memchr Unlicense OR MIT, compiler_builtins MIT AND "
                 "Apache-2.0 WITH LLVM-exception, the Unicode tables of core (Copyright 1991-2024 Unicode, Inc.) "
                 "Unicode-3.0; https://github.com/rust-lang/rust)")
RUST_STD_TEXTS = (f"{RUST_STD}/COPYRIGHT.txt", f"{RUST_STD}/LICENSE-MIT.txt", f"{RUST_STD}/compiler-builtins-LICENSE.txt",
                  f"{RUST_STD}/compiler-builtins-libm-LICENSE.txt", f"{RUST_STD}/Unicode-3.0.txt", APACHE)
# the path of the standard library that rustc writes into a program it builds (its panic messages): a binary of Rust
RUSTC_MARK = re.compile(rb"rustc[/\\][0-9a-f]{40}[/\\]library[/\\]")
# Qt modules that Qt licenses only under the GPL-3.0 (no LGPL): (name, part of their file names, lower case)
QT_GPL_ONLY = (("Qt Lottie", "qt6lottie"), ("Qt Quick Timeline", "qt6quicktimeline"),
               ("Qt Wayland Compositor", "qt6waylandcompositor"), ("Qt Virtual Keyboard", "virtualkeyboard"),
               ("Qt Virtual Keyboard", "qtvkb"), ("Qt Quick 3D", "quick3d"))
# parts of Qt under the GPL-3.0 with the Qt GPL exception 1.0 (the Qt tools and the libraries of Qt Designer and of the
# QML compiler): (name, part of their file names, lower case); the tools themselves by QT_TOOLS
QT_GPL_EXCEPTION = (("Qt Designer", "qt6designer"), ("the QML compiler of Qt", "qt6qmlcompiler"))
# third-party parts of the Qt wheels with a licence file of their own: (part of their file names, part, licence texts)
# (ICU 73 in the libraries of the Linux wheel, the data of ICU 74 in the Windows wheel; Mesa with LLVM 3.6.2)
QT_FILES = (("libicu", "ICU 73 (libicu*)", (f"{QT_PARTS}/ICU-LICENSE.txt",)),
            ("icudtl", "the ICU 74 data (icudtl.dat)", (f"{QT_PARTS}/ICU-74-LICENSE.txt",)),
            ("opengl32sw", "opengl32sw.dll (the Mesa software renderer, with LLVM 3.6.2)",
             (f"{QT_PARTS}/Mesa-license.rst", f"{QT_PARTS}/LLVM-LICENSE.txt", f"{LICENCES}/llvm/COPYRIGHT.regex",
              f"{LICENCES}/llvm/regstrlcpy.txt", f"{QT_PARTS}/opengl32sw-ConvertUTF.txt")))
# the libraries built into the Gmsh library (python/Lib/gmsh-*.dll, python/lib/libgmsh.so), by the option of its build
# information that names them ("" = always; an option is matched without its "[contrib]"): (option, library, its key
# in "<key> version: ...", licence, source, licence texts, only in the Windows build: on Linux the Gmsh library takes
# it from the system); the third-party codes of contrib/ in the source of Gmsh have a row each (CREDITS.txt of Gmsh
# names only some of them; QuadTri and WinslowUntangler, Gmsh's own code, are in GMSH_OWN_OPTIONS), their licence texts
# are in installer/licenses/gmsh/contrib; the code of others in src/ of Gmsh whose notice CREDITS.txt does not hold in
# full has its notice in installer/licenses/gmsh/src (gl2yuv: the COPYRIGHT.txt of contrib/mpeg_encode, the same text)
MUMPS = f"{LICENCES}/gmsh/MUMPS"
CONTRIB = f"{LICENCES}/gmsh/contrib"
GMSH_SRC = f"{LICENCES}/gmsh/src"


def _contrib(*dirs: str) -> str:
    return f"{', '.join(f'contrib/{d}' for d in dirs)} of the source of Gmsh"


GMSH_PARTS = (
    ("OpenCASCADE", "Open CASCADE Technology", "OCC", "LGPL-2.1-only WITH OCCT-exception-1.0",
     "https://github.com/Open-Cascade-SAS/OCCT", (LGPL21, f"{LICENCES}/gmsh/OCCT_LGPL_EXCEPTION.txt"), False),
    ("Fltk", "FLTK", "FLTK", "LGPL-2.0-only WITH FLTK-exception", "https://www.fltk.org (git: https://github.com/fltk/fltk)",
     (f"{LICENCES}/gmsh/FLTK-COPYING.txt",), False),
    ("Med", "MED file", "MED", "LGPL-3.0-or-later", "https://www.salome-platform.org (MED file)", (LGPL,), False),
    ("Mmg", "Mmg", "", "LGPL-3.0-or-later", "https://github.com/MmgTools/mmg", (f"{LICENCES}/gmsh/Mmg-LICENSE.txt", LGPL),
     False),
    ("PETSc", "PETSc", "PETSc", "BSD-2-Clause", "https://gitlab.com/petsc/petsc",
     (f"{LICENCES}/gmsh/PETSc-LICENSE.txt",), False),
    ("PETSc", "MUMPS (with PORD and libseq; the version that this PETSc downloads, config/BuildSystem/config/packages/"
     "MUMPS.py of PETSc)", "", "CeCILL-C; its AMD ordering BSD-3-Clause; PORD public domain",
     "https://mumps-solver.org (the archive of that version)",
     (f"{MUMPS}-LICENSE.txt", f"{MUMPS}-CeCILL-C_V1-en.txt", f"{MUMPS}-AMD-BSD-3-Clause.txt", f"{MUMPS}-PORD-README.txt"),
     False),
    ("PETSc", "OpenBLAS (the BLAS and LAPACK of PETSc)", "", "BSD-3-Clause", "https://github.com/OpenMathLib/OpenBLAS",
     (f"{LICENCES}/gmsh/OpenBLAS-LICENSE.txt",), False),
    ("PETSc", "the Fortran runtime of GCC (libgfortran)", "", "GPL-3.0-or-later WITH GCC-exception-3.1",
     "https://gcc.gnu.org", (), False),
    ("PETSc", "the quad-precision maths library of GCC (libquadmath)", "", "LGPL-2.1-or-later",
     "https://gcc.gnu.org (libquadmath in the source of GCC)", (LGPL21,), False),
    ("Med", "HDF5 (of MED file and CGNS)", "", "BSD-style (HDF5)", "https://github.com/HDFGroup/hdf5",
     (f"{LICENCES}/gmsh/HDF5-COPYING.txt",), False),
    ("Cgns", "CGNS", "", "Zlib", "https://github.com/CGNS/CGNS", (f"{LICENCES}/gmsh/CGNS-license.txt",), False),
    ("Jpeg", "libjpeg of the Independent JPEG Group", "", "IJG", "https://ijg.org", (), False),
    ("Png", "libpng", "", "libpng-2.0", "http://www.libpng.org/pub/png/libpng.html", (), False),
    ("Zlib", "zlib", "", "Zlib", "https://zlib.net", (), True),
    ("OpenMP", "the OpenMP runtime of GCC (libgomp)", "", "GPL-3.0-or-later WITH GCC-exception-3.1", "https://gcc.gnu.org",
     (), True),
    ("", "the C++ and C runtime of GCC (libstdc++, libgcc)", "", "GPL-3.0-or-later WITH GCC-exception-3.1",
     "https://gcc.gnu.org", (), True),
    ("", "winpthreads of mingw-w64", "", "MIT and BSD-3-Clause",
     "https://github.com/mingw-w64/mingw-w64 (mingw-w64-libraries/winpthreads)",
     (f"{LICENCES}/gmsh/winpthreads-COPYING.txt",), True),
    ("ALGLIB", "ALGLIB (Sergey Bochkanov)", "", "GPL-2.0-or-later", _contrib("ALGLIB"),
     (f"{CONTRIB}/ALGLIB/ap.h.header.txt",), False),
    ("ANN", "ANN 1.1.2 (University of Maryland, Sunil Arya, David Mount)", "", "LGPL-2.1-or-later", _contrib("ANN"),
     (f"{CONTRIB}/ANN/Copyright.txt", f"{CONTRIB}/ANN/License.txt"), False),
    ("Bamg", "Bamg of Freefem++ (Frederic Hecht)", "", "LGPL-2.1-or-later", _contrib("bamg"),
     (f"{CONTRIB}/bamg/Mesh2.h.header.txt", LGPL21), False),
    ("Blossom", "Blossom IV and Concorde 97 (Bill Cook et al.)", "",
     "the licence of Concorde, with the permission of Bill Cook for use within the Gmsh system", _contrib("blossom"),
     (f"{CONTRIB}/blossom/README.txt",), False),
    ("DIntegration", "DiscreteIntegration (UCL)", "", "MIT-style", _contrib("DiscreteIntegration"),
     (f"{CONTRIB}/DiscreteIntegration/README.txt",), False),
    ("Eigen", "Eigen", "", "MPL-2.0; some files BSD-3-Clause, MINPACK, Apache-2.0 or LGPL-2.1, with the notices of the "
     "code they come from (Intel, SuperLU and Xerox, SuiteSparse, TensorFlow ...)", _contrib("eigen"),
     (*(f"{CONTRIB}/eigen/COPYING.{x}" for x in ("README", "MPL2", "BSD", "MINPACK", "APACHE", "LGPL", "GPL")),
      f"{CONTRIB}/eigen/Eigen-src-notices.txt"), False),
    ("Gmm", "Gmm++ 5.4.4 (Yves Renard, Julien Pommier), with code of MTL and ITL (University of Notre Dame, Indiana "
     "University) and the Harwell-Boeing I/O of NIST", "",
     "LGPL-3.0-or-later WITH GCC-exception-3.1; the code of MTL and ITL BSD-3-Clause; the NIST code a permissive notice",
     _contrib("gmm"), (f"{CONTRIB}/gmm/AUTHORS", f"{CONTRIB}/gmm/COPYING", LGPL,
                       f"{CONTRIB}/gmm/gmm_solver_gmres.h.header.txt", f"{CONTRIB}/gmm/gmm_inoutput.h.header.txt"), False),
    ("Hxt", "HXT (Universite catholique de Louvain), with code of Geogram (Bruno Levy) and the two hash functions of "
            "hxt_tools.h from a Stack Overflow answer of Thomas Mueller (https://stackoverflow.com/a/12996028)", "",
     "GPL-2.0-or-later with an exception for Gmsh; the code of Geogram BSD-3-Clause; the hash functions (three lines "
     "each) CC BY-SA 3.0 as Stack Overflow content of 2012 and 2016 (https://creativecommons.org/licenses/by-sa/3.0/), "
     "the 64-bit one the SplitMix64 finalizer of Sebastiano Vigna (public domain)", _contrib("hxt"),
     (f"{CONTRIB}/hxt/LICENSE.txt", f"{CONTRIB}/hxt/Combine/basic_types.h.header.txt"), False),
    ("Kbipack", "KBIPack 1.0 (Saku Suuriniemi)", "", "GPL-2.0-or-later", _contrib("kbipack"),
     (f"{CONTRIB}/kbipack/LICENSE", f"{CONTRIB}/kbipack/README", f"{CONTRIB}/kbipack/gmp_normal_form.h.header.txt"),
     False),
    ("MathEx", "MathEx 0.2.3 of SSCILIB (Sadao Massago)", "", "LGPL-2.1-or-later with static linking exceptions",
     _contrib("MathEx"), (f"{CONTRIB}/MathEx/license.txt", f"{CONTRIB}/MathEx/lesser.txt"), False),
    ("Metis", "METIS and GKlib (Regents of the University of Minnesota), with getopt, regex and qsort of the GNU C "
     "Library", "", "Apache-2.0; GKlib/getopt.c, GKlib/gkregex.c, GKlib/gkregex.h and the qsort of GKlib/gk_mksort.h "
     "of the GNU C Library LGPL-2.1-or-later", _contrib("metis"),
     (f"{CONTRIB}/metis/LICENSE.txt", APACHE,
      *(f"{CONTRIB}/metis/GKlib/{f}.header.txt" for f in ("getopt.c", "gkregex.c", "gkregex.h", "gk_mksort.h")), LGPL21),
     False),
    ("Mpeg", "mpeg_encode 1.5b (The Regents of the University of California), with libpnm (Jef Poskanzer) and DCT code "
     "of the Independent JPEG Group (Thomas G. Lane) and of the MPEG Software Simulation Group", "",
     "BSD-style (University of California); libpnm a permissive notice; the IJG licence; the MPEG Software Simulation "
     "Group: no licence fee", _contrib("mpeg_encode"),
     (f"{CONTRIB}/mpeg_encode/COPYRIGHT.txt", *(f"{CONTRIB}/mpeg_encode/{f}.header.txt" for f in (
         "libpnmrw.cpp", "headers/libpnmrw.h", "jrevdct.cpp", "mfwddct.cpp"))), False),
    ("Netgen", "Netgen (Joachim Schoeberl)", "", "LGPL-2.1", _contrib("Netgen"), (f"{CONTRIB}/Netgen/LICENSE",), False),
    ("Nii2mesh", "nii2mesh (Chris Rorden), with the Marching Cubes 33 of Thomas Lewiner (PUC-Rio; MarchingCubes.c and "
     "LookUpTable.h, translated to C by Ziad S. Saad), base64 (Jouni Malinen), bwlabel (Jesper Andersson), the quadric "
     "mesh simplification of Sven Forstmann, radixsort (Cameron Hart) and the NIfTI-1 header (with parts of the "
     "ANALYZE 7.5 header by permission of the Mayo Foundation)", "",
     "BSD-2-Clause, BSD, MIT, Zlib; the Marching Cubes code no licence stated; the NIfTI-1 header public domain",
     _contrib("nii2mesh"), (f"{CONTRIB}/nii2mesh/LICENSE", *(f"{CONTRIB}/nii2mesh/{f}.header.txt" for f in (
         "base64.c", "bwlabel.c", "quadric.c", "radixsort.h", "nifti1.h"))), False),
    ("ONELAB", "ONELAB (Universite de Liege, Universite catholique de Louvain)", "", "MIT-style", _contrib("onelab"),
     (f"{CONTRIB}/onelab/README.txt",), False),
    ("OptHom", "HighOrderMeshOptimizer, MeshOptimizer and MeshQualityOptimizer (UCLouvain-ULiege)", "", "MIT-style",
     _contrib("HighOrderMeshOptimizer", "MeshOptimizer", "MeshQualityOptimizer"),
     tuple(f"{CONTRIB}/{d}/README.txt" for d in ("HighOrderMeshOptimizer", "MeshOptimizer", "MeshQualityOptimizer")),
     False),
    ("QuadMeshingTools", "row_echelon_integer (John Burkardt), in the quad meshing tools of Gmsh", "",
     "LGPL (its comment links the LGPL-3.0)", "contrib/QuadMeshingTools/row_echelon_integer.cpp of the source of Gmsh",
     (f"{CONTRIB}/QuadMeshingTools/row_echelon_integer.cpp.header.txt", LGPL), False),
    ("TinyXML2", "TinyXML-2 (Lee Thomason)", "", "Zlib", _contrib("tinyxml2"), (f"{CONTRIB}/tinyxml2/LICENSE.txt",), False),
    ("Voro++", "Voro++ (The Regents of the University of California, through Lawrence Berkeley National Laboratory)",
     "", "BSD-3-Clause-LBNL", _contrib("voro++"), (f"{CONTRIB}/voro++/LICENSE",), False),
    ("tinyobjloader", "tinyobjloader (Syoyo Fujita and contributors), with PNPOLY (Wm. Randolph Franklin), safeGetline "
     "from a Stack Overflow answer of Johan Rade (https://stackoverflow.com/a/6089413) and SplitString after the C++ "
     "entry \"Tokenize a string with escaping\" of Rosetta Code", "",
     "MIT; PNPOLY a permissive notice (its copyright notice in the documentation of binaries); safeGetline CC BY-SA 3.0 "
     "as Stack Overflow content of 2011 (https://creativecommons.org/licenses/by-sa/3.0/); SplitString written after "
     "Rosetta Code (its content GFDL-1.3)", _contrib("tinyobjloader"),
     (f"{CONTRIB}/tinyobjloader/LICENSE", f"{CONTRIB}/tinyobjloader/pnpoly-LICENSE.txt"), False),
    # domhex is Gmsh's own code but for one method of directions3D.cpp, the code of a GameDev.net post (no licence
    # stated)
    ("DomHex", "the closest point on a triangle (Nearest_point::closest) in domhex: the code of a GameDev.net post of "
               "agby (2009-11-10, https://www.gamedev.net/forums/topic/552906-closest-point-on-triangle/), after the "
               "pseudo-code of the paper \"Distance Between Point and Triangle in 3D\" of David Eberly (Geometric "
               "Tools)", "", "no licence stated", "contrib/domhex/directions3D.cpp of the source of Gmsh", (), False),
    ("Untangle", "HLBFGS 1.2 (Yang Liu) and ICFS (Argonne National Laboratory, University of Chicago), with a line "
     "search from LBFGS, and an untangler with its geometry classes (untangle3d.cpp, pointset, polyline, surface, "
     "volume, vec; namespace UM)", "",
     'HLBFGS "freely available for non-commercial purposes"; ICFS "for internal research use", "Use of this software '
     "for commercial purposes is expressly prohibited without contacting Jorge J. More'\"; the line search GPL; the "
     "files of the untangler state no licence", _contrib("untangle"),
     tuple(f"{CONTRIB}/untangle/{f}.header.txt" for f in ("HLBFGS.h", "ICFS.h", "LineSearch.h")), False),
    ("", "libOL (Loic Marechal, INRIA)", "", "MIT", "src/common/libol1.c of the source of Gmsh",
     (f"{GMSH_SRC}/common/libol1.c.header.txt",), False),
    ("Mesh", "robin_hood hashing (Martin Ankerl)", "", "MIT", "src/common/robin_hood.h of the source of Gmsh",
     (f"{GMSH_SRC}/common/robin_hood.h.header.txt",), False),
    ("Post", "the colormaps Turbo (Google LLC, Anton Mikhailov) and magma, inferno, plasma and viridis of matplotlib "
     "(Nathaniel J. Smith, Stefan van der Walt, Eric Firing)", "", "Turbo Apache-2.0; the matplotlib colormaps CC0-1.0",
     "src/post/ColorTable.cpp of the source of Gmsh", (f"{GMSH_SRC}/post/ColorTable.cpp.header.txt", APACHE), False),
    ("Mesh", "a function adapted from Geogram (Bruno Levy) in the octree of libOL of Gmsh, after Geometric Tools (David "
             "Eberly)", "", "BSD-3-Clause; Geometric Tools BSL-1.0, no notice for binaries",
     "src/mesh/meshOctreeLibOL.cpp of the source of Gmsh (it names Geogram, no notice: the notice of Geogram in "
     "contrib/hxt)", (f"{CONTRIB}/hxt/Combine/basic_types.h.header.txt",), False),
    ("", "the CArray class of nanoflann (Nicolai M. Josuttis, adapted from Boost)", "",
     "a permissive notice (its copyright notice in all copies)", "src/numeric/nanoflann.hpp of the source of Gmsh",
     (f"{GMSH_SRC}/numeric/nanoflann.hpp.header.txt",), False),
    ("OpenGL", "the YUV code of gl2yuv (from rgbtoycc.c of mpeg_encode 1.5, The Regents of the University of California)",
     "", "BSD-style (University of California)", "src/graphics/gl2yuv.cpp of the source of Gmsh",
     (f"{CONTRIB}/mpeg_encode/COPYRIGHT.txt",), False),
)
# the statements that licences ask the documentation for (Open CASCADE Technology: its exception; libjpeg; MathEx:
# its static linking exception; Concorde: the permission of Bill Cook), the note on GIF of gl2gif (src/graphics of
# Gmsh, with OpenGL) and the note on contrib/untangle, by the options of the build information ("+": all of them; "|":
# one of them; libjpeg, and the DCT of mpeg_encode, are IJG code)
GMSH_STATEMENTS = (
    ("OpenCASCADE", "Gmsh makes use of facilities provided by the Open CASCADE Technology software."),
    ("Jpeg|Mpeg", "This software is based in part on the work of the Independent JPEG Group."),
    ("OpenGL", "The Graphics Interchange Format(c) is the Copyright property of CompuServe Incorporated. GIF(sm) is a "
               "Service Mark property of CompuServe Incorporated."),
    ("MathEx", "Gmsh is based in part on the work of the SSCILIB Library (http://sscilib.sourceforge.net/)."),
    ("Blossom", "The Concorde licence of Blossom IV and Concorde is granted only for use within the Gmsh system."),
    ("Untangle", "Note: the build option Untangle puts HLBFGS and ICFS (contrib/untangle) into the Gmsh library. Their "
                 "source files allow only non-commercial use (HLBFGS) and internal research use (ICFS: \"Use of this "
                 "software for commercial purposes is expressly prohibited without contacting Jorge J. More'\"): terms "
                 "that differ from the GPL of Gmsh. The maintainers of Gmsh build the gmsh package this way; FEAB "
                 "ships it unchanged."),
    ("Untangle+WinslowUntangler", "Gmsh calls that code only when it is built without WinslowUntangler (in the mesh "
                                  "optimisation UntangleTets); this build has WinslowUntangler, so neither Gmsh nor "
                                  "FEAB runs it."),
)
# the options of the build information that put no third-party code into the Gmsh library but the code of Gmsh
# itself, code whose notice CREDITS.txt of Gmsh holds in full (shipped with it) or a library that GMSH_PARTS names under
# another option (Blas and Lapack under PETSc); an option of the build that is in neither GMSH_PARTS nor here stops the
# build, so that a new option of Gmsh cannot go unnamed (OpenGL is in GMSH_PARTS: its trackball and gl2gif are in
# CREDITS.txt, gl2yuv has a row, the note on GIF is a statement)
GMSH_OWN_OPTIONS = ("64Bit", "Blas", "Lapack", "Dlopen", "LinuxJoystick", "NoSocklenT", "ONELABMetamodel",
                    "OpenCASCADE-CAF", "Parser", "Plugins", "QuadTri", "Solver", "TetGen/BR", "WinslowUntangler")
# the licences that ask for their notice (in the licence files of the package, of installer/licenses or of the crate)
# and, FTL and IJG, for a statement in the documentation too (STATEMENTS, under the package): a part of an SBOM under
# another licence (copyleft, one written out, a placeholder) or under none must be in SBOM_PARTS
PERMISSIVE = frozenset({"MIT", "MIT-0", "MIT-CMU", "X11", "ISC", "0BSD", "BSD-2-Clause", "BSD-3-Clause", "Apache-2.0",
                        "Apache-2.0 WITH LLVM-exception", "Zlib", "BSL-1.0", "Unlicense", "CC0-1.0", "Unicode-3.0",
                        "Unicode-DFS-2016", "FTL", "IJG", "libtiff"})
# the crates of the own workspace of a Rust package (path crates of its SBOM), under the licence of the package: its
# root (metadata.component) and its targets ("<root> bin-target-<n>") by their bom-ref, the other crates of the
# workspace by these names, unless a crate of crates.io or git in the same SBOM has the name too; any other crate that
# is not of crates.io or git must be in SBOM_PARTS
OWN_CRATES = {"cryptography": ("cryptography-*",), "pydantic-core": ("pydantic-core",), "rpds-py": ("rpds-py",),
              "rslab": ("rslab", "rslab-*")}
# the parts that the SBOM of a package (*.dist-info/sboms, CycloneDX) names under a licence that is not PERMISSIVE or
# under none, the package itself and the crates of its own workspace aside: (package, part) ->
# {"version": the version of the part checked, "line": the line on it, "texts": the licence files that line names}, or
# for a part that the package does not ship {"version", "package": the version of the package checked, "absent": the
# patterns of its files, none of which the RECORD of the package may name}: auditwheel names libgomp for numba, whose
# Linux wheel brings no numba.libs; Pillow builds neither libimagequant into its wheels (no liq_ symbol in PIL/_imaging)
# nor FriBiDi (fribidi-shim loads it from the system when it is there). A check of files cannot see a library linked
# statically: a new version of the package stops the build until it is checked again. A part that is not here, or of
# another version, stops the build
SBOM_PARTS = {
    ("cryptography", "openssl"): {
        "version": "4.0.3", "texts": (APACHE,),
        "line": "OpenSSL 4.0.3 (Apache-2.0; Copyright (c) 1998-2026 The OpenSSL Project Authors; Copyright (c) 1995-1998 "
                "Eric A. Young, Tim J. Hudson), linked statically into cryptography"},
    ("pillow", "libXau"): {
        "version": "1.0.9-3.el8", "texts": (),
        "line": "libXau 1.0.9 of AlmaLinux 8 (MIT-style, The Open Group), in pillow.libs: its text is the section XAU of "
                "the LICENSE of pillow"},
    ("numba", "libgomp"): {"version": "8.5.0-28.el8_10.alma.1", "package": "0.68.0", "absent": ("libgomp*",)},
    ("pillow", "libimagequant"): {"version": "4.4.1", "package": "13.0.0", "absent": ("*imagequant*", "*liq*")},
    ("pillow", "FriBiDi"): {"version": "1.0.17", "package": "13.0.0", "absent": ("*fribidi*",)},
}
# the statement that a licence asks the documentation of a binary for, by its SPDX id: under the package whose SBOM
# names a part under it (FreeType and libjpeg-turbo of Pillow), and for a bundled library by its name (FreeType of
# matplotlib: its FTL)
STATEMENTS = {"FTL": "Portions of this software are copyright (c) The FreeType Project (www.freetype.org). "
                     "All rights reserved.",
              "IJG": "This software is based in part on the work of the Independent JPEG Group."}
BUNDLED_STATEMENTS = {"FreeType": STATEMENTS["FTL"]}
LICENCE_FILE =re.compile(r"LICEN[CS]E|COPYING|NOTICE|AUTHORS|CREDITS", re.I)
SPDX = re.compile(r"\(?[A-Za-z0-9.+-]+\)?(?:\s+(?:OR|AND|WITH)\s+\(?[A-Za-z0-9.+-]+\)?)*")
COPYLEFT = ("GPL", "GENERAL PUBLIC")

MODULES = ("feab-fracture", "feab-space", "feab-fatigue", "feab-machine")      # optional modules installed in the setup (folders of modules/)

LAUNCHERS = {   # in the install folder, for the MCP configuration of a client and for a console; the window has shortcuts
    # -I: the caller's folder is not on sys.path (FEAB CLI.bat runs in it), no user site-packages; feab.pth finds FEAB
    "FEAB.bat": 'start "" "%~dp0python\\pythonw.exe" -I -m feab.ui %*',
    "FEAB MCP.bat": '"%~dp0python\\python.exe" -I -m feab.mcp %*',
    "FEAB CLI.bat": '"%~dp0python\\python.exe" -I -m feab %*',
    # PATH on its own line (a & in a folder name stays inside the quotes); the console does not run programs of its
    # current folder (a python.exe or python.bat planted in a project folder)
    "FEAB shell.bat": 'set "NoDefaultCurrentDirectoryInExePath=1"\r\nset "PATH=%~dp0python;%PATH%"\r\n'
                      'cmd /k echo FEAB: python -I -m feab --help',
}
# setlocal: called from an open console, a launcher leaves its PATH, variables and folder as they were
HEAD = ("@echo off\r\nsetlocal\r\nrem FEAB launcher (written by installer/build_exe.py)\r\nset \"PYTHONHOME=\"\r\n"
        "set \"PYTHONPATH=\"\r\n")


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


def fetch_python(pkg: Path, url: str, expected: str) -> Path:
    """The archive of CPython at `url`, cached as `pkg`; its SHA-256 must be `expected`."""
    if not pkg.is_file():
        pkg.parent.mkdir(parents=True, exist_ok=True)
        log(f"downloading {url}")
        tmp = pkg.with_suffix(".part")
        with urllib.request.urlopen(url, timeout=120) as r, tmp.open("wb") as f:
            shutil.copyfileobj(r, f)
        tmp.replace(pkg)
    if (digest := sha256(pkg)) != expected:
        pkg.unlink()
        raise SystemExit(f"{pkg.name}: SHA-256 {digest} is not the expected {expected}")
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
    return [*p["dependencies"], *(r for e in EXTRAS for r in p["optional-dependencies"][e])]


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


def install_libraries(py: Path, flag: str, app: Path, cons: Path | None, env: dict) -> None:
    """pip install of the libraries (tested versions: `cons`) and of MODULES from the staged folder, without their build
    folders, then pip uninstall of UNUSED_DISTS."""
    pip = [str(py), flag, "-m", "pip", "install", "--no-warn-script-location"]
    run([*pip, "--only-binary=:all:", *requirements(), *(["-c", str(cons)] if cons else [])], env=env)
    for m in MODULES:                                      # a real installation: FEAB finds a module by its entry point
        src = app / "modules" / m
        run([*pip, "--no-deps", str(src)], env=env)
        for d in (src / "build", *src.glob("*.egg-info")):
            shutil.rmtree(d, ignore_errors=True)
    run([str(py), flag, "-m", "pip", "uninstall", "-y", *UNUSED_DISTS], env=env)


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


def trim(pydir: Path, patterns: tuple = TRIM, dirs: tuple = TRIM_DIRS, keep: tuple = KEEP) -> tuple[int, int]:
    n = size = 0
    for p in (pydir / d for d in dirs):
        if p.is_dir():
            sizes = [f.stat().st_size for f in p.rglob("*") if f.is_file()]
            n, size = n + len(sizes), size + sum(sizes)
            shutil.rmtree(p)
    for f in sorted(pydir.rglob("*"), reverse=True):
        rel = f.relative_to(pydir).as_posix()
        if (f.is_file() and any(fnmatch.fnmatch(rel, p) for p in patterns)
                and not any(fnmatch.fnmatch(rel, k) for k in keep)):
            n += 1
            size += f.stat().st_size
            f.unlink()
        elif f.is_dir() and not any(f.iterdir()):
            f.rmdir()
    return n, size


def _pe_imports(data: bytes) -> list[str]:
    """The DLLs named by the import and the delay-import table of a PE file (lower case)."""
    pe = struct.unpack_from("<I", data, 0x3C)[0]
    if data[pe:pe + 4] != b"PE\0\0":
        raise ValueError("no PE header")
    nsec, optsize = struct.unpack_from("<H", data, pe + 6)[0], struct.unpack_from("<H", data, pe + 20)[0]
    opt = pe + 24
    plus = struct.unpack_from("<H", data, opt)[0] == 0x20B
    base = struct.unpack_from("<Q", data, opt + 24)[0] if plus else struct.unpack_from("<I", data, opt + 28)[0]
    dirs = opt + (112 if plus else 96)
    secs = [struct.unpack_from("<IIII", data, opt + optsize + 40 * i + 8) for i in range(nsec)]

    def at(rva: int) -> int:
        for vsize, va, rsize, raw in secs:
            if va <= rva < va + max(vsize, rsize):
                return rva - va + raw
        raise ValueError(f"RVA {rva:#x} is in no section")

    names = []
    for entry, size, field in ((1, 20, 3), (13, 32, 1)):    # IMAGE_IMPORT_DESCRIPTOR.Name, ImgDelayDescr.rvaDLLName
        rva = struct.unpack_from("<I", data, dirs + 8 * entry)[0]
        if not rva:
            continue
        o = at(rva)
        while any(desc := struct.unpack_from(f"<{size // 4}I", data, o)):
            name = at(desc[field] if entry == 1 or desc[0] & 1 else desc[field] - base)    # old delay tables: a VA
            names.append(data[name:data.index(b"\0", name)].decode("latin-1").lower())
            o += size
    return names


def _elf_links(data: bytes) -> tuple[list[str], str]:
    """The DT_NEEDED entries and the DT_SONAME of a 64-bit little-endian ELF file."""
    if data[4:6] != b"\x02\x01":
        raise ValueError("not a 64-bit little-endian ELF file")
    phoff = struct.unpack_from("<Q", data, 0x20)[0]
    phentsize, phnum = struct.unpack_from("<HH", data, 0x36)
    loads, dyn = [], None
    for i in range(phnum):
        p_type, _, p_offset, p_vaddr, _, p_filesz = struct.unpack_from("<IIQQQQ", data, phoff + i * phentsize)
        if p_type == 1:                                        # PT_LOAD
            loads.append((p_vaddr, p_offset, p_filesz))
        elif p_type == 2:                                      # PT_DYNAMIC
            dyn = (p_offset, p_filesz)
    if dyn is None:
        return [], ""                                          # linked statically
    entries = []
    for o in range(dyn[0], dyn[0] + dyn[1] - 15, 16):
        tag, val = struct.unpack_from("<qQ", data, o)
        if tag == 0:
            break
        entries.append((tag, val))
    strtab = next((v for t, v in entries if t == 5), None)
    table = next((strtab - va + o for va, o, size in loads if strtab is not None and va <= strtab < va + size), None)
    if table is None:
        raise ValueError("no string table of the dynamic section")

    def text(v: int) -> str:
        return data[table + v:data.index(b"\0", table + v)].decode("latin-1")
    return [text(v) for t, v in entries if t == 1], next((text(v) for t, v in entries if t == 14), "")


def linked(p: Path) -> tuple[list[str], set[str]] | None:
    """(the libraries that a program or library loads when it starts, the names it is loaded by) of a PE or ELF file;
    None for another file. A PE file is named in any case, an ELF file by its file name or its SONAME."""
    with p.open("rb") as f:
        head = f.read(4)
    if head[:2] != b"MZ" and head != b"\x7fELF":
        return None
    data = p.read_bytes()
    try:
        if head[:2] == b"MZ":
            return _pe_imports(data), {p.name.lower()}
        needed, soname = _elf_links(data)
        return needed, {p.name, soname} - {""}
    except (struct.error, ValueError) as e:
        raise SystemExit(f"{p}: the libraries it loads cannot be read ({e})") from None


def prune_libraries(pydir: Path, globs: tuple[str, ...]) -> tuple[int, int]:
    """Deletes the libraries matched by globs (Path.glob below pydir: * does not cross a folder, so no Qt plugin) that no
    other program, library, Python module or Qt plugin of pydir loads, directly or through the libraries it loads (the
    import and delay-import tables of PE, DT_NEEDED of ELF). For folders whose libraries nothing loads by name alone."""
    members = {p for g in globs for p in pydir.glob(g) if p.is_file() and not p.is_symlink()}
    links, by_name = {}, {}
    for p in pydir.rglob("*"):
        if p.is_file() and not p.is_symlink() and (got := linked(p)) is not None:
            links[p] = got[0]
            for n in got[1]:
                by_name.setdefault(n, []).append(p)
    todo = [p for p in links if p not in members]
    reached = set(todo)
    while todo:
        for n in links[todo.pop()]:
            for q in by_name.get(n, ()):
                if q not in reached:
                    reached.add(q)
                    todo.append(q)
    n = size = 0
    for p in sorted(members & links.keys() - reached):
        n += 1
        size += p.stat().st_size
        p.unlink()
    return n, size


def _licence(meta) -> str:
    """The licence of a distribution from its METADATA: the SPDX expression, else the classifiers, else the License field
    when it is an SPDX expression (any length: Qt for Python has 'LGPL-3.0-only OR GPL-2.0-only OR GPL-3.0-only' there) or
    a short name, not the text of a licence."""
    if expr := (meta.get("License-Expression") or "").strip():
        return expr
    if cls := [c.split("::")[-1].strip() for c in meta.get_all("Classifier") or [] if c.startswith("License ::")]:
        return ", ".join(cls)
    raw = (meta.get("License") or "").strip()
    if raw and (SPDX.fullmatch(raw) or ("\n" not in raw and len(raw) <= 40 and "copyright" not in raw.lower())):
        return raw
    return "see its licence files"


def _copyleft(lic: str) -> bool:
    return any(k in lic.upper() for k in COPYLEFT)


def _bundled(text: str) -> list[dict]:
    """The libraries a wheel bundles, from the 'Name: / Files: / Availability: / License:' blocks of its licence file
    (numpy and scipy: OpenBLAS, the GCC runtime, libquadmath)."""
    parts, cur = [], {}
    for ln in text.splitlines():
        key, sep, val = ln.partition(":")
        if sep and key in ("Name", "Files", "Availability", "License"):
            if key == "Name":
                parts.append(cur)
                cur = {}
            cur[key] = val.strip()
    return [p for p in [*parts, cur] if p.get("Name") and p.get("License")]


def _gmsh_parts(build: str) -> list[str]:
    """The lines of the libraries built into the Gmsh library, from its build information (General.BuildInfo)."""
    m = re.search(r"Build options: ([^;]*)", build or "")
    options = {o.split("[", 1)[0] for o in m.group(1).split()} if m else set()       # Metis[contrib] -> Metis
    if not options:
        raise SystemExit("THIRD-PARTY-NOTICES: the build information of Gmsh is missing (General.BuildInfo)")
    unknown = sorted(options - {p[0] for p in GMSH_PARTS} - set(GMSH_OWN_OPTIONS))
    if unknown:
        raise SystemExit(f"THIRD-PARTY-NOTICES: build options of Gmsh that neither GMSH_PARTS nor GMSH_OWN_OPTIONS of "
                         f"installer/build_exe.py names (name the code they put into the Gmsh library): "
                         f"{', '.join(unknown)}")
    versions = dict(re.findall(r"(\w+) version: ([0-9][0-9A-Za-z.]*)", build))
    windows = "Build OS: Windows" in build
    out = ["  The Gmsh library holds, built in, the libraries below (licence, source, licence texts). Its build "
           f"information: {build}"]
    for option, lib, key, lic, src, texts, windows_only in GMSH_PARTS:
        if (not option or option in options) and (windows or not windows_only):
            ver = f" {versions[key]}" if key in versions else ""
            out.append(f"  - {lib}{ver} ({lic}): {src}" + (f"; {', '.join(texts)}" if texts else ""))
    return out + [f"  {' '.join(s for o, s in GMSH_STATEMENTS if _holds(o, options))}"]


def _holds(condition: str, options: set[str]) -> bool:
    """A condition of GMSH_STATEMENTS: options joined by "+" (all of them), alternatives by "|" (one of them)."""
    return any(all(x in options for x in alt.split("+")) for alt in condition.split("|"))


def _sbom_components(data, sbom: Path | None = None) -> list[dict]:
    """The components of a CycloneDX SBOM read from JSON, nested ones and metadata.component (the package) with its
    own too; what is not one is left out, or with `sbom` (sbom_parts) stops the build."""
    todo = list(data.get("components") or []) if isinstance(data, dict) and isinstance(data.get("components"), list) else []
    meta = data.get("metadata") if isinstance(data, dict) else None
    meta = meta.get("component") if isinstance(meta, dict) else None
    todo += [meta] if meta is not None else []
    out = []
    while todo:
        c = todo.pop(0)
        if sbom and not (isinstance(c, dict) and isinstance(c.get("components") or [], list)):
            raise SystemExit(f"THIRD-PARTY-NOTICES: the SBOM {sbom} holds a component that is not an object")
        if isinstance(c, dict):
            out.append(c)
            todo += c.get("components") if isinstance(c.get("components"), list) else []
    return out


# the references of the crates of a registry (crates.io, also by its sparse index) and of git in the SBOM of cargo
CARGO_REFS = ("registry+", "sparse+", "git+")


def cargo_crates(sbom: Path) -> list[dict]:
    """The crates of crates.io and of git that the CycloneDX SBOM of a Rust package names (by their bom-ref; nested
    components and those of metadata.component too): name, version, licence, author, sha256; a crate of git also "git":
    (its repository, the commit) from its purl ("" when it names none)."""
    from urllib.parse import unquote
    try:
        data = json.loads(sbom.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    out = []
    for c in _sbom_components(data):
        ref, purl = str(c.get("bom-ref", "")), str(c.get("purl", ""))
        if not ref.startswith(CARGO_REFS):
            continue
        lic = " AND ".join(str(x.get("expression") or (x.get("license") or {}).get("id")
                               or (x.get("license") or {}).get("name") or "")
                           for x in c.get("licenses") or [] if isinstance(x, dict))
        sha = next((h.get("content", "") for h in c.get("hashes") or [] if isinstance(h, dict) and h.get("alg") == "SHA-256"),
                   "")
        crate = {"name": str(c.get("name", "")), "version": str(c.get("version", "")), "licence": lic,
                 "author": c.get("author", ""), "sha256": sha}
        if ref.startswith("git+"):
            m = re.search(r"vcs_url=git\+([^@?#\s]+)@([0-9a-f]{40})\b", unquote(purl))
            crate["git"] = (m.group(1), m.group(2)) if m else (re.split(r"[?#]", ref[4:])[0], "")
        out.append(crate)
    return out


def _permissive(expr: str) -> bool:
    """Whether the part may be used under licences of PERMISSIVE alone, by its SPDX expression: OR takes the best
    alternative, AND (and a bracket) needs every part; "MIT/Apache-2.0" reads as an OR. What cannot be read as SPDX
    (a name written out, a placeholder) is not."""
    tokens = re.findall(r"[()]|[^\s()]+", expr.replace("/", " OR "))
    pos = 0

    def term() -> bool:
        nonlocal pos
        if tokens[pos] == "(":
            pos += 1
            ok = alternatives()
            if tokens[pos] != ")":
                raise ValueError
            pos += 1
            return ok
        if tokens[pos] in (")",) or tokens[pos].upper() in ("OR", "AND", "WITH"):
            raise ValueError
        lic, pos = tokens[pos], pos + 1
        if pos < len(tokens) and tokens[pos].upper() == "WITH":
            lic, pos = f"{lic} WITH {tokens[pos + 1]}", pos + 2
        return lic in PERMISSIVE

    def all_of() -> bool:
        nonlocal pos
        ok = term()
        while pos < len(tokens) and tokens[pos].upper() == "AND":
            pos += 1
            ok = term() and ok
        return ok

    def alternatives() -> bool:
        nonlocal pos
        ok = all_of()
        while pos < len(tokens) and tokens[pos].upper() == "OR":
            pos += 1
            ok = all_of() or ok
        return ok

    try:
        return bool(tokens) and alternatives() and pos == len(tokens)
    except (ValueError, IndexError):
        return False


def sbom_parts(sbom: Path, package: str, version: str) -> tuple[list[dict], list[str]]:
    """The parts (name, version, licence) of the CycloneDX SBOM of a package, nested components and those of
    metadata.component too, whose licences are not all PERMISSIVE: none (or NOASSERTION, NONE, UNKNOWN, one with no id
    or name), a copyleft one, one written out. Not the package itself (pkg:pypi/<package>@<version>, without a
    subpath), not a crate of its own workspace (OWN_CRATES: its root, its targets and its path crates), not a crate of
    crates.io or git under a PERMISSIVE licence (its texts are in installer/licenses/rust: cargo_crates); any other crate
    (a pkg:cargo purl or a bom-ref of cargo) is named here. Second: the statements of STATEMENTS that the licences of
    its parts ask for. An SBOM that cannot be read as CycloneDX JSON stops the build."""
    try:
        data = json.loads(sbom.read_text(encoding="utf-8"))
    except (OSError, ValueError) as e:
        raise SystemExit(f"THIRD-PARTY-NOTICES: the SBOM {sbom} cannot be read: {e}") from None
    if not (isinstance(data, dict) and data.get("bomFormat") == "CycloneDX"
            and isinstance(data.get("components", []), list) and isinstance(data.get("metadata", {}), dict)):
        raise SystemExit(f"THIRD-PARTY-NOTICES: the SBOM {sbom} is not a CycloneDX SBOM: read its parts by hand")
    dist = re.sub(r"[-_.]+", "-", package).lower()
    own = re.compile(rf"pkg:pypi/{re.escape(dist)}@{re.escape(version)}(\?[^#]*)?$")
    meta = (data.get("metadata") or {}).get("component")
    root = str(meta.get("bom-ref", "")) if isinstance(meta, dict) else ""
    comps = _sbom_components(data, sbom)
    registry = {str(c.get("name", "")) for c in comps if str(c.get("bom-ref", "")).startswith(CARGO_REFS)}
    out, said = [], []                  # said: of every component, the package and its own crates too (before continue)
    for c in comps:
        found = []
        for x in [x for x in c.get("licenses") or [] if isinstance(x, dict)]:
            lo = x.get("license") if isinstance(x.get("license"), dict) else {}
            found.append(str(x.get("expression") or lo.get("id") or lo.get("name") or "").strip())
            said += [s for t in re.findall(r"[^\s()/]+", str(x.get("expression") or lo.get("id") or ""))
                     if (s := STATEMENTS.get(t)) and s not in said]
        ref, purl, name = str(c.get("bom-ref", "")), str(c.get("purl", "")), str(c.get("name", ""))
        cargo = purl.lower().startswith("pkg:cargo/") or ref.startswith((*CARGO_REFS, "path+"))
        workspace = (root and (ref == root or re.fullmatch(re.escape(root) + r" bin-target-\d+", ref))) or (
            name not in registry and any(fnmatch.fnmatchcase(name, p) for p in OWN_CRATES.get(dist, ())))
        if own.match(purl.lower()) or (cargo and not ref.startswith(CARGO_REFS) and workspace):
            continue
        lic = [x for x in found if x and x.upper() not in ("NOASSERTION", "NONE", "UNKNOWN")]
        if (lic and len(lic) == len(c.get("licenses") or []) and all(_permissive(x) for x in lic)
                and (not cargo or ref.startswith(CARGO_REFS))):
            continue
        out.append({"name": name, "version": str(c.get("version", "")), "licence": " AND ".join(lic)})
    return out, said


def _rust_binary(p: Path) -> bool:
    """Whether a file is a program or a library (PE or ELF) built by rustc: its standard library leaves its paths in it."""
    try:
        with p.open("rb") as f:
            head = f.read(4)
    except OSError:
        return False
    return (head[:2] == b"MZ" or head == b"\x7fELF") and bool(RUSTC_MARK.search(p.read_bytes()))


def crate_file(dist: str) -> str:
    """The file of installer/licenses/rust with the crates of a package (pydantic_core -> pydantic-core.txt)."""
    return re.sub(r"[-_.]+", "-", dist).lower() + ".txt"


def _qt_notes(name: str, shipped: list[str]) -> list[str]:
    """The lines on a Qt for Python package (PySide6, Shiboken6) by the files it ships (lower-case file names)."""
    commercial = any("licenseref-qt-commercial" in f for f in shipped)
    out = [f"  Used under the LGPL-3.0 ({LGPL}, with the GPL-3.0 in LICENSE"
           + ("; a LicenseRef-Qt-Commercial file of the package names the commercial terms of Qt, which do not apply here"
              if commercial else "")
           + "). Its libraries are separate files of the Python folder; you may replace them with your own build of the "
             "same version."]
    if gpl := list(dict.fromkeys(m for m, key in QT_GPL_ONLY if any(key in f for f in shipped))):
        out.append(f"  These modules of {name} are licensed only under the GPL-3.0 (LICENSE) and used here under it: "
                   f"{', '.join(gpl)}.")
    exc = [m for m, key in QT_GPL_EXCEPTION if any(key in f for f in shipped)]
    exc += [f"the tool {t}" for t in QT_TOOLS if t in shipped or f"{t}.exe" in shipped]
    if exc:
        out.append(f"  These parts of {name} are licensed only under the GPL-3.0 with the Qt GPL Exception 1.0 (LICENSE, "
                   f"{QT_PARTS}/LICENSES/Qt-GPL-exception-1.0.txt) and used here under it: {', '.join(exc)}.")
    if QT_PARTS in OWN_LICENCES.get(name.lower(), ()):
        parts = [f"{part}: {', '.join(texts)}" for key, part, texts in QT_FILES if any(key in f for f in shipped)]
        out.append(f"  The third-party parts of Qt and their licences: {QT_PARTS}/ATTRIBUTIONS.txt (the texts in "
                   f"{QT_PARTS}/LICENSES)" + "".join(f"; {p}" for p in parts) + ".")
    return out


def notices(app: Path, site: Path, python: tuple[str, tuple[str, ...], tuple[str, ...]], ver: str, commit: str,
            gmsh_build: str = "") -> str:
    """THIRD-PARTY-NOTICES.txt of a setup: every library of its Python with the version, the licence and the files of the
    licence (paths in the FEAB folder, found through the RECORD of the library, so also Gmsh's share/doc/gmsh; the texts
    of installer/licenses for those that bring none), and where the source of the parts under a copyleft licence is,
    also of those that the libraries bundle (the Gmsh library by its build information `gmsh_build`, numpy and scipy
    by their licence files). `python` = (name of the Python, its licence files, lines on the source of its parts).
    A licence file that it names and that is missing stops the build."""
    from email.parser import Parser
    named = list(python[1])
    out = [f"FEAB {ver} ({commit}): third-party software in this installation", "",
           "FEAB is free software under the GNU General Public License, version 3 or later (LICENSE). This installation",
           "also holds the software below. Each part keeps its own licence; its texts are in the files named (paths in the",
           "FEAB folder).", "", f"{python[0]}: PSF License, {', '.join(python[1])}"]
    copyleft, bundled, shipped, bundled_src = [], [], {}, []
    for di in sorted(site.glob("*.dist-info"), key=lambda d: d.name.lower()):
        meta = Parser().parsestr((di / "METADATA").read_text(encoding="utf-8", errors="replace"), headersonly=True)
        name, version, lic = meta["Name"], meta["Version"], _licence(meta)
        if name.lower().replace("_", "-").startswith("feab-"):
            continue                       # the modules of FEAB: GPL-3.0-or-later (LICENSE), their source is in modules/
        files = set()
        record = di / "RECORD"
        rows = [r.split(",")[0] for r in (record.read_text(encoding="utf-8").splitlines() if record.is_file() else [])]
        shipped[name] = [r.rsplit("/", 1)[-1].lower() for r in rows if (site / r).is_file()]     # not the trimmed ones
        for row in rows:
            f = (site / row).resolve()
            if LICENCE_FILE.search(f.name) and f.is_file() and f.is_relative_to(app.resolve()):
                files.add(f.relative_to(app.resolve()).as_posix())
        own = {p.relative_to(app).as_posix(): p for p in di.rglob("*") if p.is_file() and LICENCE_FILE.search(p.name)}
        files |= set(own)
        for rel, p in sorted(own.items()):
            bundled += [(b, name, version, rel) for b in _bundled(p.read_text(encoding="utf-8", errors="replace"))
                        if _copyleft(b["License"])]
        extra = list(OWN_LICENCES.get(name.lower(), ()))
        if "LGPL" in lic.upper():          # Qt for Python: used under the LGPL-3.0; its wheels bring no text of it
            extra.append(LGPL21 if "LGPL-2" in lic.upper() else LGPL)
        rust_bin = [r for r in rows if r.rsplit("/", 1)[-1].lower().endswith((".pyd", ".so", ".dll", ".exe"))
                    or ".so." in r.lower() or "." not in r.rsplit("/", 1)[-1]]
        rust_bin = [r for r in rust_bin if (site / r).is_file() and _rust_binary(site / r)]
        crates = {(c["name"], c["version"]) for s in di.glob("sboms/*.json") for c in cargo_crates(s)}
        if rust_bin and not crates:
            raise SystemExit(f"THIRD-PARTY-NOTICES: {name} {version} ships a program built by rustc ({rust_bin[0]}), but "
                             "no SBOM of it names its crates: name them and the standard library of Rust in "
                             "notices() of installer/build_exe.py (no table holds them)")
        if crates:
            rust = f"{RUST}/{crate_file(name)}"
            text = (app / rust).read_text(encoding="utf-8") if (app / rust).is_file() else ""     # gone: named missing below
            if text and (missing := sorted(crates - set(re.findall(r"^=== (\S+) (\S+):", text, re.M)))):
                raise SystemExit(f"THIRD-PARTY-NOTICES: {rust} lacks the crates {missing[:8]} of {name} {version}: "
                                 "run installer/crate_licences.py with the site-packages of both setups")
            extra += [rust, APACHE]
        named += extra
        sboms = sorted(p for p in di.glob("sboms/*") if p.is_file())
        listed = sorted(files) + extra + [f"its parts and their licences: {s.relative_to(app).as_posix()}" for s in sboms]
        out.append(f"{name} {version}: {lic}, {', '.join(listed) or '(the package brings no licence file)'}")
        if crates:                                          # the standard library of Rust, in every Rust package
            out.append(f"  {RUST_STD_LINE}, linked statically into {name}: {', '.join(RUST_STD_TEXTS)}")
            named += list(RUST_STD_TEXTS)
        said: list[str] = []                                # the statements that the licences of its parts ask for
        for s in sboms:                                     # the parts it names without a licence, or under a copyleft
            if s.suffix != ".json":
                raise SystemExit(f"THIRD-PARTY-NOTICES: {s.relative_to(app).as_posix()} is not a CycloneDX JSON SBOM: "
                                 "read its parts by hand")
            parts, statements = sbom_parts(s, name, version)
            for part in parts:
                where = (f"THIRD-PARTY-NOTICES: {s.relative_to(app).as_posix()} names {part['name']} {part['version']} "
                         f"{'under ' + part['licence'] if part['licence'] else 'without a licence'}")
                known = SBOM_PARTS.get((name.lower(), part["name"]))
                if not known or known["version"] != part["version"]:
                    raise SystemExit(f"{where}: name it in SBOM_PARTS of installer/build_exe.py")
                if "absent" in known:
                    if known["package"] != version:
                        raise SystemExit(f"{where}: SBOM_PARTS says that {name} {known['package']} does not ship it; "
                                         f"check {name} {version} again")
                    if any(fnmatch.fnmatch(f, pat) for pat in known["absent"] for f in shipped[name]):
                        raise SystemExit(f"{where}, and {name} ships it: give its line in SBOM_PARTS")
                    continue
                out.append(f"  {known['line']}" + (f": {', '.join(known['texts'])}" if known["texts"] else "."))
                named += list(known["texts"])
            said += [x for x in statements if x not in said]
        out += [f"  {x}" for x in said]
        if _copyleft(lic):
            if not files and not extra:
                raise SystemExit(f"THIRD-PARTY-NOTICES: {name} ({lic}) has no licence file in the setup")
            copyleft.append((name, version, lic))
        elif name.lower() in SOURCES:
            raise SystemExit(f"THIRD-PARTY-NOTICES: the licence of {name} was not read as copyleft: {lic!r}")
        if src := BUNDLED_SOURCES.get(name.lower()):
            bundled_src.append(src.format(version=version))
    out += ["", "Where the source of the parts under a copyleft licence is (GNU GPL, LGPL, MPL, CeCILL-C, Sleepycat):"]
    sources_at = len(out)
    for name, version, lic in copyleft:
        src = SOURCES.get(name.lower(), f"https://pypi.org/project/{name}/{version}/#files (its source archive)")
        out.append(f"- {name} {version} ({lic}): {src}")
        if name.lower() == "gmsh":
            out += _gmsh_parts(gmsh_build)
            named += [t for p in GMSH_PARTS for t in p[5]]
        if SOURCES.get(name.lower()) == QT_SOURCE:
            out += _qt_notes(name, shipped[name])
            named += [t for key, _, texts in QT_FILES if any(key in f for f in shipped[name]) for t in texts]
    for b, name, version, rel in bundled:
        text = f"; the text of the LGPL-2.1: {LGPL21}" if "LGPL-2.1" in b["License"] else ""
        named += [LGPL21] if text else []
        out.append(f"- {b['Name']} ({b['License']}), bundled in {name} {version} ({b.get('Files', '')}; see {rel}): "
                   f"{b.get('Availability', 'see ' + rel)}{text}")
        if (s := BUNDLED_STATEMENTS.get(b["Name"].split()[0])) and f"  {s}" not in out[sources_at:]:
            out.append(f"  {s}")
    out += [f"- {line}" for line in bundled_src]
    out += [f"- {line}" for line in python[2]]
    out += ["- the FEAB modules (GPL-3.0-or-later): their source is in modules/.", ""]
    if missing := sorted({f for f in named if not (app / f).exists()}):
        raise SystemExit(f"THIRD-PARTY-NOTICES: the licence files {missing} are missing in {app}")
    return "\n".join(out)


def top_names(app: Path) -> str:
    """The names of the staged folder as |name|name| (lower case) for FEAB.iss: the setup refuses a folder that holds one
    of them, unless it is a FEAB installation (it would overwrite them, and an update deletes python, feab ...)."""
    names = sorted({p.name.lower() for p in app.iterdir()})
    if bad := [n for n in names if any(c in n for c in "|'\"{}")]:
        raise SystemExit(f"names that FEAB.iss cannot check: {bad}")
    return "|" + "|".join(names) + "|"


def write_launchers(app: Path) -> None:
    for name, line in LAUNCHERS.items():
        # only the window starts in the FEAB folder; the others keep the caller's folder: projects and ZIPs given
        # relatively, and the MCP server writes into the folder of its client, not into FEAB
        head = HEAD + ('cd /d "%~dp0"\r\n' if name == "FEAB.bat" else "")
        (app / name).write_text(head + line + "\r\n", encoding="ascii", newline="")


def smoke_test(py: Path, app: Path) -> dict:
    """The staged tree works on its own (python -I, Qt on its offscreen platform: no screen needed): imports of every
    library and of each module of QT_MODULES and VTK_MODULES, the image plugins of Qt read ico and svg, the SVG renderer
    of QtSvg reads an SVG, the icon of FEAB loads, numba compiles a function, Gmsh initialises (its build information
    names the libraries built into it, for THIRD-PARTY-NOTICES.txt), FEAB finds exactly the modules of MODULES and the
    commands of the session load. Returns the versions, the code digest and the build information of Gmsh; FEAB must
    be imported from the staged folder."""
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env["QT_QPA_PLATFORM"] = "offscreen"        # Qt and its plugins load without a screen
    mods = [f"PySide6.{m}" for m in QT_MODULES] + [f"vtkmodules.{m}" for m in VTK_MODULES]
    svg = b'<svg xmlns="http://www.w3.org/2000/svg" width="4" height="4"/>'
    # FEAB imports vtkmodules only (never `import vtk`, which needs the trimmed VTK modules); the plugins of the icons
    code = ("import sys, os, importlib, feab, numpy, scipy, numba, gmsh, rslab, PySide6, PIL, mcp, uvicorn;"
            "import feab.ui.viewer, feab.report.images, feab.mcp, feab.cli;"
            f"[importlib.import_module(m) for m in {mods!r}];"
            "from PySide6.QtCore import QByteArray; from PySide6.QtGui import QIcon, QImageReader;"
            "from PySide6.QtSvg import QSvgRenderer; from PySide6.QtWidgets import QApplication; qapp = QApplication([]);"
            "assert {b'ico', b'svg'} <= {f.data() for f in QImageReader.supportedImageFormats()};"
            f"assert QSvgRenderer(QByteArray({svg!r})).isValid();"
            "assert not QIcon(os.path.join(os.path.dirname(feab.__file__), 'ui', 'data', 'app.ico')).isNull();"
            "assert numba.njit(lambda x: x + 1)(1) == 2;"
            "from vtkmodules.vtkCommonCore import vtkVersion;"
            "from feab.app.results_file import code_digest;"
            "from feab.mesh import GMSH_ARGV; gmsh.initialize(GMSH_ARGV, readConfigFiles=False);"
            "gmsh_build = gmsh.option.getString('General.BuildInfo'); gmsh.finalize();"
            "from feab import modules; found = {m.name for m in modules.installed()};"
            f"assert found == set({sorted(MODULES)!r}), found;"
            "from feab.app import Session; Session.commands();"
            "import json; print(json.dumps({'python': sys.version.split()[0], 'prefix': sys.prefix, 'feab': feab.__file__,"
            " 'version': feab.__version__, 'code_digest': code_digest(), 'numpy': numpy.__version__,"
            " 'vtk': vtkVersion.GetVTKVersion(), 'gmsh': gmsh.__version__, 'gmsh_build': gmsh_build}))")
    r = subprocess.run([str(py), "-I", "-B", "-c", code], cwd=str(app.parent / "cache"), capture_output=True, text=True,
                       env=env)    # -I as the launchers: FEAB is found through feab.pth alone; -B: no .pyc with the stage path
    if r.returncode != 0:
        raise SystemExit(f"smoke test failed:\n{r.stdout}\n{r.stderr}")
    info = json.loads(r.stdout.strip().splitlines()[-1])
    if not Path(info["feab"]).resolve().is_relative_to(app.resolve()):
        raise SystemExit(f"smoke test imported FEAB from {info['feab']}, not from the staged folder {app}")
    return info


def find_iscc(given: str | None) -> Path:
    bases = (os.environ.get("LOCALAPPDATA", "") + r"\Programs", os.environ.get("ProgramFiles(x86)", ""),
             os.environ.get("ProgramFiles", ""))
    cands = [given, os.environ.get("ISCC"), shutil.which("iscc"),
             *(str(Path(b) / "Inno Setup 6" / "ISCC.exe") for b in bases if b)]
    for c in cands:
        if c and Path(c).is_file():
            return Path(c)
    raise SystemExit("Inno Setup 6 (ISCC.exe) was not found: winget install JRSoftware.InnoSetup, or --iscc PATH")


def numeric_version(v: str) -> str:
    """0.1.0.dev0 -> 0.1.0.0 (the file version of Windows has four numbers)."""
    nums = ["".join(filter(str.isdigit, part)) or "0" for part in v.split(".")]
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
    py = unpack_python(fetch_python(stage / "cache" / f"python.{PYTHON_VERSION}.nupkg", PYTHON_URL, PYTHON_SHA256),
                       pydir)
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env["PIP_DISABLE_PIP_VERSION_CHECK"] = "1"
    run([str(py), "-E", "-m", "ensurepip", "--default-pip"], env=env, stdout=subprocess.DEVNULL)
    install_libraries(py, "-E", app, constraints(stage / "constraints.txt"), env)
    freeze = installed_versions(py, env, "-E")
    drop_local_urls(pydir / "Lib" / "site-packages")

    n, size = trim(pydir)
    log(f"trimmed {n} files, {size / 2**20:.0f} MB")
    n, size = prune_libraries(pydir, LIBRARIES)
    log(f"pruned {n} libraries that nothing loads, {size / 2**20:.0f} MB")
    (pydir / "Lib" / "site-packages" / "feab.pth").write_text("../../..\n", encoding="ascii")
    write_launchers(app)
    (app / "requirements-installed.txt").write_text(freeze, encoding="utf-8")

    info = smoke_test(py, app)
    log(f"smoke test: {info}")
    # the LICENSE.txt of the NuGet Python holds the licences of OpenSSL, libffi, bzip2 and Tcl/Tk; those of the software
    # built into CPython (expat, libmpdec, dtoa, the Mersenne Twister, SipHash, zlib ...) are in its Doc/license.rst
    python = (f"Python {PYTHON_VERSION} (CPython, the NuGet package python)", ("python/LICENSE.txt", CPYTHON_NOTICES), ())
    (app / "THIRD-PARTY-NOTICES.txt").write_text(
        notices(app, pydir / "Lib" / "site-packages", python, ver, commit, info["gmsh_build"]), encoding="utf-8")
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
         f"/DOutputBase={base}", f"/DTopNames={top_names(app)}", str(ISS)])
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
