Licence texts that the packages of the FEAB setups do not bring along. THIRD-PARTY-NOTICES.txt of a setup
(written by installer/build_exe.py and build_linux.py) names, for each part, its licence and these files.

LGPL-3.0.txt     GNU Lesser General Public License 3.0, https://www.gnu.org/licenses/lgpl-3.0.txt: Qt for Python
                 (PySide6, Shiboken6), and MED file, Mmg, Gmm++ and row_echelon_integer in the Gmsh library. The
                 GPL-3.0 it builds on is LICENSE.
LGPL-2.1.txt     GNU Lesser General Public License 2.1, https://www.gnu.org/licenses/old-licenses/lgpl-2.1.txt: Open
                 CASCADE Technology, Bamg, the getopt, regex and qsort of GKlib (METIS) and the libquadmath of PETSc
                 in the Gmsh library, libquadmath in numpy and scipy.

gmsh/            libraries built into the Gmsh library (python/Lib/gmsh-*.dll, python/lib/libgmsh.so), from their
                 repositories:
  OCCT_LGPL_EXCEPTION.txt  Open CASCADE Technology, tag V7_8_1 (https://github.com/Open-Cascade-SAS/OCCT)
  FLTK-COPYING.txt         FLTK, tag release-1.3.11 (https://github.com/fltk/fltk)
  PETSc-LICENSE.txt        PETSc, tag v3.15.0 (https://gitlab.com/petsc/petsc)
  HDF5-COPYING.txt         HDF5, tag hdf5-1_10_5 (https://github.com/HDFGroup/hdf5)
  CGNS-license.txt         CGNS, branch develop (https://github.com/CGNS/CGNS)
  Mmg-LICENSE.txt          Mmg, branch master (https://github.com/MmgTools/mmg); its licence is the LGPL-3.0
  MUMPS-*.txt              MUMPS 5.3.5 (https://mumps-solver.org/MUMPS_5.3.5.tar.gz): LICENSE, doc/CeCILL-C_V1-en.txt,
                           the BSD licence of its AMD ordering (src/ana_orderings.F) and PORD/README (public domain);
                           PETSc downloads MUMPS and builds it into the Gmsh library
  OpenBLAS-LICENSE.txt     OpenBLAS, branch develop (https://github.com/OpenMathLib/OpenBLAS): the BLAS and LAPACK of PETSc
  winpthreads-COPYING.txt  mingw-w64 winpthreads, tag v11.0.1 (https://github.com/mingw-w64/mingw-w64): Windows only
  contrib/                 the contributed codes of contrib/ in the source of Gmsh 4.15.2 that its build options name
                           (https://gmsh.info/src/gmsh-4.15.2-source.tgz; CREDITS.txt of Gmsh names only some of them,
                           THIRD-PARTY-NOTICES.txt all): their licence files, the paths kept below contrib/;
                           *.header.txt: the licence in the comment of a source file (ALGLIB in ALGLIB; Freefem++ in
                           bamg; the GNU C Library in GKlib of METIS: getopt, regex and the qsort of gk_mksort.h; MTL,
                           ITL and NIST in gmm; Geogram in hxt; KBIPack in kbipack; John Burkardt's row_echelon_integer
                           in QuadMeshingTools, the rest of which is Gmsh's own code; libpnm of Jef Poskanzer, the DCT
                           code of the Independent JPEG Group and the notice of the MPEG Software Simulation Group in
                           mpeg_encode; base64, bwlabel, the quadric simplification, radixsort and the NIfTI-1 header
                           in nii2mesh, whose Marching Cubes of Thomas Lewiner states no licence; HLBFGS, ICFS and the
                           line search of LBFGS in untangle).
                           tinyobjloader/pnpoly-LICENSE.txt: the licence of PNPOLY of W. Randolph Franklin, a function
                           of tinyobjloader, from its web page (the source names only the page); its safeGetline is a
                           Stack Overflow answer of Johan Rade (CC BY-SA 3.0) and its SplitString follows an entry of
                           Rosetta Code: THIRD-PARTY-NOTICES.txt names them, with no file.
                           eigen/Eigen-src-notices.txt: the notices in the comments of the files of
                           contrib/eigen/Eigen/src that are not under its MPL-2.0 (Intel, SuperLU and Xerox,
                           SuiteSparse, TensorFlow ...), each once; written by installer/eigen_notices.py from the
                           source archive. contrib/untangle holds HLBFGS ("freely available for non-commercial
                           purposes") and ICFS ("internal research use"; "Use of this software for commercial purposes
                           is expressly prohibited without contacting Jorge J. More'"), which the build option Untangle
                           puts into the Gmsh library; THIRD-PARTY-NOTICES.txt says so. Codes of Gmsh's own authors
                           under its licence (QuadTri, WinslowUntangler, domhex) have no file here; one method of
                           domhex/directions3D.cpp is the code of a GameDev.net post of agby (no licence stated) that
                           follows the paper of David Eberly (Geometric Tools), and the two hash functions of
                           hxt/core/include/hxt_tools.h come from a Stack Overflow answer of Thomas Mueller (three
                           lines each, CC BY-SA 3.0; the 64-bit one is the SplitMix64 finalizer of Sebastiano Vigna,
                           public domain): THIRD-PARTY-NOTICES.txt names them, with no file. contrib/hxt/tetBR is
                           TetGen/BR, which CREDITS.txt of Gmsh says is relicensed for Gmsh.
  src/                     the licence in the comment of a file of src/ in the source of Gmsh 4.15.2 that holds the code
                           of others (*.header.txt, the paths kept below src/): libOL (common/libol1.c), robin_hood
                           hashing (common/robin_hood.h), the colormaps of post/ColorTable.cpp (Turbo of Google,
                           Apache-2.0, and those of matplotlib, CC0-1.0) and the CArray class of nanoflann
                           (numeric/nanoflann.hpp, Nicolai M. Josuttis; CREDITS.txt of Gmsh names the rest of
                           nanoflann). graphics/gl2yuv.cpp, from mpeg_encode, has the notice of
                           contrib/mpeg_encode/COPYRIGHT.txt (the same text); mesh/meshOctreeLibOL.cpp holds a function
                           adapted from Geogram (after Geometric Tools) without a notice, named with the notice of
                           Geogram of contrib/hxt; the code of others whose notice CREDITS.txt of Gmsh holds in full
                           (the trackball, gl2gif, the colorbar of Vis5d ...) has no file here, and
                           THIRD-PARTY-NOTICES.txt adds the note on GIF of gl2gif.

qt/              the third-party parts of Qt 6.12.0 that Qt for Python ships: LICENSES/ of the Qt repositories at tag
                 v6.12.0 (qtbase, qtdeclarative, qtsvg, qttools, qtlottie, qtquicktimeline, qtwayland, qtshadertools,
                 qtimageformats; https://github.com/qt) and ATTRIBUTIONS.txt (made from their qt_attribution.json files:
                 name, version, licence, copyright); ICU-LICENSE.txt (ICU 73, tag release-73-2 of
                 https://github.com/unicode-org/icu; the ICU libraries of the Linux wheel); ICU-74-LICENSE.txt (ICU 74,
                 the Unicode License V3, the same text at tags release-74-1 and release-74-2; icudtl.dat of the Windows
                 wheel, the data of ICU 74); Mesa-license.rst (https://gitlab.freedesktop.org/mesa/mesa),
                 LLVM-LICENSE.txt (https://github.com/llvm/llvm-project) and opengl32sw-ConvertUTF.txt (the Unicode
                 licence in the comment of llvm/lib/Support/ConvertUTF.c, tag llvmorg-3.6.2): opengl32sw.dll of the
                 Windows wheel, the Mesa software renderer with LLVM 3.6.2. The setups leave out the Qt tools
                 (designer, qmlls ...), the libraries that only they load and the Qt Virtual Keyboard and Qt Quick 3D
                 plugins (their Qt libraries are not in the wheel); Qt-GPL-exception-1.0 in LICENSES/ is the exception
                 of Qt Designer (Qt6Designer), which stays.

vtk/             the licence files of VTK 9.7.2 (tag v9.7.2 of https://github.com/Kitware/VTK: Copyright.txt,
                 ThirdParty/ and Utilities/, the paths kept) for the libraries that the vtk wheel brings along
                 (vtk.libs, vtkmodules), and OpenXR-SDK-LICENSE.txt (https://github.com/KhronosGroup/OpenXR-SDK) for
                 its openxr_loader.

rslab/           rslab 1.14.0 (MIT), tag v1.14.0 of https://github.com/milanofthe/rslab: its wheel holds no licence file.

rust/            the Rust crates built into pydantic-core, rpds-py, cryptography and rslab (named by the SBOMs of their
                 wheels, *.dist-info/sboms), one file per package, with the licence files of each crate from
                 static.crates.io (checked against the SHA-256 of the SBOM; also those of the code a crate vendors, as
                 c_src/mimalloc/v2/LICENSE), a crate of git from its repository at the commit of the SBOM; the
                 Apache License 2.0 once, Apache-2.0.txt (a crate's file that holds more than it is kept whole; also
                 the text of the Apache-2.0 of METIS in the Gmsh library), and the notices of code of others in the
                 comments of the source files that its SOURCE_NOTICES names (pyo3, libm, lexical, memoffset).
                 Written by installer/crate_licences.py from the site-packages of both setups; the build stops when a
                 crate of a shipped SBOM is missing here. A notice that it cannot read whole (code or licence text
                 next to it) stops it: those notices are written by hand into HAND of crate_licences.py, and so is
                 the licence of a crate without a licence file (also of git) that it cannot fill in.

rust-std/        the standard library of Rust (std, core, alloc, compiler_builtins and the crates built into std),
                 linked statically into pydantic-core, rpds-py, cryptography and rslab: COPYRIGHT.txt and
                 LICENSE-MIT.txt of https://github.com/rust-lang/rust (COPYRIGHT and LICENSE-MIT; the same text at the
                 tags 1.98.1, 1.99.0, 1.99.1 and 1.100.0, the rustc versions of the four packages),
                 compiler-builtins-LICENSE.txt and compiler-builtins-libm-LICENSE.txt
                 (library/compiler-builtins/LICENSE.txt and its libm/LICENSE.txt there: compiler_builtins is MIT AND
                 Apache-2.0 WITH LLVM-exception), Unicode-3.0.txt (LICENSES/Unicode-3.0.txt there: the Unicode tables
                 of core, library/core/src/unicode/unicode_data.rs, by its REUSE.toml); the Apache License 2.0 is
                 rust/Apache-2.0.txt. memchr, a crate of std on Linux, is used under the Unlicense of its Unlicense OR
                 MIT. The build stops when a package ships a program built by rustc and no SBOM names its crates.

pybind11/        LICENSE.txt of pybind11 (tag v3.0.1 of https://github.com/pybind/pybind11; the same text since
                 v2.6.0): compiled into the extensions of contourpy, matplotlib and scipy, which are built with
                 pybind11 3.

matplotlib/      LICENSE/ of matplotlib 3.11.2 (tag v3.11.2 of https://github.com/matplotlib/matplotlib: its fonts,
                 FreeType, HarfBuzz, libraqm, SheenBidi and the other parts it names), not in its wheel;
                 LICENSE_AGG: extern/agg24-svn/src/copying (Anti-Grain Geometry 2.4, compiled into it); LICENSE_QHULL:
                 COPYING.txt of Qhull, tag v8.0.2 of https://github.com/qhull/qhull (its subproject qhull.wrap).

scipy/           LICENSES_bundled.txt of scipy 1.17.1 and the licence files it names, from its source archive
                 (https://pypi.org/project/scipy/1.17.1/#files, scipy-1.17.1.tar.gz; the paths kept, also those of its
                 subprojects); *.header.txt: the licence in the header of a source file (the archive has no file of it).

numpy/           the licence files of the components of numpy 1.26.4 that its wheel does not bring along (the random
                 generators and distributions, x86-simd-sort, SVML, libdivide, lapack-lite), from its source archive
                 (https://pypi.org/project/numpy/1.26.4/#files, numpy-1.26.4.tar.gz; the paths kept); *.header.txt:
                 the licence in the comment of a source file (Dragon4 of Ryan Juckett, the complex maths of FreeBSD's
                 msun, the notice of Sun Microsystems, pocketfft); numpy/fft/pocketfft-LICENSE.md: LICENSE.md of the C
                 pocketfft (branch master of https://github.com/mreineck/pocketfft) that numpy/fft/_pocketfft.c is.

pillow/          LICENSE and PATENTS of libaom 3.14.1 (tag v3.14.1 of https://aomedia.googlesource.com/aom), the AV1
                 encoder in both wheels of Pillow (PIL/_avif of the Windows wheel, libavif in pillow.libs of the Linux
                 wheel): the LICENSE of the Windows wheel has no section for it, and neither wheel has its patent
                 licence. raqm-LICENSE.txt: COPYING of raqm 0.11.0 (tag v0.11.0 of
                 https://github.com/HOST-Oman/libraqm), which the SBOM of Pillow names and the Windows wheel builds
                 into PIL/_imagingft; its LICENSE has no section for it (that of the Linux wheel has).

llvm/            COPYRIGHT.regex of LLVM (llvm/lib/Support, the same text at tags llvmorg-3.6.2 and llvmorg-22.1.0 of
                 https://github.com/llvm/llvm-project): the regex library in llvmlite's LLVM and in opengl32sw.dll of Qt;
                 xxhash.txt: the licence in the headers of llvm/lib/Support/xxhash.cpp and
                 llvm/include/llvm/Support/xxhash.h (llvmorg-22.1.0); ConvertUTF.txt: the Unicode licence in the
                 comment of llvm/lib/Support/ConvertUTF.cpp (llvmorg-22.1.0, in llvmlite's LLVM); regstrlcpy.txt: the
                 licence in the comment of llvm/lib/Support/regstrlcpy.c (Todd C. Miller; the same at llvmorg-3.6.2
                 and llvmorg-22.1.0), part of the regex library.

cpython/         Doc/license.rst of CPython 3.11.9 (tag v3.11.9 of https://github.com/python/cpython): the history of
                 Python and the licences of the software built into it (expat, libmpdec, dtoa, the Mersenne Twister,
                 SipHash, zlib ...), for the Python of the Windows setup, whose LICENSE.txt holds only some of them.

python-build-standalone/
                 the licences of the libraries built into the Python of the Linux setup: python/licenses of
                 cpython-3.11.9+20240814-x86_64-unknown-linux-gnu-pgo+lto-full.tar.zst (SHA-256 73b3bef1220efcfd61dec42af94b9792937fe388bcc7064017c8f3b8e4636187), the full archive
                 of the same release as the install_only_stripped archive of the setup
                 (https://github.com/astral-sh/python-build-standalone/releases/tag/20240814).
