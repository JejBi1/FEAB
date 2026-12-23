"""The notices of others' code in the headers of Eigen that the Gmsh library holds (standard library only).

    python installer/eigen_notices.py gmsh-<version>-source.tgz [--out FILE]

Eigen (contrib/eigen of the source of Gmsh) is under the MPL-2.0, but some of its headers hold code of others with a
notice of its own in a comment (Intel, SuperLU and Xerox, SuiteSparse, TensorFlow ...). This writes those comments,
each once with the files and lines that hold it, into installer/licenses/gmsh/contrib/eigen/Eigen-src-notices.txt
(or FILE): every comment block of contrib/eigen/Eigen/src that names a copyright, a licence, a permission or the public
domain other than the MPL-2.0 header of Eigen. The source archive is read in memory (nothing is unpacked):
https://gmsh.info/src/gmsh-<version>-source.tgz.
"""
from __future__ import annotations

import argparse
import bisect
import re
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "installer" / "licenses" / "gmsh" / "contrib" / "eigen" / "Eigen-src-notices.txt"
# the words of a notice (not a bare BSD or MIT: "EIGEN_OS_BSD ... a BSD variant" of Macros.h names none)
KEY = re.compile(r"copyright|\(c\)\s*\d{4}|\d{4}\s*\(c\)|\u00a9|licen[cs]|permi(ss|t)i?on|are permitted|"
                 r"redistribution|public domain|free software|freely granted", re.I)
# the MPL-2.0 header of Eigen; the copyright lines of its authors count as part of it only in a comment that holds it
# (a "Copyright (c) 1994 by Xerox Corporation" in a comment of its own is a notice)
MPL_TEXT = re.compile(r"This file is part of Eigen|for linear algebra|This Source Code Form is subject|"
                      r"Public License v\. 2\.0|mozilla\.org/MPL", re.I)
AUTHOR = re.compile(r"Copyright \(C\) [0-9][0-9, -]*", re.I)
# an author's line of the MPL header that names a licence of its own is a notice ("..., all rights reserved; BSD")
OWN_TERMS = re.compile(r"\b(BSD|MIT|L?GPL|Apache|zlib|Boost|BSL|ISC|CC0|Unlicense)\b", re.I)
# the start of a raw string of C++: R"(...)", R"x(...)x", u8R"(...)", LR"(...)"
RAW = re.compile(r'(?:u8|[uUL])?R"([^ ()\\\t\n]{0,16})\(')


def blocks(lines: list[str]):
    """(first line, last line) of each comment block: // comments on consecutive lines (also after code on a line, and
    on over a backslash at the end of a line), or a /* ... */ comment, merged with every comment that shares a line
    with it; strings (also raw strings), characters and the digit separators of numbers (1'000) are skipped."""
    spans = []                                       # (first line, last line, kind) of each comment
    src = "\n".join(lines)
    starts = [0] + [m.end() for m in re.finditer("\n", src)]

    def line(pos: int) -> int:                       # the line of a position (a backslash-newline is a line too)
        return bisect.bisect_right(starts, pos) - 1

    i, n = 0, len(src)
    while i < n:
        c = src[i]
        if src.startswith("//", i):
            j = src.find("\n", i)
            while j >= 0 and src[i:j].rstrip().endswith("\\"):
                j = src.find("\n", j + 1)
            j = n if j < 0 else j
            spans.append((line(i), line(j - 1), "//"))
            i = j
        elif src.startswith("/*", i):
            j = src.find("*/", i + 2)
            j = n if j < 0 else j + 2
            spans.append((line(i), line(j - 1), "/*"))
            i = j
        elif c in "uULR" and (m := RAW.match(src, i)) and not (i and (src[i - 1].isalnum() or src[i - 1] == "_")):
            j = src.find(")" + m.group(1) + '"', m.end())
            i = n if j < 0 else j + len(m.group(1)) + 2
        elif c == "'" and i and re.search(r"(?<![\w.])\.?[0-9][\w.']*$", src[max(0, i - 64):i]):
            i += 1                                   # a digit separator: 1'000'000, 0x1'ff
        elif c in "\"'":                                # a string or a character: to its end on the line
            i += 1
            while i < n and src[i] not in (c, "\n"):
                i += 2 if src[i] == "\\" else 1
            i += 1 if i < n and src[i] == c else 0
        else:
            i += 1
    out: list[tuple[int, int, str]] = []
    for a, b, kind in spans:
        if out and (a <= out[-1][1] or (kind == "//" == out[-1][2] and a == out[-1][1] + 1)):
            out[-1] = (out[-1][0], max(b, out[-1][1]), kind)
        else:
            out.append((a, b, kind))
    for a, b, _ in out:
        yield a, b


def eigen_notices(archive: Path) -> str:
    """The text of Eigen-src-notices.txt from the source archive of Gmsh."""
    found: dict[str, tuple[str, list[str]]] = {}
    top = ""
    with tarfile.open(archive, "r:gz") as tar:
        for m in sorted(tar.getmembers(), key=lambda m: m.name):
            top, _, rel = m.name.partition("/")
            if not m.isfile() or not rel.startswith("contrib/eigen/Eigen/src/"):
                continue
            lines = tar.extractfile(m).read().decode("utf-8", "replace").replace("\r\n", "\n").split("\n")
            for a, b in blocks(lines):
                text = "\n".join(lines[a:b + 1])
                # the MPL-2.0 header of Eigen and its authors' lines are not counted: what is left must name a notice
                mpl = any(MPL_TEXT.search(ln) for ln in lines[a:b + 1])
                rest = "\n".join(ln for ln in lines[a:b + 1]
                                 if not (MPL_TEXT.search(ln) or (mpl and AUTHOR.search(ln)
                                                                 and not KEY.search(AUTHOR.sub("", ln))
                                                                 and not OWN_TERMS.search(ln))))
                if KEY.search(rest):
                    # the BSD notice of Intel heads its bindings, each with its own "Content" box after it: once
                    box = re.search(r"\n\s*\*{20,}", text)
                    if "Intel Corporation" in text and box:
                        text = text[:box.start()] + "\n [the description of the file]\n*/"
                    key = re.sub(r"\s+", " ", text)
                    found.setdefault(key, (text, []))[1].append(f"{rel[len('contrib/eigen/'):]}:{a + 1}-{b + 1}")
    if not found:
        raise SystemExit(f"{archive}: no notice in contrib/eigen/Eigen/src (not a source archive of Gmsh?)")
    source = top.removesuffix("-source") if top.endswith("-source") else top
    out = [f"The licence and copyright notices in the comments of the headers of Eigen (contrib/eigen/Eigen/src of the "
           f"source of {source.replace('gmsh-', 'Gmsh ')}) other than its MPL-2.0 header, each once, with the files and "
           f"lines that hold it. Written by installer/eigen_notices.py from https://gmsh.info/src/{top}.tgz.\n"]
    for text, where in found.values():
        out.append(f"=== {', '.join(where)}\n{text}\n")
    return "\n".join(out)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("archive", type=Path, help="gmsh-<version>-source.tgz")
    ap.add_argument("--out", type=Path, default=OUT, help="the file to write")
    a = ap.parse_args(argv)
    a.out.write_text(eigen_notices(a.archive), encoding="utf-8", newline="\n")
    print(f"{a.out}: written")


if __name__ == "__main__":
    main()
