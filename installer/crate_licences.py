"""The licence files of the Rust crates built into the Python packages of the setups (standard library only).

    python installer/crate_licences.py SITE_PACKAGES [SITE_PACKAGES ...] [--cache DIR]

Packages written in Rust (pydantic-core, rpds-py, cryptography, rslab) bring their own licence and an SBOM
(`*.dist-info/sboms/*.json`, CycloneDX) that names the crates built into them, but not the licence files of those
crates, whose MIT and BSD licences ask for their copyright notice in every copy. For each such package this writes
installer/licenses/rust/<package>.txt: every crate of its SBOMs in all the given site-packages (the stages of the
Windows and the Linux setup: their crates differ) with its licence and the licence files it brings (LICENSE*,
COPYING*, NOTICE*, LICENSES/, also those of code it vendors, as c_src/mimalloc/v2/LICENSE, and an AUTHORS file at its
top that holds its licence), downloaded from static.crates.io and checked against the SHA-256 of the SBOM, and the
notices that SOURCE_NOTICES names in the comments of its source files; a crate of git (on GitHub) from its folder at
the commit its SBOM names (the build stops when it has none, no licence file there, a submodule or a link out of the
tree). A notice that the scan of the comments cannot read whole stops it: the notices of that file are then written
by hand into HAND, for that version of the crate (so is the licence of a crate without a licence file that the build
cannot fill in). The full text of the Apache License 2.0 is written once,
rust/Apache-2.0.txt; a crate's licence file that is
that text word for word (with or without its appendix, its copyright lines aside) is replaced by a reference and its
copyright lines, any other file (another licence, notices, a changed word) is kept whole.
build_exe.notices stops the build when a crate of a shipped SBOM is missing in the file.
"""
from __future__ import annotations

import argparse
from collections import Counter
import difflib
import fnmatch
import hashlib
import io
import json
import posixpath
import re
import tarfile
import tomllib
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from build_exe import LICENCES, ROOT, cargo_crates, crate_file

URL = "https://static.crates.io/crates/{name}/{name}-{version}.crate"
RAW = "https://raw.githubusercontent.com/{repo}/{rev}/{name}"
TREE = "https://api.github.com/repos/{repo}/git/trees/{rev}?recursive=1"
UA = {"User-Agent": "crate-licences/1.0"}
NAMES = re.compile(r"^(LICEN[CS]E|COPYING|COPYRIGHT|NOTICE|UNLICENSE)", re.I)
AUTHORS = re.compile(r"^AUTHORS", re.I)          # kept at the top of a crate when it holds a licence (r-efi)
AUTHORS_LICENCE = re.compile(r"copyright|licen[cs]", re.I)
# below the top of a crate: not the licence files of its tests, benches, examples, fuzzing and CI, and no source code
# whose name starts with "license" (src/license.rs)
SKIP_DIRS = {"tests", "test", "benches", "examples", "fuzz", ".github", ".cargo"}
CODE = {".rs", ".c", ".h", ".cc", ".cpp", ".hpp", ".py", ".toml", ".json", ".yml", ".yaml", ".js", ".ts", ".sh", ".ps1",
        ".in", ".cmake", ".html", ".css", ".lock"}
MAX = 512 * 1024                     # bytes of one licence file
MANIFESTS = 200                      # Cargo.toml files that the repository of a crate of git may hold
APACHE = ("Apache License", "Version 2.0, January 2004", "TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION")
END = ["end", "of", "terms", "and", "conditions"]          # the end of the terms of the Apache text, before its appendix
SUBSTITUTE = {"http": "https"}       # the words a copy of the Apache text may change (getrandom: http -> https)
MOVED_WORDS = 20                     # a part of the Apache text that a copy puts elsewhere (pyo3: the appendix at its top)
TEMPLATE = ("[yyyy]", "{yyyy}", "[name of copyright owner]", "{name of copyright owner}")
TEMPLATE_REST = re.compile(r"copyright|\[yyyy\]|\{yyyy\}|\[name of copyright owner\]|\{name of copyright owner\}|\W",
                           re.I)
COPYRIGHT = re.compile(r"copyright|©|\(c\)\s*\d{4}|\d{4}\s*\(c\)", re.I)
# a line that goes on with the holders of the copyright line above it: a year first (an indented line after a comma or
# "and" is one too)
CONTINUED = re.compile(r"\s*(\(c\)\s*|©\s*)?\d{4}\b.*")
RULE = re.compile(r"\s*(//[-!/]*|/\*+|\*)?\s*(=+|-+)?\s*")         # an empty comment line or a rule (/* ====, //-)
SPDX = re.compile(r"SPDX-License-Identifier")
# a paragraph of a comment that reads as licence text (lru: its MIT text in // paragraphs between blank lines; zlib:
# its numbered conditions; BSD-4: its clause of the acknowledgement); "as is" only quoted or in capitals ("as is
# possible" in a doc comment is none)
LICENCE_TEXT = re.compile(r"\b(permission|permitted|copyright|licen[cs]|warrant|liab|redistribut|condition|disclaim|"
                          r"notice|rights reserved|misrepresent|altered|acknowledg)|[\"'`]as[ -]is\b|(?-i:\bAS[ -]IS\b)",
                          re.I)
# a character literal that may be a quote: '"', '\"', b'"', also with a longer escape ('\u{22}', '\x7', '\u00e9', C's
# '\042'); "'\" opens nothing else in Rust or C
CHAR = re.compile(r"[bcLuU]?'(\\.[^\\'\n]{0,16}|[^\\'])'")
DOC = re.compile(r"\s*//(/(?!/)|!)")                 # a doc comment of Rust: /// (not ////) or //!
RAW_STRING = re.compile(r'[bc]?r(#*)"')             # the start of a raw string of Rust: r"...", r#"..."#, br"...", cr"..."
RAW_CPP = re.compile(r'(u8|[uUL])?R"([^()\\\s]{0,16})\(')   # of C++: R"(...)", R"x(...)x", u8R"(...)"
# the notices of a file that the scan cannot read whole (a stop of comment_notices), written here by hand after reading
# the file: (crate, version, path of the file in the crate) -> its notices (none: ()), which then stand for the scan of
# that file; the build stops when the scan reads such a file whole (the entry is no longer needed). Path "" for the
# licence of a crate that brings no licence file (also a crate of git whose repository the build cannot read) and whose
# licence entry() cannot fill in. Another version of the crate is read again.
HAND: dict[tuple[str, str, str], tuple[str, ...]] = {}
BY_HAND = "write the notices of the file into HAND of installer/crate_licences.py"
# the notices that a crate holds only in the comments of its source files, for code of others under a licence that asks
# for them in a copy (pyo3: Daniel Grunwald's MIT licence of rust-cpython; libm and the libm.rs of lexical: the notices
# of Sun, FreeBSD and CORE-MATH; memoffset: src/raw_field.rs names Ralf Jung beside the holder of its LICENSE): each
# comment that names a copyright, once; the build stops when the files hold none
SOURCE_NOTICES = {"pyo3": ("src/buffer.rs",), "libm": ("src/math/*.rs",), "lexical-parse-float": ("src/libm.rs",),
                  "lexical-util": ("src/libm.rs",), "memoffset": ("src/raw_field.rs",)}
MIT = """Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
documentation files (the "Software"), to deal in the Software without restriction, including without limitation the
rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit
persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the
Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE
WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR
COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE."""


def get(url: str) -> bytes:
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
        return r.read()


def fetch(name: str, version: str, sha256: str, cache: Path | None) -> bytes:
    path = cache / f"{name}-{version}.crate" if cache else None
    if path and path.is_file():
        data = path.read_bytes()
    else:
        data = get(URL.format(name=name, version=version))
        if path:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
    if sha256 and hashlib.sha256(data).hexdigest() != sha256.lower():
        raise SystemExit(f"{name} {version}: the SHA-256 of the download differs from the SBOM")
    return data


def is_licence_path(rel: str) -> bool:
    """A licence file of the crate: at its top, in LICENSES/, or deeper (vendored code) when not in tests and the like."""
    parts = rel.split("/")
    if len(parts) == 1:
        return bool(NAMES.match(parts[0]))
    if len(parts) == 2 and parts[0] in ("LICENSES", "licenses"):
        return True
    name = parts[-1]
    return (bool(NAMES.match(name)) and not SKIP_DIRS & {p.lower() for p in parts[:-1]}
            and Path(name).suffix.lower() not in CODE)


def is_authors(rel: str, text: str) -> bool:
    """An AUTHORS file at the top of the crate that holds its licence or copyright (r-efi has no LICENSE)."""
    return "/" not in rel and bool(AUTHORS.match(rel)) and bool(AUTHORS_LICENCE.search(text))


def licence_files(data: bytes, name: str, version: str) -> list[tuple[str, str]]:
    """(path in the crate, text) of its licence files, read in memory (nothing is unpacked)."""
    root = f"{name}-{version}/"
    out = []
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tar:
        for m in tar.getmembers():
            rel = m.name[len(root):]
            if (m.isfile() and m.name.startswith(root) and m.size <= MAX
                    and (is_licence_path(rel) or ("/" not in rel and AUTHORS.match(rel)))):
                text = tar.extractfile(m).read().decode("utf-8", errors="replace").replace("\r\n", "\n").strip()
                if is_licence_path(rel) or is_authors(rel, text):
                    out.append((rel, text))
    return sorted(out)


def scan_comments(lines: list[str], rust: bool = True) -> tuple[list[tuple[str, str]], dict[int, int]]:
    """Each line of a source file as (kind, style): kind "code" (code, or a string, outside a comment in it), "comment"
    (comments only) or "blank"; style "/*" for a line in a /* */ comment, "//" for a line comment. Also the /* */
    comments: the line each opens on -> the line it closes on. A string is followed over the ends of lines, so a "/*" or
    "//" in it, or in a character literal or a // comment, opens nothing; raw strings have no escapes (Rust r"..",
    br"..", cr"..", C++ R"(..)"); Rust (rust) has nested /* */ comments, a // comment of C goes on over a backslash at
    the end of its line (also with white space after it). Stops (SystemExit) when a string or a comment is still open at the end of the file."""
    out: list[tuple[str, str]] = []
    blocks: dict[int, int] = {}
    depth, opener = 0, -1
    close, raw = "", False                           # the end of the string the scan is in; a raw string: no escapes
    cont = False                                     # C: the // comment of the line above goes on (a backslash at its end)
    for n, line in enumerate(lines):
        if cont:
            cont = line.rstrip().endswith("\\")
            out.append(("comment", "//"))
            continue
        code, style = bool(close), "/*" if depth else ""
        i = 0
        while i < len(line):
            if depth:
                if line.startswith("*/", i):
                    depth -= 1
                    i += 2
                    if not depth:
                        blocks[opener] = n
                elif rust and line.startswith("/*", i):
                    depth += 1
                    i += 2
                else:
                    i += 1
            elif close:                              # in a string: to its end
                if line.startswith(close, i):
                    close, i = "", i + len(close)
                else:
                    i += 2 if line[i] == "\\" and not raw else 1
            elif line.startswith("//", i):
                style = style or "//"
                cont = not rust and line.rstrip().endswith("\\")
                break
            elif line.startswith("/*", i):
                depth, opener, style = 1, n, style or "/*"
                i += 2
            elif m := CHAR.match(line, i):
                code, i = True, m.end()
            elif rust and (m := RAW_STRING.match(line, i)) and not (i and (line[i - 1].isalnum() or line[i - 1] == "_")):
                code, close, raw, i = True, '"' + m.group(1), True, m.end()
            elif not rust and (m := RAW_CPP.match(line, i)) and not (i and (line[i - 1].isalnum() or line[i - 1] == "_")):
                code, close, raw, i = True, ")" + m.group(2) + '"', True, m.end()
            else:
                if line[i] == '"':
                    close, raw = '"', False
                code = code or not line[i].isspace()
                i += 1
        out.append(("code" if code else "comment" if style else "blank", style))
    if depth or close:
        raise SystemExit(f"a {'/* */ comment' if depth else 'string'} runs to the end of the file: {BY_HAND}")
    return out, blocks


def comment_notices(text: str, rust: bool = True) -> list[str]:
    """The comments of a source file that name a copyright: a /* */ comment whole (with the comments that share a line
    with it); a // comment from the rules above the line of the copyright to its end, and on over blank lines with the
    paragraphs of // lines after it that read as licence text (permission, conditions, warranty ...); a paragraph of
    SPDX lines next to the notice (over blank lines) with it. Stops (SystemExit) when a copyright is in a line with code,
    a /* */ comment that names one shares a line with code, or a paragraph of comments above or below the notice, up to
    code, reads as licence text (the notice may go on there; not the notice before, one that names its own copyright or
    the doc comments (///, //!) of a paragraph further away): the notices of such a file are written into HAND."""
    lines = text.replace("\r\n", "\n").split("\n")
    kinds, blocks = scan_comments(lines, rust)
    opened: dict[int, list[int]] = {}                # a line of a /* */ comment -> the lines its comments open on
    for first, last in blocks.items():
        for k in range(first, last + 1):
            opened.setdefault(k, []).append(first)

    def plain(k: int) -> bool:                       # a line of a // comment that is no doc comment (/// or //!)
        return kinds[k] == ("comment", "//") and not DOC.match(lines[k])

    def run(k: int, step: int) -> int:               # the last line of the comment lines from k on (step -1: up)
        while 0 <= k + step < len(lines) and kinds[k + step][0] == "comment":
            k += step
        return k

    def paragraph(k: int, step: int, docs: bool = True) -> str:    # those lines ("" when they are only SPDX lines)
        out = [lines[x] for x in range(min(k, run(k, step)), max(k, run(k, step)) + 1)
               if docs or not DOC.match(lines[x])]
        return "" if all(SPDX.search(x) for x in out) else " ".join(out)

    def skip(k: int, step: int) -> int:              # the first line after the blank lines from k on
        while 0 <= k < len(lines) and kinds[k][0] == "blank":
            k += step
        return k

    out, done = [], -1
    for i, ln in enumerate(lines):
        if i <= done or not COPYRIGHT.search(ln):
            continue
        if kinds[i][0] == "code":
            raise SystemExit(f"a copyright in a line with code: {ln.strip()!r}: {BY_HAND}")
        if kinds[i][0] != "comment":
            continue
        if i in opened:                              # the /* */ comment, with those that share a line with it
            start, end, grown = i, i, True
            while grown:
                grown = False
                for k in range(start, end + 1):
                    for f in opened.get(k, ()):
                        if f < start or blocks[f] > end:
                            start, end, grown = min(start, f), max(end, blocks[f]), True
            if any(kinds[k][0] == "code" for k in range(start, end + 1)):
                raise SystemExit(f"a comment with a copyright shares a line with code: {ln.strip()!r}: {BY_HAND}")
        else:
            start = end = i
            while start > 0 and kinds[start - 1] == ("comment", "//") and RULE.fullmatch(lines[start - 1]):
                start -= 1
            while end + 1 < len(lines) and kinds[end + 1] == ("comment", "//"):
                end += 1
            while True:                              # a paragraph of the licence after blank lines
                nxt = end + 1
                while nxt < len(lines) and kinds[nxt][0] == "blank":
                    nxt += 1
                if nxt == end + 1 or nxt >= len(lines) or not plain(nxt):
                    break
                para = nxt
                while para + 1 < len(lines) and plain(para + 1):
                    para += 1
                if not LICENCE_TEXT.search(" ".join(lines[nxt:para + 1])):
                    break
                end = para
        if start > 0 and kinds[start - 1][0] == "comment" and SPDX.search(lines[start - 1]):
            start -= 1
        for step in (-1, 1):                         # a paragraph of SPDX lines next to it, over blank lines
            k = skip(start - 1 if step < 0 else end + 1, step)
            if 0 <= k < len(lines) and kinds[k][0] == "comment" and not (step < 0 and run(k, step) <= done) \
                    and all(SPDX.search(lines[x]) for x in range(min(k, run(k, step)), max(k, run(k, step)) + 1)):
                start, end = (run(k, step), end) if step < 0 else (start, run(k, step))
        # the paragraphs of comments above and below, over blank lines, to code (the notice before, and one below that
        # names its own copyright, are notices of their own; the doc comments of a paragraph further away are not read)
        for step in (-1, 1):
            k, first = skip(start - 1 if step < 0 else end + 1, step), True
            while 0 <= k < len(lines) and kinds[k][0] == "comment":
                if not ((step < 0 and k <= done) or (step > 0 and COPYRIGHT.search(lines[k]))) \
                        and LICENCE_TEXT.search(paragraph(k, step, docs=first)):
                    raise SystemExit(f"the notice of {ln.strip()!r} may go on at line {k + 1} ({lines[k].strip()!r}): "
                                     f"{BY_HAND}")
                k, first = skip(run(k, step) + step, step), False
        out.append("\n".join(x.rstrip() for x in lines[start:end + 1]).strip("\n"))
        done = end
    return out


def wants_source(name: str, version: str) -> bool:
    """Whether the source of the crate is read for notices: SOURCE_NOTICES or HAND names files of it."""
    return bool(SOURCE_NOTICES.get(name)) or any((n, v) == (name, version) and rel for n, v, rel in HAND)


def file_notices(name: str, version: str, files: list[tuple[str, str]]) -> list[tuple[str, str]]:
    """(path, comment) of the notices in the comments of the files (path, text) of the crate that SOURCE_NOTICES names,
    each once (whitespace aside); those of HAND for a file whose scan stops. Stops when the files hold none, when one
    cannot be read whole and HAND does not name it, when HAND names a file the scan reads whole, or one that is not
    among the files."""
    hand = {rel for n, v, rel in HAND if (n, v) == (name, version) and rel}
    out, seen = [], set()
    for rel, text in sorted(files):
        try:
            notes = comment_notices(text, rust=rel.endswith(".rs"))
        except SystemExit as e:
            if rel not in hand:
                raise SystemExit(f"{name} {version}, {rel}: {e}") from None
            notes = list(HAND[name, version, rel])
        else:
            if rel in hand:
                raise SystemExit(f"{name} {version}, {rel}: HAND of installer/crate_licences.py names it, but the scan "
                                 "reads it whole: remove the entry")
        for note in notes:
            key = " ".join(words(note))
            if key not in seen:
                seen.add(key)
                out.append((rel, note))
    if hand - {rel for rel, _ in files}:
        raise SystemExit(f"{name} {version}: HAND of installer/crate_licences.py names "
                         f"{', '.join(sorted(hand - {rel for rel, _ in files}))}, which is no file of the crate that "
                         "SOURCE_NOTICES reads")
    if not out and SOURCE_NOTICES.get(name):
        raise SystemExit(f"{name} {version}: no notice in the comments of {', '.join(SOURCE_NOTICES[name])} "
                         "(SOURCE_NOTICES of installer/crate_licences.py): find where the code of others went")
    return out


def source_notices(data: bytes, name: str, version: str) -> list[tuple[str, str]]:
    """The notices of file_notices in the source files of a crate of crates.io that SOURCE_NOTICES names."""
    if not wants_source(name, version):
        return []
    root = f"{name}-{version}/"
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tar:
        files = [(m.name[len(root):], tar.extractfile(m).read().decode("utf-8", errors="replace"))
                 for m in tar.getmembers() if m.isfile() and m.name.startswith(root)
                 and any(fnmatch.fnmatchcase(m.name[len(root):], p) for p in SOURCE_NOTICES.get(name, ()))]
    return file_notices(name, version, files)


def package_name(manifest: str) -> str | None:
    """The name of the package of a Cargo.toml (None for a workspace without a package, or one that does not parse)."""
    try:
        return tomllib.loads(manifest).get("package", {}).get("name")
    except tomllib.TOMLDecodeError:
        return None


def git_licence_files(c: dict, notes: list[tuple[str, str]] | None = None) -> list[tuple[str, str]]:
    """The licence files of a crate of git on GitHub at the commit of its SBOM (the tree of that commit, read through
    the API of GitHub): those of the folder of the crate (the one whose Cargo.toml names it, without the folders of
    other crates in it) and those at the top of the repository (of a workspace); into notes the notices of its source
    files that SOURCE_NOTICES names (file_notices). Stops when the crate names no such commit, when the commit holds no
    licence file, a submodule or a link that leads out of its tree (not when HAND holds its licence: none, or those it
    holds, which entry() then refuses)."""
    name, version = c["name"], c["version"]
    by_hand = (name, version, "") in HAND
    hint = f"write its licence text into HAND of installer/crate_licences.py, key ({name!r}, {version!r}, '')"
    repo, rev = c.get("git") or ("", "")
    m = re.fullmatch(r"https://github\.com/([\w.-]+/[\w.-]+?)(?:\.git)?/?", repo)
    if not m or not re.fullmatch(r"[0-9a-f]{40}", rev):
        raise SystemExit(f"{name} {version}: a crate of git without a repository on GitHub and a commit in its "
                         f"SBOM ({repo or 'no repository'} {rev or 'no commit'}): {hint}")
    tree = json.loads(get(TREE.format(repo=m.group(1), rev=rev)))
    if tree.get("truncated"):
        raise SystemExit(f"{name} {version}: the tree of {repo} at {rev} is too large for the API of GitHub: {hint}")
    items = {t.get("path", ""): t for t in tree.get("tree", [])}

    def raw(rel: str) -> str:
        return get(RAW.format(repo=m.group(1), rev=rev, name=urllib.parse.quote(rel))).decode("utf-8", errors="replace")

    manifests = sorted(p for p, t in items.items() if t.get("type") == "blob" and posixpath.basename(p) == "Cargo.toml"
                       and not SKIP_DIRS & {x.lower() for x in p.split("/")[:-1]})
    if len(manifests) > MANIFESTS:
        raise SystemExit(f"{name} {version}: {repo} holds more than {MANIFESTS} Cargo.toml files")
    folders = {posixpath.dirname(p): package_name(raw(p)) for p in manifests}
    homes = [d for d, n in folders.items() if n == name]
    if len(homes) != 1:
        raise SystemExit(f"{name} {version}: {len(homes)} Cargo.toml files of the crate in {repo} at {rev}: {hint}")
    home = homes[0]
    others = [d for d in folders if d != home and (not home or d.startswith(f"{home}/"))]      # crates in its folder

    def inner(rel: str) -> str | None:
        """The path of a file of the crate in its folder (a file at the top of the repository: its path), else None."""
        if "/" not in rel:
            return rel
        if home and not rel.startswith(f"{home}/"):
            return None
        if any(rel.startswith(f"{o}/") for o in others):
            return None
        return rel[len(home) + 1:] if home else rel

    def target(rel: str) -> str | None:              # a link (mode 120000): the file it leads to, in the tree
        to = rel
        for _ in range(8):
            if items[to].get("mode") != "120000":
                return to
            to = posixpath.normpath(posixpath.join(posixpath.dirname(to), raw(to).strip()))
            if to == ".." or to.startswith("../") or items.get(to, {}).get("type") != "blob":
                if by_hand:
                    return None
                raise SystemExit(f"{name} {version}: {rel} of {repo} at {rev} links to {to}, not a file of the tree: "
                                 f"{hint}")
        if by_hand:
            return None
        raise SystemExit(f"{name} {version}: {rel} of {repo} at {rev} is a chain of links: {hint}")

    out, sources = [], []
    for rel, t in sorted(items.items()):
        sub = inner(rel)
        if sub is None:
            continue
        if t.get("type") == "blob" and any(fnmatch.fnmatchcase(sub, p) for p in SOURCE_NOTICES.get(name, ())) \
                and (to := target(rel)):
            sources.append((sub, raw(to)))
        if SKIP_DIRS & {x.lower() for x in sub.split("/")[:-1]}:
            continue
        if t.get("type") == "commit" and not by_hand:
            raise SystemExit(f"{name} {version}: {rel} is a submodule of {repo} at {rev}: {hint}")
        if t.get("type") != "blob" or not (is_licence_path(sub) or ("/" not in sub and AUTHORS.match(sub))):
            continue
        to = target(rel)
        if to is None or items[to].get("size", 0) > MAX:
            continue
        text = raw(to).replace("\r\n", "\n").strip()
        if is_licence_path(sub) or is_authors(sub, text):
            out.append((rel, text))
    if not out and not by_hand:
        raise SystemExit(f"{name} {version}: no licence file in {repo} at {rev}: {hint}")
    if notes is not None and wants_source(name, version):
        notes += file_notices(name, version, sources)
    return out


def is_apache(text: str) -> bool:
    flat = " ".join(text.split())
    return all(k in flat for k in APACHE) and len(flat) > 8000


def words(text: str) -> list[str]:
    return re.findall(r"\w+", text.lower())


def is_template(line: str) -> bool:
    """The copyright line of the appendix of the Apache text as it stands ("Copyright [yyyy] [name of copyright owner]")."""
    return any(t in line for t in TEMPLATE) and not TEMPLATE_REST.sub("", line)


def copyrights(text: str, reference: list[str] | None = None) -> list[str]:
    """The copyright lines of a licence file, each with the lines that go on with its holders: with the reference
    text, every line that names a copyright ("Copyright", "©", "(c) 2019") and is not a line of that text (also one
    without a year, "Copyright The Foo Authors", and one that fills in the template of the appendix in part); without
    it, those with a year, (c) or ©. The template of the appendix as it stands is none."""
    ref = f" {' '.join(reference)} " if reference is not None else ""
    out: list[str] = []
    lines = text.splitlines()
    for i, ln in enumerate(lines):
        if not COPYRIGHT.search(ln) or is_template(ln):
            continue
        if reference is not None:
            if f" {' '.join(words(ln))} " in ref:       # a line of the Apache text itself (its section 4)
                continue
        elif not re.search(r"\d{4}|\(c\)|©", ln, re.I):
            continue
        out.append(ln.strip())
        indent = len(ln) - len(ln.lstrip())
        for nxt in lines[i + 1:]:                        # the lines that go on with its holders
            if not nxt.strip() or COPYRIGHT.search(nxt):
                break
            if not (CONTINUED.fullmatch(nxt) or (len(nxt) - len(nxt.lstrip()) > indent
                                                 and re.search(r"(,|\band|&)\s*$", out[-1]))):
                break
            out.append(nxt.strip())
    return out


def differences(reference: list[str], body: list[str], full: list[str]) -> int:
    """The number of words in which body differs from the reference text (every word left out, put in or changed),
    but for what a copy of the Apache text may do: change a word of SUBSTITUTE, leave out the template line of the
    appendix (its copyright lines stand for it) or the END of the terms (at the end of a reference without the
    appendix), and hold a part of at least MOVED_WORDS words of the appendix (the words of the full text after END)
    at its start or its end (pyo3: the boilerplate notice at its top)."""
    k = next((k for k in range(len(full)) if full[k:k + len(END)] == END), -1)
    appendix = f" {' '.join(full[k + len(END):])} " if k >= 0 else ""
    template = words("Copyright [yyyy] [name of copyright owner]")
    t0 = next((k for k in range(len(reference)) if reference[k:k + len(template)] == template), -1)
    cost = 0
    for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, reference, body, autojunk=False).get_opcodes():
        if tag == "equal":
            continue
        old, new = reference[i1:i2], body[j1:j2]
        if tag == "replace" and [SUBSTITUTE.get(w, w) for w in old] == new:
            continue
        if old and not ((t0 >= 0 and t0 <= i1 and i2 <= t0 + len(template))
                        or (i2 == len(reference) and old == END)):
            cost += len(old)
        if new and not (len(new) >= MOVED_WORDS and (j1 == 0 or j2 == len(body))
                        and f" {' '.join(new)} " in appendix):
            cost += len(new)
    return cost


def only_apache(text: str, reference: list[str]) -> bool:
    """The file is the Apache License 2.0 and nothing else: its words, its copyright lines aside, are those of the
    reference text, with its appendix or up to the END of its terms, but for what differences allows (libm's
    LICENSE.txt also holds the MIT licence and notices; a changed, a left out or a moved word of the terms keeps a
    file whole)."""
    if not is_apache(text):
        return False
    own = set(copyrights(text, reference))
    body = words("\n".join(ln for ln in text.splitlines() if ln.strip() not in own))
    refs = [reference]
    k = next((k for k in range(len(reference)) if reference[k:k + len(END)] == END), -1)
    if k >= 0:
        refs.append(reference[:k + len(END)])
    return any(differences(r, body, reference) == 0 for r in refs)


def pick_apache(texts: list[str]) -> str | None:
    """The plain Apache License 2.0 among the licence files of the crates: the text most of them hold (whitespace
    aside) that has the appendix, no exception (LLVM) and no copyright lines; of those copies, the first given."""
    plain = [t for t in texts if is_apache(t) and "APPENDIX" in t and "LLVM" not in t and not copyrights(t)]
    if not plain:
        return None
    norm = Counter(" ".join(t.split()) for t in plain)
    best = max(norm.values())
    return next(t for t in plain if norm[" ".join(t.split())] == best)


def entry(c: dict, files: list[tuple[str, str]], reference: list[str],
          notes: list[tuple[str, str]] | None = None) -> str:
    head = f"=== {c['name']} {c['version']}: {c['licence'] or 'no licence named in the SBOM'}"
    if c.get("author"):
        head += f"\n    authors: {c['author']}"
    if c.get("git"):
        head += f"\n    from git: {c['git'][0]}" + (f" (commit {c['git'][1]})" if c["git"][1] else "")
    out = [head]
    if not files:                       # (the notices of others' code in its source do not stand for its own licence)
        lic = c["licence"] or ""
        # the licences it may be used under, one of them chosen (MIT OR Apache-2.0, MIT/Apache-2.0); none for "AND"
        alts = set() if re.search(r"\bAND\b", lic) else {a.strip(" ()") for a in re.split(r"\s+OR\s+|/", lic) if a}
        if (c["name"], c["version"], "") in HAND:   # written by hand
            if not any(t.strip() for t in HAND[c["name"], c["version"], ""]):
                raise SystemExit(f"{c['name']} {c['version']}: its licence in HAND of installer/crate_licences.py is "
                                 "empty")
            out.append("--- (the crate brings no licence file; its licence from HAND of installer/crate_licences.py)\n"
                       + "\n\n".join(HAND[c["name"], c["version"], ""]))
        elif "MIT" in alts:                # the MIT licence with its authors as the copyright holders
            out.append(f"--- (the crate brings no licence file; the MIT licence)\nCopyright (c) the authors of "
                       f"{c['name']}{': ' + c['author'] if c.get('author') else ''}\n\n{MIT}")
        elif alts == {"Apache-2.0"}:
            out.append("--- (the crate brings no licence file; the Apache License 2.0, Apache-2.0.txt of this folder; "
                       "its authors hold the copyright)")
        else:
            raise SystemExit(f"{c['name']} {c['version']}: no licence file, and its licence "
                             f"{lic or '(none named in the SBOM)'} cannot be filled in: write its licence text into HAND "
                             f"of installer/crate_licences.py, key ({c['name']!r}, {c['version']!r}, '')")
    if files and (c["name"], c["version"], "") in HAND:
        raise SystemExit(f"{c['name']} {c['version']}: HAND of installer/crate_licences.py holds a licence for it, but "
                         "the crate brings licence files: remove the entry")
    for rel, text in files:
        if only_apache(text, reference):
            out.append(f"--- {rel}: the Apache License 2.0 (Apache-2.0.txt of this folder)"
                       + "".join(f"\n    {ln}" for ln in copyrights(text, reference)))
        else:
            out.append(f"--- {rel}\n{text}")
    for rel, note in notes or []:
        out.append(f"--- {rel}: a notice in the comments of its source\n{note}")
    return "\n".join(out) + "\n"


def crate_texts(c: dict, cache: Path | None) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    """The licence files of a crate and the notices in the comments of its source (source_notices; a crate of git:
    git_licence_files, not read at all when HAND holds its licence and its source is not read for notices)."""
    key = (c["name"], c["version"])
    if c.get("git"):
        if (*key, "") in HAND and not wants_source(*key):
            return [], []
        notes: list[tuple[str, str]] = []
        return git_licence_files(c, notes), notes
    data = fetch(c["name"], c["version"], c["sha256"], cache)
    return licence_files(data, *key), source_notices(data, *key)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("site", nargs="+", type=Path, help="site-packages of a setup stage")
    ap.add_argument("--cache", type=Path, help="folder for the downloaded .crate files")
    a = ap.parse_args(argv)
    packages: dict[str, dict] = {}
    for site in a.site:
        for sbom in sorted(site.glob("*.dist-info/sboms/*.json")):
            dist = sbom.parent.parent.name.removesuffix(".dist-info").rsplit("-", 1)[0]     # name-version.dist-info
            crates = cargo_crates(sbom)
            if crates:
                p = packages.setdefault(crate_file(dist), {"dist": dist, "crates": {}})
                for c in crates:
                    p["crates"].setdefault((c["name"], c["version"]), c)
    files: dict[tuple[str, str], list[tuple[str, str]]] = {}
    notes: dict[tuple[str, str], list[tuple[str, str]]] = {}
    for p in packages.values():
        for key, c in p["crates"].items():
            if key not in files:
                files[key], notes[key] = crate_texts(c, a.cache)
    # the Apache text: the one most crates hold (crates in the order of their names)
    apache = pick_apache([t for key in sorted(files) for _, t in files[key]])
    if apache is None:
        raise SystemExit("no plain copy of the Apache License 2.0 among the crates")
    reference = words(apache)
    out = ROOT / LICENCES / "rust"
    out.mkdir(parents=True, exist_ok=True)
    for file, p in sorted(packages.items()):
        parts = [f"The Rust crates built into {p['dist']} (from its SBOM, *.dist-info/sboms), with the licence files each "
                 "crate brings, from static.crates.io (a crate of git: from its repository), and the notices of code of "
                 "others in the comments of its source. The full text of the Apache License 2.0 is in Apache-2.0.txt "
                 "of this folder. Written by installer/crate_licences.py.\n"]
        parts += [entry(p["crates"][key], files[key], reference, notes[key]) for key in sorted(p["crates"])]
        (out / file).write_text("\n".join(parts), encoding="utf-8", newline="\n")
        print(f"{file}: {len(p['crates'])} crates")
    (out / "Apache-2.0.txt").write_text(apache + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
