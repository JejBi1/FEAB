"""Solving on another computer: the project with its geometry files in one ZIP (`pack_project`, `<project>.feabpack.zip`),
and the solved meshes and results in one ZIP (`save_results` / `load_results`, `<project>.feabres`), to solve on a school
server or a cluster and look at the results at home without solving again. Commands of the session registered from
this module (`@command` free functions: the first parameter is the session, named `self` like a method).

Contents: `manifest.json` (format, FEAB version, code digest, the key of every mesh and result), `mesh_<n>.npz`
(`Mesh.save`), `result_<n>.npz` (`Results.save` of the analysis type), the same files the compute worker hands over.

Two checks when loading:
- the version: the FEAB version and the digest of the code that makes results (`code_digest`) must be those of the
  program that wrote the file; another version is refused (`other_version=True` loads it anyway, with a warning), because
  the npz layout of meshes and results follows the code;
- the inputs: a result is taken only when its key (mesh with the content of the STEP file, materials, selections, the
  analysis, its sources) is the key of the open project, so a result of another state of the project is never shown as
  up to date. The memory budget of the solver is part of the key but changes only how the factor is planned: the keys
  are compared with the budget of the computer that solved.
"""
from __future__ import annotations

import copy
import functools
import hashlib
import json
import math
import re
import shutil
import time
import zipfile
import zlib
from pathlib import Path

import numpy as np

from feab import __version__
from feab.app.session import CAD_FORMATS, MESH_FORMATS, CommandError, Session, _hash, command
from feab.model import SchemaError
from feab.modules import replace_file

FORMAT = 1
SUFFIX = ".feabres"
PACK_SUFFIX = ".feabpack.zip"
_ROOT = Path(__file__).resolve().parents[2]
# code that does not make meshes or results: changing it keeps the results files valid
_NOT_RESULTS = ("feab/ui/", "feab/mcp/", "feab/report/", "feab/cli.py", "feab/__main__.py", "feab/app/results_file.py")


@functools.cache
def code_digest(root: Path = _ROOT) -> str:
    """SHA-256 (20 hex) of the code that makes meshes and results: the .py and .json files of feab/ and feab_plugins/ without
    the window, MCP, report and command line. Line ends are normalised, so a checkout on Windows (CRLF) and on Linux (LF)
    of the same commit give the same digest."""
    h = hashlib.sha256()
    files = sorted(p for d in ("feab", "feab_plugins") for p in (root / d).rglob("*")
                   if p.suffix in (".py", ".json") and "__pycache__" not in p.parts)
    for p in files:
        rel = p.relative_to(root).as_posix()
        if rel.startswith(_NOT_RESULTS):
            continue
        h.update(rel.encode() + b"\0" + p.read_bytes().replace(b"\r\n", b"\n") + b"\0")
    return h.hexdigest()[:20]


def project_stem(path: Path) -> str:
    name = path.name
    for end in (".feab.json", PACK_SUFFIX):
        if name.endswith(end):
            return name[: -len(end)]
    return path.stem


def _entry_safe(name: str) -> str:
    """A file name for an entry of a project ZIP: the characters that Windows does not take in a file name, and that
    `entry_problem` refuses, become '_' (a ':' in a name of a Linux file); dots and blanks at the end go (Windows drops
    them)."""
    safe = re.sub(r'[<>:"|?*\\\x00-\x1f]', "_", name)
    return safe.rstrip(". ") or ("_" if safe else "")


def default_path(self: Session, suffix: str = SUFFIX) -> Path:
    if self.path is None:
        raise CommandError("the project has no file yet; give a path (or save the project first)")
    return self.path.with_name(project_stem(self.path) + suffix)


@command
def pack_project(self: Session, path: str = "") -> dict:
    """Pack the project with its geometry files (STEP or mesh files of the project and of the named meshes) into one ZIP
    to solve on another computer (default `<project>.feabpack.zip` beside the project file): the project file at the top,
    the files in `geometry/`, the paths in the packed project relative. The project here is not changed. On the other
    computer `python -m feab run <zip> --save-results` unpacks it and solves; the results file it writes
    (`<project>.feabres`) goes beside the project here (command load_results)."""
    if self.path is None and not path:
        raise CommandError("pack_project: save the project first (or give a path)")
    out = self.output_path(path or default_path(self, PACK_SUFFIX), (".zip",), "pack_project")   # also the default name
    p = copy.deepcopy(self.project)
    files: dict[str, Path] = {}                                   # name in the ZIP -> the file here
    used: dict[Path, str] = {}
    for g in [p.geometry, *(p.mesh_settings(n).geometry for n in p.mesh_names())]:   # a mesh may have its own geometry
        if g is None or g.kind not in ("step", "mesh"):
            continue
        f = Path(g.path)
        f = (f if f.is_absolute() else self.base / f).resolve()
        if not f.is_file():
            raise CommandError(f"pack_project: the geometry file {f} does not exist")
        if f.suffix.lower() not in (CAD_FORMATS if g.kind == "step" else MESH_FORMATS):      # a project from elsewhere
            raise CommandError(f"pack_project: {f} is no geometry file, it is not packed")
        if f not in used:
            base, suffix = _entry_safe(f.stem), _entry_safe(f.suffix)
            name, i = f"geometry/{base}{suffix}", 1
            while _fold(name) in {_fold(x) for x in files}:        # two files of one name (or case) from different folders
                name, i = f"geometry/{base}_{i}{suffix}", i + 1
            used[f], files[name] = name, f
        g.path = used[f]
    stem = _entry_safe(project_stem(self.path if self.path else out))
    out.parent.mkdir(parents=True, exist_ok=True)
    part = out.with_name(out.name + ".part")
    try:
        with zipfile.ZipFile(part, "w", zipfile.ZIP_DEFLATED, allowZip64=True) as z:
            z.writestr(f"{stem}.feab.json", p.to_json())
            for name, f in files.items():
                z.write(f, name)
        replace_file(part, out)
    finally:
        part.unlink(missing_ok=True)
    return {"path": str(out), "project": f"{stem}.feab.json", "files": list(files),
            "size_mb": round(out.stat().st_size / 2 ** 20, 2)}


MAX_ENTRIES = 10_000          # a project ZIP holds the project file and its geometry files
MAX_RATIO = 100               # unpacked / packed size above which a file of over BIG bytes unpacked is no file of FEAB
BIG = 256 * 2 ** 20
MAX_MANIFEST = 16 * 2 ** 20   # bytes of the manifest of a results file
MAX_ARRAYS = 50_000           # arrays in the .npz members of one load (one per probe, bolt, curve, 11 per frame case)
MAX_DIRECTORY = 32 * 2 ** 20  # bytes of the central directory of a ZIP that FEAB reads (names of up to 1 kB each)
MAX_HEADER = 1024             # bytes of the header of one array (FEAB writes about 128)
MAX_DIMS = 32                 # dimensions of one array
# the errors a crafted ZIP or .npz can raise while it is read: refused as CommandError (MeshError is a RuntimeError)
READ_ERRORS = (zipfile.BadZipFile, KeyError, TypeError, ValueError, OSError, RecursionError, NotImplementedError,
               RuntimeError, EOFError)


def _plain(info: zipfile.ZipInfo) -> bool:
    """Whether a ZIP member is stored or deflated and not encrypted. zipfile unpacks bzip2 and LZMA members in whole
    chunks before it cuts them to the size they declare (a few kB of bzip2 become GB in memory); FEAB writes neither."""
    return info.compress_type in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED) and not info.flag_bits & 0x61


def _check_plain(z: zipfile.ZipFile, src: Path, what: str) -> None:
    """CommandError for the first member of `z` that is not `_plain`."""
    bad = next((i for i in z.infolist() if not _plain(i)), None)
    if bad is not None:
        raise CommandError(f"{what}: {src}: the entry {bad.filename!r} is packed with method {bad.compress_type} or "
                           "encrypted; FEAB reads ZIP files that are stored or deflated (as FEAB writes them)")


def _bomb(size: int, packed: int) -> bool:
    """Whether `size` unpacked bytes from `packed` bytes are a file made to fill the disk or the memory: more than BIG at
    over MAX_RATIO (meshes and results pack a few times; a run of zeros packs a thousand times)."""
    return size > BIG and size > MAX_RATIO * max(packed, 1)


def _open_zip(path: Path, max_entries: int, what: str) -> zipfile.ZipFile:
    """zipfile.ZipFile(path) once its central directory is known to be small: zipfile turns the whole directory into
    objects of about 450 bytes for entries of 46 bytes before anything can count them (a directory that repeats one
    entry millions of times packs a thousand times). ValueError for more than MAX_DIRECTORY bytes of directory or more
    than `max_entries` entries in it (`what`: the word for them in the message)."""
    with open(path, "rb") as fh:
        try:
            end = zipfile._EndRecData(fh)               # what zipfile reads first: the end record (also of ZIP64)
        except OSError:                                 # a seek before the start: no ZIP
            end = None
        if end is None:
            raise zipfile.BadZipFile("File is not a zip file")
        size = end[zipfile._ECD_SIZE]
        if size > MAX_DIRECTORY:
            raise ValueError(f"a directory of {size / 2 ** 20:.0f} MB")
        start, extra = end[zipfile._ECD_LOCATION] - size, 0     # where zipfile reads the directory
        if end[zipfile._ECD_SIGNATURE] == zipfile.stringEndArchive64:   # ZIP64: the location is that of the ZIP64
            extra = zipfile.sizeEndCentDir64 + zipfile.sizeEndCentDir64Locator   # record or of the end record behind
            start -= extra                              # it (by the version of zipfile): both counted
        fh.seek(max(start, 0))
        n = fh.read(size + extra).count(zipfile.stringCentralDir)
    if n > max_entries:
        raise ValueError(f"{n} {what}")
    return zipfile.ZipFile(path)


def _free(folder: Path) -> int:
    """Free bytes on the disk of `folder`, or of the nearest folder above it that exists."""
    p = folder
    while not p.exists() and p.parent != p:
        p = p.parent
    return shutil.disk_usage(p).free


def entry_problem(name: str) -> str:
    """Why an entry name of a ZIP is not a plain relative path inside the folder it is unpacked into ('' = it is one): an
    absolute path, a drive, a network (UNC) path, a parent step, a backslash (a folder separator on Windows), a character
    that Windows does not take in a file name (zipfile writes it as '_', so the name would stand for another file than
    the one checked) or a part that ends in a dot or a blank (Windows drops them)."""
    if not name or name.startswith("/") or "\\" in name or ":" in name or "\0" in name:
        return "an absolute path, a drive, a network path or a backslash"
    if re.search(r'[<>"|?*\x00-\x1f]', name):
        return "a character that Windows does not take in a file name"
    parts = name.rstrip("/").split("/")
    if any(part in ("", ".", "..") for part in parts):
        return "a parent step or an empty part"
    if any(part.endswith((".", " ")) for part in parts):
        return "a part that ends in a dot or a blank"
    return ""


def _fold(name: str) -> str:
    """A name as a file system that ignores the case compares it."""
    import unicodedata
    return unicodedata.normalize("NFC", name).casefold()


def _other_files(z: zipfile.ZipFile, dest: Path) -> list[str]:
    """The entries of a ZIP that exist in the folder `dest` with another content."""
    out = []
    for e in z.infolist():
        t = dest / e.filename
        if e.is_dir() or not t.exists():
            continue
        if not t.is_file() or t.stat().st_size != e.file_size or zlib.crc32(t.read_bytes()) != e.CRC:
            out.append(e.filename)
    return out


def unpack_project(zip_path: str | Path, folder: str | Path | None = None) -> Path:
    """Unpack a project ZIP (`pack_project`) into `folder` (default: beside the ZIP, named after it) and return the path of
    its project file. An entry that would land outside the folder (an absolute path, a parent step) is refused. Files there
    are never written over with others: the default folder gets a number (`name_2`) when it holds another version of a
    file of the ZIP, a given `folder` is refused."""
    zp = Path(zip_path).resolve()
    dest = Path(folder).resolve() if folder else zp.with_name(project_stem(zp))
    try:
        z = _open_zip(zp, MAX_ENTRIES, "entries")
    except READ_ERRORS as e:                            # an entry name that is not UTF-8, too many entries, version 6.4
        raise CommandError(f"{zp} is not a project ZIP ({type(e).__name__}: {e})") from None
    with z:
        names = z.namelist()
        if len(names) > MAX_ENTRIES:
            raise CommandError(f"{zp}: {len(names)} entries; a project ZIP has at most {MAX_ENTRIES}")
        _check_plain(z, zp, "unpack")
        for n in names:                                 # before any file of the folder is looked at
            why = entry_problem(n)
            if why:
                raise CommandError(f"{zp}: the entry {n!r} lies outside the folder ({why})")
        if len({_fold(n.rstrip("/")) for n in names}) != len({n.rstrip("/") for n in names}):
            raise CommandError(f"{zp}: two entries differ only in the case of their letters (one would replace the other)")
        tops = [n for n in names if "/" not in n and n.endswith(".feab.json")]
        if len(tops) != 1:
            raise CommandError(f"{zp}: a project ZIP has one .feab.json at the top (found {len(tops)})")
        if folder is None:
            first, i = dest, 2
            while _other_files(z, dest):
                if i > 999:
                    raise CommandError(f"{zp}: {first}, {first.name}_2 ... {first.name}_999 all hold other versions of "
                                       "its files; give a folder")
                dest, i = first.with_name(f"{first.name}_{i}"), i + 1
        elif _other_files(z, dest):
            raise CommandError(f"{zp}: {dest} holds other versions of its files ({', '.join(_other_files(z, dest)[:3])}); "
                               "give another folder")
        for n in z.namelist():
            t = (dest / n).resolve()
            if t != dest and dest not in t.parents:
                raise CommandError(f"{zp}: the entry {n!r} lies outside the folder")
        size, packed = sum(e.file_size for e in z.infolist()), sum(e.compress_size for e in z.infolist())
        if _bomb(size, packed):
            raise CommandError(f"{zp} unpacks to {size / 2 ** 30:.1f} GB from {packed / 2 ** 20:.1f} MB: not a project ZIP")
        free = _free(dest)
        if size > 0.9 * free:                           # a tenth of the free space stays free
            raise CommandError(f"{zp}: unpacked it needs {size / 2 ** 30:.1f} GB, {free / 2 ** 30:.1f} GB are free in {dest}")
        dest.mkdir(parents=True, exist_ok=True)
        try:
            z.extractall(dest)
        except READ_ERRORS as e:
            raise CommandError(f"{zp}: a damaged ZIP ({type(e).__name__}: {e})") from None
    return dest / tops[0]


def stored_analyses(path: Path) -> set[str] | None:
    """The analyses in a results file: an empty set without the file, None when it cannot be read."""
    if not path.is_file():
        return set()
    try:
        with _open_zip(path, MAX_ENTRIES, "entries") as z:
            return set(_manifest(z, path)["results"])
    except (CommandError, *READ_ERRORS):
        return None


@command
def save_results(self: Session, path: str = "") -> dict:
    """Write the up-to-date results of the project and their meshes into one results file (a ZIP, default
    `<project>.feabres` beside the project file), to solve on another computer and open the results at home without
    solving again (command load_results). Analyses that are not up to date are left out and listed in `skipped`.
    Returns the path, the analyses, the meshes and the size in MB."""
    out = self.output_path(path or default_path(self), (SUFFIX,), "save_results")       # also the default name
    memo: dict = {}
    results, meshes, skipped = {}, {}, []
    for a in self.project.analyses:
        if self._state(a.name, memo) != "up_to_date":
            skipped.append(a.name)
            continue
        results[a.name] = {"type": a.type, "key": self._results[a.name][0], "file": f"result_{_hash(a.name)[:12]}.npz"}
        if not self.solves_project(a):
            results[a.name]["mesh"] = a.mesh
            m = self._meshes.get(a.mesh)
            if m is None or m.key != self._mesh_key(a.mesh):     # cannot happen for an up-to-date result; checked anyway
                raise CommandError(f"save_results: the mesh {a.mesh!r} of analysis {a.name!r} is not in the session")
            meshes[a.mesh] = {"key": m.key, "file": f"mesh_{_hash(a.mesh)[:12]}.npz"}
    if not results:
        raise CommandError("save_results: no analysis is up to date (solve first)" +
                           (f"; not up to date: {', '.join(skipped)}" if skipped else ""))
    manifest = {"format": FORMAT, "feab_version": __version__, "code_digest": code_digest(),
                "memory_budget_gb": self.memory_budget_gb, "project": self.path.name if self.path else None,
                "written": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "meshes": meshes, "results": results}
    out.parent.mkdir(parents=True, exist_ok=True)
    part = out.with_name(out.name + ".part")                     # a cut-off write never leaves a valid-looking file
    items = [(m["file"], self._meshes[n]) for n, m in meshes.items()]
    items += [(r["file"], self._results[n][1]) for n, r in results.items()]
    try:
        with zipfile.ZipFile(part, "w", zipfile.ZIP_DEFLATED, compresslevel=1, allowZip64=True) as z:
            z.writestr("manifest.json", json.dumps(manifest, indent=1))
            for name, obj in items:                  # straight into the ZIP: no copy on disk (np.savez takes a stream)
                with z.open(name, "w", force_zip64=True) as fh:
                    obj.save(fh)
        replace_file(part, out)
    finally:
        part.unlink(missing_ok=True)
    return {"path": str(out), "analyses": list(results), "meshes": list(meshes), "skipped": skipped,
            "size_mb": round(out.stat().st_size / 2 ** 20, 2)}


def _check_version(man: dict, other_version: bool) -> list[str]:
    if man.get("format") != FORMAT:
        raise CommandError(f"load_results: results file format {man.get('format')!r}, this FEAB reads format {FORMAT}")
    theirs = (man.get("feab_version"), man.get("code_digest"))
    ours = (__version__, code_digest())
    if theirs == ours:
        return []
    msg = (f"the results file was written by FEAB {theirs[0]} (code {theirs[1]}), this is FEAB {ours[0]} (code {ours[1]}); "
           "install the same version on both computers (the package ZIP of the same commit) and solve again")
    if not other_version:
        raise CommandError(f"load_results: {msg}, or load it anyway with other_version=true")
    return [f"loaded although {msg}"]


_UNUSABLE = (OSError, SchemaError, CommandError)       # a missing STEP file, a broken reference, a circle of links


def _keys(self: Session, analyses: list, budget: float | None, whole: bool = False) -> dict:
    """{analysis: result key with the memory budget `budget`; None when it cannot be made here (a missing STEP file, a
    reference to a removed selection, a circle of links): such an analysis is stale, the others still load}. `whole`: the key
    of the files written when the selections and materials that nothing uses were still in it."""
    saved, self.memory_budget_gb = self.memory_budget_gb, budget
    memo: dict = {}                                     # one pass: the keys of shared sources and meshes are made once
    try:
        out = {}
        for a in analyses:
            try:
                out[a.name] = self._result_key(a, memo=memo, whole=whole)
            except _UNUSABLE:
                out[a.name] = None
        return out
    finally:
        self.memory_budget_gb = saved


def _fitting_meshes(self: Session, meshes: dict) -> set[str]:
    """The meshes of a results file whose key is that of the mesh of the same name in the open project."""
    out = set()
    for name, m in meshes.items():
        try:
            if name in self.project.mesh_names() and m["key"] == self._mesh_key(name):
                out.add(name)
        except _UNUSABLE:
            pass
    return out


def _manifest(z: zipfile.ZipFile, src: Path) -> dict:
    """The manifest of a results file, its layout checked (so that reading it later raises nothing but CommandError)."""
    try:
        info = z.getinfo("manifest.json")
    except KeyError:
        raise CommandError(f"load_results: {src} has no manifest.json (not a results file)") from None
    if len(z.infolist()) > MAX_ENTRIES:
        raise CommandError(f"load_results: {src}: {len(z.infolist())} entries is not a results file")
    _check_plain(z, src, "load_results")                # every member: the manifest is read before any of them
    if info.file_size > MAX_MANIFEST:
        raise CommandError(f"load_results: {src}: a manifest of {info.file_size / 2 ** 20:.0f} MB is not that of a results file")
    try:
        with z.open(info) as fh:                        # never read(-1): it unpacks up to 1 GB whatever the size declared
            data = fh.read(MAX_MANIFEST + 1)
        if len(data) > MAX_MANIFEST:
            raise ValueError("longer than declared")
        man = json.loads(data)
    except READ_ERRORS as e:
        raise CommandError(f"load_results: {src}: the manifest cannot be read ({type(e).__name__})") from None
    budget = man.get("memory_budget_gb") if isinstance(man, dict) else None
    ok = (isinstance(man, dict) and isinstance(man.get("meshes"), dict) and isinstance(man.get("results"), dict)
          and all(isinstance(m, dict) and isinstance(m.get("key"), str) and isinstance(m.get("file"), str)
                  for m in man["meshes"].values())
          and all(isinstance(r, dict) and all(isinstance(r.get(k), str) for k in ("key", "type", "file"))
                  and (r.get("mesh") is None or isinstance(r.get("mesh"), str)) for r in man["results"].values())
          and (budget is None or type(budget) is int or (type(budget) is float and math.isfinite(budget))))
    if not ok:
        raise CommandError(f"load_results: {src}: the manifest is not that of a results file")
    return man


def _same_mesh(a, b) -> bool:
    return a is b or (a is not None and len(a.nodes) == len(b.nodes) and np.array_equal(a.nodes, b.nodes)
                      and np.array_equal(a.tets, b.tets) and np.array_equal(a.tris, b.tris))


def _check_members(z: zipfile.ZipFile, src: Path, members: list, tmp: Path) -> None:
    """CommandError when the members to load would not fit on the disk of the work folder, or unpack to more than BIG at
    over MAX_RATIO times their packed size (a file made to fill the disk, not results)."""
    try:
        infos = [z.getinfo(m) for m in members]
    except (KeyError, TypeError) as e:
        raise CommandError(f"load_results: {src} is not a readable results file ({type(e).__name__}: {e})") from None
    size, packed = sum(i.file_size for i in infos), sum(i.compress_size for i in infos)
    free = shutil.disk_usage(tmp).free
    if size > 0.9 * free:
        raise CommandError(f"load_results: {src} unpacks to {size / 2 ** 30:.1f} GB, {free / 2 ** 30:.1f} GB are free in {tmp}")
    if _bomb(size, packed):
        raise CommandError(f"load_results: {src} unpacks to {size / 2 ** 30:.1f} GB from {packed / 2 ** 20:.1f} MB: "
                           "not a results file of FEAB")


def _extract(z: zipfile.ZipFile, member: str, tmp: Path, src: Path, budget: list) -> Path:
    """Unpack the .npz `member` into `tmp`, under a name of its own (zipfile.extract would write 'r.npz', './r.npz' and,
    on Windows, 'R.npz' to one file: a later member would replace one already checked); CommandError when its arrays
    would take more memory than it can hold (`_check_npz`). `budget` = [bytes of arrays as loaded, packed bytes, members,
    arrays] of all members of one load, summed here; at most MAX_ARRAYS arrays in all."""
    out = tmp / f"member_{budget[2]}.npz"
    budget[2] += 1
    with z.open(member) as fin, open(out, "xb") as fout:  # as long as the member declares (stored or deflated)
        shutil.copyfileobj(fin, fout, 2 ** 20)
    packed = z.getinfo(member).compress_size
    budget[0] += _check_npz(out, src, packed, MAX_ARRAYS - budget[3])
    budget[1] += packed
    with zipfile.ZipFile(out) as inner:                 # small now: _check_npz counted its directory
        budget[3] += len(inner.infolist())
    return out


def _npy_header(fh, name: str) -> tuple:
    """(shape, dtype, bytes before the data) of a .npy member of format 1.0, its header read here: numpy reads up to
    10 000 characters and, when they do not parse, runs them through a slow filter for Python 2 (an .npz of many such
    arrays would take hours). At most MAX_HEADER bytes, a dict of the three keys, a shape of at most MAX_DIMS whole
    numbers of 0 or more, a dtype named by a string."""
    import ast
    lead = fh.read(10)
    if len(lead) != 10 or lead[:8] != b"\x93NUMPY\x01\x00":
        raise ValueError(f"the array {name} is not one of FEAB (format)")
    size = int.from_bytes(lead[8:], "little")
    text = fh.read(size) if size <= MAX_HEADER else b""
    if len(text) != size:
        raise ValueError(f"the array {name} is not one of FEAB (header)")
    d = ast.literal_eval(text.decode("latin1"))
    shape = d.get("shape") if isinstance(d, dict) else None
    if not (isinstance(d, dict) and d.keys() == {"descr", "fortran_order", "shape"} and isinstance(d["descr"], str)
            and type(d["fortran_order"]) is bool and type(shape) is tuple and len(shape) <= MAX_DIMS
            and all(type(x) is int and x >= 0 for x in shape)):
        raise ValueError(f"the array {name} is not one of FEAB")
    return shape, np.dtype(d["descr"]), 10 + size


def _check_npz(path: Path, src: Path, packed: int, arrays: int | None = None) -> int:
    """CommandError when the .npz file `path` (`packed` bytes in the results file) is not a ZIP of plain arrays as numpy
    writes them: np.load would read it otherwise (a file that begins as one .npy array), a member is not stored or
    deflated (`_plain`), there are more than `arrays` (default MAX_ARRAYS), an array is of Python objects, has a header of another version
    than 1.0 (2.0 declares up to 4 GB of header, which numpy reads before it checks it) or a negative dimension, or a
    member holds other than exactly its header and its data (numpy takes the memory of the declared shape before it
    reads), an array of another kind than FEAB writes (numbers, booleans; text only as one string, the JSON of the meta;
    no item of zero bytes, no other byte order), a header that `_npy_header` does not take; and more than BIG bytes of
    arrays at over MAX_RATIO times `packed` (a packed .npz in the packed file). The arrays count as loaded: 8 bytes for
    each number of fewer (the loaders make int64 / float64 of them), 24 bytes for each character of text (the Python
    objects of its JSON), 128 bytes for each array. Returns that count."""
    total = 0
    try:
        with open(path, "rb") as fh:
            if fh.read(4) != b"PK\x03\x04":             # as np.load decides: a ZIP from its first bytes
                raise ValueError("not a ZIP of arrays")
        with _open_zip(path, MAX_ARRAYS if arrays is None else arrays, "arrays") as z:
            infos = z.infolist()
            _check_plain(z, src, "load_results")
            for i in infos:
                with z.open(i) as fh:
                    shape, dtype, head = _npy_header(fh, i.filename)
                text = dtype.kind == "U"
                if (dtype.hasobject or dtype.kind not in "biufcU" or dtype.itemsize == 0 or dtype.byteorder not in "<|="
                        or dtype.fields is not None or dtype.subdtype is not None or (text and shape != ())):
                    raise ValueError(f"the array {i.filename} is not one of FEAB")
                count = int(np.prod(shape, dtype=object))
                if head + count * dtype.itemsize != i.file_size:
                    raise ValueError(f"the array {i.filename} is not one of FEAB (size)")
                each = dtype.itemsize // 4 * 24 if text else dtype.itemsize if dtype.kind == "c" else max(dtype.itemsize, 8)
                total += count * each + 128
    except CommandError:
        raise
    except Exception as e:  # numpy's header parser raises more than ValueError (tokenize, MemoryError)
        raise CommandError(f"load_results: {src} is not a readable results file ({type(e).__name__}: {e})") from None
    if _bomb(total, packed):
        raise CommandError(f"load_results: {src} holds {total / 2 ** 30:.1f} GB of arrays in {packed / 2 ** 20:.1f} MB: "
                           "not a results file of FEAB")
    return total


@command
def load_results(self: Session, path: str = "", other_version: bool = False) -> dict:
    """Read a results file (save_results; default `<project>.feabres` beside the project file, a relative path counts from
    that folder) into the session: the
    results whose inputs are those of the open project become up to date without solving, with the meshes they were
    solved on. A file of another FEAB version is refused (other_version=true loads it with a warning). Results of another
    state of the project (changed loads, mesh settings, STEP file ...) are not taken and listed in `stale`, meshes in
    `stale_meshes`. A loaded mesh that differs from the session's mesh of that name replaces it (Gmsh of another
    computer may number a mesh of the same key differently), and results of the session on the old one that the file
    does not hold are dropped (`dropped`). Returns the loaded analyses and meshes, `stale`, `stale_meshes`, `missing`
    (in the file, not in the project), `dropped` and `warnings`."""
    from feab.analyses import TYPES
    from feab.mesh import Mesh
    src = (self.base / path).resolve() if path else default_path(self)     # relative: from the folder of the project file
    if not src.is_file():
        raise CommandError(f"load_results: the file {src} does not exist")
    try:
        z = _open_zip(src, MAX_ENTRIES, "entries")
    except READ_ERRORS as e:                            # an entry name that is not UTF-8, a big directory, version 6.4
        raise CommandError(f"load_results: {src} is not a readable results file ({type(e).__name__}: {e})") from None
    tmp = self.workdir / "results_in"
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    try:
        with z:
            man = _manifest(z, src)
            warnings = _check_version(man, other_version)
            names = {a.name: a for a in self.project.analyses}             # what the open project decides
            missing = [n for n in man["results"] if n not in names]
            fitting = _fitting_meshes(self, man["meshes"])
            keys = _keys(self, [names[n] for n in man["results"] if n in names], man.get("memory_budget_gb"))
            old = _keys(self, [names[n] for n in keys], man.get("memory_budget_gb"), whole=True)
            ours = (keys if man.get("memory_budget_gb") == self.memory_budget_gb
                    else _keys(self, [names[n] for n in keys], self.memory_budget_gb))
            stale, take = [], []
            for name, r in man["results"].items():
                if name not in keys:
                    continue
                a = names[name]
                mesh = r.get("mesh")
                if (keys[name] is None or r["key"] not in (keys[name], old[name]) or r["type"] != a.type or a.type not in TYPES
                        or (mesh is not None and (mesh not in fitting or mesh not in man["meshes"]))):
                    stale.append(name)
                else:
                    take.append(name)
            need = sorted({man["results"][n]["mesh"] for n in take if man["results"][n].get("mesh") is not None})
            _check_members(z, src, [man["meshes"][n]["file"] for n in need] + [man["results"][n]["file"] for n in take], tmp)
            try:                                                           # reading the arrays of the file
                budget = [0, 0, 0, 0]                                      # all members checked before any is loaded
                mesh_files = {n: _extract(z, man["meshes"][n]["file"], tmp, src, budget) for n in need}
                result_files = {n: _extract(z, man["results"][n]["file"], tmp, src, budget) for n in take}
                if _bomb(budget[0], budget[1]):                            # one budget for the whole file
                    raise CommandError(f"load_results: {src} holds {budget[0] / 2 ** 30:.1f} GB of arrays in "
                                       f"{budget[1] / 2 ** 20:.1f} MB: not a results file of FEAB")
                meshes = {n: Mesh.load(f) for n, f in mesh_files.items()}
                loaded = {n: TYPES[names[n].type].Results.load(f) for n, f in result_files.items()}
            except CommandError:
                raise
            except Exception as e:  # a damaged member, another layout: whatever numpy or a loader raises
                raise CommandError(f"load_results: {src} is not a readable results file ({type(e).__name__}: {e})") from None
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    replaced = {n: m for n, m in meshes.items() if not _same_mesh(self._meshes.get(n), m)}
    dropped = []
    if replaced:
        self._meshes.update(replaced)
        self._loaded.update({m.key: m for m in replaced.values()})
        self._transfers.clear()
        self._dm_cache = None
        for a in self.project.analyses:          # results of the session on a replaced mesh would read its new numbering
            if a.name in self._results and a.name not in loaded and a.mesh in replaced and not self.solves_project(a):
                del self._results[a.name]
                dropped.append(a.name)
    for name, res in loaded.items():                     # under the key of this session (its memory budget)
        self._results[name] = (ours[name], res)
        self._failed.pop(name, None)
    return {"path": str(src), "analyses": list(loaded), "meshes": list(replaced), "stale": stale,
            "stale_meshes": sorted(set(man["meshes"]) - fitting), "missing": missing, "dropped": dropped,
            "warnings": warnings, "written": man.get("written"), "feab_version": man.get("feab_version")}
