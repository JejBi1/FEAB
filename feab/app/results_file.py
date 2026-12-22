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
import shutil
import time
import zipfile
import zlib
from pathlib import Path

import numpy as np

from feab import __version__
from feab.app.session import CAD_FORMATS, MESH_FORMATS, CommandError, Session, _hash, command
from feab.model import SchemaError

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
    out = Path(path).resolve() if path else default_path(self, PACK_SUFFIX)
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
            name, i = f"geometry/{f.name}", 1
            while name in files:                                   # two files of one name from different folders
                name, i = f"geometry/{f.stem}_{i}{f.suffix}", i + 1
            used[f], files[name] = name, f
        g.path = used[f]
    stem = project_stem(self.path if self.path else out)
    out.parent.mkdir(parents=True, exist_ok=True)
    part = out.with_name(out.name + ".part")
    try:
        with zipfile.ZipFile(part, "w", zipfile.ZIP_DEFLATED, allowZip64=True) as z:
            z.writestr(f"{stem}.feab.json", p.to_json())
            for name, f in files.items():
                z.write(f, name)
        part.replace(out)
    finally:
        part.unlink(missing_ok=True)
    return {"path": str(out), "project": f"{stem}.feab.json", "files": list(files),
            "size_mb": round(out.stat().st_size / 2 ** 20, 2)}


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
        z = zipfile.ZipFile(zp)
    except zipfile.BadZipFile:
        raise CommandError(f"{zp} is not a ZIP") from None
    with z:
        tops = [n for n in z.namelist() if "/" not in n and n.endswith(".feab.json")]
        if len(tops) != 1:
            raise CommandError(f"{zp}: a project ZIP has one .feab.json at the top (found {len(tops)})")
        if folder is None:
            first, i = dest, 2
            while _other_files(z, dest):
                dest, i = first.with_name(f"{first.name}_{i}"), i + 1
        elif _other_files(z, dest):
            raise CommandError(f"{zp}: {dest} holds other versions of its files ({', '.join(_other_files(z, dest)[:3])}); "
                               "give another folder")
        for n in z.namelist():
            t = (dest / n).resolve()
            if t != dest and dest not in t.parents:
                raise CommandError(f"{zp}: the entry {n!r} lies outside the folder")
        dest.mkdir(parents=True, exist_ok=True)
        z.extractall(dest)
    return dest / tops[0]


def stored_analyses(path: Path) -> set[str] | None:
    """The analyses in a results file: an empty set without the file, None when it cannot be read."""
    if not path.is_file():
        return set()
    try:
        with zipfile.ZipFile(path) as z:
            return set(_manifest(z, path)["results"])
    except (zipfile.BadZipFile, OSError, ValueError, CommandError):
        return None


@command
def save_results(self: Session, path: str = "") -> dict:
    """Write the up-to-date results of the project and their meshes into one results file (a ZIP, default
    `<project>.feabres` beside the project file), to solve on another computer and open the results at home without
    solving again (command load_results). Analyses that are not up to date are left out and listed in `skipped`.
    Returns the path, the analyses, the meshes and the size in MB."""
    out = Path(path).resolve() if path else default_path(self)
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
        part.replace(out)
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


def _keys(self: Session, analyses: list, budget: float | None) -> dict:
    """{analysis: result key with the memory budget `budget`; None when it cannot be made here (a missing STEP file, a
    reference to a removed selection, a circle of links): such an analysis is stale, the others still load}."""
    saved, self.memory_budget_gb = self.memory_budget_gb, budget
    memo: dict = {}                                     # one pass: the keys of shared sources and meshes are made once
    try:
        out = {}
        for a in analyses:
            try:
                out[a.name] = self._result_key(a, memo=memo)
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
        man = json.loads(z.read("manifest.json"))
    except KeyError:
        raise CommandError(f"load_results: {src} has no manifest.json (not a results file)") from None
    ok = (isinstance(man, dict) and isinstance(man.get("meshes"), dict) and isinstance(man.get("results"), dict)
          and all(isinstance(m, dict) and isinstance(m.get("key"), str) and isinstance(m.get("file"), str)
                  for m in man["meshes"].values())
          and all(isinstance(r, dict) and all(isinstance(r.get(k), str) for k in ("key", "type", "file"))
                  for r in man["results"].values()))
    if not ok:
        raise CommandError(f"load_results: {src}: the manifest is not that of a results file")
    return man


def _same_mesh(a, b) -> bool:
    return a is b or (a is not None and len(a.nodes) == len(b.nodes) and np.array_equal(a.nodes, b.nodes)
                      and np.array_equal(a.tets, b.tets) and np.array_equal(a.tris, b.tris))


@command
def load_results(self: Session, path: str = "", other_version: bool = False) -> dict:
    """Read a results file (save_results; default `<project>.feabres` beside the project file) into the session: the
    results whose inputs are those of the open project become up to date without solving, with the meshes they were
    solved on. A file of another FEAB version is refused (other_version=true loads it with a warning). Results of another
    state of the project (changed loads, mesh settings, STEP file ...) are not taken and listed in `stale`, meshes in
    `stale_meshes`. A loaded mesh that differs from the session's mesh of that name replaces it (Gmsh of another
    computer may number a mesh of the same key differently), and results of the session on the old one that the file
    does not hold are dropped (`dropped`). Returns the loaded analyses and meshes, `stale`, `stale_meshes`, `missing`
    (in the file, not in the project), `dropped` and `warnings`."""
    from feab.analyses import TYPES
    from feab.mesh import Mesh
    src = Path(path).resolve() if path else default_path(self)
    if not src.is_file():
        raise CommandError(f"load_results: the file {src} does not exist")
    try:
        z = zipfile.ZipFile(src)
    except (zipfile.BadZipFile, OSError) as e:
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
            ours = (keys if man.get("memory_budget_gb") == self.memory_budget_gb
                    else _keys(self, [names[n] for n in keys], self.memory_budget_gb))
            stale, take = [], []
            for name, r in man["results"].items():
                if name not in keys:
                    continue
                a = names[name]
                mesh = r.get("mesh")
                if (keys[name] is None or r["key"] != keys[name] or r["type"] != a.type or a.type not in TYPES
                        or (mesh is not None and (mesh not in fitting or mesh not in man["meshes"]))):
                    stale.append(name)
                else:
                    take.append(name)
            need = sorted({man["results"][n]["mesh"] for n in take if man["results"][n].get("mesh") is not None})
            try:                                                           # reading the arrays of the file
                meshes = {n: Mesh.load(z.extract(man["meshes"][n]["file"], tmp)) for n in need}
                loaded = {n: TYPES[names[n].type].Results.load(z.extract(man["results"][n]["file"], tmp)) for n in take}
            except (zipfile.BadZipFile, KeyError, TypeError, ValueError, OSError) as e:   # a damaged member, another layout
                raise CommandError(f"load_results: {src} is not a readable results file ({type(e).__name__}: {e})") from None
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    replaced = {n: m for n, m in meshes.items() if not _same_mesh(self._meshes.get(n), m)}
    dropped = []
    if replaced:
        self._meshes.update(replaced)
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
