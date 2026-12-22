"""Commands that edit the model: new project, remove, update, rename, duplicate, library material. Registered from this module
(`@command` free functions: the first parameter is the session, named `self` like a method; see also `checks.py`, `runctl.py`).

A removal or a rename has to find every place that names the object (a selection in a feature or in a face refinement, a material in
an assignment or a frame section, an analysis in a link, a load case in a feature or in the setting `sequence`): the
`_*_refs` functions collect them as `_Ref`s (how it reads, how to rewrite it, how to drop it) and `_use_refs` refuses the removal
or, with `force`, drops them. The fields that name something are listed in `feab.model.refs`."""
from __future__ import annotations

import copy
import dataclasses
import json
from typing import Any, Callable

from feab.app.session import CommandError, Session, command
from feab.model import DEFAULT_MESH, Analysis, Project, SchemaError, dump, field_role, load_feature
from feab.model.schema import InactiveFeature, check_name


# ------------------------------------------------------------------------------------------------ references
@dataclasses.dataclass
class _Ref:
    """Something that refers to a named object: how it reads, how to point it at a new name, how to remove it."""
    text: str
    rename: Callable[[str], None] | None = None          # None = cannot be rewritten
    drop: Callable[[], None] | None = None               # None = cannot be removed together with the object


def _drop_from(items: list, obj: Any) -> None:
    items[:] = [x for x in items if x is not obj]


def _analysis_of(project: Project, cmd: str, name: str) -> Analysis:
    try:
        return project.analysis(name)
    except SchemaError as e:
        raise CommandError(f"{cmd}: {e}") from None


def _feature_list(cmd: str, a: Analysis, domain: str, in_case: str) -> list:
    if domain == "load":
        if not in_case:
            raise CommandError(f"{cmd}: a load is addressed by `in_case` (its load case) and `index`")
        lc = next((c for c in a.cases if c.name == in_case), None)
        if lc is None:
            raise CommandError(f"{cmd}: analysis {a.name!r} has no load case {in_case!r} "
                               f"(cases: {', '.join(c.name for c in a.cases) or 'none'})")
        return lc.loads
    attr = {"support": "supports", "connection": "connections", "probe": "probes"}.get(domain)
    if attr is None:
        raise CommandError(f"{cmd}: unknown domain {domain!r} (support, load, connection, probe)")
    return getattr(a, attr)


def _pick(cmd: str, items: list, index: int | None, named: str, what: str) -> int:
    """Position of a feature in its list: by `index` (negative = from the end) or by the `name` of a connection / probe."""
    if named:
        hits = [i for i, f in enumerate(items) if getattr(f, "name", "") == named]
        if len(hits) != 1:
            raise CommandError(f"{cmd}: {what} {named!r}: {len(hits)} features of that name")
        return hits[0]
    if index is None:
        raise CommandError(f"{cmd}: give the `index` of the {what} (or its name, `named`); the list has {len(items)}")
    if isinstance(index, bool) or not isinstance(index, int) or not -len(items) <= index < len(items):
        raise CommandError(f"{cmd}: index {index!r} is outside the {len(items)} {what}(s)")
    return index % len(items)


def _where(a: Analysis, domain: str, case: str, f) -> str:
    nm = getattr(f, "name", "")
    return f"analysis {a.name!r}: {domain} {f.KIND}{f' {nm!r}' if nm else ''}{f' in case {case!r}' if case else ''}"


def _selection_refs(project: Project, name: str) -> list[_Ref]:
    refs = _inactive_refs(project, name)
    for a in project.analyses:
        for domain, case, lst, f in a.feature_slots():
            for fld in dataclasses.fields(f):
                role, k = field_role(fld.name), fld.name
                v = getattr(f, k)
                if role == "selection" and v == name:
                    refs.append(_Ref(f"{_where(a, domain, case, f)} (field {k})", lambda new, f=f, k=k: setattr(f, k, new),
                                     lambda lst=lst, f=f: _drop_from(lst, f)))
                elif role == "selections" and name in v:
                    refs.append(_Ref(f"{_where(a, domain, case, f)} (field {k})",
                                     lambda new, f=f, k=k: setattr(f, k, [new if x == name else x for x in getattr(f, k)]),
                                     lambda lst=lst, f=f: _drop_from(lst, f)))
                elif k == "edges" and name in [x for pair in v or [] for x in pair]:           # the pairs of a weld
                    refs.append(_Ref(f"{_where(a, domain, case, f)} (field {k})",
                                     lambda new, f=f, k=k: setattr(f, k, [type(p)(new if x == name else x for x in p) for p in getattr(f, k)]),
                                     lambda lst=lst, f=f: _drop_from(lst, f)))
    for mn in project.mesh_names():
        ms = project.mesh_settings(mn)
        for fs in ms.face_sizes:
            if fs.selection == name:
                refs.append(_Ref(f"mesh {mn!r}: face refinement", lambda new, fs=fs: setattr(fs, "selection", new),
                                 lambda ms=ms, fs=fs: _drop_from(ms.face_sizes, fs)))
    return refs


def _material_refs(project: Project, name: str) -> list[_Ref]:
    p = project
    refs = []
    for part, mat in p.assignment.items():
        if mat == name:
            refs.append(_Ref(f"part {part!r} uses it", lambda new, part=part: p.assignment.__setitem__(part, new),
                             lambda part=part: p.assignment.pop(part, None)))
    if p.default_material == name:
        refs.append(_Ref("it is the default material of the parts", lambda new: setattr(p, "default_material", new),
                         lambda: setattr(p, "default_material", "")))
    for part, lay in p.shell_layups.items():
        plies = [ply for ply in lay.plies if ply.material == name]
        if plies:                                      # not removable: the laminate without the ply would be another one
            refs.append(_Ref(f"the layup of the part {part!r}", lambda new, plies=plies: [setattr(ply, "material", new) for ply in plies]))
    for sec in (p.frame.sections if p.frame is not None else []):
        if sec.material == name:
            refs.append(_Ref(f"frame section {sec.name!r}", lambda new, sec=sec: setattr(sec, "material", new)))
    return refs


def _csys_refs(project: Project, name: str) -> list[_Ref]:
    refs = _inactive_refs(project, name)
    for m in project.materials:
        if m.orientation == name:
            refs.append(_Ref(f"material {m.name!r}: orientation", lambda new, m=m: setattr(m, "orientation", new),
                             lambda m=m: setattr(m, "orientation", "")))
    for a in project.analyses:
        for domain, case, lst, f in a.feature_slots():
            for fld in dataclasses.fields(f):
                if field_role(fld.name) == "csys" and getattr(f, fld.name) == name:
                    refs.append(_Ref(f"{_where(a, domain, case, f)} (field {fld.name})",
                                     lambda new, f=f, k=fld.name: setattr(f, k, new), lambda lst=lst, f=f: _drop_from(lst, f)))
    return refs


def _analysis_refs(project: Project, name: str) -> list[_Ref]:
    refs = _inactive_refs(project, name)
    for a in project.analyses:
        if a.name == name:
            continue
        for role, src in a.links.items():
            if src == name:
                refs.append(_Ref(f"analysis {a.name!r}: link {role}", lambda new, a=a, role=role: a.links.__setitem__(role, new),
                                 lambda a=a, role=role: a.links.pop(role, None)))
        for domain, case, lst, f in a.feature_slots():
            if name in f.sources():
                attrs = [fld.name for fld in dataclasses.fields(f)
                         if field_role(fld.name) == "analysis" and getattr(f, fld.name) == name]
                refs.append(_Ref(_where(a, domain, case, f),
                                 (lambda new, f=f, attrs=attrs: [setattr(f, k, new) for k in attrs]) if attrs else None,
                                 lambda lst=lst, f=f: _drop_from(lst, f)))
    return refs


def _case_refs(project: Project, analysis: str, case: str) -> list[_Ref]:
    """Where a load case of an analysis is named: the preload case of its bolts, the load_case / case fields of the features
    of analyses that take their results, the setting base_case, the step sequence of a nonlinear analysis."""
    refs = _inactive_refs(project, case)
    a = project.analysis(analysis)
    for b in project.analyses:
        for domain, c, lst, f in b.feature_slots():
            reads = b is not a and (analysis in b.links.values() or analysis in f.sources())
            for fld in dataclasses.fields(f):
                k = fld.name
                if getattr(f, k) == case and ((k == "preload_case" and b is a) or (k in ("load_case", "case") and reads)):
                    refs.append(_Ref(f"{_where(b, domain, c, f)} (field {k})", lambda new, f=f, k=k: setattr(f, k, new),
                                     lambda lst=lst, f=f: _drop_from(lst, f)))
        if b.settings.get("base_case") == case and (b is a or analysis in b.links.values()):
            refs.append(_Ref(f"analysis {b.name!r}: setting base_case", lambda new, b=b: b.settings.__setitem__("base_case", new),
                             lambda b=b: b.settings.pop("base_case", None)))
    steps = [s.strip() for s in str(a.settings.get("sequence", "") or "").split(",") if s.strip()]
    if any(s.split("*")[0].strip() == case for s in steps):
        def _seq(new: str | None, a=a, steps=steps) -> None:
            out = []
            for s in steps:
                head, star, tail = s.partition("*")
                if head.strip() != case:
                    out.append(s)
                elif new:
                    out.append(new + star + tail)
            a.settings["sequence"] = ", ".join(out)
        refs.append(_Ref(f"analysis {a.name!r}: setting sequence", _seq, lambda: _seq(None)))
    return refs


def _inactive_refs(project: Project, name: str) -> list[_Ref]:
    """The inactive features (of a missing optional module) whose data hold the text `name`: what the field means is not known
    here, so it cannot be rewritten; the feature can be removed."""
    def holds(v) -> bool:
        return v == name or (isinstance(v, dict) and any(map(holds, v.values()))) or (isinstance(v, list) and any(map(holds, v)))
    return [_Ref(f"{_where(a, domain, case, f)} (inactive: its optional module is missing)", None, lambda lst=lst, f=f: _drop_from(lst, f))
            for a in project.analyses for domain, case, lst, f in a.feature_slots() if isinstance(f, InactiveFeature) and holds(f.data)]


def _use_refs(cmd: str, what: str, name: str, refs: list[_Ref], force: bool) -> list[str]:
    """Refuse the removal of an object that other things refer to (listing them); with `force` remove those references
    too (what they are is returned). A reference that cannot be removed (a frame section) refuses even with force."""
    if not refs:
        return []
    texts = [r.text for r in refs]
    if not force:
        raise CommandError(f"{cmd}: the {what} {name!r} is used by: {'; '.join(texts)} "
                           "(force=true removes it together with these references)")
    stuck = [r.text for r in refs if r.drop is None]
    if stuck:
        raise CommandError(f"{cmd}: the {what} {name!r} is used by {'; '.join(stuck)}; change that first")
    for r in refs:
        r.drop()
    return texts


def _require(what: str, name: str, names: list[str], new: str) -> None:
    if name not in names:
        raise CommandError(f"rename: unknown {what} {name!r} ({what}s: {', '.join(names) or 'none'})")
    if new in names:
        raise CommandError(f"rename: the {what} name {new!r} is used")


# ------------------------------------------------------------------------------------------------ commands
@command
def new_project(self: Session) -> dict:
    """Start an empty project (one 10 mm box, the default mesh, no material, selection or analysis). The open project, the
    generated meshes and all results are dropped and the path is cleared (command `save` then needs a path)."""
    self.project = Project()
    self.path = None
    self._forget_artefacts()
    return self.status()


@command
def remove_selection(self: Session, name: str, force: bool = False) -> dict:
    """Remove a face selection. A selection that a feature (support, load, connection, probe) or a face refinement of a
    mesh uses is refused with the list of the users; `force` removes it together with those features and refinements.
    Returns the removed users."""
    s = next((x for x in self.project.selections if x.name == name), None)
    if s is None:
        raise CommandError(f"remove_selection: unknown selection {name!r} "
                           f"(selections: {', '.join(x.name for x in self.project.selections) or 'none'})")
    dropped = _use_refs("remove_selection", "selection", name, _selection_refs(self.project, name), force)
    self.project.selections = [x for x in self.project.selections if x is not s]
    self.project.faces_keys.pop(name, None)
    return {"removed": name, "removed_users": dropped}


@command
def remove_material(self: Session, name: str, force: bool = False) -> dict:
    """Remove a material. A material that a part (assignment or the default material) or a frame section uses is refused
    with the list of the users; `force` clears the assignments and the default, a frame section always has to be
    changed first (command set_frame). Returns what was cleared."""
    m = next((x for x in self.project.materials if x.name == name), None)
    if m is None:
        raise CommandError(f"remove_material: unknown material {name!r} "
                           f"(materials: {', '.join(x.name for x in self.project.materials) or 'none'})")
    dropped = _use_refs("remove_material", "material", name, _material_refs(self.project, name), force)
    self.project.materials = [x for x in self.project.materials if x is not m]
    return {"removed": name, "removed_users": dropped}


@command
def remove_coordinate_system(self: Session, name: str, force: bool = False) -> dict:
    """Remove a coordinate system. One that a material (orientation) or a feature (field csys) uses is refused with the list of
    the users; `force` sets those materials to the global axes and removes those features. Returns what was cleared."""
    cs = next((x for x in self.project.coordinate_systems if x.name == name), None)
    if cs is None:
        raise CommandError(f"remove_coordinate_system: unknown coordinate system {name!r} "
                           f"(coordinate systems: {', '.join(x.name for x in self.project.coordinate_systems) or 'none'})")
    dropped = _use_refs("remove_coordinate_system", "coordinate system", name, _csys_refs(self.project, name), force)
    self.project.coordinate_systems = [x for x in self.project.coordinate_systems if x is not cs]
    return {"removed": name, "removed_users": dropped}


@command
def remove_analysis(self: Session, name: str, force: bool = False) -> dict:
    """Remove an analysis with its supports, loads, connections and probes, and its results. An analysis that another
    one takes its results from (a link, a temperature_field) is refused with the list of the users; `force` removes
    those links and features too. Returns the removed users."""
    a = _analysis_of(self.project, "remove_analysis", name)
    dropped = _use_refs("remove_analysis", "analysis", name, _analysis_refs(self.project, name), force)
    self.project.analyses = [x for x in self.project.analyses if x is not a]
    self._results.pop(name, None)
    self._failed.pop(name, None)
    return {"removed": name, "removed_users": dropped}


@command
def remove_feature(self: Session, analysis: str, domain: str, index: int | None = None, in_case: str = "", named: str = "",
                   force: bool = False) -> dict:
    """Remove one feature of an analysis. domain: support | connection | probe | load | case. A support, connection or
    probe is addressed by its `index` in the list (negative = from the end) or by `named` (the name of a connection or
    probe); a load by its load case `in_case` and `index`; domain `case` removes the whole load case `in_case` with
    its loads (refused when a feature, the setting sequence or base_case still names it; `force` removes the features
    that name it). Returns the removed feature."""
    a = _analysis_of(self.project, "remove_feature", analysis)
    if domain == "case":
        case = in_case or named
        lc = next((c for c in a.cases if c.name == case), None)
        if lc is None:
            raise CommandError(f"remove_feature: analysis {analysis!r} has no load case {case!r} "
                               f"(cases: {', '.join(c.name for c in a.cases) or 'none'})")
        dropped = _use_refs("remove_feature", "load case", case, _case_refs(self.project, analysis, case), force)
        a.cases = [c for c in a.cases if c is not lc]
        return {"removed": {"case": case, "loads": len(lc.loads)}, "removed_users": dropped}
    items = _feature_list("remove_feature", a, domain, in_case)
    i = _pick("remove_feature", items, index, named, domain)
    f = items.pop(i)
    return {"removed": dump(f), "index": i}


@command
def update_feature(self: Session, analysis: str, domain: str, index: int | None = None, in_case: str = "", named: str = "",
                   **fields) -> dict:
    """Change fields of an existing feature (domain support | connection | probe | load, addressed as in remove_feature)
    and keep the others. The new values are checked by the schema of the feature kind (the kind cannot change); an
    invalid value leaves the feature as it was. A field is cleared by None where the schema allows it. Returns the
    changed feature."""
    a = _analysis_of(self.project, "update_feature", analysis)
    items = _feature_list("update_feature", a, domain, in_case)
    i = _pick("update_feature", items, index, named, domain)
    old = items[i]
    if "kind" in fields and fields["kind"] != old.KIND:
        raise CommandError(f"update_feature: the kind of a feature cannot change ({old.KIND} -> {fields['kind']})")
    try:
        new = load_feature({**dump(old), **fields}, f"{analysis}.{domain}[{i}]", "tool" if domain == "probe" else domain)
    except SchemaError as e:
        raise CommandError(f"update_feature: {e}") from None
    nm = getattr(new, "name", "")
    if domain == "probe" and nm and any(getattr(p, "name", None) == nm for j, p in enumerate(items) if j != i):
        raise CommandError(f"update_feature: analysis {analysis!r} has a probe {nm!r} already")
    items[i] = new
    return dump(new)


@command
def rename(self: Session, kind: str, name: str, new_name: str, analysis: str = "") -> dict:
    """Rename a selection, material, analysis, coordinate system (kind csys), mesh, load case (`analysis` = its analysis) or a connection / probe
    (kind connection | probe | feature, `analysis` = its analysis) and point every reference at the new name: features and
    face refinements (selection), part assignments, the default material and frame sections (material), links and
    sources (analysis), analyses (mesh), the features, the setting sequence and base_case (load case). Results that
    carry the old name become out of date. Returns the new name and the references that were rewritten."""
    if not isinstance(new_name, str) or not new_name.strip():
        raise CommandError("rename: the new name must not be empty")
    new = new_name.strip()
    try:
        check_name(new, "rename")
    except SchemaError as err:
        raise CommandError(str(err)) from None
    if new == name:
        raise CommandError(f"rename: {name!r} already has that name")
    p = self.project
    hold = None
    if kind == "selection":
        _require("selection", name, [x.name for x in p.selections], new)
        refs, hold = _selection_refs(self.project, name), next(x for x in p.selections if x.name == name)
    elif kind == "material":
        _require("material", name, [x.name for x in p.materials], new)
        refs, hold = _material_refs(self.project, name), next(x for x in p.materials if x.name == name)
    elif kind == "analysis":
        _require("analysis", name, [x.name for x in p.analyses], new)
        refs, hold = _analysis_refs(self.project, name), p.analysis(name)
    elif kind == "csys":
        _require("coordinate system", name, [x.name for x in p.coordinate_systems], new)
        refs, hold = _csys_refs(self.project, name), p.csys(name)
    elif kind == "mesh":
        if name == DEFAULT_MESH:
            raise CommandError("rename: the default mesh cannot be renamed")
        _require("mesh", name, p.mesh_names(), new)
        refs = [_Ref(f"analysis {a.name!r}: mesh", lambda nm, a=a: setattr(a, "mesh", nm)) for a in p.analyses if a.mesh == name]
    elif kind == "case":
        a = _analysis_of(self.project, "rename", analysis)
        _require("load case", name, [c.name for c in a.cases], new)
        refs, hold = _case_refs(self.project, analysis, name), next(c for c in a.cases if c.name == name)
    elif kind in ("connection", "probe", "feature"):
        a = _analysis_of(self.project, "rename", analysis)
        pool = {"connection": a.connections, "probe": a.probes, "feature": [*a.connections, *a.probes]}[kind]
        hits = [f for f in pool if getattr(f, "name", "") == name]
        if len(hits) != 1:
            raise CommandError(f"rename: analysis {analysis!r} has {len(hits)} {kind}(s) named {name!r}")
        if any(getattr(f, "name", "") == new for f in [*a.connections, *a.probes]):
            raise CommandError(f"rename: analysis {analysis!r} has a connection or probe {new!r} already")
        hits[0].name = new
        return {"renamed": name, "to": new, "kind": kind, "references": []}
    else:
        raise CommandError(f"rename: unknown kind {kind!r} (selection, material, analysis, csys, mesh, case, connection, probe)")
    stuck = [r.text for r in refs if r.rename is None]
    if stuck:
        raise CommandError(f"rename: cannot rewrite: {'; '.join(stuck)}")
    for r in refs:
        r.rename(new)
    owner = {"selection": "", "mesh": "mesh:"}.get(kind)
    if owner is not None and owner + name in p.faces_keys:
        p.faces_keys[owner + new] = p.faces_keys.pop(owner + name)
    if kind == "mesh":
        p.meshes = {(new if k == name else k): v for k, v in p.meshes.items()}
        if name in self._meshes:
            self._meshes[new] = self._meshes.pop(name)
    else:
        hold.name = new
    if kind == "analysis":
        self._results.pop(name, None)
        self._failed.pop(name, None)
    return {"renamed": name, "to": new, "kind": kind, "references": [r.text for r in refs]}


@command
def duplicate_analysis(self: Session, name: str, new_name: str = "") -> dict:
    """Copy an analysis (type, settings, mesh, links, supports, connections, probes and load cases) under a new name
    (default `<name> copy`); the copy is put after the original and has no results yet."""
    a = _analysis_of(self.project, "duplicate_analysis", name)
    taken = {x.name for x in self.project.analyses}
    new = new_name.strip()
    if not new:
        new = f"{name} copy"
        n = 1
        while new in taken:
            n += 1
            new = f"{name} copy {n}"
    elif new in taken:
        raise CommandError(f"duplicate_analysis: the analysis name {new!r} is used")
    try:
        check_name(new, "duplicate_analysis")
    except SchemaError as e:
        raise CommandError(str(e)) from None
    b = copy.deepcopy(a)
    b.name = new
    self.project.analyses.insert(self.project.analyses.index(a) + 1, b)
    return dump(b)


@command
def add_library_material(self: Session, key: str, name: str = "") -> dict:
    """Add a material of the library (ids: list_materials) to the project, named `name` (default the id); an existing
    material of that name is replaced. The first material becomes the default material."""
    from feab.model.library import library_to_material
    try:
        m = library_to_material(key, name)
    except KeyError as e:
        raise CommandError(f"add_library_material: {e.args[0]}") from None
    self.project.put_material(m)
    return dump(m)


@command
def restore_project(self: Session, data: dict) -> dict:
    """Replace the current project in memory with a validated project snapshot (used for Undo/Redo)."""
    try:
        p = Project.from_json(json.dumps(data))
    except (SchemaError, ValueError) as e:
        raise CommandError(f"restore_project: {e}") from None
    self.project = p
    self._failed.clear()
    return {"restored": True}
