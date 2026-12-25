"""`build`: the discrete model of an analysis from the project and the mesh."""
from __future__ import annotations

import json

import numpy as np

from feab.discrete.context import Context
from feab.discrete.materials import conductivity, elasticity, part_materials
from feab.discrete.model import J_KGK, W_MK, DiscreteModel, DiscretizationError
from feab.mesh import Mesh
from feab.model import Analysis, Project, SchemaError

MASS_LOAD_TEXT = ("analysis {name!r} ({type}), case {case!r}: the load {kind!r} follows the mass, and the design changes the mass: "
                  "the force of the full solid would be wrong. Give the loads that the layout carries as forces")
CAPABILITIES: dict[str, frozenset[str]] = {}     # analysis type -> its capabilities; `feab.analyses` fills it when it is imported


def build(project: Project, mesh: Mesh, analysis: Analysis, physics: str = "structural", inputs: dict | None = None,
          settings: dict | None = None, require_support: bool = True, capabilities: frozenset[str] | None = None) -> DiscreteModel:
    """Discretize one analysis. `physics` comes from its analysis type, `inputs` = results of the linked analyses;
    `require_support` False for types that take a free body (natural frequencies); `capabilities` = what the analysis type
    takes from the discretization ("constraints", "probes"; default: those registered for its type in `CAPABILITIES`)."""
    caps = CAPABILITIES.get(analysis.type, frozenset()) if capabilities is None else capabilities
    cases = analysis.cases or []
    _check_mesh(project, mesh, analysis, physics, caps)
    mesh, split = _open_contacts(project, mesh, analysis, physics)      # weld roots, contacts: copy nodes first
    ctx = Context(project, mesh, len(cases), physics, inputs)
    ctx.analysis_type = analysis.type
    if split is not None:
        ctx.split_alias, ctx.split_part, ctx.split_share = split["alias"], split["part"], split["share"]
    _discretize_features(ctx, analysis, caps)
    mats, mat_of_part = _materials_of_parts(ctx)
    mat_of = np.asarray(mat_of_part, np.int32)[mesh.element_part]
    names = [c.name for c in cases] or ["(no load)"]
    info = _base_info(ctx, analysis, names, mats, settings)
    arrays: dict[str, np.ndarray] = {}
    if physics == "structural":
        Ctab, F = _structural(ctx, analysis, caps, names, mats, arrays, info, require_support), ctx.F
    else:
        Ctab, F = _thermal(ctx, analysis, mats, mat_of_part, mat_of, arrays, info)
    info.update(ctx.reports)
    _finalize(ctx, analysis, arrays, info)
    if physics == "structural" and len(mesh.part_names) > 1:   # the part of every element: stresses averaged per part too
        arrays["elem_part"] = np.asarray(mesh.element_part, np.int32)
    if mesh.is_hex:                                        # the elements of the CalculiX deck (`backends.calculix.deck`)
        arrays["cells"] = mesh.cells
        info["element"] = "C3D20" if project.mesh_settings(analysis.mesh).hex_full_integration else "C3D20R"
    if split is not None:                                  # the extra nodes of the open weld roots (feab.mesh.split)
        arrays.update(split_alias=split["alias"], split_part=split["part"])
        if len(split["share"]):
            arrays["split_share"] = split["share"]
        info["open_root"] = split["info"]
    return DiscreteModel(mesh.nodes, mesh.tets, mat_of, Ctab, ctx.density, ctx.fixed, ctx.g, F, names, _support_dofs(ctx), info,
                         ctx.ncomp, arrays)


def _check_mesh(project: Project, mesh: Mesh, analysis: Analysis, physics: str, caps: frozenset[str]) -> None:
    """Refuse shell parts beside solids (heat takes both in one model) and a hex mesh that the analysis cannot take."""
    if len(mesh.tets) and len(mesh.tris) and physics != "thermal":
        loose = set(np.unique(mesh.tri_parts[:, 0]).tolist()) - set(np.unique(mesh.tet_part).tolist()) - {-1}
        if loose:
            raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}): the mesh has shell parts (faces without "
                                      f"a solid: {', '.join(mesh.part_names[i] for i in sorted(loose))}); a model of solids "
                                      "and shells is solved by shell_static / shell_modal")
    if mesh.is_hex:
        _check_hex(project, mesh, analysis, caps)


def _discretize_features(ctx: Context, analysis: Analysis, caps: frozenset[str]) -> None:
    """The supports, connections, loads and probes of the analysis write themselves into the context, in this order."""
    for s in analysis.supports:
        _check_physics(s, ctx.physics, analysis)
        if s.DOMAIN == "connection":
            raise DiscretizationError(f"analysis {analysis.name!r}: {s.KIND!r} is a connection; put it in the connections "
                                      "of the analysis (command add_connection), not in its supports")
        s.discretize(ctx)
    for c in getattr(analysis, "connections", []):     # after the supports: a connection checks itself against them
        _check_physics(c, ctx.physics, analysis)
        c.discretize(ctx)
    for i, case in enumerate(analysis.cases or []):
        ctx.case = i
        for ld in case.loads:
            _check_physics(ld, ctx.physics, analysis)
            if getattr(ld, "MASS_LOAD", False) and "varying_mass" in caps:
                raise DiscretizationError(MASS_LOAD_TEXT.format(name=analysis.name, type=analysis.type, case=case.name, kind=ld.KIND))
            ld.discretize(ctx)
    for pr in getattr(analysis, "probes", []):          # probes of the response / time-integration analyses
        _check_physics(pr, ctx.physics, analysis)
        pr.discretize(ctx)


def _materials_of_parts(ctx: Context) -> tuple[list, list[int] | np.ndarray]:
    """(the distinct materials, the index of each part's material); a layup part of a heat analysis has -1: the materials are
    those of its plies."""
    project, part_names = ctx.project, ctx.mesh.part_names
    if ctx.physics != "thermal" or ctx.shells is None:
        return part_materials(project, part_names)
    plain = [i for i, p in enumerate(part_names) if not (p in ctx.shells.names and p in project.shell_layups)]
    mats, of_plain = part_materials(project, [part_names[i] for i in plain])
    of_part = np.full(len(part_names), -1, np.int32)
    of_part[plain] = of_plain
    return mats, of_part


def _support_dofs(ctx: Context) -> dict[str, np.ndarray]:
    """Support label -> the DOFs it holds, with those tied by its equations (local axes, rigid faces)."""
    sup = {lab: np.nonzero(ctx.owner == i)[0] for i, lab in enumerate(ctx.labels)}
    for lab, dofs in ctx.reaction_dofs.items():
        sup[lab] = np.union1d(sup.get(lab, np.zeros(0, np.int64)), np.fromiter(dofs, np.int64)).astype(np.int64)
    return sup


def _base_info(ctx: Context, analysis: Analysis, names: list[str], mats: list, settings: dict | None) -> dict:
    """The info of every model: mesh, materials, volume, load totals, load combinations, warnings of the features."""
    from feab.kernel import integrate
    mesh = ctx.mesh
    info = {"physics": ctx.physics, "type": analysis.type, "settings": dict(settings or {}), "mesh": mesh.summary(),
            "materials": [m.name for m in mats],
            "volume": float((integrate.cell_volumes(mesh.nodes, mesh.cells) if mesh.is_hex else
                             integrate.tet_volumes(mesh.nodes, mesh.tets)).sum()),
            "load_totals": {names[k]: v for k, v in ctx.totals.items()},
            "excitation": {names[k]: v for k, v in ctx.excitation.items()}}
    if getattr(analysis, "combinations", None):          # superposed after the solution (`feab.post.combinations`)
        if analysis.type != "static":
            raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}): load combinations superpose the cases of a "
                                      "linear static analysis only")
        from feab.model.project import check_combinations
        try:
            check_combinations(analysis.combinations, names)
        except SchemaError as e:
            raise DiscretizationError(f"analysis {analysis.name!r}: {e}") from None
        info["combinations"] = [{"name": c.name, "factors": dict(c.factors), "kind": c.kind} for c in analysis.combinations]
    if ctx.warnings:                                       # reaches the result info (`session.summarize`: "warnings")
        info["warnings"] = ctx.warnings
    return info


def _structural(ctx: Context, analysis: Analysis, caps: frozenset[str], names: list[str], mats: list, arrays: dict, info: dict,
                require_support: bool) -> np.ndarray:
    """The arrays of a structural model (load and temperature histories, equations, blocks, probes, contacts); returns Ctab."""
    held = ctx.constraints is not None and (bool(ctx.constraints.held) or bool(ctx.reaction_dofs))
    springs = ctx.blocks is not None and ctx.blocks.has("K")
    if require_support and not ctx.fixed.any() and not held and not springs:
        raise DiscretizationError(f"analysis {analysis.name!r} has no support")
    for m in mats:
        if m.E <= 0:
            raise DiscretizationError(f"material {m.name!r} has no Young's modulus")
    Ctab = np.stack([elasticity(ctx.project, m) for m in mats])
    if ctx.curved:                                         # load-time curves (transient, explicit_dynamics)
        arrays.update(F_step=ctx.F_step, curve_F=np.stack([c[1] for c in ctx.curved], axis=1),
                      curve_case=np.array([c[0] for c in ctx.curved], np.int32))
        info["curves"] = [c[2] for c in ctx.curved]
    if ctx.dT is not None:
        missing = [m.name for m in mats if m.alpha == 0.0]
        if missing:
            raise DiscretizationError(f"material(s) {', '.join(missing)} have no thermal expansion coefficient (alpha)")
        arrays.update(dT=ctx.dT, alpha=np.array([m.alpha for m in mats]))
        if ctx.dT_step is not None:                        # temperature-time curves (transient, explicit_dynamics)
            _temperature_histories(ctx, arrays, info)
    if any(m.temperature_table for m in mats):
        Ctab = _temperature_tables(ctx if ctx.dT is not None else None, mats, arrays, info, Ctab, analysis, caps)
    if ctx.constraints is not None:
        _add_constraints(ctx, analysis, caps, names, arrays, info)
        if ctx.rigid_faces:                                # the reference points (deck export, reference histories)
            info["reference_points"] = [{"selection": s, "point": [float(c) for c in p], "pair": int(pr)}
                                        for (s, p), pr in ctx.rigid_faces.items()]
    if ctx.case_values:
        _add_case_values(ctx, analysis, caps, len(names), arrays, info)
    if ctx.blocks is not None:
        _add_blocks(ctx, analysis, caps, arrays, info)
    if ctx.probes:
        add_probe_arrays(ctx, analysis, caps, arrays, info)
    if ctx.contacts:
        if ctx.mesh.is_hex:                                # the contact faces and ground elements are tet10 ones
            _check_hex(ctx.project, ctx.mesh, analysis, frozenset(), "a contact (compression-only support)")
        _add_contacts(ctx, analysis, arrays, info)
    return Ctab


def _thermal(ctx: Context, analysis: Analysis, mats: list, mat_of_part, mat_of: np.ndarray, arrays: dict,
             info: dict) -> tuple[np.ndarray, np.ndarray]:
    """The arrays of a heat model (capacity, shells, films, conductances, radiation, histories); returns (Ctab, F)."""
    from feab.kernel import integrate
    from feab.kernel.temperature import given
    transient = analysis.type == "transient_heat"
    for m in mats:
        if m.k <= 0:
            raise DiscretizationError(f"material {m.name!r} has no thermal conductivity (k)")
        if transient and (m.cp <= 0 or m.rho <= 0):
            raise DiscretizationError(f"material {m.name!r} needs a density and a specific heat (cp) for a transient analysis")
    Ctab = np.stack([conductivity(ctx.project, m) for m in mats]) if mats else np.zeros((0, 3, 3))
    arrays["capacity"] = np.array([m.rho * m.cp * J_KGK for m in mats])[mat_of] if len(mat_of) else np.zeros(0)
    if ctx.shells is not None:
        _add_shell_heat(ctx, mats, np.asarray(mat_of_part), Ctab, arrays, info, transient)
    if any(given(m.temperature_table, "k") or (transient and given(m.temperature_table, "cp")) for m in mats):
        _temperature_tables(None, mats, arrays, info)
    _add_ambient_faces("film", "h", ctx.films, arrays, info)
    _add_conductances(ctx, arrays, info)
    _add_ambient_faces("rad", "eps", [r for r in ctx.radiations if r[2] > 0.0], arrays, info)
    _add_cavities(ctx, arrays, info)
    F, film_curves = ctx.F, "film_curves" in info
    histories = transient and (ctx.curved or film_curves or ctx.g_curves)
    if ctx.films and not (histories and film_curves):      # steady: every curve at factor 1
        F = F + integrate.face_scalar(ctx.mesh.nodes, arrays["film_tris"], arrays["film_h"] * arrays["film_T"])[:, None]
    if histories:
        F = _thermal_histories(ctx, arrays, info, F)
    if not (ctx.fixed.any() or ctx.films or "rad_tris" in arrays or any(not c["closed"] for c in ctx.cavities)):
        raise DiscretizationError(f"analysis {analysis.name!r} has no prescribed temperature, no convection, no radiation and no "
                                  "open cavity: the temperature level is not defined")
    return Ctab, F


def _add_ambient_faces(prefix: str, coefficient: str, rows: list[tuple], arrays: dict, info: dict) -> None:
    """Faces that exchange heat with an ambient (films, radiation), rows (label, tris, coefficient, ambient, curve) ->
    `<prefix>_tris`, `<prefix>_<coefficient>`, `<prefix>_T`, `<prefix>_label`; the labels and the curves into the info."""
    if not rows:
        return
    sizes = [len(r[1]) for r in rows]
    arrays[f"{prefix}_tris"] = np.concatenate([r[1] for r in rows]).astype(np.int64)
    arrays[f"{prefix}_{coefficient}"] = np.repeat([r[2] for r in rows], sizes)
    arrays[f"{prefix}_T"] = np.repeat([r[3] for r in rows], sizes)
    arrays[f"{prefix}_label"] = np.repeat(np.arange(len(rows), dtype=np.int32), sizes)
    info[f"{prefix}_labels"] = [r[0] for r in rows]
    if any(r[4] is not None for r in rows):
        info[f"{prefix}_curves"] = [r[4] for r in rows]


def _add_conductances(ctx: Context, arrays: dict, info: dict) -> None:
    """Contact conductances -> `tc_*` (one row per integration point) and the coupled area of each into the info."""
    if not ctx.conductances:
        return
    from feab.kernel import heat as hk
    pts = [hk.gap_conductance(ctx.mesh.nodes, s, m, h) for _, s, m, h in ctx.conductances]
    arrays["tc_conn"], arrays["tc_v"], arrays["tc_w"] = (np.concatenate([p[i] for p in pts]) for i in range(3))
    arrays["tc_label"] = np.concatenate([np.full(len(p[2]), i) for i, p in enumerate(pts)]).astype(np.int32)
    info["conductance_labels"] = [c[0] for c in ctx.conductances]
    info["conductance_area_mm2"] = {c[0]: {"coupled": p[3][0], "slave": p[3][1]} for c, p in zip(ctx.conductances, pts)}
    for label, a in info["conductance_area_mm2"].items():
        if not a["coupled"] > 0:
            raise DiscretizationError(f"contact_conductance {label}: no master face lies over the slave faces")
        if a["coupled"] < 0.99 * a["slave"]:
            info.setdefault("warnings", []).append(
                f"contact_conductance {label}: {100 * a['coupled'] / a['slave']:.0f} % of the slave area has a master face "
                "over it; only this part conducts")


def _add_cavities(ctx: Context, arrays: dict, info: dict) -> None:
    """Cavity radiation -> `cav<i>_tris`, `cav<i>_eps`, `cav<i>_group` (the surface of each face) and `info["cavities"]`."""
    for i, c in enumerate(ctx.cavities):
        sizes = [len(x[1]) for x in c["surfaces"]]
        arrays[f"cav{i}_tris"] = np.concatenate([x[1] for x in c["surfaces"]]).astype(np.int64)
        arrays[f"cav{i}_eps"] = np.repeat([x[2] for x in c["surfaces"]], sizes)
        arrays[f"cav{i}_group"] = np.repeat(np.arange(len(sizes), dtype=np.int32), sizes)
        info.setdefault("cavities", []).append({k: v for k, v in c.items() if k != "surfaces"}
                                               | {"selections": [x[0] for x in c["surfaces"]]})


def _add_shell_heat(ctx: Context, mats: list, mat_of_part: np.ndarray, Ctab: np.ndarray, arrays: dict, info: dict,
                    transient: bool) -> None:
    """The thin parts of a heat analysis -> `hshell_*`: faces, conductivity tensor times thickness [mW/K] (a layup: the sum
    over its plies, k along and k2 across the fibre), rho cp t [mW s/(mm^2 K)] and thickness."""
    from feab.kernel import integrate
    from feab.kernel.temperature import given
    s, project = ctx.shells, ctx.project
    kt, cap = np.zeros((len(s.tris), 3, 3)), np.zeros(len(s.tris))
    X = ctx.mesh.nodes[s.tris[:, :3]]
    n = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
    n /= np.linalg.norm(n, axis=1, keepdims=True)

    def check(m, part):
        if m.k <= 0:
            raise DiscretizationError(f"material {m.name!r} (part {part!r}) has no thermal conductivity (k)")
        if transient and (m.cp <= 0 or m.rho <= 0):
            raise DiscretizationError(f"material {m.name!r} (part {part!r}) needs a density and a specific heat (cp) for a "
                                      "transient analysis")
        if given(m.temperature_table, "k") or (transient and given(m.temperature_table, "cp")):
            raise DiscretizationError(f"material {m.name!r}: a temperature table of k or cp is not supported on the shell part "
                                      f"{part!r}; use constants, or model the part as a solid")

    for i in np.unique(s.part):
        name, sel = ctx.mesh.part_names[i], s.part == i
        lay = project.shell_layups.get(name)
        if lay is None:
            m, t = mats[mat_of_part[i]], s.t[sel][0]
            check(m, name)
            kt[sel], cap[sel] = Ctab[mat_of_part[i]] * t, m.rho * m.cp * J_KGK * t
            continue
        nrm, ref = n[sel], np.asarray(lay.reference, float)
        e1 = ref[None, :] - (nrm @ ref)[:, None] * nrm
        size = np.linalg.norm(e1, axis=1, keepdims=True)
        if not (size > 1e-6 * np.linalg.norm(ref)).all():
            raise DiscretizationError(f"part {name!r}: the layup reference direction is normal to the part")
        e1 /= size
        e2 = np.cross(nrm, e1)
        for ply in lay.plies:
            try:
                m = project.material(ply.material)
            except SchemaError as e:
                raise DiscretizationError(f"part {name!r}: {e}") from None
            check(m, name)
            a = np.radians(ply.angle)
            f1, f2 = np.cos(a) * e1 + np.sin(a) * e2, np.cos(a) * e2 - np.sin(a) * e1
            k2 = (m.k2 or m.k) if m.model == "orthotropic" else m.k
            kt[sel] += ply.thickness * W_MK * (m.k * f1[:, :, None] * f1[:, None, :] + k2 * f2[:, :, None] * f2[:, None, :])
            cap[sel] += ply.thickness * m.rho * m.cp * J_KGK
    arrays.update(hshell_tris=s.tris, hshell_kt=kt, hshell_cap=cap, hshell_t=s.t)
    info["shells"] = {"thickness_mm": {ctx.mesh.part_names[i]: float(s.t[s.part == i][0]) for i in np.unique(s.part)},
                      "area_mm2": integrate.face_area(ctx.mesh.nodes, s.tris), "elements": int(len(s.tris)),
                      "model": "one temperature through the thickness, conduction in the surface"}


def _temperature_tables(ctx: Context | None, mats: list, arrays: dict, info: dict, Ctab: np.ndarray | None = None,
                        analysis: Analysis | None = None, caps: frozenset[str] = frozenset()) -> np.ndarray | None:
    """The temperature tables of the materials (`feab.kernel.temperature`) and their constants into the info. Structural
    (`analysis` given): with a temperature load (`ctx` given) the one strain-free reference temperature T_ref of the temperature
    loads (`arrays["T_ref"]`): the absolute temperature T_ref + dT evaluates the tables and is the ZERO of the secant alpha.
    A type without a temperature field of its own (no capability "temperature_field": transient, explicit_dynamics) gets
    Ctab and alpha at T_ref; a model without a temperature load keeps the constants. Both say so in the warnings, unless the
    type evaluates the tables itself (capability "temperature_own"). Returns Ctab (evaluated or not)."""
    from feab.model import dump
    info["temperature_tables"] = [[{k: v for k, v in dump(r).items() if v is not None} for r in m.temperature_table] for m in mats]
    info["material_constants"] = [{k: float(getattr(m, k)) for k in ("E", "nu", "alpha", "k", "cp", "rho", "Re", "Rm")} for m in mats]
    if analysis is None:
        return Ctab
    T_ref = None
    if ctx is not None:
        refs = ctx.T_refs
        if None in refs or len(refs) != 1:
            raise DiscretizationError("temperature-dependent materials need one reference temperature T_ref of all temperature "
                                      f"loads of the analysis (got {', '.join('none' if r is None else f'{r:g}' for r in refs)})")
        arrays["T_ref"] = np.array([next(iter(refs))])
        if "temperature_field" in caps:
            return Ctab
        T_ref = float(arrays["T_ref"][0])
        from feab.kernel.temperature import uniform_elasticity
        Ctab, arrays["alpha"] = uniform_elasticity(Ctab, arrays["alpha"], info["temperature_tables"], info["material_constants"], T_ref)
        info["temperature_dependent"] = {"T_uniform": T_ref, "source": "T_ref of the temperature loads",
                                         "rule": "E, nu, alpha of every material at T_ref (the field is not evaluated)"}
    if "temperature_own" not in caps:
        from feab.kernel.temperature import table_warning
        why = ("the analysis type does not evaluate a temperature field; the thermal strain uses alpha(T_ref)" if T_ref is not None
               else "no temperature state: no temperature load, no temperature-dependent linked result, no setting "
                  "material_temperature")
        info.setdefault("warnings", []).append(table_warning([m.name for m in mats], info["temperature_tables"],
                                                                   f"analysis {analysis.name!r} ({analysis.type})", why, T_ref))
    return Ctab


def _check_hex(project: Project, mesh: Mesh, analysis: Analysis, caps: frozenset[str], feature: str = "") -> None:
    """A hex20 / wedge15 mesh: only the analysis types that run in CalculiX (capability "hex20"), without connections
    (bolts, welds, contacts, tied faces: they work on tet10 faces and elements); `feature` = refuse it for this feature."""
    from feab.mesh import MeshError
    if not feature and "hex20" in caps:
        if not (getattr(analysis, "connections", None) or split_features(project, analysis)):
            return
        feature = "a connection (bolt, weld, contact, tied faces)"
    try:
        mesh.require_tet10(f"analysis {analysis.name!r} ({analysis.type})" + (f": {feature}" if feature else ""))
    except MeshError as e:
        raise DiscretizationError(str(e)) from None


def _finalize(ctx: Context, analysis: Analysis, arrays: dict, info: dict) -> None:
    """The classmethod `finalize(ctx, analysis, arrays, info)` of every feature class of the analysis that has one (once per
    class): the steps of a plugin that need the finished arrays."""
    done = set()
    for f in [*analysis.supports, *getattr(analysis, "connections", []), *(ld for c in analysis.cases or [] for ld in c.loads),
              *getattr(analysis, "probes", [])]:
        cls = type(f)
        if cls not in done:
            done.add(cls)
            if hasattr(cls, "finalize"):
                cls.finalize(ctx, analysis, arrays, info)


def split_features(project: Project, analysis: Analysis) -> list:
    """Features that open a part of a contact (class attribute SPLITS_MESH: weld, contact) of the analysis and of the analyses
    it takes results from (links and feature sources, recursively): linked analyses need the same split mesh."""
    feats, seen, keys = [], set(), set()
    todo = [analysis]
    while todo:
        a = todo.pop()
        if a.name in seen:
            continue
        seen.add(a.name)
        for f in [*a.supports, *getattr(a, "connections", [])]:
            if getattr(type(f), "SPLITS_MESH", False):
                from feab.model import dump
                k = json.dumps({"kind": f.KIND, **dump(f)}, sort_keys=True, default=str)
                if k not in keys:
                    keys.add(k)
                    feats.append(f)
        srcs = list(a.links.values())
        for f in [*a.supports, *getattr(a, "connections", []), *(ld for c in a.cases for ld in c.loads)]:
            srcs += f.sources()
        for s in srcs:
            try:
                todo.append(project.analysis(s))
            except SchemaError:
                pass
    return feats


def _open_contacts(project: Project, mesh: Mesh, analysis: Analysis, physics: str) -> tuple[Mesh, dict | None]:
    """Structural: the split mesh of the features that open a part of a contact (weld roots, contacts by parts), and its arrays / info."""
    feats = split_features(project, analysis) if physics == "structural" else []
    if not feats:
        return mesh, None
    from feab.mesh import MeshError, split
    pre = Context(project, mesh, 0, physics)
    pieces, info, groups = [], [], {}
    pairs: dict[frozenset, str] = {}
    for f in feats:
        groups.setdefault(type(f), []).append(f)
        pp = tuple(getattr(f, "parts", None) or ())
        if len(pp) == 2:                                   # a weld and a contact (by parts) on one part pair: refused
            k, other = frozenset(pp), pairs.get(frozenset(pp))
            if other is not None and other != f.KIND:
                raise DiscretizationError(f"parts {pp[0]!r} - {pp[1]!r}: a {other} and a {f.KIND} on the same part pair "
                                          "would open the same interface")
            pairs.setdefault(k, f.KIND)
    for cls, fs in groups.items():
        p, i = cls.split_pieces(pre, fs)
        pieces += p
        info += i
    try:
        new, alias, part, share = split.duplicate(mesh, pieces)
    except MeshError as e:
        raise DiscretizationError(str(e)) from None
    if not len(alias):
        return mesh, None
    return new, {"alias": alias, "part": part, "share": share,
                 "info": {"mesh_nodes": int(len(mesh.nodes)), "duplicated_nodes": int(len(alias)), "pairs": info,
                          "original_of_extra": [int(x) for x in alias]}}   # node mesh_nodes + i is a copy of this node


def _thermal_histories(ctx: Context, arrays: dict, info: dict, F: np.ndarray) -> np.ndarray:
    """Thermal load-time curves (transient_heat) -> F_step + curve_F (heat loads, and the ambient heat h T_a of a convection
    with a curve, one column per case), g_curve / g_curves (prescribed temperatures); returns F at factor 1 (with all films)."""
    from feab.kernel import integrate
    nodes, nc = ctx.mesh.nodes, F.shape[1]
    F_step = (ctx.F if ctx.F_step is None else ctx.F_step).copy()
    vecs, cases = [c[1] for c in ctx.curved], [c[0] for c in ctx.curved]
    curves, labels = [c[2] for c in ctx.curved], [c[3] for c in ctx.curved]
    if "film_curves" in info:                                  # F has no film term yet: one per film
        for f in ctx.films:
            ff = integrate.face_scalar(nodes, f[1], np.full(len(f[1]), f[2] * f[3]))
            F = F + ff[:, None]
            if f[4] is None:
                F_step += ff[:, None]
            else:
                for k in range(nc):
                    vecs.append(ff)
                    cases.append(k)
                    curves.append(f[4])
                    labels.append("")
    elif ctx.films:
        F_step += integrate.face_scalar(nodes, arrays["film_tris"], arrays["film_h"] * arrays["film_T"])[:, None]
    if vecs:
        arrays.update(F_step=F_step, curve_F=np.stack(vecs, axis=1), curve_case=np.array(cases, np.int32))
        info["curves"], info["curve_labels"] = curves, labels
    if ctx.g_curves:
        arrays["g_curve"] = ctx.g_curve.copy()
        info["g_curves"] = list(ctx.g_curves)
    return F


def _temperature_histories(ctx: Context, arrays: dict, info: dict) -> None:
    """Structural temperature changes over time (transient, explicit_dynamics): dT_step (no curve), dT_curve (n, m) with
    dT_curve_case + info dT_curves, dT_follow<i> (n, nt) + dT_follow<i>_t (nt,) + info dT_follow_cases."""
    arrays["dT_step"] = ctx.dT_step
    if ctx.dT_curved:
        arrays["dT_curve"] = np.stack([c[1] for c in ctx.dT_curved], axis=1)
        arrays["dT_curve_case"] = np.array([c[0] for c in ctx.dT_curved], np.int32)
        info["dT_curves"] = [c[2] for c in ctx.dT_curved]
    for i, (k, t, fr) in enumerate(ctx.dT_follow):
        arrays[f"dT_follow{i}"], arrays[f"dT_follow{i}_t"] = fr, t
    if ctx.dT_follow:
        info["dT_follow_cases"] = [c[0] for c in ctx.dT_follow]


def _add_contacts(ctx: Context, analysis: Analysis, arrays: dict, info: dict) -> None:
    """Contact pairs -> `ct{i}_s` / `ct{i}_m` = (element, face number 1..4 of the C3D10 / FEAB tet10 face order) of the slave
    and master faces and `info["contacts"]`; only the analysis types with the capability "contacts" (CalculiX:
    nonlinear_static, nonlinear_dynamic) take them."""
    if "contacts" not in CAPABILITIES.get(analysis.type, frozenset()):
        users = ", ".join(k for k, c in CAPABILITIES.items() if "contacts" in c) or "nonlinear_static"
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}): contact pairs need the analysis type {users}")
    from feab.mesh.worker import TET_FACES
    tets = ctx.mesh.tets
    nn = np.int64(len(ctx.mesh.nodes))

    def face_keys(corners):                                    # a face = its 3 sorted corner nodes as one key
        s = np.sort(corners, axis=1).astype(np.int64)
        if nn < 2_000_000:                                     # nn^3 < 2^63
            return (s[:, 0] * nn + s[:, 1]) * nn + s[:, 2]
        return np.ascontiguousarray(s).view(np.dtype((np.void, 24))).ravel()

    keys = face_keys(tets[:, :4][:, TET_FACES].reshape(-1, 3))
    order = np.argsort(keys, kind="stable")
    keys = keys[order]
    out = []
    for i, c in enumerate(ctx.contacts):
        for side in ("slave", "master"):
            if c[f"{side}_tris"] is None:                     # a compression-only support: the deck writes the ground
                continue
            q = face_keys(c[f"{side}_tris"][:, :3])
            pos = np.searchsorted(keys, q, side="right") - 1     # the last element face with the key (as a dict of them)
            if len(q) and (not len(keys) or not ((pos >= 0) & (keys[np.maximum(pos, 0)] == q)).all()):
                raise DiscretizationError(f"contact {c['name']!r}: a {side} face is not a face of an element")
            j = order[pos]
            arrays[f"ct{i}_{side[0]}"] = np.column_stack([j // 4, j % 4 + 1]).astype(np.int64).reshape(-1, 2)
        arrays[f"ct{i}_n"] = np.unique(c["slave_tris"]).astype(np.int64)      # all slave nodes (corners + mid-sides)
        out.append({k: v for k, v in c.items() if not k.endswith("_tris")})
    info["contacts"] = out


def add_probe_arrays(ctx: Context, analysis: Analysis, caps: frozenset[str], arrays: dict, info: dict) -> None:
    """Probes -> CSR weights over the nodes (`probe_ptr`, `probe_node`, `probe_w`) and `info["probes"]`; only analysis
    types with the capability "probes" (PROBES = True) record them."""
    if "probes" not in caps:
        users = ", ".join(k for k, c in CAPABILITIES.items() if "probes" in c)
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}) does not record probes; {users} do")
    arrays["probe_ptr"] = np.cumsum([0] + [len(p[1]) for p in ctx.probes]).astype(np.int64)
    arrays["probe_node"] = np.concatenate([p[1] for p in ctx.probes]).astype(np.int64)
    arrays["probe_w"] = np.concatenate([p[2] for p in ctx.probes])
    info["probes"] = [p[3] for p in ctx.probes]


def _add_constraints(ctx: Context, analysis: Analysis, caps: frozenset[str], names: list[str], arrays: dict, info: dict) -> None:
    """Constraint equations of the features (bolts, rigid faces, supports in local axes) -> `arrays` (prefix con_) and `info["constraints"]`; only analysis types
    with the capability "constraints" (CONSTRAINTS = True) eliminate them."""
    from feab.kernel.constraints import ConstraintError
    if "constraints" not in caps:
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}) cannot take constraint equations between "
                                  "nodes (FE bolts, rigid faces of remote loads and supports, supports in local axes); static, modal, buckling, "
                                  "model_check, the response analyses, the time integrations and the nonlinear analyses can")
    b = ctx.constraints
    try:
        con = b.finish(ctx.fixed)
    except ConstraintError as e:
        raise DiscretizationError(f"analysis {analysis.name!r}: {e}") from None
    beams = [bm["meta"] for bm in b.beams]
    pcases = {m.get("preload_case") for m, bm in zip(beams, b.beams) if not np.isnan(bm["preload"])}
    if len(pcases) > 1:
        raise DiscretizationError(f"analysis {analysis.name!r}: the preloaded bolts name different preload cases {sorted(pcases)}")
    pcase = pcases.pop() if pcases else None
    if pcase in names:
        raise DiscretizationError(f"analysis {analysis.name!r}: the bolt preload case {pcase!r} has the name of a load case")
    arrays.update(con.to_arrays())
    th1_dof, th1_off = b.thermal_offsets(np.ones((len(ctx.mesh.nodes), 1)))    # per 1 K (model_check: unit temperature)
    if len(th1_dof):
        arrays["con_th1_dof"], arrays["con_th1_off"] = th1_dof, th1_off[:, 0]
    if any(bm.get("thermal") for bm in b.beams):                    # free elongation of every beam per 1 K
        arrays["con_beam_gth1"] = np.array([(bm.get("thermal") or {}).get("alpha_L", 0.0) for bm in b.beams], float)
    info["constraints"] = {"rigid_bodies": con.n_extra // 2, "dependent_dofs": int(len(con.dep)), "beams": beams,
                           "preload_case": pcase}
    if ctx.dT is not None:
        # free thermal elongation of every beam per case: alpha L x the mean temperature change of its node set
        # (the bolt: the nodes of both bearing faces) -> an initial elongation of the case (`static`)
        gth = np.zeros((len(b.beams), ctx.dT.shape[1]))
        for i, bm in enumerate(b.beams):
            th = bm.get("thermal")
            if th is not None:
                gth[i] = th["alpha_L"] * ctx.dT[th["nodes"]].mean(axis=0)
        arrays["con_beam_gth"] = gth
        th_dof, th_off = b.thermal_offsets(ctx.dT)        # the rigid bearing faces expand with their part
        if len(th_dof):
            arrays["con_th_dof"], arrays["con_th_off"] = th_dof, th_off
        info["constraints"]["thermal_elongation_mm"] = {
            names[k]: {str(m.get("name") or f"Bolt {i + 1}"): float(gth[i, k]) for i, m in enumerate(beams)}
            for k in range(min(gth.shape[1], len(names)))}
    if ctx.accel is not None and np.any(ctx.accel):
        arrays["con_accel"] = ctx.accel                # the inertia of the beam masses (bolt + fittings) per case
        if ctx.accel_curved:                           # the part of it with a load-time curve (time integrations)
            arrays["con_accel_curve"] = np.stack([c[1] for c in ctx.accel_curved], axis=1)
            arrays["con_accel_curve_case"] = np.array([c[0] for c in ctx.accel_curved], np.int32)
            info["constraints"]["accel_curves"] = [c[2] for c in ctx.accel_curved]


def _add_case_values(ctx: Context, analysis: Analysis, caps: frozenset[str], nc: int, arrays: dict, info: dict) -> None:
    """The values of held DOFs per load case (`Context.set_case_values`) -> `case_g` (ndof, nc): the prescribed mesh values
    of every case, and `case_extra_g` (3 nx, nc): those of the extra nodes (reference points); a DOF a case does not name
    keeps the value of its support."""
    if "case_values" not in caps:
        users = ", ".join(k for k, c in CAPABILITIES.items() if "case_values" in c) or "nonlinear_static"
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}): a prescribed value in a load case "
                                  f"(remote_displacement, case_displacement) needs a step-wise analysis ({users})")
    nm = len(ctx.g)
    G = np.repeat(ctx.g[:, None], nc, axis=1)
    xg = np.asarray(arrays.get("con_extra_g", np.zeros(0)), float)
    XG = np.repeat(xg[:, None], nc, axis=1)
    for k, vals in ctx.case_values.items():
        for d, v in vals.items():
            if d < nm:
                G[d, k] = v
            else:
                XG[d - nm, k] = v
    arrays["case_g"] = G
    if len(XG):
        arrays["case_extra_g"] = XG
    info["case_values"] = {analysis.cases[k].name: len(v) for k, v in ctx.case_values.items()}


def _add_blocks(ctx: Context, analysis: Analysis, caps: frozenset[str], arrays: dict, info: dict) -> None:
    """Stiffness and mass blocks outside the mesh (`feab.kernel.blocks`) -> `arrays` (prefix blk_) and `info["blocks"]`; the
    analysis types that eliminate constraint equations (`_space.Space`) take them. The nonlinear types (capability
    "contacts") write their equations into the CalculiX deck, which has no such blocks."""
    if "constraints" not in caps or "contacts" in caps:
        raise DiscretizationError(f"analysis {analysis.name!r} ({analysis.type}) cannot take surface springs or point / "
                                  f"surface masses ({', '.join(ctx.blocks.labels)}); static, modal, buckling, model_check, the "
                                  "response analyses and the linear time integrations can")
    for kind in ("K", "M"):
        blk = ctx.blocks.finish(kind)
        if blk is not None:
            arrays.update(blk.to_arrays(f"blk_{kind}_"))
    info["blocks"] = {"labels": list(ctx.blocks.labels)}


def _check_physics(f, physics: str, analysis: Analysis) -> None:
    if f.PHYSICS != physics:
        raise DiscretizationError(f"{f.KIND!r} is a {f.PHYSICS} feature; analysis {analysis.name!r} is {physics}")
