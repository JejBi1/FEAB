"""CalculiX input decks out of FEAB and CalculiX results into FEAB: `export_calculix` writes the deck of a nonlinear_static
(or static) analysis exactly as the solver writes it, with a map of the node numbers and the reference points;
`import_calculix` reads the .frd / .dat of a ccx run of such a deck (changed by hand, run outside FEAB) as the result of
the analysis, so the probes, paths, hot spots and the window show it.

Node numbers: FEAB node i = ccx node i + 1; the extra nodes of the rigid faces follow the mesh nodes, two per reference
point (REF = displacements, ROT = rotations as the displacements of the second node), as `feab.backends.calculix.constraints`
writes them. The map file `<deck>.feabmap.json` lists them with their selection and point.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from feab.app.session import CommandError, Session, command, on_snapshot

EXPORTS = ("nonlinear_static", "static")
MAP_SUFFIX = ".feabmap.json"


def _deck_model(self: Session, analysis: str, cmd: str):
    """(analysis, discrete model with the settings of a nonlinear_static deck, deck plan) of an analysis; the sources (an
    imperfection from a buckling analysis) are solved first, as in the solution."""
    from feab.analyses import TYPES
    from feab.analyses import nonlinear_static as nls
    from feab.model.project import material_data
    a = self.project.analysis(analysis)
    if a.type not in EXPORTS:
        raise CommandError(f"{cmd}: {analysis!r} is a {a.type} analysis; a CalculiX deck is written for {', '.join(EXPORTS)}")
    for name in self.solve_order(analysis)[:-1]:
        self._solve_one(name)
    mod = TYPES[a.type]
    if a.type == "static":                          # the linear cases as steps of a linear deck (no plasticity, no NLGEOM)
        settings = {**nls.SETTINGS, "plasticity": 0.0, "nlgeom": 0.0, "initial_increment": 1.0, "max_increment": 1.0}
        dm = self._built(a, mod, None, {**mod.SETTINGS, **a.settings})
        dm.info["settings"] = settings
    else:
        dm = self._discrete(a)
    dm.info["material_data"] = {nm: material_data(self.project.material(nm)) for nm in dm.info["materials"]}
    try:
        plan = nls.deck_plan(dm)
    except ValueError as e:
        raise CommandError(f"{cmd}: {e}") from None
    return a, dm, plan


def reference_nodes(dm) -> list[dict]:
    """The reference points of the rigid faces with their ccx node numbers (REF, ROT) and held components."""
    n = len(dm.nodes)
    held = np.asarray(dm.arrays.get("con_extra_fixed", np.zeros(0, bool)), bool)
    out = []
    for rp in dm.info.get("reference_points", []):
        pr = int(rp["pair"])
        dofs = 6 * pr + np.arange(6)
        names = ("ux", "uy", "uz", "rx", "ry", "rz")
        out.append({"selection": rp["selection"], "point": rp["point"], "ref_node": n + 2 * pr + 1, "rot_node": n + 2 * pr + 2,
                    "held": [nm for nm, d in zip(names, dofs) if d < len(held) and held[d]]})
    return out


@command(tet10=True)
@on_snapshot
def export_calculix(self: Session, analysis: str, path: str) -> dict:
    """Write the CalculiX input deck (.inp) of a nonlinear_static analysis (or of a static one: its load cases as linear
    steps) as FEAB runs it: nodes, C3D10 elements, materials with their plastic / hyperelastic / creep cards, the rigid
    faces of remote loads and supports and the bolts as *EQUATION to reference nodes, contact pairs, one *STEP per entry of
    the setting sequence (*BOUNDARY / *CLOAD with OP=NEW, the values of remote_displacement per step), *NODE PRINT U, RF
    and *EL FILE S. Writes also `<deck>.feabmap.json`: the node numbering (FEAB index + 1), the steps with their end
    times and the reference points with their REF / ROT node numbers. Run it with `ccx -i <deck without .inp>`; read the
    result back with import_calculix. A preloaded bolt is written as the preload step (a force step)."""
    from feab.backends.calculix import nonlinear as ccxnl
    from feab.backends.calculix.deck import DeckError
    a, dm, pl = _deck_model(self, analysis, "export_calculix")
    out = Path(path)
    if out.suffix.lower() != ".inp":
        out = out.with_suffix(".inp")
    out.parent.mkdir(parents=True, exist_ok=True)
    try:
        info = ccxnl.write_nonlinear_deck(pl["deck_dm"], out, pl["seq"], pl["tables"], title=f"FEAB {a.name}", **pl["opts"])
    except DeckError as e:
        raise CommandError(f"export_calculix: {e}") from None
    info.pop("_plan", None)
    refs = reference_nodes(dm)
    steps = [{"name": nm, "case": dm.case_names[k] if k >= 0 else None, "factor": f, "end_time": t}
             for nm, (k, f), t in zip(pl["snames"], pl["seq"], info["step_end_times"])]
    mp = {"analysis": a.name, "type": a.type, "deck": out.name, "nodes": len(dm.nodes), "node_numbering": "FEAB index + 1",
          "steps": steps, "reference_points": refs, "nlgeom": bool(pl["opts"]["nlgeom"])}
    mpath = out.with_name(out.stem + MAP_SUFFIX)
    mpath.write_text(json.dumps(mp, indent=1), encoding="utf-8")
    return {"deck": str(out), "map": str(mpath), "run": f"ccx -i {out.stem}  (in {out.parent})", "steps": steps,
            "reference_points": refs, "nodes": info["nodes"], "elements": info["elements"], "nlgeom": info["nlgeom"],
            "constraints": info["constraints"], "contacts": len(info.get("contacts") or []), "warnings": pl["notes"]}


def _frames(frd_path: Path, dat_path: Path | None, n: int):
    """Times, displacements (n, 3, k), stresses (n, 6, k), PEEQ (n, k) or None, reaction forces (n, 3, k) or None, and the
    .dat histories {kind: [(time, ids, values)]} of a ccx result; the frames = the times of the stress blocks of the .frd."""
    from feab.backends.calculix import frd
    from feab.backends.calculix.check import CCX_TO_FEAB_S
    with frd.FrdFile(frd_path) as f:
        refs = list(f.refs)
        stress = [f.read(r) for r in refs if r.name == "STRESS"]
        disp = [f.read(r) for r in refs if r.name == "DISP"]
        pe = [f.read(r) for r in refs if r.name == "PE"]
        forc = [f.read(r) for r in refs if r.name == "FORC"]
    if not stress:
        raise CommandError(f"import_calculix: no STRESS block in {frd_path} (the deck needs *EL FILE with S, or *NODE FILE S)")
    dat = frd.read_dat_blocks(dat_path) if dat_path is not None and dat_path.is_file() else {"displacements": [], "forces": []}
    times = [b.time for b in stress]

    def at(blocks_, t, get_time):
        """The last block at time t (a .dat may print several sets at one time: the one with the most nodes)."""
        hits = [b for b in blocks_ if abs(get_time(b) - t) <= 1e-9 * max(1.0, abs(t))]
        if not hits:
            return None
        return max(hits, key=lambda b: len(b.node_ids) if hasattr(b, "node_ids") else len(b[1]))
    k = len(times)
    U, S, RF = np.zeros((n, 3, k)), np.zeros((n, 6, k)), np.zeros((n, 3, k))
    PE = np.zeros((n, k)) if pe else None
    have_rf = True
    for j, t in enumerate(times):
        S[:, :, j] = frd.nodal(stress[j], n, 6)[:, CCX_TO_FEAB_S]
        d = at(dat["displacements"], t, lambda b: b[0]) or at(disp, t, lambda b: b.time)
        if d is None:
            raise CommandError(f"import_calculix: no displacements at the time {t:g} (*NODE PRINT U to the .dat or *NODE FILE U)")
        U[:, :, j] = frd.nodal(d, n, 3)
        r = at(dat["forces"], t, lambda b: b[0]) or at(forc, t, lambda b: b.time)
        if r is None:
            have_rf = False
        else:
            RF[:, :, j] = frd.nodal(r, n, 3)
        if PE is not None:
            p = at(pe, t, lambda b: b.time)
            if p is not None:
                PE[:, j] = frd.nodal(p, n, 1)[:, 0]
    return times, U, S, PE, RF if have_rf else None, dat


def _history(dat: dict, refs: list[dict]) -> dict:
    """Per reference point the .dat values of its REF / ROT nodes at every printed time: U, UR (the ROT node), RF, RM."""
    out = {}
    for rp in refs:
        rows = {}
        for kind, (a, b) in (("displacements", ("U", "UR")), ("forces", ("RF", "RM"))):
            for t, ids, vals in dat.get(kind, []):
                for key, node in ((a, rp["ref_node"]), (b, rp["rot_node"])):
                    hit = np.flatnonzero(ids == node)
                    if len(hit):
                        rows.setdefault(round(float(t), 12), {})[key] = [float(x) for x in vals[hit[0]]]
        if rows:
            out[f"{rp['selection']} @ ({', '.join(f'{c:g}' for c in rp['point'])})"] = [
                {"time": t, **v} for t, v in sorted(rows.items())]
    return out


@command(tet10=True)
@on_snapshot
def import_calculix(self: Session, analysis: str, path: str, check_nodes: bool = True) -> dict:
    """Read the result of a CalculiX run (an .frd and the .dat beside it) as the result of a nonlinear_static (or static)
    analysis: one result 'case' per time of a stress block of the .frd (the end of a step, the *TIME POINTS or every
    increment), U and RF from the .dat (*NODE PRINT, 7 digits) or else the .frd (DISP, FORC), S and PEEQ from the .frd.
    The mesh must be the one FEAB exported (export_calculix: node i of FEAB = ccx node i + 1); `check_nodes` compares the
    coordinates of the .frd with the mesh (the extra nodes of the reference points are skipped). The reference points of
    the map file `<deck>.feabmap.json` (if it is beside the .frd) get their history in info['reference_history']: U, UR
    (rotations), RF, RM at every printed time. The result replaces the solution of the analysis until its inputs change;
    the equilibrium is not checked (the loads of the external run are unknown)."""
    from feab.analyses.nonlinear_static import NonlinearResults
    from feab.backends.calculix import frd
    from feab.kernel.recovery import von_mises
    from feab.post import support_reactions
    a = self.project.analysis(analysis)
    if a.type not in EXPORTS:
        raise CommandError(f"import_calculix: {analysis!r} is a {a.type} analysis; results are read for {', '.join(EXPORTS)}")
    p = Path(path)
    if p.suffix.lower() != ".frd":
        p = p.with_suffix(".frd")
    if not p.is_file():
        raise CommandError(f"import_calculix: no file {p}")
    mesh = self._mesh_for(a.mesh)
    n = len(mesh.nodes)
    ids, xyz = frd.read_nodes(p)
    if len(ids) < n or not np.array_equal(ids[:n], np.arange(1, n + 1)):
        raise CommandError(f"import_calculix: the .frd has {len(ids)} nodes numbered {ids[:1].tolist()}...; the mesh of "
                           f"{analysis!r} has {n} (FEAB node i = ccx node i + 1): not the deck of this mesh")
    dev = float(np.abs(xyz[:n] - mesh.nodes).max()) if n else 0.0
    size = float(np.ptp(mesh.nodes, axis=0).max()) if n else 1.0
    if check_nodes and dev > 1e-5 * size:
        raise CommandError(f"import_calculix: the node coordinates differ from the mesh by up to {dev:.3g} mm (limit "
                           f"{1e-5 * size:.3g}): another mesh or an imperfect geometry (check_nodes = false to accept it)")
    dat = p.with_suffix(".dat")
    times, U, S, PE, RF, dat_blocks = _frames(p, dat, n)
    names = [f"t = {t:g}" for t in times]
    mpath = p.with_name(p.stem + MAP_SUFFIX)
    mp = json.loads(mpath.read_text(encoding="utf-8")) if mpath.is_file() else {}
    if mp.get("nodes") not in (None, n):
        raise CommandError(f"import_calculix: the map {mpath.name} is of a mesh with {mp['nodes']} nodes, this one has {n}")
    steps = mp.get("steps") or []
    for j, t in enumerate(times):                          # name a frame by its step when the map has the end times
        for s in steps:
            if abs(t - float(s["end_time"])) <= 1e-9 * max(1.0, t):
                names[j] = f"{s['name']} (t = {t:g})"
    dm = self._discrete(a)
    reactions = {}
    for j, nm in enumerate(names):
        reactions[nm] = support_reactions(dm, RF[:, :, j].ravel()) if RF is not None else {}
    info = {"backend": "calculix (imported)", "imported": {"frd": str(p), "dat": str(dat) if dat.is_file() else None,
                                                          "map": str(mpath) if mp else None, "frames": len(times),
                                                          "times": times, "max_node_deviation_mm": dev},
            "dof": 3 * n, "note": "imported from an external CalculiX run: the equilibrium is not checked",
            **{k: v for k, v in dm.info.items() if k not in ("settings", "material_data")}}
    refs = mp.get("reference_points") or []
    if refs:
        info["reference_history"] = _history(dat_blocks, refs)
    res = NonlinearResults(names, U, S, von_mises(S), reactions, {nm: 0.0 for nm in names}, info, None, PE)
    self._results[a.name] = (self._result_key(a), res)
    self._failed.pop(a.name, None)
    return {"analysis": a.name, "frames": len(times), "cases": names, "max_u_mm": float(np.linalg.norm(U, axis=1).max()),
            "max_von_mises_MPa": float(res.vm.max()), "reference_history": {k: len(v) for k, v in info.get("reference_history", {}).items()},
            "max_node_deviation_mm": dev}
