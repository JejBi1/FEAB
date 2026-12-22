"""Session commands of the Nastran cross-check: `export_bdf` and `compare_op2`. FEAB loads this module through the entry
point group `feab.modules` (`feab.app.extensions`) when the package feab-nastran is installed; every front end (window,
MCP server, command line) then has the commands. The cross-check code is imported inside the commands, so the start of
FEAB (the MCP server) stays light."""
from __future__ import annotations

import hashlib
import shutil
from pathlib import Path

from feab.app.session import CommandError, Session, command, on_snapshot


SOL = {"static": "static", "modal": "modal", "shell_static": "static", "shell_modal": "modal",   # type -> solution
       "harmonic": "frequency", "random_vibration": "random"}


def _model(self: Session, analysis: str, cmd: str, solve: bool):
    """(analysis, discrete model, own results or None) of a static / modal / harmonic analysis (a harmonic one with its
    modal basis: the linked sources are solved first)."""
    a = self.project.analysis(analysis)
    if a.type not in SOL:
        raise CommandError(f"{cmd}: no Nastran export / comparison for {a.type!r} yet ({', '.join(SOL)})")
    if a.links and SOL[a.type] not in ("frequency", "random"):
        raise CommandError(f"{cmd}: an analysis with linked inputs (prestress) is not exported yet")
    return a, *self.discrete_model(analysis, solve)


def _tables_used(self: Session, analysis: str, dm) -> bool:
    """The temperature tables of the materials change the model: a temperature change, or the setting material_temperature
    of the analysis or of its sources. A table alone (no temperature anywhere) leaves the constants of the material."""
    if not dm.info.get("temperature_tables"):
        return False
    chain = (self.project.analysis(n) for n in self.solve_order(analysis))
    return "T_ref" in dm.arrays or any(str(a.settings.get("material_temperature", "")).strip() for a in chain)


@command
@on_snapshot
def export_bdf(self: Session, analysis: str, path: str, modes: int = 0, grid_forces: bool = False) -> dict:
    """Write the discrete model of a static (SOL 101) or modal (SOL 103) analysis, solid or shell (shell_static,
    shell_modal), of a harmonic analysis (SOL 111 modal / SOL 108 direct, at the FEAB frequencies, base excitation as
    its inertia load) or of a random vibration (SOL 111 transfer functions per random_base, RANDPS / TABRND1), as a
    Nastran bulk data file for NX / Simcenter Nastran, MSC Nastran or MYSTRAN (solids only): the same
    nodes, tet10 / tri6 elements (CTETRA / CTRIA6 with PSHELL or PCOMP), materials, supports, consistent nodal forces
    (and moments) and temperatures as the own solution (GRID = node + 1, element = element + 1, units mm t s N MPa). `modes`
    of a modal analysis: 0 = its setting, plus 6 for a free body (rigid-body modes); `grid_forces` = GPFORCE output (the
    section forces of compare_op2). The deck asks for the mass properties (PARAM GRDPNT 0). Returns what was written."""
    import feab_nastran as nastran
    a, dm, _ = _model(self, analysis, "export_bdf", solve=False)
    for used, what in ((_tables_used(self, analysis, dm), "temperature-dependent materials"),
                       (bool(dm.info.get("contacts")), "contacts")):
        if used:                                               # the deck would hold another model without a word
            raise CommandError(f"export_bdf: not written to the bulk data file yet: {what}")
    if SOL[a.type] == "modal" and modes <= 0:
        modes = int(float(a.settings.get("modes", 10))) + (0 if dm.fixed.any() else 6)
    p = Path(path)
    p = (p if p.is_absolute() else self.base / p).resolve()
    p.parent.mkdir(parents=True, exist_ok=True)
    try:
        if SOL[a.type] in ("frequency", "random"):
            from feab.analyses import harmonic, random_vibration
            from feab_nastran.response import write_frequency_bdf
            grid = (harmonic if SOL[a.type] == "frequency" else random_vibration).frequency_grid(dm)
            return write_frequency_bdf(dm, p, grid, title=a.name)
        return nastran.write_bdf(dm, p, SOL[a.type], modes=max(int(modes), 1), title=a.name, grid_forces=bool(grid_forces))
    except nastran.BdfError as e:
        raise CommandError(f"export_bdf: {e}") from None


@command
@on_snapshot
def compare_op2(self: Session, analysis: str, path: str = "", mode: str = "nx", tol: dict | None = None,
                keep_files: bool = False, sections: list[dict] | None = None) -> dict:
    """Compare the own results of a static, modal (solid or shell) or harmonic analysis with Nastran results in an OP2 file (NX /
    Simcenter Nastran, MSC, MYSTRAN; needs the package pyNastran): displacements, support reactions, frequencies, MAC
    matrix with mode pairing, harmonic curves and envelopes of the displacement and absolute acceleration, random RMS
    of the displacement and absolute acceleration (integrated from the transfer functions as FEAB does); stresses
    informative only. The same mesh (an exported BDF) is matched by GRID id or by
    coordinates, another mesh (solids) by interpolation to its grids. `path` '' = export the BDF, run MYSTRAN
    (FEAB_MYSTRAN, tools/mystran, PATH) and compare its OP2 (solids only: MYSTRAN has no CTRIA6). `mode` 'nx' | 'msc'
    (pyNastran reader), `tol` = limits of the verdict. The mass properties (mass, CG, inertia about the origin) are
    compared when the OP2 has the grid point weight table (PARAM GRDPNT). `sections` = [{name, point, normal, parts}]
    (as section_force) of a static solid analysis: the section forces against the Nastran grid point forces of the same
    mesh (GPFORCE: written into the MYSTRAN deck; an external OP2 needs it, export_bdf grid_forces=true)."""
    import feab_nastran as nastran
    if not path and SOL.get(self.project.analysis(analysis).type) in ("frequency", "random"):
        raise CommandError("compare_op2: MYSTRAN has no frequency response: export the deck (export_bdf), run it in NX or "
                           "MSC Nastran and give its OP2 as `path`")
    if not path and self.project.analysis(analysis).type.startswith("shell_"):
        raise CommandError("compare_op2: MYSTRAN has no CTRIA6 shell element: export the deck (export_bdf), run it in NX "
                           "or MSC Nastran and give its OP2 as `path`")
    a, dm, own = _model(self, analysis, "compare_op2", solve=True)
    mesh, cuts = None, None
    if sections:
        if a.type != "static":
            raise CommandError("compare_op2: section forces are compared for a static solid analysis")
        mesh = self._mesh_for(a.mesh)
        try:
            cuts = [{"name": sd.get("name", ""), "point": sd["point"], "normal": sd.get("normal"),
                     "parts": [mesh.part_index(x) for x in sd.get("parts") or []]} for sd in sections]
        except (KeyError, ValueError, TypeError, AttributeError, RuntimeError) as e:
            raise CommandError(f"compare_op2: a section needs a point, a normal and / or parts ({e})") from None
    try:
        if path:
            p = Path(path)
            op = nastran.read_op2(p if p.is_absolute() else self.base / p, mode=mode)
            return nastran.compare(dm, own, SOL[a.type], op, tol, mesh, cuts)
        if a.type == "modal" and not dm.supported:
            raise CommandError("compare_op2: MYSTRAN 19.0 gives wrong modes of a free body (measured: a spurious 689 Hz "
                               "mode and missing elastic ones on a free tet10 bar); compare the OP2 of NX or MSC Nastran "
                               "(`path`) or a supported model")
        wd = self.workdir / f"mystran_{hashlib.sha256(a.name.encode()).hexdigest()[:8]}"
        shutil.rmtree(wd, ignore_errors=True)
        wd.mkdir(parents=True)
        try:
            modes = len(own.frequencies) if a.type == "modal" else 0
            nastran.write_bdf(dm, wd / "feab.bdf", a.type, modes=max(modes, 1), title=a.name, grid_forces=bool(cuts))
            run = nastran.run_mystran(wd / "feab.bdf")
            from feab_nastran.comparison import MYSTRAN_COUPMASS
            out = nastran.compare(dm, own, a.type, nastran.read_op2(run["op2"], mode=mode), tol, mesh, cuts,
                                  MYSTRAN_COUPMASS if a.type == "modal" else "")
            out["mystran"] = {"exe": run["exe"], "seconds": run["seconds"]}
            if keep_files:
                out["workdir"] = str(wd)
            return out
        finally:
            if not keep_files:
                shutil.rmtree(wd, ignore_errors=True)
    except (nastran.BdfError, nastran.Op2Error, nastran.MystranError) as e:
        raise CommandError(f"compare_op2: {e}") from None
