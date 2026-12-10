"""Frame models of the FEAB-Abaqus comparison and their Abaqus input: a plane truss (P1), a 3D hall frame (P2) and a
two-hinged circular arch (P3).

The Abaqus input is made from the frame discretization of FEAB itself (`feab.analyses._frame.build`: the same nodes,
member axes, section values A, Iy, Iz, J, shear areas, supports and loads), so a difference is one of the elements:
- `beam="B32"`: every FEAB element split into `split` quadratic Timoshenko beams B32 (*BEAM GENERAL SECTION with the
  FEAB values, n1 = the FEAB member axis y, so I11 = Iy and I22 = Iz; *TRANSVERSE SHEAR STIFFNESS = G Asy, G Asz);
- `beam="B33"`: one cubic Euler-Bernoulli beam per FEAB element, exact for end loads and uniform member loads, against
  FEAB with `shear` = False (then the two solutions of the same model agree to rounding);
- truss members: T3D2 with the area A.
Member loads: *DLOAD PX / PY / PZ (global force per length, uniform per element; a linear load gets the mean of each
sub-element). Supports: *BOUNDARY of the held components, springs SPRING1. Statics: one perturbation step per case;
modes: *FREQUENCY; buckling: *BUCKLE on the loads of one case. Releases and temperature loads are refused.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from feab.analyses import _frame
from feab.app.session import Session

STEEL = dict(name="S355", E=210000.0, nu=0.3, rho=7.85e-9, alpha=1.2e-5, Re=355.0, Rm=510.0)


# ------------------------------------------------------------------------------------------------ FEAB models
def truss(wd: Path) -> Session:
    """P1: Pratt truss bridge, 6 panels x 3 m, height 2.5 m, in the xz plane; chords CHS 139.7x6.3, posts and
    diagonals CHS 88.9x5, all truss members. Pin at B0, roller at B6, every node held out of plane (uy). Cases: deck load
    60 kN at every inner bottom node; the same on the left half only."""
    s = Session(workdir=Path(wd), in_process=True)
    s.run("add_material", **STEEL)
    nodes, members = [], []
    for i in range(7):
        nodes += [{"name": f"B{i}", "xyz": [3000.0 * i, 0.0, 0.0]}, {"name": f"T{i}", "xyz": [3000.0 * i, 0.0, 2500.0]}]
    for i in range(6):
        members += [{"name": f"bot{i}", "start": f"B{i}", "end": f"B{i + 1}", "section": "Chord", "kind": "truss"},
                    {"name": f"top{i}", "start": f"T{i}", "end": f"T{i + 1}", "section": "Chord", "kind": "truss"},
                    {"name": f"dia{i}", "start": f"T{i}" if i < 3 else f"B{i}", "end": f"B{i + 1}" if i < 3 else f"T{i + 1}",
                     "section": "Web", "kind": "truss"}]
    for i in range(7):
        members.append({"name": f"post{i}", "start": f"B{i}", "end": f"T{i}", "section": "Web", "kind": "truss"})
    s.run("set_frame", nodes=nodes, members=members,
          sections=[{"name": "Chord", "material": "S355", "profile": "CHS 139.7x6.3"},
                    {"name": "Web", "material": "S355", "profile": "CHS 88.9x5"}])
    s.run("add_analysis", name="Statics", type="frame_static")
    s.run("add_support", analysis="Statics", kind="frame_support", node="B0", fixed=["ux", "uy", "uz"])
    s.run("add_support", analysis="Statics", kind="frame_support", node="B6", fixed=["uy", "uz"])
    for i in range(1, 6):
        s.run("add_support", analysis="Statics", kind="frame_support", node=f"B{i}", fixed=["uy"])
    for i in range(7):
        s.run("add_support", analysis="Statics", kind="frame_support", node=f"T{i}", fixed=["uy"])
    for i in range(1, 6):
        s.run("add_load", analysis="Statics", case="Deck", kind="node_load", node=f"B{i}", force=[0.0, 0.0, -60000.0])
    for i in range(1, 4):
        s.run("add_load", analysis="Statics", case="Half", kind="node_load", node=f"B{i}", force=[0.0, 0.0, -60000.0])
    return s


def hall(wd: Path, shear: bool = True) -> Session:
    """P2: steel hall bay 12 x 6 m: two pitched portal frames (HEA 240 columns 6 m, IPE 330 rafters to a ridge at 7 m)
    at y = 0 and 6 m, IPE 160 eaves and ridge beams, X-bracing of CHS 88.9x5 tubes (rigid joints) in the wall x = 0. Column bases
    fixed. Cases: roof 12 N/mm on the rafters, wind 4 N/mm on the columns x = 0, self-weight. Modes (6) and buckling
    of the roof case."""
    s = Session(workdir=Path(wd), in_process=True)
    s.run("add_material", **STEEL)
    nodes, members = [], []
    for k, y in enumerate((0.0, 6000.0)):
        nodes += [{"name": f"A{k}", "xyz": [0.0, y, 0.0]}, {"name": f"B{k}", "xyz": [0.0, y, 6000.0]},
                  {"name": f"C{k}", "xyz": [6000.0, y, 7000.0]}, {"name": f"D{k}", "xyz": [12000.0, y, 6000.0]},
                  {"name": f"E{k}", "xyz": [12000.0, y, 0.0]}]
        members += [{"name": f"col_l{k}", "start": f"A{k}", "end": f"B{k}", "section": "Column"},
                    {"name": f"raf_l{k}", "start": f"B{k}", "end": f"C{k}", "section": "Rafter"},
                    {"name": f"raf_r{k}", "start": f"C{k}", "end": f"D{k}", "section": "Rafter"},
                    {"name": f"col_r{k}", "start": f"E{k}", "end": f"D{k}", "section": "Column"}]
    for p in "BCD":
        members.append({"name": f"long_{p}", "start": f"{p}0", "end": f"{p}1", "section": "Purlin"})
    members += [{"name": "brace1", "start": "A0", "end": "B1", "section": "Brace"},
                {"name": "brace2", "start": "A1", "end": "B0", "section": "Brace"}]
    s.run("set_frame", nodes=nodes, members=members, shear=shear,
          sections=[{"name": "Column", "material": "S355", "profile": "HEA 240"},
                    {"name": "Rafter", "material": "S355", "profile": "IPE 330"},
                    {"name": "Purlin", "material": "S355", "profile": "IPE 160"},
                    {"name": "Brace", "material": "S355", "profile": "CHS 88.9x5"}])
    for name, typ in (("Statics", "frame_static"), ("Modes", "frame_modal"), ("Buckling", "frame_buckling")):
        kw = {"modes": 6} if typ == "frame_modal" else {"modes": 4} if typ == "frame_buckling" else {}
        s.run("add_analysis", name=name, type=typ, **kw)
        for n in ("A0", "A1", "E0", "E1"):
            s.run("add_support", analysis=name, kind="frame_support", node=n)
    for name in ("Statics", "Buckling"):
        for k in (0, 1):
            for m in (f"raf_l{k}", f"raf_r{k}"):
                s.run("add_load", analysis=name, case="Roof", kind="member_load", member=m, q=[0.0, 0.0, -12.0])
    for k in (0, 1):
        s.run("add_load", analysis="Statics", case="Wind", kind="member_load", member=f"col_l{k}", q=[4.0, 0.0, 0.0])
    s.run("add_load", analysis="Statics", case="Self", kind="frame_acceleration", a=[0.0, 0.0, -9810.0])
    return s


def arch(wd: Path) -> Session:
    """P3: two-hinged circular arch, span 20 m, rise 5 m (R = 12.5 m), HEB 300 bending in its plane; 100 kN at the crown
    and 20 N/mm (global, down) on the left half. Statics, 6 modes, buckling of the crown load."""
    s = Session(workdir=Path(wd), in_process=True)
    s.run("add_material", **STEEL)
    s.run("set_frame", nodes=[{"name": "L", "xyz": [0.0, 0.0, 0.0]}, {"name": "K", "xyz": [10000.0, 0.0, 5000.0]},
                              {"name": "P", "xyz": [20000.0, 0.0, 0.0]}],
          sections=[{"name": "Rib", "material": "S355", "profile": "HEB 300"}],
          members=[{"name": "left", "start": "L", "end": "K", "section": "Rib", "through": [2500.0, 0.0, _rise(2500.0)],
                    "arc_up": "radial"},
                   {"name": "right", "start": "K", "end": "P", "section": "Rib", "through": [17500.0, 0.0, _rise(17500.0)],
                    "arc_up": "radial"}])
    for name, typ in (("Statics", "frame_static"), ("Modes", "frame_modal"), ("Buckling", "frame_buckling")):
        kw = {"modes": 6} if typ == "frame_modal" else {"modes": 4} if typ == "frame_buckling" else {}
        s.run("add_analysis", name=name, type=typ, **kw)
        s.run("add_support", analysis=name, kind="frame_support", node="L", fixed=["ux", "uy", "uz", "rx"])
        s.run("add_support", analysis=name, kind="frame_support", node="P", fixed=["ux", "uy", "uz", "rx"])
    for name in ("Statics", "Buckling"):
        s.run("add_load", analysis=name, case="Crown", kind="node_load", node="K", force=[0.0, 0.0, -100000.0])
    s.run("add_load", analysis="Statics", case="Half", kind="member_load", member="left", q=[0.0, 0.0, -20.0])
    return s


def _rise(x: float, L: float = 20000.0, f: float = 5000.0) -> float:
    R = (L * L / 4 + f * f) / (2 * f)
    return f - R + math.sqrt(R * R - (x - L / 2) ** 2)


MODELS = {"truss": truss, "hall": hall, "arch": arch}


# ------------------------------------------------------------------------------------------------ Abaqus input
def _fmt(x: float) -> str:
    return "%.12e" % float(x)


def write_inp(project, analysis, path: Path, beam: str = "B32", split: int = 4, procedure: str = "static",
              modes: int = 6, segments: int | None = None) -> dict:
    """Abaqus input of a frame analysis of `project` (see the module doc). `segments` = FEAB elements per straight
    member (None = one, as frame_static; modal and buckling use their setting 'segments')."""
    sys_, cases = _frame.build(project, analysis, segments)
    fm = sys_.fm
    el = fm.el
    if el.rel.any() and not all(m.kind == "truss" for m in project.frame.members if any(
            el.rel[i].any() for i in fm.member_segs[m.name])):
        raise ValueError("member end releases are not written to the Abaqus input")
    kinds = {m.name: m.kind for m in project.frame.members}
    xyz = [tuple(p) for p in fm.xyz]
    out = ["*HEADING\n", f"FEAB frame {analysis.name} ({beam})\n"]
    elems, sections, dloads = [], [], []
    eid = 0
    sub_of = []                                            # FEAB element -> Abaqus element ids
    for i in range(el.n):
        a, b = int(el.a[i]), int(el.b[i])
        pa, pb = np.array(xyz[a]), np.array(xyz[b])
        truss = kinds[el.member[i]] == "truss"
        ns = 1 if (truss or beam == "B33") else split
        ids = []
        prev = a + 1
        for j in range(ns):
            if j == ns - 1:
                nxt = b + 1
            else:
                xyz.append(tuple(pa + (pb - pa) * (j + 1) / ns))
                nxt = len(xyz)
            eid += 1
            if truss:
                elems.append(("T3D2", eid, (prev, nxt)))
            elif beam == "B32":
                xyz.append(tuple(pa + (pb - pa) * (j + 0.5) / ns))
                elems.append(("B32", eid, (prev, len(xyz), nxt)))
            else:
                elems.append(("B33", eid, (prev, nxt)))
            ids.append(eid)
            prev = nxt
        sub_of.append(ids)
        E, G = el.E[i], el.G[i]
        if truss:
            sections.append(f"*SOLID SECTION, ELSET=E{i + 1}, MATERIAL=M{i + 1}\n{_fmt(el.A[i])}\n"
                            f"*MATERIAL, NAME=M{i + 1}\n*ELASTIC\n{_fmt(E)}, {_fmt(E / (2 * G) - 1)}\n*DENSITY\n{_fmt(el.rho[i])}\n")
        else:
            n1 = el.R[i][1]
            sec = (f"*BEAM GENERAL SECTION, ELSET=E{i + 1}, SECTION=GENERAL, DENSITY={_fmt(el.rho[i])}\n"
                   f"{_fmt(el.A[i])}, {_fmt(el.Iy[i])}, 0., {_fmt(el.Iz[i])}, {_fmt(el.J[i])}\n"
                   f"{_fmt(n1[0])}, {_fmt(n1[1])}, {_fmt(n1[2])}\n{_fmt(E)}, {_fmt(G)}\n")
            if beam == "B32" and math.isfinite(el.Asy[i]):
                sec += f"*TRANSVERSE SHEAR STIFFNESS\n{_fmt(G * el.Asz[i])}, {_fmt(G * el.Asy[i])}\n"
            sections.append(sec)
    out.append("*NODE, NSET=NALL\n" + "".join(f"{k + 1}, {_fmt(x)}, {_fmt(y)}, {_fmt(z)}\n" for k, (x, y, z) in enumerate(xyz)))
    for typ in ("B32", "B33", "T3D2"):
        rows = [e for e in elems if e[0] == typ]
        if rows:
            out.append(f"*ELEMENT, TYPE={typ}, ELSET=ALL_{typ}\n" + "".join(f"{e[1]}, " + ", ".join(map(str, e[2])) + "\n" for e in rows))
    for i, ids in enumerate(sub_of):
        out.append(f"*ELSET, ELSET=E{i + 1}\n" + "".join(f"{x}\n" for x in ids))
    out += sections
    held = np.nonzero(sys_.fixed)[0]
    truss_only = _truss_only_nodes(fm, kinds)
    bc = [f"{d // 6 + 1}, {d % 6 + 1}, {d % 6 + 1}\n" for d in held if not (d // 6 in truss_only and d % 6 >= 3)]
    spr = np.nonzero(sys_.ks)[0]
    for d in spr:
        eid += 1
        out.append(f"*ELEMENT, TYPE=SPRING1, ELSET=K{eid}\n{eid}, {d // 6 + 1}\n*SPRING, ELSET=K{eid}\n{d % 6 + 1}\n"
                   f"{_fmt(sys_.ks[d])}\n")
    bcs = "*BOUNDARY\n" + "".join(bc) if bc else ""

    def loads(ld) -> str:
        if np.any(ld.eps) or np.any(ld.kz) or np.any(ld.ky):
            raise ValueError("temperature loads are not written to the Abaqus input")
        cl = [f"{j + 1}, {c + 1}, {_fmt(ld.Fn[j, c])}\n" for j in range(len(fm.xyz)) for c in range(6) if ld.Fn[j, c] != 0.0]
        dl = []
        for i, ids in enumerate(sub_of):
            qa, qb = ld.qa[i], ld.qb[i]
            if not (np.any(qa) or np.any(qb)):
                continue
            ns = len(ids)
            for j, e in enumerate(ids):
                q = qa + (qb - qa) * (j + 0.5) / ns
                dl += [f"{e}, P{'XYZ'[c]}, {_fmt(q[c])}\n" for c in range(3) if q[c] != 0.0]
        return ("*CLOAD\n" + "".join(cl) if cl else "") + ("*DLOAD\n" + "".join(dl) if dl else "")

    if procedure == "static":
        for k, (name, ld) in enumerate(cases):
            out.append(f"** case {name}\n*STEP, NAME=CASE{k + 1}, PERTURBATION\n*STATIC\n{bcs}{loads(ld)}"
                       "*OUTPUT, FIELD\n*NODE OUTPUT\nU, UR, RF, RM\n*ELEMENT OUTPUT\nSF, SM\n*END STEP\n")
    elif procedure == "modal":
        out.append(f"*STEP, NAME=MODES, PERTURBATION\n*FREQUENCY, EIGENSOLVER=LANCZOS, NORMALIZATION=MASS\n{int(modes)},\n{bcs}"
                   "*OUTPUT, FIELD\n*NODE OUTPUT\nU, UR\n*END STEP\n")
    elif procedure == "buckle":
        name, ld = cases[0]
        out.append(f"** buckling of case {name}\n*STEP, NAME=BUCKLE, PERTURBATION\n*BUCKLE, EIGENSOLVER=LANCZOS\n{int(modes)},\n"
                   f"{bcs}{loads(ld)}*OUTPUT, FIELD\n*NODE OUTPUT\nU, UR\n*END STEP\n")
    Path(path).write_text("".join(out), encoding="ascii", newline="\n")
    return {"nodes": len(xyz), "system_nodes": len(fm.xyz), "elements": eid, "cases": [c[0] for c in cases],
            "sub_of": sub_of, "node_names": [fm.node_name(j) for j in range(len(fm.xyz))]}


def _truss_only_nodes(fm, kinds) -> set:
    """System nodes that only truss members reach (T3D2 has no rotations there: their rotation supports are dropped)."""
    el = fm.el
    beam_nodes = {int(n) for i in range(el.n) if kinds[el.member[i]] != "truss" for n in (el.a[i], el.b[i])}
    return {j for j in range(len(fm.xyz)) if j not in beam_nodes}
