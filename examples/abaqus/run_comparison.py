"""FEAB against Abaqus 6.14 on the models of this folder: solids on the same mesh (the solver and the post-processing),
the circumferential crack (FEAB handbook K on the uncracked bar against the Abaqus contour integral on the cracked mesh)
and the frames (the same discretization, Abaqus B32 / B33 / T3D2).

    .venv\\Scripts\\python examples\\abaqus\\run_comparison.py [solids] [crack] [frames] [--cpus N]

Work files in .scratch/abq/run (input, odb, logs); the numbers in examples/abaqus/results/<part>.json. Needs a licensed
Abaqus (the command `abaqus` in PATH or FEAB_ABAQUS) and the module feab-abaqus (pip install -e modules/feab-abaqus).
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))

import crack_bar  # noqa: E402
import frames as FR  # noqa: E402
import geometry  # noqa: E402
import models as M  # noqa: E402
from feab.app.results_api import locate_point  # noqa: E402
from feab.kernel.recovery import von_mises  # noqa: E402
from feab_abaqus import comparison as C  # noqa: E402
from feab_abaqus.run import read_odb, run_job  # noqa: E402

WORK = ROOT / ".scratch" / "abq" / "run"
OUT = HERE / "results"
SOLVER = "abaqus"
SIZES = {"bracket_l": (4.0, 2.0), "bracket_rib": (4.0, 2.0), "shaft_stepped": (3.0, 2.0), "heatsink": (2.0,)}
CPUS = 4


def principal_max(S: np.ndarray) -> np.ndarray:
    T = np.zeros((len(S), 3, 3))
    T[:, 0, 0], T[:, 1, 1], T[:, 2, 2] = S[:, 0], S[:, 1], S[:, 2]
    T[:, 0, 1] = T[:, 1, 0] = S[:, 3]
    T[:, 0, 2] = T[:, 2, 0] = S[:, 4]
    T[:, 1, 2] = T[:, 2, 1] = S[:, 5]
    return np.linalg.eigvalsh(T)[:, -1]


def rel(a: float, b: float) -> float:
    return (a - b) / abs(b) if b else float("nan")


def selection_nodes(s, mesh, name: str) -> np.ndarray:
    sel = next(x for x in s.project.selections if x.name == name)
    tris = mesh.tris[np.isin(mesh.tri_face, list(sel.faces))]
    return np.unique(tris)


# ------------------------------------------------------------------------------------------------ solids, same mesh
def solid(name: str, size: float) -> dict:
    wd = WORK / SOLVER / name / f"h{size:g}"
    step = WORK / "geometry" / f"{name}.step"
    s, pts = M.MODELS[name](wd / "feab", step, size)
    out = {"model": name, "size_mm": size, "analyses": {}}
    for a in s.project.analyses:
        t0 = time.perf_counter()
        s.run("solve", analysis=a.name)
        t_feab = time.perf_counter() - t0
        own = s.results(a.name)
        dm = s._discrete(a)
        mesh = s.cached_mesh(a.mesh)
        row = {"type": a.type, "nodes": int(len(dm.nodes)), "elements": int(len(dm.tets)), "feab_s": t_feab}
        if a.type == "static":
            abq = C.solve_static(dm, wd / f"abq_{a.name}", title=a.name, cpus=CPUS)
            row["compare"] = C.compare_static(own, abq, dm)
            row["ref_s"] = abq.info["run"].get("seconds", 0.0)
            row["points"] = {}
            for pn, p in pts.items():
                if pn == "regions":
                    continue
                nodes, w, _ = locate_point(mesh, p)
                row["points"][pn] = {c: {"feab_U": (w @ own.U[nodes, :, k]).tolist(), "ref_U": (w @ abq.U[nodes, :, k]).tolist(),
                                         "feab_vm": float(w @ own.vm[nodes, k]), "ref_vm": float(w @ abq.vm[nodes, k])}
                                     for k, c in enumerate(own.case_names)}
            row["regions"] = {}
            for rn, sel in pts.get("regions", {}).items():
                nn = selection_nodes(s, mesh, sel)
                row["regions"][rn] = {c: {"feab_vm_max": float(own.vm[nn, k].max()), "ref_vm_max": float(abq.vm[nn, k].max()),
                                          "feab_s1_max": float(principal_max(own.S[nn, :, k]).max()),
                                          "ref_s1_max": float(principal_max(abq.S[nn, :, k]).max())}
                                      for k, c in enumerate(own.case_names)}
        elif a.type == "modal":
            abq = C.solve_modal(dm, wd / f"abq_{a.name}", len(own.frequencies), title=a.name, cpus=CPUS)
            row["compare"] = C.compare_modal(own, abq)
            row["ref_s"] = abq.info["run"].get("seconds", 0.0)
        else:
            tr = None
            if a.type == "transient_heat":
                st = a.settings
                tr = {"dt": float(st["dt"]), "end": float(st["end_time"]), "T0": float(st["initial_temperature"])}
            abq = C.solve_heat(dm, wd / f"abq_{a.name}", title=a.name, transient=tr, cpus=CPUS)
            row["compare"] = C.compare_heat(own, abq)
            row["ref_s"] = abq["info"]["run"]["seconds"]
            row["points"] = {}
            for pn, p in pts.items():
                nodes, w, _ = locate_point(mesh, p)
                if tr is None:
                    row["points"][pn] = {"feab_T": float(w @ own.T[nodes, -1, 0]), "ref_T": float(w @ abq["T"][nodes, -1, 0])}
                else:
                    ta = np.asarray(abq["times"])
                    row["points"][pn] = {"times": own.times.tolist(), "feab_T": (w @ own.T[nodes, :, 0]).tolist(),
                                         "ref_times": ta.tolist(), "ref_T": (w @ abq["T"][nodes, :, 0]).tolist()}
            row["heat_W"] = own.heat
        out["analyses"][a.name] = row
        print(f"  {name} h={size:g} {a.name}: agrees={row['compare']['agrees']} worst={row['compare']['worst']}", flush=True)
    return out


def solids(names=None) -> dict:
    for n, fn in geometry.MODELS.items():
        fn(WORK / "geometry" / f"{n}.step")
    res = {}
    for name in names or M.MODELS:
        res[name] = [solid(name, h) for h in SIZES[name]]
        _save(f"solid_{name}", res[name])
    return res


# ------------------------------------------------------------------------------------------------ crack
def crack(depths=(4.0, 8.0)) -> dict:
    from feab.app.session import Session
    R, out = 20.0, {"depths": {}}
    s = Session(workdir=WORK / "crack" / "feab", in_process=True)
    s.run("set_geometry", kind="step", path=str(geometry.bar(WORK / "geometry" / "bar.step")))
    s.run("set_mesh", size=2.0)
    s.run("add_material", **M.STEEL)
    s.run("add_selection", name="Root", faces=M.faces(s, lambda f: abs(f["centroid"][2]) < 1e-6))
    s.run("add_selection", name="End", faces=M.faces(s, lambda f: abs(f["centroid"][2] - 200) < 1e-6))
    s.run("add_analysis", name="Static", type="static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Root")
    s.run("add_load", analysis="Static", case="TENSION", kind="remote_force", selection="End", F=[0, 0, 100 * math.pi * R * R],
          M=[0, 0, 0], point=[0, 0, 200], behavior="deformable")
    s.run("add_load", analysis="Static", case="BENDING", kind="remote_force", selection="End", F=[0, 0, 0],
          M=[0, 100 * math.pi * R ** 3 / 4, 0], point=[0, 0, 200], behavior="deformable")
    s.run("solve", analysis="Static")
    for a in depths:
        row = {}
        for case in ("TENSION", "BENDING"):
            r = s.run("crack_assessment", analysis="Static", case=case, start=[-R, 0, 100], end=[R, 0, 100], normal=[0, 0, 1],
                      K_mat=100.0, a=a, c=a, geometry="bar", crack="circumferential", Re=355.0, Rm=510.0)
            row[case] = {"feab_K": r["K_deepest"], "sigma_m": r["sigma_m"], "sigma_b": r["sigma_b"]}
        wd = WORK / SOLVER / "crack" / f"a{a:g}"
        wd.mkdir(parents=True, exist_ok=True)
        if SOLVER == "calculix":
            import ccx_reference as X
            res = X.run_crack(wd, a, cpus=CPUS)
            m = crack_bar.mesh(a)
            for (case, _, _), U in zip(crack_bar.CASES, res["U"]):
                # theta = 0 is x = +R: the tension side of the bending traction sb x / R (tension: the same everywhere)
                k = X.k_from_opening(m, U, 0.0, crack_bar.BAR["E"], crack_bar.BAR["nu"])
                kpi = X.k_from_opening(m, U, math.pi, crack_bar.BAR["E"], crack_bar.BAR["nu"])
                row[case].update({"ref_K": k["K"] / math.sqrt(1000.0), "ref_K_theta_pi": kpi["K"] / math.sqrt(1000.0),
                                  "ref_method": "crack-face opening, linear fit to r = 0", "ref_fit_points": k["points"],
                                  "ref_s": res["run"]["seconds"]})
        else:
            info = crack_bar.write_inp(wd / "bar.inp", a)
            run = run_job(wd, "bar", cpus=CPUS)
            K = crack_bar.read_k(wd / "bar.dat")
            th = np.array(info["theta"])
            for (case, _, _), (step, rows) in zip(crack_bar.CASES, K.items()):
                Kc = np.array(rows) / math.sqrt(1000.0)                 # (front nodes, contours) MPa sqrt(m)
                conv = Kc[:, 2:].mean(axis=1)                           # contours 3.. (the first ones carry the tip error)
                i0 = int(np.argmin(np.abs(th)))                         # x = +R: the tension side of sb x / R
                row[case].update({"ref_K_contours_theta0": Kc[i0].tolist(), "ref_K": float(conv[i0]),
                                  "ref_K_front_min": float(conv.min()), "ref_K_front_max": float(conv.max()),
                                  "ref_s": run["seconds"]})
        out["depths"][str(a)] = row
        print(f"  crack a={a:g}: {json.dumps({c: (round(v['feab_K'], 3), round(v['ref_K'], 3)) for c, v in row.items()})}",
              flush=True)
    _save("crack", out)
    return out


# ------------------------------------------------------------------------------------------------ frames
def frame_run(name: str, s, a, beam: str, split: int) -> dict:
    proc = {"frame_static": "static", "frame_modal": "modal", "frame_buckling": "buckle"}[a.type]
    seg = None if proc == "static" else int(float(a.settings.get("segments", 8)))
    wd = WORK / SOLVER / "frames" / f"{name}_{a.name}_{beam}"
    wd.mkdir(parents=True, exist_ok=True)
    info = FR.write_inp(s.project, a, wd / "frame.inp", beam=beam, split=split, procedure=proc,
                        modes=int(float(a.settings.get("modes", 6))), segments=seg)
    if SOLVER == "calculix":
        r, run = _ccx_frame(wd, info, len(s.results(a.name).case_names))
    else:
        run = run_job(wd, "frame", cpus=1)
        r = read_odb(wd, "frame")
    own = s.results(a.name)
    nj = info["system_nodes"]
    row = {"beam": beam, "split": split, "ref_s": run["seconds"]}
    if proc == "static":
        cases = {}
        for k, case in enumerate(own.case_names):
            Ua = np.hstack([r[f"s{k}_U"][:nj], r.get(f"s{k}_UR", np.zeros((len(r[f's{k}_U']), 3)))[:nj]])
            Uo = own.U[:, :, k]
            scale = np.abs(Uo[:, :3]).max()
            rscale = np.abs(Uo[:, 3:]).max() or 1.0
            RFa = r[f"s{k}_RF"][:nj]
            react = {n: [float(x) for x in RFa[own.node_names.index(n)]] + [float(x) for x in
                     r.get(f"s{k}_RM", np.zeros_like(r[f"s{k}_RF"]))[own.node_names.index(n)]] for n in own.reactions[case]}
            cases[case] = {"max_U_feab": float(np.linalg.norm(Uo[:, :3], axis=1).max()),
                           "max_U_ref": float(np.linalg.norm(Ua[:, :3], axis=1).max()),
                           "U_rel": float(np.abs(Ua[:, :3] - Uo[:, :3]).max() / scale),
                           "rot_rel": float(np.abs(Ua[:, 3:] - Uo[:, 3:]).max() / rscale),
                           "reactions_feab": own.reactions[case], "reactions_ref": react}
        row["cases"] = cases
    else:
        vals = own.values
        if proc == "modal":
            fa = r[[k for k in r if k.endswith("_freq")][0]]
        else:
            fa = r[[k for k in r if k.endswith("_eig")][0]]
        m = min(len(vals), len(fa))
        row["values_feab"] = [float(x) for x in vals[:m]]
        row["values_ref"] = [float(x) for x in fa[:m]]
        row["rel"] = [rel(float(fa[i]), float(vals[i])) for i in range(m)]
    return row


def _ccx_frame(wd: Path, info: dict, ncases: int):
    """The static frame input in CalculiX (truss members only): the odb-like dict of U and RF per step."""
    import ccx_reference as X
    from feab.backends.calculix import frd
    from feab.backends.calculix.run import run_ccx
    p = wd / "frame.inp"
    p.write_text(X.frame_ccx_text(p.read_text(encoding="ascii")), encoding="ascii", newline="\n")
    run = run_ccx(wd, "frame", threads=1)
    n = info["nodes"]
    U, RF = frd.read_dat_nodes(wd / "frame.dat", "displacements"), frd.read_dat_nodes(wd / "frame.dat", "forces")
    r = {}
    for k in range(ncases):
        r[f"s{k}_U"], r[f"s{k}_RF"] = frd.nodal(U[k], n, 3), frd.nodal(RF[k], n, 3)
    return r, run


def frames() -> dict:
    out = {}
    for name, fn in FR.MODELS.items():
        if SOLVER == "calculix" and name != "truss":
            continue                                       # I sections: no CalculiX beam section
        out[name] = {}
        for shear in ((True, False) if name == "hall" else (True,)):
            s = fn(WORK / "frames" / f"feab_{name}_{shear}", **({"shear": shear} if name == "hall" else {}))
            for a in s.project.analyses:
                if SOLVER == "calculix" and a.type != "frame_static":
                    continue
                s.run("solve", analysis=a.name)
                runs = [("B32", 4), ("B32", 1)] if shear else [("B33", 1)]
                if SOLVER == "calculix":
                    runs = [("B32", 1)]                    # truss members only: T3D2 whatever the beam type
                for beam, split in runs:
                    key = f"{a.name}_{beam}x{split}" + ("" if shear else "_noshear")
                    out[name][key] = frame_run(name, s, a, beam, split)
                    print(f"  frame {name} {key}: {json.dumps(out[name][key].get('rel') or {c: round(v['U_rel'], 6) for c, v in out[name][key]['cases'].items()})}",
                          flush=True)
    _save("frames", out)
    return out


def _save(name: str, data) -> None:
    out = OUT / SOLVER
    out.mkdir(parents=True, exist_ok=True)
    (out / f"{name}.json").write_text(json.dumps(data, indent=1, default=float), encoding="utf-8")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if "--cpus" in sys.argv:
        CPUS = int(sys.argv[sys.argv.index("--cpus") + 1])
        args = [a for a in args if a != str(CPUS)]
    if "--solver" in sys.argv:
        SOLVER = sys.argv[sys.argv.index("--solver") + 1]
        args = [a for a in args if a != SOLVER]
        if SOLVER == "calculix":
            import ccx_reference as C  # noqa: F811
        elif SOLVER != "abaqus":
            raise SystemExit("--solver abaqus | calculix")
    parts = args or ["solids", "crack", "frames"]
    if "solids" in parts:
        solids()
    if "crack" in parts:
        crack()
    if "frames" in parts:
        frames()
