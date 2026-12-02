"""Writes FEAB_Colab.ipynb next to this file (python examples/colab/make_notebook.py). The notebook installs FEAB in
Google Colab (from the package ZIP of `installer/package.py`, from Google Drive or from a git URL), CalculiX from the
Ubuntu packages, and runs two examples: the solid cantilever of examples/ (own solver) and a stiffened plate (CalculiX and
the own solver of the mixed model side by side), with pictures and the HTML report to download."""
import json
from pathlib import Path

MD, CODE = "markdown", "code"
CELLS = [
    (MD, """# FEAB in Google Colab

FEAB (finite element program: one model, linked analyses, CalculiX and an own solver) without an installation on your
computer. Run the cells from the top (Runtime > Run all). / *Spusťte buňky odshora (Runtime > Run all).*

1. **Get FEAB**: the package ZIP made by `installer/Package FEAB.bat` (`dist/FEAB-<version>-<commit>.zip`): upload it
   when asked, or put it on your Google Drive and give its path, or give a git URL.
2. **Install**: CalculiX (`calculix-ccx` of Ubuntu), the libraries Gmsh needs, FEAB itself (`pip install -e`).
3. **Examples**: a solid cantilever (tet10, own solver) and a plate with a stiffener (shells and a beam: CalculiX and the
   own solver of the mixed model), pictures, the report."""),
    (CODE, """# --- where FEAB comes from: "upload" (the package ZIP), "drive" (a ZIP on Google Drive) or "git" (a repository URL)
SOURCE = "upload"
DRIVE_ZIP = "/content/drive/MyDrive/FEAB/FEAB.zip"   # SOURCE = "drive"
GIT_URL = ""                                          # SOURCE = "git", e.g. https://github.com/<you>/FEAB.git"""),
    (CODE, """import os, subprocess, zipfile
os.chdir("/content")
if not os.path.isdir("/content/FEAB"):
    if SOURCE == "upload":
        from google.colab import files
        name = next(iter(files.upload()))
        zipfile.ZipFile(name).extractall("/content")
    elif SOURCE == "drive":
        from google.colab import drive
        drive.mount("/content/drive")
        zipfile.ZipFile(DRIVE_ZIP).extractall("/content")
    elif SOURCE == "git":
        subprocess.run(["git", "clone", "--depth", "1", GIT_URL, "/content/FEAB"], check=True)
    else:
        raise ValueError(f"unknown SOURCE {SOURCE!r}")
assert os.path.isfile("/content/FEAB/pyproject.toml"), "the ZIP must hold the folder FEAB/ (made by installer/package.py)"
print("FEAB in /content/FEAB")"""),
    (CODE, """%%bash
set -e
apt-get -qq update > /dev/null
apt-get -qq install -y calculix-ccx libglu1-mesa libxcursor1 libxft2 libxinerama1 > /dev/null
pip -q install -e /content/FEAB
which ccx && ccx -v 2>&1 | head -3 || true"""),
    (CODE, """import os
os.environ["FEAB_CCX"] = "/usr/bin/ccx"            # CalculiX of Ubuntu (the shell analyses and the cross-check)
from feab.backends import calculix
print("CalculiX:", calculix.find_ccx())
import feab
print("FEAB", getattr(feab, "__version__", ""))"""),
    (MD, """## 1. Solid cantilever (own tet10 solver)

`examples/cantilever.feab.json`: a bar 20 x 20 x 200 mm of S235, fixed at z = 0, a tip force and its own weight."""),
    (CODE, """import numpy as np
from feab.app import Session
s = Session(workdir="/content/work", in_process=True)
s.run("open", path="/content/FEAB/examples/cantilever.feab.json")
s.run("mesh")
s.run("solve", analysis="Static")
summary = s.run("summary", analysis="Static")
for case, c in summary["cases"].items():
    print(f"{case:10s} max |U| = {c['max_displacement_mm']:.4g} mm, max von Mises = {c['max_von_mises_MPa']:.4g} MPa")"""),
    (CODE, """import matplotlib.pyplot as plt
from matplotlib import cm
from feab.ui.scene import surface_triangles

def show(session, analysis, case=0, scale=None, field="vm", title=""):
    mesh = session.cached_mesh()
    res = session.results(analysis)
    surf = surface_triangles(mesh)
    U = res.U[:, :, case]
    X = mesh.nodes[:len(mesh.nodes)]
    if scale is None:
        scale = 0.1 * np.ptp(X, axis=0).max() / max(np.abs(U[:len(X)]).max(), 1e-30)
    P = X + scale * U[:len(X)]
    v = res.vm[:len(X), case]
    tri = surf["triangles"]
    fig = plt.figure(figsize=(7, 6))
    ax = fig.add_subplot(projection="3d")
    col = cm.jet((v[tri].mean(axis=1) - v.min()) / max(np.ptp(v), 1e-30))
    ax.add_collection3d(__import__("mpl_toolkits.mplot3d.art3d", fromlist=["Poly3DCollection"]).Poly3DCollection(
        P[tri], facecolors=col, edgecolor="none"))
    lo, hi = P.min(axis=0), P.max(axis=0)
    c, r = (lo + hi) / 2, (hi - lo).max() / 2
    ax.set_xlim(c[0] - r, c[0] + r); ax.set_ylim(c[1] - r, c[1] + r); ax.set_zlim(c[2] - r, c[2] + r)
    ax.set_title(f"{title} von Mises {v.min():.3g} ... {v.max():.3g} MPa, deformation x {scale:.3g}")
    plt.show()

show(s, "Static", 0, title="Cantilever, tip force:")"""),
    (MD, """## 2. Plate with a stiffener: CalculiX and the own solver of the mixed model

A strip 100 x 10 x 1 mm of two faces, a bar 4 x 8 mm along the line between them (a frame member on the shell nodes),
clamped at x = 0, a tip force of 10 N. `shell_static` with `beams` 1 runs in CalculiX (S6 + B32R) and with `solver`
feab in the own solver (own shell element, exact frame elements). Beam theory (Timoshenko, I of the bar and the plate
strip) for comparison."""),
    (CODE, """import gmsh
gmsh.initialize(["-noenv"], readConfigFiles=False)
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
a = occ.addRectangle(0, 0, 0, 100, 5); b = occ.addRectangle(0, 5, 0, 100, 5)
occ.fragment([(2, a)], [(2, b)])
occ.synchronize()
gmsh.write("/content/strip.step")
gmsh.finalize()

E, nu = 210000.0, 0.3
p = Session(workdir="/content/work2", in_process=True)
p.run("set_geometry", kind="step", path="/content/strip.step")
p.run("set_mesh", size=2.5)
p.run("add_material", name="Steel", E=E, nu=nu, rho=7.85e-9)
for part in p.run("mesh")["parts"]:
    p.run("set_shell_thickness", part=part, thickness=1.0)
p.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": [1, 0, 0], "tol": 1e-6})
p.run("set_frame", nodes=[{"name": "R", "xyz": [0, 5, 0]}, {"name": "T", "xyz": [100, 5, 0]}],
      sections=[{"name": "Bar", "material": "Steel", "shape": "rect", "dims": {"b": 4, "h": 8}}],
      members=[{"name": "Stiffener", "start": "R", "end": "T", "section": "Bar"}])
for name, solver in (("CalculiX", "calculix"), ("Own", "feab")):
    p.run("add_analysis", name=name, type="shell_static", beams=1, solver=solver)
    p.run("add_support", analysis=name, kind="shell_support", selection="Root", type="fixed")
    p.run("add_load", analysis=name, case="F", kind="node_load", node="T", force=[0, 0, -10.0])
    p.run("solve", analysis=name)
I = 4 * 8 ** 3 / 12 + 10 * 1 ** 3 / 12 / (1 - nu ** 2)
ref = 10 * 100 ** 3 / (3 * E * I) + 10 * 100 / (5 / 6 * E / (2 * (1 + nu)) * 32)
for name in ("CalculiX", "Own"):
    r = p.results(name)
    tip = r.info["beams"]["joints"]["T"]
    bf = r.beam_forces["F"]["Stiffener"]
    print(f"{name:9s} tip deflection {-r.U[tip, 2, 0]:.5f} mm ({-r.U[tip, 2, 0] / ref:.4f} of beam theory), "
          f"stiffener My at the root {bf['My'][0]:.1f} N mm")"""),
    (CODE, """show(p, "Own", 0, title="Stiffened strip (own solver):")"""),
    (MD, """## 3. The calculation report

HTML with the setup, the results and the reproducibility block (versions, project hash); downloaded to your computer."""),
    (CODE, """out = p.run("report", path="/content/report.html", images=False)
print(out["html"])
try:
    from google.colab import files
    files.download(out["html"])
except ImportError:
    pass"""),
]


def notebook() -> dict:
    cells = []
    for kind, src in CELLS:
        lines = src.splitlines(keepends=True)
        cell = {"cell_type": kind, "metadata": {}, "source": lines}
        if kind == CODE:
            cell.update(execution_count=None, outputs=[])
        cells.append(cell)
    return {"cells": cells, "metadata": {"colab": {"provenance": []}, "kernelspec": {"display_name": "Python 3",
                                                                                     "name": "python3"},
                                         "language_info": {"name": "python"}},
            "nbformat": 4, "nbformat_minor": 0}


if __name__ == "__main__":
    out = Path(__file__).with_name("FEAB_Colab.ipynb")
    out.write_text(json.dumps(notebook(), indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(out)
