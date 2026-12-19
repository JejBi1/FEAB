"""CT vzorek podle modelů Abaqus (CT_vzorek_3D.odb, CT_vzorek_XFEM.odb) -> ct_vzorek.step. Jednotky mm.

Souřadnice jsou stejné jako v Abaqusu. Těleso je rozdělené rovinou trhliny; šev a čtvrtinové uzly
přidá až síť (nastavení sítě `cracks` v projektu).
Spuštění z kořene projektu: .venv/Scripts/python vypocty/CT_vzorek/ct_geometrie.py
"""
import math
import re
from pathlib import Path

import gmsh

B = 10.0                         # tloušťka
X0, X1 = -29.92947, 20.07053     # obrys
Y0, Y1 = -14.87793, 35.12207
XP = -19.92947                   # osa čepů
YP = (-4.87793, 25.12207)        # dolní a horní otvor
RP = 5.0                         # poloměr otvorů
YC = 9.85322                     # rovina trhliny
XN = -17.92947                   # dno vrubu (začátek trhliny)
A = 15.0                         # délka trhliny od osy čepů
KRUZNICE = [0.2, 0.4, 0.6, 0.8, 1.0]   # poloměry kružnic kolem špičky, dělené na kvadranty

outline = [(X0, Y0), (X1, Y0), (X1, Y1), (X0, Y1),
           (X0, 18.7116), (-20.0, 13.3057), (XN, 14.5713),      # horní strana vrubu
           (XN, 5.1351), (-20.0, 6.25), (X0, 0.1176)]           # dolní strana vrubu

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.add("ct_vzorek")
occ = gmsh.model.occ
pts = [occ.addPoint(x, y, 0) for x, y in outline]
wires = [occ.addCurveLoop([occ.addLine(p, pts[(i + 1) % len(pts)]) for i, p in enumerate(pts)])]
wires += [occ.addCurveLoop([occ.addCircle(XP, y, 0, RP)]) for y in YP]
face = occ.addPlaneSurface(wires)
# přímka trhliny (dno vrubu - špička - zadní stěna), kružnice a svislá osa kvadrantů rozdělí stěnu
xt, rm = XP + A, max(KRUZNICE)
tip = occ.addPoint(xt, YC, 0)
ends = [(XN, YC), (X1, YC), (xt, YC + rm), (xt, YC - rm)]
tools = [(1, occ.addLine(tip, occ.addPoint(x, y, 0))) for x, y in ends] + [(1, occ.addCircle(xt, YC, 0, r)) for r in KRUZNICE]
faces = [e for e in occ.fragment([(2, face)], tools)[0] if e[0] == 2]
solid = [e for e in occ.extrude(faces, 0, 0, B) if e[0] == 3]
occ.synchronize()
area = 0.5 * abs(sum(p[0] * q[1] - q[0] * p[1] for p, q in zip(outline, outline[1:] + outline[:1]))) - 2 * math.pi * RP**2
names = []
for e in solid:                                # názvy dílů: horni, dolni, K<kružnice>_Q<kvadrant proti směru hodin od růstu trhliny>
    cx, cy, _ = occ.getCenterOfMass(*e)
    ring = sum(r < math.hypot(cx - xt, cy - YC) for r in KRUZNICE) + 1
    quad = int(math.degrees(math.atan2(cy - YC, cx - xt)) % 360 // 90) + 1
    names.append(f"K{ring}_Q{quad}" if occ.getMass(*e) < 10 else "horni" if cy > YC else "dolni")
print("těles", len(solid), "| objem", round(sum(occ.getMass(*e) for e in solid), 3), "| ručně", round(area * B, 3), "| W", X1 - XP, "| a", A)
step = Path(__file__).with_name("ct_vzorek.step")
gmsh.write(str(step))
gmsh.finalize()
# gmsh názvy těles do STEPu nezapisuje, výrobky jen čísluje (1.1, 1.2, ... v pořadí těles): čísla se nahradí názvy
text = step.read_text(encoding="latin-1")
text, n = re.subn(r"(PRODUCT\()'[^']* 1\.(\d+)',\s*'[^']*'", lambda m: "{0}'{1}','{1}'".format(m[1], names[int(m[2]) - 1]), text)
assert n == len(names)
step.write_text(text, encoding="latin-1")
