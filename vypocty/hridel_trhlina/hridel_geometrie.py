"""Parametrický osazený hřídel (osa X, mm) -> hridel.step.

Spuštění z kořene projektu: .venv/Scripts/python vypocty/hridel_trhlina/hridel_geometrie.py
"""
import math
from pathlib import Path

import gmsh

d = 40.0    # průměr čepu
D = 50.0    # průměr osazení
L1 = 100.0  # délka levého čepu
L2 = 100.0  # délka osazení
L3 = 100.0  # délka pravého čepu
R = 2.0     # zaoblení v přechodu
B = 20.0    # šířka ložiska na obou koncích
G = 20.0    # šířka plochy se zatížením (střed osazení)

L = L1 + L2 + L3
r, q, m = d / 2, D / 2, L1 + L2 / 2

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.add("hridel")
occ = gmsh.model.occ


def point(x, z):
    return occ.addPoint(x, 0, z)


pts = [point(*p) for p in (
    (0, 0), (0, r), (B, r), (L1 - R, r), (L1, r + R), (L1, q), (m - G / 2, q), (m + G / 2, q),
    (L1 + L2, q), (L1 + L2, r + R), (L1 + L2 + R, r), (L - B, r), (L, r), (L, 0))]
arcs = {3: point(L1 - R, r + R), 9: point(L1 + L2 + R, r + R)}
lines = []
for i, start in enumerate(pts):
    end = pts[(i + 1) % len(pts)]
    lines.append(occ.addCircleArc(start, arcs[i], end) if i in arcs else occ.addLine(start, end))
profile = occ.addPlaneSurface([occ.addCurveLoop(lines)])
solids = [e for e in occ.revolve([(2, profile)], 0, 0, 0, 1, 0, 0, 2 * math.pi) if e[0] == 3]
occ.remove([(2, profile)])
occ.synchronize()

plain = math.pi * (r * r * (L1 + L3) + q * q * L2)
print("těles:", len(solids))
print("objem [mm3]:", round(occ.getMass(*solids[0]), 1), "| bez zaoblení:", round(plain, 1))
print("bbox:", [round(x, 3) for x in gmsh.model.getBoundingBox(*solids[0])])
gmsh.write(str(Path(__file__).with_name("hridel.step")))
gmsh.finalize()
