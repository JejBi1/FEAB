"""The calculators of the machine parts module in the window: their buttons, result names and schematics (no Qt here)."""
from __future__ import annotations

import json
from pathlib import Path

from feab.modules import Calculator


def _data(name: str) -> dict:
    return json.loads((Path(__file__).parent / name).read_text(encoding="utf-8"))


RESULTS = _data("window_results.json")
CALCULATORS = {
    "bonded_lap": Calculator("Joints", "Bonded joint", "lap", RESULTS["bonded_lap"], "feab_machine.window_diagrams:bonded_lap",
        labels=(("F", "F"), ("L", "L"), ("t_1", "t1"), ("t_a", "ta")),
        governing=(("tau_max", "τ_max"),)),
    "press_fit": Calculator("Joints", "Press fit", "pressfit", RESULTS["press_fit"], "feab_machine.window_diagrams:press_fit",
        labels=(("d", "D_F"), ("D", "D_a"), ("L", "L"), ("U", "U_max")),
        governing=(("p_max", "p_max"),)),
    "snap_fit": Calculator("Joints", "Snap-fit", "snap", RESULTS["snap_fit"], "feab_machine.window_diagrams:snap_fit",
        labels=(("L", "L"), ("y", "y"), ("h", "h"), ("α", "alpha")),
        governing=(("strain", "ε"),), still=0.95),
    "key_spline": Calculator("Joints", "Key, spline", "key", RESULTS["key_spline"], "feab_machine.window_diagrams:key_spline",
        labels=(("T", "T"), ("d", "d"), ("l_tr", "L", "", None, "L")),
        governing=(("p_hub", "p_hub"),)),
    "pin": Calculator("Joints", "Pin", "pin", RESULTS["pin"], "feab_machine.window_diagrams:clevis_pin",
        labels=(("F", "F"), ("d", "d")),
        governing=(("sigma_b", "σ_b"),)),
    "rivet": Calculator("Joints", "Rivets", "rivet", RESULTS["rivet"], "feab_machine.window_diagrams:rivet",
        labels=(("F", "F"), ("d_0", "d0"), ("t", "t1"), ("p_1", "p1")),
        governing=(("F_v_Ed", "F_v,Ed"),), badge_right=True),
    "flange": Calculator("Joints", "Flange", "flange", RESULTS["flange"], "feab_machine.window_diagrams:flange",
        labels=(("P", "P"), ("C", "C"), ("n", "n_bolts", "", (8, 160, "start"))),
        governing=(("seating.S_H", "S_H"),), badge_right=True),
    "critical_speed": Calculator("Dynamics", "Critical speed", "rotor", RESULTS["critical_speed"], "feab_machine.window_diagrams:critical_speed",
        labels=(("L", "L"), ("n", "n"), ("m", "discs[0].m")),
        governing=(("n_cr", "n_cr"),)),
    "friction": Calculator("Machine parts", "Friction", "friction", RESULTS["friction"], "feab_machine.window_diagrams:friction",
        labels=(("μ", "mu"), ("G", "G"), ("α", "angle")),
        governing=(("efficiency", "η"), ("T_raise", "T"))),
    "helical_spring": Calculator("Machine parts", "Springs", "spring", RESULTS["helical_spring"], "feab_machine.window_diagrams:helical_spring",
        labels=(("F", "F"), ("d", "d"), ("D", "D"), ("L_0", "L0")),
        governing=(("tau_k", "τ_k"), ("sigma", "σ"))),
    "shaft": Calculator("Machine parts", "Shaft", "shaft", RESULTS["shaft"], "feab_machine.window_diagrams:shaft",
        labels=(("D", "D"), ("d", "d"), ("r", "r"), ("T", "T_m")),
        governing=(("S_D", "S_D"),)),
    "rolling_bearing": Calculator("Machine parts", "Bearings", "bearing", RESULTS["rolling_bearing"], "feab_machine.window_diagrams:rolling_bearing",
        labels=(("F_r", "Fr"), ("F_a", "Fa"), ("n", "n"), ("C", "C", "", (8, 160, "start"))),
        governing=(("L_nmh", "L_nm,h"),)),
    "hardness": Calculator("Materials", "Hardness", "hardness", RESULTS["hardness"], "feab_machine.window_diagrams:hardness",
        labels=(("", "value", "@scale", (8, 160, "start")),),
        governing=(("Rm", "R_m"),)),
}
CATALOGS = {"cs": _data("window_cs.json")}
