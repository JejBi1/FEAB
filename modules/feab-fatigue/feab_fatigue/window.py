"""The parts of the fatigue module in the window: the names of the analysis type and of its fields, the calculator (no Qt here)."""
from __future__ import annotations

import json
from pathlib import Path

from feab.modules import Calculator


def _data(name: str) -> dict:
    return json.loads((Path(__file__).parent / name).read_text(encoding="utf-8"))


RESULTS = _data("window_results.json")
ENUMS = {"en": {"fatigue": "Fatigue"}, "cs": {"fatigue": "Únava"}}
FIELDS = {
    "cs": {
        "closed_blocks": "Uzavřené bloky", "marin": "Marinovy součinitele", "exposure_s": "Doba zatížení",
        "spectral_method": "Spektrální metoda", "cp_criterion": "Kritérium kritické roviny", "cp_ratio": "Poměr kritické roviny",
        "cp_planes": "Počet rovin", "cp_directions": "Směry v rovině", "cp_candidates": "Kandidáti roviny",
        "life_model": "Model životnosti", "en_mean_stress": "Vliv středního napětí", "en_estimate": "Odhad deformačních parametrů",
        "sequence_memory": "Paměť posloupnosti",
    }
}
CALCULATORS = {
    "fatigue_life": Calculator("Machine parts", "Fatigue life", "sn", RESULTS["fatigue_life"], "feab_fatigue.window_diagrams:fatigue_life",
        labels=(("σ_a", "sigma_a"), ("σ_m", "sigma_m"), ("R_m", "Rm", "", (392, 160, "end"))),
        governing=(("D", "D"),)),
}
CATALOGS = {"cs": _data("window_cs.json")}
