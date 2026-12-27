"""The parts of the fatigue module in the window: the names of the analysis type and of its fields, the calculator (no Qt here)."""
from __future__ import annotations

import json
from pathlib import Path

from feab.modules import Calculator


def _data(name: str) -> dict:
    return json.loads((Path(__file__).parent / name).read_text(encoding="utf-8"))


RESULTS = _data("window_results.json")

# names of the settings and fields and of the values of the combo boxes: (English, Czech), keys as in feab.ui.field_labels
NAMES: dict[str, tuple[str, str]] = {
    "load_case": ("Load case", "Zatěžovací stav"),
    "settings.blocks": ("Required repetitions", "Požadovaný počet opakování"),
    "settings.closed_blocks": ("Repeated block", "Opakovaný blok"),
    "settings.equivalent": ("Equivalent stress", "Ekvivalentní napětí"),
    "settings.mean_stress": ("Mean stress correction", "Korekce středního napětí"),
    "settings.refine": ("Points per interval", "Bodů na interval"),
    "settings.marin": ("Marin factor", "Marinův součinitel"),
    "settings.exposure_s": ("Exposure time", "Doba zatížení"),
    "settings.spectral_method": ("Spectral method", "Spektrální metoda"),
    "settings.worst": ("Nodes in the list", "Uzlů v seznamu"),
    "settings.cp_criterion": ("Critical plane criterion", "Kritérium kritické roviny"),
    "settings.cp_ratio": ("Ratio of fatigue limits s", "Poměr mezí únavy s"),
    "settings.cp_planes": ("Number of planes", "Počet rovin"),
    "settings.cp_directions": ("Shear directions in a plane", "Směrů smyku v rovině"),
    "settings.cp_candidates": ("Refined planes", "Zpřesňované roviny"),
    "settings.life_model": ("Life model", "Model životnosti"),
    "settings.en_mean_stress": ("Mean stress in strain-life", "Střední napětí v ε-N"),
    "settings.notch": ("Notch rule", "Pravidlo vrubu"),
    "settings.en_estimate": ("Missing strain-life data", "Chybějící data ε-N"),
    "settings.sequence_memory": ("Memory of the sequence", "Paměť posloupnosti"),
    "load_history.shape": ("Shape", "Tvar"),
    "load_history.points": ("Points of the curve", "Body křivky"),
    "load_history.amplitude": ("Amplitude of the factor", "Amplituda součinitele"),
    "load_history.mean": ("Mean of the factor", "Střední hodnota součinitele"),
    "load_history.cycles": ("Cycles in a block", "Cyklů v bloku"),
    "load_history.phase_deg": ("Phase", "Fáze"),
    "load_history.duration": ("Length of the block", "Délka bloku"),
    "load_history.scale": ("Scale", "Měřítko"),
}
VALUES: dict[str, tuple[str, str]] = {
    "fatigue": ("Fatigue", "Únava"),
    "signed_von_mises": ("von Mises with a sign", "von Mises se znaménkem"),
    "max_principal": ("Largest principal stress", "Největší hlavní napětí"),
    "critical_plane": ("Critical plane", "Kritická rovina"),
    "goodman": ("Goodman", "Goodman"),
    "gerber": ("Gerber", "Gerber"),
    "soderberg": ("Soderberg", "Soderberg"),
    "fkm": ("FKM", "FKM"),
    "swt": ("Smith-Watson-Topper", "Smith-Watson-Topper"),
    "morrow": ("Morrow", "Morrow"),
    "mean_stress.none": ("None", "Žádná"),
    "en_mean_stress.none": ("None", "Žádné"),
    "notch.none": ("None", "Žádné"),
    "en_estimate.none": ("Report an error", "Ohlásit chybu"),
    "uniform_material_law": ("Estimate (uniform material law)", "Odhad (uniform material law)"),
    "dirlik": ("Dirlik", "Dirlik"),
    "narrow_band": ("Narrow band (Rayleigh)", "Úzké pásmo (Rayleigh)"),
    "findley": ("Findley", "Findley"),
    "cp_criterion.normal": ("Normal stress", "Normálové napětí"),
    "fatemi_socie": ("Fatemi-Socie", "Fatemi-Socie"),
    "brown_miller": ("Brown-Miller", "Brown-Miller"),
    "stress_life": ("Stress-life (S-N)", "Napětí (S-N)"),
    "strain_life": ("Strain-life (ε-N)", "Přetvoření (ε-N)"),
    "neuber": ("Neuber", "Neuber"),
    "glinka": ("Glinka", "Glinka"),
    "load.constant": ("Constant amplitude", "Stálá amplituda"),
    "load.spectrum": ("Load spectrum", "Spektrum zatížení"),
    "load.history": ("Stress history", "Průběh napětí"),
    "miner.original": ("Original", "Původní"),
    "miner.elementary": ("Elementary", "Elementární"),
    "miner.haibach": ("Haibach", "Haibach"),
    "miner.custom": ("Own slope", "Vlastní sklon"),
    # the fields of a fatigue result (`feab.ui.result_names`)
    "quantity.damage": ("Damage", "Poškození"),
    "quantity.total_damage": ("Total damage", "Celkové poškození"),
    "quantity.damage_dirlik": ("Damage (Dirlik)", "Poškození (Dirlik)"),
    "quantity.damage_narrow_band": ("Damage (narrow band)", "Poškození (úzké pásmo)"),
    "quantity.life_blocks": ("Life in blocks", "Životnost v blocích"),
    "quantity.life": ("Life", "Životnost"),
    "quantity.safety": ("Safety factor", "Součinitel bezpečnosti"),
    "quantity.amplitude": ("Equivalent stress amplitude", "Ekvivalentní amplituda napětí"),
    "quantity.strain_amplitude": ("Strain amplitude", "Amplituda přetvoření"),
    "quantity.plane_nx": ("Critical plane normal, x", "Normála kritické roviny, x"),
    "quantity.plane_ny": ("Critical plane normal, y", "Normála kritické roviny, y"),
    "quantity.plane_nz": ("Critical plane normal, z", "Normála kritické roviny, z"),
    "quantity.vm_rms": ("von Mises stress RMS", "Napětí von Mises RMS"),
    "quantity.zero_crossing": ("Zero crossing rate", "Četnost průchodů nulou"),
    "quantity.peak_rate": ("Peak rate", "Četnost špiček"),
    "quantity.irregularity": ("Irregularity factor", "Součinitel nepravidelnosti"),
    "group.steel": ("Steel", "Ocel"),
    "group.cast steel": ("Cast steel", "Ocelolitina"),
    "group.ductile iron": ("Ductile iron", "Tvárná litina"),
    "group.malleable iron": ("Malleable iron", "Temperovaná litina"),
    "group.grey iron": ("Grey iron", "Šedá litina"),
    "group.wrought aluminium": ("Wrought aluminium", "Tvářený hliník"),
    "group.cast aluminium": ("Cast aluminium", "Litý hliník"),
}
FIELDS = {lang: {k: v[i] for k, v in NAMES.items()} for i, lang in enumerate(("en", "cs"))}
ENUMS = {lang: {k: v[i] for k, v in VALUES.items()} for i, lang in enumerate(("en", "cs"))}
CALCULATORS = {
    "fatigue_life": Calculator("Machine parts", "Fatigue life", "sn", RESULTS["fatigue_life"], "feab_fatigue.window_diagrams:fatigue_life",
        labels=(("σ_a", "sigma_a"), ("σ_m", "sigma_m"), ("R_m", "Rm", "", (392, 160, "end"))),
        governing=(("D", "D"),)),
}
CATALOGS = {"cs": _data("window_cs.json")}

# the fields that wait under "Advanced settings" (`feab.ui.form_layout`)
ADVANCED = {
    "settings.fatigue": (
        ("Counting of the cycles", ("closed_blocks", "refine", "spectral_method", "worst")),
        ("Critical plane", ("cp_criterion", "cp_ratio", "cp_planes", "cp_directions", "cp_candidates"),
         "Only for the equivalent stress Critical plane."),
        ("Strain-life", ("en_mean_stress", "notch", "en_estimate", "sequence_memory"), "Only for the life model Strain-life.")),
    "load_history": ("phase_deg", "scale"),
    "calc.fatigue_life": (
        ("S-N curve of the material", ("sigma_W", "f_W", "N_D", "k", "miner", "k2")),
        ("Reduction factors", ("C_surface", "C_size", "reliability", "K_total")),
        ("Assessment", ("Re", "closed_block", "D_limit", "j_required"))),
}
