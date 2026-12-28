"""The names of the values in the summary of an analysis (`summary`), and of the paths of a parametric study into a project and
into a summary.

A summary has short keys (`min_safety`, `max_T_C`); the report and the table of a study show their names in the language of the
window. The keys stay in the JSON and in the CSV."""
from __future__ import annotations

import re

from feab import modules
from feab.ui.field_labels import FIELDS
from feab.ui.i18n import field_title, language
from feab.ui.result_columns import column_title, item_title
from feab.ui.result_names import case_text, quantity_text

NAMES: dict[str, tuple[str, str]] = {
    # ---- statics, shells, nonlinear analyses
    "max_displacement_mm": ("Largest displacement [mm]", "Největší posuv [mm]"),
    "max_von_mises_MPa": ("Largest von Mises stress [MPa]", "Největší napětí von Mises [MPa]"),
    "max_von_mises_top_MPa": ("von Mises stress, top face [MPa]", "Napětí von Mises, horní líc [MPa]"),
    "max_von_mises_bottom_MPa": ("von Mises stress, bottom face [MPa]", "Napětí von Mises, spodní líc [MPa]"),
    "max_rotation_rad": ("Largest rotation [rad]", "Největší natočení [rad]"),
    "max_peeq": ("Largest plastic strain", "Největší plastické přetvoření"),
    "final_max_peeq": ("Largest plastic strain at the end", "Největší plastické přetvoření na konci"),
    "max_contact_pressure_MPa": ("Largest contact pressure [MPa]", "Největší kontaktní tlak [MPa]"),
    "reactions": ("Reactions", "Reakce"), "reactions_N": ("Reactions", "Reakce"),
    "equilibrium": ("Equilibrium, relative error", "Rovnováha, poměrná odchylka"),
    # ---- heat
    "min_T_C": ("Lowest temperature [°C]", "Nejnižší teplota [°C]"), "max_T_C": ("Highest temperature [°C]", "Nejvyšší teplota [°C]"),
    "max_heat_flux_W_m2": ("Largest heat flux [W/m²]", "Největší hustota tepelného toku [W/m²]"),
    "heat_W": ("Heat flow [W]", "Tepelný výkon [W]"), "balance": ("Heat balance, relative error", "Bilance tepla, poměrná odchylka"),
    # ---- histories in time
    "time_s": ("Time [s]", "Čas [s]"), "at_time_s": ("Displacement: at the time [s]", "Posuv: v čase [s]"),
    "at_output_time_s": ("Stress: at the time [s]", "Napětí: v čase [s]"),
    "final_displacement_mm": ("Displacement at the end [mm]", "Posuv na konci [mm]"),
    "max_velocity_mm_s": ("Largest velocity [mm/s]", "Největší rychlost [mm/s]"),
    "max_acceleration_g": ("Largest acceleration [g]", "Největší zrychlení [g]"),
    "at_output_time_acceleration_s": ("Acceleration: at the time [s]", "Zrychlení: v čase [s]"),
    "energy_balance_error": ("Energy balance, relative error", "Bilance energie, poměrná odchylka"),
    # ---- modes, response to a vibration, probes
    "frequency_Hz": ("Frequency [Hz]", "Frekvence [Hz]"), "load_factor": ("Load factor", "Násobek zatížení"),
    "base_case": ("Load case", "Zatěžovací stav"), "max": ("Maximum", "Maximum"), "max_3sigma": ("Maximum 3σ", "Maximum 3σ"),
    "max_u_mm": ("Largest displacement [mm]", "Největší posuv [mm]"), "max_vm_MPa": ("Largest von Mises stress [MPa]", "Největší napětí von Mises [MPa]"),
    "max_acc_g": ("Largest acceleration [g]", "Největší zrychlení [g]"),
    "input_psd_g2Hz": ("PSD of the input [g²/Hz]", "PSD vstupu [g²/Hz]"),
    "max_acc_psd_g2Hz": ("Largest PSD of the acceleration [g²/Hz]", "Největší PSD zrychlení [g²/Hz]"),
    "peak": ("Peak", "Špička"), "peak_magnitude": ("Peak of the magnitude", "Špička velikosti"), "peak_psd": ("Peak of the PSD", "Špička PSD"),
    "at_Hz": ("At the frequency [Hz]", "Při frekvenci [Hz]"), "at_s": ("At the time [s]", "V čase [s]"),
    "at_s_magnitude": ("Magnitude: at the time [s]", "Velikost: v čase [s]"), "rms": ("RMS", "RMS"), "three_sigma": ("3σ", "3σ"),
    # ---- fatigue
    "max_damage": ("Largest damage of a block", "Největší poškození za blok"), "max_total_damage": ("Largest total damage", "Největší celkové poškození"),
    "max_damage_narrow_band": ("Largest damage, narrow band", "Největší poškození, úzké pásmo"),
    "min_life_blocks": ("Shortest life [blocks]", "Nejkratší životnost [bloky]"), "min_life_s": ("Shortest life [s]", "Nejkratší životnost [s]"),
    "min_safety": ("Smallest safety factor", "Nejmenší součinitel bezpečnosti"),
    # ---- the path of an arc length, a topology
    "steps": ("Steps", "Kroky"), "final_load_factor": ("Load factor at the end", "Násobek zatížení na konci"),
    "max_load_factor": ("Largest load factor", "Největší násobek zatížení"),
    "iterations": ("Iterations", "Iterace"), "converged": ("Converged", "Konvergence"),
    "volume_fraction": ("Share of the volume", "Podíl objemu"), "compliance_Nmm": ("Compliance [N mm]", "Poddajnost [N mm]"),
    "solid_share": ("Share of full elements", "Podíl plných prvků"),
}
_TOKEN = re.compile(r"([^.\[\]]+)|\[([^\]]+)\]")                             # as in `feab.app.study`
_GROUPS = {"cases": "", "probes": "", "modes": "Mode {n}"}                    # of a summary: the next step of a path is a name or a number
_LISTS = {"materials": "material", "analyses": "settings"}                    # of a project: the next step is the name of an element


def value_title(key: str) -> str:
    """'min_safety' -> 'Smallest safety factor'; the key itself when it has no name."""
    if key in NAMES:
        return NAMES[key][1 if language() == "cs" else 0]
    title = item_title(key)
    return quantity_text(key) if title == key else title


def path_title(path: str) -> str:
    """The name of a column of a parametric study. 'materials[Steel].Re' -> 'Yield strength Re (Steel)', 'mesh.size' -> 'Element
    size [mm]', 'Static:cases.Tip.min_safety' -> 'Static · Tip · Smallest safety factor'. A path with a step without a name stays as it is."""
    analysis, colon, rest = path.partition(":")
    steps = [a or b for a, b in _TOKEN.findall(rest if colon else path)]
    return (_watched(analysis, steps) if colon else _parameter(steps)) or path


def _watched(analysis: str, steps: list[str]) -> str:
    out, group = [analysis], None
    for s in steps:
        if group is not None:                                                # a name of the user, or the number of a mode
            out.append(case_text(_GROUPS[group].format(n=int(s) + 1) if _GROUPS[group] and s.isdigit() else s))
            group = None
        elif s in _GROUPS:
            group = s
        elif s in ("arc_length", "topology"):                                # the values of the analysis itself
            continue
        elif (title := value_title(s)) != s:
            out.append(title)
        else:
            return ""
    return " · ".join(out) if steps and group is None and value_title(steps[-1]) != steps[-1] else ""


def _parameter(steps: list[str]) -> str:
    names, parent, group = [], "", None
    for i, s in enumerate(steps[:-1]):
        if group is not None:
            names.append(s)
            parent, group = _LISTS[group], None
        elif s in _LISTS:
            group = s
        elif s in ("mesh", "settings"):
            parent = s
        elif i == len(steps) - 2 and _has_name(s, parent) and not steps[-1].isdigit():       # 'shell_thickness.Panel': a value for a part
            return f"{field_title(s, parent)} ({steps[-1]})"
        else:
            return ""
    key = steps[-1]
    if group is not None or not parent or not _has_name(key, parent):
        return ""
    title = column_title(key) if parent == "mesh" and item_title(key) != key else field_title(key, parent)
    return title + (f" ({', '.join(names)})" if names else "")


def _has_name(key: str, parent: str) -> bool:
    return any(k in FIELDS or k in modules.fields("en") for k in (f"{parent}.{key}", key))
