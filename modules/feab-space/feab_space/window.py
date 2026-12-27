"""The tools of the space module in the window: menu, ribbon, forms and help (no Qt here)."""

from __future__ import annotations

import json
from pathlib import Path

from feab.modules import Tool, ToolContext, prop, vector

FACTORS = {
    "FOSY": prop("number", 1.1, "Factor of safety on yield FOSY",
                 "Factor of safety on yield (ECSS-E-ST-32-10: 1.1 for flight hardware).", minimum=0.1),
    "FOSU": prop("number", 1.25, "Factor of safety on ultimate FOSU",
                 "Factor of safety on ultimate (ECSS-E-ST-32-10: 1.25 for flight hardware).", minimum=0.1),
    "KM": prop("number", 1.0, "Model factor KM", "Model factor (uncertainty of the model; 1 = none).", minimum=0.1),
    "KP": prop("number", 1.0, "Project factor KP", "Project factor (a margin that the project asks for; 1 = none).", minimum=0.1),
    "KQ": prop("number", 1.0, "Qualification factor KQ", "Qualification factor (1 = none).", minimum=0.1),
}

GMAT = {
    "path": prop("string", "", "Report file", "The text file of a GMAT ReportFile (relative = the folder of the project)."),
    "spacecraft": prop("string", "", "Spacecraft", "Name of the spacecraft in the report (empty = the only one)."),
    "planet": prop("string", "Earth", "Planet", "The central body.", enum=["Earth", "Moon"]),
    "start": prop("number", 0.0, "Start", "Start of the window from the first row of the report.", minimum=0.0, unit="s"),
    "duration": prop("number", 0.0, "Duration", "Length of the window (0 = one revolution, repeated).", minimum=0.0, unit="s"),
}


def _gmat_orbit(c: ToolContext) -> dict:
    return {"properties": GMAT, "required": ["path"]}


def _import_gmat(c: ToolContext) -> dict:
    return {
        "properties": {
            "analysis": prop(
                "string",
                c.active,
                "Analysis",
                "The heat or transient_heat analysis that gets the load.",
                **({"enum": list(c.analyses), "x-names": True} if c.analyses else {}),
            ),
            "case": prop(
                "string",
                c.case_names[0] if c.case_names else "Orbit",
                "Load case",
                "The load case that gets the load (made when it is missing).",
            ),
            **GMAT,
            "selections": prop(
                "array",
                [],
                "Outer faces",
                "Selections of the faces that the Sun and the planet can see.",
                items={"type": "string"},
            ),
            "absorptivity": prop(
                "array", [0.3], "Solar absorptivity", "One value, or one per selection.", items={"type": "number"}
            ),
            "emissivity": prop(
                "array", [0.8], "Infrared emissivity", "One value, or one per selection.", items={"type": "number"}
            ),
            "attitude": prop(
                "string",
                "file",
                "Attitude",
                "How the model is turned on the orbit.",
                enum=["file", "nadir", "sun"],
                **{
                    "x-labels": {
                        "file": "From the report (Q1 ... Q4)",
                        "nadir": "An axis to the planet",
                        "sun": "An axis to the Sun",
                    }
                },
            ),
            "pointing_axis": vector([0.0, 0.0, -1.0], "Pointing axis", "Axis of the model that looks at the planet or the Sun."),
            "velocity_axis": vector(
                [1.0, 0.0, 0.0], "Velocity axis", "Axis of the model that is kept near the flight direction."
            ),
            "samples": prop(
                "integer", 36, "Steps", "Equal steps of the table; the edges of the eclipse are added.", minimum=4, maximum=360
            ),
            "replace": prop("boolean", False, "Replace", "On: the new load replaces the orbit loads of the case."),
        },
        "required": ["analysis", "case", "path", "selections", "absorptivity", "emissivity"],
    }


def _margins(c: ToolContext) -> dict:
    return {"properties": {"analysis": c.analysis, "cases": c.cases, **FACTORS}, "required": ["analysis"]}


def _bolt_margins(c: ToolContext) -> dict:
    return {
        "properties": {
            "analysis": c.analysis,
            "cases": c.cases,
            "scatter": prop(
                "number",
                0.25,
                "Preload scatter",
                "Scatter of the preload of the tightening method (0.25 = +-25 %, torque wrench).",
                minimum=0.0,
                maximum=0.9,
            ),
            "FOSY": FACTORS["FOSY"],
            "FOSU": FACTORS["FOSU"],
            "FOS_sep": prop("number", 1.2, "Factor of safety on separation FOS_sep",
                            "Factor of safety on joint separation (gapping).", minimum=0.1),
            "FOS_slip": prop("number", 1.1, "Factor of safety on slip FOS_slip", "Factor of safety on slip.", minimum=0.1),
            "mu": prop(
                "number",
                0.0,
                "Friction coefficient",
                "Friction in the joint plane for the slip margin. 0 = no slip check.",
                minimum=0.0,
                maximum=1.0,
            ),
        },
        "required": ["analysis"],
    }


HELP: dict[str, dict[str, tuple[str, str]]] = {
    "margins": {
        "cs": (
            "Rezervy bezpečnosti podle ECSS-E-ST-32-10 (kosmický průmysl): MoS vůči mezi kluzu a pevnosti pro každý díl.",
            """### K čemu
Posudek dílů podle evropské kosmické normy. Pro každý díl a zatěžovací stav:

- MoS_yield = Re / (FOSY · KM · KP · KQ · σ_vM) − 1
- MoS_ultimate = Rm / (FOSU · KM · KP · KQ · σ_vM) − 1

Kladná rezerva = vyhovuje, záporná = nevyhovuje.

### Co potřebuje
Vyřešenou statiku. Materiál každého dílu musí mít **Re** a **Rm** (materiál z knihovny je má).

### Pole
- **FOSY**, **FOSU** = součinitele bezpečnosti k mezi kluzu a pevnosti (ECSS letový hardware 1,1 a 1,25; zkušební
  kusy a jiné obory podle zadání).
- **KM** model, **KP** projekt, **KQ** kvalifikace: další součinitele nejistoty, 1 = žádný.
- **Zatěžovací stavy**: prázdné = všechny stavy a kombinace.

### Výsledek
Tabulka dílů: rozhodující stav, největší von Mises, MoS k mezi kluzu a pevnosti a nejmenší rezerva.

### Pozor
Rezerva se počítá z největšího napětí dílu, tedy i ze singularity u podpory. Zkontrolujte místo maxima (**Horká místa**).
Teplotně závislé materiály berou Re(T), Rm(T) v každém uzlu.""",
        ),
        "en": (
            "Margins of safety by ECSS-E-ST-32-10 (space): MoS on yield and ultimate for each part.",
            """### Purpose
The assessment of parts by the European space standard. For each part and load case:

- MoS_yield = Re / (FOSY · KM · KP · KQ · σ_vM) − 1
- MoS_ultimate = Rm / (FOSU · KM · KP · KQ · σ_vM) − 1

A positive margin = pass, a negative margin = fail.

### Needs
A solved static analysis. The material of each part must have **Re** and **Rm** (a library material has them).

### Fields
- **FOSY**, **FOSU** = factors of safety on yield and ultimate (ECSS flight hardware 1.1 and 1.25; test articles and
  other fields as specified).
- **KM** model, **KP** project, **KQ** qualification: more uncertainty factors, 1 = none.
- **Load cases**: empty = all cases and combinations.

### Result
Table of the parts: governing case, largest von Mises, MoS on yield and ultimate and the smallest margin.

### Caution
The margin uses the largest stress of the part, also a singularity at a support. Check the place of the maximum
(**Hot Spots**). Temperature-dependent materials use Re(T), Rm(T) in each node.""",
        ),
    },
    "bolt_margins": {
        "cs": (
            "Rezervy šroubů podle ECSS-E-HB-32-23: rozevření spoje, mez kluzu a pevnost šroubu, prokluz.",
            """### K čemu
Posudek šroubů v kosmickém stylu s rozptylem předpětí a součiniteli bezpečnosti.

### Co potřebuje
Statiku se šrouby (jako **Posouzení šroubů**).

### Pole
- **Rozptyl předpětí**: přesnost utahování (0,25 = ±25 % momentový klíč; 0,1 úhlové utažení).
- **FOSY**, **FOSU**, **FOS_sep** (rozevření), **FOS_slip** (prokluz): součinitele bezpečnosti.
- **Součinitel tření**: > 0 zapne posudek prokluzu.

### Výsledek
Pro každý šroub a stav rezervy (MoS) a rozhodující, nejmenší rezerva šroubu a vyhověl / nevyhověl.""",
        ),
        "en": (
            "Bolt margins by ECSS-E-HB-32-23: joint separation, bolt yield and ultimate, slip.",
            """### Purpose
A space-style assessment of the bolts with preload scatter and factors of safety.

### Needs
A static analysis with bolts (as **Bolt Assessment**).

### Fields
- **Preload scatter**: accuracy of the tightening (0.25 = ±25 % torque wrench; 0.1 angle-controlled).
- **FOSY**, **FOSU**, **FOS_sep** (separation), **FOS_slip** (slip): factors of safety.
- **Friction coefficient**: > 0 adds the slip check.

### Result
Per bolt and case the margins (MoS) and the governing one, the smallest margin of each bolt and pass / fail.""",
        ),
    },
}

TOOLS = (
    Tool("gmat_orbit", "GMAT Orbit: Overview...", "Model Setup", _gmat_orbit, needs_analysis=False),
    Tool("import_gmat", "Import GMAT Orbit...", "Model Setup", _import_gmat),
    Tool("margins", "ECSS Margins of Safety", "Assessments", _margins, ribbon=("Margins", "margin"), help=HELP["margins"]),
    Tool(
        "bolt_margins",
        "Bolt Margins (ECSS)",
        "Assessments",
        _bolt_margins,
        ribbon=("Bolt margins", "bolt"),
        help=HELP["bolt_margins"],
    ),
)
STYLES = {"orbit_load": ("Orbital heating", (0.98, 0.75, 0.10))}
CATALOGS = {"cs": json.loads((Path(__file__).parent / "window_cs.json").read_text(encoding="utf-8"))}

# the fields that wait under "Advanced settings" (`feab.ui.form_layout`)
ADVANCED = {
    "orbit_load": ("planet_radius", "albedo", "planet_infrared", "planet_infrared_day", "sides", "divisions", "rings"),
    "tool.gmat_orbit": ("start", "duration"),
    "tool.import_gmat": ("start", "duration", "pointing_axis", "velocity_axis", "samples"),
    "tool.margins": ("KM", "KP", "KQ"),
    "tool.bolt_margins": ("mu",),
}


# names of the fields of the features and of the values of the combo boxes: (English, Czech), keys as in feab.ui.field_labels
NAMES: dict[str, tuple[str, str]] = {
    "orbit_load.points": ("Points of the orbit", "Body dráhy"),
    "points.time": ("Time", "Čas"),
    "points.to_sun": ("To the Sun", "Ke Slunci"),
    "points.to_planet": ("To the planet", "K planetě"),
    "points.distance": ("Distance from the planet", "Vzdálenost od planety"),
    "points.sunlit": ("Sunlit part", "Osvětlená část"),
    "orbit_load.planet_radius": ("Radius of the planet", "Poloměr planety"),
    "orbit_load.albedo": ("Albedo", "Albedo"),
    "orbit_load.planet_infrared": ("Infrared of the planet", "Infračervené záření planety"),
    "orbit_load.planet_infrared_day": ("Infrared of the day side", "Infračervené záření denní strany"),
    "orbit_load.rings": ("Rings of rays", "Prstence paprsků"),
    # ---- the columns of the results of the tools
    "column.MoS_min": ("Smallest margin MoS", "Nejmenší rezerva MoS"),
    "column.MoS_yield": ("Margin to yield MoS_y", "Rezerva k mezi kluzu MoS_y"),
    "column.MoS_ultimate": ("Margin to ultimate MoS_u", "Rezerva k mezi pevnosti MoS_u"),
    "column.MoS_slip": ("Margin to slip MoS_slip", "Rezerva k prokluzu MoS_slip"),
    "column.MoS_separation": ("Margin to separation MoS_sep", "Rezerva k rozevření spoje MoS_sep"),
    "column.sigma_design": ("Design stress σ_d", "Návrhové napětí σ_d"),
    "column.spacecraft": ("Spacecraft", "Družice"),
    "column.rows": ("Rows", "Řádky"),
    "column.points": ("Points of the orbit", "Body dráhy"),
    "column.frame": ("Coordinate system", "Souřadný systém"),
    "column.planet": ("Planet", "Planeta"),
    "column.attitude": ("Attitude", "Orientace"),
    "column.sun": ("Sun", "Slunce"),
    "column.period": ("Period", "Perioda"),
    "column.duration": ("Duration", "Trvání"),
    "column.beta": ("Beta angle β", "Úhel β"),
    "column.eclipse_fraction": ("Eclipse part of the orbit", "Podíl dráhy ve stínu"),
    "column.sun_flux": ("Solar flux", "Sluneční tok"),
    "column.replaced": ("Replaced load", "Nahrazené zatížení"),
}
VALUES: dict[str, tuple[str, str]] = {
    "planet.Earth": ("Earth", "Země"),
    "planet.Moon": ("Moon", "Měsíc"),
}
FIELDS = {lang: {k: v[i] for k, v in NAMES.items()} for i, lang in enumerate(("en", "cs"))}
ENUMS = {lang: {k: v[i] for k, v in VALUES.items()} for i, lang in enumerate(("en", "cs"))}
