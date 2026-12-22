"""The space module of FEAB (optional): what a spacecraft needs beyond the usual calculation.

Modules: `orbit_load` (the feature: heat of the Sun, albedo and infrared of the planet on an orbit) with its numerics
`orbit_heat`; `margins` (ECSS-E-ST-32-10 margins of safety, quasi-static launch loads) and `bolt_margins`
(ECSS-E-HB-32-23 margins of the FE bolts); `gmat_reader` (the text file of a GMAT ReportFile -> columns) and `gmat_orbit`
(time, position, Sun, eclipse and attitude -> the orbit in the axes of the model); `commands` (the session commands).
The module reads files only. It does not contain or start GMAT.

`MODULE` describes the module for FEAB (`feab.modules`), `window` its tools in the window."""
from __future__ import annotations

from feab.modules import Module

MODULE = Module(name="feab-space", title="Spacecraft: orbital heating, the orbit from GMAT, ECSS margins of safety",
                titles={"cs": "Kosmické konstrukce: ohřev na oběžné dráze, dráha z GMAT, rezervy bezpečnosti ECSS"},
                commands=("feab_space.commands",),
                features=("feab_space.orbit_load",), window="feab_space.window")
