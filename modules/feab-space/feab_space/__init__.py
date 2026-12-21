"""The space module of FEAB (optional): what a spacecraft needs beyond the usual calculation.

Modules: `orbit_load` (the feature: heat of the Sun, albedo and infrared of the planet on an orbit) with its numerics
`orbit_heat`; `margins` (ECSS-E-ST-32-10 margins of safety, quasi-static launch loads) and `bolt_margins`
(ECSS-E-HB-32-23 margins of the FE bolts); `gmat_reader` (the text file of a GMAT ReportFile -> columns) and `gmat_orbit`
(time, position, Sun, eclipse and attitude -> the orbit in the axes of the model); `commands` (the session commands).
FEAB loads `commands` through the entry point group `feab.modules` and `orbit_load` through `feab.features`.
The module reads files only. It does not contain or start GMAT."""
