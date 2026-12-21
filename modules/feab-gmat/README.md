# feab-gmat (optional FEAB module)

Orbit and attitude from GMAT (General Mission Analysis Tool, NASA) as the thermal load of a FEAB model: it reads the text file
of a GMAT ReportFile and adds an `orbit_load` (Sun with the eclipse, albedo, infrared of the planet) to a `heat` or
`transient_heat` analysis. The load belongs to FEAB itself and holds the numbers, so the project opens and solves without this
module and without the report. The module does not contain or start GMAT.

Install into the environment of FEAB: `pip install -e modules/feab-gmat`. FEAB finds it through the entry point group
`feab.modules` and gets the session commands `gmat_orbit` and `import_gmat` (menu Tools > Model Setup).

Status: tested on made-up reports in the format of GMAT, not yet on a file written by GMAT itself.

Tests: `python -m pytest modules/feab-gmat/tests` from the FEAB folder. Docs: `docs/en.md` (Czech `docs/cs.md`).
