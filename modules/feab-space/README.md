# feab-space (optional FEAB module)

What a spacecraft structure needs and the usual calculation does not:

- the load `orbit_load`: heat of the Sun with the eclipse, the albedo and the infrared radiation of the planet on an orbit;
- `gmat_orbit` and `import_gmat`: the orbit and attitude from a report of GMAT (General Mission Analysis Tool, NASA) as an
  `orbit_load` (menu Tools > Model Setup);
- `margins`: margins of safety of the structure by ECSS-E-ST-32-10, with quasi-static launch loads;
- `bolt_margins`: margins of the FE bolts by ECSS-E-HB-32-23 (separation, yield, ultimate, slip).

Install into the environment of FEAB: `pip install -e modules/feab-space`. FEAB finds the commands through the entry point
group `feab.modules` and the load through `feab.features`. A project with an `orbit_load` needs this module. The module
does not contain or start GMAT.

Status of the GMAT import: tested on made-up reports in the format of GMAT, not yet on a file written by GMAT itself.

Tests: `python -m pytest modules/feab-space/tests` from the FEAB folder. Docs: `docs/en.md` (Czech `docs/cs.md`).
