# feab-machine (optional FEAB module)

Thirteen analytic calculators of machine parts: shaft (DIN 743), rolling bearing (ISO 281), critical speed, key and spline, pin, rivet,
springs, flange (ASME VIII-1 App. 2), press fit (DIN 7190-1), bonded lap joint, snap-fit, friction, hardness (ISO 18265).
Docs: `docs/en.md` (Czech `docs/cs.md`).

Install into the environment of FEAB: `pip install -e modules/feab-machine`. FEAB finds it through the entry point group `feab.modules`;
the calculators appear in the window **Calculators**, in `feab_calculator_kinds` (MCP) and on the command line.

Tests: `python -m pytest modules/feab-machine/tests` from the FEAB folder.
