# feab-fatigue (optional FEAB module)

- analysis type `fatigue`: life of the nodes of a linked static analysis under a load history (stress-life, strain-life, critical
  plane) or of a random vibration analysis (spectral fatigue, Dirlik). Docs: `docs/en.md` (Czech `docs/cs.md`).
- load `load_history`: the factor of a load case over the time.
- calculator `fatigue_life`: S-N curve, mean stress, rainflow, Miner for nominal stresses. Docs: `docs/fatigue_life_en.md`
  (Czech `docs/fatigue_life_cs.md`).

Install into the environment of FEAB: `pip install -e modules/feab-fatigue`. FEAB finds it through the entry point group
`feab.modules`. Without the module a project with a fatigue analysis still opens and keeps it, inactive.

Tests: `python -m pytest modules/feab-fatigue/tests` from the FEAB folder.
