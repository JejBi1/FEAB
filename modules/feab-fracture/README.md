# feab-fracture (optional FEAB module)

- `stress_intensity`: J-integral and the stress intensity factors K_I, K_II, K_III along a straight crack front that is part
  of the mesh of a static analysis (equivalent domain integral, interaction integral). Docs: `docs/en.md` (Czech `docs/cs.md`).
- `crack_assessment`: a crack that is not meshed, by handbook solutions on the stress of the uncracked part: BS 7910 Option 1
  FAD, critical size, Paris growth. Docs: `docs/assessment_en.md` (Czech `docs/assessment_cs.md`).

Install into the environment of FEAB: `pip install -e modules/feab-fracture`. FEAB finds it through the entry point group
`feab.modules` and gets both commands (MCP tools `feab_stress_intensity`, `feab_crack_assessment`, menu Tools > Assessments,
button Crack of the results). Help of the tools: `docs/tools_en.md` (`docs/tools_cs.md`).

Tests: `python -m pytest modules/feab-fracture/tests` from the FEAB folder. Docs: `docs/en.md` (Czech `docs/cs.md`).
