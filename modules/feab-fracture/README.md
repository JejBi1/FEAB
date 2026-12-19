# feab-fracture (optional FEAB module)

J-integral and the stress intensity factors K_I, K_II, K_III along a straight crack front that is part of the mesh of a
static analysis (equivalent domain integral, interaction integral). The core command `crack_assessment` answers the other
question: a crack that is not meshed, by handbook solutions on the stress of the uncracked part.

Install into the environment of FEAB: `pip install -e modules/feab-fracture`. FEAB finds it through the entry point group
`feab.modules` and gets the session command `stress_intensity` (MCP tool `feab_stress_intensity`, menu Tools > Assessments).

Tests: `python -m pytest modules/feab-fracture/tests` from the FEAB folder. Docs: `docs/en.md` (Czech `docs/cs.md`).
