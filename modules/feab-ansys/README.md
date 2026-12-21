# feab-ansys (optional FEAB module)

The Ansys cross-check of FEAB: an input file of Ansys Mechanical APDL with the FEAB discrete model (statics, natural
frequencies, steady heat; solids and shells) and the comparison of the text files that this input makes Ansys write with
the own results. Needed only to compare FEAB with Ansys (the diploma thesis); FEAB works without it. The module does not
contain or start Ansys: you run the input in your own licensed installation.

Install into the environment of FEAB: `pip install -e modules/feab-ansys`. FEAB finds it through the entry point group
`feab.modules` and gets the session commands `export_ansys` and `compare_ansys`.

Status: the input has not been run in Ansys yet. The tests read it back and compare it with the FEAB model. Start with a
small model.

Tests: `python -m pytest modules/feab-ansys/tests` from the FEAB folder. Docs: `docs/en.md` (Czech `docs/cs.md`).
