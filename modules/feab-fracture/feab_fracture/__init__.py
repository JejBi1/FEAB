"""Fracture mechanics of a meshed crack (optional FEAB module): J-integral and K_I, K_II, K_III along a straight crack front
of a solved static analysis.

Modules: `williams` (the asymptotic crack tip fields), `domain` (the crack front of a mesh and the domain integrals, pure
numpy), `commands` (the session command, loaded by FEAB through the entry point group `feab.modules`)."""
