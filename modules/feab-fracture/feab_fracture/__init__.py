"""Fracture mechanics (optional FEAB module): J-integral and K_I, K_II, K_III along the straight front of a meshed crack, and the
assessment of a crack that is not meshed (BS 7910 FAD, critical size, Paris growth) on the stress through the wall.

Modules: `williams` (the asymptotic crack tip fields), `domain` (the crack front of a mesh and the domain integrals),
`solutions` (K and reference stress of the crack geometries), `assessment` (FAD, critical size, growth), all pure numpy;
`commands` (the session commands).

`MODULE` describes the module for FEAB (`feab.modules`), `window` its tools in the window."""
from __future__ import annotations

from feab.modules import Module

MODULE = Module(name="feab-fracture", title="Fracture mechanics: J and K of a meshed crack, crack assessment (BS 7910, Paris growth)",
                titles={"cs": "Lomová mechanika: J a K trhliny v síti, posouzení trhliny (BS 7910, růst podle Parise)"},
                commands=("feab_fracture.commands",),
                window="feab_fracture.window")
