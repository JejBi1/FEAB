"""The calculators of the module: every import registers its calculators."""
from pathlib import Path

from feab.analytic.registry import add_texts
from feab_machine import (bearing_iso281, bonded, critical_speed, elements, flange, hardness, mech_joints, shaft_din743,  # noqa: F401
                          springs, vessels)

add_texts(Path(__file__).with_name("calculators.json"))
