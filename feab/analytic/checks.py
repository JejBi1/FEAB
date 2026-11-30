"""Check rows of the results (demand against a limit) and self-check entries of the calculators.

A row carries its meaning as data: `key` for programs, `title` for people, `counts` = whether it enters the
utilization of the result. Nothing decides by the text of a row.
"""
from __future__ import annotations

import math
from dataclasses import asdict, dataclass

from feab.model.schema import SchemaError


@dataclass
class Row:
    key: str                  # stable identifier, e.g. "buckling"
    title: str                # e.g. "N_Ed <= N_b,Rd (EN 1993-1-1, 6.3.1)"
    demand: float             # acting value
    limit: float              # resistance / allowed value (same unit as demand)
    unit: str = ""
    counts: bool = True       # False = informative only
    note: str = ""

    @property
    def utilization(self) -> float:
        if self.limit == 0:
            return math.inf if self.demand else 0.0
        return abs(self.demand) / abs(self.limit)

    def to_dict(self) -> dict:
        return {**asdict(self), "utilization": self.utilization}


def governing(rows: list[Row]) -> Row | None:
    """The counting row with the largest utilization (None = no counting row)."""
    counted = [r for r in rows if r.counts]
    return max(counted, key=lambda r: r.utilization) if counted else None


def check_item(name: str, value: float, limit: float, signed: bool = False) -> dict:
    """One self-check entry: ok = |value| <= limit (signed: value <= limit)."""
    value = float(value)
    return {"name": name, "value": value, "limit": limit, "ok": bool((value if signed else abs(value)) <= limit)}


class NeedsFields:
    """Mixin of the calculators with variants: `_need(*names)` refuses missing (None) fields with
    "<variant>: give a, b", the variant being the value of the field named by `_VARIANT`."""
    _VARIANT = "case"

    def _need(self, *names):
        miss = [n for n in names if getattr(self, n) is None]
        if miss:
            raise SchemaError(f"{getattr(self, self._VARIANT)}: give {', '.join(miss)}")
