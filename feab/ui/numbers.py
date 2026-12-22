"""Numbers typed by the user: the decimal comma is taken like the decimal point, and shown numbers keep 12 digits.

A list of numbers is separated by semicolons, spaces or commas. With a comma both as the separator and as the decimal sign
the text would have two meanings (`0,5 1,5` or `1,5` alone): that is an error with the two ways to write it, never a guess."""
from __future__ import annotations

import re


def fmt(v) -> str:
    """A number as short text that reads back exactly enough (7.85e-09, 210000, 0.3)."""
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return str(v)
    return str(v) if isinstance(v, int) else f"{v:.12g}"


def plain(text: str) -> str:
    """The text of one number with a decimal point (`2,5` -> `2.5`); any other text unchanged."""
    t = text.strip().replace("−", "-")
    return t.replace(",", ".") if t.count(",") == 1 and "." not in t else t


def number(text: str) -> float:
    """One number, with a decimal point or a decimal comma; a ValueError for any other text."""
    try:
        return float(plain(text))
    except ValueError:
        raise ValueError(f"{text.strip()!r} is not a number") from None


def numbers(text: str) -> list[float]:
    """A list of numbers: `1, 2.5, 3`, `1 2.5 3` or, with decimal commas, `1; 2,5; 3`."""
    t = text.strip()
    if ";" in t:
        return [number(x) for x in t.split(";") if x.strip()]
    if re.search(r"[0-9],[0-9]", t) and (re.search(r"\s", t) or t.count(",") == 1):
        raise ValueError(f"{t!r} has two meanings: separate the numbers by semicolons (1,5; 2) or write a decimal point (1.5, 2)")
    return [number(x) for x in re.split(r"[,\s]+", t) if x]
