"""The tool tips of the forms (no Qt here): the help texts of the schemas as a reader of the window sees them.

The help texts are written once for the window and for the commands (MCP, scripts), so they name the values and the fields by
their codes: "ramp, half_sine: start time (None = 0)". In the window the combo box shows "Ramp" and an empty field, and so does
the tool tip: `readable_html(text, names)` puts the shown names (in italics) in place of the codes, "empty" / "off" in place of
None / False, and writes the symbols and the units as they are printed (σ with the index w, mm², °C). `tip_html` adds the small
notes under it; the result is HTML, which Qt wraps (a plain text would be one long line)."""
from __future__ import annotations

import html
import re

from feab import modules
from feab.ui import field_labels, i18n
from feab.ui.tool_schemas import tool_title

GREEK = {"alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ", "Delta": "Δ", "epsilon": "ε", "eps": "ε", "zeta": "ζ", "eta": "η",
         "theta": "θ", "kappa": "κ", "lambda": "λ", "mu": "μ", "nu": "ν", "xi": "ξ", "pi": "π", "rho": "ρ", "sigma": "σ",
         "tau": "τ", "phi": "φ", "chi": "χ", "psi": "ψ", "omega": "ω", "Omega": "Ω", "Phi": "Φ", "Sigma": "Σ"}
GREEK_RE = re.compile(r"(?<![^\W\d_])(" + "|".join(sorted(GREEK, key=len, reverse=True))         # a word of its own, also between
                      + r")(?![^\W\d_A-Z])")                                                 # letters of any alphabet ("kritickému")
_CODE_RE = re.compile(r"(?<![\w.])[A-Za-z]+(?:_[A-Za-z0-9]+)+(?![\w(])")                       # max_steps, sigma_w, K_total
_INDEX_RE = re.compile(r"(?<![\w.])([^\W\d_]{1,2}'?)_([A-Za-z0-9,]*[A-Za-z0-9])(?![\w(])")      # K_t, σ_w, F_K,req
_WORDS = {"None": "empty", "none": "empty", "False": "off", "True": "on"}
_WORDS_RE = re.compile(r"\b(None|False|True)\b|\bnone(?= =)|(?<![\w'])''(?= ?=)")
_PART_RE = re.compile(r"[^:;=()|.\n]+")                                                       # the pieces of a text between its signs
_AND_RE = re.compile(r"(\s*(?:[,/]|\b(?:or|and|nebo|a)\b)\s*)")
_MARK = "\x00{}\x00"


def names_of(schema: dict, parent: str = "") -> dict[str, str]:
    """{code: shown name} of the values of the combo boxes of a schema and of its fields (all levels); a field also as `code`."""
    out: dict[str, str] = {}

    def walk(props: dict, parent: str) -> None:
        for k, v in (props or {}).items():
            if not v.get("x-names"):
                for c in v.get("enum") or (v.get("items") or {}).get("enum") or ():
                    label = (v.get("x-labels") or {}).get(c)
                    out.setdefault(str(c), i18n.tr(label) if label else i18n.enum_title(c, k))
            title = str(v.get("title") or i18n.field_title(k, parent))
            out.setdefault(f"`{k}`", title)
            if "_" in k:
                out.setdefault(k, title)
            walk(v.get("properties"), k)
            walk((v.get("items") or {}).get("properties"), k)
    walk(schema.get("properties"), parent)
    return {k: v for k, v in out.items() if v and v != k and len(k) > 2}


def kind_title(code: str) -> str:
    """The name of an analysis type or of a kind of support, load, connection, probe; the code itself when it has none."""
    return _kind_title(code) or code


def _kind_title(code: str) -> str:
    from feab.model.schema import features
    if (cls := features().get(code)) is not None:
        return i18n.tr(cls.TITLE)
    return i18n.enum_title(code) if code in field_labels.VALUES or code in modules.enums("en") else ""


def _tool_title(cmd: str) -> str:
    """The name of a tool of the menu Tools ('' = it is none)."""
    title = tool_title(cmd)
    return i18n.tr(title).rstrip(".") if title != cmd else ""


def readable_html(text: str, names: dict[str, str] | None = None) -> str:
    """A help text as the window shows it (HTML), see the module text; `names` = `names_of` the schema of the form. A code with
    '_' or in quotation marks is one everywhere; a plain word ("nut", "rigid") only where the text lists or explains the values
    ("rigid: the faces stay rigid", "ramp, sine = ...", "(single)"), else it is a word of the sentence."""
    shown: list[str] = []

    def put(label: str) -> str:
        shown.append("<i>" + _symbols(label) + "</i>")
        return _MARK.format(len(shown) - 1)

    def code(m: re.Match) -> str:
        word = m.group(0)
        head, _, tail = word.partition("_")
        if head in GREEK or (len(head) <= 2 and len(tail) < 4):               # a symbol with an index, not a name
            return word
        label = names.get(word) or _kind_title(word)
        return put(label) if label else word

    def part(m: re.Match) -> str:
        """A piece of the text, with the names in it when it holds nothing but codes: "ramp, half_sine", also ", both" after a ')'."""
        before, after = m.string[m.start() - 1:m.start()], m.string[m.end():m.end() + 1]
        words = _AND_RE.split(m.group(0))                                                 # word, sign, word, sign, ..., word
        bare = [w.strip() for w in words[::2]]
        codes = all(w in names or re.fullmatch(r"\w+_\w+", w) or not w and i == 0 and before == ")" for i, w in enumerate(bare))
        if not any(bare) or not codes or "none" in bare and after not in ("=", ":"):
            return m.group(0)
        for i, w in enumerate(bare):
            if w in names and "_" not in w and not (after == "(" and names[w].endswith(")")):          # not "Pipe (steel) (steel)"
                words[2 * i] = words[2 * i].replace(w, put(names[w]))
        return "".join(words)

    names = names or {}
    text = re.sub(r"`(\w+)`", lambda m: put(names.get(f"`{m.group(1)}`") or names.get(m.group(1)) or _kind_title(m.group(1))
                                            or _tool_title(m.group(1)) or i18n.field_title(m.group(1))), str(text))
    text = re.sub(r"(?<!\w)'([^\s']+)'(?!\w)", lambda m: put(names[m.group(1)]) if m.group(1) in names else m.group(0), text)
    if names:
        text = _PART_RE.sub(part, text)
    text = _CODE_RE.sub(code, text)
    text = _WORDS_RE.sub(lambda m: i18n.tr(_WORDS.get(m.group(0), "empty")), text)
    text = re.sub(r"(\d) ?\bdeg\b", r"\1°", text).replace("degC", "°C")
    if re.match(r"(?:on|or|of|[^\W\d_A-Z]{3,})(?=[\s,:])", text):                             # a sentence starts with a capital letter
        text = text[0].upper() + text[1:]
    text = _symbols(text)
    return re.sub(_MARK.format(r"(\d+)"), lambda m: shown[int(m.group(1))], text)


def readable_text(text: str, names: dict[str, str] | None = None) -> str:
    """`readable_html` as plain text, for a label that shows plain text only."""
    return html.unescape(re.sub(r"<[^>]+>", "", readable_html(text, names).replace("<sub>", "_").replace("<br>", "\n")))


def _symbols(text: str) -> str:
    """Escaped text with Greek letters and with the indices of the symbols; a longer name joined by '_' stays as it is."""
    text = html.escape(GREEK_RE.sub(lambda m: GREEK[m.group(1)], text), quote=False)
    text = text.replace("&lt;=", "≤").replace("&gt;=", "≥").replace("\n", "<br>")
    text = re.sub(r"\bsqrt ?(?=[\d(])", "√", text)
    text = _INDEX_RE.sub(lambda m: f"{m.group(1)}<sub>{m.group(2)}</sub>", text)
    return text.replace("^2", "²").replace("^3", "³").replace("^4", "⁴")


def tip_html(text: str, *notes: str, names: dict[str, str] | None = None) -> str:
    """The HTML of a tool tip: the help text (`readable_html`), then the `notes` as they are, in small print."""
    return "".join([f"<p>{readable_html(text, names)}</p>"] * bool(text)
                   + [f"<p><small>{html.escape(str(n), quote=False)}</small></p>" for n in notes if n])
