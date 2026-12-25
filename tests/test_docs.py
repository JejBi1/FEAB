"""The method documentation (docs/methods) covers every analysis type and calculator kind in English and Czech,
with the same entries and the same subsections in both languages. No solving and no import of the kernel: the analysis
types and the calculator kinds are read from the source by `ast` (importing numba and the kernels can take long)."""
import ast
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs" / "methods"
LANGS = ("en", "cs")
TEMPLATE = {"en": ["Purpose", "Method", "Why this option", "Internal procedure", "Checks", "Validation", "Sources"],
            "cs": ["Účel", "Metoda", "Proč tato volba", "Vnitřní postup", "Kontroly", "Ověření", "Zdroje"]}
FORBIDDEN_HEADINGS = ("black box", "černá skříňka")


def analysis_types() -> set[str]:
    """Keys of the dict TYPES in feab/analyses/__init__.py."""
    tree = ast.parse((ROOT / "feab" / "analyses" / "__init__.py").read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "TYPES" for t in node.targets):
            return {k.value for k in node.value.keys}
    raise AssertionError("TYPES not found in feab/analyses/__init__.py")


def calculator_kinds() -> set[str]:
    """Kinds of every @calculator("kind", ...) decorator in feab/ and feab_plugins/ (what feab.analytic.registry registers)."""
    out = set()
    for path in [*(ROOT / "feab").rglob("*.py"), *(ROOT / "feab_plugins").rglob("*.py")]:
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.ClassDef):
                for d in node.decorator_list:
                    if isinstance(d, ast.Call) and getattr(d.func, "id", getattr(d.func, "attr", "")) == "calculator" and d.args:
                        out.add(d.args[0].value)
    return out


def entries(path: Path) -> dict[str, list[str]]:
    """{entry key ('## key'): [its '### ' subsection headings]} in file order."""
    out: dict[str, list[str]] = {}
    current = None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("## "):
            current = line[3:].strip()
            assert current not in out, f"{path}: entry {current!r} twice"
            out[current] = []
        elif line.startswith("### "):
            assert current is not None, f"{path}: subsection before the first entry"
            out[current].append(line[4:].strip())
    return out


def files(lang: str) -> list[Path]:
    return sorted((DOCS / lang).glob("*.md"))


def all_keys(lang: str) -> set[str]:
    return {k for f in files(lang) for k in entries(f)}


def test_both_languages_have_the_same_non_empty_files():
    names = {lang: [f.name for f in files(lang)] for lang in LANGS}
    assert names["en"] and names["en"] == names["cs"]
    for lang in LANGS:
        for f in files(lang):
            assert f.read_text(encoding="utf-8").strip(), f
    readme = (DOCS / "README.md").read_text(encoding="utf-8")
    for lang in LANGS:
        for name in names[lang]:
            missing = [k for k in entries(DOCS / lang / name) if f"[{k}]({lang}/{name}#{k})" not in readme]
            assert not missing, f"README does not link the entries {missing} of {lang}/{name}"


@pytest.mark.parametrize("name", [f.name for f in files("en")])
def test_entries_and_subsections_match(name):
    en, cs = entries(DOCS / "en" / name), entries(DOCS / "cs" / name)
    assert list(en) == list(cs), f"{name}: the entries differ between en and cs"
    assert en, f"{name}: no entry"
    for key in en:
        assert en[key] == TEMPLATE["en"], f"en/{name} {key!r}: {en[key]}"
        assert cs[key] == TEMPLATE["cs"], f"cs/{name} {key!r}: {cs[key]}"


def test_every_analysis_type_has_an_entry():
    assert {"static", "modal", "frame_static"} <= analysis_types()
    for lang in LANGS:
        missing = sorted(analysis_types() - all_keys(lang))
        assert not missing, f"{lang}: no entry for the analysis type(s) {missing}"


def test_every_calculator_kind_has_an_entry():
    kinds = calculator_kinds()
    assert {"section", "beam", "column", "bolt_joint", "bolt_group", "weld"} <= kinds
    for lang in LANGS:
        missing = sorted(kinds - all_keys(lang))
        assert not missing, f"{lang}: no entry for the calculator kind(s) {missing}"


def test_no_black_box_heading():
    for path in [DOCS / "README.md", *files("en"), *files("cs")]:
        for line in path.read_text(encoding="utf-8").splitlines():
            if re.match(r"#+ ", line) or line.startswith("|"):
                assert not any(w in line.lower() for w in FORBIDDEN_HEADINGS), f"{path}: {line}"


# -- links and menu paths of all the documents --------------------------------------------------------------------------

def pages() -> list[Path]:
    """Every markdown page for a reader: the root, docs/ and the published modules (no working notes)."""
    out = [*ROOT.glob("*.md"), *(ROOT / "docs").rglob("*.md")]
    for readme in (ROOT / "modules").glob("*/README.md"):
        out += [readme, *(readme.parent / "docs").glob("*.md")]
    return sorted(p for p in out if not {"plan", "video"} & set(p.relative_to(ROOT).parts))


def prose(page: Path) -> str:
    """The text of a page without its code blocks."""
    return "".join(page.read_text(encoding="utf-8").split("```")[::2])


def anchors(page: Path) -> set[str]:
    """The anchors GitHub gives to the headings of a page (a repeated heading gets -1, -2 ...)."""
    out: set[str] = set()
    for line in prose(page).splitlines():
        if re.match(r"#+ ", line):
            head = re.sub(r"\[([^]]*)\]\([^)]*\)", r"\1", line.lstrip("# ").strip()).lower()
            slug = re.sub(r"[^\w -]", "", head).replace(" ", "-")
            n = next(i for i in range(len(out) + 1) if (f"{slug}-{i}" if i else slug) not in out)
            out.add(f"{slug}-{n}" if n else slug)
    return out


def test_links_between_the_documents_lead_somewhere():
    bad = []
    for page in pages():
        for url in re.findall(r"\]\(([^)\s]+)\)", re.sub(r"`[^`\n]*`", "", prose(page))):
            if re.match(r"[a-z]+:", url):
                continue
            name, _, anchor = url.partition("#")
            target = (page.parent / name).resolve() if name else page
            if not target.exists():
                bad.append(f"{page.relative_to(ROOT)}: {url} (no such file)")
            elif anchor and anchor not in anchors(target):
                bad.append(f"{page.relative_to(ROOT)}: {url} (no such heading)")
    assert not bad, "\n".join(bad)


def test_menu_paths_of_the_guide_are_in_the_window():
    """**File > Save As...** in the guide: every step is a text of the window in the language of the guide."""
    from feab.ui import i18n

    def plain(text: str) -> str:
        return text.replace("&", "").rstrip(". ").strip().lower()

    def texts(node: dict) -> list[tuple[str, str]]:
        return [p for k, v in node.items() for p in (texts(v) if isinstance(v, dict) else [(k, v)] if isinstance(v, str) else [])]

    pairs = texts(i18n.CS)
    for f in [ROOT / "feab" / "ui" / "data" / "cs.json", *(ROOT / "modules").glob("*/feab_*/window_cs.json")]:
        pairs += texts(json.loads(f.read_text(encoding="utf-8")))
    en = {plain(a) for a, _ in pairs}
    known = {"en": en, "cs": en | {plain(b) for _, b in pairs}}
    bad = []
    for lang in LANGS:
        for page in sorted((ROOT / "docs" / "guide" / lang).glob("*.md")):
            for path in re.findall(r"\*\*([^*\n]+)\*\*", page.read_text(encoding="utf-8")):
                if " > " in path and path not in ("Settings > Apps > FEAB", "Nastavení > Aplikace > FEAB"):        # Windows
                    bad += [f"{lang}/{page.name}: {s!r} in {path!r}" for s in path.split(" > ")
                            if plain(s) not in known[lang] and s != "Čeština"]        # a language keeps its own name
    assert not bad, "\n".join(bad)
