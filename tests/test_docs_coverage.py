"""Verify that the user guide and MCP documentation cover every analysis type, feature, calculator and command."""
from __future__ import annotations

import os
import re
from pathlib import Path

from feab.app import Session
from feab.app.session import command_functions

ROOT = Path(__file__).resolve().parent.parent
GUIDE_CS = ROOT / "docs" / "guide" / "cs"
GUIDE_EN = ROOT / "docs" / "guide" / "en"
MCP_CS = ROOT / "docs" / "mcp" / "cs.md"
MCP_EN = ROOT / "docs" / "mcp" / "en.md"


def _all_guide_text(folder: Path) -> str:
    return "\n".join(p.read_text(encoding="utf-8") for p in sorted(folder.glob("*.md")))


def test_guide_languages_have_same_chapters() -> None:
    cs_files = sorted(p.name for p in GUIDE_CS.glob("*.md"))
    en_files = sorted(p.name for p in GUIDE_EN.glob("*.md"))
    assert cs_files == en_files
    assert "09_window.md" in cs_files


def test_guide_covers_all_analyses_features_and_calculators() -> None:
    session = Session(in_process=True)
    analyses = list(session.run("analysis_types")["types"].keys())
    features = list(session.run("feature_kinds").keys())
    calculators = list(session.run("calculator_kinds").keys())

    for lang, folder in (("cs", GUIDE_CS), ("en", GUIDE_EN)):
        text = _all_guide_text(folder)
        missing_analyses = [k for k in analyses if k not in text]
        missing_features = [k for k in features if k not in text]
        missing_calcs = [k for k in calculators if k not in text]
        assert not missing_analyses, f"Missing analyses in {lang} guide: {missing_analyses}"
        assert not missing_features, f"Missing features in {lang} guide: {missing_features}"
        assert not missing_calcs, f"Missing calculators in {lang} guide: {missing_calcs}"


def test_mcp_docs_cover_command_functions() -> None:
    published = {"feab", "feab_plugins"} | {p.parent.name for p in ROOT.glob("modules/*/feab_*/__init__.py")
                                            if (p.parents[1] / "README.md").is_file()}    # not local modules
    cmds = sorted(k for k, f in command_functions().items() if f.__module__.split(".")[0] in published)
    for lang, path in (("cs", MCP_CS), ("en", MCP_EN)):
        text = path.read_text(encoding="utf-8")
        missing = [c for c in cmds if c not in text]
        assert not missing, f"Missing commands in {path}: {missing}"


def test_guide_images_exist() -> None:
    img_re = re.compile(r"!\[[^\]]*\]\(([^)]+)\)")
    for folder in (GUIDE_CS, GUIDE_EN):
        for md in sorted(folder.glob("*.md")):
            text = md.read_text(encoding="utf-8")
            for rel in img_re.findall(text):
                target = (md.parent / rel).resolve()
                assert target.is_file(), f"Missing image {rel} referenced in {md}"
                assert target.stat().st_size > 0, f"Empty image {target}"


def test_exported_html_and_pdf_exist() -> None:
    guide = ROOT / "docs" / "guide"
    for name in ("FEAB_prirucka_cs.html", "FEAB_prirucka_cs.pdf", "FEAB_guide_en.html", "FEAB_guide_en.pdf"):
        p = guide / name
        if name.endswith(".pdf") and not p.is_file() and os.environ.get("CI"):
            continue                                      # git ignores *.pdf: a fresh checkout (CI) has only the HTML
        assert p.is_file(), f"Missing exported guide {p}"
        assert p.stat().st_size > 10_000, f"Exported guide {p} looks empty"


def test_docs_are_whole_utf8_text() -> None:
    """Every page of docs/ is UTF-8 text without control bytes (a NUL makes git treat it as binary), ends with a line
    break (a page cut short ends in the middle of a line); the exported guides hold no NUL and no empty paragraph."""
    pages = sorted(p for p in (ROOT / "docs").rglob("*.md") if "video" not in p.relative_to(ROOT).parts)
    assert len(pages) >= 40
    bad = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f\x7f]")
    for p in pages:
        text = p.read_bytes().decode("utf-8")
        assert not bad.search(text), f"control byte in {p}"
        assert text.endswith("\n") and text.strip(), f"{p} does not end with a line break"
    for name in ("FEAB_prirucka_cs.html", "FEAB_guide_en.html"):
        html = (ROOT / "docs" / "guide" / name).read_bytes().decode("utf-8")
        assert "\x00" not in html and "<p></p>" not in html, name


def _flat(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def _md_units(page: Path) -> list[str]:
    """The paragraphs and list items of a page as plain text, as the exported guide shows them (no code blocks,
    tables, images, headings or the navigation line)."""
    out, cur, fence = [], [], False
    for i, line in enumerate(page.read_text(encoding="utf-8").splitlines() + [""]):
        s = line.strip()
        if s.startswith("```"):
            fence, cur = not fence, []
            continue
        if fence or (i <= 3 and s.startswith(("[Obsah průvodce]", "[Guide contents]"))):
            continue
        item = re.match(r"(>\s*)?([-*+]|\d+[.)])\s+", s) or s.startswith(">")
        if not s or s.startswith(("|", "#", "![", "<")) or item:
            out += [" ".join(cur)] if cur else []
            cur = [re.sub(r"^(>\s*)?([-*+]|\d+[.)])?\s*", "", s)] if item else []
            continue
        cur.append(s)
    units = []
    for u in out:
        code: list[str] = []
        u = re.sub(r"`([^`]+)`", lambda m: code.append(m.group(1)) or f"\0{len(code) - 1}\0", u)
        u = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", re.sub(r"!\[[^\]]*\]\([^)]*\)", "", u))
        u = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"\1", u.replace("**", "")).replace("<sub>", "").replace("</sub>", "")
        u = _flat(re.sub(r"\0([0-9]+)\0", lambda m: code[int(m.group(1))], u))
        units += [u] if len(u) >= 20 else []
    return units


def test_exported_html_guides_say_what_the_markdown_says() -> None:
    """The HTML guides (opened by Help, shipped by the setups) are exported from docs/guide/<lang>/*.md and
    docs/mcp/<lang>.md by tools/export_guide_docs.py: every paragraph and list item of the markdown is in them, so a
    page edited without a new export (or an HTML item cut short) fails here (the exact check of every chapter, code,
    tables and headings too, is test_exported_html_guides_are_the_export_of_the_markdown)."""
    import html

    for name, lang in (("FEAB_guide_en.html", "en"), ("FEAB_prirucka_cs.html", "cs")):
        s = (ROOT / "docs" / "guide" / name).read_text(encoding="utf-8")
        s = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", s, flags=re.S)
        s = re.sub(r"</?(strong|em|code|a|sub|sup|span|b|i)\b[^>]*>", "", s)          # inline: no space
        text = _flat(html.unescape(re.sub(r"<[^>]+>", " ", s)))
        pages = sorted((ROOT / "docs" / "guide" / lang).glob("*.md")) + [ROOT / "docs" / "mcp" / f"{lang}.md"]
        missing = [f"{p.name}: {u[:100]}" for p in pages for u in _md_units(p) if u not in text]
        assert not missing, f"{name} is older than the markdown (run tools/export_guide_docs.py): {missing[:5]}"


def test_exported_html_guides_are_the_export_of_the_markdown() -> None:
    """Each chapter of the HTML guides is what tools/export_guide_docs.py makes of its page now (paragraphs, lists,
    code, tables, headings, images), and there are no others; the exporter is not in the repository (a fresh checkout
    skips this)."""
    import importlib.util

    tool = ROOT / "tools" / "export_guide_docs.py"
    if not tool.is_file():
        import pytest
        pytest.skip("tools/export_guide_docs.py is not here")
    spec = importlib.util.spec_from_file_location("feab_export_guide_docs", tool)
    egd = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(egd)
    for name, lang in (("FEAB_guide_en.html", "en"), ("FEAB_prirucka_cs.html", "cs")):
        stored = (ROOT / "docs" / "guide" / name).read_bytes().decode("utf-8").replace("\r\n", "\n")
        pages = sorted((ROOT / "docs" / "guide" / lang).glob("*.md")) + [ROOT / "docs" / "mcp" / f"{lang}.md"]
        assert stored.count('<section id="chapter-') == len(pages), name
        for idx, p in enumerate(pages):
            _, body = egd._md_to_html(p.read_text(encoding="utf-8"), p.parent, qt=False, resources={},
                                      chapter_prefix=f"ch{idx}-")
            assert f'<section id="chapter-{idx}">{body}</section>' in stored, (
                f"{name}, chapter {idx} ({p.name}) is older than the markdown: run tools/export_guide_docs.py")
