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
