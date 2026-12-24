"""Calculation report of a session: a self-contained HTML file (and a PDF when PySide6 can write one) with the model summary,
the setup, the pictures of the setup and of the result contours, the extreme values per case, reactions and equilibrium,
safety factors, warnings and the settings of the analyses - in Czech or English.

    from feab.report import make_report
    make_report(session, ["Static"], "report.html", lang="cs", pdf=True)

The command `report` of the session (`feab.report.command`, loaded by `feab.app.extensions`) and the window (through that command)
use this. The package sits above `feab.app` and `feab.ui` (it draws with the viewer's scene); the window never imports it.
"""
from __future__ import annotations

from pathlib import Path

from feab.report.data import Doc, Options, build_document
from feab.report.labels import LANGS, tr
from feab.report import images, pdf as _pdf
from feab.report.html import render_html
from feab.report.docx import write_docx


def make_report(session, analyses: list[str], path: str | Path, *, pdf: bool = False, docx: bool = False,
                options: Options | None = None, **kw) -> dict:
    """Write the report of `analyses` to `path` (.html; with `pdf` also the same name with .pdf, with `docx` a Word
    document .docx). Options: `Options` fields as keywords (lang, fields, cases, images, max_cases, max_images, title,
    checks, verification, progress). Returns {"html", "pdf", "docx", "analyses", "images", "problems"}."""
    o = options or Options(**kw)
    if o.lang not in LANGS:
        raise ValueError(f"unknown language {o.lang!r} (known: {', '.join(LANGS)})")
    path = Path(path)
    if path.suffix.lower() in (".docx", ".pdf"):              # the HTML gets its own file beside the document asked for
        path = path.with_suffix(".html")
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        doc = build_document(session, list(analyses), o)
    finally:
        images.release()                                        # the OpenGL context of the pictures stays current in no thread
    title = o.title or tr(o.lang, "title")
    path.write_text(render_html(doc, title), encoding="utf-8")
    out = {"html": str(path), "pdf": "", "docx": "", "analyses": list(analyses), "images": doc.images,
           "problems": list(doc.problems)}
    if docx:
        write_docx(doc, path.with_suffix(".docx"), title)
        out["docx"] = str(path.with_suffix(".docx"))
    if pdf:
        pdf_path = path.with_suffix(".pdf")
        why = _pdf.write_pdf(doc, pdf_path, title)
        if why:
            out["problems"].append(f"{tr(o.lang, 'pdf_unavailable')} ({why})")
        else:
            out["pdf"] = str(pdf_path)
    return out
