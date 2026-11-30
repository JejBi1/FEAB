"""PDF of a report with the PDF writer of PySide6 (Qt), when PySide6 is installed - no PDF library is added to FEAB. The blocks
are drawn as Qt rich text (`html.render_html(qt=True)`), pictures as document resources."""
from __future__ import annotations

import threading
from pathlib import Path

from feab.report.data import Doc
from feab.report.html import render_html


def available() -> bool:
    """True when this process can write a PDF now: PySide6 is installed and a Qt application exists or can be made here
    (Qt creates its application in the main thread only)."""
    try:
        from PySide6.QtGui import QGuiApplication, QPdfWriter  # noqa: F401
    except Exception:                                           # noqa: BLE001 - no PySide6
        return False
    return QGuiApplication.instance() is not None or threading.current_thread() is threading.main_thread()


def write_pdf(doc: Doc, path: str | Path, title: str) -> str:
    """Write the PDF; returns "" on success, else the reason it could not be made."""
    if not available():
        return "no PySide6 / Qt application in this thread"
    try:
        from PySide6.QtCore import QMarginsF, QUrl
        from PySide6.QtGui import QGuiApplication, QImage, QPageLayout, QPageSize, QPdfWriter, QTextDocument
        app = QGuiApplication.instance() or QGuiApplication(["feab"])        # noqa: F841 - keeps the application alive
        writer = QPdfWriter(str(path))
        writer.setTitle(title)
        writer.setCreator("FEAB")
        writer.setPageSize(QPageSize(QPageSize.PageSizeId.A4))
        writer.setPageMargins(QMarginsF(14, 14, 14, 14), QPageLayout.Unit.Millimeter)
        td = QTextDocument()
        for b in doc.blocks:
            if b["t"] == "img":
                td.addResource(QTextDocument.ResourceType.ImageResource, QUrl(b["name"]), QImage.fromData(b["png"], "PNG"))
        td.setHtml(render_html(doc, title, qt=True))
        td.print_(writer)
    except Exception as e:                                      # noqa: BLE001 - the HTML report is written anyway
        return f"{type(e).__name__}: {e}"
    return ""
