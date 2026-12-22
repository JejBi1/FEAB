"""The report as a Word document (.docx, Office Open XML) from the same blocks as the HTML (`feab.report.data.Doc`),
written with the standard library only (zip + WordprocessingML): headings (styles Heading 1-3, numbered like the HTML),
paragraphs, notes (bold level word), tables with a bold header row and a caption, key-value tables, pictures (PNG, at most
16 cm wide) with a caption. Word, LibreOffice and Google Docs open it; the styles are editable in Word.
"""
from __future__ import annotations

import re
import struct
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape as _escape

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
R = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
EMU_PER_CM = 360000
MAX_WIDTH_CM = 16.0

CONTENT_TYPES = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
<Default Extension="xml" ContentType="application/xml"/>
<Default Extension="png" ContentType="image/png"/>
<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>
<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>
</Types>"""
RELS = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>
</Relationships>"""


def _style(sid: str, name: str, size: int, bold: bool = False, based: str = "Normal", space: int = 120, keep: bool = False,
           color: str = "") -> str:
    rpr = f'<w:sz w:val="{size}"/>' + ("<w:b/>" if bold else "") + (f'<w:color w:val="{color}"/>' if color else "")
    ppr = f'<w:spacing w:before="{space}" w:after="80"/>' + ("<w:keepNext/>" if keep else "")
    return (f'<w:style w:type="paragraph" w:styleId="{sid}"><w:name w:val="{name}"/><w:basedOn w:val="{based}"/>'
            f'<w:qFormat/><w:pPr>{ppr}</w:pPr><w:rPr>{rpr}</w:rPr></w:style>')


STYLES = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:styles xmlns:w="{W}">'
          '<w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Calibri" w:hAnsi="Calibri" w:cs="Calibri"/>'
          '<w:sz w:val="21"/><w:lang w:val="cs-CZ"/></w:rPr></w:rPrDefault></w:docDefaults>'
          '<w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/><w:qFormat/>'
          '<w:pPr><w:spacing w:after="80"/></w:pPr></w:style>'
          + _style("Title", "Title", 40, True, space=0)
          + _style("Heading1", "heading 1", 32, True, space=360, keep=True, color="1F3864")
          + _style("Heading2", "heading 2", 26, True, space=240, keep=True, color="1F3864")
          + _style("Heading3", "heading 3", 22, True, space=200, keep=True)
          + _style("Caption", "caption", 18, False, space=40)
          + '<w:style w:type="table" w:styleId="TableGrid"><w:name w:val="Table Grid"/><w:tblPr><w:tblBorders>'
          + "".join(f'<w:{s} w:val="single" w:sz="4" w:space="0" w:color="999999"/>'
                    for s in ("top", "left", "bottom", "right", "insideH", "insideV"))
          + '</w:tblBorders><w:tblCellMar><w:left w:w="80" w:type="dxa"/><w:right w:w="80" w:type="dxa"/></w:tblCellMar>'
          '</w:tblPr></w:style></w:styles>')


_ILLEGAL = re.compile("[^\t\n\r\x20-\ud7ff\ue000-\ufffd\U00010000-\U0010ffff]")


def escape(text: str) -> str:
    """Text of an XML element or attribute; characters that XML forbids (control characters of an imported name) are left
    out: with one of them Word does not open the file."""
    return _escape(_ILLEGAL.sub("", text), {'"': "&quot;"})


def _run(text: str, bold: bool = False, size: int = 0) -> str:
    rpr = ("<w:b/>" if bold else "") + (f'<w:sz w:val="{size}"/>' if size else "")
    return f'<w:r>{f"<w:rPr>{rpr}</w:rPr>" if rpr else ""}<w:t xml:space="preserve">{escape(str(text))}</w:t></w:r>'


def _para(text: str = "", style: str = "", runs: str = "") -> str:
    ppr = f'<w:pPr><w:pStyle w:val="{style}"/></w:pPr>' if style else ""
    return f"<w:p>{ppr}{runs or (_run(text) if text else '')}</w:p>"


def _table(head: list[str] | None, rows: list[list], size: int = 18) -> str:
    def cell(v, bold=False):
        return f'<w:tc><w:tcPr><w:tcW w:w="0" w:type="auto"/></w:tcPr><w:p>{_run(v, bold, size)}</w:p></w:tc>'
    body = ""
    if head:
        body += '<w:tr><w:trPr><w:tblHeader/></w:trPr>' + "".join(cell(h, True) for h in head) + "</w:tr>"
    for r in rows:
        body += "<w:tr>" + "".join(cell(v, bold=(head is None and i == 0)) for i, v in enumerate(r)) + "</w:tr>"
    return ('<w:tbl><w:tblPr><w:tblStyle w:val="TableGrid"/><w:tblW w:w="0" w:type="auto"/></w:tblPr>'
            f"{body}</w:tbl>" + _para())


def png_size(png: bytes) -> tuple[int, int]:
    """(width, height) in pixels from the IHDR chunk of a PNG."""
    if png[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError("not a PNG")
    return struct.unpack(">II", png[16:24])


def _image(rid: str, n: int, png: bytes, name: str) -> str:
    w, h = png_size(png)
    cx = int(min(MAX_WIDTH_CM, w / 96 * 2.54) * EMU_PER_CM)
    cy = int(cx * h / max(w, 1))
    return ('<w:p><w:r><w:drawing><wp:inline distT="0" distB="0" distL="0" distR="0" '
            'xmlns:wp="http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing">'
            f'<wp:extent cx="{cx}" cy="{cy}"/><wp:docPr id="{n}" name="{escape(name)}"/>'
            '<a:graphic xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main">'
            '<a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/picture">'
            '<pic:pic xmlns:pic="http://schemas.openxmlformats.org/drawingml/2006/picture">'
            f'<pic:nvPicPr><pic:cNvPr id="{n}" name="{escape(name)}"/><pic:cNvPicPr/></pic:nvPicPr>'
            f'<pic:blipFill><a:blip r:embed="{rid}"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
            f'<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm>'
            '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic></a:graphicData></a:graphic>'
            "</wp:inline></w:drawing></w:r></w:p>")


def write_docx(doc, path: str | Path, title: str) -> int:
    """Write the blocks of `doc` as a .docx to `path`; returns the number of pictures."""
    body, media, num = [], [], [0, 0, 0]
    for b in doc.blocks:
        k = b["t"]
        if k == "title":
            body.append(_para(b["text"] or title, "Title"))
            body.append(_table(None, [list(r) for r in b["rows"]]))
        elif k == "h":
            lvl = min(int(b["level"]), 3)
            num[lvl - 1] += 1
            for i in range(lvl, 3):
                num[i] = 0
            label = ".".join(str(x) for x in num[:lvl])
            body.append(_para(f"{label}  {b['text']}", f"Heading{lvl}"))
        elif k == "p":
            body.append(_para(b["text"]))
        elif k == "note":
            body.append(_para(runs=_run(doc.t(f"level_{b['level']}") + ": ", True) + _run(b["text"])))
        elif k == "table":
            if b.get("caption"):
                body.append(_para(b["caption"], "Caption"))
            body.append(_table(b["head"], b["rows"]))
        elif k == "kv":
            if b.get("caption"):
                body.append(_para(b["caption"], "Caption"))
            body.append(_table(None, [list(r) for r in b["rows"]]))
        elif k == "img":
            media.append(b["png"])
            body.append(_image(f"rIdImg{len(media)}", len(media), b["png"], b.get("name", f"img{len(media)}")))
            body.append(_para(b["caption"], "Caption"))
    sect = ('<w:sectPr><w:pgSz w:w="11906" w:h="16838"/><w:pgMar w:top="1134" w:right="1134" w:bottom="1134" '
            'w:left="1134" w:header="567" w:footer="567" w:gutter="0"/></w:sectPr>')
    document = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:document xmlns:w="{W}" xmlns:r="{R}">'
                f'<w:body>{"".join(body)}{sect}</w:body></w:document>')
    rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rIdStyles" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" '
            'Target="styles.xml"/>'
            + "".join(f'<Relationship Id="rIdImg{i + 1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/'
                      f'relationships/image" Target="media/image{i + 1}.png"/>' for i in range(len(media)))
            + "</Relationships>")
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", CONTENT_TYPES)
        z.writestr("_rels/.rels", RELS)
        z.writestr("word/document.xml", document)
        z.writestr("word/styles.xml", STYLES)
        z.writestr("word/_rels/document.xml.rels", rels)
        for i, png in enumerate(media):
            z.writestr(f"word/media/image{i + 1}.png", png)
    return len(media)
