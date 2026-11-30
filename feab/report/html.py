"""HTML of a report from the blocks of `feab.report.data`: one self-contained file (CSS inline, pictures as base64 data
URIs), printable. The same blocks with `qt=True` give the plain rich text that QTextDocument draws into a PDF."""
from __future__ import annotations

import base64
import html as _html

from feab.report.data import Doc

_CSS = """
:root { --ink:#1d2733; --muted:#5c6b7a; --line:#c9d2dc; --head:#eef2f6; --err:#b3261e; --warn:#a15c00; --ok:#1b6e3c; }
* { box-sizing: border-box; }
body { font: 14px/1.45 "Segoe UI", "Helvetica Neue", Arial, sans-serif; color: var(--ink); margin: 0; background: #fff; }
main { max-width: 1040px; margin: 0 auto; padding: 24px 28px 48px; }
header { border-bottom: 3px solid var(--ink); margin-bottom: 18px; padding-bottom: 10px; }
h1.title { font-size: 28px; margin: 0 0 10px; }
h2 { font-size: 21px; margin: 34px 0 8px; border-bottom: 1px solid var(--line); padding-bottom: 4px; }
h3 { font-size: 16px; margin: 22px 0 6px; }
h4 { font-size: 14px; margin: 16px 0 4px; color: var(--muted); }
table { border-collapse: collapse; margin: 8px 0 14px; font-size: 13px; max-width: 100%; }
caption { text-align: left; font-weight: 600; padding: 6px 0 4px; }
th, td { border: 1px solid var(--line); padding: 3px 8px; text-align: left; vertical-align: top; }
th { background: var(--head); }
td.num { text-align: right; font-variant-numeric: tabular-nums; }
table.kv th { width: 34%; font-weight: 600; }
tr.sum td { background: #f3f9f5; font-weight: 600; }
tr.bad td { background: #fdeceb; font-weight: 600; color: var(--err); }
figure { margin: 14px 0 20px; break-inside: avoid; }
figure img { max-width: 100%; height: auto; border: 1px solid var(--line); }
figcaption { color: var(--muted); font-size: 12.5px; margin-top: 4px; }
p.note { border-left: 4px solid var(--line); padding: 4px 10px; margin: 6px 0; background: #fafbfc; }
p.note.error { border-color: var(--err); color: var(--err); }
p.note.warning { border-color: var(--warn); color: var(--warn); }
nav.toc ol { margin: 4px 0 0; padding-left: 22px; }
nav.toc li { margin: 1px 0; }
nav.toc a { color: inherit; text-decoration: none; }
.meta th { width: 18%; }
@media print { main { max-width: none; padding: 0; } h2 { break-after: avoid; } table, figure { break-inside: avoid; } }
@page { size: A4; margin: 16mm; }
"""


def _e(x) -> str:
    return _html.escape(str(x), quote=True)


def _is_num(text: str) -> bool:
    t = text.strip()
    if not t or t == "-":
        return False
    try:
        float(t.replace(",", "."))
        return True
    except ValueError:
        return False


def render_html(doc: Doc, title: str, *, qt: bool = False) -> str:
    """The report as HTML. `qt=True`: no CSS and no data URIs - tables with attributes and pictures `<img src="imgN">`
    (QTextDocument resources), as the PDF writer needs them."""
    out: list[str] = []
    toc = [(b["level"], b["id"], b["text"]) for b in doc.blocks if b["t"] == "h"]
    n1 = n2 = 0
    numbered: dict[str, str] = {}
    for lvl, hid, text in toc:
        if lvl == 1:
            n1, n2 = n1 + 1, 0
            numbered[hid] = f"{n1}"
        else:
            n2 += 1
            numbered[hid] = f"{n1}.{n2}"
    tattr = ' border="1" cellspacing="0" cellpadding="4" width="100%"' if qt else ""
    for b in doc.blocks:
        k = b["t"]
        if k == "title":
            out.append(f'<header><h1 class="title">{_e(b["text"])}</h1>')
            out.append(f'<table class="kv meta"{tattr}>' + "".join(f"<tr><th>{_e(a)}</th><td>{_e(v)}</td></tr>" for a, v in b["rows"]) + "</table>")
            if toc and not qt:
                out.append(f'<nav class="toc"><strong>{_e(doc.t("contents"))}</strong><ol>')
                for lvl, hid, text in toc:
                    if lvl == 1:
                        out.append(f'<li><a href="#{hid}">{_e(numbered[hid])}&nbsp; {_e(text)}</a></li>')
                out.append("</ol></nav>")
            out.append("</header>")
        elif k == "h":
            tag = f"h{b['level'] + 1}"
            out.append(f'<{tag} id="{b["id"]}">{_e(numbered[b["id"]])}&nbsp; {_e(b["text"])}</{tag}>')
        elif k == "p":
            out.append(f"<p>{_e(b['text'])}</p>")
        elif k == "note":
            lv = b["level"]
            prefix = doc.t(f"level_{lv}")
            style = {"error": ' style="color:#b3261e"', "warning": ' style="color:#a15c00"', "info": ""}[lv] if qt else ""
            out.append(f'<p class="note {lv}"{style}><strong>{_e(prefix)}:</strong> {_e(b["text"])}</p>')
        elif k == "kv":
            cap = f"<caption>{_e(b['caption'])}</caption>" if b.get("caption") else ""
            rows = "".join(f"<tr><th>{_e(a)}</th><td>{_e(v)}</td></tr>" for a, v in b["rows"])
            out.append(f'<table class="kv"{tattr}>{cap}{rows}</table>')
        elif k == "table":
            cap = f"<caption>{_e(b['caption'])}</caption>" if b.get("caption") else ""
            head = "".join(f"<th>{_e(h)}</th>" for h in b["head"])
            rows = []
            for i, r in enumerate(b["rows"]):
                cls = b["cls"][i] if i < len(b["cls"]) else ""
                tds = "".join(f'<td class="num"{" align=right" if qt else ""}>{_e(c)}</td>' if _is_num(c) else f"<td>{_e(c)}</td>" for c in r)
                rows.append(f'<tr class="{cls}">{tds}</tr>' if cls else f"<tr>{tds}</tr>")
            out.append(f"<table{tattr}>{cap}<tr>{head}</tr>{''.join(rows)}</table>")
        elif k == "img":
            if qt:
                out.append(f'<p><img src="{b["name"]}" width="640"><br><i>{_e(b["caption"])}</i></p>')
            else:
                data = base64.b64encode(b["png"]).decode("ascii")
                out.append(f'<figure><img alt="{_e(b["caption"])}" src="data:image/png;base64,{data}"><figcaption>{_e(b["caption"])}</figcaption></figure>')
    body = "\n".join(out)
    if qt:
        return f'<html><head><meta charset="utf-8"></head><body style="font-family:Arial; font-size:9pt">{body}</body></html>'
    return (f'<!doctype html>\n<html lang="{doc.lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">'
            f"<title>{_e(title)}</title><style>{_CSS}</style></head><body><main>\n{body}\n</main></body></html>\n")
