"""Engineering symbols written properly: 'F_M,max <= F_M,zul' -> F<sub>M,max</sub> ≤ F<sub>M,zul</sub>.

`symbol_html(text)` turns the plain notation of the engine (index after '_', Greek letters spelled out, '<=') into HTML
for Qt rich text: Greek names become letters, the index after '_' a subscript (up to a space or an operator), '<=' and
'>=' the signs ≤ ≥. `RichDelegate` draws table cells with it (the item keeps the plain text: copying, sorting, tests);
a QLabel shows it with `Qt.TextFormat.RichText`.

`literal(text)` is for the widgets without a plain-text switch (a tool tip, the label of QInputDialog): a name from a
project file that looks like HTML is shown as it is, not read as HTML (see `feab.ui.dialogs`)."""
from __future__ import annotations

import html
import re

from PySide6.QtCore import QSize
from PySide6.QtGui import QAbstractTextDocumentLayout, QPalette, Qt, QTextDocument
from PySide6.QtWidgets import QStyle, QStyledItemDelegate, QStyleOptionViewItem

GREEK = {"alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ", "Delta": "Δ", "epsilon": "ε", "eps": "ε", "zeta": "ζ", "eta": "η",
         "theta": "θ", "kappa": "κ", "lambda": "λ", "mu": "μ", "nu": "ν", "xi": "ξ", "pi": "π", "rho": "ρ", "sigma": "σ",
         "tau": "τ", "phi": "φ", "chi": "χ", "psi": "ψ", "omega": "ω", "Omega": "Ω", "Phi": "Φ", "Sigma": "Σ"}
_GREEK_RE = re.compile(r"(?<![A-Za-z])(" + "|".join(sorted(GREEK, key=len, reverse=True)) + r")(?![a-z])")
STRENGTH = {"Rp0.2": "p0,2", "Rp02": "p0,2", "Rm": "m", "ReH": "eH", "Re": "e"}   # strengths of a material: R + index
_STRENGTH_RE = re.compile(r"\b(Rp0\.2|Rp02|Rm|ReH|Re)\b")
_SUB_RE = re.compile(r"(?<=[^\s_(])_([^\s_<>=+*/()\[\]]+)")


def greek(text: str) -> str:
    """Greek letters spelled out ('sigma_a', 'tau', 'Delta T') written as letters."""
    return _GREEK_RE.sub(lambda m: GREEK[m.group(1)], text)


def symbol_html(text: str) -> str:
    """HTML of a text with engineering symbols (see the module text); plain text stays as it is (escaped)."""
    t = html.escape(greek(str(text)), quote=False)
    t = t.replace("&lt;=", "≤").replace("&gt;=", "≥")
    t = _STRENGTH_RE.sub(lambda m: f"R<sub>{STRENGTH[m.group(1)]}</sub>", t)
    return _SUB_RE.sub(_sub, t)


def literal(text: str) -> str:
    """`text` for a widget that takes HTML when the text looks like HTML (`Qt.mightBeRichText`: a tool tip, the label of
    QInputDialog), shown as it is: such a text comes escaped, with its line breaks; any other text stays as it is. A name
    '<img src="file://host/share/x.png">' would otherwise make Qt read that network path."""
    text = str(text)
    if not Qt.mightBeRichText(text):
        return text
    return '<p style="white-space:pre-wrap">' + html.escape(text, quote=False) + "</p>"


def _sub(m: re.Match) -> str:
    """The index as a subscript; a comma or a full stop that ends it belongs to the sentence ('F_Q, mu_T')."""
    idx = m.group(1)
    core = idx.rstrip(",.;:")
    return f"<sub>{core}</sub>{idx[len(core):]}"


class RichDelegate(QStyledItemDelegate):
    """Draws the text of a cell as `symbol_html` (subscripts, Greek letters)."""

    def _doc(self, option: QStyleOptionViewItem, text: str) -> QTextDocument:
        doc = QTextDocument()
        doc.setDefaultFont(option.font)
        doc.setDocumentMargin(2)
        doc.setHtml(symbol_html(text))
        return doc

    def paint(self, painter, option, index) -> None:
        opt = QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        text, opt.text = opt.text, ""
        style = opt.widget.style() if opt.widget else None
        if style is not None:
            style.drawControl(QStyle.ControlElement.CE_ItemViewItem, opt, painter, opt.widget)
        doc = self._doc(opt, text)
        ctx = QAbstractTextDocumentLayout.PaintContext()
        role = QPalette.ColorRole.HighlightedText if opt.state & QStyle.StateFlag.State_Selected else QPalette.ColorRole.Text
        fg = index.data(9)                                  # Qt.ForegroundRole: a coloured cell keeps its colour
        ctx.palette.setColor(QPalette.ColorRole.Text, fg.color() if fg is not None and not opt.state & QStyle.StateFlag.State_Selected
                             else opt.palette.color(role))
        painter.save()
        painter.translate(opt.rect.topLeft())
        painter.setClipRect(opt.rect.translated(-opt.rect.topLeft()))
        doc.documentLayout().draw(painter, ctx)
        painter.restore()

    def sizeHint(self, option, index) -> QSize:
        opt = QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        doc = self._doc(opt, opt.text)
        return QSize(int(doc.idealWidth()) + 6, max(int(doc.size().height()), super().sizeHint(option, index).height()))
