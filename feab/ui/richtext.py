"""Engineering symbols written properly: 'F_M,max <= F_M,zul' -> F<sub>M,max</sub> ≤ F<sub>M,zul</sub>.

`symbol_html(text)` turns the plain notation of the engine (index after '_', Greek letters spelled out, '<=') into HTML
for Qt rich text: Greek names become letters, the index after '_' a subscript (up to a space or an operator), the power after
'^' a superscript, '<=' and '>=' the signs ≤ ≥, 'sqrt(' the root √(, 'int' the integral ∫. `RichDelegate` draws table cells with
it (the item keeps the plain text: copying, sorting, tests); a QLabel shows it with `Qt.TextFormat.RichText`.

`RichHeader` is a table header whose titles have symbols. The tool tips of the forms: `feab.ui.tips`.

`literal(text)` is for the widgets without a plain-text switch (a tool tip, the label of QInputDialog): a name from a
project file that looks like HTML is shown as it is, not read as HTML (see `feab.ui.dialogs`)."""
from __future__ import annotations

import html
import re

from PySide6.QtCore import QSize
from PySide6.QtGui import QAbstractTextDocumentLayout, QPalette, Qt, QTextDocument
from PySide6.QtWidgets import QHeaderView, QStyle, QStyledItemDelegate, QStyleOptionHeader, QStyleOptionViewItem

from feab.ui.tips import GREEK, GREEK_RE

_SIGN = {"perp": "⊥", "par": "∥"}                                     # s_perp, t_par: the stresses in the throat of a weld
STRENGTH = {"Rp0.2": "p0,2", "Rp02": "p0,2", "Rm": "m", "ReH": "eH", "Re": "e"}   # strengths of a material: R + index
_STRENGTH_RE = re.compile(r"\b(Rp0\.2|Rp02|Rm|ReH|Re)\b(,(?:max|min)\b)?")
_SUB_RE = re.compile(r"(?<=[^\s_(])_([^\s_<>=+*/^()\[\]|]+)")
_INT_RE = re.compile(r"\bint\b(?= )")
_SUP_RE = re.compile(r"\^(?:\(([^()]+)\)|(-?\w+(?:\.\d+)?))")            # d^2, 10^6, K^-1, (S_D / S)^k, 2^(n-1)


def greek(text: str) -> str:
    """Greek letters spelled out ('sigma_a', 'tau', 'Delta T') written as letters."""
    return GREEK_RE.sub(lambda m: GREEK[m.group(1)], text)


def symbol_html(text: str) -> str:
    """HTML of a text with engineering symbols (see the module text); plain text stays as it is (escaped)."""
    t = html.escape(greek(str(text)), quote=False)
    t = t.replace("&lt;=", "≤").replace("&gt;=", "≥").replace("sqrt(", "√(").replace("+-", "±")
    t = _INT_RE.sub("∫", t)
    t = _STRENGTH_RE.sub(lambda m: f"R<sub>{STRENGTH[m.group(1)]}{m.group(2) or ''}</sub>", t)
    return _SUP_RE.sub(lambda m: f"<sup>{m.group(1) or m.group(2)}</sup>", _SUB_RE.sub(_sub, t))


def symbol_tip(text: str) -> str:
    """A tool tip with the symbols of `symbol_html`; as HTML a long one is broken into lines."""
    return f"<qt>{symbol_html(text)}</qt>" if text else ""


def literal(text: str) -> str:
    """`text` for a widget that takes HTML when the text looks like HTML (`Qt.mightBeRichText`: a tool tip, the label of
    QInputDialog), shown as it is: such a text comes escaped, with its line breaks; any other text stays as it is. A name
    '<img src="file://host/share/x.png">' would otherwise make Qt read that network path. Every line is looked at: Qt itself
    goes by the first one, and a text put before the name must not switch the escaping off."""
    text = str(text)
    if not any(Qt.mightBeRichText(line) for line in text.split("\n")):
        return text
    return '<p style="white-space:pre-wrap">' + html.escape(text, quote=False) + "</p>"


def _sub(m: re.Match) -> str:
    """The index as a subscript; a comma or a full stop that ends it belongs to the sentence ('F_Q, mu_T')."""
    idx = m.group(1)
    core = idx.rstrip(",.;:")
    return f"<sub>{_SIGN.get(core, core)}</sub>{idx[len(core):]}"


def _document(font, text: str) -> QTextDocument:
    doc = QTextDocument()
    doc.setDefaultFont(font)
    doc.setDocumentMargin(0)
    doc.setHtml(symbol_html(text))
    return doc


def symbol_width(font, text: str) -> int:
    """The width [px] of a text drawn by `draw_symbols`."""
    return int(_document(font, text).idealWidth()) + 1


def draw_symbols(painter, rect, text: str, left: bool = False) -> None:
    """Draw one line of `symbol_html` in the colour of the pen, in the middle of `rect` (`left`: at its left side)."""
    doc = _document(painter.font(), text)
    ctx = QAbstractTextDocumentLayout.PaintContext()
    ctx.palette.setColor(QPalette.ColorRole.Text, painter.pen().color())
    painter.save()
    dx = 0.0 if left else (rect.width() - doc.idealWidth()) / 2.0
    painter.translate(rect.x() + dx, rect.y() + (rect.height() - doc.size().height()) / 2.0)
    doc.documentLayout().draw(painter, ctx)
    painter.restore()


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
        shift = max(opt.rect.width() - int(doc.idealWidth()), 0) if opt.displayAlignment & Qt.AlignmentFlag.AlignRight else 0
        painter.save()
        painter.setClipRect(opt.rect)
        painter.translate(opt.rect.x() + shift, opt.rect.y() + max((opt.rect.height() - doc.size().height()) / 2.0, 0.0))
        doc.documentLayout().draw(painter, ctx)
        painter.restore()

    def sizeHint(self, option, index) -> QSize:
        opt = QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        doc = self._doc(opt, opt.text)
        return QSize(int(doc.idealWidth()) + 6, max(int(doc.size().height()), super().sizeHint(option, index).height()))


class RichHeader(QHeaderView):
    """The horizontal header of a table whose titles are drawn as `symbol_html` (subscripts, Greek letters); a title may have
    several lines."""

    def __init__(self, parent=None) -> None:
        super().__init__(Qt.Orientation.Horizontal, parent)
        self.setSectionsClickable(True)
        self.setHighlightSections(False)

    def _doc(self, section: int) -> QTextDocument:
        text = str(self.model().headerData(section, Qt.Orientation.Horizontal, Qt.ItemDataRole.DisplayRole) or "")
        doc = QTextDocument()
        doc.setDefaultFont(self.font())
        doc.setDocumentMargin(3)
        doc.setHtml('<div align="center">' + symbol_html(text).replace("\n", "<br>") + "</div>")
        return doc

    def sectionSizeFromContents(self, section: int) -> QSize:
        doc = self._doc(section)
        return QSize(int(doc.idealWidth()) + 8, int(doc.size().height()) + 2)

    def paintSection(self, painter, rect, section: int) -> None:
        opt = QStyleOptionHeader()
        self.initStyleOption(opt)
        self.initStyleOptionForIndex(opt, section)
        opt.rect, opt.text = rect, ""
        painter.save()
        self.style().drawControl(QStyle.ControlElement.CE_Header, opt, painter, self)
        painter.restore()
        doc = self._doc(section)
        doc.setTextWidth(rect.width())
        ctx = QAbstractTextDocumentLayout.PaintContext()
        ctx.palette.setColor(QPalette.ColorRole.Text, opt.palette.color(QPalette.ColorRole.ButtonText))
        painter.save()
        painter.setClipRect(rect)
        painter.translate(rect.x(), rect.y() + max((rect.height() - doc.size().height()) / 2.0, 0.0))
        doc.documentLayout().draw(painter, ctx)
        painter.restore()
