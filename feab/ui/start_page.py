"""The start page of the window: new / open / import STEP, the recent projects and a gallery of solved examples.

`load_gallery(folder)` reads `examples/gallery/index.json` (made by `examples/gallery/make_gallery.py`): the entries whose
project file exists and whose optional modules are here, with the title and text in the language of the window. `StartPage` shows them as cards (picture,
title, text, tags); a click asks the window to open a copy of the example and solve it (`exampleChosen(name)`)."""
from __future__ import annotations

import json
from pathlib import Path

from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import (QFrame, QGridLayout, QHBoxLayout, QLabel, QListWidget, QListWidgetItem, QPushButton, QScrollArea,
                               QToolButton, QVBoxLayout, QWidget)

from feab import modules
from feab.ui import i18n
from feab.ui.richtext import literal, symbol_tip

GALLERY = Path(__file__).resolve().parents[2] / "examples" / "gallery"
CARD = QSize(260, 162)                    # picture size of a card (the pictures are 400 x 250)
COLUMNS = 3


def load_gallery(folder: Path = GALLERY, lang: str | None = None) -> list[dict]:
    """The examples of the gallery in its order: name, file (absolute), image (absolute or None), analysis, title, text,
    tags; Czech texts when `lang` (default: the language of the window) is 'cs'. [] without the index."""
    index = folder / "index.json"
    if not index.is_file():
        return []
    cs = (lang or i18n.language()) == "cs"
    out = []
    for e in json.loads(index.read_text(encoding="utf-8")):
        f = folder / e["file"]
        if not f.is_file():
            continue
        needs = json.loads(f.read_text(encoding="utf-8")).get("modules", {}).values()
        if not set(needs) <= {m.name for m in modules.active()}:
            continue
        img = folder / e.get("image", "")
        out.append({"name": e["name"], "file": f, "image": img if img.is_file() else None, "analysis": e.get("analysis", ""),
                    "title": e.get("title_cs") if cs and e.get("title_cs") else e["title"],
                    "text": e.get("text_cs") if cs and e.get("text_cs") else e.get("text", ""), "tags": list(e.get("tags", []))})
    return out


class StartPage(QWidget):
    """See the module text. Signals: newRequested, openRequested, importRequested, recentChosen(path), exampleChosen(name)."""

    newRequested = Signal()
    openRequested = Signal()
    importRequested = Signal()
    recentChosen = Signal(str)
    exampleChosen = Signal(str)

    def __init__(self, parent: QWidget | None = None, folder: Path = GALLERY) -> None:
        super().__init__(parent)
        self.setObjectName("startPage")
        self.examples = load_gallery(folder)
        left = QWidget()
        left.setFixedWidth(280)
        lv = QVBoxLayout(left)
        title = QLabel("FEAB")
        title.setObjectName("startTitle")
        lv.addWidget(title)
        sub = QLabel(i18n.tr("Finite elements: one model, linked analyses"))
        sub.setObjectName("startSub")
        sub.setWordWrap(True)
        lv.addWidget(sub)
        lv.addSpacing(12)
        for text, icon, sig in (("New project", "new", self.newRequested), ("Open project...", "open", self.openRequested),
                                ("Import STEP...", "step", self.importRequested)):
            b = QPushButton(i18n.tr(text))
            b.setObjectName("startAction")
            b.setProperty("icon_name", icon)
            b.clicked.connect(lambda _=False, s=sig: s.emit())
            lv.addWidget(b)
        lv.addSpacing(16)
        cap = QLabel(i18n.tr("Recent").upper())
        cap.setObjectName("ribbonCaption")
        lv.addWidget(cap)
        self.recent = QListWidget()
        self.recent.setObjectName("startRecent")
        self.recent.itemActivated.connect(lambda it: self.recentChosen.emit(str(it.data(Qt.ItemDataRole.UserRole))))
        self.recent.itemClicked.connect(lambda it: self.recentChosen.emit(str(it.data(Qt.ItemDataRole.UserRole))))
        lv.addWidget(self.recent, 1)

        right = QWidget()
        rv = QVBoxLayout(right)
        cap = QLabel(i18n.tr("Examples: open one, it is solved at once").upper())
        cap.setObjectName("ribbonCaption")
        rv.addWidget(cap)
        grid_box = QWidget()
        self.grid = QGridLayout(grid_box)
        self.grid.setSpacing(12)
        self.cards: dict[str, QToolButton] = {}
        self._card_widgets = [self._card(e) for e in self.examples]
        self._columns = 0
        self._flow(COLUMNS)
        scroll = QScrollArea()
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self._scroll = scroll
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setWidget(grid_box)
        rv.addWidget(scroll, 1)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(24, 20, 24, 20)
        lay.setSpacing(24)
        lay.addWidget(left)
        lay.addWidget(right, 1)

    def _card(self, e: dict) -> QWidget:
        card = QFrame()
        card.setObjectName("startCard")
        v = QVBoxLayout(card)
        v.setContentsMargins(8, 8, 8, 8)
        pic = QToolButton()
        pic.setObjectName("startPicture")
        pic.setAutoRaise(True)
        if e["image"] is not None:
            pic.setIcon(QPixmap(str(e["image"])))
            pic.setIconSize(CARD)
        pic.setToolTip(symbol_tip(e["text"]))
        pic.clicked.connect(lambda _=False, n=e["name"]: self.exampleChosen.emit(n))
        self.cards[e["name"]] = pic
        v.addWidget(pic)
        t = QLabel(e["title"])
        t.setObjectName("startCardTitle")
        t.setWordWrap(True)
        v.addWidget(t)
        d = QLabel(e["text"])
        d.setObjectName("startCardText")
        d.setWordWrap(True)
        v.addWidget(d)
        tags = QLabel("  ".join(i18n.tr(f"#{x}") for x in e["tags"]))
        tags.setObjectName("startCardTags")
        v.addWidget(tags)
        v.addStretch(1)
        card.setFixedWidth(CARD.width() + 24)
        return card

    def _flow(self, columns: int) -> None:
        """Lay the cards out in `columns` columns (a narrow window: fewer, no horizontal scrolling)."""
        columns = max(1, columns)
        if columns == self._columns:
            return
        self._columns = columns
        for w in self._card_widgets:
            self.grid.removeWidget(w)
        for i, w in enumerate(self._card_widgets):
            self.grid.addWidget(w, i // columns, i % columns, Qt.AlignmentFlag.AlignTop)
        self.grid.setRowStretch(len(self._card_widgets) // columns + 1, 1)

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._flow((self._scroll.viewport().width() - 12) // (CARD.width() + 24 + self.grid.spacing()))

    def set_recent(self, paths: list[str]) -> None:
        self.recent.clear()
        for p in paths:
            it = QListWidgetItem(Path(p).name.removesuffix(".json").removesuffix(".feab"), self.recent)
            it.setToolTip(literal(p))
            it.setData(Qt.ItemDataRole.UserRole, p)
        if not paths:
            it = QListWidgetItem(i18n.tr("(none)"), self.recent)
            it.setFlags(Qt.ItemFlag.NoItemFlags)
