"""Workbench-style Analysis Schematic (`Schéma analýzy`) driven by `session.run("project_graph")` with mouse linking."""
from __future__ import annotations

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QPainter, QPainterPath, QPen
from PySide6.QtWidgets import QMenu, QWidget

from feab.ui import i18n
from feab.ui.theme import palette

_STATE_MARK = {
    "up_to_date": ("✓", "#15803d"),
    "needs_update": ("↻", "#d97706"),
    "input_missing": ("?", "#d97706"),
    "failed": ("!", "#dc2626"),
}


def compatible_roles(source_type: str, target_type: str, inputs_by_type: dict[str, dict] | None = None) -> list[str]:
    """Input roles of `target_type` that accept `source_type`."""
    if inputs_by_type is not None:
        inputs = inputs_by_type.get(target_type, {})
    else:
        from feab.analyses import TYPES
        inputs = getattr(TYPES.get(target_type), "INPUTS", {})
    out = []
    for role, want in inputs.items():
        allowed = [w.strip() for w in want.split("|")]
        if source_type in allowed:
            out.append(role)
    return out


class SchematicWidget(QWidget):
    """Interactive card-and-link overview of the project's analyses (`project_graph`)."""

    stepActivated = Signal(str, str)       # (analysis_name, phase: "model" | "setup" | "results")
    linkRequested = Signal(str, str, str)  # (source, target, role)
    solveRequested = Signal(str)
    checkRequested = Signal(str)
    duplicateRequested = Signal(str)
    deleteRequested = Signal(str)
    addRequested = Signal()
    statusMessage = Signal(str)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._graph: dict = {"analyses": [], "links": [], "meshes": []}
        self._inputs_by_type: dict[str, dict] | None = None
        self._theme = "light"
        self._hitboxes: list[tuple[QRectF, str, str]] = []
        self._card_rects: dict[str, QRectF] = {}
        self._drag_from: str = ""
        self._press_pos: QPointF | None = None
        self._drag_pos: QPointF | None = None
        self._dragging = False
        self.setMinimumSize(360, 220)
        self.setMouseTracking(True)

    def set_analysis_types(self, types_meta: dict[str, dict]) -> None:
        self._inputs_by_type = {k: dict(v.get("inputs") or {}) for k, v in types_meta.items()}

    def set_theme(self, name: str) -> None:
        self._theme = name
        self.update()

    def set_graph(self, graph: dict) -> None:
        self._graph = graph or {"analyses": [], "links": [], "meshes": []}
        self.update()

    def _card_info(self, name: str) -> dict | None:
        return next((c for c in self._graph.get("analyses", []) if c["name"] == name), None)

    def _card_at(self, pos: QPointF) -> str:
        for name, r in self._card_rects.items():
            if r.contains(pos):
                return name
        return ""

    def _columns(self) -> list[list[dict]]:
        cards = list(self._graph.get("analyses", []))
        if not cards:
            return []
        links = self._graph.get("links", [])
        deps: dict[str, list[str]] = {c["name"]: [] for c in cards}
        for lk in links:
            if lk.get("to") in deps and lk.get("from") in deps:
                deps[lk["to"]].append(lk["from"])
        level: dict[str, int] = {}

        def depth(name: str, seen: set[str]) -> int:
            if name in level:
                return level[name]
            if name in seen:
                return 0
            seen.add(name)
            d = 1 + max((depth(src, seen) for src in deps[name]), default=-1)
            level[name] = d
            return d

        for c in cards:
            depth(c["name"], set())
        cols: dict[int, list[dict]] = {}
        for c in cards:
            cols.setdefault(level[c["name"]], []).append(c)
        return [cols[k] for k in sorted(cols)]

    def paintEvent(self, event) -> None:                      # noqa: N802 (Qt name)
        pal = palette(self._theme)
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.fillRect(self.rect(), QColor(pal["panel"]))
        self._hitboxes.clear()
        self._card_rects.clear()

        cols = self._columns()
        if not cols:
            p.setPen(QColor(pal["muted"]))
            p.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter,
                       i18n.tr("No analyses yet — right-click to add an analysis"))
            return

        card_w, row_h, head_h = 188.0, 24.0, 26.0
        gap_x, gap_y = 56.0, 24.0
        total_w = len(cols) * card_w + max(0, len(cols) - 1) * gap_x
        x0 = max(24.0, (self.width() - total_w) / 2.0)

        idx = 0
        for ci, col in enumerate(cols):
            col_h = sum(head_h + 4 * row_h for _ in col) + max(0, len(col) - 1) * gap_y
            y = max(24.0, (self.height() - col_h) / 2.0)
            x = x0 + ci * (card_w + gap_x)
            for card in col:
                h = head_h + 4 * row_h
                r = QRectF(x, y, card_w, h)
                self._card_rects[card["name"]] = r
                self._draw_card(p, r, card, idx, pal, head_h, row_h)
                idx += 1
                y += h + gap_y

        p.setPen(QPen(QColor(pal["sel_bg"]), 1.8))
        for lk in self._graph.get("links", []):
            src, dst = self._card_rects.get(lk.get("from", "")), self._card_rects.get(lk.get("to", ""))
            if src is None or dst is None:
                continue
            self._draw_bezier(p, QPointF(src.right(), src.center().y()), QPointF(dst.left(), dst.center().y()))

        if self._dragging and self._drag_from in self._card_rects and self._drag_pos is not None:
            src = self._card_rects[self._drag_from]
            pen = QPen(QColor(pal["accent"]), 2.0, Qt.PenStyle.DashLine)
            p.setPen(pen)
            self._draw_bezier(p, QPointF(src.right(), src.center().y()), self._drag_pos)

    @staticmethod
    def _draw_bezier(p: QPainter, p1: QPointF, p2: QPointF) -> None:
        mid_x = (p1.x() + p2.x()) / 2.0
        path = QPainterPath(p1)
        path.cubicTo(QPointF(mid_x, p1.y()), QPointF(mid_x, p2.y()), p2)
        p.drawPath(path)

    def _draw_card(self, p: QPainter, r: QRectF, card: dict, idx: int, pal: dict, head_h: float, row_h: float) -> None:
        letter = chr(ord("A") + (idx % 26))
        name = card["name"]
        kind = card.get("type", "")
        state = card.get("state", "needs_update")
        meshed = card.get("meshed", False)

        p.setBrush(QColor(pal["input"]))
        p.setPen(QPen(QColor(pal["border"]), 1.0))
        p.drawRect(r)

        hr = QRectF(r.left(), r.top(), r.width(), head_h)
        p.fillRect(hr, QColor(pal["sel_bg"]))
        p.setPen(QColor(pal["sel_fg"]))
        p.drawText(hr.adjusted(8, 0, -8, 0), Qt.AlignmentFlag.AlignVCenter, f"{letter}: {name} ({kind})")

        steps = [
            (f"1. {i18n.tr('Geometry')}", "up_to_date", "model"),
            (f"2. {i18n.tr('Mesh')}", "up_to_date" if meshed else "needs_update", "model"),
            (f"3. {i18n.tr('Setup')}", "input_missing" if state == "input_missing" else "up_to_date", "setup"),
            (f"4. {i18n.tr('Results')}", state, "results"),
        ]
        for i, (label, st, phase) in enumerate(steps):
            rr = QRectF(r.left(), r.top() + head_h + i * row_h, r.width(), row_h)
            p.setPen(QColor(pal["border_soft"]))
            p.drawLine(rr.bottomLeft(), rr.bottomRight())
            p.setPen(QColor(pal["text"]))
            p.drawText(rr.adjusted(8, 0, -24, 0), Qt.AlignmentFlag.AlignVCenter, label)
            mark, col = _STATE_MARK.get(st, ("↻", pal["muted"]))
            p.setPen(QColor(col))
            p.drawText(rr.adjusted(0, 0, -8, 0), Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignRight, mark)
            self._hitboxes.append((rr, name, phase))

    def mousePressEvent(self, event) -> None:                # noqa: N802 (Qt name)
        if event.button() == Qt.MouseButton.LeftButton:
            pos = event.position()
            self._press_pos = pos
            self._drag_from = self._card_at(pos)
            self._drag_pos = pos
            self._dragging = False
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event) -> None:                 # noqa: N802 (Qt name)
        if self._drag_from and self._press_pos is not None:
            pos = event.position()
            if (pos - self._press_pos).manhattanLength() > 8.0:
                self._dragging = True
                self._drag_pos = pos
                self.update()
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event) -> None:              # noqa: N802 (Qt name)
        if event.button() == Qt.MouseButton.LeftButton:
            pos = event.position()
            if self._dragging and self._drag_from:
                target = self._card_at(pos)
                source = self._drag_from
                self._drag_from, self._dragging, self._drag_pos, self._press_pos = "", False, None, None
                self.update()
                if target and target != source:
                    self._finish_link(source, target, event.globalPosition().toPoint())
                return
            self._drag_from, self._dragging, self._drag_pos, self._press_pos = "", False, None, None
            for r, name, phase in self._hitboxes:
                if r.contains(pos):
                    self.stepActivated.emit(name, phase)
                    return
        super().mouseReleaseEvent(event)

    def _finish_link(self, source: str, target: str, global_pos) -> None:
        sc, tc = self._card_info(source), self._card_info(target)
        if sc is None or tc is None:
            return
        roles = compatible_roles(sc.get("type", ""), tc.get("type", ""), self._inputs_by_type)
        if not roles:
            self.statusMessage.emit(i18n.tr("No compatible link between {src} and {dst}", src=source, dst=target))
            return
        if len(roles) == 1:
            self.linkRequested.emit(source, target, roles[0])
            return
        menu = QMenu(self)
        for r in roles:
            menu.addAction(f"{r}: {source} -> {target}", lambda role=r: self.linkRequested.emit(source, target, role))
        menu.exec(global_pos)

    def contextMenuEvent(self, event) -> None:               # noqa: N802 (Qt name)
        pos = QPointF(event.pos())
        name = self._card_at(pos)
        menu = QMenu(self)
        if not name:
            menu.addAction(i18n.tr("Add analysis..."), lambda: self.addRequested.emit())
            menu.exec(event.globalPos())
            return
        card = self._card_info(name) or {}
        menu.addAction(i18n.tr("Solve"), lambda: self.solveRequested.emit(name))
        menu.addAction(i18n.tr("Check"), lambda: self.checkRequested.emit(name))
        sources = [(c["name"], r) for c in self._graph.get("analyses", []) if c["name"] != name
                   for r in compatible_roles(c.get("type", ""), card.get("type", ""), self._inputs_by_type)]
        if sources:
            sub = menu.addMenu(i18n.tr("Link from"))
            for src, role in sources:
                sub.addAction(f"{src} ({role})", lambda s=src, r=role: self.linkRequested.emit(s, name, r))
        menu.addSeparator()
        menu.addAction(i18n.tr("Duplicate"), lambda: self.duplicateRequested.emit(name))
        menu.addAction(i18n.tr("Delete"), lambda: self.deleteRequested.emit(name))
        menu.exec(event.globalPos())
