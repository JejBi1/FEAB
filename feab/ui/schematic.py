"""Workbench-style Analysis Schematic (`Schéma analýzy`) driven by `session.run("project_graph")` with mouse linking.

On the left the card of the model (geometry, materials, one row per named mesh) that is made first; the analyses hang on
it by their mesh (a line from the mesh row). A drag from a mesh row onto an analysis gives it that mesh, a drag between
analyses links them (an input role), the context menu of the model adds a material, a mesh or an analysis on a mesh."""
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

    stepActivated = Signal(str, str)       # (analysis_name, row: "geometry" | "mesh" | "setup" | "results")
    linkRequested = Signal(str, str, str)  # (source, target, role)
    solveRequested = Signal(str)
    checkRequested = Signal(str)
    duplicateRequested = Signal(str)
    deleteRequested = Signal(str)
    addRequested = Signal()
    statusMessage = Signal(str)
    modelRequested = Signal(str, str)      # (what: geometry | materials | material | mesh | add_mesh | mesh_all | analysis, mesh)
    meshAssignRequested = Signal(str, str)  # (analysis, mesh)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._graph: dict = {"analyses": [], "links": [], "meshes": []}
        self._inputs_by_type: dict[str, dict] | None = None
        self._theme = "light"
        self._hitboxes: list[tuple[QRectF, str, str]] = []
        self._card_rects: dict[str, QRectF] = {}
        self._model_rect = QRectF()
        self._model_rows: list[tuple[QRectF, str, str]] = []        # (row, what, mesh)
        self._mesh_rows: dict[str, QRectF] = {}
        self._drag_from: str = ""
        self._press_pos: QPointF | None = None
        self._drag_pos: QPointF | None = None
        self._dragging = False
        self._hover = QRectF()                                      # the row under the mouse (a click opens it)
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

    def _model_row_at(self, pos: QPointF) -> tuple[str, str] | None:
        for r, what, mesh in self._model_rows:
            if r.contains(pos):
                return what, mesh
        return None

    def _row_rect_at(self, pos: QPointF) -> QRectF:
        """The clickable row (of the model or of an analysis) at the position; empty when there is none."""
        return next((r for r, *_ in [*self._model_rows, *self._hitboxes] if r.contains(pos)), QRectF())

    def _set_hover(self, r: QRectF) -> None:
        if r != self._hover:
            self._hover = r
            self.setCursor(Qt.CursorShape.ArrowCursor if r.isEmpty() else Qt.CursorShape.PointingHandCursor)
            self.update()

    def leaveEvent(self, event) -> None:                     # noqa: N802 (Qt name)
        self._set_hover(QRectF())
        super().leaveEvent(event)

    def _model_lines(self) -> list[tuple[str, str, str]]:
        """The rows of the model card: (label, state, what, mesh)."""
        m = self._graph.get("model") or {}
        g = m.get("geometry") or {}
        has_geo = bool(g.get("path") or g.get("boxes"))
        mats = list(m.get("materials") or [])
        rows = [(f"{i18n.tr('Geometry')}" + (f": {g.get('path', '').replace(chr(92), '/').rsplit('/', 1)[-1]}"
                                               if g.get("kind") == "step" and g.get("path") else ""),
                 "up_to_date" if has_geo else "input_missing", "geometry", ""),
                (f"{i18n.tr('Materials')} ({len(mats)})", "up_to_date" if mats else "input_missing", "materials", "")]
        for name, st in (m.get("meshes") or {"default": m.get("mesh_state", "needs_update")}).items():
            rows.append((f"{i18n.tr('Mesh')}: {name}", st, "mesh", name))
        return rows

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

        self._model_rows.clear()
        self._mesh_rows.clear()
        cols = self._columns()
        card_w, row_h, head_h = 188.0, 24.0, 26.0
        gap_x, gap_y = 56.0, 24.0
        total_w = (len(cols) + 1) * card_w + len(cols) * (gap_x + 24.0)
        xm = max(24.0, (self.width() - total_w) / 2.0)
        lines = self._model_lines()
        mh = head_h + len(lines) * row_h
        self._model_rect = QRectF(xm, max(24.0, (self.height() - mh) / 2.0), card_w, mh)
        self._draw_model(p, self._model_rect, lines, pal, head_h, row_h)
        x0 = xm + card_w + gap_x + 24.0
        if not cols:
            p.setPen(QColor(pal["muted"]))
            p.drawText(QRectF(x0, 0, max(200.0, self.width() - x0 - 16), self.height()),
                       Qt.AlignmentFlag.AlignVCenter | Qt.TextFlag.TextWordWrap,
                       i18n.tr("No analyses yet — right-click the model or the empty area to add an analysis"))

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

        p.setPen(QPen(QColor(pal["muted"]), 1.3, Qt.PenStyle.DashLine))   # the mesh of each analysis
        for card in self._graph.get("analyses", []):
            mr, cr = self._mesh_rows.get(card.get("mesh") or "default"), self._card_rects.get(card["name"])
            if mr is not None and cr is not None:
                self._draw_bezier(p, QPointF(mr.right(), mr.center().y()), QPointF(cr.left(), cr.top() + head_h + 1.5 * row_h))
        p.setPen(QPen(QColor(pal["sel_bg"]), 1.8))
        for lk in self._graph.get("links", []):
            src, dst = self._card_rects.get(lk.get("from", "")), self._card_rects.get(lk.get("to", ""))
            if src is None or dst is None:
                continue
            self._draw_bezier(p, QPointF(src.right(), src.center().y()), QPointF(dst.left(), dst.center().y()))

        start = self._card_rects.get(self._drag_from) or self._mesh_rows.get(self._drag_from.removeprefix("mesh:"))
        if self._dragging and start is not None and self._drag_pos is not None:
            src = start
            pen = QPen(QColor(pal["accent"]), 2.0, Qt.PenStyle.DashLine)
            p.setPen(pen)
            self._draw_bezier(p, QPointF(src.right(), src.center().y()), self._drag_pos)

    @staticmethod
    def _draw_bezier(p: QPainter, p1: QPointF, p2: QPointF) -> None:
        mid_x = (p1.x() + p2.x()) / 2.0
        path = QPainterPath(p1)
        path.cubicTo(QPointF(mid_x, p1.y()), QPointF(mid_x, p2.y()), p2)
        p.setBrush(Qt.BrushStyle.NoBrush)                     # a line, not a filled shape
        p.drawPath(path)

    def _draw_model(self, p: QPainter, r: QRectF, lines: list, pal: dict, head_h: float, row_h: float) -> None:
        """The card of the model: geometry, materials and the meshes, each row with its state."""
        p.setBrush(QColor(pal["input"]))
        p.setPen(QPen(QColor(pal["border"]), 1.0))
        p.drawRect(r)
        hr = QRectF(r.left(), r.top(), r.width(), head_h)
        p.fillRect(hr, QColor(pal["accent"]))
        p.setPen(QColor(pal["sel_fg"]))
        p.drawText(hr.adjusted(8, 0, -8, 0), Qt.AlignmentFlag.AlignVCenter, i18n.tr("Model"))
        for i, (label, st, what, mesh) in enumerate(lines):
            rr = QRectF(r.left(), r.top() + head_h + i * row_h, r.width(), row_h)
            if rr == self._hover:
                p.fillRect(rr.adjusted(1, 1, -1, -1), QColor(pal["btn_hover"]))
            p.setPen(QColor(pal["border_soft"]))
            p.drawLine(rr.bottomLeft(), rr.bottomRight())
            p.setPen(QColor(pal["text"]))
            p.drawText(rr.adjusted(8, 0, -24, 0), Qt.AlignmentFlag.AlignVCenter,
                       p.fontMetrics().elidedText(f"{i + 1}. {label}", Qt.TextElideMode.ElideRight, int(rr.width() - 32)))
            mark, col = _STATE_MARK.get(st, ("↻", pal["muted"]))
            p.setPen(QColor(col))
            p.drawText(rr.adjusted(0, 0, -8, 0), Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignRight, mark)
            self._model_rows.append((rr, what, mesh))
            if what == "mesh":
                self._mesh_rows[mesh] = rr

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
            (f"1. {i18n.tr('Geometry')}", "up_to_date", "geometry"),
            (f"2. {i18n.tr('Mesh')}: {card.get('mesh') or 'default'}",
             (self._graph.get("model") or {}).get("meshes", {}).get(card.get("mesh") or "default",
                                                                     "up_to_date" if meshed else "needs_update"), "mesh"),
            (f"3. {i18n.tr('Setup')}", "input_missing" if state == "input_missing" else "up_to_date", "setup"),
            (f"4. {i18n.tr('Results')}", state, "results"),
        ]
        for i, (label, st, phase) in enumerate(steps):
            rr = QRectF(r.left(), r.top() + head_h + i * row_h, r.width(), row_h)
            if rr == self._hover:
                p.fillRect(rr.adjusted(1, 1, -1, -1), QColor(pal["btn_hover"]))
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
            row = self._model_row_at(pos)
            self._drag_from = f"mesh:{row[1]}" if row and row[0] == "mesh" else self._card_at(pos)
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
        self._set_hover(QRectF() if self._dragging else self._row_rect_at(event.position()))
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event) -> None:              # noqa: N802 (Qt name)
        if event.button() == Qt.MouseButton.LeftButton:
            pos = event.position()
            if self._dragging and self._drag_from:
                target = self._card_at(pos)
                source = self._drag_from
                self._drag_from, self._dragging, self._drag_pos, self._press_pos = "", False, None, None
                self.update()
                if source.startswith("mesh:"):
                    if target:
                        self.meshAssignRequested.emit(target, source.removeprefix("mesh:"))
                elif target and target != source:
                    self._finish_link(source, target, event.globalPosition().toPoint())
                return
            self._drag_from, self._dragging, self._drag_pos, self._press_pos = "", False, None, None
            row = self._model_row_at(pos)
            if row is not None:
                self.modelRequested.emit(*row)
                return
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
            menu.addAction(f"{i18n.role_title(r)}: {source} -> {target}", lambda role=r: self.linkRequested.emit(source, target, role))
        menu.exec(global_pos)

    def contextMenuEvent(self, event) -> None:               # noqa: N802 (Qt name)
        pos = QPointF(event.pos())
        name = self._card_at(pos)
        menu = QMenu(self)
        if not name:
            row = self._model_row_at(pos)
            meshes = list(((self._graph.get("model") or {}).get("meshes") or {"default": ""}))
            if row and row[0] == "mesh":
                meshes = [row[1]]
            for m in meshes:
                menu.addAction(i18n.tr("Add analysis on the mesh {mesh}...", mesh=m),
                               lambda m=m: self.modelRequested.emit("analysis", m))
            menu.addSeparator()
            menu.addAction(i18n.tr("Import STEP..."), lambda: self.modelRequested.emit("geometry", ""))
            menu.addAction(i18n.tr("Add material..."), lambda: self.modelRequested.emit("material", ""))
            menu.addAction(i18n.tr("Add mesh..."), lambda: self.modelRequested.emit("add_mesh", ""))
            menu.addAction(i18n.tr("Mesh all"), lambda: self.modelRequested.emit("mesh_all", ""))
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
                sub.addAction(f"{src} ({i18n.role_title(role)})", lambda s=src, r=role: self.linkRequested.emit(s, name, r))
        meshes = [m for m in ((self._graph.get("model") or {}).get("meshes") or {}) if m != (card.get("mesh") or "default")]
        if meshes:
            sub = menu.addMenu(i18n.tr("Use the mesh"))
            for m in meshes:
                sub.addAction(m, lambda m=m: self.meshAssignRequested.emit(name, m))
        menu.addSeparator()
        menu.addAction(i18n.tr("Duplicate"), lambda: self.duplicateRequested.emit(name))
        menu.addAction(i18n.tr("Delete"), lambda: self.deleteRequested.emit(name))
        menu.exec(event.globalPos())
