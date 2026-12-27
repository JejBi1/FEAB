"""The bar Elements over the 3D view: one node with the elements around it, or one element, shown in the model and described."""
from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QCheckBox, QComboBox, QHBoxLayout, QLabel, QPushButton, QSpinBox, QVBoxLayout, QWidget

from feab.mesh.elements import describe, element_faces, elements_at, elements_of, node_normal, worst_shaped
from feab.ui.i18n import tr

LISTED = 12                     # so many element numbers are written out in the text


def _xyz(p) -> str:
    return ", ".join(f"{float(c):.5g}" for c in p)


class ElementBar(QWidget):
    """The node or element number, the choice of one of the elements around the node, a see-through model, zoom; a line of text.

    `set_mesh` gives the mesh drawn in the view (the numbers belong to it); `show_node` and `show_element` return "" or the
    reason why there is nothing to show."""

    def __init__(self, viewer, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("vpHeader")
        self.viewer = viewer
        self.mesh = None
        self.node = self.element = -1               # what is shown: a node (with one of its elements, -1 = all), or an element
        self._around = np.zeros(0, np.int64)        # the elements at the node
        self._worst = np.zeros(0, np.int64)         # all elements, the worst shape first (made with the first click)
        self.cmb_what = QComboBox()
        self.cmb_what.addItem(tr("Node"), "node")
        self.cmb_what.addItem(tr("Element"), "element")
        self.cmb_what.currentIndexChanged.connect(lambda _i: self._on_what())
        self.spn_number = QSpinBox()
        self.spn_number.setKeyboardTracking(False)
        self.spn_number.setMinimumWidth(90)
        self.spn_number.setToolTip(tr("The number from a table of results or from the check of the setup"))
        self.spn_number.valueChanged.connect(lambda _v: self._on_number())
        self.spn_number.lineEdit().returnPressed.connect(self._on_number)
        self.cmb_around = QComboBox()
        self.cmb_around.setToolTip(tr("All elements that hold the node, or one of them"))
        self.cmb_around.currentIndexChanged.connect(lambda _i: self._on_around())
        self.btn_worst = QPushButton(tr("Worst element"))
        self.btn_worst.setToolTip(tr("The element with the worst shape in the mesh; the next click shows the next worst one"))
        self.btn_worst.clicked.connect(lambda _=False: self.show_worst())
        self.chk_ghost = QCheckBox(tr("See-through model"))
        self.chk_ghost.toggled.connect(self.viewer.set_ghost)
        self.btn_zoom = QPushButton(tr("Zoom in"))
        self.btn_zoom.setToolTip(tr("Zoom to the shown elements; when they are on the far side, the model turns"))
        self.btn_zoom.clicked.connect(lambda _=False: self.zoom())
        self.lbl = QLabel()
        self.lbl.setTextFormat(Qt.TextFormat.PlainText)             # names of parts come from the project
        self.lbl.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.lbl.setWordWrap(True)
        row = QHBoxLayout()
        row.setSpacing(6)
        for w in (self.cmb_what, self.spn_number, self.cmb_around, self.btn_worst):
            row.addWidget(w)
        row.addStretch(1)
        row.addWidget(self.chk_ghost)
        row.addWidget(self.btn_zoom)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(6, 2, 6, 3)
        lay.setSpacing(2)
        lay.addLayout(row)
        lay.addWidget(self.lbl)
        self._update()

    # ------------------------------------------------------------------------------------------------ what is shown
    def set_mesh(self, mesh) -> None:
        """The mesh drawn in the view now. The same mesh keeps what is shown (drawn again after a new surface, described with
        the values of the field shown now), another mesh has other numbers: nothing is shown."""
        old = self.mesh
        same = mesh is old or (mesh is not None and old is not None and bool(mesh.key) and mesh.key == old.key)
        self.mesh = mesh
        if not same:
            self.node = self.element = -1
            self._around = self._worst = np.zeros(0, np.int64)
        if self.node >= 0 or self.element >= 0:
            self._draw()
        self._update()

    def clear(self) -> None:
        """Nothing is shown and the model is not see-through."""
        self.node = self.element = -1
        self._around = np.zeros(0, np.int64)
        self.chk_ghost.setChecked(False)
        self.viewer.show_elements(None)
        self._update()

    def show_node(self, node: int, zoom: bool = False) -> str:
        """The node and all elements that hold it."""
        if self.mesh is None:
            return tr("There is no mesh yet: mesh the model first.")
        if not 0 <= node < self.mesh.n_nodes:
            return tr("The mesh has no node {n}.", n=node)
        self.node, self.element, self._around = int(node), -1, elements_at(self.mesh, node)
        return self._shown(zoom)

    def show_element(self, element: int, zoom: bool = False) -> str:
        if self.mesh is None:
            return tr("There is no mesh yet: mesh the model first.")
        if not 0 <= element < len(elements_of(self.mesh)[0]):
            return tr("The mesh has no element {n}.", n=element)
        self.node, self.element, self._around = -1, int(element), np.zeros(0, np.int64)
        return self._shown(zoom)

    def show_worst(self) -> None:
        """The element with the worst shape; when an element of that order is shown, the next one."""
        if self.mesh is None:
            return
        if not len(self._worst):
            self._worst = worst_shaped(self.mesh)
        if len(self._worst):
            at = np.flatnonzero(self._worst == self.element) if self.node < 0 else []
            self.show_element(int(self._worst[(int(at[0]) + 1) % len(self._worst) if len(at) else 0]), True)

    def _shown(self, zoom: bool) -> str:
        self._update()
        self._draw()
        self.zoom() if zoom else self.viewer.render()
        return ""

    def _elements(self) -> np.ndarray:
        return np.array([self.element]) if self.element >= 0 else self._around

    def _draw(self) -> None:
        text = [tr("Node {n}", n=self.node)] if self.node >= 0 else []
        text += [tr("Element {n}", n=self.element)] if self.element >= 0 else []
        self.viewer.scene.show_elements(element_faces(self.mesh, self._elements()), self.node, ", ".join(text))

    def zoom(self) -> None:
        """Zoom to the shown elements, seen from outside."""
        if self.mesh is None or (self.node < 0 and self.element < 0):
            return
        nodes = np.unique(elements_of(self.mesh)[0][self._elements()])
        nodes = nodes[nodes >= 0] if len(nodes) else np.array([self.node])
        tried = [self.node] if self.node >= 0 else nodes
        normal = next((n for n in (node_normal(self.mesh, i) for i in tried) if n is not None), None)
        self.viewer.look_at(nodes, normal)

    def refresh(self) -> None:
        """The text again: the view shows another field, case or time."""
        self.lbl.setText(self._text())

    # ------------------------------------------------------------------------------------------------ the widgets
    def _on_what(self) -> None:
        """Node or element: the number stays, but it is a number of the other kind now."""
        self.node = self.element = -1
        self._around = np.zeros(0, np.int64)
        self.viewer.show_elements(None)
        self._update()

    def _on_number(self) -> None:
        n = self.spn_number.value()
        self.show_node(n) if self.cmb_what.currentData() == "node" else self.show_element(n)

    def _on_around(self) -> None:
        self.element = int(self.cmb_around.currentData())
        self._update()
        self._draw()
        self.viewer.render()

    def _update(self) -> None:
        """Bring the widgets and the text up to date with what is shown."""
        shown = self.node >= 0 or self.element >= 0
        if shown:
            self._quiet(self.cmb_what, lambda: self.cmb_what.setCurrentIndex(0 if self.node >= 0 else 1))
        node_kind = self.cmb_what.currentData() == "node"
        count = 0 if self.mesh is None else self.mesh.n_nodes if node_kind else len(elements_of(self.mesh)[0])
        self._quiet(self.spn_number, lambda: (self.spn_number.setRange(0, max(count - 1, 0)),
                                              shown and self.spn_number.setValue(self.node if self.node >= 0 else self.element)))
        self.spn_number.setEnabled(count > 0)
        self.btn_zoom.setEnabled(shown)
        self.btn_worst.setEnabled(self.mesh is not None and len(self.mesh.tets) > 0)
        self.cmb_around.setVisible(self.node >= 0 and len(self._around) > 0)
        if self.node >= 0:
            self._quiet(self.cmb_around, self._list_around)
        self.lbl.setText(self._text())
        self.lbl.setToolTip("" if self.element < 0 else tr("Its nodes: {items}", items=", ".join(
            str(i) for i in elements_of(self.mesh)[0][self.element] if i >= 0)))

    def _list_around(self) -> None:
        self.cmb_around.clear()
        self.cmb_around.addItem(tr("all elements ({n})", n=len(self._around)), -1)
        for e in self._around:
            self.cmb_around.addItem(tr("Element {n}", n=int(e)), int(e))
        self.cmb_around.setCurrentIndex(max(self.cmb_around.findData(self.element), 0))

    @staticmethod
    def _quiet(widget: QWidget, change) -> None:
        widget.blockSignals(True)
        try:
            change()
        finally:
            widget.blockSignals(False)

    def _text(self) -> str:
        if self.mesh is None:
            return tr("There is no mesh yet: mesh the model first.")
        if self.node < 0 and self.element < 0:
            return tr("Click an element in the model (Shift + click: the nearest node), or write a number here.")
        parts = []
        if self.node >= 0:
            parts.append(tr("Node {n} at {xyz} mm", n=self.node, xyz=_xyz(self.mesh.nodes[self.node])))
            parts += self._value([self.node])
        if self.element >= 0:
            d = describe(self.mesh, self.element)
            parts.append(tr("Element {n}", n=self.element) + f" ({d['type']})")
            if d["part"]:
                parts.append(tr("part {name}", name=d["part"]))
            parts.append(tr("mean edge {size} mm", size=f"{d['size']:.3g}"))
            if "jacobian_ratio" in d:
                parts.append(tr("shape {shape}, Jacobian ratio {jacobian} (1 = perfect, below 0.1 poor)",
                                shape=f"{d['radius_ratio']:.3g}", jacobian=f"{d['jacobian_ratio']:.3g}"))
            parts += self._value(d["nodes"])
        elif len(self._around):
            ids = ", ".join(str(int(e)) for e in self._around[:LISTED])
            parts.append(tr("elements {items}", items=ids + (", ..." if len(self._around) > LISTED else "")))
        else:
            parts.append(tr("no element holds this node"))
        return "  |  ".join(parts)

    def _value(self, nodes) -> list[str]:
        """The shown field at these nodes as text ([] when the colours show none)."""
        found = self.viewer.scene.values_at(nodes)
        if found is None:
            return []
        title, v = " ".join(found[0].split()), found[1][np.isfinite(found[1])]
        if not len(v):
            return []
        if len(v) == 1:
            return [f"{title}: {v[0]:.5g}"]
        return [tr("{title} at its nodes: {lo} to {hi}", title=title, lo=f"{v.min():.5g}", hi=f"{v.max():.5g}")]
