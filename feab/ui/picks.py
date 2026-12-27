"""The faces, curves and points of the geometry picked and marked in the view. No Qt here."""
from __future__ import annotations

from feab.mesh.attach import AttachError, attached_axes, on_chords
from feab.ui import i18n

KIND_OF_MODE = {"face": "faces", "edge": "edges", "point": "points"}
PICKED = {"faces": "faces {items}", "edges": "edges {items}", "points": "points {items}"}


class Picks:
    """`items`: the numbers picked by clicks, by kind (faces, edges, points). `marked`: what the view marks: the picked items, or
    those of a selection chosen in the tree."""

    def __init__(self):
        self.clear()

    def __bool__(self) -> bool:
        return any(self.items.values())

    def clear(self) -> None:
        self.items: dict[str, list[int]] = {k: [] for k in PICKED}
        self.marked: dict[str, list[int]] = {k: [] for k in PICKED}

    def pick(self, kind: str, item: int, add: bool) -> None:
        """A click picks `item` alone of its kind; with `add` (Shift) it is added, or taken away when it is picked already."""
        have = self.items[kind]
        if not add:
            have[:] = [item]
        elif item in have:
            have.remove(item)
        else:
            have.append(item)
        self.marked = {k: list(v) for k, v in self.items.items()}

    def mark(self, **items) -> None:
        """Mark other items than the picked ones."""
        self.marked = {k: list(items.get(k, ())) for k in PICKED}

    def fields(self) -> dict[str, list[int]]:
        """The fields of a new selection: the picked items in order, without the empty kinds."""
        return {k: sorted(v) for k, v in self.items.items() if v}

    def text(self) -> str:
        """'faces 3, 4; edges 7' ('' = nothing is picked)."""
        return "; ".join(i18n.tr(PICKED[k], items=", ".join(map(str, v))) for k, v in self.items.items() if v)

    def axes(self, preview, surface: dict | None, mesh, now: dict) -> dict:
        """The origin and the axes of a coordinate system from the picked items (`feab.mesh.attach`): from the preview of the STEP
        file when it is there (its nodes follow a round face more closely), then from the mesh (a small rounding may be finer
        there). `now`: the z and x of the form."""
        known = {} if preview is None else {"face_table": preview.faces, "edge_types": preview.curve_types}
        surfaces = [] if preview is None else [preview.surface()]
        if surface is not None and mesh is not None:
            surfaces.append({**surface, "chords": on_chords(mesh)})
        refused = AttachError("nothing is picked in the model")
        for s in surfaces:
            try:
                return attached_axes(s, *self.items.values(), **known, **{k: now[k] for k in ("z", "x") if k in now})
            except AttachError as e:
                refused = e
        raise refused
