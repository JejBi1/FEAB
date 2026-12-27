"""Undo and redo of the window: the states of the project one after another. No Qt here."""
from __future__ import annotations

KEEP = 30                       # states to go back to


def geometries(state: dict) -> list[dict]:
    """The geometries of a project as plain data that are files: its own and those of the meshes."""
    own = [state.get("geometry"), (state.get("mesh") or {}).get("geometry"), *((m or {}).get("geometry") for m in (state.get("meshes") or {}).values())]
    return [g for g in own if g and g.get("path")]


def geometry_paths(state: dict) -> list[str]:
    return [g["path"] for g in geometries(state)]


class History:
    """`current` is the state of the project as the window knows it; `record` puts it away when the project changed."""

    def __init__(self, state: dict):
        self.start(state)

    def start(self, state: dict) -> None:
        """Another project: there is nothing to go back to."""
        self.current, self.undone, self.redone = state, [], []

    def record(self, state: dict) -> None:
        """The project after a command: a step back leads to the state before it."""
        if state == self.current:
            return
        self.undone = [*self.undone, self.current][-KEEP:]
        self.redone, self.current = [], state

    def rename_files(self, renamed: dict[str, str]) -> None:
        """The project was saved in another folder: every state names the same geometry files by their new paths."""
        for state in [self.current, *self.undone, *self.redone] if renamed else []:
            for g in geometries(state):
                g["path"] = renamed.get(g["path"], g["path"])

    def undo(self) -> dict:
        """The state before the last change; it is the current one from now on."""
        self.redone.append(self.current)
        self.current = self.undone.pop()
        return self.current

    def redo(self) -> dict:
        self.undone.append(self.current)
        self.current = self.redone.pop()
        return self.current
