"""Modal dialogs that do not outlive their use.

A dialog made with a parent belongs to that parent: after `exec()` it is only hidden, and it lives on as a child of the
window. Each material dialog, library, check or report opened stays in memory then, and every later restyle (theme, icon
size) and `findChildren` walks all of them; after a few dozen dialogs a theme switch took most of a second.

    dlg = MaterialDialog(..., parent=self)
    with modal(dlg) as ok:
        if ok:
            values = dlg.values()

`modal` runs the dialog, yields whether it was accepted and deletes the dialog afterwards (`deleteLater`, so its values can
still be read inside the block)."""
from __future__ import annotations

from contextlib import contextmanager
from typing import Iterator

from PySide6.QtWidgets import QDialog


@contextmanager
def modal(dlg: QDialog) -> Iterator[bool]:
    try:
        yield dlg.exec() == QDialog.DialogCode.Accepted
    finally:
        if hasattr(dlg, "deleteLater"):                       # a stand-in without it (tests) is left alone
            dlg.deleteLater()
