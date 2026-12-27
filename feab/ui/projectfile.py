"""Project file bookkeeping of the window: the list of recent projects (QSettings) and the signature that tells whether the
project in the session differs from the file."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
from typing import Any

from PySide6.QtCore import QSettings

RECENT_KEY = "recentProjects"
LANGUAGE_KEY = "language"


def project_signature(project) -> str:
    """A short hash of the saved form of a project: equal before and after a save / open, different after any edit."""
    return hashlib.sha1(project.to_json().encode("utf-8")).hexdigest()


def default_settings() -> QSettings:
    return QSettings("FEAB", "FEAB")


def _same(a: str | Path, b: str | Path) -> bool:
    """Whether two paths name the same entry of the list (absolute, case as the system compares it)."""
    return os.path.normcase(os.path.abspath(a)) == os.path.normcase(os.path.abspath(b))


class RecentFiles:
    """The last opened or saved projects (newest first), kept in the settings of the user."""

    def __init__(self, settings: QSettings | None = None, limit: int = 10) -> None:
        self.settings = settings or default_settings()
        self.limit = limit

    def json_value(self, key: str) -> Any:
        """A JSON value of the settings; None when it is missing or damaged."""
        try:
            return json.loads(str(self.settings.value(key, "") or "null"))
        except ValueError:
            return None

    def _read(self) -> list[str]:
        v = self.settings.value(RECENT_KEY, [])
        if isinstance(v, str):
            v = [v] if v else []
        return [str(x) for x in (v or [])]

    def paths(self, *, existing: bool = True) -> list[str]:
        """The recent projects, without the files that are gone when `existing`."""
        out = self._read()
        return [p for p in out if Path(p).is_file()] if existing else out

    def add(self, path: str | Path) -> None:
        """Put `path` first, absolute but not resolved: resolve() would turn a mapped drive into the network path of its
        share, which a project saved elsewhere cannot name (`Session._rebase`)."""
        p = os.path.abspath(path)
        rest = [x for x in self._read() if not _same(x, p)]
        self.settings.setValue(RECENT_KEY, [p, *rest][: self.limit])
        self.settings.sync()

    def remove(self, path: str | Path) -> None:
        self.settings.setValue(RECENT_KEY, [x for x in self._read() if not _same(x, path)])
        self.settings.sync()

    def clear(self) -> None:
        self.settings.setValue(RECENT_KEY, [])
        self.settings.sync()
