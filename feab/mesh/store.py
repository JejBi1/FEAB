"""Pictures of geometries and meshes kept between the runs of the program, so that a project or a CAD file opened again is there
at once: reading a big assembly takes half a minute, its mesh minutes.

They lie in the cache folder of the user (`FEAB/models`, see `of_user`). An entry is one .npz named by the key of its inputs (the
content of the CAD file and the settings: `preview_key`, `mesh_key`) and by the version of the code that made it, so an entry is
never out of date, it is only not asked for any more. Those not used for the longest time go when there are too many. It is only a
cache: a damaged entry counts as missing, and nothing fails when an entry cannot be written.

The window and the MCP server use it (`Session(store=...)`). A session without a store (the tests, the verification, a script)
makes everything itself."""
from __future__ import annotations

import contextlib
import functools
import hashlib
import os
import re
import shutil
import tempfile
import time
from pathlib import Path
from typing import Callable, TypeVar

from feab.modules import cache_root, replace_file

T = TypeVar("T")
LIMIT = 2 * 2 ** 30             # bytes of all entries together, at most a quarter of the free space of the disk
ENV = "FEAB_MODEL_CACHE"        # another folder, or "off"
OWN_FILE = re.compile(r"(feab_new_.+|[a-z]+_.+_[0-9a-f]{12})[.]npz")
_ABANDONED = 3600.0             # s: a file that a killed program did not finish


@functools.cache
def code_version() -> str:
    """Digest of the code that reads and meshes a geometry (this package) and the version of Gmsh."""
    from importlib.metadata import PackageNotFoundError, version
    h = hashlib.sha256()
    for p in sorted(Path(__file__).parent.glob("*.py")):
        h.update(p.name.encode() + b"\0" + p.read_bytes().replace(b"\r\n", b"\n") + b"\0")
    with contextlib.suppress(PackageNotFoundError):
        h.update(version("gmsh").encode())
    return h.hexdigest()[:12]


class Store:
    def __init__(self, folder: Path, limit: int = LIMIT) -> None:
        self.folder, self.limit = Path(folder), limit

    @classmethod
    def of_user(cls) -> Store | None:
        """The store in the cache folder of the user, or in the folder of the variable FEAB_MODEL_CACHE; None when that is "off"
        or there is no private folder."""
        wanted = os.environ.get(ENV, "").strip()
        if wanted.lower() == "off":
            return None
        if wanted:
            return cls(Path(os.path.abspath(wanted)))
        root = cache_root()
        return None if root is None else cls(root / "FEAB" / "models")

    def _file(self, kind: str, key: str) -> Path:
        return self.folder / f"{kind}_{key}_{code_version()}.npz"

    def load(self, kind: str, key: str, read: Callable[[Path], T]) -> T | None:
        """The entry of a key as `read` makes it from its file; None = there is none."""
        f = self._file(kind, key)
        if not f.is_file():
            return None
        try:
            out = read(f)
        except OSError:                                        # another program holds it
            return None
        except Exception:                                      # damaged: whatever numpy or the reader raises
            with contextlib.suppress(OSError):
                f.unlink()
            return None
        with contextlib.suppress(OSError):
            os.utime(f)                                        # used now (`_trim`)
        return out

    def save(self, kind: str, key: str, write: Callable[[Path], None]) -> None:
        """Keep what `write` puts into a file. The file gets its name when it is complete; two programs can write at once."""
        try:
            self.folder.mkdir(parents=True, exist_ok=True)
            fd, name = tempfile.mkstemp(dir=self.folder, prefix="feab_new_", suffix=".npz")
            os.close(fd)
            part = Path(name)
            try:
                write(part)
                replace_file(part, self._file(kind, key))
            finally:
                part.unlink(missing_ok=True)
            self._trim()
        except OSError:                                        # a full disk, a folder that cannot be written
            pass

    def _trim(self) -> None:
        """Remove the entries used the longest time ago until the rest fits."""
        found, now = [], time.time()
        for f in self.folder.glob("*.npz"):
            if not OWN_FILE.fullmatch(f.name):                 # the folder can be one of the user (ENV)
                continue
            with contextlib.suppress(OSError):
                st = f.stat()
                if not f.name.startswith("feab_new_"):
                    found.append((st.st_mtime, st.st_size, f))
                elif now - st.st_mtime > _ABANDONED:
                    f.unlink()
        room = min(self.limit, shutil.disk_usage(self.folder).free // 4)
        for _used, size, f in sorted(found, reverse=True):     # the newest first
            room -= size
            if room < 0:
                with contextlib.suppress(OSError):
                    f.unlink()
