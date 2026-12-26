"""Keep trial files together. Only reclaim an abandoned, owned workspace."""

import os
import re
import shutil
import stat
import tempfile
from contextlib import contextmanager
from contextvars import ContextVar
from pathlib import Path

_active = ContextVar("molquill_trial", default=None)
_OWNER = ".molquill-trial-v1"


def temporary(prefix="mq-temp-"):
    """Use the current trial directory, without changing global TEMP or TMP."""
    return tempfile.TemporaryDirectory(prefix=prefix, dir=_active.get())


def _lock(file):
    """An OS lock is released by the kernel even after abrupt process exit."""
    file.seek(0)
    if os.name == "nt":
        import msvcrt

        msvcrt.locking(file.fileno(), msvcrt.LK_NBLCK, 1)
    else:
        import fcntl

        fcntl.flock(file, fcntl.LOCK_EX | fcntl.LOCK_NB)


def _plain(path, *, directory=False):
    st = path.lstat()
    if getattr(st, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
        return False
    if hasattr(os, "getuid") and st.st_uid != os.getuid():
        return False
    if directory:
        return stat.S_ISDIR(st.st_mode)
    return stat.S_ISREG(st.st_mode) and st.st_nlink == 1


def _marker(root):
    return ("MolQuill transient trial v1\n" + root.name + "\n").encode("ascii")


def _reclaim(base):
    # Never use prefix alone as permission to remove a directory. Do not
    # touch unmarked scratch data, links, unknown files or live trials.
    for root in base.glob("mq-trial-*"):
        if not re.fullmatch(r"mq-trial-[a-z0-9_]{8}", root.name):
            continue
        owner = root / _OWNER
        try:
            if not _plain(root, directory=True) or not _plain(owner):
                continue
            with owner.open("r+b") as lock:
                _lock(lock)
                if lock.read(128) != _marker(root):
                    continue
                work = [child for child in root.iterdir() if child != owner]
                if any(
                    not (
                        child.name == "case"
                        or re.fullmatch(r"mq-(?:(?:replica|ocr|temp)-)?[a-z0-9_]{8}", child.name)
                    )
                    or not _plain(child, directory=True)
                    for child in work
                ):
                    continue
                # Hold the marker lock until all trial-owned subtrees are gone.
                for child in work:
                    shutil.rmtree(child)
            owner.unlink()
            root.rmdir()
        except OSError:
            # Includes live markers and files a native application still holds.
            continue


@contextmanager
def trial_workspace():
    """Clean now on normal exit, or at the next trial after a hard stop."""
    base = Path(tempfile.gettempdir()).resolve()
    _reclaim(base)
    with tempfile.TemporaryDirectory(prefix="mq-trial-", dir=base) as directory:
        root = Path(directory)
        with (root / _OWNER).open("x+b") as lock:
            # Lock the unmarked file first so a concurrent reader can never
            # claim an initialized but unlocked new workspace.
            _lock(lock)
            lock.write(_marker(root))
            lock.flush()
            token = _active.set(root)
            try:
                yield root
            finally:
                _active.reset(token)
