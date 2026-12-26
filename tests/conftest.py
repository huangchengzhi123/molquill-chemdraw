"""Scope test data to one case and isolate the session from other pytest projects."""

import sys
import tempfile
from pathlib import Path

import pytest


def pytest_configure(config):
    session = tempfile.TemporaryDirectory(prefix="mq-pytest-")
    config.add_cleanup(session.cleanup)
    env = pytest.MonkeyPatch()
    config.add_cleanup(env.undo)
    for key in ("TEMP", "TMP", "TMPDIR", "PYTEST_DEBUG_TEMPROOT"):
        env.setenv(key, session.name)
    env.setenv("PYTHONDONTWRITEBYTECODE", "1")
    env.setattr(sys, "dont_write_bytecode", True)
    env.setattr(tempfile, "tempdir", session.name)


@pytest.fixture
def tmp_path():
    """Release even a failed case's drawings before the next case starts."""
    with tempfile.TemporaryDirectory(prefix="case-") as folder:
        yield Path(folder)
