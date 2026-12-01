import logging
from pathlib import Path

import pytest

DATA_DIR = Path(__file__).resolve().parent.parent / "micrompn" / "data"
EXTRA_DIR = DATA_DIR / "additional_plate_layout_examples"


@pytest.fixture
def data_dir() -> Path:
    return DATA_DIR


@pytest.fixture(autouse=True)
def isolated_logging(tmp_path, monkeypatch):
    """Run every test in its own directory, and release micrompn's log handlers afterwards."""
    monkeypatch.chdir(tmp_path)
    yield
    logger = logging.getLogger("micrompn")
    for handler in list(logger.handlers):
        logger.removeHandler(handler)
        handler.close()
