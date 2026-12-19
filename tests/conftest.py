from pathlib import Path

import pytest

from oscarkit import Project
from tests.manufactured import create_project


@pytest.fixture
def manufactured_project(tmp_path: Path) -> Project:
    """Use the same disposable project for tests and inspector timings."""
    return create_project(tmp_path)
