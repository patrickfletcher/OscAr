from importlib.util import find_spec
from pathlib import Path

import pytest

from oscarkit import Project
from tests.manufactured import create_project


@pytest.fixture(scope="session", autouse=True)
def _isolate_display_settings(tmp_path_factory: pytest.TempPathFactory) -> None:
    # A later run can reuse a temporary project path and restore an old view.
    if find_spec("PySide6") is None:
        return
    from PySide6.QtCore import QSettings

    QSettings.setPath(
        QSettings.Format.IniFormat,
        QSettings.Scope.UserScope,
        str(tmp_path_factory.mktemp("preferences")),
    )


@pytest.fixture
def manufactured_project(tmp_path: Path) -> Project:
    """Use the same disposable project for tests and inspector timings."""
    return create_project(tmp_path)
