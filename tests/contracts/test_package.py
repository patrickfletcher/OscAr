"""Invariants of the installed package as a whole."""

import subprocess
import sys


def test_importing_the_library_keeps_optional_dependencies_unloaded() -> None:
    # A fresh interpreter keeps other tests' imports from masking a violation.
    probe = (
        "import sys, oscarkit;"
        "loaded = {m.split('.')[0] for m in sys.modules};"
        "print(sorted(loaded & {'PySide6', 'pyqtgraph', 'matplotlib', 'pandas'}))"
    )
    result = subprocess.run(
        [sys.executable, "-c", probe], capture_output=True, text=True, check=True
    )
    assert result.stdout.strip() == "[]"
