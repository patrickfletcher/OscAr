"""Invariants of the installed package as a whole."""

import subprocess
import sys


def test_importing_the_library_never_loads_qt() -> None:
    # A fresh interpreter keeps GUI tests that load Qt from masking a violation.
    probe = (
        "import sys, oscarkit;"
        "loaded = {m.split('.')[0] for m in sys.modules};"
        "print(sorted(loaded & {'PySide6', 'pyqtgraph'}))"
    )
    result = subprocess.run(
        [sys.executable, "-c", probe], capture_output=True, text=True, check=True
    )
    assert result.stdout.strip() == "[]"
