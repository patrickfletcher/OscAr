"""Desktop entry points. Only widgets need the optional GUI dependencies."""

from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .inspector import Inspector as Inspector


def __getattr__(name: str) -> Any:
    if name == "Inspector":
        from .inspector import Inspector

        return Inspector
    raise AttributeError(name)


def main() -> int:
    """Launch the inspector."""
    from .inspector import main as launch

    return launch()
