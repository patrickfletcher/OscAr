"""Publish a freshly staged directory on the same volume."""

import os
import time
from pathlib import Path


def rename_new(source: Path, destination: Path) -> None:
    """Retry short sharing violations from Windows indexers and sync clients."""
    for attempt in range(6):
        if destination.exists():
            raise FileExistsError(f"Choose a new folder: {destination}")
        try:
            source.rename(destination)
            return
        except PermissionError as exc:
            winerror = getattr(exc, "winerror", None)
            if os.name != "nt" or winerror not in (5, 32, 33) or attempt == 5:
                raise
            time.sleep(0.015 * 2**attempt)
