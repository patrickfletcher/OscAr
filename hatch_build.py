"""Stamp source distributions and wheels with the source revision when available."""

import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from hatchling.builders.hooks.plugin.interface import BuildHookInterface


class RevisionHook(BuildHookInterface):
    """Include Git provenance even when a wheel is installed without a checkout."""

    def initialize(self, version: str, build_data: dict) -> None:
        """Read provenance from the checkout or its source distribution."""
        root = Path(self.root)
        if not (root / ".git").exists():
            return
        try:
            revision = subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip()
            dirty = bool(
                subprocess.check_output(["git", "status", "--porcelain"], cwd=root)
            )
        except (OSError, subprocess.CalledProcessError):
            return
        self._staging = TemporaryDirectory(prefix="oscarkit-build-")
        stamp = Path(self._staging.name) / "revision.json"
        stamp.write_text(
            json.dumps({"revision": revision, "dirty": dirty}) + "\n", encoding="utf8"
        )
        target = "src/oscarkit" if self.target_name == "sdist" else "oscarkit"
        build_data["force_include"][str(stamp)] = f"{target}/_build_info.json"

    def finalize(self, version: str, build_data: dict, artifact_path: str) -> None:
        """Remove temporary build inputs after the archive closes."""
        if hasattr(self, "_staging"):
            self._staging.cleanup()
