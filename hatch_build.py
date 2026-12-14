"""Build hook: puts the guide for agents, `totum/llms-full.txt`, into each wheel.

The guide holds an index of the library, so a copy in the repository would be old after every
program, and would conflict between every two branches. Instead the wheel makes it from the pages
it is built from, with `site/scripts/llms.py`, and `totum --llms` prints it. A source archive does
not carry it, and an editable install does not need it: `totum --llms` makes it from the checkout.
"""

import tempfile
from pathlib import Path
from runpy import run_path
from typing import Any

from hatchling.builders.hooks.plugin.interface import BuildHookInterface


class GuideForAgents(BuildHookInterface):
    """Writes `llms-full.txt` for the wheel."""

    def initialize(self, version: str, build_data: dict[str, Any]) -> None:
        """Make the guide, and add it to the wheel."""
        if self.target_name != "wheel" or version != "standard":
            return
        generator = Path(self.root) / "site/scripts/llms.py"
        text = run_path(str(generator))["full"]()
        self._directory = tempfile.TemporaryDirectory()
        made = Path(self._directory.name) / "llms-full.txt"
        made.write_text(text, encoding="utf-8")
        build_data["force_include"][str(made)] = "totum/llms-full.txt"

    def finalize(self, version: str, build_data: dict[str, Any], artifact_path: str) -> None:
        """Remove the temporary copy."""
        directory = getattr(self, "_directory", None)
        if directory is not None:
            directory.cleanup()
