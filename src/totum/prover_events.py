"""The value that records one sudden change in a motion."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from totum.prover import Claim, Unknown


@dataclass(frozen=True, eq=False)
class Event:
    """A sudden change in a motion, as `event` makes it. `lasts` takes these in `events`."""

    steps: Mapping[int, Unknown]
    when: tuple[Claim, ...]
    example: tuple[Claim, ...]
    labels: Mapping[int, str] = field(default_factory=dict, compare=False, repr=False)

    def __str__(self) -> str:
        """Show each changed state and the formula that replaces it."""
        return ", ".join(
            f"{self.labels.get(number, str(number))} -> {value}"
            for number, value in self.steps.items()
        )
