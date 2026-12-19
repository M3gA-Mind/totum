"""Combine the cases seen during independent checks of the library."""

import json
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import TypedDict

Tried = dict[tuple[str, str], set[bool]]
Called = dict[tuple[str, str], dict[str, dict[str, object]]]


class ObservationReport(TypedDict):
    """JSON data collected from one or more test workers."""

    parts: list[int]
    ranges: list[tuple[str, str, bool]]
    probes: list[tuple[str, str, str]]


@dataclass
class Observations:
    """Range answers and Boolean probes from the library partitions that ran."""

    parts: set[int] = field(default_factory=set)
    ranges: set[tuple[str, str, bool]] = field(default_factory=set)
    probes: set[tuple[str, str, str]] = field(default_factory=set)

    def record(self, part: int, tried: Tried, probes: set[tuple[str, str, str]]) -> None:
        """Record a completed partition using names that are portable across workers."""
        self.parts.add(part)
        self.ranges.update(
            (Path(file).name.removesuffix(".totum.py"), name, answer)
            for (file, name), answers in tried.items()
            for answer in answers
        )
        self.probes.update(probes)

    def data(self) -> ObservationReport:
        """A stable report for pytest workers and CI machines to exchange."""
        return {
            "parts": sorted(self.parts),
            "ranges": sorted(self.ranges),
            "probes": sorted(self.probes),
        }

    def merge(self, data: ObservationReport) -> None:
        """Add another worker's report, counting each probe and range answer once."""
        self.parts.update(data["parts"])
        self.ranges.update((program, name, answer) for program, name, answer in data["ranges"])
        self.probes.update((program, name, argument) for program, name, argument in data["probes"])

    def verify(self, expected_parts: set[int], expected_ranges: set[tuple[str, str]]) -> None:
        """Require the same evidence even when the checks ran in separate processes."""
        assert self.parts == expected_parts, f"library partitions checked: {sorted(self.parts)}"
        missing = {
            (program, name, answer) for program, name in expected_ranges for answer in (False, True)
        } - self.ranges
        assert not missing, f"missing library range cases: {sorted(missing)}"
        assert 2 * len(self.probes) > 1000, (
            f"too few library Boolean probes: {2 * len(self.probes)}"
        )


if __name__ == "__main__":
    from test_world import documented_ranges

    report = Observations()
    for filename in sys.argv[2:]:
        report.merge(json.loads(Path(filename).read_text(encoding="utf-8")))
    report.verify(set(range(int(sys.argv[1]))), documented_ranges())
