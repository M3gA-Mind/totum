"""What all tests share."""

import json
from collections import defaultdict
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest

from totum import Law, Reduction, library

Tried = dict[tuple[str, str], set[bool]]
"""For each file and name in it, the answers that its range has given."""


@pytest.fixture(scope="session", autouse=True)
def tried_by_the_library() -> Iterator[Tried]:
    """Which sides of each range the library tries, noted whenever its programs are checked.

    Each is checked once for all tests, so this listens from the start. It leaves out what
    examples and tests try themselves, since the library must show both sides on its own.

    Some programs are checked even before, while tests are collected. Those results are dropped. So
    each process has them from its own tests only, whichever tests it runs and in whatever order.
    """
    answers: Tried = defaultdict(set)

    def listen(kind: type[Any], code: str) -> None:
        applies = kind.applies

        def noted(self: Any, *case: object) -> bool:
            answer: bool = applies(self, *case)
            if library._loading and library._loading[-1].is_relative_to(library.LIBRARY):
                answers[getattr(self, code).__code__.co_filename, self.name].add(answer)
            return answer

        patch.setattr(kind, "applies", noted)

    with pytest.MonkeyPatch.context() as patch:
        listen(Law, "test")
        listen(Reduction, "formula")
        library.forget()
        yield answers


DURATIONS = Path(__file__).parent / "durations.json"
"""How long each test took when it was last measured, in seconds, to balance the shards of CI."""


def pytest_addoption(parser: pytest.Parser) -> None:
    parser.addoption(
        "--shard",
        metavar="I/N",
        help="run only part I of N, the parts as alike in time as durations.json says",
    )
    parser.addoption(
        "--write-durations",
        action="store_true",
        help="measure each test, and write the times to tests/durations.json",
    )


def _unit(item: pytest.Item) -> str:
    """What a shard takes whole: a group of tests that share a process, or else a file.

    The tests of a file mostly need the same library programs, so a shard that takes them all checks
    each program once. Tests marked with one `xdist_group` need to share a process, so they share a
    shard too.
    """
    group = item.get_closest_marker("xdist_group")
    return f"group {group.args[0]}" if group else f"file {item.path}"


@pytest.hookimpl(trylast=True)
def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    """Keep only the tests of this shard. Every process works it out alike, from the same list."""
    shard = config.getoption("--shard")
    if not shard:
        return
    number, _, count = str(shard).partition("/")
    if not (number.isdigit() and count.isdigit() and 1 <= int(number) <= int(count)):
        raise pytest.UsageError(f"--shard takes I/N, such as 2/4, with 1 <= I <= N, not {shard!r}")
    known: dict[str, float] = json.loads(DURATIONS.read_text()) if DURATIONS.exists() else {}
    units: dict[str, list[pytest.Item]] = defaultdict(list)
    for item in items:
        units[_unit(item)].append(item)

    def weight(name: str) -> float:
        # A test that was never measured, or took under a tenth of a second, counts as that.
        return sum(known.get(item.nodeid, 0.1) for item in units[name])

    # The longest first, each to the shard with the least so far: never more than 4/3 of the best.
    loads = [0.0] * int(count)
    mine: set[str] = set()
    for name in sorted(units, key=lambda name: (-weight(name), name)):
        least = loads.index(min(loads))
        loads[least] += weight(name)
        if least == int(number) - 1:
            mine.add(name)
    kept = [item for item in items if _unit(item) in mine]
    config.hook.pytest_deselected(items=[item for item in items if _unit(item) not in mine])
    items[:] = kept


_measured: dict[str, float] = {}


def pytest_runtest_logreport(report: pytest.TestReport) -> None:
    _measured[report.nodeid] = _measured.get(report.nodeid, 0.0) + report.duration


def pytest_sessionfinish(session: pytest.Session) -> None:
    """Write the times down, if asked, from the process that heard from all the others."""
    if not session.config.getoption("--write-durations") or hasattr(session.config, "workerinput"):
        return
    times = {name: round(t, 1) for name, t in sorted(_measured.items()) if t >= 0.1}
    DURATIONS.write_text(json.dumps(times, indent=0) + "\n", encoding="utf-8")
