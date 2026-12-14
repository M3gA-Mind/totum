"""What all tests share."""

from collections import defaultdict
from collections.abc import Iterator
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
