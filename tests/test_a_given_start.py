"""What is given about what moves is about the start, and a motion has to be able to start there.

`with given(x > 0):` around a motion from x = -1 makes a theorem that rests on both, and no motion
starts so. Anything would follow. Each word that follows a motion refuses it, as `given` refuses
what can never be true.
"""

import json
from textwrap import dedent, indent
from typing import Any

import pytest

from totum import certificates
from totum.checking.checker import Result, check
from totum.prover.witness.book import Book

HEAD = """
x, v, t = unknown("x"), unknown("v"), unknown("t")
p, n = unknown("p", above=0), unknown("n", above=0)
last, margin = unknown("last"), unknown("margin", above=0)
"""


def ran(body: str, more: str = "") -> Result:
    program = dedent(HEAD) + dedent(more) + "\n@theorem\ndef it():\n" + indent(dedent(body), "    ")
    return check(program, "start.totum.py")


def problem(body: str, more: str = "") -> str:
    result = ran(body, more)
    assert not result.ok, "it was accepted"
    return result.problems[0].message


def proved(body: str, more: str = "") -> None:
    """It passes, and the second checker accepts what it wrote."""
    result = ran(body, more)
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    assert not certificates.check(data).problems


NOTHING = "A theorem about such a start would be about no motion at all"
STAYS = """
@theorem
def stays():
    return lasts([(x, -1)], always=[x < 0])
"""


@pytest.mark.parametrize(
    ("given", "word", "what"),
    [
        ("x > 0", "reaches([(x, x)], start=[x == -1], goal=x == -2, within=10)", "`start`"),
        ("x > 0", "reaches([(x, 1)], start=[x >= -2, x <= -1], goal=x >= 1, within=4)", "`start`"),
        ("x > 0", "encloses([(x, -1)], start=[x == -1], time=1, goal=[x < -1])", "`start`"),
        ("x > 0", "lasts([(x, -1)], always=[x < -1])", "`always`"),
        (
            "x > 0",
            "happens(x <= -5, [(x, -1)], counts_down=x + 5, by=1, throughout=[x < 0])",
            "`throughout`",
        ),
        ("x > 0", "hits(x, [(x, 1)], rising_by=1)", "`throughout`, and the level below zero"),
        (
            "x > 0",
            "settles(x, [(x, 0)], at=last, within=margin, never_below=-10, "
            "throughout=[x < 0, x >= -10])",
            "`throughout`",
        ),
        ("x > 0", "joined([stays], [(x, -1)], start=[x < -1], always=[x < 0])", "`start`"),
        ("x >= 1", "repeats([(x, x + 1)], start=[(x, 0)], keeps=[x >= 0])", "`start`"),
    ],
)
def test_a_motion_that_cannot_start_where_it_is_given_is_refused(
    given: str, word: str, what: str
) -> None:
    found = problem(f"with given({given}):\n    return {word}", STAYS)
    assert found.startswith(f"no state was found at the start that meets all claims of {what}")
    assert f"all that is given ('{given.replace('x >= 1', '- 1 + x >= 0')}')" in found or (
        "all that is given ('x > 0')" in found
    )
    assert NOTHING in found


@pytest.mark.parametrize(
    "word",
    [
        "reaches([(p, -1)], start=[p == -1], goal=p == -2, within=3)",
        "encloses([(x, -1)], start=[x == -1, p == -1], time=1, goal=[x < p])",
        "repeats([(n, n + 1)], start=[(n, 0)], keeps=[n >= 0])",
    ],
)
def test_a_start_below_the_bound_of_an_unknown_is_refused(word: str) -> None:
    found = problem(f"return {word}")
    assert "and what each unknown is above" in found
    assert NOTHING in found


@pytest.mark.parametrize(
    "body",
    [
        # What is given holds at the start: here x stays where the root has a value.
        """
        with given(x >= 0):
            return reaches([(x, sqrt(x) + 1)], start=[x == 1], goal=x == 2, within=3)
        """,
        # The middle of the box is not above 1, but part of the box is.
        """
        with given(x > 1):
            return reaches([(x, 1)], start=[x >= 0, x <= 2], goal=x > 2, within=4)
        """,
        """
        with given(x >= 0):
            return lasts([(x, 1)], always=[x > -1])
        """,
        """
        with given(x > 0):
            return encloses([(x, 1)], start=[x == 1], time=1, goal=[x > 1])
        """,
        """
        with given(x >= 0):
            return repeats([(x, x + 1)], start=[(x, 0)], keeps=[x >= 0])
        """,
    ],
)
def test_what_is_given_and_true_at_the_start_is_still_accepted(body: str) -> None:
    proved(body)
