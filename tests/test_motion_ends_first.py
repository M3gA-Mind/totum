"""A `joined` waits for `reaches` without a condition only if the whole motion goes on.

`reaches` follows the unknowns that it is about. A `joined` may have more unknowns than that, and
each of them may end the motion first: the second checker may leave out "unless the motion ends
first" only where the rule in `_check_joined` shows that none does.
"""

import json
from pathlib import Path
from textwrap import dedent
from typing import Any

from totum import certificates
from totum.checking.checker import check
from totum.prover.witness.book import Book

CLOCK = """
t, y, z, u, w, c = (unknown(name) for name in ("t", "y", "z", "u", "w", "c"))

@theorem
def a_clock_gets_to_five():
    return reaches([(t, 1)], start=[t == 0], goal=[t == 5], within=6)

CLOCK_AS_Y = a_clock_gets_to_five.where([(t, y)])
"""

ENDS = "so, at the start or later, unless the motion ends first: "
GETS = "so, at the start or later: "


def last_lines(program: str) -> dict[str, str]:
    """The last printed line of each theorem of a program, as the second checker prints it."""
    return {name: lines[-1] for name, lines in whole_lines(program).items()}


def whole_lines(program: str) -> dict[str, list[str]]:
    """All the printed lines of each theorem of a program."""
    result = check("from totum import *\n" + dedent(program), "ends.totum.py")
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    checked = certificates.check(data)
    assert not checked.problems, checked.problems
    return {name: lines for name, [lines] in checked.theorems}


def joined_beside(rates: str, start: str, given: str = "") -> str:
    """A `joined` that waits for the clock as `y`, with these rates, and shows that y is 5."""
    body = f"joined([CLOCK_AS_Y], {rates}, once=[y == 5], start=[{start}])"
    body = f"with given({given}):\n        return {body}" if given else f"return {body}"
    return f"\n@theorem\ndef it():\n    {body}\n"


def test_a_motion_that_blows_up_beside_a_clock_may_end_first() -> None:
    """w' = w^2 from 1 is w = 1 / (1 - y): no value at y = 1, so y never gets to 5.

    The clock by itself gets to 5 at once. Beside it, w has no value from y = 1 on, so the motion
    ends there and the moment y = 5 does not come. The words may not say that it does.
    """
    lines = last_lines(CLOCK + joined_beside("[(y, 1), (w, w * w)]", "y == 0, w == 1"))
    assert lines["it"] == ENDS + "y - 5 == 0"
    assert lines["a_clock_gets_to_five"] == GETS + "t - 5 == 0"


def test_what_is_followed_under_another_name_goes_on() -> None:
    lines = last_lines(CLOCK + joined_beside("[(y, 1)]", "y == 0"))
    assert lines["it"] == GETS + "y - 5 == 0"


def test_what_is_added_up_from_what_is_followed_goes_on() -> None:
    """z' = y: z is an integral of y over a finite time, so it has a value up to the goal."""
    lines = last_lines(CLOCK + joined_beside("[(y, 1), (z, y)]", "y == 0, z == 0"))
    assert lines["it"] == GETS + "y - 5 == 0"


def test_a_second_clock_beside_a_followed_one_goes_on() -> None:
    lines = last_lines(CLOCK + joined_beside("[(y, 1), (u, 1)]", "y == 0, u == 0"))
    assert lines["it"] == GETS + "y - 5 == 0"


def test_a_sum_of_a_sum_goes_on() -> None:
    """The sums are closed in steps: u' = z, with z' = y, and y followed."""
    lines = last_lines(CLOCK + joined_beside("[(y, 1), (u, z), (z, y)]", "y == 0, z == 0, u == 0"))
    assert lines["it"] == GETS + "y - 5 == 0"


def test_a_sum_beside_a_fixed_number_goes_on() -> None:
    lines = last_lines(
        CLOCK + joined_beside("[(y, 1), (z, c * y)]", "y == 0, z == 0", given="c > 0, c < 2")
    )
    assert lines["it"] == GETS + "y - 5 == 0"


TWO = """
t, w, z = (unknown(name) for name in ("t", "w", "z"))

@theorem
def first_clock():
    return reaches([(t, 1)], start=[t == 0], goal=[t == 5], within=6)

@theorem
def second_clock():
    return reaches([(t, 1)], start=[t == 5], goal=[t == 9], within=5)

@theorem
def first_with_w():
    return reaches([(t, 1), (w, w * w)], start=[t == 0, w == exact("0.1")], goal=[t == 5], within=6)
"""


def test_two_reaches_in_a_row_that_both_cover_all_go_on() -> None:
    lines = last_lines(
        TWO
        + """
@theorem
def in_a_row():
    return joined([first_clock, second_clock], [(t, 1), (z, t)], once=[t == 9],
                  start=[t == 0, z == 0])
"""
    )
    assert lines["in_a_row"] == GETS + "t - 9 == 0"


def test_a_second_reach_that_does_not_cover_all_may_end_first() -> None:
    """w' = w^2 from 1/10 is w = 1 / (10 - t): no value at t = 10, so t never gets to 14.

    The first `reaches` follows w up to t = 5, where w = 1/5. The second, from where the first
    got to, follows the clock only, and w ends the motion at t = 10, before 14.
    """
    lines = last_lines(
        TWO
        + """
@theorem
def long_clock():
    return reaches([(t, 1)], start=[t == 5], goal=[t == 14], within=10)

@theorem
def in_a_row():
    return joined([first_with_w, long_clock], [(t, 1), (w, w * w)], once=[t == 14],
                  start=[t == 0, w == exact("0.1")])
"""
    )
    assert lines["in_a_row"] == ENDS + "t - 14 == 0"


def test_a_first_reach_that_does_not_cover_all_may_end_first() -> None:
    """w' = w^2 from 1/2 is w = 1 / (2 - t): no value at t = 2, so t never gets to 9.

    Neither `reaches` follows w, and it ends the motion before the first goal at t = 5.
    """
    lines = last_lines(
        TWO
        + """
@theorem
def in_a_row():
    return joined([first_clock, second_clock], [(t, 1), (w, w * w)], once=[t == 9],
                  start=[t == 0, w == exact("0.5")])
"""
    )
    assert lines["in_a_row"] == ENDS + "t - 9 == 0"


def test_growth_in_proportion_is_not_shown_to_go_on() -> None:
    """w' = w goes on for ever in truth. The rule has nothing of itself in a rate, so it says no.

    A "no" is safe: the words then keep the condition, which is true.
    """
    lines = last_lines(CLOCK + joined_beside("[(y, 1), (w, w)]", "y == 0, w == 1"))
    assert lines["it"] == ENDS + "y - 5 == 0"


def test_a_rate_with_a_division_is_not_shown_to_go_on() -> None:
    """z' = 1 / c with c fixed and above 0 goes on, but a division is outside the rule."""
    lines = last_lines(
        CLOCK + joined_beside("[(y, 1), (z, 1 / c)]", "y == 0, z == 0", given="c > 0")
    )
    assert lines["it"] == ENDS + "y - 5 == 0"


def test_an_unknown_put_for_a_formula_is_not_shown_to_go_on() -> None:
    """p is put for 2 w, so w itself is not what `reaches` followed: w' = 2 w^2 is left over.

    In truth this motion goes on: p = 2 w stays in the tubes up to t = 5, and so does w. The rule
    only does not see it, and its "no" is safe, as the words with the condition are true.
    """
    lines = last_lines(
        """
t, p, y, w = (unknown(name) for name in ("t", "p", "y", "w"))

@theorem
def a_clock_gets_to_five_beside_p():
    return reaches([(t, 1), (p, p * p)], start=[t == 0, p == exact("0.1")], goal=[t == 5], within=6)

@theorem
def it():
    return joined([a_clock_gets_to_five_beside_p.where([(t, y), (p, 2 * w)])],
                  [(y, 1), (w, 2 * w * w)], once=[y == 5], start=[y == 0, w == exact("0.05")])
"""
    )
    assert lines["it"] == ENDS + "y - 5 == 0"


def test_an_unknown_without_a_rate_that_is_not_fixed_is_not_shown_to_go_on() -> None:
    """In z' = c, c may be another number at each moment, and then z may have no value."""
    lines = last_lines(CLOCK + joined_beside("[(y, 1), (z, c)]", "y == 0, z == 0"))
    assert lines["it"] == ENDS + "y - 5 == 0"


def test_a_cycle_of_sums_is_not_shown_to_go_on() -> None:
    """z' = u and u' = z lean on each other: neither is added up from what is followed.

    In truth this motion goes on for ever, as z and u grow like e^y. The rule does not show it,
    and "no" is the safe answer: the words keep a condition that is true.
    """
    lines = last_lines(CLOCK + joined_beside("[(y, 1), (z, u), (u, z)]", "y == 0, z == 1, u == 1"))
    assert lines["it"] == ENDS + "y - 5 == 0"


def test_the_spring_that_goes_round_still_says_that_nothing_ends_it() -> None:
    """The library's spring: `reaches` follows all of x, v and t, so nothing is left over."""
    text = (Path(__file__).parent.parent / "examples/a_spring_goes_round.totum.py").read_text()
    lines = last_lines(text.split("# Prints:")[0])
    assert lines["it_is_back_where_it_began"].startswith(GETS)
    assert lines["a_stiff_spring_goes_round_for_ever"] == (
        "and then nothing ends it: one motion from that start goes on for ever"
    )


def test_a_motion_that_does_not_come_back_by_the_rule_keeps_its_condition() -> None:
    """w' = c w with c given 0: w stays where it began, and the motion goes on for ever.

    The rule does not show that, as w is not followed and its rate has w in it, so the words say
    "if it gets there". That "no" is safe: they are true, only weaker than the motion.
    """
    lines = whole_lines(
        """
t, w, w0, c = (unknown(n) for n in ("t", "w", "w0", "c"))
RATES = [(t, 1), (w, c * w)]

@theorem
def w_stays():
    with given(c == 0):
        return lasts(RATES, always=[], never_falls=[w >= w0, w0 >= w],
                     example=[t == 0, w == 1, w0 == 1, c == 0])

@theorem
def clock_gets_to_five():
    return reaches([(t, 1)], start=[t == 0], goal=[t == 5], within=6)

@theorem
def back():
    with given(c == 0):
        return joined([w_stays, clock_gets_to_five], RATES, once=[t > 0, w == w0],
                      start=[t == 0, w == w0])

@theorem
def round_for_ever():
    return comes_back(back, RATES, clock=t)
"""
    )
    assert lines["round_for_ever"][-3:] == [
        "so, at some later moment, unless the motion ends first: "
        "t - 5 == 0 and t > 0 and w - w0 == 0",
        "if it gets there, then from that moment on: w is what it was one turn before, "
        "where a turn is as long as it took to that moment by the clock t",
        "and if it gets there, nothing ends it: one motion from that start goes on for ever",
    ]


JOINED_TWICE = (
    CLOCK
    + """
@theorem
def once_joined():
    return joined([CLOCK_AS_Y], [(y, 1), (z, y)], once=[y == 5], start=[y == 0, z == 0])
"""
)


def test_a_join_of_a_join_that_is_sure_goes_on() -> None:
    lines = last_lines(
        JOINED_TWICE
        + """
@theorem
def twice_joined():
    return joined([once_joined], [(y, 1), (z, y)], once=[y == 5], start=[y == 0, z == 0])
"""
    )
    assert lines["once_joined"] == GETS + "y - 5 == 0"
    assert lines["twice_joined"] == GETS + "y - 5 == 0"


def test_a_join_of_a_join_with_something_added_may_end_first() -> None:
    """w' = w^2 from 1 is w = 1 / (1 - y), so y never gets to 5, as for a clock by itself."""
    lines = last_lines(
        JOINED_TWICE
        + """
@theorem
def twice_joined():
    return joined([once_joined], [(y, 1), (z, y), (w, w * w)], once=[y == 5],
                  start=[y == 0, z == 0, w == 1])
"""
    )
    assert lines["once_joined"] == GETS + "y - 5 == 0"
    assert lines["twice_joined"] == ENDS + "y - 5 == 0"


def test_a_rate_with_an_exp_is_not_shown_to_go_on() -> None:
    """z' = e^y goes on in truth. An exp is outside the rule, so it says no, which is safe."""
    lines = last_lines(CLOCK + joined_beside("[(y, 1), (z, exp(y))]", "y == 0, z == 0"))
    assert lines["it"] == ENDS + "y - 5 == 0"


def test_a_rate_with_a_root_is_not_shown_to_go_on() -> None:
    """z' = sqrt(c) with c fixed and above 0 goes on in truth. A root is outside the rule."""
    lines = last_lines(
        CLOCK + joined_beside("[(y, 1), (z, sqrt(c))]", "y == 0, z == 0", given="c > 0")
    )
    assert lines["it"] == ENDS + "y - 5 == 0"
