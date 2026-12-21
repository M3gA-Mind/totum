"""A motion that starts at a regular singular point, and the checker that works it out again."""

import copy
import json
import math
from fractions import Fraction
from textwrap import dedent, indent
from typing import Any

import pytest

from totum import certificates
from totum.checking.checker import Result, check
from totum.prover.witness.book import Book

HEAD = """
from totum import *
x, th, u, eps = unknown("x"), unknown("th"), unknown("u"), unknown("eps")
SERIES = [(th, 1 - x**2 / 6 + x**4 / 120), (u, -exact("1/3") + x**2 / 30)]
"""
# Lane-Emden with n = 1 has the solution sin(x) / x, and u = th' / x. At x = 1/2 it is 0.95885107...
TRUE = math.sin(0.5) / 0.5


def ran(call: str) -> Result:
    body = (
        "with given(x > 0):\n    rates = [(x, 1), (th, x * u), (u, -(th + 3 * u) / x)]\n"
        + f"return {call}\n"
    )
    program = dedent(HEAD) + "\n@theorem\ndef it():\n" + indent(body, "    ")
    return check(program, "singular.totum.py")


def lane_emden(goal: str, series: str = "SERIES", more: str = "") -> str:
    return (
        f"emerges(rates, clock=x, series={series}, until=exact('0.5'), "
        f"remainders=[(th, eps)], goal=[{goal}]{more})"
    )


GOAL = (
    "th > exact('0.95885'), th < exact('0.95886'), eps > -exact('0.00001'), eps < exact('0.00001')"
)


def written(result: Result) -> dict[str, Any]:
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    return data


def why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


@pytest.fixture(scope="module")
def data() -> dict[str, Any]:
    return written(ran(lane_emden(GOAL)))


def statement(data: dict[str, Any]) -> dict[str, Any]:
    [one] = [s for s in data["statements"] if s["rule"] == "emerges"]
    found: dict[str, Any] = one
    return found


def test_the_true_value_is_inside_what_it_shows() -> None:
    assert 0.95885 < TRUE < 0.95886


def test_follows_the_regular_motion_out_of_the_singular_point(data: dict[str, Any]) -> None:
    assert not certificates.check(data).problems


def test_says_what_it_rests_on_in_words(data: dict[str, Any]) -> None:
    words = "\n".join(
        certificates.in_words(certificates.statement_reader._read_statement(statement(data)))
    )
    assert "it is regular where x is 0" in words
    assert "eps is what is left of th over its series" in words


def test_refuses_a_claim_finer_than_the_boxes_show() -> None:
    result = ran(lane_emden("th > exact('0.958852')"))
    [found] = result.problems
    assert "a claim is not shown by the boxes" in found.message


def test_refuses_a_series_that_is_too_short() -> None:
    result = ran(lane_emden(GOAL, series="[(th, 1 - x**2 / 6), (u, -exact('1/3'))]"))
    [found] = result.problems
    assert "cannot be followed from the singular point" in found.message


def test_refuses_an_unknown_without_a_series() -> None:
    result = ran(lane_emden(GOAL, series="[(th, 1 - x**2 / 6)]"))
    [found] = result.problems
    assert "give a series for u" in found.message


def test_refuses_a_series_with_something_that_moves_in_it() -> None:
    result = ran(lane_emden(GOAL, series="[(th, 1 - u), (u, -exact('1/3'))]"))
    [found] = result.problems
    assert "and that moves" in found.message


def test_refuses_a_clock_that_does_not_change_at_the_rate_one() -> None:
    result = ran(lane_emden(GOAL).replace("clock=x", "clock=th"))
    assert result.problems


def test_refuses_a_box_that_a_forged_proof_makes_too_narrow(data: dict[str, Any]) -> None:
    forged = copy.deepcopy(data)
    errors = statement(forged)["errors"]
    errors[0][2], errors[0][3] = "-1/1000000000", "1/1000000000"
    assert "a path may leave its box" in why(forged) or "shrink" in why(forged)


def test_refuses_a_forged_end_time(data: dict[str, Any]) -> None:
    forged = copy.deepcopy(data)
    statement(forged)["until"] = "1"
    assert why(forged)


def test_refuses_a_forged_series(data: dict[str, Any]) -> None:
    forged = copy.deepcopy(data)
    series = statement(forged)["series"]
    series[0][1] = series[0][1][:-1]
    assert why(forged)


def test_refuses_a_forged_goal(data: dict[str, Any]) -> None:
    forged = copy.deepcopy(data)
    for kind, terms in statement(forged)["goal"]:
        if kind == ">":
            for term in terms:
                if not term[1]:  # the number alone: ask for more than was shown
                    term[0] = str(Fraction(term[0]) + 1)
            break
    assert why(forged)


def test_refuses_a_fixed_number_without_two_ends() -> None:
    program = dedent(HEAD) + dedent(
        """
        a = unknown("a")

        @theorem
        def it():
            with given(x > 0, a > 0):
                return emerges(
                    [(x, 1), (th, x * u), (u, -(th + 3 * u) / x)], clock=x,
                    series=[(th, a), (u, -a / 3)], until=exact("0.5"), goal=[th > 0],
                )
        """
    )
    [found] = check(program, "free.totum.py").problems
    assert "no two ends" in found.message


def test_a_motion_that_emerges_can_be_the_first_stage_of_a_hand_over() -> None:
    """`handed_over` takes the box that `emerges` shows as the start of a `reaches`."""
    program = dedent(HEAD) + dedent(
        """
            def make_rates():
                return [(x, 1), (th, x * u), (u, -(th + 3 * u) / x)]

            @theorem
            def it_emerges():
                with given(x > 0):
                    rates = make_rates()
                return emerges(
                    rates, clock=x, series=SERIES, until=exact("0.5"),
                    remainders=[(th, eps)],
                    goal=[th > exact("0.95885"), th < exact("0.95886"), u > -exact("0.35"),
                          u < -exact("0.3")],
                )

            @theorem
            def it_goes_on():
                with given(x > 0):
                    return reaches(
                        make_rates(),
                        start=[x == exact("0.5"), th > exact("0.95885"), th < exact("0.95886"),
                               u > -exact("0.35"), u < -exact("0.3")],
                        goal=[x >= exact("0.6")], within=1,
                    )

            @theorem
            def it_all_together():
                return handed_over(it_emerges, it_goes_on)
            """
    )
    result = check(program, "hand.totum.py")
    assert not result.problems, result.problems
