"""One root between two ends: `root_between`, and the check that it is one root and no other."""

import copy
import json
from collections.abc import Callable, Iterator
from textwrap import dedent
from typing import Any

import pytest

from totum import ChemError, certificates, given, root_between, unknown
from totum.checking.checker import check
from totum.checking.evidence import gather
from totum.prover import nothing_given
from totum.prover.witness.book import Book

u, r, s = unknown("u"), unknown("r"), unknown("s")
m = unknown("m", above=0)


@pytest.fixture(autouse=True)
def _inside_a_claim(request: pytest.FixtureRequest) -> Iterator[None]:
    with gather("a test", request.function.__code__), nothing_given():
        yield


# --- What it shows. ---


def test_a_rising_cubic_has_one_root_between_its_ends() -> None:
    assert root_between(u**3 + u - 2, by=u, start=0, end=2, rising_by=1, at=r)


def test_the_ends_and_the_rise_may_be_formulas_of_what_is_given() -> None:
    with given(m >= 1):
        assert root_between(m * u - m * m, by=u, start=0, end=2 * m, rising_by=m, at=r)


def test_a_formula_that_divides_has_a_root_where_it_is_shown_to_have_a_value() -> None:
    """u - 1/u - 1 is below zero at a <= 1, above zero at b >= 2, and rises by at least 1."""
    a, b = unknown("a", above=0), unknown("b")
    with given(a <= 1, b >= 2, b > a):
        with given(u >= a, u <= b):
            f = u - 1 / u - 1
        assert root_between(f, by=u, start=a, end=b, rising_by=1, at=r)


# --- What is refused. ---


def test_a_formula_above_zero_at_the_start_is_refused() -> None:
    with pytest.raises(ChemError, match="not above zero at the start"):
        root_between(u**3 + u - 2, by=u, start=2, end=3, rising_by=1, at=r)


def test_a_formula_below_zero_at_the_end_is_refused() -> None:
    with pytest.raises(ChemError, match="not below zero at the end"):
        root_between(u**3 + u - 2, by=u, start=0, end=1 - 1, rising_by=1, at=r)


def test_a_rise_that_the_formula_does_not_keep_is_refused() -> None:
    with pytest.raises(ChemError, match="does not fall"):
        root_between(u**3 + u - 2, by=u, start=0, end=2, rising_by=2, at=r)


def test_a_rise_of_zero_is_refused() -> None:
    with pytest.raises(ChemError, match="rise is above zero"):
        root_between(u**3 + u - 2, by=u, start=0, end=2, rising_by=0, at=r)


def test_a_formula_that_may_turn_back_has_no_one_root() -> None:
    """u^3 - u - 1 and (u - 1)^2 - 1 both cross zero, but the second falls first."""
    with pytest.raises(ChemError, match="does not fall"):
        root_between((u - 1) ** 2 - 1, by=u, start=0, end=3, rising_by=1, at=r)


def test_the_root_may_not_have_a_bound_of_its_own() -> None:
    with pytest.raises(ChemError, match="no bound"):
        root_between(u**3 + u - 2, by=u, start=0, end=2, rising_by=1, at=m)


def test_the_root_may_not_be_a_number_that_is_given_about() -> None:
    with given(r >= 0), pytest.raises(ChemError, match="`at` is the root"):
        root_between(u**3 + u - 2, by=u, start=0, end=2, rising_by=1, at=r)


def test_the_root_may_not_be_in_the_formula() -> None:
    with pytest.raises(ChemError, match="`at` is the root"):
        root_between(u**3 + r - 2, by=u, start=0, end=2, rising_by=1, at=r)


def test_what_runs_may_not_be_given_about() -> None:
    with given(u >= 0), pytest.raises(ChemError, match="which runs"):
        root_between(u**3 + u - 2, by=u, start=0, end=2, rising_by=1, at=r)


def test_the_ends_may_not_be_about_what_runs() -> None:
    with pytest.raises(ChemError, match="may not be about u"):
        root_between(u**3 + u - 2, by=u, start=0, end=u, rising_by=1, at=r)


# --- What the second checker refuses. ---

PROGRAM = """
from totum import *
u, r = unknown("u"), unknown("r")
m = unknown("m", above=0)

@theorem
def cubic():
    return root_between(u**3 + u - 2, by=u, start=0, end=2, rising_by=1, at=r)

@theorem
def scaled():
    with given(m >= 1):
        return root_between(m * u - m * m, by=u, start=0, end=2 * m, rising_by=m, at=r)
"""


def written(theorem: str = "cubic") -> dict[str, Any]:
    result = check(dedent(PROGRAM), "roots.totum.py")
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        if one.name == theorem:
            assert book.add(one)
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


def the_root(data: dict[str, Any]) -> dict[str, Any]:
    [one] = [each for each in data["statements"] if each["rule"] == "root"]
    found: dict[str, Any] = one
    return found


def test_the_checker_says_what_was_shown() -> None:
    [(_, [lines])] = certificates.check(written()).theorems
    assert lines == [
        "so, there is exactly one number r with: r >= 0 and -r + 2 >= 0 and r + r**3 - 2 == 0"
    ]
    assert not certificates.check(written("scaled")).problems


def a_bigger_rise(one: dict[str, Any]) -> None:
    one["rise"] = [["2", []]]


def another_start(one: dict[str, Any]) -> None:
    one["low"] = [["1", []]]


def another_end(one: dict[str, Any]) -> None:
    one["high"] = [["3", []]]


def the_root_is_the_runner(one: dict[str, Any]) -> None:
    one["at"] = one["by"]


def drop_the_equality(one: dict[str, Any]) -> None:
    del one["goal"][2]


def a_wider_goal(one: dict[str, Any]) -> None:
    one["goal"][1][1][0] = ["3", []]


def forget_the_rise(one: dict[str, Any]) -> None:
    del one["proofs"][4]


def forget_the_sign_at_the_end(one: dict[str, Any]) -> None:
    del one["proofs"][2]


def swap_the_proofs(one: dict[str, Any]) -> None:
    one["proofs"][1], one["proofs"][2] = one["proofs"][2], one["proofs"][1]


def the_rise_is_not_an_increase(one: dict[str, Any]) -> None:
    """Keep the claim, but let the last proof show it without an `increases` step."""
    one["proofs"][4] = [step for step in one["proofs"][4] if step[0] != "increases"]


def an_unknown_that_is_bounded_runs(one: dict[str, Any]) -> None:
    one["by"] = len(one["atoms"]) - 1


def a_field_that_nothing_reads(one: dict[str, Any]) -> None:
    one["counts"] = []


TAMPERED: list[Callable[[dict[str, Any]], None]] = [
    a_bigger_rise,
    another_start,
    another_end,
    the_root_is_the_runner,
    drop_the_equality,
    a_wider_goal,
    forget_the_rise,
    forget_the_sign_at_the_end,
    swap_the_proofs,
    the_rise_is_not_an_increase,
    a_field_that_nothing_reads,
]


@pytest.mark.parametrize("tamper", TAMPERED, ids=lambda f: f.__name__)
def test_the_checker_refuses_a_root_that_was_changed(
    tamper: Callable[[dict[str, Any]], None],
) -> None:
    data = copy.deepcopy(written())
    tamper(the_root(data))
    assert why(data)


def test_the_checker_refuses_a_root_that_is_about_a_bounded_unknown() -> None:
    data = written("scaled")
    one = the_root(data)
    an_unknown_that_is_bounded_runs(one)
    assert why(data)
