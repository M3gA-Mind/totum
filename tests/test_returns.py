"""A cycle that comes back to where it started: what `returns` shows, and what it refuses."""

from collections.abc import Iterator
from textwrap import dedent
from typing import Any

import pytest

from totum import ChemError, certificates, given, returns, unknown
from totum.checking.checker import Result, check
from totum.checking.evidence import gather
from totum.prover import nothing_given
from totum.prover.witness.book import Book

q, x, k, Q = unknown("q"), unknown("x"), unknown("k"), unknown("Q")
# x drifts one way then back as q runs from Q down to 0, so over the cycle it ends where it began.
SCALLOP = [(q, -1), (x, -k * (q - Q / 2))]
A_CASE = [k == 1, Q == 2, q == 2, x == 0]


@pytest.fixture(autouse=True)
def _inside_a_claim(request: pytest.FixtureRequest) -> Iterator[None]:
    """`returns` is refused outside a claim, so each test is the body of one."""
    with gather("a test", request.function.__code__), nothing_given():
        yield


def test_shows_a_cycle_that_comes_back_to_its_start() -> None:
    with given(k > 0, Q > 0, example=A_CASE):
        assert returns(x == 0, SCALLOP, cycles=q, by=Q)


def test_rejects_cycles_that_is_not_a_formula() -> None:
    """A `cycles` that is no formula is refused, rather than reaching an attribute of None."""
    with given(Q > 0), pytest.raises(ChemError, match=r"`cycles` takes a single unknown"):
        assert returns(x == 0, [(q, -1), (x, q)], cycles=[], by=Q)


def test_rejects_a_cycle_variable_that_does_not_count_down_at_one() -> None:
    with given(Q > 0), pytest.raises(ChemError, match=r"must change at the rate -1"):
        assert returns(x == 0, [(q, -2), (x, q)], cycles=q, by=Q)


def test_rejects_a_rate_whose_net_change_over_the_cycle_is_not_zero() -> None:
    with given(k > 0, Q > 0, example=A_CASE), pytest.raises(ChemError, match=r"net change of"):
        assert returns(x == 0, [(q, -1), (x, k)], cycles=q, by=Q)


def test_rejects_a_goal_that_is_not_a_claim() -> None:
    with given(Q > 0), pytest.raises(ChemError, match=r"the goal is one claim"):
        assert returns(x, [(q, -1), (x, q)], cycles=q, by=Q)


def test_returns_refuses_a_rate_that_rests_on_another_moving_unknown() -> None:
    with (
        given(k > 0, Q > 0, example=A_CASE),
        pytest.raises(ChemError, match="other moving unknown"),
    ):
        returns(x == 0, [*SCALLOP, (k, 1)], cycles=q, by=Q)


def test_returns_refuses_a_denominator_that_changes_over_the_cycle() -> None:
    with (
        given(k > 0, Q > 0, q > -1, example=A_CASE),
        pytest.raises(ChemError, match=r"cycle variable.*denominator"),
    ):
        returns(x == 0, [(q, -1), (x, (q - Q / 2) / (q + 1))], cycles=q, by=Q)


HEAD = """
from totum import *

q = unknown("q")
x = unknown("x")
k = unknown("k")
Q = unknown("Q")


@theorem
def comes_back() -> bool:
    \"\"\"x ends the cycle where it began.\"\"\"
    with given(k > 0, Q > 0, example=[k == 1, Q == 2, q == 2, x == 0]):
        return returns(x == 0, [(q, -1), (x, -k * (q - Q / 2))], cycles=q, by=Q)
"""


def _written(source: str = HEAD) -> dict[str, Any]:
    """Write the proof of the cycle down, and check it as `certificates.py` would."""
    result: Result = check(dedent(source), "returns.totum.py")
    assert result.ok, result.problems
    book = Book()
    book.add(result.theorems[-1])
    data: dict[str, Any] = book.data()
    assert not certificates.check(data).problems
    return data


def _statement(data: dict[str, Any]) -> dict[str, Any]:
    statements: list[dict[str, Any]] = data["statements"]
    [statement] = statements
    assert statement["rule"] == "returns"
    return statement


def test_writes_and_checks_a_proof_of_a_cycle() -> None:
    """`--proofs` could not write a `returns` goal at all before: `_WRITE` had no entry."""
    assert _written()


def test_returns_accepts_a_fixed_nonzero_denominator() -> None:
    assert _written(HEAD.replace("-k * (q - Q / 2)", "(q - Q / 2) / k"))


def test_returns_accepts_an_explicitly_zero_rate_for_a_coefficient() -> None:
    source = HEAD.replace("given(k > 0, Q > 0", "given(Q > 0")
    assert _written(source.replace("(q, -1),", "(q, -1), (k, 0),"))


def test_checker_refuses_a_forged_return_with_another_moving_unknown() -> None:
    data = _written(HEAD.replace("given(k > 0, Q > 0", "given(Q > 0"))
    statement = _statement(data)
    moving = next(i for i, atom in enumerate(statement["atoms"]) if atom.get("name") == "k")
    statement["fixed"] = [i for i in statement["fixed"] if i != moving]
    statement["rates"].append([moving, [["1", []]]])
    assert any("other moving unknown" in problem for problem in certificates.check(data).problems)


def test_checker_requires_the_cycle_to_start_at_its_length() -> None:
    data = _written()
    _statement(data)["start"] = []
    assert any("cycle starts" in problem for problem in certificates.check(data).problems)


def test_refuses_a_cycle_variable_that_does_not_count_down_at_one() -> None:
    """The cycle variable must fall at the rate -1, or the integral is not over the cycle."""
    data = _written()
    statement = _statement(data)
    [cycle] = statement["counts"][0]
    turning = cycle[1][0][0]
    statement["rates"] = [
        [atom, [["-2", []]] if atom == turning else rate] for atom, rate in statement["rates"]
    ]
    assert certificates.check(data).problems


def test_refuses_a_length_of_the_cycle_that_moves() -> None:
    """`by` has to be fixed: if it changes, the integral is not the net change."""
    data = _written()
    statement = _statement(data)
    [by] = statement["counts"][1]
    length = by[1][0][0]
    statement["fixed"] = [atom for atom in statement["fixed"] if atom != length]
    statement["rates"] = [*statement["rates"], [length, [["1", []]]]]
    assert certificates.check(data).problems


def test_refuses_a_rate_that_no_longer_integrates_to_zero() -> None:
    """The heart of it: the check works the integral out again, so a changed rate is caught.

    The written proof says the net change is the empty formula. Scaling one term of the rate of
    the formula that comes back makes the real integral something else, and the proof no longer
    shows it.
    """
    data = _written()
    statement = _statement(data)
    [cycle] = statement["counts"][0]
    turning = cycle[1][0][0]
    changed = []
    for atom, rate in statement["rates"]:
        if atom != turning and len(rate) > 1:
            rate = [[term[0] if index else "1/3", term[1]] for index, term in enumerate(rate)]
        changed.append([atom, rate])
    statement["rates"] = changed
    assert certificates.check(data).problems
