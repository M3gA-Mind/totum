"""A cycle that comes back to where it started: what `returns` shows, and what it refuses."""

from collections.abc import Iterator

import pytest

from totum import ChemError, given, returns, unknown
from totum.evidence import gather
from totum.prover import nothing_given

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
