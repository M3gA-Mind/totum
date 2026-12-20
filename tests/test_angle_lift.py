"""`lift_angle`: a continuous angle for a point that never reaches the origin.

It is `lasts` with two invariants of the angle, so these tests also try the second checker on what
it writes, and break the written proof in each way that matters.
"""

import copy
import json
import math
from textwrap import dedent
from typing import Any, cast

import pytest

from totum import certificates
from totum.checking.checker import check
from totum.prover.witness.book import Book

HEAD = """
from totum import *
X, Z, p, q, dp, dq = (unknown(n) for n in ("X", "Z", "p", "q", "dp", "dq"))
c, theta = unknown("c"), angle("theta")
motion = [(X, p), (Z, q), (p, dp), (q, dq)]
size = X**2 + Z**2
"""

LIFT = "lift_angle(X, Z, motion, theta, throughout=[{why}])"

JOIN = """
@theorem
def matches():
    with given(size > 0):
        e = sqrt(size)
        lifted = [*motion, (theta, (X * q - Z * p) / size)]
        return joined([it], lifted, start=[{start}],
                      always=[X == e * cos(theta), Z == e * sin(theta), e > 0],
                      throughout=[size > 0])
"""

BOTH = "X == e * cos(theta), Z == e * sin(theta)"


def run(body: str) -> Any:
    return check(dedent(HEAD) + dedent(body), "angle_lift.totum.py")


def refused(body: str) -> str:
    result = run(body)
    assert not result.ok, "it was accepted"
    return " ".join(problem.message for problem in result.problems)


def lifted(why: str = "size > 0", given: str = "") -> str:
    inside = LIFT.format(why=why)
    if not given:
        return f"@theorem\ndef it():\n    return {inside}\n"
    return f"@theorem\ndef it():\n    with given({given}):\n        return {inside}\n"


def written(body: str) -> dict[str, Any]:
    result = run(body)
    assert result.ok, result.problems
    book = Book()
    for theorem in result.theorems:
        assert book.add(theorem)
    return cast(dict[str, Any], json.loads(json.dumps(book.data())))


def the_lasts(data: dict[str, Any]) -> dict[str, Any]:
    [statement] = [s for s in data["statements"] if s["rule"] == "lasts"]
    return cast(dict[str, Any], statement)


def test_a_point_away_from_the_origin_has_a_lifted_angle() -> None:
    assert run(lifted()).ok


def test_the_lift_is_written_and_the_second_checker_accepts_it() -> None:
    data = written(lifted())
    assert not certificates.check(data).problems


def test_an_exact_match_at_the_start_stays_matched_for_all_time() -> None:
    assert run(lifted() + JOIN.format(start=BOTH)).ok


def test_the_joined_statement_is_written_and_checked_again() -> None:
    data = written(lifted() + JOIN.format(start=BOTH))
    assert not certificates.check(data).problems


@pytest.mark.parametrize(
    "start",
    [
        "X == -e * cos(theta), Z == -e * sin(theta)",
        "X == e * sin(theta), Z == e * cos(theta)",
        "X >= e * cos(theta), Z >= e * sin(theta)",
    ],
)
def test_a_start_that_is_not_the_exact_match_is_refused(start: str) -> None:
    assert refused(lifted() + JOIN.format(start=start))


def test_a_start_with_the_right_angle_but_a_wrong_size_is_refused() -> None:
    start = "X == 2 * e * cos(theta), Z == 2 * e * sin(theta)"
    assert refused(lifted() + JOIN.format(start=start))


@pytest.mark.parametrize(
    "why",
    [
        "X >= 0",
        "size >= 0",
        "size >= c",  # c is not above 0 here
        "p**2 + q**2 > 0",
    ],
)
def test_it_refuses_a_point_that_may_reach_the_origin(why: str) -> None:
    given = "c >= 0" if why == "size >= c" else "p > 0"
    assert "cannot show" in refused(lifted(why, given))


def test_it_takes_a_bound_away_from_zero_for_a_point_off_the_origin() -> None:
    assert run(lifted("size >= c", "c > 0")).ok


def test_it_does_not_take_a_given_about_a_moving_point_for_every_moment() -> None:
    """`given(size > 0)` may hold only at the start, so it cannot keep the point off the origin."""
    body = """
@theorem
def it():
    with given(size > 0):
        return lift_angle(X, Z, motion, theta, throughout=[c >= 0 * c])
"""
    assert "cannot show" in refused(body)


def test_it_refuses_an_angle_that_already_has_a_rate() -> None:
    body = """
@theorem
def it():
    with given(c > 0):
        return lift_angle(X, Z, [*motion, (theta, 1)], theta, throughout=[size >= c])
"""
    assert "cannot have one" in refused(body)


@pytest.mark.parametrize(
    "angle_arg, message",
    [
        ("X", "gets its rate"),
        ("X + theta", "one unknown angle"),
        ("sin(theta)", "one unknown angle"),
        ("2 * theta", "one unknown angle"),
        ("pi_angle", "one unknown angle"),
        ("integer('k')", "one unknown angle"),
        ("unknown('b', above=0)", "one unknown angle"),
    ],
)
def test_the_angle_is_one_unknown_that_is_not_in_the_point(angle_arg: str, message: str) -> None:
    body = f"""
@theorem
def it():
    with given(c > 0):
        return lift_angle(X, Z, motion, {angle_arg}, throughout=[size >= c])
"""
    assert message in refused(body)


def test_the_angle_may_not_be_in_the_point() -> None:
    body = """
@theorem
def it():
    with given(c > 0):
        return lift_angle(X + theta, Z, motion, theta, throughout=[size >= c])
"""
    assert "cannot be in the point" in refused(body)


def test_it_refuses_a_point_with_two_units() -> None:
    body = """
a, b = unknown("a", "m"), unknown("b", "s")
@theorem
def it():
    return lift_angle(a, b, [(a, p), (b, q)], theta, throughout=[a**2 + b**2 > 0])
"""
    assert refused(body)


def test_it_takes_no_events_so_no_jump_can_turn_the_point() -> None:
    body = """
@theorem
def it():
    with given(c > 0):
        return lift_angle(X, Z, motion, theta, throughout=[size >= c],
                          events=[event([(X, -X)], when=[X <= 0])])
"""
    assert "unexpected keyword" in refused(body)


def test_a_wrong_rate_for_the_angle_does_not_keep_the_match() -> None:
    """Directly in `lasts`: with theta' = 1 the match does not last, and the proof is refused."""
    body = """
@theorem
def it():
    with given(size > 0):
        e = sqrt(size)
        along = (X * cos(theta) + Z * sin(theta)) / e - 1
        return lasts([*motion, (theta, 1)], always=[], never_falls=[along >= 0, -along >= 0],
                     throughout=[size > 0])
"""
    assert "does not fall" in refused(body)


def test_a_sign_flipped_angle_rate_is_refused_too() -> None:
    body = """
@theorem
def it():
    with given(size > 0):
        e = sqrt(size)
        across = (X * sin(theta) - Z * cos(theta)) / e
        rate = (Z * p - X * q) / size
        return lasts([*motion, (theta, rate)], always=[], never_falls=[across >= 0, -across >= 0],
                     throughout=[size > 0])
"""
    assert "does not fall" in refused(body)


@pytest.fixture(scope="module")
def lift_data() -> dict[str, Any]:
    return written(lifted())


def test_the_checker_refuses_a_changed_rate_of_the_angle(lift_data: dict[str, Any]) -> None:
    for rate in ([["1", []]], [["-1", []]], []):
        data = copy.deepcopy(lift_data)
        statement = the_lasts(data)
        statement["rates"][-1][1] = rate
        assert certificates.check(data).problems


def test_the_checker_refuses_the_lift_without_what_keeps_the_point_off_the_origin(
    lift_data: dict[str, Any],
) -> None:
    data = copy.deepcopy(lift_data)
    the_lasts(data)["throughout"] = []
    assert certificates.check(data).problems


def test_the_checker_refuses_the_lift_with_a_throughout_that_is_not_above_zero(
    lift_data: dict[str, Any],
) -> None:
    data = copy.deepcopy(lift_data)
    statement = the_lasts(data)
    statement["throughout"] = [t for t in statement["throughout"] if t[0] != ">"]
    statement["given"] = []
    assert certificates.check(data).problems


def test_the_checker_refuses_a_lift_that_drops_its_start_claims(lift_data: dict[str, Any]) -> None:
    data = copy.deepcopy(lift_data)
    statement = the_lasts(data)
    statement["start"] = []
    assert certificates.check(data).problems


def test_the_checker_refuses_a_lift_with_one_start_claim_less(lift_data: dict[str, Any]) -> None:
    for left in range(len(the_lasts(lift_data)["start"])):
        data = copy.deepcopy(lift_data)
        statement = the_lasts(data)
        del statement["start"][left]
        assert certificates.check(data).problems, left


def test_the_checker_refuses_a_lift_whose_claims_are_changed(lift_data: dict[str, Any]) -> None:
    """The conclusion `x - e cos(theta) >= 0` made `x + e cos(theta) >= 0` is not a consequence."""
    data = copy.deepcopy(lift_data)
    statement = the_lasts(data)
    wrong = statement["always"][-1]
    wrong[1] = [[("1" if t[0] != "1" else "-1"), t[1]] for t in wrong[1]]
    statement["always"][-1] = wrong
    assert certificates.check(data).problems


def test_the_certificate_says_what_it_assumes_at_the_start(lift_data: dict[str, Any]) -> None:
    statement = the_lasts(lift_data)
    assert len(statement["start"]) == 4
    assert statement["events"] == []
    [(name, lines)] = certificates.check(lift_data).theorems
    assert name == "it"
    assert any("at first" in line for each in lines for line in each)


def _follow(turns: int = 3, steps: int = 40000) -> float:
    """A float run, which is a guess and not a proof: the largest gap between the point and
    e (cos theta, sin theta), along a point that goes round the origin `turns` times."""
    omega = 3.0
    steps = steps * turns
    h = turns * 2 * math.pi / omega / steps

    def field(s: tuple[float, ...]) -> tuple[float, ...]:
        x, z, p, q, th = s
        d = x * x + z * z
        return (p, q, -(omega**2) * x + 0.3 * math.sin(th), -(omega**2) * z, (x * q - z * p) / d)

    state: tuple[float, ...] = (2.0, 0.5, 0.0, 2.0 * omega, math.atan2(0.5, 2.0))
    worst = 0.0
    for _ in range(steps):
        k1 = field(state)
        k2 = field(tuple(a + h / 2 * b for a, b in zip(state, k1, strict=True)))
        k3 = field(tuple(a + h / 2 * b for a, b in zip(state, k2, strict=True)))
        k4 = field(tuple(a + h * b for a, b in zip(state, k3, strict=True)))
        state = tuple(
            a + h / 6 * (b + 2 * c2 + 2 * d + e)
            for a, b, c2, d, e in zip(state, k1, k2, k3, k4, strict=True)
        )
        x, z, _, _, th = state
        e = math.hypot(x, z)
        worst = max(worst, abs(x - e * math.cos(th)), abs(z - e * math.sin(th)))
    assert abs(state[4]) > 2 * math.pi, "the angle did not go round, so it did not lift"
    return worst


def test_a_float_run_agrees_that_the_lifted_angle_goes_round_with_the_point() -> None:
    assert _follow(turns=1, steps=4000) < 1e-6


def test_the_program_in_the_specification_passes() -> None:
    import re
    from pathlib import Path

    text = (Path(__file__).parent.parent / "docs/specs/angle-lift.md").read_text(encoding="utf-8")
    [source] = re.findall(r"^```python totum\n(.*?)^```", text, re.M | re.S)
    result = check(source, "angle_lift_spec.totum.py")
    assert result.ok, result.problems
