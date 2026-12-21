"""First hits: that something below zero comes to zero, and by when. Above all, what must not."""

import json
import random
from collections.abc import Callable, Iterator
from textwrap import dedent
from typing import Any

import pytest

from totum import ChemError, certificates, given, hits, sqrt, unknown
from totum.checking.checker import check
from totum.checking.evidence import gather
from totum.prover import nothing_given
from totum.prover.witness.book import Book

g, a, t, x = unknown("g"), unknown("a"), unknown("t"), unknown("x")
c, T = unknown("c", above=0), unknown("T")
MOTION = [(g, a), (t, 1)]


@pytest.fixture(autouse=True)
def _inside_a_claim(request: pytest.FixtureRequest) -> Iterator[None]:
    with gather("a test", request.function.__code__), nothing_given():
        yield


# --- What it shows. ---


def test_what_rises_at_a_fixed_rate_hits_zero() -> None:
    assert hits(g, MOTION, rising_by=c, throughout=[a >= c])


def test_it_can_say_when() -> None:
    assert hits(g, MOTION, rising_by=c, clock=t, deadline=T, throughout=[a >= c])


def test_a_level_may_be_a_formula_of_the_motion() -> None:
    far = unknown("far")
    assert hits(x - far, [(x, 3 + a * a)], rising_by=3, throughout=[])


# --- What is refused. ---


def test_a_rise_that_may_be_slower_is_refused() -> None:
    with pytest.raises(ChemError, match="may rise more slowly"):
        hits(g, MOTION, rising_by=c, throughout=[a >= c / 2])


def test_a_rise_that_may_be_zero_is_refused() -> None:
    """g' = a with a > 0 only, and a falling to 0: g = -1 / (1 + t) rises for ever."""
    with pytest.raises(ChemError, match="above zero"):
        hits(g, MOTION, rising_by=0, throughout=[])
    with pytest.raises(ChemError, match="above zero"):
        hits(g, MOTION, rising_by=unknown("k"), throughout=[a > 0])
    with pytest.raises(ChemError, match="may rise more slowly"):
        hits(g, [(g, a), (a, -a)], rising_by=c, throughout=[a > 0])


def test_a_rise_that_changes_is_refused() -> None:
    with pytest.raises(ChemError, match="changes with time"):
        hits(g, [(g, a), (a, 1)], rising_by=a, throughout=[a >= 1])


def test_what_has_no_value_where_it_hits_is_refused() -> None:
    """-1 / y was written down for y > 0, and has no value at y = 0, so it need not come to zero."""
    y = unknown("y")
    with given(y > 0):
        part = -1 / y
    with pytest.raises(ChemError, match="no value"):
        hits(part, [(y, -1)], rising_by=c, throughout=[])


def test_a_root_that_has_no_value_below_zero_is_refused() -> None:
    y = unknown("y")
    with given(y >= 0):
        root = -sqrt(y)
    with pytest.raises(ChemError, match="no value"):
        hits(root, [(y, 1)], rising_by=c, throughout=[])


def test_a_clock_has_to_have_the_rate_1() -> None:
    with pytest.raises(ChemError, match="exactly 1"):
        hits(g, [(g, a), (t, 2)], rising_by=c, clock=t, deadline=T, throughout=[a >= c])
    with pytest.raises(ChemError, match="exactly 1"):
        hits(g, [(g, a)], rising_by=c, clock=t, deadline=T, throughout=[a >= c])
    with pytest.raises(ChemError, match="exactly 1"):
        hits(g, [(g, a), (t, a)], rising_by=c, clock=t, deadline=T, throughout=[a >= c])


def test_a_deadline_that_moves_is_refused() -> None:
    with pytest.raises(ChemError, match="has to be fixed"):
        hits(g, [(g, a), (t, 1), (T, 1)], rising_by=c, clock=t, deadline=T, throughout=[a >= c])


def test_a_clock_and_a_deadline_go_together() -> None:
    with pytest.raises(ChemError, match="go together"):
        hits(g, MOTION, rising_by=c, clock=t, throughout=[a >= c])
    with pytest.raises(ChemError, match="go together"):
        hits(g, MOTION, rising_by=c, deadline=T, throughout=[a >= c])


def test_a_clock_is_one_unknown() -> None:
    with pytest.raises(ChemError, match="one unknown"):
        hits(g, MOTION, rising_by=c, clock=t + 1, deadline=T, throughout=[a >= c])


def test_an_assumption_that_cannot_be_true_with_a_level_below_zero_is_refused() -> None:
    with pytest.raises(ChemError, match="no state was found"):
        hits(g, MOTION, rising_by=c, throughout=[a >= c, g >= 1])


def test_the_units_have_to_fit() -> None:
    d, s = unknown("d", "m"), unknown("s", "m/s")
    time, wait = unknown("tt", "s"), unknown("T2", "s")
    slow = unknown("k", "m/s", above=0)
    assert hits(
        d, [(d, s), (time, 1)], rising_by=slow, clock=time, deadline=wait, throughout=[s >= slow]
    )
    with pytest.raises(ChemError, match="wrong unit"):
        hits(d, [(d, s), (time, 1)], rising_by=unknown("k2", "m", above=0), throughout=[])
    with pytest.raises(ChemError, match="unit of the clock"):
        hits(d, [(d, s), (time, 1)], rising_by=slow, clock=time, deadline=unknown("m1", "m"))


# --- What is joined to it. ---

PROGRAM = """
from totum import *
g, a, t = unknown("g"), unknown("a"), unknown("t")
c, T = unknown("c", above=0), unknown("T")
motion = [(g, a), (t, 1)]


@theorem
def it_hits_in_time():
    return hits(g, motion, rising_by=c, clock=t, deadline=T, throughout=[a >= c])


@theorem
def whole():
    return joined(
        [it_hits_in_time],
        motion,
        once=[g == 0, t <= T],
        start=[g < 0, g + c * (T - t) >= 0],
        throughout=[a >= c],
    )
"""


def test_a_hit_is_joined_to_what_follows_from_it() -> None:
    assert check(dedent(PROGRAM)).problems == []


@pytest.mark.parametrize(
    ("old", "new", "message"),
    [
        ("once=[g == 0, t <= T]", "once=[g == 0, t <= T - 1]", "T >= 0"),
        ("g + c * (T - t) >= 0]", "g + c * (T - t) >= -1]", "has to be true when that begins"),
        ("start=[g < 0, ", "start=[g < 1, ", "has to be true when that begins"),
        ("once=[g == 0, t <= T]", "once=[g > 0, t <= T]", "to be shown"),
    ],
)
def test_a_join_that_asks_for_more_than_was_shown_is_refused(
    old: str, new: str, message: str
) -> None:
    problems = check(dedent(PROGRAM).replace(old, new)).problems
    assert problems
    assert message in problems[0].message


# --- The second checker. ---


def written(program: str = PROGRAM, theorem: str = "it_hits_in_time") -> dict[str, Any]:
    result = check(dedent(program), "hits.totum.py")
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


def the_hit(data: dict[str, Any]) -> dict[str, Any]:
    [one] = [each for each in data["statements"] if each["rule"] == "hits"]
    found: dict[str, Any] = one
    return found


def test_the_checker_says_what_was_shown() -> None:
    [(_, [lines])] = certificates.check(written()).theorems
    assert lines == [
        "g changes at the rate a",
        "t changes at the rate 1",
        "c, T never change",
        "given: c > 0",
        "at every moment: a - c >= 0",
        "at first: -g > 0 and g - t * c + c * T >= 0",
        "so, at the start or later, unless the motion ends first: g == 0 and -t + T >= 0",
    ]
    assert not certificates.check(written(theorem="whole")).problems


def drop_the_deadline(one: dict[str, Any]) -> None:
    del one["start"][1]


def weaken_the_deadline(one: dict[str, Any]) -> None:
    one["start"][1][1].append(["-1", []])


def drop_the_equality(one: dict[str, Any]) -> None:
    del one["goal"][0]


def a_later_deadline(one: dict[str, Any]) -> None:
    one["goal"][1][1].append(["1", []])


def start_not_below_zero(one: dict[str, Any]) -> None:
    del one["start"][0]


def a_clock_that_runs_fast(one: dict[str, Any]) -> None:
    [rate] = [r for n, r in one["rates"] if n == 2]  # Atom 2 is t.
    rate[0][0] = "2"


def a_clock_that_stops(one: dict[str, Any]) -> None:
    one["rates"] = [pair for pair in one["rates"] if pair[0] != 2]


def a_rise_that_moves(one: dict[str, Any]) -> None:
    one["fixed"].remove(3)


def a_deadline_that_moves(one: dict[str, Any]) -> None:
    one["fixed"].remove(4)


def forget_the_proof_of_a_value(one: dict[str, Any]) -> None:
    del one["proofs"][2]


def forget_the_rise(one: dict[str, Any]) -> None:
    one["proofs"][0], one["proofs"][1] = one["proofs"][1], one["proofs"][0]


def forget_the_bound(one: dict[str, Any]) -> None:
    one["atoms"] = [{"name": atom["name"]} for atom in one["atoms"]]


def a_hit_that_is_a_clock_less_one(one: dict[str, Any]) -> None:
    one["clocked"] = None


def a_clock_that_is_not_one_unknown(one: dict[str, Any]) -> None:
    one["clocked"][0] = [["1", [[0, 1]]], ["1", []]]


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (drop_the_deadline, "says something else than it shows"),
        (weaken_the_deadline, "says something else than it shows"),
        (drop_the_equality, "says something else than it shows"),
        (a_later_deadline, "says something else than it shows"),
        (start_not_below_zero, "says something else than it shows"),
        (a_clock_that_runs_fast, "a clock has the rate 1"),
        (a_clock_that_stops, "a clock has a rate"),
        (a_rise_that_moves, "has no rate, and is not said to be fixed"),
        (a_deadline_that_moves, "has no rate, and is not said to be fixed"),
        (forget_the_proof_of_a_value, "three things have to be shown"),
        (forget_the_rise, "a proof shows something else"),
        (forget_the_bound, "no bound"),
        (a_hit_that_is_a_clock_less_one, "says something else than it shows"),
        (a_clock_that_is_not_one_unknown, "a clock is one unknown"),
    ],
)
def test_refuses_another_hit_with_the_same_proofs(
    change: Callable[[dict[str, Any]], None], message: str
) -> None:
    data = written()
    assert not certificates.check(data).problems
    change(the_hit(data))
    assert message in why(data)


def test_refuses_a_value_that_leans_on_the_level_being_below_zero() -> None:
    """The last proof may not take `-g > 0`: it has to hold where `g` first is not below zero."""
    data = written()
    one = the_hit(data)
    minus_g, g_squared = [["-1", [[0, 1]]]], [["1", [[0, 2]]]]
    # g * g >= 0, from (-g) * (-g) with -g > 0. The same proof is fine as the proof of the rise.
    lean = [["given", ">", minus_g, False], ["sum", ">=", g_squared, [["1", [0, 0], []]]]]
    one["proofs"][2] = lean
    assert "assumes what it may not" in why(data)
    free = [["sum", ">=", g_squared, [["1", [], [[["1", [[0, 1]]]]]]]]]
    one["proofs"][2] = free
    assert not certificates.check(data).problems


def test_refuses_a_hit_in_the_file_of_another_rule() -> None:
    data = written()
    one = the_hit(data)
    one["rule"] = "lasts"
    assert certificates.check(data).problems


def test_a_hit_cannot_have_something_that_is_true_from_then_on() -> None:
    data = written()
    one = the_hit(data)
    one["always"] = one["goal"]
    assert "from then on" in why(data)


def test_a_hit_cannot_be_said_to_hold_at_once() -> None:
    data = written()
    the_hit(data)["at_once"] = True
    assert "only what is joined can be so at once" in why(data)


# --- Motions followed in small steps: what was shown, tried. These are guesses, not proofs. ---


def test_motions_that_meet_the_conditions_hit_zero_by_the_deadline() -> None:
    """Euler steps, with a rate that is at least c, and a start that meets the deadline."""
    rng = random.Random(41)
    for _ in range(300):
        rate = rng.uniform(0.2, 3)
        level = -rng.uniform(0.1, 5)
        clock = rng.uniform(-1, 1)
        slack = rng.uniform(0, 1)
        deadline = clock + (-level / rate) + slack
        step, hit = 1e-3, None
        for _ in range(int((deadline - clock) / step) + 2000):
            push = rate + rng.uniform(0, 2) * abs(__import__("math").sin(clock * 7))
            level, clock = level + push * step, clock + step
            if level >= 0:
                hit = clock
                break
        assert hit is not None
        assert hit <= deadline + 2e-3


def test_a_first_hit_lists_where_it_starts_in_its_evidence() -> None:
    """A theorem on its own rests on the level below zero at the start, and on the deadline."""
    this = test_a_first_hit_lists_where_it_starts_in_its_evidence
    with gather("alone", this.__code__) as evidence:
        assert hits(g, MOTION, rising_by=c, throughout=[a >= c])
    assert "at the start: '- g > 0'" in evidence.assumed
    with gather("clocked", this.__code__) as evidence:
        assert hits(g, MOTION, rising_by=c, clock=t, deadline=T, throughout=[a >= c])
    assert "at the start: '- g > 0'" in evidence.assumed
    assert any(line.startswith("at the start: '") and "T" in line for line in evidence.assumed)
