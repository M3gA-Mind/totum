"""Each check of the second checker about events that choose, events in `goes` and questions
with events, held by a file of its own (the W5-Q2 code review, MA-1).

Each file is one that the prover wrote, with one of the prover's own refusals taken away where it
would not write it, and then, where it says so, changed by hand in only what the check reads. Each
test asserts the check's own message, so that taking the check out of the second checker makes the
test fail (the review's mutations A2, A4, B4, B5, B6, B8, B10, B11, B12, B13, B15, C3, C4, C7).
"""

import copy
import json
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from textwrap import dedent
from typing import Any

import pytest
from test_goes_with_events import (
    ANOTHER_STEP,
    SIDES_WITHOUT_THE_EVENT,
    STEPS_WHAT_DOES_NOT_JUMP,
    TICK,
)

from totum import certificates
from totum.certificates import rules_methods
from totum.certificates.rules_joined import _check_joined
from totum.checking.checker import check
from totum.motions import goes, joins
from totum.prover.motions import stretch
from totum.prover.witness.book import Book

pytestmark = pytest.mark.xdist_group("events_forged")

Data = dict[str, Any]


def ran(program: str) -> Any:
    return check("from totum import *\n" + dedent(program), "events_forged.totum.py")


def written(program: str) -> Data:
    result = ran(program)
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    found: Data = json.loads(json.dumps(book.data()))
    return found


def why(data: Data) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0].split(": ", 1)[1]


def number_of(data: Data, name: str) -> int:
    [theorem] = [one for one in data["theorems"] if one["name"] == name]
    [number] = theorem["shows"]
    found: int = number
    return found


def changed(data: Data, name: str, change: Callable[[Data], None]) -> str:
    data = copy.deepcopy(data)
    change(data["statements"][number_of(data, name)])
    return why(data)


def atom_named(statement: Data, name: str) -> int:
    [found] = [n for n, one in enumerate(statement["atoms"]) if one.get("name") == name]
    return found


@contextmanager
def prover_lets(module: Any, name: str) -> Iterator[None]:
    """The prover with one of its refusals taken away, so that it writes a file that the second
    checker has to refuse by itself."""
    kept = getattr(module, name)
    setattr(module, name, lambda *args, **kwargs: None)
    try:
        yield
    finally:
        setattr(module, name, kept)


# --- Links of a way of a `goes` with an event (ADR 143). ---


def test_b5_a_link_that_does_not_step_what_jumps_as_here_is_refused() -> None:
    """The link's event has the level here, and steps x alone: k is carried, and does not jump
    there. Without the check of each case's steps, "k never rises" would be checked."""
    with prover_lets(joins, "_ask_event_link"):
        data = written(ANOTHER_STEP)
    assert why(data) == "a link has another event than this one"


def test_b6_a_link_that_steps_what_does_not_jump_here_is_refused() -> None:
    with prover_lets(joins, "_ask_event_link"):
        data = written(STEPS_WHAT_DOES_NOT_JUMP)
    assert why(data) == "a link has an event that steps what does not jump here"


PICK_GOES = """
x, s, k, c, p = unknown("x"), unknown("s"), unknown("k"), unknown("c"), unknown("p")
tick = event(
    [(x, 0), (k, k + 1), (s, choose([(p >= 0, 1)], otherwise=0))],
    first=x - 1 >= 0,
    example=[x == 1, s == 1, k == 0, c == 1, p == 1],
)
rates = [(x, 1), (s, 0), (k, 0), (c, 1)]


@theorem
def the_side_follows_the_sign():
    return lasts(
        rates,
        always=[k + 1 > 0],
        never_falls=[k >= 0, k + 1 + x - c >= 0, p * (2 * s - 1) >= 0],
        events=[tick],
        example=[x == 0, s == 1, k == 0, c == 0, p == 1],
    )


follows_sign = ending("the side follows the sign", says(always=[p * (2 * s - 1) >= 0]))


@theorem
def it_follows_the_sign():
    with given(p >= 0):
        return goes(rates, [x == 0, s == 1, k == 0, c == 0], [follows_sign], events=[tick],
                    by=answers(follows_sign, [the_side_follows_the_sign]))
"""


def test_b4_a_link_with_other_guards_is_refused() -> None:
    """Only the guard of the event here is changed: p > 0 where the link has p >= 0."""

    def other_guard(statement: Data) -> None:
        statement["events"][0]["choose"]["guards"][0][0] = ">"

    assert changed(written(PICK_GOES), "it_follows_the_sign", other_guard) == (
        "a link has another event than this one"
    )


def test_b13_sides_of_a_split_without_the_event_are_refused(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The sides are motions with no event, where k does never rise."""
    with monkeypatch.context() as patched:
        patched.setattr(goes, "_same_events", lambda one, other: True)
        data = written(SIDES_WITHOUT_THE_EVENT)
    assert why(data) == "a side is about another motion"


@pytest.fixture(scope="module")
def tick() -> Data:
    return written(TICK)


def test_b10_a_way_whose_when_names_what_jumps_is_refused(tick: Data) -> None:
    def when_of_k(statement: Data) -> None:
        k = atom_named(statement, "k")
        part = statement["ways"][0]["says"][0]
        part["so"] = [[">=", [["2", []], ["1", [[k, 1]]]]]]
        part["when"] = [[">=", [["1", [[k, 1]]]]]]

    assert changed(tick, "it_keeps_up", when_of_k) == (
        "with an event, the `when` of a way names nothing that the event steps"
    )


def test_b15_an_assumption_that_waits_is_refused(tick: Data) -> None:
    def waits(statement: Data) -> None:
        c = atom_named(statement, "c")
        statement["assuming"] = [
            {"some": [], "says": [{"each": [], "goal": [[">=", [["1", [[c, 1]]]]]], "always": []}]}
        ]

    assert changed(tick, "it_keeps_up", waits) == (
        "with an event, an assumption says only what is so at every moment, so far"
    )


def test_b12_a_goes_with_an_event_is_not_split_by_a_whole_life(tick: Data) -> None:
    def split(statement: Data) -> None:
        k = atom_named(statement, "k")
        statement["by"] = {
            "either": [">=", [["1", [[k, 1]]]]],
            "form": "always",
            "number": None,
            "clock": None,
            "after": None,
            "value": [],
            "sides": [0, 0],
        }

    assert changed(tick, "it_keeps_up", split) == (
        "a motion with an event is not split by the whole life of a claim, so far"
    )


ROOTED = """
x, k = unknown("x"), unknown("k")
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0)


@theorem
def asked():
    with stated("asked"):
        return goes([(x, 1), (k, 0)], [x == 0, k == 0],
                    [ending("rooted", says(always=[sqrt(x**2 + 1) - 1 >= 0]))], events=[tick])
"""


def test_b11_a_level_with_no_value_whatever_is_true_is_refused() -> None:
    """The level is made a root of x^2 + 1, which a stated `goes` has no proof of a value for."""
    data = written(ROOTED)
    statement = data["statements"][number_of(data, "asked")]
    [root] = [n for n, one in enumerate(statement["atoms"]) if "root" in one]
    statement["events"][0]["first"] = [["1", [[root, 1]]], ["-2", []]]
    assert why(data) == (
        "in `goes`, the level of an event, its change and each guard have a value whatever is "
        "true, as a polynomial of unknowns does, so far"
    )


def test_b8_the_joined_of_a_way_with_an_event_is_not_sure(
    tick: Data, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The way waits for a moment by a link that is sure, so without the event the joined would
    be marked sure; with it, events may pile up first (m-3)."""
    seen = []
    kept = _check_joined

    def kept_and_seen(one: Any, proof: Any, before: Any) -> None:
        kept(one, proof, before)
        seen.append(one)

    monkeypatch.setattr(rules_methods, "_check_joined", kept_and_seen)
    data = copy.deepcopy(tick)
    data["statements"] = data["statements"][: number_of(data, "it_passes_every_number") + 1]
    data["theorems"] = [one for one in data["theorems"] if one["name"] != "it_keeps_up"]
    assert not certificates.check(data).problems
    [joined] = [one for one in seen if one.goal]
    assert joined.events and joined.sure is False


# --- A step that chooses (ADR 142). ---

PICK_ROOT = """
x, s, k, c, p = unknown("x"), unknown("s"), unknown("k"), unknown("c"), unknown("p")
tick = event(
    [(x, 0), (k, k + 1), (s, choose([(p >= 0, 1)], otherwise=0))],
    first=x - 1 >= 0,
    example=[x == 1, s == 1, k == 0, c == 1, p == 1],
)


@theorem
def the_side_follows_the_sign():
    return lasts(
        [(x, 1), (s, 0), (k, 0), (c, 1)],
        always=[k + 1 > 0],
        never_falls=[k >= 0, k + 1 + x - c >= 0, p * (2 * s - 1) >= 0, sqrt(p**2 + 1) - 1 >= 0],
        events=[tick],
        example=[x == 0, s == 1, k == 0, c == 0, p == 1],
    )
"""


def test_a2_a_guard_with_no_value_whatever_is_true_is_refused() -> None:
    """The guard is made the root of p^2 + 1 less 1, which has no value whatever is true as the
    checker reads it: then the last case's fact need not be so."""
    data = written(PICK_ROOT)
    statement = data["statements"][number_of(data, "the_side_follows_the_sign")]
    [root] = [n for n, one in enumerate(statement["atoms"]) if "root" in one]
    statement["events"][0]["choose"]["guards"][0] = [">=", [["1", [[root, 1]]], ["-1", []]]]
    assert why(data) == (
        "a guard of an event is a polynomial of what has a value whatever is true, so far"
    )


PUSHED_CHOICE = """
x, t, s, y, eps = unknown("x"), unknown("t"), unknown("s"), unknown("y"), unknown("eps")
F = field("F", "1", of=[y], order=1)
again = event([(t, 0), (s, choose([(eps - 1 >= 0, 1)], otherwise=0))], first=t - 1 >= 0)


@theorem
def pushed():
    with given(eps > 0):
        with everywhere([F(y)**2 <= eps**2], at=[y], example=[(F, 0)]):
            return lasts(
                [(x, -x + F(x)), (t, 1), (s, 0)],
                always=[4 * eps**2 - x**2 > 0],
                never_falls=[t >= 0, s >= 0, 1 - s >= 0],
                events=[again],
            )
"""


def test_a4_a_point_of_a_premise_in_a_chosen_step_is_refused() -> None:
    data = written(PUSHED_CHOICE)
    statement = data["statements"][number_of(data, "pushed")]
    y = atom_named(statement, "y")
    statement["events"][0]["choose"]["steps"][0][1][0] = [["1", [[y, 1]]]]
    assert why(data) == "a point of a premise is in no other part of the statement"


def test_a4_a_point_of_a_premise_in_a_guard_is_refused() -> None:
    data = written(PUSHED_CHOICE)
    statement = data["statements"][number_of(data, "pushed")]
    y = atom_named(statement, "y")
    statement["events"][0]["choose"]["guards"][0] = [">=", [["1", [[y, 1]]]]]
    assert why(data) == "a point of a premise is in no other part of the statement"


# --- Questions with events (ADR 144). ---

QUESTION = """
x, k, c, K, h = unknown("x"), unknown("k"), unknown("c"), unknown("K"), unknown("h")
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0, example=[x == 1, k == 0, c == 1, h == 2])
twice = event([(x, 0), (k, k + 1)], first=2 * x - 2 >= 0, example=[x == 1, k == 0, c == 1, h == 2])
bounded = ending("the count stays bounded", says(always=[K - k >= 0]), some=[K])
failing = [fails("moment", claim=0)]
unbounded = other_side([bounded], failing, clock=c)


@theorem
def counting():
    return lasts(
        [(x, 1), (k, 0), (c, 1)], always=[], never_falls=[k >= 0, k + 1 + x - c >= 0],
        events=[tick], so=[x <= 1], example=[x == 0, k == 0, c == 0],
    )


@theorem
def the_clock_passes_any_mark():
    return hits(c - K**2 - 3, [(c, 1)], rising_by=1, clock=c, deadline=K**2 + 3)


@theorem
def it_keeps_counting():
    return goes([(x, 1), (k, 0), (c, 1)], [x == 0, k == 0, c == 0], [unbounded], events=[tick],
                by=answers(unbounded, [counting, the_clock_passes_any_mark]))


@theorem
def it_goes_on_for_ever():
    with given(h > 0):
        return lasts_for(
            h, [(x, 1), (k, 0), (c, 1)], clock=c, box=[(x, 0, 1), (k, 0, h)], at_end=[c >= h],
            never_falls=[x >= 0, k >= 0, x + k - c >= 0, c - x - k >= 0, c >= 0], events=[tick],
        )


@theorem
def it_goes_on_for_ever_by_another_level():
    with given(h > 0):
        return lasts_for(
            h, [(x, 1), (k, 0), (c, 1)], clock=c, box=[(x, 0, 1), (k, 0, h)], at_end=[c >= h],
            never_falls=[x >= 0, k >= 0, x + k - c >= 0, c - x - k >= 0, c >= 0], events=[twice],
        )


@theorem
def is_the_count_bounded():
    return whether(
        lambda by: goes([(x, 1), (k, 0)], [x == 0, k == 0], [bounded], events=[tick], by=by),
        no=fails_at([(x, 0), (k, 0)], clock=c, fails=failing, shown_by=it_keeps_counting,
                    lasting=it_goes_on_for_ever),
    )
"""


@pytest.fixture(scope="module")
def question() -> Data:
    return written(QUESTION)


def test_c3_how_long_it_goes_on_is_told_of_the_asked_event(question: Data) -> None:
    """H is one of its own, checked, with the level 2 x - 2 where the asked event has x - 1."""
    data = copy.deepcopy(question)
    asked = data["statements"][number_of(data, "is_the_count_bounded")]
    asked["answer"]["lasting"] = number_of(data, "it_goes_on_for_ever_by_another_level")
    assert why(data) == "how long it goes on is told of a motion with another event"


ON_THE_LEVEL = """
x, k, c, K, h, a = (unknown(n) for n in ("x", "k", "c", "K", "h", "a"))
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0, example=[x == 1, k == 0, c == 1, h == 2])
bounded = ending("the count stays bounded", says(always=[K - k >= 0]), some=[K])
failing = [fails("moment", claim=0)]
unbounded = other_side([bounded], failing, clock=c)


@theorem
def counting():
    return lasts(
        [(x, 1), (k, 0), (c, 1)], always=[], never_falls=[k >= 0, k + 1 + x - c >= 0],
        events=[tick], so=[x <= 1], example=[x == 0, k == 0, c == 0],
    )


@theorem
def the_clock_passes_any_mark():
    return hits(c - K**2 - 3, [(c, 1)], rising_by=1, clock=c, deadline=K**2 + 3)


@theorem
def from_a_half():
    with given(a == 1 / 2):
        return goes([(x, 1), (k, 0), (c, 1)], [x - 1 / 2 == 0, k == 0, c == 0], [unbounded],
                    events=[tick], by=answers(unbounded, [counting, the_clock_passes_any_mark]))


@theorem
def from_one():
    with given(a == 1):
        return goes([(x, 1), (k, 0), (c, 1)], [x - 1 == 0, k == 0, c == 0], [unbounded],
                    events=[tick], by=answers(unbounded, [counting, the_clock_passes_any_mark]))


@theorem
def it_goes_on_for_ever():
    with given(h > 0):
        return lasts_for(
            h, [(x, 1), (k, 0), (c, 1)], clock=c, box=[(x, 0, 1), (k, 0, h + 1)], at_end=[c >= h],
            never_falls=[x >= 0, k >= 0, c - k + 1 - x >= 0, c >= 0], events=[tick],
        )


@theorem
def is_the_count_bounded():
    with given(a >= 0, 1 - a >= 0):
        return whether(
            lambda by: goes([(x, 1), (k, 0)], [x - a == 0, k == 0], [bounded], events=[tick],
                            by=by),
            no=fails_at([(a, 1 / 2), (x, 1 / 2), (k, 0)], clock=c, fails=failing,
                        shown_by=from_a_half, lasting=it_goes_on_for_ever),
        )
"""


def test_c4_a_point_on_the_level_is_refused() -> None:
    """The point x = 1 meets what is given, the start and H's start, but its level is 0, where
    H and F take it below zero. Only the point and F are changed, to x = 1 and its own F."""
    data = written(ON_THE_LEVEL)
    asked = data["statements"][number_of(data, "is_the_count_bounded")]
    asked["answer"]["statement"] = number_of(data, "from_one")
    moved = {atom_named(asked, "a"), atom_named(asked, "x")}
    for pair in asked["answer"]["point"]:
        if pair[0] in moved:
            pair[1] = "1"
    assert why(data) == "the point is not among the starts of how long it goes on"


COUNTED_IN_ONE_CASE = """
x, n, c, h, p = unknown("x"), unknown("n"), unknown("c"), unknown("h"), unknown("p")
tick = event(
    [(x, 0), (n, choose([(p >= 0, n + 1)], otherwise=n))],
    first=x - 1 >= 0,
    example=[x == 1, n == 0, c == 1, h == 2, p == 1],
)


@theorem
def it_goes_on():
    with given(h > 0):
        return lasts_for(
            h, [(x, 1), (n, 0), (c, 1)], clock=c, box=[(x, 0, 1), (n, 0, h)], at_end=[c >= h],
            never_falls=[x >= 0, n >= 0, c - n - x >= 0, c >= 0], events=[tick],
        )
"""


def test_c7_a_counter_stepped_in_one_case_alone_is_no_counter() -> None:
    """Where p < 0 the events are not counted, so the box would not bound how many come."""
    with prover_lets(stretch, "_ask_a_counter"):
        data = written(COUNTED_IN_ONE_CASE)
    assert why(data) == (
        "a lasts_for with an event counts its events: an unknown with the rate 0 that each case of "
        "the event makes one more, as in (n, n + 1), so that the box bounds how many come"
    )


STEPS_ITS_CLOCK = """
x, n, c, h = unknown("x"), unknown("n"), unknown("c"), unknown("h")
tick = event(
    [(x, 0), (n, n + 1), (c, c + 10)], first=x - 1 >= 0, example=[x == 1, n == 0, c == 1, h == 20]
)


@theorem
def it_goes_on():
    with given(h >= 2):
        return lasts_for(
            h, [(x, 1), (n, 0), (c, 1)], clock=c, box=[(x, 0, 1), (n, 0, h)], at_end=[c >= h],
            never_falls=[x >= 0, n >= 0, c - 10 * n >= 0, c - x - 10 * n >= 0], events=[tick],
        )
"""
"""The code review's MI-1: c goes 0, 1, 11, ..., so for h = 5 it is never h."""


def test_a_lasts_for_whose_event_steps_its_clock_is_refused() -> None:
    result = ran(STEPS_ITS_CLOCK)
    assert [one.message for one in result.problems] == [
        "a lasts_for with an event does not step its clock: the clock is the time since the "
        "start, and one that jumps may never get to `until`"
    ]
    with prover_lets(stretch, "_ask_clock_not_stepped"):
        data = written(STEPS_ITS_CLOCK)
    assert why(data) == (
        "a lasts_for with an event does not step its clock: the clock is the time since the start"
    )


def test_a_lasts_for_with_two_events_is_refused_in_words(question: Data) -> None:
    """The code review's MI-2: it was refused by a crash in unpacking the events."""

    def twice(statement: Data) -> None:
        one = dict(statement["events"][0])
        del one["first"]
        statement["events"] = [one, one]

    assert changed(question, "it_goes_on_for_ever", twice) == (
        "a lasts_for has at most one event, and one that has to happen"
    )


ALONGSIDE = """
x, y, k = unknown("x"), unknown("y"), unknown("k")
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0)
rates = [(x, 1), (y, 0), (k, 0)]


@theorem
def counting():
    return lasts([(x, 1), (k, 0)], always=[], never_falls=[k >= 0], events=[tick],
                 example=[x == 0, k == 0])


never_below = ending("the count is never below zero", says(always=[k >= 0]))


@theorem
def it_is_never_below():
    return goes(rates, [x == 0, y == 0, k == 0], [never_below], events=[tick],
                by=answers(never_below, [counting]))
"""


def test_a_link_whose_stepped_unknown_is_put_in_for_a_formula_is_refused() -> None:
    """The code review's MI-4: the count there is put in for k + y here. Its rate is 0, as the
    rate of k there, so only the check that it is one unknown that jumps alone refuses it."""
    data = written(ALONGSIDE)
    statement = data["statements"][number_of(data, "it_is_never_below")]
    k, y = atom_named(statement, "k"), atom_named(statement, "y")
    [link] = statement["by"]["says"][0]["links"]
    place = next(n for n, value in enumerate(link["into"]) if value == [["1", [[k, 1]]]])
    link["into"][place] = [["1", [[k, 1]]], ["1", [[y, 1]]]]
    assert why(data) == (
        "a link puts what jumps here in for one of its unknowns, and not one that jumps alone"
    )


def test_a_link_whose_stepped_unknown_is_put_in_for_a_wave_of_what_jumps_is_refused() -> None:
    """The count there is put in for sin(k) here: one atom, with a value, and of the right rate
    (its change is 0, as k does not move in a flight). It names what jumps, but does not jump
    itself, so the check that it is one unknown that jumps refuses it, in words, and before the
    steps of each case are looked up for it (the code review's B17)."""
    data = written(ALONGSIDE)
    statement = data["statements"][number_of(data, "it_is_never_below")]
    k = atom_named(statement, "k")
    statement["atoms"] += [{"sin": [["1", [[k, 1]]]]}, {"cos": [["1", [[k, 1]]]]}]
    wave = len(statement["atoms"]) - 2
    [link] = statement["by"]["says"][0]["links"]
    place = next(n for n, value in enumerate(link["into"]) if value == [["1", [[k, 1]]]])
    link["into"][place] = [["1", [[wave, 1]]]]
    assert why(data) == (
        "a link puts what jumps here in for one of its unknowns, and not one that jumps alone"
    )
