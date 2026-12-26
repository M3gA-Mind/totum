"""Questions about a motion with an event, and how long such a motion goes on (ADR 144).

What is asked may be a `goes` with an event (ADR 143). The side yes says the same, event and all.
The side no is a point, F, a `goes` with the event about the motion from it, and H, a `lasts_for`
with the event, which counts the events by an unknown that each makes one more, so that they do
not pile up before its time. A `lasts_for` with an event carries it, so no reader that follows the
motion without it takes one. Each way in which the second checker could be made to accept more is
tried on a file that the prover wrote and that was then changed, and has to be refused.
"""

import copy
import json
from collections.abc import Callable
from textwrap import dedent
from typing import Any

import pytest
from test_methods_that_follow import DECAY, FOLLOWS, method_of
from test_methods_that_follow import ran as ran_a_method
from test_methods_that_follow import written as method_written
from test_numbers_a_motion_defines import BALL
from test_numbers_a_motion_defines import written as definition_written

from totum import certificates
from totum.certificates import driver
from totum.certificates.statement_reader import _read_statement
from totum.certificates.statements import Jump
from totum.certificates.stretches import _check_lasts_for
from totum.checking.checker import check
from totum.motions.joins import _Told
from totum.prover.motions import stretch
from totum.prover.witness.book import Book

pytestmark = pytest.mark.xdist_group("questions_with_events")

Data = dict[str, Any]

TICK = """
x, k, c, K, h = unknown("x"), unknown("k"), unknown("c"), unknown("K"), unknown("h")
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0, example=[x == 1, k == 0, c == 1, h == 2])
bounded = ending("the count stays bounded", says(always=[K - k >= 0]), some=[K])
below_one = ending("it stays at most one", says(always=[1 - x >= 0]))
failing = [fails("moment", claim=0)]
unbounded = other_side([bounded], failing, clock=c)


@theorem
def counting():
    return lasts(
        [(x, 1), (k, 0), (c, 1)],
        always=[],
        never_falls=[k >= 0, k + 1 + x - c >= 0],
        events=[tick],
        so=[x <= 1],
        example=[x == 0, k == 0, c == 0],
    )


@theorem
def below():
    return lasts(
        [(x, 1), (k, 0)], always=[], never_falls=[k >= 0], events=[tick], so=[x <= 1],
        example=[x == 0, k == 0],
    )


@theorem
def the_clock_passes_any_mark():
    return hits(c - K**2 - 3, [(c, 1)], rising_by=1, clock=c, deadline=K**2 + 3)


@theorem
def it_keeps_counting():
    return goes(
        [(x, 1), (k, 0), (c, 1)],
        [x == 0, k == 0, c == 0],
        [unbounded],
        events=[tick],
        by=answers(unbounded, [counting, the_clock_passes_any_mark]),
    )


@theorem
def it_goes_on_for_ever():
    with given(h > 0):
        return lasts_for(
            h,
            [(x, 1), (k, 0), (c, 1)],
            clock=c,
            box=[(x, 0, 1), (k, 0, h)],
            at_end=[c >= h],
            never_falls=[x >= 0, k >= 0, x + k - c >= 0, c - x - k >= 0, c >= 0],
            events=[tick],
        )


@theorem
def is_the_count_bounded():
    return whether(
        lambda by: goes([(x, 1), (k, 0)], [x == 0, k == 0], [bounded], events=[tick], by=by),
        no=fails_at(
            [(x, 0), (k, 0)],
            clock=c,
            fails=failing,
            shown_by=it_keeps_counting,
            lasting=it_goes_on_for_ever,
        ),
    )


@theorem
def it_stays_below():
    return goes([(x, 1), (k, 0)], [x == 0, k == 0], [below_one], events=[tick],
                by=answers(below_one, [below]))


@theorem
def is_it_at_most_one():
    return whether(
        lambda by: goes([(x, 1), (k, 0)], [x == 0, k == 0], [below_one], events=[tick], by=by),
        yes=it_stays_below,
    )
"""


def ran(program: str) -> Any:
    return check("from totum import *\n" + dedent(program), "questions_with_events.totum.py")


def problem(program: str) -> str:
    result = ran(program)
    assert result.problems, "it was accepted"
    message: str = result.problems[0].message
    return message


def written(program: str) -> Data:
    result = ran(program)
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    found: Data = json.loads(json.dumps(book.data()))
    return found


def said(data: Data) -> dict[str, list[str]]:
    checked = certificates.check(data)
    assert not checked.problems, checked.problems
    found = {name: lines for name, [lines] in checked.theorems}
    found |= {name: lines for name, [lines], _ in checked.resting}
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


@pytest.fixture(scope="module")
def tick() -> Data:
    return written(TICK)


# --- What is printed. ---


def test_a_count_that_never_stops_answers_the_question_no(tick: Data) -> None:
    lines = said(tick)["is_the_count_bounded"]
    assert lines[3:6] == [
        "at the first moment after the start at which x - 1 >= 0, and at the first after each"
        " event, an event happens, and at no other: x becomes 0, k becomes k + 1",
        "at the moment of an event, the values are what the event makes",
        "if events pile up at a moment, or an event is followed at once by another, the motion ends"
        " at that moment, and nothing is said of it from that moment on",
    ]
    assert lines[-1] == (
        "answer: no, as the motion from the point x = 0, k = 0 meets all that is given and"
        " assumed, and goes none of these ways"
    )


def test_how_long_a_motion_with_an_event_goes_on_says_that_its_events_do_not_pile_up(
    tick: Data,
) -> None:
    lines = said(tick)["it_goes_on_for_ever"]
    assert (
        "events pile up at no moment before c is h: k becomes k + 1 at each event, and is not"
        " above a number until then"
    ) in lines
    assert (
        lines[-1] == "so, the motion goes on at least until c is h, and at that moment: c - h >= 0"
    )


def test_a_side_yes_says_the_same_event(tick: Data) -> None:
    assert said(tick)["is_it_at_most_one"][-1] == "answer: yes, all of it is so"


def test_a_lasts_for_with_an_event_carries_it(tick: Data) -> None:
    """So that every reader of a `lasts_for` sees that it follows a motion with jumps (M-2)."""
    statement = _read_statement(tick["statements"][number_of(tick, "it_goes_on_for_ever")])
    assert statement.must is not None and len(statement.events) == 1


# --- What the second checker refuses. ---


def _asked(statement: Data) -> Data:
    found: Data = statement["asked"]
    return found


def test_a_side_yes_with_another_event_is_refused(tick: Data) -> None:
    def other(statement: Data) -> None:
        _asked(statement)["events"][0]["first"] = [["-2", []], ["1", [[0, 1]]]]

    assert changed(tick, "is_it_at_most_one", other) == (
        "a side yes says another thing: it has another event"
    )


def test_a_motion_from_the_point_with_another_event_is_refused(tick: Data) -> None:
    def other(statement: Data) -> None:
        _asked(statement)["events"][0]["first"] = [["-2", []], ["1", [[0, 1]]]]

    assert changed(tick, "is_the_count_bounded", other) == (
        "the motion from the point is another one: it has another event"
    )


def test_how_long_it_goes_on_is_told_of_the_motion_with_the_event(tick: Data) -> None:
    """With F checked against the event, H is checked too: here H loses its event."""
    data = copy.deepcopy(tick)
    lasting = data["statements"][number_of(data, "it_goes_on_for_ever")]
    del lasting["events"]
    problems = certificates.check(data).problems
    assert problems, "it was accepted"


def test_a_lasts_for_with_an_event_needs_a_counter(monkeypatch: pytest.MonkeyPatch) -> None:
    program = """
x, c, h = unknown("x"), unknown("c"), unknown("h")
tick = event([(x, 0)], first=x - 1 >= 0, example=[x == 1, c == 1, h == 2])


@theorem
def it_goes_on():
    with given(h > 0):
        return lasts_for(
            h, [(x, 1), (c, 1)], clock=c, box=[(x, 0, h + 1)], at_end=[c >= h],
            never_falls=[x >= 0, c >= 0, c + 1 - x >= 0], events=[tick],
        )
"""
    assert problem(program) == (
        "a lasts_for with an event counts its events: give an unknown the rate 0, and make it one "
        "more at each event, as in (n, n + 1), so that the box bounds how many come"
    )
    with monkeypatch.context() as patched:
        patched.setattr(stretch, "_ask_a_counter", lambda *args: None)
        data = written(program)
    assert why(data) == (
        "a lasts_for with an event counts its events: an unknown with the rate 0 that each case of "
        "the event makes one more, as in (n, n + 1), so that the box bounds how many come"
    )


def test_a_point_on_the_level_is_refused() -> None:
    """From x = 1 the level is not below zero, which F and H take for true at the start: the
    motion from it is not one that the question speaks of, so it cannot answer no."""
    program = TICK.replace(
        "[x == 0, k == 0, c == 0],\n        [unbounded]",
        "[x == 1, k == 0, c == 0],\n        [unbounded]",
    )
    program = program.replace("[x == 0, k == 0], [bounded]", "[x == 1, k == 0], [bounded]")
    program = program.replace(
        "[(x, 0), (k, 0)],\n            clock=c,", "[(x, 1), (k, 0)],\n            clock=c,"
    )
    assert problem(program).endswith("the point is not among the starts of how long it goes on")


# --- Readers that follow a motion without its events refuse a `lasts_for` with one. ---


def _mark_lasts_for_with_an_event(monkeypatch: pytest.MonkeyPatch) -> None:
    """Each `lasts_for` that is checked is then marked as one with an event, as a `lasts_for`
    with an event is once read (`test_a_lasts_for_with_an_event_carries_it`)."""
    kept = _check_lasts_for

    def marked(s: Any, data: Any, before: Any) -> None:
        kept(s, data, before)
        [atom, *_] = sorted(s.rates)
        s.events = [Jump(({atom: {}},))]
        s.must = {((atom, 1),): 1}

    monkeypatch.setattr(driver, "_check_lasts_for", marked)


def test_a_method_does_not_arrive_by_a_lasts_for_with_an_event(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    data, _, _ = method_of(method_written(ran_a_method(DECAY + FOLLOWS)))
    _mark_lasts_for_with_an_event(monkeypatch)
    problems = certificates.check(data).problems
    assert any(one.endswith("a method arrives by a lasts_for without events") for one in problems)


def test_a_definition_does_not_cite_a_lasts_for_with_an_event(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    data = definition_written(BALL)
    _mark_lasts_for_with_an_event(monkeypatch)
    problems = certificates.check(data).problems
    assert any(
        one.endswith("`goes` cites a lasts_for of a motion without events") for one in problems
    )


def test_a_part_of_a_way_knows_the_event() -> None:
    assert "event" in _Told.__dataclass_fields__
