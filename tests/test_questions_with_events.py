"""Questions about a motion with an event, and how long such a motion goes on (ADR 144).

What is asked may be a `goes` with an event (ADR 143). The side yes says the same, event and all.
The side no is a point, F, a `goes` with the event about the motion from it, and H, a `lasts_for`
with the event, which counts the events by an unknown that each makes one more, so that they do
not pile up before its time. A `lasts_for` with an event carries it, so no reader that follows the
motion without it takes one. Each way in which the second checker could be made to accept more is
tried on a file that the prover wrote and that was then changed, and has to be refused.
"""

import copy
import functools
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
from totum.certificates.statement_reader import _read_statement
from totum.checking.checker import check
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


@functools.cache
def _tick_file() -> str:
    return json.dumps(written(TICK))


def _tick() -> Data:
    """The file of TICK, made once. It is built in each test, and not by a fixture, so that a
    test fails, where it cannot be built, for the claim that it holds (the code review's MA-2)."""
    found: Data = json.loads(_tick_file())
    return found


# --- What is printed. ---


def test_a_count_that_never_stops_answers_the_question_no() -> None:
    tick = _tick()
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


def test_how_long_a_motion_with_an_event_goes_on_says_that_its_events_do_not_pile_up() -> None:
    tick = _tick()
    lines = said(tick)["it_goes_on_for_ever"]
    assert (
        "events pile up at no moment before c is h: k becomes k + 1 at each event, and is not"
        " above a number until then"
    ) in lines
    assert (
        lines[-1] == "so, the motion goes on at least until c is h, and at that moment: c - h >= 0"
    )


def test_a_side_yes_says_the_same_event() -> None:
    tick = _tick()
    assert said(tick)["is_it_at_most_one"][-1] == "answer: yes, all of it is so"


def test_a_lasts_for_with_an_event_carries_it() -> None:
    tick = _tick()
    """So that every reader of a `lasts_for` sees that it follows a motion with jumps (M-2)."""
    statement = _read_statement(tick["statements"][number_of(tick, "it_goes_on_for_ever")])
    assert statement.must is not None and len(statement.events) == 1


# --- What the second checker refuses. ---


def _asked(statement: Data) -> Data:
    found: Data = statement["asked"]
    return found


def test_a_side_yes_with_another_event_is_refused() -> None:
    tick = _tick()

    def other(statement: Data) -> None:
        _asked(statement)["events"][0]["first"] = [["-2", []], ["1", [[0, 1]]]]

    assert changed(tick, "is_it_at_most_one", other) == (
        "a side yes says another thing: it has another event"
    )


def test_a_motion_from_the_point_with_another_event_is_refused() -> None:
    tick = _tick()

    def other(statement: Data) -> None:
        _asked(statement)["events"][0]["first"] = [["-2", []], ["1", [[0, 1]]]]

    assert changed(tick, "is_the_count_bounded", other) == (
        "the motion from the point is another one: it has another event"
    )


def test_how_long_it_goes_on_without_its_event_does_not_show_its_box() -> None:
    """Without the event, nothing keeps x at most 1: the proof of that face takes the level for
    true in a flight, which a `lasts_for` with no event may not. H's event against the asked one
    is `tests/test_events_forged.py::test_c3_how_long_it_goes_on_is_told_of_the_asked_event`."""
    data = _tick()
    lasting = data["statements"][number_of(data, "it_goes_on_for_ever")]
    del lasting["events"]
    assert certificates.check(data).problems[:2] == [
        "it_goes_on_for_ever: a proof assumes what it may not",
        "is_the_count_bounded: the side of the question was refused",
    ]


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


def _with_h_in_place_of(data: Data, name: str) -> Data:
    """A copy of a file in which the `lasts_for` that a theorem shows is H of TICK, a real one with
    an event, checked by itself: what cites it then cites a `lasts_for` with an event."""
    data = copy.deepcopy(data)
    tick = _tick()
    h = tick["statements"][number_of(tick, "it_goes_on_for_ever")]
    data["statements"][number_of(data, name)] = h
    return data


def test_a_method_does_not_arrive_by_a_lasts_for_with_an_event() -> None:
    data, _, _ = method_of(method_written(ran_a_method(DECAY + FOLLOWS)))
    problems = certificates.check(_with_h_in_place_of(data, "it_gets_through_a_while")).problems
    assert "it: a method arrives by a lasts_for without events" in problems


def test_a_definition_does_not_cite_a_lasts_for_with_an_event() -> None:
    data = definition_written(BALL)
    [name] = [
        one["name"]
        for one in data["theorems"]
        for n in one["shows"]
        if data["statements"][n]["rule"] == "lasts_for"
    ][:1]
    problems = certificates.check(_with_h_in_place_of(data, name)).problems
    assert any(
        one.endswith("`goes` cites a lasts_for of a motion without events") for one in problems
    )


def test_a_question_that_needs_for_ever_is_not_answered_by_a_finite_time() -> None:
    """E says that k passes every number, which only a motion that goes on for ever is shown to
    do: H for the time 5 is not enough, though its event and counter are right."""
    program = TICK.replace(
        """    with given(h > 0):
        return lasts_for(
            h,
            [(x, 1), (k, 0), (c, 1)],
            clock=c,
            box=[(x, 0, 1), (k, 0, h)],
            at_end=[c >= h],""",
        """    return lasts_for(
            5,
            [(x, 1), (k, 0), (c, 1)],
            clock=c,
            box=[(x, 0, 1), (k, 0, 5)],
            at_end=[c >= 5],""",
    )
    assert program != TICK
    assert problem(program) == (
        "the other side needs a motion that goes on for ever: show how long it goes on with a "
        "time of its own, given above zero"
    )


# --- What lasts_for takes of its events (review of PR 989). ---

LASTING = """
x, k, c, h = unknown("x"), unknown("k"), unknown("c"), unknown("h")
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0, example=[x == 1, k == 0, c == 1, h == 2])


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
            events=EVENTS,
        )
"""


def test_a_lasts_for_takes_its_events_from_what_gives_them_once() -> None:
    """Its events are gone through to see that none steps the clock, and again as lasts takes
    them: a one-shot iterator gives each pass the same events, as a list does."""
    listed = said(written(LASTING.replace("EVENTS", "[tick]")))["it_goes_on_for_ever"]
    once = said(written(LASTING.replace("EVENTS", "iter([tick])")))["it_goes_on_for_ever"]
    assert once == listed


ONLY_IF = """
n, c, h = unknown("n"), unknown("c"), unknown("h")
bump = event([(n, n + 1)], when=[n <= 0])


@theorem
def it_goes_on():
    with given(h > 0):
        return lasts_for(
            h,
            [(n, 0), (c, 1)],
            clock=c,
            box=[(n, 0, 1)],
            at_end=[c >= h],
            never_falls=[n >= 0, 1 - n >= 0, c >= 0],
            events=[bump],
        )
"""


def test_a_lasts_for_takes_only_an_event_that_has_to_happen() -> None:
    """One that may happen keeps 0 <= n <= 1 by its `when`, but counts nothing that bounds how
    many come: the prover refuses it in the second checker's words."""
    assert problem(ONLY_IF) == "a lasts_for has at most one event, and one that has to happen"
