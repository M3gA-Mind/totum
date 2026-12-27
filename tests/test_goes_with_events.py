"""One event that has to happen, in `goes` (ADR 143).

`goes(..., events=[event(steps, first=g >= 0)])` speaks of motions that jump at the first moment at
which g >= 0, after the start and after each event. A way is shown by a `lasts` with the same event,
at the start (L1), by theorems about what the event does not step (L2), and by what is assumed (L3),
which names nothing that the event steps. Each way in which the second checker could be made to
accept more is tried on a file that the prover wrote, with one of its own refusals taken away where
it would not write the file, and has to be refused with its message.
"""

import copy
import json
import re
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from pathlib import Path
from textwrap import dedent
from typing import Any

import pytest

from totum import certificates
from totum.certificates import statement_reader
from totum.checking.checker import check
from totum.language import choices
from totum.motions import goes_events, joins
from totum.prover.witness.book import Book

pytestmark = pytest.mark.xdist_group("goes_with_events")

Data = dict[str, Any]

TICK = """
x, k, c = unknown("x"), unknown("k"), unknown("c")
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0)
rates = [(x, 1), (k, 0), (c, 1)]


@theorem
def counting():
    return lasts(
        rates, always=[], never_falls=[k >= 0, k + 1 + x - c >= 0], events=[tick], so=[x <= 1],
        example=[x == 0, k == 0, c == 0],
    )


@theorem
def the_clock_passes_any_mark():
    return hits(c - K**2 - 3, [(c, 1)], rising_by=1, clock=c, deadline=K**2 + 3)


@theorem
def k_stays_put():
    return lasts([(k, 0)], always=[], never_falls=[k >= 0, -k >= 0], example=[k == 0])


@theorem
def counting_later():
    tock = event([(x, 0), (k, k + 1)], first=x - 2 >= 0)
    return lasts(
        rates, always=[], never_falls=[k >= 0], events=[tock], example=[x == 0, k == 0, c == 0]
    )


keeps_up = ending("the count keeps up with the clock", says(always=[k + 2 - c >= 0]))
passes = ending("the count passes every number", says(once=[k - K > 0], for_each=[K]))
stays = ending("the count stays at zero", says(always=[-k >= 0]))


@theorem
def it_keeps_up():
    return goes(rates, [x == 0, k == 0, c == 0], [keeps_up], events=[tick],
                by=answers(keeps_up, [counting]))


@theorem
def it_passes_every_number():
    return goes(rates, [x == 0, k == 0, c == 0], [passes], events=[tick],
                by=answers(passes, [counting, the_clock_passes_any_mark]))
"""

K_LINE = 'x, k, c = unknown("x"), unknown("k"), unknown("c")'
TICK = TICK.replace(K_LINE, K_LINE + '\nK = unknown("K")')

B1 = """
x, y, k = unknown("x"), unknown("y"), unknown("k")
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0, example=[x == 1, y == 2, k == 0])
rates = [(x, 1), (y, 0), (k, 0)]


@theorem
def rises_only_where_y_is_large():
    return lasts(
        rates, always=[], never_falls=[k >= 0, y >= 0, k * y - k >= 0], events=[tick],
        throughout=[1 - x + y**2 - y > 0], example=[x == 0, y == 0, k == 0],
    )


@theorem
def y_stays():
    return lasts([(y, 0)], always=[], never_falls=[y >= 0, -y >= 0], example=[y == 0])


kept_away = says(always=[1 - x + y**2 - y > 0])
never_rises = ending("k never rises", says(always=[-k >= 0]))


@theorem
def k_never_rises():
    return goes(
        rates, [x == 0, y == 0, k == 0], [never_rises], events=[tick], assuming=[kept_away],
        by=answers(never_rises, [kept_away, rises_only_where_y_is_large, y_stays]),
    )
"""
"""The review's counterexample to B as first designed (B-1). The assumed claim holds at every
moment of the real motion: in a flight x < 1, and at each event the state is x = 0. But just
before each event x = 1, where it says y^2 - y > 0, so y > 1, and the `lasts` takes that for true
there. With y = 0 the events come at t = 1, 2, 3, ..., and k does rise: the way is false."""


def ran(program: str) -> Any:
    return check("from totum import *\n" + dedent(program), "goes_with_events.totum.py")


def problem(program: str) -> str:
    result = ran(program)
    assert result.problems, "it was accepted"
    message: str = result.problems[0].message
    return message


def written(program: str) -> Data:
    """The proofs of a program, as another program would read them from a file."""
    result = ran(program)
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    found: Data = json.loads(json.dumps(book.data()))
    return found


def said(data: Data) -> dict[str, list[str]]:
    checked = certificates.check(data)
    assert not checked.problems, checked.problems
    return {name: lines for name, [lines] in checked.theorems}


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


@contextmanager
def _prover_lets(module: Any, name: str) -> Iterator[None]:
    """The prover with one of its refusals taken away, so that it writes a file that the second
    checker has to refuse by itself."""
    kept = getattr(module, name)
    setattr(module, name, lambda *args, **kwargs: None)
    try:
        yield
    finally:
        setattr(module, name, kept)


@pytest.fixture(scope="module")
def tick() -> Data:
    return written(TICK)


# --- What is printed. ---


def test_a_count_keeps_up_with_a_clock_that_starts_again(tick: Data) -> None:
    assert said(tick)["it_keeps_up"] == [
        "x changes at the rate 1",
        "k changes at the rate 0",
        "c changes at the rate 1",
        "at the first moment after the start at which x - 1 >= 0, and at the first after each"
        " event, an event happens, and at no other: x becomes 0, k becomes k + 1",
        "at the moment of an event, the values are what the event makes",
        "if events pile up at a moment, or an event is followed at once by another, the motion ends"
        " at that moment, and nothing is said of it from that moment on",
        "at first: x == 0 and k == 0 and c == 0 and -x + 1 > 0",
        "for each motion from such a start, it goes one of these ways, which is then true of it:",
        "the way 'the count keeps up with the clock' says that all of this is so",
        "from the start on: k - c + 2 >= 0",
    ]


def test_a_way_waits_by_a_theorem_about_what_the_event_does_not_step(tick: Data) -> None:
    """The clock has no jump, so a theorem about it alone follows the motion with the event."""
    assert said(tick)["it_passes_every_number"][-2:] == [
        "the way 'the count passes every number' says that all of this is so",
        "for each number K there is a moment, at the start or later, unless the motion ends first:"
        " k - K > 0",
    ]


# --- B-1: what is assumed names nothing that the event steps. ---


def test_an_assumption_of_what_jumps_is_refused_by_the_prover() -> None:
    assert problem(B1) == (
        "with an event, an assumption names nothing that the event steps: what it says would be "
        "so of the state that each event makes, and not just before it, where the proofs about "
        "the event take it"
    )


def test_an_assumption_of_what_jumps_is_refused_by_the_second_checker() -> None:
    """The review's counterexample: without this refusal the false way is checked."""
    with (
        _prover_lets(goes_events, "_ask_assumed_without_jumps"),
        _prover_lets(statement_reader, "_ask_goes_event"),
    ):
        data = written(B1)
    assert why(data) == (
        "with an event, an assumption names nothing that the event steps: what it says would be "
        "so of the state that each event makes, and not just before it, where the proofs about "
        "the event take it"
    )


# --- What the second checker refuses of the links. ---


def _way_of(data: Data, name: str) -> Data:
    found: Data = data["statements"][number_of(data, name)]["by"]
    return found


def test_a_link_without_the_event_that_carries_what_jumps_is_refused() -> None:
    """`k_stays_put` follows k with no jump, and would show that k never rises."""
    program = (
        TICK
        + """

@theorem
def it_stays():
    return goes(rates, [x == 0, k == 0, c == 0], [stays], events=[tick],
                by=answers(stays, [k_stays_put]))
"""
    )
    assert problem(program).endswith(
        "theorem 'k_stays_put' follows the motion without its event, and carries what the event "
        "steps: say it of the rest of the motion, or show it with the event"
    )
    with _prover_lets(joins, "_ask_event_link"):
        data = written(program)
    assert why(data) == (
        "a link with no event carries what the event here steps, and would say that it has no jump"
    )


def test_a_link_with_another_event_is_refused() -> None:
    program = (
        TICK
        + """

never_below = ending("the count is never below zero", says(always=[k >= 0]))


@theorem
def it_counts_later():
    return goes(rates, [x == 0, k == 0, c == 0], [never_below], events=[tick],
                by=answers(never_below, [counting_later]))
"""
    )
    assert problem(program) == (
        "for the answer 'the count is never below zero': theorem 'counting_later' does not fit "
        "here: theorem 'counting_later' has another event than this motion: another level"
    )
    with _prover_lets(joins, "_ask_event_link"):
        data = written(program)
    assert why(data) == "a link has another event than this one"


def test_a_link_with_the_event_is_taken_only_at_the_start(tick: Data) -> None:
    def later(statement: Data) -> None:
        links = statement["by"]["says"][0]["links"]
        statement["by"]["says"][0]["links"] = links[::-1]

    assert changed(tick, "it_passes_every_number", later) == (
        "a lasts with the event is a link only at the start, where its level is"
    )


def test_a_link_whose_step_is_put_in_for_a_formula_is_refused(tick: Data) -> None:
    """The count there is put in for 2 k here: the event steps it to 2 k + 1, not 2 (k + 1)."""

    def doubled(statement: Data) -> None:
        link = statement["by"]["says"][0]["links"][0]
        link["into"][1] = [["2", [[1, 1]]]]

    assert changed(tick, "it_keeps_up", doubled) in (
        "a link puts what jumps here in for one of its unknowns, and not one that jumps alone",
        "something moves in another way",
    )


def test_a_link_that_carries_what_jumps_and_does_not_step_it_is_refused(tick: Data) -> None:
    """The event there steps x alone, and the count is carried as if it had no jump."""
    data = copy.deepcopy(tick)
    lasting = data["statements"][number_of(data, "counting")]
    lasting["events"][0]["steps"] = lasting["events"][0]["steps"][:1]
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    # The `lasts` itself no longer keeps its claims, so it is refused first; and the way then
    # rests on a statement that was refused.
    assert any("counting" in one for one in problems)


def test_a_way_that_waits_for_its_first_moment_is_refused(tick: Data) -> None:
    def first(statement: Data) -> None:
        statement["ways"][0]["says"][0]["first"] = [">=", [["1", [[2, 1]]]]]

    # The reader asks this first of any `first` with an `always`; with a goal alone, the event.
    assert changed(tick, "it_keeps_up", first).startswith(
        "the first moment of something says what is so then"
    )

    def first_of_a_goal(statement: Data) -> None:
        part = statement["ways"][0]["says"][0]
        part["goal"], part["always"] = part["always"], []
        part["first"] = [">=", [["1", [[2, 1]]]]]

    assert changed(tick, "it_keeps_up", first_of_a_goal) == (
        "with an event, a way has no deadline, no first moment and no moments one after another,"
        " so far"
    )


def test_what_holds_at_every_moment_names_nothing_that_jumps(tick: Data) -> None:
    def cut(statement: Data) -> None:
        statement["throughout"] = [[">=", [["5", []], ["-1", [[1, 1]]]]]]

    assert changed(tick, "it_keeps_up", cut) == (
        "in `goes`, what holds at every moment names nothing that the event steps, so far"
    )


def test_a_goes_has_one_event_and_it_has_to_happen(tick: Data) -> None:
    def twice(statement: Data) -> None:
        statement["events"] = statement["events"] * 2

    assert changed(tick, "it_keeps_up", twice) == (
        "an event that has to happen is the only one of a motion"
    )

    def may(statement: Data) -> None:
        del statement["events"][0]["first"]

    assert changed(tick, "it_keeps_up", may) == (
        "a motion of `goes` has at most one event, and it has to happen"
    )


def test_an_event_of_goes_has_no_proofs_of_its_own(tick: Data) -> None:
    def proofs(statement: Data) -> None:
        statement["events"][0]["proofs"] = []

    assert changed(tick, "it_keeps_up", proofs) == "an event has a field that is not read"


def test_a_level_with_no_value_whatever_is_true_is_refused(tick: Data) -> None:
    """In a stated `goes`, and in what a question asks, no proof shows that the level has a value
    (the review's M-4). A level with a root needs it."""
    program = """
x, k = unknown("x"), unknown("k")
tick = event([(x, 0), (k, k + 1)], first=sqrt(x**2 + 1) - 2 >= 0)


@theorem
def stated_with_a_root():
    with stated("asked"):
        return goes([(x, 1), (k, 0)], [x == 0, k == 0],
                    [ending("bounded", says(always=[-k >= 0]))], events=[tick])
"""
    assert problem(program) == (
        "in `goes`, its level is a polynomial of plain unknowns, so far, so that it has a value "
        "whatever is true: a stated `goes` has no proof that it has one"
    )


# --- What the prover refuses. ---


def test_a_goes_with_an_event_is_not_split_by_the_whole_life_of_a_claim() -> None:
    program = (
        TICK
        + """

@theorem
def split():
    return goes(rates, [x == 0, k == 0, c == 0], [stays], events=[tick],
                by=either(k >= 1, it_keeps_up, it_keeps_up))
"""
    )
    assert problem(program).startswith("a motion with an event is not split by the whole life")


def test_a_goes_takes_one_event_that_has_to_happen() -> None:
    program = (
        TICK
        + """

@theorem
def may():
    return goes(rates, [x == 0, k == 0, c == 0], [stays],
                events=[event([(x, 0)], when=[x == 1])], by=answers(stays, []))
"""
    )
    assert problem(program) == (
        "a `goes` takes one event, and one that has to happen: event(steps, first=g >= 0)"
    )


def test_an_assumption_that_waits_is_refused_with_an_event() -> None:
    program = (
        TICK
        + """

@theorem
def waiting():
    return goes(rates, [x == 0, k == 0, c == 0], [stays], events=[tick],
                assuming=[says(once=[c >= 1])], by=answers(stays, []))
"""
    )
    assert problem(program) == (
        "with an event, an assumption says only what is so at every moment, so far"
    )


def test_a_way_with_a_deadline_is_refused_with_an_event() -> None:
    program = (
        TICK
        + """

late = ending("it comes by a deadline", says(once=[k >= 1], by=(c, 2)))


@theorem
def by_a_deadline():
    return goes(rates, [x == 0, k == 0, c == 0], [late], events=[tick],
                by=answers(late, [counting]))
"""
    )
    assert problem(program) == (
        "with an event, a way has no deadline, no first moment and no moments one after another,"
        " so far"
    )


def test_what_holds_at_every_moment_of_what_jumps_is_refused_by_the_prover() -> None:
    program = (
        TICK
        + """

@theorem
def cut_at_a_count():
    return goes(rates, [x == 0, k == 0, c == 0], [stays], events=[tick],
                throughout=[5 - k >= 0], by=answers(stays, []))
"""
    )
    assert problem(program) == (
        "in `goes`, what holds at every moment names nothing that the event steps, so far"
    )


def test_numbers_the_same_for_all_are_not_around_a_goes_with_an_event() -> None:
    program = """
x, k, C = unknown("x"), unknown("k"), unknown("C")
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0)


@theorem
def chosen():
    with stated("asked"):
        return same_for_all(
            [C], of=[],
            show=lambda: goes([(x, 1), (k, 0)], [x == 0, k == 0],
                              [ending("below", says(always=[C - k >= 0]))], events=[tick]),
        )
"""
    assert (
        problem(program) == "numbers the same for all are not around a `goes` with an event, so far"
    )
    with _prover_lets(choices, "_ask_no_event_inside"):
        data = written(program)
    assert why(data) == "numbers the same for all are not around a `goes` with an event, so far"


def test_the_page_shows_what_the_checker_prints(tick: Data) -> None:
    page = (Path(__file__).parents[1] / "docs/specs/goes.md").read_text(encoding="utf-8")
    part = page.split("## A motion with an event", 1)[1].split("\n### ", 1)[0]
    [program] = re.findall(r"^```python\n(.*?)^```", part, re.M | re.S)
    [shown] = re.findall(r"^```text\n(.*?)^```", part, re.M | re.S)
    lines = said(written(program))["it_keeps_up"]
    assert all(line in lines for line in shown.splitlines())


def test_a_question_with_an_event_is_posed() -> None:
    """With ADR 144 its sides have the event, and H shows that the events do not pile up. Before
    that, such a question was refused, as nothing compared its event."""
    program = (
        TICK
        + """

@theorem
def asked():
    with stated("asked"):
        return whether(
            lambda by: goes(rates, [x == 0, k == 0, c == 0], [stays], events=[tick], by=by)
        )
"""
    )
    checked = certificates.check(written(program))
    assert not checked.problems and [name for name, _, _ in checked.resting] == ["asked"]


# --- BL-1 of the code review: the prover refuses what the second checker refuses. ---

ANOTHER_STEP = """x, k = unknown("x"), unknown("k")
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0)
still = event([(x, 0)], first=x - 1 >= 0)
stays = ending("k never rises", says(always=[-k >= 0]))
@theorem
def k_kept_by_another_event():
    return lasts([(x, 1), (k, 0)], always=[], never_falls=[k >= 0, -k >= 0], events=[still],
                 example=[x == 0, k == 0])
@theorem
def k_never_rises():
    return goes([(x, 1), (k, 0)], [x == 0, k == 0], [stays], events=[tick],
                by=answers(stays, [k_kept_by_another_event]))
"""
"""A `lasts` whose event has the same level but steps less: it would show that k never rises."""

STEPS_WHAT_DOES_NOT_JUMP = """x, y, k = unknown("x"), unknown("y"), unknown("k")
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0)
resets_y = event([(x, 0), (k, k + 1), (y, 0)], first=x - 1 >= 0)
low = ending("y stays at most one", says(always=[1 - y >= 0]))
@theorem
def y_follows_x():
    return lasts([(x, 1), (y, 1), (k, 0)], always=[], never_falls=[x - y >= 0, y - x >= 0],
                 events=[resets_y], so=[x <= 1], example=[x == 0, y == 0, k == 0])
@theorem
def y_stays_low():
    return goes([(x, 1), (y, 1), (k, 0)], [x == 0, y == 0, k == 0], [low], events=[tick],
                by=answers(low, [y_follows_x]))
"""
"""A `lasts` whose event also resets y, which does not jump here: it would show y at most one."""

SIDES_WITHOUT_THE_EVENT = """x, k, K = unknown("x"), unknown("k"), unknown("K")
tick = event([(x, 0), (k, k + 1)], first=x - 1 - K**2 >= 0)
stays = ending("k never rises", says(always=[-k >= 0, K**2 - k >= 0]))
rates = [(x, 1), (k, 0)]
@theorem
def k_stays_put():
    return lasts([(k, 0)], always=[], never_falls=[k >= 0, -k >= 0], example=[k == 0])
@theorem
def side_a():
    with given(K >= 0):
        return goes(rates, [x == 0, k == 0], [stays], by=answers(stays, [k_stays_put]))
@theorem
def side_b():
    with given(K < 0):
        return goes(rates, [x == 0, k == 0], [stays], by=answers(stays, [k_stays_put]))
@theorem
def k_never_rises():
    return goes(rates, [x == 0, k == 0], [stays], events=[tick],
                by=either_fixed(K >= 0, side_a, side_b))
"""
"""A split on a fixed number whose sides are motions with no event, where k does never rise."""


def test_the_prover_refuses_a_link_with_the_level_but_another_step() -> None:
    assert problem(ANOTHER_STEP) == (
        "for the answer 'k never rises': theorem 'k_kept_by_another_event' does not fit here: "
        "theorem 'k_kept_by_another_event' has another event than this motion: it does not step k "
        "as the event here does"
    )


def test_the_prover_refuses_a_link_that_steps_what_does_not_jump_here() -> None:
    assert problem(STEPS_WHAT_DOES_NOT_JUMP) == (
        "for the answer 'y stays at most one': theorem 'y_follows_x' does not fit here: theorem "
        "'y_follows_x' has an event that steps y, which does not jump here"
    )


def test_the_prover_refuses_sides_of_a_split_without_the_event() -> None:
    assert problem(SIDES_WITHOUT_THE_EVENT) == (
        "theorem 'side_a' is about a motion with another event: a side has the same event as "
        "here, its level, its guards and the steps of each case"
    )


def test_the_prover_refuses_a_goes_with_an_event_in_a_premise_block() -> None:
    program = """
x, k, t, eps = unknown("x"), unknown("k"), unknown("t"), unknown("eps")
F = field("F", "1", of=[t], order=1)
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0)


@theorem
def pushed():
    with given(eps > 0):
        with everywhere([F(t)**2 <= eps**2], at=[t], example=[(F, 0)]):
            with stated("asked"):
                return goes([(x, 1), (k, 0)], [x == 0, k == 0],
                            [ending("never", says(always=[-k >= 0]))], events=[tick])
"""
    assert problem(program) == (
        "a `goes` with an event takes no premise at every point and no number that a motion "
        "defines, so far: each would need its own argument across the jumps"
    )


def test_the_prover_refuses_a_goes_with_an_event_and_a_defined_number() -> None:
    from test_defined_numbers_in_claims import TOP

    program = (
        TOP
        + """

n, q = unknown("n"), unknown("q")
tick = event([(q, 0), (n, n + 1)], first=q - 1 >= 0)


@theorem
def asked_with_a_defined_number():
    with stated("asked"):
        return goes([(p, w), (w, -1), (n, 0), (q, 1)], [q == 0, n == 0, H - p >= 0],
                    [ending("never", says(always=[-n >= 0]))],
                    assuming=[says(always=[H - top.end(y)(p, w) >= 0])], events=[tick])
"""
    )
    assert problem(program) == (
        "a `goes` with an event takes no premise at every point and no number that a motion "
        "defines, so far: each would need its own argument across the jumps"
    )


def test_an_unknown_that_only_the_event_names_is_fixed() -> None:
    """Each unknown with no rate is fixed, also one that only the event's level, steps or guards
    name: the prover writes it so, and the second checker, which asks it of the event, takes the
    file (review of PR 989)."""
    program = """
x, a = unknown("x"), unknown("a")
tick = event([(x, 0)], first=x - a >= 0)


@theorem
def it():
    with stated("asked"):
        return goes([(x, 1)], [x == 0], [ending("up", says(always=[x >= 0]))], events=[tick])
"""
    data = written(program)
    checked = certificates.check(data)
    assert not checked.problems, checked.problems
    [told] = data["statements"]
    [a] = [n for n, one in enumerate(told["atoms"]) if one.get("name") == "a"]
    assert told["fixed"] == [a]


# --- Events of a unit (review of PR 989). ---

SPLIT_IN_METRES = """
h, k, a = unknown("h", "m"), unknown("k"), unknown("a")
tick = event([(h, 0 * h), (k, k + 1)], first=h - quantity("1 m") >= 0)
rates = [(h, quantity("1 m")), (k, 0)]
way = ending("never below", says(always=[k >= 0]))


@theorem
def when_up():
    with given(a > 0), stated("one side"):
        return goes(rates, [h == 0 * h, k == 0, a**2 >= 0], [way], events=[tick])


@theorem
def when_down():
    with given(a <= 0), stated("the other"):
        return goes(rates, [h == 0 * h, k == 0, a**2 >= 0], [way], events=[tick])


@theorem
def it():
    return goes(rates, [h == 0 * h, k == 0, a**2 >= 0], [way], events=[tick],
                by=either_fixed(a > 0, when_up, when_down))
"""

LINK_IN_METRES = """
h, k, c = unknown("h", "m"), unknown("k"), unknown("c")
tick = event([(h, 0 * h), (k, k + 1)], first=h - quantity("1 m") >= 0)
rates = [(h, quantity("1 m")), (k, 0)]
way = ending("never below", says(always=[k >= 0]))


@theorem
def counting():
    return lasts(rates, always=[], never_falls=[k >= 0], events=[tick],
                 example=[h == 0 * h, k == 0])


@theorem
def it():
    return goes(rates, [h == 0 * h, k == 0], [way], events=[tick], by=answers(way, [counting]))
"""


def test_the_sides_of_a_split_have_the_same_event_of_a_unit() -> None:
    """A level in metres less the same level is a zero in metres: the sides' event is this one."""
    data = written(SPLIT_IN_METRES)
    assert not certificates.check(data).problems


def test_a_link_has_the_same_event_of_a_unit() -> None:
    data = written(LINK_IN_METRES)
    assert said(data)["it"][-1] == "from the start on: k >= 0"


ONE_OF_TWO = """
x, k, c = unknown("x"), unknown("k"), unknown("c")
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0)
rates = [(x, 1), (k, 0), (c, 1)]
up = event([(k, k + 1)], when=[x >= 0])
down = event([(x, 0)], when=[x >= 2])


@theorem
def counting():
    lasts(rates, always=[], never_falls=[k >= 0], events=[up, down],
          example=[x == 0, k == 0, c == 0])
    return lasts(
        rates, always=[], never_falls=[k >= 0, k + 1 + x - c >= 0], events=[tick], so=[x <= 1],
        example=[x == 0, k == 0, c == 0],
    )


keeps_up = ending("the count keeps up with the clock", says(always=[k + 2 - c >= 0]))


@theorem
def it_keeps_up():
    return goes(rates, [x == 0, k == 0, c == 0], [keeps_up], events=[tick],
                by=answers(keeps_up, [counting]))
"""
"""A theorem that shows two lasts: one with two events that may happen, and one with the event
that has to happen here."""

ONLY_TWO = """
x, k, c = unknown("x"), unknown("k"), unknown("c")
tick = event([(x, 0), (k, k + 1)], first=x - 1 >= 0)
rates = [(x, 1), (k, 0), (c, 1)]
up = event([(k, k + 1)], when=[x >= 0])
down = event([(x, 0)], when=[x >= 2])


@theorem
def two_events():
    return lasts(rates, always=[], never_falls=[k >= 0], events=[up, down],
                 example=[x == 0, k == 0, c == 0])


@theorem
def counting():
    return lasts(
        rates, always=[], never_falls=[k >= 0, k + 1 + x - c >= 0], events=[tick], so=[x <= 1],
        example=[x == 0, k == 0, c == 0],
    )


keeps_up = ending("the count keeps up with the clock", says(always=[k + 2 - c >= 0]))


@theorem
def it_keeps_up():
    return goes(rates, [x == 0, k == 0, c == 0], [keeps_up], events=[tick],
                by=answers(keeps_up, [two_events]))
"""


def test_a_link_with_more_than_one_event_does_not_fit() -> None:
    """A `lasts` may have several events that may happen; a link of a `goes` with an event is one
    with the one event that has to happen here (ADR 143). It is asked before the event is taken, as
    a refusal of its own, so of what a theorem shows the one that fits is still found; and where
    none does, the words say why (review of PR 989)."""
    data = written(ONE_OF_TWO)
    assert not certificates.check(data).problems
    assert problem(ONLY_TWO).endswith(
        "theorem 'two_events' has another event than this motion: a link with an event is a "
        "lasts with the one event that has to happen here"
    )
