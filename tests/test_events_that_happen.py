"""Events that have to happen, clocks that they restart, and what is said only at some moments.

An event made with `first=g >= 0` happens at the first moment at which `g >= 0`, after the start
and after each event, and at no other moment. So a clock that it sets to 0 is the time since the
last one. Each way in which the second checker could be made to accept more is tried on a file
that the prover wrote, and has to be refused with its message.
"""

import copy
import json
from collections.abc import Iterator
from fractions import Fraction
from math import isqrt
from textwrap import dedent
from typing import Any

import pytest

from totum import ChemError, certificates, event, given, lasts, unknown
from totum.checking.checker import check
from totum.checking.evidence import gather
from totum.prover import nothing_given
from totum.prover.witness.book import Book

BALL = """
height, speed = unknown("x"), unknown("v")
pull, share = unknown("g", above=0), unknown("e", above=0)
clock, launch, window = unknown("c"), unknown("u"), unknown("T")

# At the floor the speed turns round, a share e of it is kept, and the clock starts again.
landing = event(
    [(speed, -share * speed), (clock, 0), (launch, -share * speed)],
    first=height <= 0,
    example=[height == 0, speed == -2, launch == 2, clock == 4, pull == 1, share == 1, window == 1],
)


@theorem
def after_every_bounce():
    with given(share <= 1):
        return lasts(
            [(height, speed), (speed, -pull), (clock, 1), (launch, 0)],
            always=[launch > 0],
            never_falls=[
                speed - launch + pull * clock >= 0,
                speed - launch + pull * clock <= 0,
                speed**2 + 2 * pull * height - launch**2 >= 0,
                speed**2 + 2 * pull * height - launch**2 <= 0,
            ],
            events=[landing],
            so=[speed >= launch - pull * window],
            when=[clock <= window],
            example=[
                height == 3 / 2, speed == 1, clock == 1, launch == 2, pull == 1, share == 1,
                window == 1,
            ],
        )
"""

SWING = """
angle, turn = unknown("y"), unknown("w")
stiff = unknown("k", above=0)
side, clock = unknown("s"), unknown("c")
energy, fastest, window = unknown("E", above=0), unknown("W", above=0), unknown("T")

# At the bottom the side turns round, and the clock starts again.
bottom = event(
    [(side, -side), (clock, 0)],
    first=side * angle >= 0,
    example=[
        angle == 0, turn == 1, side == 1, clock == 1, energy == 1, fastest == 1, stiff == 1,
        window == 1,
    ],
)


@theorem
def near_the_bottom_after_every_crossing():
    with given(fastest**2 >= energy):
        return lasts(
            [(angle, turn), (turn, -stiff * angle), (side, 0), (clock, 1)],
            always=[],
            never_falls=[
                side**2 >= 1,
                side**2 <= 1,
                turn**2 + stiff * angle**2 >= energy,
                turn**2 + stiff * angle**2 <= energy,
                clock >= 0,
                fastest * clock + side * angle >= 0,
            ],
            events=[bottom],
            so=[angle**2 <= (fastest * window) ** 2],
            when=[clock <= window],
            example=[
                angle == 3 / 5, turn == 4 / 5, side == -1, clock == 1, energy == 1, fastest == 1,
                stiff == 1, window == 1,
            ],
        )
"""

TRIP = """
t, n, length = unknown("t"), unknown("n"), unknown("L", above=0)
again = event([(t, 0), (n, n + 1)], first=t - length >= 0)


@theorem
def trips():
    return lasts(
        [(t, 1), (n, 0)], always=[], never_falls=[n >= 0, t >= 0], events=[again], so=[t <= length]
    )
"""


@pytest.fixture
def _inside_a_claim(request: pytest.FixtureRequest) -> Iterator[None]:
    """`given` and `lasts` are refused outside a claim, so a test may be the body of one."""
    with gather("a test", request.function.__code__), nothing_given():
        yield


def written(program: str) -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = check("from totum import *\n" + dedent(program), "events.totum.py")
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def said(data: dict[str, Any]) -> dict[str, list[str]]:
    checked = certificates.check(data)
    assert not checked.problems, checked.problems
    return {name: lines for name, [lines] in checked.theorems}


def why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


def refused(program: str) -> str:
    result = check("from totum import *\n" + dedent(program), "events.totum.py")
    assert not result.ok
    return result.problems[0].message


@pytest.fixture(scope="module")
def trip() -> dict[str, Any]:
    return written(TRIP)


@pytest.fixture(scope="module")
def ball() -> dict[str, Any]:
    return written(BALL)


def _event(data: dict[str, Any]) -> dict[str, Any]:
    found: dict[str, Any] = data["statements"][-1]["events"][0]
    return found


# --- What is printed. ---


def test_after_every_bounce_the_clock_is_the_time_since_the_last_one(ball: dict[str, Any]) -> None:
    assert said(ball)["after_every_bounce"] == [
        "x changes at the rate v",
        "v changes at the rate -g",
        "c changes at the rate 1",
        "u changes at the rate 0",
        "g, e never change",
        "at the first moment after the start at which -x >= 0, and at the first after each event,"
        " an event happens, and at no other: v becomes -v * e, c becomes 0, u becomes -v * e",
        "if events pile up at a moment, nothing is said from that moment on",
        "given: -e + 1 >= 0 and g > 0 and e > 0",
        "at first: u > 0 and v + g * c - u >= 0 and -v - g * c + u >= 0 and 2 * x * g + v**2 -"
        " u**2 >= 0 and -2 * x * g - v**2 + u**2 >= 0 and x > 0",
        "so, from then on: u > 0 and v + g * c - u >= 0 and -v - g * c + u >= 0 and 2 * x * g +"
        " v**2 - u**2 >= 0 and -2 * x * g - v**2 + u**2 >= 0",
        "so, from then on, at each moment at which -c + T >= 0: v + g * T - u >= 0",
    ]


def test_a_swing_is_near_the_bottom_for_a_while_after_every_crossing() -> None:
    lines = said(written(SWING))["near_the_bottom_after_every_crossing"]
    assert lines[5:7] == [
        "at the first moment after the start at which y * s >= 0, and at the first after each"
        " event, an event happens, and at no other: s becomes -s, c becomes 0",
        "if events pile up at a moment, nothing is said from that moment on",
    ]
    assert (
        lines[-1]
        == "so, from then on, at each moment at which -c + T >= 0: -y**2 + W**2 * T**2 >= 0"
    )
    assert lines[-3].endswith(" and -y * s > 0")


def test_a_clock_that_starts_again_is_never_past_the_length_of_a_trip(trip: dict[str, Any]) -> None:
    assert said(trip)["trips"][-2:] == [
        "at first: n >= 0 and t >= 0 and -t + L > 0",
        "so, from then on: n >= 0 and t >= 0 and -t + L >= 0",
    ]


def test_an_event_that_may_happen_does_not_say_so() -> None:
    """It may be left out at the end of a trip, so the clock may go past the length."""
    message = refused(TRIP.replace("first=t - length >= 0", "when=[t - length >= 0]"))
    assert (
        message == "cannot show that '- t + L >= 0' follows at every moment: it fails for t = 10,"
        " L = 1/1000, n = 0"
    )


def test_the_evidence_says_that_the_event_has_to_happen() -> None:
    result = check("from totum import *\n" + dedent(TRIP))
    [evidence] = result.evidence
    assert evidence.assumed == [
        "at the start: 'n >= 0'",
        "at the start: 't >= 0'",
        "at the start: '- t + L > 0'",
        "the event 't -> 0, n -> 1 + n' happens at the first moment at which 't - L >= 0', after"
        " the start and after each event, and at no other moment",
        "taken as fixed, having no rate: L",
    ]


def test_one_ball_followed_exactly_obeys_what_was_shown() -> None:
    """Free fall in exact fractions, with no part of the prover: the clock since each bounce."""
    pull, share, window = Fraction(2), Fraction(1, 2), Fraction(1, 4)
    # One second after it left the floor at 4 m/s: 2 m/s upwards, 3 m up.
    clock, launch = Fraction(1), Fraction(4)
    speed, height = launch - pull * clock, launch * clock - pull * clock**2 / 2
    for bounces in range(10):
        # It lands when height + speed t - pull t^2 / 2 is 0. The numbers make every root exact.
        root = Fraction(isqrt(int((speed**2 + 2 * pull * height) * 4**bounces)), 2**bounces)
        assert root**2 == speed**2 + 2 * pull * height
        landing = (speed + root) / pull
        for part in range(17):
            time = landing * part / 16
            x, v, c = height + speed * time - pull * time**2 / 2, speed - pull * time, clock + time
            assert x >= 0 and launch > 0
            assert v - launch + pull * c == 0 and v**2 + 2 * pull * x == launch**2
            if c <= window:
                assert v >= launch - pull * window
        assert x == 0 and v < 0
        speed, clock, launch, height = -share * v, Fraction(0), -share * v, x


# --- What the prover refuses. ---


@pytest.mark.usefixtures("_inside_a_claim")
@pytest.mark.parametrize("first", ["x > 0", "x == 0", "x != 0"])
def test_an_event_has_to_happen_where_a_level_comes_to_zero_from_below(first: str) -> None:
    x = unknown("x")
    claim = {"x > 0": x > 0, "x == 0": x == 0, "x != 0": x != 0}[first]
    with pytest.raises(ChemError, match="`first` takes one comparison with >= or <="):
        event([(x, 0)], first=claim)
    with pytest.raises(ChemError, match="it takes no `when`"):
        event([(x, 0)], first=x >= 1, when=[x >= 1])


@pytest.mark.usefixtures("_inside_a_claim")
def test_an_event_that_has_to_happen_is_the_only_one() -> None:
    t, n = unknown("t"), unknown("n")
    again, other = event([(t, 0)], first=t >= 1), event([(n, n + 1)])
    with pytest.raises(ChemError, match="has to be the only event of its motion"):
        lasts([(t, 1), (n, 0)], [], never_falls=[t >= 0], events=[again, other])


@pytest.mark.usefixtures("_inside_a_claim")
def test_a_level_that_only_touches_zero_is_refused() -> None:
    """Then nothing says when the next event is, and it would happen at every moment."""
    t, n = unknown("t"), unknown("n")
    touch = event([(n, n + 1)], first=-((t - 1) ** 2) >= 0, example=[t == 1, n == 0])
    with pytest.raises(ChemError, match="is below zero just after the event 'n -> 1 \\+ n'"):
        lasts([(t, 1), (n, 0)], [], never_falls=[n >= 0], events=[touch], example=[t == 0, n == 0])


@pytest.mark.usefixtures("_inside_a_claim")
def test_a_swing_that_may_rest_at_the_bottom_is_refused() -> None:
    """With no energy it may be at rest where its side turns round, and the level stays at zero."""
    y, w, s = unknown("y"), unknown("w"), unknown("s")
    flip = event([(s, -s)], first=s * y >= 0, example=[y == 0, w == 0, s == 1])
    with pytest.raises(ChemError, match="is below zero just after the event 's -> - s'"):
        lasts(
            [(y, w), (w, -y), (s, 0)],
            [],
            never_falls=[s**2 >= 1, s**2 <= 1],
            events=[flip],
            example=[y == -1, w == 0, s == 1],
        )


@pytest.mark.usefixtures("_inside_a_claim")
def test_a_level_with_no_value_at_a_moment_is_refused() -> None:
    x, n = unknown("x"), unknown("n")
    with given(x > 0):
        part = 1 / x
    stop = event([(n, n + 1)], first=part - 2 >= 0, example=[x == Fraction(1, 2), n == 0])
    with pytest.raises(
        ChemError, match="or its change may have no value at a moment of the motion"
    ):
        lasts([(x, -1), (n, 0)], [], never_falls=[n >= 0], events=[stop], example=[x == 1, n == 0])


@pytest.mark.usefixtures("_inside_a_claim")
def test_when_needs_so_and_a_value() -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="`when` says at which moments what is in `so` is true"):
        lasts([(x, 1)], [], never_falls=[x >= 0], when=[x <= 1])
    with given(x > 0):
        part = 1 / x
    with pytest.raises(ChemError, match="in `when` may divide by zero"):
        lasts([(x, 1)], [], never_falls=[x >= -1], so=[x >= -1], when=[part >= 1])


@pytest.mark.usefixtures("_inside_a_claim")
def test_what_follows_at_some_moments_is_not_said_at_every_moment() -> None:
    x = unknown("x")
    assert lasts([(x, 1)], [], never_falls=[x >= 0], so=[x <= 2], when=[x <= 1])
    with pytest.raises(ChemError, match="cannot show that '2 - x >= 0' follows at every moment"):
        lasts([(x, 1)], [], never_falls=[x >= 0], so=[x <= 2])


JOINED_TRIP = (
    TRIP
    + """

@theorem
def joined_trips():
    return joined([trips], [(t, 1), (n, 0)], always=[t <= length], start=[t == 0, n == 0])
"""
)


def test_a_join_does_not_take_a_motion_with_an_event_that_has_to_happen() -> None:
    """Without the event, the clock goes past the length of a trip."""
    message = refused(JOINED_TRIP)
    assert message == (
        "theorem 'trips' does not fit here: theorem 'trips' is about a motion with an event that"
        " has to happen, and `joined` follows the motion without it"
    )


WHEN = """
x = unknown("x")


@theorem
def at_some_moments():
    return lasts([(x, 1)], [], never_falls=[x >= 0], so=[x <= 2], when=[x <= 1])
"""


def test_a_join_takes_what_follows_at_some_moments_only_at_those() -> None:
    program = WHEN + (
        "\n\n@theorem\ndef joined_it():\n"
        "    return joined([at_some_moments], [(x, 1)], always=[x >= 0], start=[x == 0])\n"
    )
    data = written(program)
    assert said(data)["joined_it"][-1] == "so, from then on: x >= 0"
    link = data["statements"][-1]["links"][0]
    assert len(link["always"]) == 1
    link["always"].append(data["statements"][-2]["always"][-1])
    assert why(data) == "joined_it: it says something else"
    message = refused(
        WHEN + "\n\n@theorem\ndef joined_it():\n"
        "    return joined([at_some_moments], [(x, 1)], always=[x <= 2], start=[x == 0])\n"
    )
    assert (
        message
        == "cannot show '2 - x >= 0' here, and it is what is to be shown; it fails for x = 10"
    )


# --- What the second checker refuses, in a file that the prover wrote. ---


def test_the_checker_refuses_an_event_that_may_happen_where_one_has_to(
    trip: dict[str, Any],
) -> None:
    """Without `first`, nothing says that the level is not above zero in a flight."""
    data = copy.deepcopy(trip)
    del _event(data)["first"]
    assert why(data) == "trips: a proof assumes what it may not"
    for word in ("value", "leaves"):
        del _event(data)[word]
    assert why(data) == "trips: a proof assumes what it may not"


def test_the_checker_refuses_what_only_an_event_that_has_to_happen_has() -> None:
    may = written(
        TRIP.replace("first=t - length >= 0", "when=[t - length >= 0]").replace(
            "so=[t <= length]", "so=[n >= 0]"
        )
    )
    for word in ("value", "leaves"):
        data = copy.deepcopy(may)
        _event(data)[word] = []
        assert why(data) == "trips: only an event that has to happen leaves"


def test_the_checker_refuses_another_moment_for_the_event(trip: dict[str, Any]) -> None:
    data = copy.deepcopy(trip)
    when = _event(data)["when"]
    when[1][0] = ">"
    assert why(data) == (
        "trips: an event that has to happen happens where its level comes to zero, and nothing"
        " else is so"
    )
    data = copy.deepcopy(trip)
    _event(data)["when"].append(copy.deepcopy(_event(data)["when"][0]))
    assert why(data) == (
        "trips: an event that has to happen happens where its level comes to zero, and nothing"
        " else is so"
    )
    data = copy.deepcopy(trip)
    _event(data)["when"] = []
    assert why(data) == (
        "trips: an event that has to happen happens where its level comes to zero, and nothing"
        " else is so"
    )


def test_the_checker_refuses_another_level(trip: dict[str, Any]) -> None:
    """A level that is half as far from zero would cut each trip in half."""
    data = copy.deepcopy(trip)
    level = _event(data)["first"]
    _event(data)["first"] = [[str(Fraction(term[0]) * 2), term[1]] for term in level]
    assert why(data) == "trips: a proof assumes what it may not"


def test_the_checker_refuses_a_second_event_beside_one_that_has_to_happen(
    trip: dict[str, Any],
) -> None:
    data = copy.deepcopy(trip)
    other = copy.deepcopy(_event(data))
    for word in ("first", "value", "leaves"):
        del other[word]
    data["statements"][-1]["events"].append(other)
    assert why(data) == "trips: an event that has to happen is the only one of a motion"


def test_the_checker_asks_that_the_level_is_below_zero_after_the_event(
    ball: dict[str, Any], trip: dict[str, Any]
) -> None:
    data = copy.deepcopy(ball)
    leaves = _event(data)["leaves"]
    assert len(leaves) == 2  # At the floor after a bounce, and going up.
    del leaves[1]
    assert why(data) == "after_every_bounce: a proof shows something else"
    data = copy.deepcopy(ball)
    _event(data)["leaves"] = []
    assert why(data) == "after_every_bounce: an event leaves its level below zero"
    data = copy.deepcopy(trip)
    leaves = _event(data)["leaves"]
    assert len(leaves) == 1  # A new trip starts at -L.
    leaves.append(copy.deepcopy(leaves[0]))
    assert why(data) == "trips: a proof shows something else"


ROOT_LEVEL = """
x, n = unknown("x"), unknown("n")


@theorem
def counts():
    with given(x >= 1):
        r = sqrt(x)
    stop = event([(x, 1), (n, n + 1)], first=r - 2 >= 0, example=[x == 4, n == 0])
    return lasts(
        [(x, 1), (n, 0)],
        [],
        never_falls=[n >= 0],
        throughout=[x >= 1],
        events=[stop],
        example=[x == 1, n == 0],
    )
"""


def test_the_checker_asks_that_the_level_has_a_value(ball: dict[str, Any]) -> None:
    """A root has a value only where what it is the root of is not below zero, so it needs steps."""
    data = copy.deepcopy(ball)
    _event(data)["value"] = []  # A polynomial has a value whatever is true.
    assert said(data) == said(ball)
    data = written(ROOT_LEVEL)
    assert said(data)["counts"][2].startswith(
        "at the first moment after the start at which sqrt(x)"
    )
    assert _event(data)["value"]
    _event(data)["value"] = []
    assert why(data) == "counts: a proof has no steps"
    data = copy.deepcopy(ball)
    _event(data)["value"] = [["given", ">=", [["1", []]], True]]
    assert why(data) == "after_every_bounce: a proof assumes what it may not"


def test_the_checker_refuses_what_follows_at_some_moments_said_at_every_moment(
    ball: dict[str, Any],
) -> None:
    data = copy.deepcopy(ball)
    del data["statements"][-1]["when"]
    assert why(data) == "after_every_bounce: a proof assumes what it may not"
    data = copy.deepcopy(ball)
    data["statements"][-1]["when"] = [["==", [["1", []]]]]
    assert why(data) == "after_every_bounce: a proof assumes what it may not"


def test_the_checker_refuses_when_with_nothing_that_follows(trip: dict[str, Any]) -> None:
    data = copy.deepcopy(trip)
    statement = data["statements"][-1]
    statement["when"] = [[">=", [["1", []]]]]
    statement["always"] = statement["always"][:2]
    statement["proofs"] = statement["proofs"][:2]
    assert why(data) == "trips: `when` says when what follows is true, and nothing does"
    data = copy.deepcopy(trip)
    data["statements"][-1]["when"] = [["~", [["1", []]]]]
    assert why(data) == "trips: a claim is of no known kind"


def test_the_checker_refuses_a_join_of_a_motion_with_an_event_that_has_to_happen() -> None:
    """A join of the motion with an event that may happen, pointed at the one that has to."""
    may = TRIP.replace("first=t - length >= 0", "when=[t - length >= 0]").replace(
        "so=[t <= length]", "so=[n >= 0]"
    )
    program = (
        TRIP
        + may.replace("t, n, length = ", "_ = ")
        .replace("trips", "may_trip")
        .replace("again", "maybe")
        + "\n\n@theorem\ndef joined_trips():\n"
        "    return joined([may_trip], [(t, 1), (n, 0)], always=[n >= 0], start=[t == 0, n == 0])\n"
    )
    data = written(program)
    statements = data["statements"]
    [must] = [n for n, one in enumerate(statements) if "first" in one.get("events", [{}])[0]]
    link = statements[-1]["links"][0]
    assert statements[link["statement"]]["atoms"] == statements[must]["atoms"]
    link["statement"] = must
    assert why(data) == (
        "joined_trips: it is about a motion with an event that this one does not have"
    )


ROOT_TRIP = """
t, n, length = unknown("t"), unknown("n"), unknown("L", above=0)
again = event([(t, 0), (n, n + 1)], first=t - length >= 0)


@theorem
def trips():
    with given(n - 2 >= 0):
        r = sqrt(n - 2)
    return lasts(
        [(t, 1), (n, 0)],
        always=[],
        never_falls=[n >= 1, t >= 0],
        events=[again],
        so=[r >= 0],
        when=[n >= 2],
    )
"""


def test_the_checker_takes_for_true_before_the_event_only_what_it_makes() -> None:
    """A term of `when` that is zero where a root has a value would give the root a value.

    Here it would let the proof take n >= 2 for true just before the event, which nothing prints,
    and so keep n >= 1 through an event that takes 1 from n. That is false from n = 1.
    """
    data = written(ROOT_TRIP)
    statement = data["statements"][-1]
    assert [one.get("name", "root") for one in statement["atoms"]] == ["t", "n", "L", "root"]
    jump = statement["events"][0]
    # n becomes n - 1, and t - L == 0 is written with sqrt(n - 2)^2 - (n - 2) added to it.
    jump["steps"] = [[0, []], [1, [["-1", []], ["1", [[1, 1]]]]]]
    padded = [["1", [[0, 1]]], ["-1", [[2, 1]]], ["1", [[3, 2]]], ["-1", [[1, 1]]], ["2", []]]
    jump["when"][0] = ["==", padded]
    jump["proofs"][0] = {
        "into": [None, [["-1", []], ["1", [[1, 1]]]], [["1", [[2, 1]]]], None],
        "steps": [
            ["given", "==", padded, True],
            ["sum", ">=", [["-2", []], ["1", [[1, 1]]]], [["1", [], [[["1", [[3, 1]]]]]]]],
        ],
    }
    jump["witness"] = [[0, "1"], [2, "1"], [1, "2"]]
    assert why(data) == "trips: a proof assumes what it may not"


def test_the_checker_asks_that_what_the_level_is_made_of_has_a_rate_or_is_fixed(
    trip: dict[str, Any],
) -> None:
    """An L that may be another number at each moment would let the level jump."""
    data = copy.deepcopy(trip)
    data["statements"][-1]["fixed"] = []
    assert why(data) == "trips: an unknown has no rate, and is not said to be fixed"


def test_the_checker_refuses_a_level_with_an_open_integral_that_moves(trip: dict[str, Any]) -> None:
    """The integral of p e' from 0 to 1, for a path e from 0 to t, is any number for each t."""
    data = copy.deepcopy(trip)
    statement = data["statements"][-1]
    p, e, slope = 3, 4, 5
    one = ["1", []]
    statement["atoms"] += [
        {"name": "p"},
        {"name": "e"},
        {"name": "edot"},
        {
            "open_integral": {
                "of": [["1", [[p, 1], [slope, 1]]]],
                "by": p,
                "rates": [[p, [one]], [e, [["1", [[slope, 1]]]]]],
                "at_from": [[p, []], [e, []]],
                "at_to": [[p, [one]], [e, [["1", [[0, 1]]]]]],
            }
        },
    ]
    statement["fixed"] = sorted([*statement["fixed"], slope])
    _event(data)["first"] = [*_event(data)["first"], ["1", [[6, 1]]]]
    assert why(data) == "trips: an open integral depends on a name that changes in this motion"


@pytest.mark.parametrize("word", ["value", "leaves"])
def test_the_checker_asks_an_event_that_has_to_happen_for_all_it_shows(
    trip: dict[str, Any], word: str
) -> None:
    data = copy.deepcopy(trip)
    del _event(data)[word]
    assert why(data) == (
        "trips: an event that has to happen shows that its level has a value, and what it leaves"
    )


# --- With whole numbers, fields, and numbers the same for all ------------------------------------

WHOLE_TRIP = """
t, n = unknown("t"), unknown("n")
k = unknown("k", whole=True)
again = event([(t, 0), (n, n + 1)], first=t - k**2 - 1 >= 0)


@theorem
def trips():
    return lasts(
        [(t, 1), (n, 0)],
        always=[],
        never_falls=[n >= 0, t >= 0],
        events=[again],
        so=[t <= k**2 + 1],
    )
"""


def test_a_whole_number_in_the_level_of_an_event_that_has_to_happen_is_fixed() -> None:
    data = written(WHOLE_TRIP)
    assert said(data)["trips"][:5] == [
        "k is a whole number",
        "t changes at the rate 1",
        "n changes at the rate 0",
        "k never changes",
        "at the first moment after the start at which t - k**2 - 1 >= 0, and at the first after "
        "each event, an event happens, and at no other: t becomes 0, n becomes n + 1",
    ]
    data["statements"][-1]["fixed"] = []
    assert why(data) == "trips: a whole number of a motion is fixed: it never changes"


def test_an_event_that_has_to_happen_takes_no_field_in_its_level() -> None:
    program = """
t, n, y = unknown("t"), unknown("n"), unknown("y")
F = field("F", "1", of=[y], order=1)
again = event([(t, 0), (n, n + 1)], first=t - F(n)**2 - 1 >= 0)


@theorem
def trips():
    return lasts([(t, 1), (n, 0)], always=[], never_falls=[n >= 0, t >= 0], events=[again])
"""
    assert refused(program) == (
        "the event 't -> 0, n -> 1 + n' has a field in what it makes or in when it happens, which "
        "is not taken yet; a field may be in the claims that it keeps"
    )


SAME_TRIP = """
t, n, L, C = unknown("t"), unknown("n"), unknown("L", above=0), unknown("C")
again = event([(t, 0), (n, n + 1)], first=t - L >= 0)


@theorem
def one_bound():
    return same_for_all(
        [(C, L + 1)],
        of=[L],
        show=lambda: lasts(
            [(t, 1), (n, 0)],
            always=[],
            never_falls=[n >= 0, t >= 0],
            events=[again],
            so=[t <= C],
        ),
    )
"""


def test_numbers_the_same_for_all_print_an_event_that_has_to_happen() -> None:
    assert said(written(SAME_TRIP))["one_bound"] == [
        "L never changes",
        "given: L > 0",
        "there is a number C, made of L alone, with which all that follows is so",
        "t changes at the rate 1",
        "n changes at the rate 0",
        "at the first moment after the start at which t - L >= 0, and at the first after each "
        "event, an event happens, and at no other: t becomes 0, n becomes n + 1",
        "if events pile up at a moment, nothing is said from that moment on",
        "at first: n >= 0 and t >= 0 and -t + L > 0",
        "so, from then on: n >= 0 and t >= 0 and -t + C >= 0",
    ]


def test_numbers_the_same_for_all_take_no_moment_of_so_about_them_alone() -> None:
    """`when=[C > 0]` with a bad C would make what follows said of no moment."""
    program = SAME_TRIP.replace("so=[t <= C],", "so=[t <= L + 1],\n            when=[C > 0],")
    assert refused(program) == (
        "'C > 0' is taken for true at every moment, at first, or at an event, and names a number "
        "and nothing that moves: say it in a `given` around `same_for_all`, where it is claimed "
        "and shown"
    )
    data = written(SAME_TRIP)
    inner = data["statements"][-1]["inner"]
    c = next(n for n, one in enumerate(data["statements"][-1]["atoms"]) if one.get("name") == "C")
    inner["when"] = [[">", [["1", [[c, 1]]]]]]
    assert why(data) == (
        "one_bound: what is taken for true at every moment, at first, or at an event names a "
        "number and nothing that moves: say it in `given`, where it is claimed and shown"
    )


PUSHED_TRIP = """
x, t, y, eps = unknown("x"), unknown("t"), unknown("y"), unknown("eps")
F = field("F", "1", of=[y], order=1)
again = event([(t, 0)], first=t - 1 >= 0)


@theorem
def pushed():
    with given(eps > 0):
        with everywhere([F(y)**2 <= eps**2], at=[y], example=[(F, 0)]):
            return lasts(
                [(x, -x + F(x)), (t, 1)],
                always=[4 * eps**2 - x**2 > 0],
                never_falls=[t >= 0],
                events=[again],
            )
"""


def test_the_checker_refuses_a_field_in_the_level_of_an_event_that_has_to_happen() -> None:
    """The level would need an argument of its own that it has no jump, as a field has none here.
    The file puts F(x) into the level of an event that the prover wrote without one."""
    data = written(PUSHED_TRIP)
    statement = data["statements"][-1]
    x = next(n for n, one in enumerate(statement["atoms"]) if one.get("name") == "x")
    [jet] = [
        n
        for n, one in enumerate(statement["atoms"])
        if "jet" in one and one["jet"]["arguments"][0][1] == [["1", [[x, 1]]]]
    ]
    [event] = statement["events"]
    event["first"] = [*event["first"], ["1", [[jet, 1]]]]
    assert why(data) == "pushed: a field is not in what an event makes, or in when it happens, yet"


WHEN_WHOLE = """
x, k = unknown("x"), unknown("k", whole=True)


@theorem
def it():
    return lasts([(x, 1)], [], never_falls=[x >= 0], so=[x + 1 >= 0], when=[x <= k])
"""


def test_a_whole_number_in_when_is_fixed() -> None:
    """The words say that k never changes. A file that takes it out of `fixed` is refused, as
    one that takes out a whole number that the claims speak of is."""
    data = written(WHEN_WHOLE)
    assert "k never changes" in said(data)["it"]
    statement = data["statements"][-1]
    k = next(i for i, one in enumerate(statement["atoms"]) if one.get("whole") == "k")
    statement["fixed"] = [one for one in statement["fixed"] if one != k]
    assert why(data) == "it: a whole number of a motion is fixed: it never changes"
