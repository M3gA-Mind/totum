"""Motion with events: what lasts through flights and jumps, and what has to be refused."""

from collections.abc import Iterator
from fractions import Fraction
from math import isqrt
from textwrap import dedent

import pytest

from totum import ChemError, Unknown, event, given, lasts, show, sqrt, unknown
from totum.checking.checker import check
from totum.checking.evidence import gather
from totum.prover import Event, nothing_given


@pytest.fixture(autouse=True)
def _inside_a_claim(request: pytest.FixtureRequest) -> Iterator[None]:
    """`given` and `lasts` are refused outside a claim, so each test is the body of one."""
    with gather("a test", request.function.__code__), nothing_given():
        yield


def _a_ball() -> tuple[Unknown, ...]:
    height, speed = unknown("x", "m"), unknown("v", "m/s")
    pull = unknown("g", "m/s^2", above=0)
    return height, speed, pull, unknown("top", "m"), unknown("e")


def test_a_ball_never_has_more_energy_than_at_the_start_through_any_number_of_bounces() -> None:
    height, speed, pull, top, spring = _a_ball()
    fall = [(height, speed), (speed, -pull)]
    bound = speed**2 + 2 * pull * height <= 2 * pull * top
    with given(spring >= 0, spring <= 1):
        bounce = event([(speed, -spring * speed)], when=[height == 0])
        assert lasts(fall, [], never_falls=[bound], throughout=[height >= 0], events=[bounce])
    with given(bound, height >= 0):
        assert show(height <= top)


def test_a_dropped_ball_never_rises_above_where_it_started() -> None:
    """In one piece: the flights, the bounces, and what the energy says about the height."""
    height, speed, pull, top, spring = _a_ball()
    fall = [(height, speed), (speed, -pull)]
    bound = speed**2 + 2 * pull * height <= 2 * pull * top
    floor = [height >= 0]
    with given(spring >= 0, spring <= 1):
        bounce = event([(speed, -spring * speed)], when=[height == 0])
        assert lasts(fall, [], [bound], floor, events=[bounce], so=[height <= top])
        with pytest.raises(ChemError, match=r"cannot show that '.*' follows at every moment: it"):
            lasts(fall, [], [bound], floor, events=[bounce], so=[2 * height <= top])


def test_one_ball_followed_exactly_obeys_what_was_shown() -> None:
    """Free fall in exact fractions, with no part of the prover: 12 bounces from 16 m."""
    pull, top, spring = Fraction(2), Fraction(16), Fraction(1, 2)
    height, speed, bounces = top, Fraction(0), 0
    while bounces < 12:
        # It lands when height + speed t - pull t^2 / 2 is 0. The numbers make every root exact.
        root = Fraction(isqrt(int((speed**2 + 2 * pull * height) * 4**bounces)), 2**bounces)
        assert root**2 == speed**2 + 2 * pull * height
        landing = (speed + root) / pull
        for part in range(9):
            time = landing * part / 8
            x, v = height + speed * time - pull * time**2 / 2, speed - pull * time
            assert x >= 0
            assert v**2 + 2 * pull * x <= 2 * pull * top
            assert x <= top
        assert x == 0
        height, speed, bounces = x, -spring * v, bounces + 1


def test_what_follows_is_not_what_has_to_be_true_at_the_start() -> None:
    result = check(
        "from totum import *\nx, p = unknown('x'), unknown('p', above=0)\n"
        "@theorem\ndef it():\n"
        "    return lasts([(x, 1)], [], never_falls=[x >= p], so=[x > 0, 2 * x >= p])\n"
    )
    assert result.problems == []
    [evidence] = result.evidence
    assert evidence.assumed == ["at the start: 'x - p >= 0'", "taken as fixed, having no rate: p"]


def test_what_only_an_event_uses_is_not_taken_as_fixed() -> None:
    """Each event is checked at its own moment, so what it uses may be another number each time."""
    result = check(
        "from totum import *\nx, v, k = unknown('x'), unknown('v'), unknown('k')\n"
        "@theorem\ndef it():\n"
        "    return lasts([(x, 0), (v, 0)], [], never_falls=[x >= 1], events=[event([(v, k)])])\n"
    )
    assert result.problems == []
    [evidence] = result.evidence
    assert evidence.assumed == ["at the start: '- 1 + x >= 0'"]


def test_what_follows_has_to_have_a_value_and_to_be_claims() -> None:
    x = unknown("x")
    with given(x > 0):
        part = 1 / x
    with pytest.raises(ChemError, match="may divide by zero, so say in `always` or `throughout`"):
        lasts([(x, 1)], [], never_falls=[x >= -1], so=[part * x == 1])
    with pytest.raises(ChemError, match="so takes comparisons"):
        lasts([(x, 1)], [], never_falls=[x >= -1], so=[x])
    with pytest.raises(ChemError, match="cannot show that 'x > 0' follows at every moment"):
        lasts([(x, 1)], [], never_falls=[x >= -1], so=[x > 0])


def test_what_follows_helps_to_show_what_an_event_keeps() -> None:
    x, y = unknown("x"), unknown("y")
    still = [(x, 0), (y, 0)]
    bound = x**2 + y**2 <= 1
    turn = event([(x, y), (y, -x)])
    assert lasts(still, [], never_falls=[bound], events=[turn], so=[x <= 1, y <= 1])


def test_a_bounce_that_adds_speed_is_refused_with_a_case() -> None:
    height, speed, pull, top, _ = _a_ball()
    fall = [(height, speed), (speed, -pull)]
    bound = speed**2 + 2 * pull * height <= 2 * pull * top
    harder = event([(speed, -2 * speed)], when=[height == 0])
    with pytest.raises(
        ChemError,
        match="is not kept by the event 'v -> - 2 v': it fails if the event happens at x = 0",
    ):
        lasts(fall, [], never_falls=[bound], throughout=[height >= 0], events=[harder])


def test_what_the_flight_keeps_and_the_event_breaks_is_refused() -> None:
    x, least = unknown("x"), unknown("p", above=0)
    rise = [(x, 1)]
    assert lasts(rise, always=[x > 0], never_falls=[x >= least], events=[event([(x, 2 * x)])])
    with pytest.raises(ChemError, match="'x > 0' is not kept by the event 'x -> - 1 \\+ x'"):
        lasts(rise, always=[x > 0], never_falls=[x >= least], events=[event([(x, x - 1)])])


def test_what_the_event_keeps_and_the_flight_breaks_is_refused() -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="cannot show that '- 1 \\+ x >= 0' does not fall"):
        lasts([(x, -1)], [], never_falls=[x >= 1], events=[event([(x, 2 * x)])])


def test_when_it_happens_helps_that_event_only() -> None:
    x = unknown("x")
    low, high = event([(x, x + 1)], when=[x <= 1]), event([(x, x + 1)])
    assert lasts([(x, 0)], [], never_falls=[x <= 2], events=[low])
    with pytest.raises(ChemError, match="it fails if the event happens at x = "):
        lasts([(x, 0)], [], never_falls=[x <= 2], events=[low, high])


def test_several_events_all_have_to_keep_it() -> None:
    x, y = unknown("x"), unknown("y")
    still = [(x, 0), (y, 0)]
    swap = event([(x, y), (y, x)])
    grow = event([(x, x + y)], when=[y >= 0])
    assert lasts(still, [], never_falls=[x >= 1, y >= 1], events=[swap, grow])
    shrink = event([(x, x - y)], when=[y >= 0])
    with pytest.raises(ChemError, match="is not kept by the event 'x -> x - y'"):
        lasts(still, [], never_falls=[x >= 1, y >= 1], events=[swap, grow, shrink])


def test_all_steps_of_an_event_happen_at_once() -> None:
    x, y = unknown("x"), unknown("y")
    swap = event([(x, y), (y, x)])
    assert lasts([(x, 0), (y, 0)], [], never_falls=[x + y >= 1, x * y >= 0], events=[swap])
    with pytest.raises(ChemError, match="is not kept by the event"):
        lasts([(x, 0), (y, 0)], [], never_falls=[x >= y], events=[swap])


def test_what_jumps_needs_a_rate() -> None:
    """Without one, what is given about it would be used as if it never changed."""
    x, count = unknown("x"), unknown("n", above=0)
    tick = event([(count, count - 1)])
    with pytest.raises(ChemError, match="n jumps at an event, so give it a rate, as in \\(n, 0\\)"):
        lasts([(x, 1)], [], never_falls=[count >= 0], events=[tick])
    with pytest.raises(ChemError, match="'n >= 0' is not kept by the event"):
        lasts([(x, 1), (count, 0)], [], never_falls=[count >= 0], events=[tick])


def test_what_is_given_about_what_jumps_is_not_used() -> None:
    count = unknown("n")
    with given(count <= 5), pytest.raises(ChemError, match="is not kept by the event"):
        lasts([(count, 0)], [], never_falls=[count <= 6], events=[event([(count, count + 1)])])


def test_an_event_that_can_never_happen_is_refused() -> None:
    x = unknown("x")
    never = event([(x, 5)], when=[x <= -1])
    with pytest.raises(ChemError, match="no state was found in which the event 'x -> 5' can"):
        lasts([(x, 1)], [], never_falls=[x >= 0], events=[never])
    edge = event([(x, 5)], when=[x == 1])
    with pytest.raises(ChemError, match="no state was found in which the event"):
        lasts([(x, 1)], [], never_falls=[x >= 0], throughout=[x > 1], events=[edge])


def test_an_event_that_leaves_what_holds_throughout_is_refused() -> None:
    """Then nothing could follow it, and it would keep any claim at all."""
    x = unknown("x")
    sink = event([(x, x - 1)], when=[x <= 0])
    with pytest.raises(ChemError, match="no state was found from which the event 'x -> - 1 \\+ x'"):
        lasts([(x, 0)], [], never_falls=[x <= 7], throughout=[x >= 0], events=[sink])


def test_an_event_can_name_a_state_in_which_it_happens() -> None:
    x = unknown("x")
    odd = event([(x, x)], when=[x == 7], example=[x == 7])
    assert lasts([(x, 0)], [], never_falls=[x >= 0], events=[odd])
    wrong = event([(x, x)], when=[x == 7], example=[x == 8])
    with pytest.raises(ChemError, match="no state was found in which the event"):
        lasts([(x, 0)], [], never_falls=[x >= 0], events=[wrong])


def test_a_jump_that_may_have_no_value_is_refused() -> None:
    x, y = unknown("x"), unknown("y")
    with given(x > 0):
        part = 1 / x
    still = [(x, 0), (y, 0)]
    with pytest.raises(ChemError, match="y may have no value after the event"):
        lasts(still, [], never_falls=[x >= -1], events=[event([(y, part)])])
    assert lasts(still, [], never_falls=[x >= 1], events=[event([(y, part)])])


def test_what_lasts_has_a_value_after_the_event() -> None:
    x = unknown("x")
    with given(x >= 1):
        part = 1 / x
    down = event([(x, x - 1)])
    with pytest.raises(ChemError, match="may have no value after the event 'x -> - 1 \\+ x'"):
        lasts([(x, 0)], [], never_falls=[part >= 0], throughout=[x >= 1], events=[down])


def test_a_jump_keeps_the_unit() -> None:
    height, speed, *_ = _a_ball()
    with pytest.raises(ChemError, match="v would change its unit at an event"):
        lasts(
            [(height, speed), (speed, 0)],
            [],
            never_falls=[speed >= 0],
            events=[event([(speed, height)])],
        )


def test_an_event_is_made_of_steps_and_claims() -> None:
    x = unknown("x")
    assert isinstance(event([(x, 0)]), Event)
    with pytest.raises(ChemError, match="say what the event does"):
        event([])
    with pytest.raises(ChemError, match="`steps` takes pairs"):
        event([x])
    with pytest.raises(ChemError, match="when takes comparisons"):
        event([(x, 0)], when=[x])
    with pytest.raises(ChemError, match="`events` takes what `event` makes, not"):
        lasts([(x, 1)], [], never_falls=[x >= 0], events=[[(x, 0)]])


def test_nothing_stays_given_after_events() -> None:
    x = unknown("x")
    assert lasts([(x, 1)], [], never_falls=[x >= 1], events=[event([(x, x + 1)], when=[x <= 9])])
    with pytest.raises(ChemError, match="does not hold in every case"):
        bool(x >= 1)
    with pytest.raises(ChemError, match="is not kept by the event"):
        lasts([(x, 1)], [], never_falls=[x >= 1], events=[event([(x, x - 1)], when=[x <= 9])])
    with pytest.raises(ChemError, match="does not hold in every case"):
        bool(x <= 9)


def test_the_evidence_names_when_each_event_is_assumed_to_happen() -> None:
    program = dedent(
        """
        from totum import *
        x, v = unknown("x"), unknown("v")
        turn = event([(v, -v)], when=[x == 0])


        @theorem
        def it_stays_slow():
            return lasts([(x, v), (v, 0)], [], never_falls=[v**2 <= 1], events=[turn])
        """
    )
    result = check(program)
    assert result.problems == []
    [evidence] = result.evidence
    assert evidence.assumed == [
        "at the start: '1 - v^2 >= 0'",
        "just before the event 'v -> - v': 'x == 0'",
    ]


def test_when_an_event_happens_has_to_have_a_value() -> None:
    x = unknown("x")
    with given(x > 0):
        part = 1 / x
    odd = event([(x, x + 1)], when=[part >= 1])
    with pytest.raises(ChemError, match=r"may divide by zero just before the event 'x -> 1 \+ x'"):
        lasts([(x, 0)], [], never_falls=[x >= -1], events=[odd])
    assert lasts([(x, 0)], [], never_falls=[x >= 1], events=[odd])


def test_a_root_that_lasts_has_a_value_after_the_event() -> None:
    x = unknown("x")
    with given(x >= 0):
        root = sqrt(x)
    down = event([(x, x - 2)])
    with pytest.raises(ChemError, match=r"may have no value after the event 'x -> - 2 \+ x'"):
        lasts([(x, 0)], [], never_falls=[root >= 0], throughout=[x >= 1], events=[down])
    assert lasts(
        [(x, 0)], [], never_falls=[root >= 0], throughout=[x >= 1], events=[event([(x, x + 2)])]
    )


def test_what_is_not_kept_is_refused_also_when_no_case_is_found() -> None:
    """It fails only near x = 4, which is not among the cases that are tried."""
    x, z = unknown("x"), unknown("z")
    narrow = event([(z, (x - 4) ** 2 - Fraction(1, 100))])
    with pytest.raises(ChemError, match=r"is not kept by the event 'z -> .*', or that cannot be"):
        lasts([(x, 0), (z, 0)], [], never_falls=[z >= 0], events=[narrow])
    with pytest.raises(ChemError, match=r"cannot show that '.*' follows at every moment$"):
        lasts([(x, 0), (z, 0)], [], never_falls=[z >= 0], so=[(x - 4) ** 2 >= Fraction(1, 100)])
