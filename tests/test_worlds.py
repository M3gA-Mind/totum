"""Worlds: state that moves along a clock, in both directions."""

from collections.abc import Callable
from fractions import Fraction
from typing import Any

import pytest

from totum import (
    Amplitude,
    ChemError,
    Rule,
    Thing,
    World,
    agrees,
    amplitude,
    cos,
    exact,
    measured,
    quantity,
    rule,
    source,
    thing,
    turn,
    world,
)
from totum.checking.checker import check
from totum.cli import main
from totum.numbers.units import middle

MS = quantity("1 ms")
HEAD = """from totum import *
@rule(reverses=True)
def grows(w):
    "Steady growth."
    return {"plant": {"height": quantity("1 m/s")}}
start = world().add("plant", thing("plant", height=quantity("1 m"))).let(grows)
"""


@rule(reverses=True)
def swings(w: World) -> dict[str, dict[str, Any]]:
    """A weight on a spring."""
    bob = w.bob
    return {"bob": {"place": bob.speed, "speed": -bob.place * quantity("40 s^-2")}}


@rule
def cools(w: World) -> dict[str, dict[str, Any]]:
    """A cup loses heat faster the hotter it is."""
    return {"cup": {"heat": -w.cup.heat / quantity("1 s")}}


BOB = thing("bob", place=quantity("1 m"), speed=quantity("0 m/s"), colour="red")


def swinging() -> World:
    return world().add("bob", BOB).let(swings)


def a_rule(rates: Any, reverses: bool = False) -> Rule:
    return Rule("odd", "A rule for a test.", lambda w: rates, reverses)


def test_an_empty_world_starts_at_zero_and_ticks_in_milliseconds() -> None:
    assert world().time == quantity("0 s")
    assert world().tick == MS
    assert str(world()) == "world at 0 s: empty"
    assert world().after(quantity("3 ms")).time == quantity("3 ms")


def test_nothing_changes_a_world_that_was_moved_or_added_to() -> None:
    start = swinging()
    start.after(5 * MS)
    start.add("other", thing("other"))
    assert start.time == quantity("0 s")
    assert list(start.things) == ["bob"]
    assert start.bob == BOB


def test_going_back_gives_exactly_the_state_that_was_there() -> None:
    start = swinging()
    early, late = start.after(100 * MS), start.after(300 * MS)
    assert late.before(200 * MS) == early
    assert late.at(quantity("0 s")) == start
    assert late.at(quantity("0 s")).bob == BOB


def test_every_path_to_a_moment_gives_the_same_state() -> None:
    """Also across the states that a world remembers, 64 ticks apart."""
    straight = swinging().after(150 * MS)
    stops = swinging()
    for ticks in (1, 62, 1, 1, 63, 22):
        stops = stops.after(ticks * MS)
    assert stops == straight
    assert stops.after(50 * MS).before(50 * MS) == straight


def test_the_past_before_the_start_leads_back_to_it() -> None:
    start = swinging()
    past = start.before(130 * MS)
    assert past.time == -130 * MS
    assert past.after(130 * MS) == start
    assert past.after(30 * MS) == start.before(100 * MS)
    # A spring looks the same in both directions of time.
    assert abs(past.bob.place - start.after(130 * MS).bob.place) < quantity("1e-15 m")


def test_a_rule_that_does_not_reverse_has_no_past_before_the_start() -> None:
    cup = world().add("cup", thing("cup", heat=quantity("1 J"))).let(cools)
    warm = cup.after(10 * MS)
    assert warm.before(10 * MS) == cup
    with pytest.raises(ChemError, match=r"before the start at 0 s: rule 'cools' does not say"):
        warm.before(11 * MS)


def test_a_tick_back_that_does_not_lead_forward_again_is_caught() -> None:
    """Nobody has to trust `reverses`. In one tick this cup loses two thirds of its heat, which is
    too coarse to follow either way. A thousandth of that tick is fine enough.
    """
    claims_too_much = Rule("cools", "Heat leaves.", cools.rates, reverses=True)
    cup = world(quantity("1 s")).add("cup", thing("cup", heat=quantity("1 J")))
    cup = cup.let(claims_too_much)
    with pytest.raises(
        ChemError, match=r"does not return 'cup\.heat' to where it was; try a finer"
    ):
        cup.before(quantity("1 s"))
    assert cup.finer(1000).before(quantity("10 ms")).cup.heat > quantity("1 J")


def test_a_thing_added_midway_is_not_in_the_past() -> None:
    later = swinging().after(10 * MS).add("cup", thing("cup", heat=quantity("1 J"))).let(cools)
    assert list(later.after(5 * MS).things) == ["bob", "cup"]
    before = later.after(5 * MS).before(6 * MS)
    assert before == swinging().after(9 * MS)
    assert list(before.things) == ["bob"]


def test_rates_add_up_in_any_order() -> None:
    def push(size: str) -> Rule:
        return a_rule({"box": {"at": (quantity(size), quantity("1 m/s"))}})

    box = world().add("box", thing("box", at=(quantity("0 m"), quantity("0 m"))))
    one, two = push("3 m/s"), push("-1 m/s")
    for both in (box.let(one, two), box.let(two, one), box.let(two).let(one)):
        assert both.after(quantity("1 s")).box.at == (quantity("2 m"), quantity("2 m"))


def test_a_rule_can_ask_for_the_time() -> None:
    """The middle of a tick counts too, so a rate that grows evenly is followed exactly."""

    @rule
    def hastens(w: World) -> dict[str, dict[str, Any]]:
        """Twice the time."""
        return {"x": {"n": 2 * w.time / quantity("1 s^2")}}

    last = world().add("x", thing("x", n=exact(0))).let(hastens).after(quantity("500 ms"))
    assert last.x.n == Fraction(1, 4)


def test_another_tick_can_be_chosen() -> None:
    fast = world(quantity("1 fs"))
    assert fast.after(quantity("7 fs")).time == quantity("7 fs")
    with pytest.raises(ChemError, match="falls between two ticks"):
        fast.after(quantity("7.5 fs"))


def test_a_finer_tick_comes_closer() -> None:
    """Half the tick leaves about a sixteenth of the error."""

    def off(parts: int) -> Any:
        found = swinging_coarsely().finer(parts).after(quantity("200 ms")).bob
        best = swinging().after(quantity("200 ms")).bob
        return abs(found.place - best.place)

    def swinging_coarsely() -> World:
        return world(quantity("40 ms")).add("bob", BOB).let(swings)

    assert 12 < off(1) / off(2) < 20


def test_a_finer_world_remembers_its_past() -> None:
    later = swinging().after(10 * MS).finer(4)
    assert later.tick == quantity("0.25 ms")
    assert later.time == 10 * MS
    assert later.before(1 * MS) == swinging().after(9 * MS)


def test_a_measured_start_is_still_measured_later() -> None:
    warm = measured("2.00(1) J", source("test-worlds-a-test", "A test"))
    cup = world().add("cup", thing("cup", heat=warm)).let(cools).after(2 * MS)
    assert cup.cup.heat.measured


@pytest.mark.parametrize(
    ("go", "message"),
    [
        (lambda w: w.after(quantity("1.5 ms")), "so ask for 0.001 s or 0.002 s"),
        (lambda w: w.after(quantity("1 m")), "1 m is not a time"),
        (lambda w: w.after(5), "5 is not a time"),
        (lambda w: w.after(-1 * MS), "use `after` for later and `before` for earlier"),
        (
            lambda w: w.after(measured("1.0(1) s", source("test-worlds-a-watch", "A watch"))),
            "needs an exact time",
        ),
        (lambda w: w.finer(0), "cut into 1, 2, 3"),
        (lambda w: w.add("bob", BOB), "there already is a 'bob'"),
        (lambda w: w.add("after", BOB), "'after' cannot name a thing"),
        (lambda w: w.add("two words", BOB), "cannot name a thing"),
        (lambda w: w.add("cup", 3), "'cup' must be a thing"),
        (lambda w: w.let(swings), "'swings' already acts here, and would count twice"),
        (lambda w: w.let(lambda w: {}), "mark the function with @rule"),
        (lambda w: w.cat, "there is no 'cat' in this world, only: bob"),
        (lambda w: world(quantity("0 s")), "longer than nothing"),
        (lambda w: world(quantity("1 m")), "a tick must be a time"),
    ],
)
def test_rejects_what_makes_no_sense(go: Callable[[World], Any], message: str) -> None:
    with pytest.raises(ChemError, match=message):
        go(swinging())


@pytest.mark.parametrize(
    ("rates", "message"),
    [
        (None, "rule 'odd' must return rates"),
        ({"cat": {}}, "changes 'cat', which is not in this world"),
        ({"bob": 3}, "must give 'bob' a rate for each property"),
        ({"bob": {"weight": 1}}, r"changes 'bob\.weight', which it does not have"),
        ({"bob": {"place": quantity("1 m")}}, "that is not the same per time"),
        ({"bob": {"place": 0.5}}, "rounded float"),
        ({"bob": {"place": "up"}}, "not a number or quantity"),
        ({"bob": {"parts": (quantity("1 m/s"),)}}, "has 2 parts, so its rate needs as many"),
    ],
)
def test_rejects_rates_that_do_not_fit(rates: Any, message: str) -> None:
    bob = thing("bob", place=quantity("1 m"), parts=(quantity("1 m"), quantity("2 m")))
    with pytest.raises(ChemError, match=message):
        world().add("bob", bob).let(a_rule(rates)).after(MS)


def test_rejects_a_rule_that_changes_other_things_within_a_tick() -> None:
    rates = {"bob": {"place": quantity("1 m/s")}}
    fickle = Rule("fickle", "Odd.", lambda w: rates if w.time == 0 * MS else {})
    with pytest.raises(ChemError, match="the same properties all through a tick"):
        world().add("bob", BOB).let(fickle).after(MS)


def test_rejects_a_rule_without_a_docstring() -> None:
    with pytest.raises(ChemError, match="needs a docstring"):

        @rule
        def silent(w: World) -> dict[str, dict[str, Any]]:
            return {}


class Grid:
    """A value with arithmetic of its own, as a grid of numbers has."""

    def __init__(self, n: Fraction) -> None:
        self.n = n

    def __add__(self, other: Grid) -> Grid:
        return Grid(self.n + other.n)

    def __mul__(self, by: Any) -> Grid:
        return Grid(self.n * (by if isinstance(by, int | Fraction) else by.value))


def test_a_value_can_bring_its_own_arithmetic_but_then_has_no_past() -> None:
    sea = thing("sea", level=Grid(Fraction(1)))
    rises = a_rule({"sea": {"level": Grid(Fraction(2))}}, reverses=True)
    start = world().add("sea", sea).let(rises)
    assert start.after(quantity("1 s")).sea.level.n == 3
    with pytest.raises(ChemError, match=r"nothing can check that 'sea\.level' returns"):
        start.before(MS)


@pytest.mark.parametrize(
    ("claim", "expected"),
    [
        ("start.plant.height == quantity('1 m')", False),
        ("start.after(quantity('1 s')).plant.height == quantity('2 m')", True),
        ("start.before(quantity('1 s')).plant.height == quantity('0 m')", True),
        ("start.after(quantity('1 s')).finer(2).plant.height == quantity('2 m')", True),
        ("start.after(quantity('1 s')).before(quantity('1 s')) == start", False),
    ],
)
def test_a_claim_about_a_world_that_moved_says_so(claim: str, expected: bool) -> None:
    result = check(f"{HEAD}assert {claim}\n")
    assert result.ok, result.problems
    [evidence] = result.evidence
    assert evidence.steps is expected
    assert ("steps in time" in str(evidence)) is expected


def test_the_command_counts_claims_that_rest_on_steps(
    tmp_path: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    file = tmp_path / "grow.totum.py"
    file.write_text(f"{HEAD}assert start.after(quantity('1 s')).plant.height > quantity('1 m')\n")
    assert main([str(file)]) == 0
    assert "resting 1 on steps in time" in capsys.readouterr().out


def test_the_middle_of_a_number_needs_a_number() -> None:
    assert middle(3) == Fraction(3)
    with pytest.raises(ChemError, match="not an exact number"):
        middle("3")  # type: ignore[arg-type]


def test_things_keep_what_no_rule_changes() -> None:
    later = swinging().after(MS).bob
    assert isinstance(later, Thing)
    assert (later.name, later.colour) == ("bob", "red")


HZ = quantity("1000 Hz")
I_UNIT = turn(Fraction(1, 4))


@rule(reverses=True)
def trades(w: World) -> dict[str, dict[str, Any]]:
    """Schrodinger's equation for two linked states: each feeds the other, a quarter turn behind."""
    state = w.spin.state
    return {
        "spin": {"state": {"up": state["down"] * -I_UNIT * HZ, "down": state["up"] * -I_UNIT * HZ}}
    }


@pytest.mark.parametrize("one", [1, amplitude(1), turn(0), turn(Fraction(1, 8))])
def test_a_quantum_state_moves_and_goes_back(one: Any) -> None:
    """The chance to stay is cos^2 of the angle, and going back undoes it."""
    start = world(MS / 10).add("spin", thing("spin", state={"up": one, "down": 0})).let(trades)
    state = start.after(3 * MS).spin.state
    assert abs(state["up"].probability - cos(3) ** 2) < exact("1e-5")
    assert abs(state["up"].probability + state["down"].probability - 1) < exact("1e-5")
    past = start.before(3 * MS).spin.state
    assert abs(past["up"].probability - cos(3) ** 2) < exact("1e-5")
    assert start.before(MS).after(MS).spin.state["up"] is not None


def test_a_moving_amplitude_drops_its_bound_like_any_number() -> None:
    uncertain = amplitude(measured("1.000(1)", source("test-worlds-a-lab", "A lab")))
    start = world(MS / 10).add("spin", thing("spin", state={"up": uncertain, "down": 0}))
    found = start.let(trades).after(MS).spin.state["up"]
    assert isinstance(found, Amplitude)
    assert found.re.ball is None and found.im.ball is None and found.re.measured


@pytest.mark.parametrize(
    ("rate", "message"),
    [
        ({"up": I_UNIT * HZ}, "needs a rate for each of: up, down"),
        ((I_UNIT * HZ, 0 * HZ), "needs a rate for each of: up, down"),
        ({"up": I_UNIT, "down": 0 * HZ}, "not the same per time"),
        ({"up": "fast", "down": 0 * HZ}, "not a number or quantity"),
    ],
)
def test_rejects_rates_that_do_not_fit_a_quantum_state(rate: Any, message: str) -> None:
    odd = a_rule({"spin": {"state": rate}})
    start = world().add("spin", thing("spin", state={"up": amplitude(1), "down": amplitude(0)}))
    with pytest.raises(ChemError, match=message):
        start.let(odd).after(MS)


def test_amplitudes_may_stand_alone_or_in_a_row() -> None:
    @rule(reverses=True)
    def turns(w: World) -> dict[str, dict[str, Any]]:
        """Each of a row of amplitudes goes round at its own pace."""
        hand, row = w.clock.hand, w.clock.row
        return {"clock": {"hand": hand * I_UNIT * HZ, "row": (row[0] * I_UNIT * HZ, row[1] * HZ)}}

    clock = thing("clock", hand=amplitude(1), row=(turn(0), exact(0)))
    later = world(MS / 10).add("clock", clock).let(turns).after(MS)
    assert abs(later.clock.hand.re - cos(1)) < exact("1e-6")
    assert later.clock.row[0] == later.clock.hand
    assert agrees(later.clock.row[1], 0)
