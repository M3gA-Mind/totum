"""What shrinks in proportion to itself never reaches zero, and what reaches zero is refused."""

import json
from collections.abc import Iterator

import pytest

from totum import ChemError, certificates, given, lasts, sqrt, unknown
from totum.checking.checker import check
from totum.checking.evidence import gather
from totum.prover import nothing_given
from totum.prover.witness.book import Book


@pytest.fixture(autouse=True)
def _inside_a_claim(request: pytest.FixtureRequest) -> Iterator[None]:
    """`lasts` is refused outside a claim, so each test is the body of one."""
    with gather("a test", request.function.__code__), nothing_given():
        yield


def test_no_reactant_of_a_reaction_runs_out() -> None:
    """A + B -> C by mass action, for every rate constant and every amount at the start."""
    a, b, c = unknown("a", "mol/L"), unknown("b", "mol/L"), unknown("c", "mol/L")
    k = unknown("k", "L/mol/s", above=0)
    flow = k * a * b
    rates = [(a, -flow), (b, -flow), (c, flow)]
    assert lasts(rates, always=[a > 0, b > 0], never_falls=[c >= 0])


def test_no_part_of_an_epidemic_goes_below_zero() -> None:
    """The SIR model: who can catch it, who has it, and who is over it."""
    s, i, r = unknown("S"), unknown("I"), unknown("R")
    beta, gamma = unknown("beta", above=0), unknown("gamma", above=0)
    rates = [(s, -beta * s * i), (i, beta * s * i - gamma * i), (r, gamma * i)]
    assert lasts(rates, always=[s > 0, i > 0], never_falls=[r >= 0])


def test_what_decays_in_proportion_to_itself_never_reaches_zero() -> None:
    x = unknown("x")
    assert lasts([(x, -x)], always=[x > 0])
    assert lasts([(x, x)], always=[x > 0])
    assert lasts([(x, -(x**2))], always=[x > 0])
    assert lasts([(x, -3 * x)], always=[2 * x > 0])


def test_what_reaches_zero_is_refused_with_its_change_there() -> None:
    """x' = -x - 1 reaches zero, as it falls by at least 1 each second."""
    x = unknown("x")
    with pytest.raises(
        ChemError,
        match=r"cannot show that 'x > 0' lasts: its change is x times a share, plus - 1, which may",
    ):
        lasts([(x, -x - 1)], always=[x > 0])


def test_a_root_that_drains_a_quantity_is_refused() -> None:
    """x' = -sqrt(x) empties x in a finite time, though its change is 0 where x is."""
    x = unknown("x")
    with given(x >= 0):
        root = sqrt(x)
    with pytest.raises(ChemError, match="cannot show that 'x > 0' lasts"):
        lasts([(x, -root)], always=[x > 0])


def test_a_share_with_no_value_at_zero_is_refused() -> None:
    """x' = -x / x^2 is -1 / x, which empties x in a finite time."""
    x = unknown("x")
    with given(x > 0):
        rate = -x / x**2
    with pytest.raises(ChemError, match="a share that may have no value where x is 0"):
        lasts([(x, rate)], always=[x > 0])


def test_a_share_with_a_value_at_zero_is_kept() -> None:
    """Michaelis and Menten: an enzyme uses up its substrate, and never all of it."""
    s, v = unknown("s", "mol/L"), unknown("v", "mol/L/s", above=0)
    half = unknown("K", "mol/L", above=0)
    with given(s >= 0):
        rate = -v * s / (half + s)
    assert lasts([(s, rate)], always=[s > 0])


def test_what_comes_in_may_rest_on_other_claims() -> None:
    """A and B turn into each other. What comes into A is from B, and is not below zero."""
    a, b = unknown("a"), unknown("b")
    there, back = unknown("k1", above=0), unknown("k2", above=0)
    rates = [(a, -there * a + back * b), (b, there * a - back * b)]
    assert lasts(rates, always=[a > 0, b > 0])
    with pytest.raises(
        ChemError,
        match="cannot show that 'a > 0' lasts: its change is a times a share, plus b k2, which may",
    ):
        lasts(rates, always=[a > 0], throughout=[b >= -1])


def test_a_share_that_may_grow_without_bound_is_taken_as_fixed() -> None:
    """v = (1 - t)^2 obeys v' = -d v with d = 2 / (1 - t), and is 0 at 1 s, where d may be 0.

    So with a d that may be any number at each moment, v does not stay above 0. With a d that is
    fixed, or that has a rate and so changes without a jump, it does.
    """
    alone, beside, rated = _assumed(
        "lasts([(v, -d * v)], always=[v > 0], throughout=[d >= 0])",
        "lasts([(v, -d * (v - r)), (r, 0)], always=[v - r > 0], throughout=[d >= 0])",
        "lasts([(v, -d * v), (d, r)], always=[v > 0], throughout=[d >= 0])",
    )
    assert "taken as fixed, having no rate: d" in alone
    assert "taken as fixed, having no rate: d" in beside
    assert not any("fixed" in one for one in rated)


def test_what_only_adds_to_a_quantity_may_be_any_number_at_each_moment() -> None:
    """What comes in is in the rest, and not in the share, so nothing has to bound it."""
    [assumed] = _assumed("lasts([(v, r - v)], always=[v > 0], throughout=[r >= 0])")
    assert not any("fixed" in one for one in assumed)


def _assumed(*claims: str) -> list[list[str]]:
    """What each of these rests on, as `--evidence` lists it."""
    source = 'from totum import *\nv, d, r = unknown("v"), unknown("d"), unknown("r")\n'
    for number, claim in enumerate(claims):
        source += f"@theorem\ndef it_{number}():\n    return {claim}\n"
    result = check(source)
    assert not result.problems
    return [one.evidence.assumed for one in result.theorems]


def test_coffee_never_gets_colder_than_the_room() -> None:
    """Newton's law of cooling: the gap closes in proportion to itself, and never closes."""
    hot, room = unknown("T", "K"), unknown("room", "K")
    k = unknown("k", "s^-1", above=0)
    assert lasts([(hot, -k * (hot - room))], always=[hot - room > 0])
    assert lasts([(hot, -k * (hot - room))], always=[hot > room])


def test_a_gap_between_two_that_move_is_kept() -> None:
    """Two tanks that drain at one rate, and two halves that a membrane joins."""
    a, b = unknown("a"), unknown("b")
    k = unknown("k", above=0)
    assert lasts([(a, -k * a), (b, -k * b)], always=[a - b > 0])
    assert lasts([(a, -k * (a - b)), (b, k * (a - b))], always=[a - b > 0])


def test_the_share_may_be_any_polynomial() -> None:
    """x - y shrinks at z times itself, and z is another number at each moment."""
    x, y, z = unknown("x"), unknown("y"), unknown("z")
    assert lasts([(x, -z * (x - y)), (y, 0), (z, 1)], always=[x - y > 0])
    assert lasts([(x, -(z**2) * (x - y) + z**2), (y, 0), (z, 1)], always=[x - y > 0])


def test_what_comes_in_may_keep_a_gap_open() -> None:
    """A heater that gives at least nothing, and the gap that it keeps."""
    hot, room = unknown("T", "K"), unknown("room", "K")
    k, heat = unknown("k", "s^-1", above=0), unknown("q", "K/s", above=0)
    assert lasts([(hot, -k * (hot - room) + heat)], always=[hot - room > 0])


def test_a_gap_that_closes_is_refused_with_a_case() -> None:
    """Cooled towards zero, and not towards the room, the coffee does get colder than the room."""
    hot, room = unknown("T", "K"), unknown("room", "K")
    k = unknown("k", "s^-1", above=0)
    with pytest.raises(
        ChemError,
        match=r"cannot show that 'T - room > 0' lasts: where 'T - room' is 0, its change can "
        r"be below zero, as for ",
    ):
        lasts([(hot, -k * hot)], always=[hot - room > 0], throughout=[room > 0])
    cooler = unknown("q", "K/s", above=0)
    with pytest.raises(ChemError, match="its change can be below zero"):
        lasts([(hot, -k * (hot - room) - cooler)], always=[hot - room > 0])


def test_a_gap_that_a_division_closes_is_refused() -> None:
    """x - y changes at -1 / (x - y) times itself, which has no value where the gap is 0."""
    x, y = unknown("x"), unknown("y")
    with given(x - y > 0):
        rate = -(x - y) / (x - y) ** 2
    with pytest.raises(ChemError, match="cannot show that 'x - y > 0' lasts"):
        lasts([(x, rate), (y, 0)], always=[x - y > 0])


def test_staying_above_zero_assumes_nothing_new() -> None:
    result = check(
        "from totum import *\nx = unknown('x')\n"
        "@theorem\ndef it():\n"
        "    return lasts([(x, -x)], always=[x > 0])\n"
    )
    assert result.problems == []
    [evidence] = result.evidence
    assert evidence.assumed == ["at the start: 'x > 0'"]


def test_a_share_may_rest_on_another_claim_that_lasts() -> None:
    """x' = x / y has a share 1 / y, which has a value once y > 0 is known to last."""
    x, y = unknown("x"), unknown("y")
    with given(y > 0):
        rate = x / y
    assert lasts([(x, rate), (y, 0)], always=[x > 0, y > 0])
    with pytest.raises(
        ChemError, match="; nor that 'y > 0' lasts: its change is y times a share, plus - 1"
    ):
        lasts([(x, rate), (y, -1)], always=[x > 0, y > 0])


def test_a_root_may_be_part_of_the_share() -> None:
    """x' = -x^(3/2) is x times -sqrt(x), which has a value at 0, so x never reaches it."""
    x = unknown("x")
    with given(x >= 0):
        rate = -(sqrt(x) ** 3)
    assert lasts([(x, rate)], always=[x > 0])


# --- What a rate divides by, for who asks. ---

ENDS = """
from totum import *
x, y, v = unknown("x"), unknown("y"), unknown("v")
g = unknown("g")


@theorem
def it():
    with given(x > 0, y > 0):
        return lasts({claim})
"""


@pytest.mark.parametrize(
    "claim",
    [
        "[(x, -1 / x)], always=[x > 0], using=[x != 0]",
        "[(x, v), (v, -g / x**2)], always=[x > 0], using=[x != 0]",
        "[(x, x / y), (y, -1)], always=[x > 0, y > 0], using=[y != 0]",
        "[(x, -1 / x), (y, 0)], always=[x > 0], never_falls=[y >= 1], using=[x != 0]",
        "[(x, 0), (y, -y / sqrt(x))], always=[y > 0], using=[sqrt(x) != 0]",
        "[(x, -1), (y, -y / sqrt(x))], always=[x > 0, y > 0], using=[sqrt(x) != 0]",
        # A rate is taken as it is written, and printed so: x y (1 / x) has no value where x is 0.
        "[(x, -1), (y, x * y / x)], always=[x > 0], using=[x != 0]",
    ],
)
def test_what_a_rate_divides_by_stays_above_zero_for_who_asks(claim: str) -> None:
    """The motion ends before it gets to zero. The second checker follows each proof by itself."""
    result = check(ENDS.format(claim=claim), "ends.totum.py")
    assert result.problems == []
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    assert certificates.check(json.loads(json.dumps(book.data()))).problems == []
    [evidence] = result.evidence
    assert any("the motion ends before '" in one for one in evidence.assumed)
    asked = claim[: claim.index(", using=")]
    assert len(check(ENDS.format(claim=asked), "ends.totum.py").problems) == 1


@pytest.mark.parametrize(
    "claim",
    [
        # Nothing divides by x here, so it gets to zero and goes on.
        "[(x, -1)], always=[x > 0], using=[x != 0]",
        "[(x, -1), (y, 1 / y)], always=[x > 0], using=[x != 0]",
        # Nor here, however it is written.
        "[(x, -1), (y, 0 / x)], always=[x > 0], using=[x != 0]",
        "[(x, -1), (y, (x - x) / x)], always=[x > 0], using=[x != 0]",
        "[(x, -sqrt(x))], always=[x > 0], using=[x != 0]",
        # It is never zero, and that says nothing of 1, nor of another unknown.
        "[(x, -1 / x)], always=[x > 1], using=[x != 0]",
        "[(x, -1 / x)], always=[x > 1], using=[x != 0, x != 1]",
        "[(x, -1 / x), (y, -1)], always=[y > 0], using=[x != 0]",
        # It falls until the motion ends.
        "[(x, -1 / x)], always=[x > 0], never_falls=[x >= 1], using=[x != 0]",
    ],
)
def test_asking_shows_nothing_that_is_false(claim: str) -> None:
    [refused] = check(ENDS.format(claim=claim), "ends.totum.py").problems
    assert "cannot show that" in refused.message


def test_an_event_may_still_put_it_at_zero() -> None:
    """The rates say nothing of where an event puts it."""
    claim = "[(x, -1 / x)], always=[x > 0], using=[x != 0], events=[event([(x, {to})])]"
    [refused] = check(ENDS.format(claim=claim.format(to=0)), "ends.totum.py").problems
    assert "'x > 0' is not kept by the event 'x -> 0'" in refused.message
    assert check(ENDS.format(claim=claim.format(to="x + 1")), "ends.totum.py").problems == []
