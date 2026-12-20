"""Keeping more digits than usual, and bounds that stay true when the two are mixed."""

import operator
import random
from collections.abc import Callable
from copy import deepcopy
from fractions import Fraction

import pytest

from totum import (
    ChemError,
    Quantity,
    agrees,
    cos,
    digits,
    exp,
    log,
    pi,
    quantity,
    sin,
    sqrt,
    turn,
    use,
)
from totum.numbers.amplitudes import Amplitude
from totum.numbers.balls import PRECISION, precision
from totum.checking.checker import check

NONE = (0,) * 7


def relative_error(x: Quantity) -> Fraction:
    return x.error / abs(x.value)


@pytest.mark.parametrize(
    "work",
    [
        lambda: sqrt(2),
        lambda: exp(3),
        lambda: exp(sqrt(2)),
        lambda: log(3),
        lambda: log(1 + sqrt(2)),
        lambda: sin(1),
        lambda: cos(sqrt(2)),
        lambda: cos(Fraction(1, 10**60)),
        lambda: 2 * pi,
        lambda: 1 / pi,
        lambda: sqrt(2) + Fraction(1, 3),
        lambda: turn(Fraction(1, 7)).re * sqrt(3),
    ],
)
@pytest.mark.parametrize("n", [60, 240, 1000])
def test_everything_inexact_keeps_the_digits_asked_for(
    work: Callable[[], Quantity], n: int
) -> None:
    usual = work()
    with digits(n):
        finer = work()
    assert relative_error(finer) < Fraction(20, 10**n)
    assert relative_error(usual) > Fraction(1, 10**55)
    # Two ways to the same number, so each must hold what the other found.
    assert usual.least <= finer.least <= finer.most <= usual.most


def test_the_digits_are_the_right_ones() -> None:
    """The 991st to 1000th decimals of pi are from the table of OEIS A000796."""
    with digits(1010):
        shown = int(pi.least * 10**1000)
        assert shown == int(pi.most * 10**1000)
        assert str(shown).endswith("2164201989")
        root = sqrt(2)
        assert root.least**2 < 2 < root.most**2
        assert agrees(log(exp(2)), 2)
        assert agrees(sin(1) ** 2 + cos(1) ** 2, 1)


def test_a_comparison_too_close_to_call_is_settled_by_more_digits() -> None:
    near = Fraction(1) + Fraction(1, 10**80)
    with pytest.raises(ChemError, match="their bounds overlap"):
        _ = sqrt(2) ** 2 < 2 * near
    with digits(100):
        assert sqrt(2) ** 2 < 2 * near


def test_the_usual_digits_come_back_after_the_block_even_if_it_fails() -> None:
    with digits(100):
        with digits(200):
            assert precision() == 665
        assert precision() == 333
    with pytest.raises(ZeroDivisionError), digits(100):
        _ = Fraction(1) / 0
    assert precision() == PRECISION
    with digits(48):
        assert precision() == PRECISION


def test_one_choice_of_digits_can_be_used_again_and_inside_itself() -> None:
    """The second use once gave a bare `AttributeError`."""
    many = digits(100)
    for _ in range(2):
        with many, digits(200), many:
            assert precision() == 333
        assert precision() == PRECISION
    assert relative_error(many(sqrt)(2)) < Fraction(1, 10**99)


@pytest.mark.parametrize("n", [47, 0, -5, 3001, True, "100", Fraction(100)])
def test_refuses_digits_that_it_cannot_keep(n: object) -> None:
    with pytest.raises(ChemError, match="a whole number of digits from 48 to 3000"):
        digits(n)  # type: ignore[arg-type]


@pytest.mark.parametrize("operation", [operator.add, operator.sub, operator.mul, operator.truediv])
def test_long_and_short_numbers_mix_without_losing_the_true_value(
    operation: Callable[[object, object], Quantity],
) -> None:
    """A number made with many digits has more bits than later, shorter arithmetic expects."""
    numbers = random.Random(11)

    def some() -> tuple[Quantity, list[Fraction]]:
        size = Fraction(2) ** numbers.choice([-900, -700, -400, -170, 0, 170, 400, 700, 900])
        value = numbers.choice([-1, 1]) * size * (numbers.getrandbits(1500) + 1) / 2**1500
        error = abs(value) / 2 ** numbers.choice([3, 160, 900])
        with digits(numbers.choice([48, 300, 600])):
            return Quantity(value, NONE, error), [value - error, value, value + error]

    for _ in range(3000):
        (a, inside_a), (b, inside_b) = some(), some()
        with digits(numbers.choice([48, 100, 600])):
            result = operation(a, b)
        for x in inside_a:
            for y in inside_b:
                assert result.least <= operation(x, y) <= result.most, (a, b)


def test_a_far_smaller_number_is_not_dropped_because_it_is_long() -> None:
    """It once was if its last digit lay far enough down, as if no number had over 161 bits."""
    with digits(600):
        small = Quantity(Fraction(1, 2**10), NONE, Fraction(1, 2**1900))
    large = Quantity(Fraction(1), NONE, Fraction(1, 2**150))
    total = large + small
    assert total.least <= 1 + Fraction(1, 2**10) <= total.most


def test_pi_is_one_number_however_often_it_is_copied() -> None:
    assert deepcopy(pi) is pi
    with digits(100):
        assert relative_error(deepcopy(pi)) < Fraction(1, 10**100)


def test_a_program_is_checked_the_same_way_whoever_asks() -> None:
    """Results of `use` are kept, so they cannot depend on who was first to ask."""
    with digits(200):
        result = check("from totum import *\nroot = sqrt(2)\n")
        assert precision() == 665
    assert result.names["root"].error == sqrt(2).error


def test_amplitudes_keep_the_digits_too() -> None:
    with digits(200):
        eighth = turn(Fraction(1, 8)).rounded()
        assert isinstance(eighth, Amplitude)
        assert relative_error(eighth.re) < Fraction(1, 10**199)


def test_a_body_stays_exactly_what_it_was_given() -> None:
    """It was rounded to 1e-45 when made, though only following it needs that."""
    bodies = use("interacting_bodies")
    metre, still = quantity("1 m"), quantity("0 m/s")
    one = bodies.body(quantity("3 kg"), (metre / 3, metre), (quantity("1 m/s"), still))
    assert one.mass == quantity("3 kg")
    assert one.place == (metre / 3, metre)
    assert bodies.energy_of_motion([one]) == quantity("1.5 J")


def test_bodies_can_be_followed_with_more_digits() -> None:
    bodies = use("interacting_bodies")
    start = [
        bodies.body(quantity("1 kg"), (quantity("1 m"), quantity("0 m")), (quantity("0 m/s"),) * 2),
        bodies.body(quantity("2 kg"), (quantity("0 m"), quantity("0 m")), (quantity("0 m/s"),) * 2),
    ]
    pull = bodies.gravity(quantity("1 m^3 kg^-1 s^-2"))

    def place() -> Quantity:
        path = bodies.follow(start, pull, quantity("10 ms"))
        for _ in range(9):
            next(path)
        found: Quantity = next(path)[0].place[0]
        return found

    usual = place()
    with digits(200):
        finer = place()
    assert relative_error(usual) > Fraction(1, 10**50)
    assert relative_error(finer) < Fraction(1, 10**190)
    assert usual.least <= finer.value <= usual.most


@pytest.mark.parametrize("n", [48, 100, 400])
def test_a_followed_body_holds_the_exact_result_of_its_steps(n: int) -> None:
    """On a line, the same steps of a spring can be worked out in fractions, with no rounding."""
    stiffness, length, step = Fraction(3), Fraction(1), Fraction(1, 70)
    masses, places = [Fraction(1), Fraction(2)], [Fraction(0), Fraction(7, 3)]
    speeds = [Fraction(0), Fraction(0)]

    def pulls() -> list[Fraction]:
        force = stiffness * (places[1] - places[0] - length)
        return [force / masses[0], -force / masses[1]]

    bodies = use("interacting_bodies")
    metre, second, kilogram = quantity("1 m"), quantity("1 s"), quantity("1 kg")
    start = [
        bodies.body(m * kilogram, (x * metre,), (0 * metre / second,))
        for m, x in zip(masses, places, strict=True)
    ]
    push = bodies.spring(stiffness * quantity("1 kg/s^2"), length * metre)
    with digits(n):
        path = bodies.follow(start, push, step * second)
        for _ in range(40):
            halfway = [v + a * step / 2 for v, a in zip(speeds, pulls(), strict=True)]
            places = [x + v * step for x, v in zip(places, halfway, strict=True)]
            speeds = [v + a * step / 2 for v, a in zip(halfway, pulls(), strict=True)]
            now = next(path)
            for one, x, v in zip(now, places, speeds, strict=True):
                assert one.place[0].least <= x <= one.place[0].most
                assert one.velocity[0].least <= v <= one.velocity[0].most
                assert one.place[0].error < Fraction(1, 10 ** (n - 15))
