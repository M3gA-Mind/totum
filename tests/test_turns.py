"""Exact amplitudes: sums of turns around a circle, held without any error."""

import operator
from fractions import Fraction
from itertools import pairwise, product
from random import Random
from typing import Any

import pytest

from totum import (
    Algebraic,
    Amplitude,
    ChemError,
    Quantity,
    agrees,
    amplitude,
    cos,
    measured,
    phase,
    pi,
    quantity,
    sample,
    source,
    sqrt,
    turn,
)
from totum.checking.evidence import gather
from totum.numbers.turns import _degree, _equation

I = turn(Fraction(1, 4))  # noqa: E741
ROOT_2: Any = turn(Fraction(1, 8)) + turn(Fraction(-1, 8))
STEPS = (1, 2, 3, 4, 5, 8, 12, 15, 16)


def some(count: int, seed: int = 1) -> list[Any]:
    """Numbers made of a few random turns, with steps of many sizes."""
    dice = Random(seed)
    found = []
    for _ in range(count):
        total: Any = turn(0) * 0
        for _ in range(dice.randint(1, 3)):
            steps = dice.choice(STEPS)
            size = Fraction(dice.randint(-9, 9), dice.randint(1, 7))
            total += size * turn(Fraction(dice.randint(0, steps), steps))
        found.append(total)
    return found


def test_a_turn_is_where_the_waves_say_it_is() -> None:
    for steps in (*STEPS, 7, 60, 105):
        for k in range(-1, steps + 2):
            share = Fraction(k, steps)
            found = turn(share).rounded()
            expected = phase(2 * pi * share)
            parts = (found.re, found.im) if isinstance(found, Amplitude) else (found, Quantity(0))  # type: ignore[arg-type]
            assert agrees(parts[0], expected.re), share
            assert agrees(parts[1], expected.im), share


def test_arithmetic_matches_bounded_arithmetic() -> None:
    numbers = some(60)
    rounded = [x * amplitude(sqrt(2) / sqrt(2)) for x in numbers]
    for (x, y), (a, b) in zip(
        pairwise(numbers),
        pairwise(rounded),
        strict=True,
    ):
        for act in (operator.add, operator.sub, operator.mul):
            gap = act(x, y) - act(a, b)
            assert agrees(gap.re, 0) and agrees(gap.im, 0)
        gap = x.conjugate - a.conjugate
        assert agrees(gap.re, 0) and agrees(gap.im, 0)
        assert agrees(x.probability, a.probability)


def test_the_rules_of_arithmetic_hold_exactly() -> None:
    for x, y, z in zip(some(25, 2), some(25, 3), some(25, 4), strict=True):
        assert x + y == y + x
        assert (x + y) * z == x * z + y * z
        assert (x * y) * z == x * (y * z)
        assert x - x == 0
        if x:
            assert x / x == 1
            assert y / x * x == y
            assert x**-2 * x**3 == x


def test_the_equation_of_each_turn_is_its_own() -> None:
    """The first with a coefficient other than 0 and 1 is famously the one for 105."""
    assert _equation(1) == (-1, 1)
    assert _equation(6) == (1, -1, 1)
    assert _equation(8) == (1, 0, 0, 0, 1)
    assert min(_equation(105)) == -2
    for n in range(1, 120):
        assert len(_equation(n)) == _degree(n) + 1
        assert sum(turn(Fraction(k, n)) for k in range(n)) == int(n == 1)


def test_equal_amplitudes_of_either_kind_hash_alike() -> None:
    """Otherwise a dictionary would not find one that was stored under the other."""
    for exact_one, written in (
        (3 + 4 * I, amplitude(3, 4)),
        (I / 2, amplitude(0, Fraction(1, 2))),
        (turn(Fraction(1, 2)), amplitude(-1)),
        (ROOT_2 * ROOT_2 * I + turn(Fraction(1, 12)) - turn(Fraction(1, 12)), amplitude(0, 2)),
    ):
        assert exact_one == written and hash(exact_one) == hash(written)
    # 257 steps are as many as fit, so the hash must not need smaller ones.
    assert hash(turn(Fraction(1, 257))) != hash(turn(0))


def test_the_finest_steps_can_still_be_printed_and_named_in_messages() -> None:
    """The imaginary part alone would need steps four times as fine, which are refused."""
    finest = turn(Fraction(1, 257))
    assert str(finest) == "(0.9997011578...) + i (0.02444575642...)"
    assert str(ROOT_2 * I) == "(0) + i (1.414213562...)"
    assert str(turn(Fraction(1, 3))) == "(-1/2) + i (0.8660254038...)"
    with pytest.raises(ChemError, match="is complex"):
        assert finest < 1


def test_complex_numbers_have_no_order_even_if_their_gap_is_real() -> None:
    pairs: list[tuple[Any, Any]]
    pairs = [(I + 1, I + 2), (I, I), (I, 1), (1, I), (I, amplitude(1, 1))]
    for act in (operator.lt, operator.le, operator.gt, operator.ge):
        for a, b in pairs:
            with pytest.raises(ChemError, match="is complex"):
                act(a, b)


def test_refuses_a_step_that_is_far_too_fine_at_once() -> None:
    """Looking for the primes of such a number would take minutes."""
    with pytest.raises(ChemError, match="too slow"):
        turn(Fraction(1, 10**18 + 9))


def test_equal_numbers_are_equal_and_hash_alike_however_they_are_written() -> None:
    also: Any = turn(Fraction(1, 24)) + ROOT_2 - turn(Fraction(1, 24))
    assert also == ROOT_2 and hash(also) == hash(ROOT_2)
    assert {ROOT_2: "a"}[also] == "a"
    assert turn(Fraction(1, 3)) + turn(Fraction(2, 3)) == -1
    half = ROOT_2 / 2 * ROOT_2 / 2
    assert half == Fraction(1, 2) and hash(half) == hash(Fraction(1, 2))
    assert {(0, 0): half} == {(0, 0): Fraction(1, 2)}
    assert turn(Fraction(5, 4)) == I == amplitude(0, 1)
    assert amplitude(0, 1) == I
    assert ROOT_2 != 1 and ROOT_2 != I


def test_real_numbers_are_in_order_however_close_they_are() -> None:
    assert 1 < ROOT_2 < Fraction(3, 2)
    assert -ROOT_2 < 0 < ROOT_2 and ROOT_2 >= ROOT_2 and ROOT_2 <= ROOT_2
    assert abs(-ROOT_2) == ROOT_2
    # Each step makes the fraction a better one for the root of 2, from above and below in turn.
    top, bottom = 1, 1
    for step in range(300):
        assert (Fraction(top, bottom) < ROOT_2) is (step % 2 == 0)
        top, bottom = top + 2 * bottom, top + bottom
    assert bottom.bit_length() > 380


def test_a_complex_number_is_not_more_or_less_than_anything() -> None:
    for act in (operator.lt, operator.le, operator.gt, operator.ge):
        with pytest.raises(ChemError, match="is complex"):
            act(I, 1)
        with pytest.raises(ChemError, match="is complex"):
            act(I, sqrt(2))
    with pytest.raises(ChemError, match="is complex"):
        abs(I)


def test_a_unit_or_an_error_gives_a_number_with_a_bound() -> None:
    metre, root = quantity("1 m"), sqrt(2)
    for found in (ROOT_2 * metre, metre * ROOT_2, metre / (1 / ROOT_2), ROOT_2 / (1 / metre)):
        assert isinstance(found, Quantity) and agrees(found, root * metre)
    assert isinstance(I * metre, Amplitude) and isinstance(metre * I, Amplitude)
    assert isinstance(I + root, Amplitude) and isinstance(root + I, Amplitude)
    assert agrees((root - ROOT_2), 0) and agrees(ROOT_2 - root, 0)
    assert agrees(cos(ROOT_2), cos(root)) and agrees(sqrt(ROOT_2), sqrt(root))
    assert root < 2 * ROOT_2 and not root >= 2 * ROOT_2 and sqrt(3) > ROOT_2 >= 1
    with pytest.raises(ChemError, match="bounds overlap"):
        assert root == ROOT_2
    mass = measured("1.5(1)", source("test-turns-a-scale", "A scale"))
    assert isinstance(ROOT_2 * mass, Quantity) and (ROOT_2 * mass).measured


def test_an_amplitude_without_error_stays_exact() -> None:
    plain = amplitude(3, 4)
    for found in (plain * ROOT_2, ROOT_2 * plain, ROOT_2 + plain, plain - ROOT_2, plain / ROOT_2):
        assert isinstance(found, Algebraic)
    assert plain / ROOT_2 * ROOT_2 == plain
    assert amplitude(1) / amplitude(0, 1) == amplitude(0, -1) == 1 / amplitude(0, 1)
    assert ROOT_2 / I == -I * ROOT_2
    assert isinstance(phase(1) * ROOT_2, Amplitude) and isinstance(phase(1) / ROOT_2, Amplitude)


def test_equal_exact_numbers_do_not_rest_on_agreement() -> None:
    with gather("exact") as evidence:
        assert agrees(ROOT_2 * ROOT_2, 2) and agrees(2, ROOT_2**2) and not agrees(ROOT_2, 1)
    assert not evidence.agreement
    with gather("bounded") as evidence:
        assert agrees(ROOT_2, sqrt(2)) and agrees(sqrt(2), ROOT_2)
    assert evidence.agreement


def test_chances_can_be_drawn_from() -> None:
    up = (2 + ROOT_2) / 4
    found = sample({"up": up, "down": 1 - up}, 1000, seed=1)
    assert 800 < found.count("up") < 900


def test_prints_the_parts_and_shows_that_digits_are_left_out() -> None:
    assert str(ROOT_2 * ROOT_2) == "2"
    assert str(ROOT_2) == "1.414213562..."
    assert str(I * ROOT_2) == "(0) + i (1.414213562...)"
    assert repr(turn(Fraction(1, 3))) == "Algebraic(3, (0, 1), 1)"


@pytest.mark.parametrize("share", [0.125, "1/8", sqrt(2), quantity("1 s"), True])
def test_rejects_what_is_not_an_exact_share(share: Any) -> None:
    with pytest.raises(ChemError, match="give an exact share of a whole turn"):
        turn(share)


def test_rejects_what_it_cannot_combine() -> None:
    acts = (operator.add, operator.sub, operator.mul, operator.truediv, operator.lt)
    for act, other in product(acts, (0.5, "1")):
        for pair in ((ROOT_2, other), (other, ROOT_2)):
            with pytest.raises((TypeError, ChemError)):
                act(*pair)
    with pytest.raises(TypeError):
        ROOT_2**0.5
    with pytest.raises(ChemError, match="cannot compare"):
        assert ROOT_2 == 0.5
    with pytest.raises(ChemError, match="division by zero"):
        1 / (ROOT_2 - ROOT_2)


def test_refuses_steps_so_fine_that_it_would_take_forever() -> None:
    with pytest.raises(ChemError, match="use phase"):
        turn(Fraction(1, 1009))
    with pytest.raises(ChemError, match="too slow"):
        turn(Fraction(1, 101)) + turn(Fraction(1, 103))
