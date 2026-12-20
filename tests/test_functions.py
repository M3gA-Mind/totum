import math
import random
from collections.abc import Callable
from decimal import Context, Decimal
from fractions import Fraction

import pytest

from totum import (
    ChemError,
    Quantity,
    agrees,
    atan,
    certificates,
    cos,
    cosh,
    digits,
    erf,
    exp,
    gamma,
    gamma_median,
    log,
    lower_gamma,
    measured,
    pi,
    quantity,
    sin,
    sinh,
    source,
    sqrt,
    tan,
    tanh,
    unknown,
)
from totum.checking.checker import check
from totum.prover.witness.book import Book

# From published tables, to 50 decimal places.
PI = Fraction("3.14159265358979323846264338327950288419716939937510")
SIN_1 = Fraction("0.84147098480789650665250232163029899962256306079837")
COS_1 = Fraction("0.54030230586813971740093660744297660373231042061792")
NONE = (0,) * 7
WIDE = Context(prec=80)


@pytest.mark.parametrize(
    ("function", "reading"),
    [
        (atan, "0.00(0)"),
        (erf, "0.00(0)"),
        (gamma, "2.00(0)"),
        (gamma, "0.50(0)"),
    ],
)
def test_exact_special_function_inputs_keep_measurement_sources(
    function: Callable[[object], Quantity], reading: str
) -> None:
    reference = source("special-function-test", "Exact arguments for special-function tests")
    argument = measured(reading, reference, sample="test")

    result = function(argument)

    assert result.sources == {reference}
    assert result.contexts == argument.contexts


def holds(result: Quantity, truth: Fraction, slack: Fraction = Fraction(1, 10**49)) -> bool:
    """Whether the bounds contain a reference value that is itself good to `slack`."""
    return abs(result.value - truth) <= result.error + slack


def test_matches_published_digits() -> None:
    for result, truth in [(pi, PI), (sin(1), SIN_1), (cos(1), COS_1)]:
        assert holds(result, truth)
        assert 0 < result.error < Fraction(1, 10**40)


def test_atan_matches_independent_published_values_and_uses_requested_precision() -> None:
    references = (
        (Fraction(1, 2), Fraction("0.46364760900080611621425623146121440202853705428612")),
        (Fraction(1), Fraction("0.78539816339744830961566084581987572104929234984378")),
        (Fraction(2), Fraction("1.10714871779409050301706546017853704007004764540143")),
        (Fraction(-1, 2), Fraction("-0.46364760900080611621425623146121440202853705428612")),
    )
    for value, reference in references:
        result = atan(value)
        assert holds(result, reference)
        assert result.error < Fraction(1, 10**40)

    ordinary = atan(Fraction(1, 3))
    with digits(100):
        precise = atan(Fraction(1, 3))
    assert precise.error < Fraction(1, 10**70)
    assert precise.error < ordinary.error / 10**20


def test_atan_covers_the_error_in_its_input() -> None:
    middle, radius = Fraction(1, 2), Fraction(1, 10**6)
    wide = atan(Quantity(middle, NONE, radius))
    low, high = atan(middle - radius), atan(middle + radius)
    assert wide.least <= low.least
    assert high.most <= wide.most


def test_atan_keeps_relative_accuracy_for_tiny_and_large_arguments() -> None:
    tiny_value = Fraction(1, 10**100)
    tiny = atan(tiny_value)
    assert abs(tiny.value - tiny_value) <= tiny.error + tiny_value**3
    assert tiny.error < tiny_value / 10**40

    large = atan(10**100)
    assert abs(large.value - PI / 2) <= large.error + Fraction(1, 10**49)


def test_erf_matches_published_values_and_uses_requested_precision() -> None:
    references = (
        (Fraction(1, 2), Fraction("0.52049987781304653768274665389196452873645157575796")),
        (Fraction(1), Fraction("0.84270079294971486934122063508260925929606699796630")),
        (Fraction(-1, 2), Fraction("-0.52049987781304653768274665389196452873645157575796")),
    )
    for value, reference in references:
        result = erf(value)
        assert holds(result, reference)
        assert result.error < Fraction(1, 10**40)
    assert erf(1).error < Fraction(1, 10**47)

    ordinary = erf(Fraction(1, 2))
    with digits(100):
        precise = erf(Fraction(1, 2))
    assert precise.error < Fraction(1, 10**70)
    assert precise.error < ordinary.error / 10**20


def test_erf_covers_input_error() -> None:
    middle, radius = Fraction(1, 2), Fraction(1, 10**6)
    wide = erf(Quantity(middle, NONE, radius))
    low, high = erf(middle - radius), erf(middle + radius)
    assert wide.least <= low.least
    assert high.most <= wide.most


def test_gamma_positive_integer_and_half_integer_values_and_recurrence() -> None:
    for integer_value, expected in ((1, 1), (2, 1), (5, 24), (7, 720)):
        result = gamma(integer_value)
        assert result.value == expected and result.error == 0

    pi_decimal = WIDE.divide(Decimal(PI.numerator), Decimal(PI.denominator))
    sqrt_pi_reference = Fraction(WIDE.sqrt(pi_decimal))
    assert gamma(Fraction(1, 2)).error < Fraction(1, 10**47)
    for half_value, factor in (
        (Fraction(1, 2), Fraction(1)),
        (Fraction(3, 2), Fraction(1, 2)),
        (Fraction(5, 2), Fraction(3, 4)),
        (Fraction(7, 2), Fraction(15, 8)),
    ):
        result = gamma(half_value)
        assert holds(result, factor * sqrt_pi_reference)
        assert agrees(gamma(half_value + 1), half_value * result)

    assert gamma(5) == 4 * gamma(4)
    assert gamma(Quantity(Fraction(1, 2), NONE, measured=True)).measured


@pytest.mark.parametrize(
    ("function", "reference"),
    [(exp, WIDE.exp), (log, WIDE.ln), (sqrt, WIDE.sqrt)],
)
def test_bounds_contain_the_true_value(
    function: Callable[[object], Quantity], reference: Callable[[Decimal], Decimal]
) -> None:
    """Python's decimal module computes the same functions in an unrelated way."""
    numbers = random.Random(7)
    for _ in range(300):
        text = f"{numbers.uniform(0.01, 60):.12f}"
        truth = Fraction(reference(Decimal(text)))
        result = function(Fraction(text))
        assert holds(result, truth, abs(truth) / 10**75), text
        assert result.error <= abs(result.value) / 10**40, text


def test_an_error_in_the_input_is_covered() -> None:
    numbers = random.Random(8)
    for function in (sin, cos, exp, log, sqrt):
        for _ in range(100):
            middle = Fraction(f"{numbers.uniform(1, 20):.9f}")
            error = Fraction(f"{numbers.uniform(0, 1):.9f}") * Fraction(9, 10)
            wide = function(Quantity(middle, NONE, error))
            for end in (middle - error, middle, middle + error):
                narrow = function(end)
                assert wide.least <= narrow.most, (function, middle, error)
                assert narrow.least <= wide.most, (function, middle, error)


def test_waves_stay_accurate_after_many_turns() -> None:
    for angle in (Fraction(10**6), Fraction(10**30) + Fraction(1, 3), Fraction(-12345, 7)):
        assert agrees(sin(angle) ** 2 + cos(angle) ** 2, 1)
        assert agrees(sin(angle + 2 * pi), sin(angle))
        assert cos(angle).error < Fraction(1, 10**40)
    assert abs(sin(10**6).value - Fraction(math.sin(10**6))) < Fraction(1, 10**12)


def test_a_wave_of_unknown_phase_is_between_minus_one_and_one() -> None:
    lost = sin(Quantity(Fraction(5), NONE, Fraction(100)))
    assert lost.value == 0
    assert 1 <= lost.error < 1 + Fraction(1, 10**9)


def test_tiny_arguments_keep_their_precision() -> None:
    tiny = Fraction(1, 10**60)
    for result in (sin(tiny), log(1 + tiny)):
        assert abs(result.value / tiny - 1) < Fraction(1, 10**40)
        assert result.error < tiny / 10**40


def test_some_results_are_exact() -> None:
    assert sin(0) == 0
    assert cos(0) == 1
    assert atan(0) == 0
    assert erf(0) == 0
    assert exp(0) == 1
    assert log(1) == 0
    assert sqrt(0) == 0
    assert sqrt(Fraction(9, 4)) == Fraction(3, 2)
    assert sqrt(quantity("9 m^2")) == quantity("3 m")


def test_the_functions_undo_each_other() -> None:
    assert agrees(log(exp(Fraction(5, 3))), Fraction(5, 3))
    assert agrees(sqrt(2) ** 2, 2)
    assert agrees(log(1000) / log(10), 3)


def test_hopelessly_small_powers_are_nearly_zero() -> None:
    result = exp(-(10**9))
    assert result.least <= 0 < result.most < Fraction(1, 10**1000)


@pytest.mark.parametrize(
    ("action", "message"),
    [
        (lambda: sin(quantity("1 m")), "cannot take sin of 1 m: divide by a unit first"),
        (lambda: atan(quantity("1 m")), "cannot take atan of 1 m: divide by a unit first"),
        (lambda: atan(0.5), "0.5: it is not an exact number or quantity"),
        (
            lambda: atan(unknown("x", "m")),
            "cannot take atan of x: divide by a unit first",
        ),
        (lambda: erf(quantity("1 m")), "cannot take erf of 1 m: divide by a unit first"),
        (lambda: erf(0.5), "0.5: it is not an exact number or quantity"),
        (
            lambda: erf(unknown("x", "m")),
            "cannot take erf of x: divide by a unit first",
        ),
        (lambda: erf(2), "erf is only bounded for inputs from -1 to 1"),
        (
            lambda: erf(Quantity(Fraction(1), NONE, Fraction(1, 10))),
            "erf is only bounded for inputs from -1 to 1",
        ),
        (lambda: gamma(0), "gamma takes only positive numbers"),
        (lambda: gamma(Fraction(-1, 2)), "gamma takes only positive numbers"),
        (lambda: gamma(0.5), "0.5: it is not an exact number or quantity"),
        (
            lambda: gamma(unknown("x")),
            "cannot take gamma of x: its argument must be shown positive",
        ),
        (
            lambda: gamma(Quantity(Fraction(1, 2), NONE, Fraction(1, 100))),
            "gamma takes an exact positive number, not an interval",
        ),
        (lambda: tan(quantity("1 m")), "cannot take sin of 1 m: divide by a unit first"),
        (lambda: sinh(quantity("1 m")), "cannot take exp of 1 m: divide by a unit first"),
        (lambda: cosh(quantity("1 m")), "cannot take exp of 1 m: divide by a unit first"),
        (lambda: tanh(quantity("1 m")), "cannot take exp of 1 m: divide by a unit first"),
        (lambda: exp(0.5), "0.5: it is not an exact number"),
        (lambda: sqrt(0.5), "0.5: it is not an exact number"),
        (lambda: exp(10**6), "too large to compute"),
        (lambda: log(0), "must be above zero"),
        (lambda: log(Quantity(Fraction(1), NONE, Fraction(2))), "must be above zero"),
        (lambda: sqrt(-1), "it could be below zero"),
        (lambda: sqrt(quantity("2 m")), "its unit is not the square of a unit"),
    ],
)
def test_rejects_impossible_arguments(action: Callable[[], object], message: str) -> None:
    with pytest.raises(ChemError, match=message):
        action()


def test_the_error_of_a_power_covers_both_ends_but_little_more() -> None:
    for power in (Fraction(-40), Fraction(0), Fraction(1, 7), Fraction(300)):
        for error in (Fraction(1, 10**n) for n in (1, 2, 3, 4, 9, 30, 45)):
            result = exp(Quantity(power, NONE, error))
            low, high = exp(power - error), exp(power + error)
            assert result.least <= low.least < high.most <= result.most
            assert result.error < (high.most - low.least) * Fraction(54, 100)


def test_gamma_bounds_a_positive_rational_between_lattice_points() -> None:
    third = Fraction(1, 3)
    result = gamma(third)
    assert Fraction("2.678938534707") < result.least <= result.most < Fraction("2.678938534708")
    assert result.error < Fraction(1, 10**40)
    assert agrees(gamma(third + 3), (third + 2) * (third + 1) * third * result)


def test_tangent_and_hyperbolic_values_keep_their_bounds() -> None:
    value = Fraction("0.4")
    angle_tangent = tan(value)
    assert abs(angle_tangent.value - Fraction(math.tan(float(value)))) < Fraction(1, 10**15)
    assert angle_tangent.error < Fraction(1, 10**40)

    decimal = Decimal("0.4")
    positive, negative = WIDE.exp(decimal), WIDE.exp(-decimal)
    sinh_reference = Fraction(WIDE.divide(WIDE.subtract(positive, negative), Decimal(2)))
    cosh_reference = Fraction(WIDE.divide(WIDE.add(positive, negative), Decimal(2)))
    tanh_reference = Fraction(
        WIDE.divide(WIDE.subtract(positive, negative), WIDE.add(positive, negative))
    )
    references = (
        (sinh(value), sinh_reference),
        (cosh(value), cosh_reference),
        (tanh(value), tanh_reference),
    )
    for result, reference in references:
        assert holds(result, reference)
        assert result.error < Fraction(1, 10**40)
    large_tanh = tanh(40_000)
    assert large_tanh.least <= 1 <= large_tanh.most


def test_symbolic_tangent_and_hyperbolic_derivatives_replay_as_scalar_claims() -> None:
    source = """\
from totum import *
x = unknown("x")

@theorem
def tangent_identity():
    with given(cos(x) != 0):
        show(change(tan(x), [(x, 1)]) == 1 / cos(x) ** 2)
        return show(tan(x) * cos(x) == sin(x))

@theorem
def hyperbolic_derivatives():
    show(change(sinh(x), [(x, 1)]) == cosh(x))
    show(change(cosh(x), [(x, 1)]) == sinh(x))
    return show(change(tanh(x), [(x, 1)]) == 1 - tanh(x) ** 2)
"""
    result = check(source, "bounded_functions.totum.py")
    assert result.ok, result.problems
    book = Book()
    for theorem in result.theorems:
        assert book.add(theorem)
    assert not certificates.check(book.data()).problems


def test_tangent_rejects_a_denominator_that_may_be_zero() -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="could be zero"):
        tan(x)
    with pytest.raises(ChemError, match="could be zero"):
        tan(pi / 2)


def test_symbolic_integral_functions_have_derivatives_and_monotonicity() -> None:
    source = """\
from totum import *
x = unknown("x")
b = unknown("b")

@theorem
def inverse_tangent():
    show(change(atan(2*x), [(x, 1)]) == 2 / (1 + 4*x**2))
    with given(b > 0):
        return show(increases(atan(x), by=x, start=0, end=b, strict=True))

@theorem
def error_function():
    show(change(erf(x), [(x, 1)]) == 2 * exp(-x**2) / sqrt(pi_angle))
    with given(b > 0):
        return show(increases(erf(x), by=x, start=0, end=b, strict=True))

@theorem
def gamma_function():
    with given(b > 2):
        with given(x >= 2):
            f = gamma(x)
            show(change(f, [(x, 3)]) == 3 * change(f, [(x, 1)]))
        return show(increases(f, by=x, start=2, end=b, strict=True))
"""
    result = check(source, "integral_functions.totum.py")
    assert result.ok, result.problems
    book = Book()
    for theorem in result.theorems:
        assert book.add(theorem)
    assert not certificates.check(book.data()).problems


@pytest.mark.parametrize(
    "claim",
    [
        "increases(sinh(x), by=x, start=0, end=1, strict=True)",
        "increases(cosh(x), by=x, start=1, end=2, strict=True)",
        "increases(tanh(x), by=x, start=0, end=1, strict=True)",
    ],
)
def test_hyperbolic_monotonicity_replays(claim: str) -> None:
    result = check(
        f'x = unknown("x")\n@theorem\ndef rises():\n    return show({claim})\n',
        "hyperbolic.totum.py",
    )
    assert result.ok, result.problems
    book = Book()
    assert book.add(result.theorems[0])
    assert not certificates.check(book.data()).problems


def test_tangent_positive_derivative_with_a_nonzero_angle_witness() -> None:
    result = check(
        """\
x = unknown("x")


@theorem
def positive_slope():
    with given(x == 1, cos(x) > 0):
        return show(change(tan(x), [(x, 1)]) > 0)
""",
        "tangent.totum.py",
    )
    assert result.ok, result.problems
    book = Book()
    assert book.add(result.theorems[0])
    assert not certificates.check(book.data()).problems


def test_gamma_motion_derivative_replays_with_the_positive_domain_premise() -> None:
    source = """\
x = unknown("x")

@theorem
def gamma_rises_in_a_motion():
    with given(x > 2):
        return lasts([(x, 1)], always=[], never_falls=[gamma(x) >= 0], throughout=[x > 2])
"""
    result = check(source, "gamma_motion.totum.py")
    assert result.ok, result.problems
    book = Book()
    assert all(book.add(theorem) for theorem in result.theorems)
    assert not certificates.check(book.data()).problems


def test_lower_gamma_encloses_the_exponential_integral() -> None:
    area = lower_gamma(1, 3)
    expected = 1 - exp(-3)
    assert area.least <= expected.most and expected.least <= area.most
    assert area.most - area.least < Fraction(1, 10**40)
    assert lower_gamma(1, 0) == 0
    assert lower_gamma(1, 10000).least > Fraction(999, 1000)


def test_gamma_median_brackets_the_half_area() -> None:
    median = gamma_median(2)
    assert lower_gamma(2, median.least).most < Fraction(1, 2)
    assert lower_gamma(2, median.most).least > Fraction(1, 2)
    assert median.most - median.least < Fraction(1, 10**12)


def test_lower_gamma_propagates_a_bounded_endpoint() -> None:
    end = Quantity(Fraction(1), error=Fraction(1, 4), measured=True)
    area = lower_gamma(1, end)
    assert area.measured
    assert area.least <= (1 - exp(-end.least)).most
    assert area.most >= (1 - exp(-end.most)).least
    assert area.most - area.least < Fraction(1, 5)


def test_incomplete_gamma_refuses_arguments_outside_its_domain() -> None:
    with pytest.raises(ChemError, match="above zero"):
        lower_gamma(0, 1)
    with pytest.raises(ChemError, match="nonnegative"):
        lower_gamma(1, -1)
    with pytest.raises(ChemError, match="at most 64"):
        lower_gamma(65, 1)
    with pytest.raises(ChemError, match="at least one"):
        gamma_median(Fraction(1, 2))
