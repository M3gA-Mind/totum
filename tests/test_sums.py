"""Induction certificates for prefixes of a sum or product."""

from totum import certificates
from totum.checker import check
from totum.witness import Book


def test_sum_of_first_n_odd_numbers_is_n_squared() -> None:
    result = check(
        """
n = unknown("n")

@theorem
def odd_numbers_add_to_a_square():
    return sum_prefix(2 * n + 1, by=n, closed=n**2)
"""
    )
    assert result.ok, result.problems
    [theorem] = result.theorems
    book = Book()
    assert book.add(theorem)
    checked = certificates.check(book.data())
    assert not checked.problems
    assert "n**2" in checked.theorems[0][1][0][-1]


def test_a_wrong_sum_formula_fails_the_induction_step() -> None:
    result = check(
        """
n = unknown("n")

@theorem
def wrong():
    return sum_prefix(2 * n + 1, by=n, closed=n**3)
"""
    )
    assert result.problems
    assert "not kept by every step" in result.problems[0].message


def test_product_of_successive_ratios_telescopes() -> None:
    result = check(
        """
n = unknown("n")

@theorem
def successive_ratios_telescope():
    with given(n >= 0):
        return product_prefix((n + 2) / (n + 1), by=n, closed=n + 1)
"""
    )
    assert result.ok, result.problems
    [theorem] = result.theorems
    book = Book()
    assert book.add(theorem)
    assert not certificates.check(book.data()).problems


def test_price_equation_for_n_types() -> None:
    result = check(
        """
weight = unknown("weight")
factor = unknown("factor")
value = unknown("value")
delta = unknown("delta")
initial_weight = unknown("initial_weight")
initial_value = unknown("initial_value")
final_weight = unknown("final_weight")
final_value = unknown("final_value")
joint = unknown("joint")
shift = unknown("shift")


@theorem
def weighted_change_splits_into_covariance_and_shift():
    return repeats(
        [
            (initial_weight, initial_weight + weight),
            (initial_value, initial_value + weight * value),
            (final_weight, final_weight + weight * factor),
            (final_value, final_value + weight * factor * (value + delta)),
            (joint, joint + weight * factor * value),
            (shift, shift + weight * factor * delta),
        ],
        [
            (initial_weight, 0), (initial_value, 0), (final_weight, 0),
            (final_value, 0), (joint, 0), (shift, 0),
        ],
        keeps=[
            final_value == joint + shift,
            initial_weight * final_value - final_weight * initial_value
            == (initial_weight * joint - final_weight * initial_value) + initial_weight * shift,
        ],
        new=[weight, factor, value, delta],
    )
"""
    )
    assert result.ok, result.problems
    [theorem] = result.theorems
    book = Book()
    assert book.add(theorem)
    assert not certificates.check(book.data()).problems
