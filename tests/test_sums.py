"""Induction certificates for prefixes of a sum or product."""

import pytest

from totum import certificates
from totum.checking.checker import check
from totum.prover.witness.book import Book


def test_sum_prefix_checks_a_supplied_closed_form() -> None:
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
n = unknown("n")


@theorem
def weighted_change_splits_into_covariance_and_shift():
    def invariant(i):
        weight = i.family("weight")
        factor = i.family("factor")
        value = i.family("value")
        delta = i.family("delta")
        initial_weight = i.sum(weight)
        initial_value = i.sum(weight * value)
        final_weight = i.sum(weight * factor)
        final_value = i.sum(weight * factor * (value + delta))
        joint = i.sum(weight * factor * value)
        shift = i.sum(weight * factor * delta)
        return [
            final_value == joint + shift,
            initial_weight * final_value - final_weight * initial_value
            == (initial_weight * joint - final_weight * initial_value) + initial_weight * shift,
        ]
    return indexed(n, invariant)
"""
    )
    assert result.ok, result.problems
    [theorem] = result.theorems
    book = Book()
    assert book.add(theorem)
    assert not certificates.check(book.data()).problems


def test_sum_of_first_n_odd_numbers_is_n_squared() -> None:
    _check_indexed("""
n = unknown("n")

@theorem
def odd_numbers():
    def invariant(i):
        odd = 2 * i.position + 1
        return [i.sum(odd) == n**2, i.sum(odd, through=True) == (n + 1)**2]
    return indexed(n, invariant)
""")


def test_indexed_sums_and_products_split_at_the_last_term() -> None:
    _check_indexed("""
n = unknown("n")

@theorem
def split_last():
    def invariant(i):
        x = i.family("x")
        return [
            i.sum(x, through=True) == i.sum(x) + x,
            i.product(x, through=True) == i.product(x) * x,
            i.product(2*x) == i.product(2) * i.product(x),
        ]
    return indexed(n, invariant)
""")


def test_indexed_sum_is_linear_with_units() -> None:
    _check_indexed("""
n = unknown("n")
c = unknown("c")

@theorem
def linearity():
    def invariant(i):
        x = i.family("x", "m")
        y = i.family("y", "m")
        return i.sum(c*x + y) == c*i.sum(i.family("x", "m")) + i.sum(y)
    return indexed(n, invariant)
""")


def test_distinct_indexed_families_need_not_have_the_same_sum() -> None:
    result = check("""
n = unknown("n")

@theorem
def wrong():
    return indexed(n, lambda i: i.sum(i.family("x")) == i.sum(i.family("y")))
""")
    assert result.problems
    assert "not kept by every step" in result.problems[0].message


def test_indexed_example_checks_the_generated_start() -> None:
    _check_indexed("""
n = unknown("n")
c = unknown("c")

@theorem
def linear():
    with given(c > 0):
        return indexed(
            n,
            lambda i: i.sum(c * i.family("x")) == c * i.sum(i.family("x")),
            example=[c == 2],
        )
""")


@pytest.mark.parametrize(
    ("comparison", "message"),
    [
        ("i.sum(i.sum(n)) == 0", "cannot contain an indexed sum or product"),
        ('i.product(i.family("x", "m")) == 1', "must be dimensionless"),
        ("i.sum(n, through=1) == 0", "through has to be True or False"),
        ('i.family("x", "m") == i.family("x", "s")', "already has another unit"),
    ],
)
def test_indexed_rejects_invalid_terms(comparison: str, message: str) -> None:
    result = check(f"""
n = unknown("n")

@theorem
def invalid():
    return indexed(n, lambda i: {comparison})
""")
    assert result.problems
    assert message in result.problems[0].message


def test_indexed_values_cannot_cross_into_another_indexed_proof() -> None:
    result = check("""
n = unknown("n")
m = unknown("m")

@theorem
def crossed_scopes():
    def outer(i):
        x = i.family("x")
        return indexed(m, lambda j: j.sum(x) == m * x)
    return indexed(n, outer)
""")
    assert result.problems
    assert "cannot use values from another indexed proof" in result.problems[0].message


@pytest.mark.parametrize(
    ("forgery", "message"),
    [
        ("term", "must start empty and append its term"),
        ("seed", "requires distinct, unrestricted unknowns"),
        ("next", "requires distinct, unrestricted unknowns"),
        ("bounded seed", "requires distinct, unrestricted unknowns"),
    ],
)
def test_certificates_reject_a_forged_indexed_fold_or_family(forgery: str, message: str) -> None:
    book = _check_indexed("""
n = unknown("n")

@theorem
def linearity():
    def invariant(i):
        x = i.family("x")
        y = i.family("y")
        return i.sum(x + y) == i.sum(x) + i.sum(y)
    return indexed(n, invariant)
""")
    data = book.data()
    statement = data["statements"][0]
    indexed = statement["indexed"]
    if forgery == "term":
        indexed["folds"][0][2] = []
    elif forgery == "seed":
        indexed["families"][1][1] = indexed["families"][0][1]
    elif forgery == "next":
        indexed["families"][1][2] = indexed["families"][0][2]
    else:
        seed = indexed["families"][0][1]
        statement["atoms"][seed]["between"] = ["0", "0"]
    checked = certificates.check(data)
    assert checked.problems
    assert message in checked.problems[0]


def _check_indexed(source: str) -> Book:
    result = check(source)
    assert result.ok, result.problems
    [theorem] = result.theorems
    book = Book()
    assert book.add(theorem)
    assert not certificates.check(book.data()).problems
    return book
