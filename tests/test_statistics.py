"""Exact statistical calculations and the cases they refuse."""

import pytest

from totum import ChemError, exact, use


def test_least_squares_line_is_checked_by_its_normal_equations() -> None:
    statistics = use("statistics")
    points = ((0, 1), (1, 2), (2, 2))
    intercept, slope = statistics.least_squares_line(points)

    assert (intercept, slope) == (exact("7/6"), exact("1/2"))
    assert statistics.line_satisfies_normal_equations(points, intercept, slope)


def test_least_squares_line_refuses_a_non_unique_fit() -> None:
    statistics = use("statistics")
    with pytest.raises(ChemError, match="at least two different x values"):
        statistics.least_squares_line(((1, 2), (1, 3)))


def test_bayes_refuses_an_observation_impossible_under_every_hypothesis() -> None:
    statistics = use("statistics")
    with pytest.raises(ChemError, match="zero chance under every hypothesis"):
        statistics.bayes({"a": exact("1/2"), "b": exact("1/2")}, {"a": 0, "b": 0})


def test_binomial_tail_is_an_exact_finite_sum() -> None:
    statistics = use("statistics")
    assert statistics.binomial_tail(3, 4, exact("1/2")) == exact("5/16")


def test_binomial_test_has_exact_probability_ordered_and_one_sided_tails() -> None:
    statistics = use("statistics")

    assert statistics.binomial_test(3, 4, exact("1/2")) == exact("5/8")
    assert statistics.binomial_test(3, 4, exact("1/2"), alternative="greater") == exact("5/16")
    assert statistics.binomial_test(3, 4, exact("1/2"), alternative="less") == exact("15/16")
    assert statistics.binomial_test_is_a_chance(3, 4, exact("1/2"), "two-sided")
    assert not statistics.binomial_test_is_a_chance.applies(-1, 4, exact("1/2"), "two-sided")


def test_binomial_test_refuses_unknown_alternative() -> None:
    statistics = use("statistics")
    with pytest.raises(ChemError, match="alternative must be 'less', 'greater', or 'two-sided'"):
        statistics.binomial_test(3, 4, exact("1/2"), alternative="not-sided")


def test_statistical_calculations_reject_floats() -> None:
    statistics = use("statistics")
    with pytest.raises(ChemError, match=r"must be exact; use `exact\(\.\.\.\)`"):
        statistics.least_squares_line(((0.0, 1), (1, 2)))


def test_binomial_test_requires_an_exact_rational_null_chance() -> None:
    statistics = use("statistics")
    with pytest.raises(ChemError, match="null chance must be an exact rational number"):
        statistics.binomial_test(3, 4, "1/2")
    assert not statistics.binomial_test_is_a_chance.applies(3, 4, "1/2", "two-sided")


def test_the_union_and_first_moment_bounds_hold_for_any_overlap() -> None:
    probability = use("probability")
    assert probability.at_most_the_sum(exact("1/2"), [exact("1/4"), exact("1/4")])
    assert not probability.at_most_the_sum(exact("3/4"), [exact("1/4"), exact("1/4")])
    two_flips = {0: exact("1/4"), 1: exact("1/2"), 2: exact("1/4")}
    assert probability.at_most_the_expected_count(exact("3/4"), probability.mean(two_flips))
    assert not probability.at_most_the_sum.applies(exact("1/2"), [exact("-1/4")])
    assert not probability.at_most_the_expected_count.applies(exact("5/4"), 2)
