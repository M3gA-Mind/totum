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


def test_statistical_calculations_reject_floats() -> None:
    statistics = use("statistics")
    with pytest.raises(ChemError, match=r"must be exact; use `exact\(\.\.\.\)`"):
        statistics.least_squares_line(((0.0, 1), (1, 2)))
