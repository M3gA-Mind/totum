"""Checks on the physical inputs to the chemistry derivations."""

import pytest

from totum import C, ChemError, H, O, agrees, carbon_dioxide, carbon_monoxide, exact, quantity, use


def test_the_same_element_must_be_in_both_formulas() -> None:
    ratio = use("matter").mass_ratio_at_fixed_element
    assert ratio(O, C, carbon_monoxide, carbon_dioxide) == 2
    for first, second in ((C, H), (C, C)):
        with pytest.raises(ChemError, match="two different elements present"):
            ratio(first, second, carbon_monoxide, carbon_dioxide)


def test_effusion_ratio_reverses_with_the_masses() -> None:
    ratio = use("effusion").rate_ratio
    one = quantity("1e-26 kg")
    assert ratio(9 * one, one) == exact("1/3")
    assert ratio(one, 9 * one) == 3
    with pytest.raises(ChemError, match="both masses"):
        ratio(0 * one, one)


def test_integrated_rates_accept_concentrations_with_units() -> None:
    rates = use("kinetics")
    start, time = quantity("2 mol/L"), quantity("1 s")
    assert rates.left_zero_order(start, start / time, time) == 0 * start
    assert rates.left_third_order(start, quantity("1 L^2 mol^-2 s^-1"), time) == start / 3
    assert agrees(
        rates.left_pseudo_first_order(start, quantity("1 L/mol/s"), start, time),
        rates.left_first_order(start, quantity("2 s^-1"), time),
    )


def test_rates_refuse_unphysical_intervals() -> None:
    rates = use("kinetics")
    with pytest.raises(ChemError, match="through depletion"):
        rates.left_zero_order(2, 1, 3)
    with pytest.raises(ChemError, match="nonnegative time"):
        rates.left_third_order(1, 1, -1)
    with pytest.raises(ChemError, match="positive start, rate and partner"):
        rates.left_pseudo_first_order(1, 1, 0, 1)


def test_integration_does_not_read_a_condition_as_elapsed_time() -> None:
    rates = use("kinetics")
    for left in (
        rates.left_zero_order,
        rates.left_first_order,
        rates.left_second_order,
        rates.left_third_order,
    ):
        with pytest.raises(ChemError, match="time"):
            left(1, 1, False)


def test_binding_ratios_distinguish_the_two_modes_of_inhibition() -> None:
    models = use("catalysts")
    assert models.competitive_inhibition(3, 2, exact("1/6"), exact("1/2"))
    assert not models.pure_noncompetitive_inhibition(3, 2, exact("1/6"), exact("1/2"))
    assert models.pure_noncompetitive_inhibition(3, 2, exact("1/12"), exact("1/4"))
    assert not models.lineweaver_burk.applies(2, 0, 1, 1, 1)
    with pytest.raises(ChemError, match="positive whole number"):
        models.hill_activity(1, 1, 0)
    with pytest.raises(ChemError, match="positive half point"):
        models.hill_activity(1, 0, 2)
    with pytest.raises(ChemError, match="True"):
        models.hill_activity(1, 1, True)
