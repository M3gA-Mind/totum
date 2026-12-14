"""What the glasses program refuses, and the numbers it gives back."""

import pytest

from totum import ChemError, exact, quantity, use


def test_a_viscosity_at_or_below_t0_is_refused() -> None:
    glasses = use("glasses")
    for kelvin in ("125.2 K", "100 K"):
        with pytest.raises(ChemError, match="no meaning below it"):
            glasses.log_viscosity(quantity(kelvin), glasses.glycerol_fit)


def test_a_fit_is_refused_by_the_law_of_the_other_form() -> None:
    glasses = use("glasses")
    one = quantity("1 Pa s")
    with pytest.raises(ChemError, match="use arrhenius_flow"):
        glasses.vogel_fulcher_tammann(one, quantity("1500 K"), glasses.silica_fit)
    with pytest.raises(ChemError, match="use vogel_fulcher_tammann"):
        glasses.arrhenius_flow(one, quantity("273.15 K"), glasses.glycerol_fit)


def test_a_temperature_outside_the_fit_is_not_in_the_range() -> None:
    glasses = use("glasses")
    warm = quantity("293.15 K")
    assert not glasses.vogel_fulcher_tammann.applies(
        quantity("1.4 Pa s"), warm, glasses.glycerol_fit
    )


def test_the_glass_transition_of_an_arrhenius_fit_has_fragility_b_over_tg() -> None:
    glasses = use("glasses")
    fit = glasses.silica_fit
    assert glasses.fragility(fit) * glasses.glass_transition(fit) == fit.b


def test_the_excess_entropy_is_refused_above_melting_and_at_zero() -> None:
    glasses = use("glasses")
    for kelvin in ("330 K", "0 K"):
        with pytest.raises(ChemError, match="not above 0 K and at most the melting point"):
            glasses.excess_entropy(quantity(kelvin), glasses.terphenyl_heat)


def test_the_kauzmann_search_needs_a_start_that_is_below_zero_entropy() -> None:
    glasses = use("glasses")
    with pytest.raises(ChemError, match="not negative at 250 K"):
        glasses.kauzmann_bracket(glasses.terphenyl_heat, "250 K")


def test_the_maxwell_time_needs_a_positive_viscosity_and_modulus() -> None:
    glasses = use("glasses")
    with pytest.raises(ChemError, match="above zero"):
        glasses.maxwell_time(quantity("0 Pa s"), quantity("30 GPa"))


def test_a_ball_must_be_heavier_than_the_liquid_to_measure_viscosity() -> None:
    glasses = use("glasses")
    with pytest.raises(ChemError, match="heavier than the liquid"):
        glasses.falling_sphere_viscosity(
            quantity("1 mm"), quantity("500 kg/m^3"), quantity("1000 kg/m^3"), quantity("1 mm/s")
        )


def test_the_fragility_of_no_liquid_is_below_seventeen() -> None:
    glasses = use("glasses")
    assert glasses.minimum_fragility == 17
    assert glasses.fragility(glasses.silica_fit) > exact(17)
