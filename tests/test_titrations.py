"""What the program on titrations refuses, and cases beyond its theorems."""

from types import SimpleNamespace

import pytest

from totum import ChemError, exact, quantity, use


@pytest.fixture(scope="module")
def titrations() -> SimpleNamespace:
    return use("titrations")


def test_a_negative_amount_is_refused(titrations: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="total must not be below zero"):
        titrations.hydrogen_between(exact(-1), titrations.phosphoric_constants)
    with pytest.raises(ChemError, match="base must not be below zero"):
        titrations.hydrogen_between(exact(1), titrations.phosphoric_constants, base=exact(-1))


def test_a_solution_beyond_the_search_is_refused_and_not_guessed(
    titrations: SimpleNamespace,
) -> None:
    with pytest.raises(ChemError, match="more basic than pH 15"):
        titrations.hydrogen_between(exact(0), (), base=exact(100))
    with pytest.raises(ChemError, match="more acidic than pH -1"):
        titrations.hydrogen_between(exact(0), (), strong_acid=exact(100))


def test_a_missing_activity_coefficient_is_named(titrations: SimpleNamespace) -> None:
    gammas = titrations.davies_ions(quantity("0.1 mol/kg"), 1)
    with pytest.raises(ChemError, match="no activity coefficient is given for charge 2"):
        titrations.hydrogen_between(exact("0.05"), titrations.carbonic_constants, gammas=gammas)


def test_a_titration_needs_concentrations_and_volumes_with_units(
    titrations: SimpleNamespace,
) -> None:
    with pytest.raises(ChemError):
        titrations.titration_ph(
            exact("0.1"),
            quantity("25 mL"),
            titrations.acetic_constants,
            quantity("0.1 mol/L"),
            quantity("1 mL"),
        )


def test_the_ionic_strength_of_a_negative_molality_is_refused(titrations: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="must not be below zero"):
        titrations.davies_coefficient(quantity("-0.1 mol/kg"), 1, 1)


def test_the_enclosure_is_narrow_and_holds_the_ph_of_pure_water(
    titrations: SimpleNamespace,
) -> None:
    low, high = titrations.hydrogen_between(exact(0), ())
    # H+ times OH- is the constant of water, so the root squared is that constant.
    assert low * low < exact("0.991e-14") < high * high
    assert (high - low) / low < exact("1e-5")


def test_the_laws_of_activity_refuse_ions_of_larger_charge_and_stronger_solutions(
    titrations: SimpleNamespace,
) -> None:
    one = quantity("0.05 mol/kg")
    assert titrations.davies.applies(exact("0.8"), one, 1, 1)
    assert not titrations.davies.applies(exact("0.8"), one, 2, 2)
    assert not titrations.extended_debye_hueckel.applies(
        exact("0.8"), quantity("0.15 mol/kg"), 1, 1
    )


def test_a_negative_total_of_a_second_acid_is_refused(titrations: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="total must not be below zero"):
        titrations.hydrogen_between(
            exact("0.1"),
            titrations.acetic_constants,
            others=[(exact(-1), titrations.carbonic_constants)],
        )


def test_a_second_acid_lowers_the_ph_of_the_first(titrations: SimpleNamespace) -> None:
    # Adding 0.1 mol/L of a second acid lowers the pH from what the first has alone.
    c = exact("0.1")
    alone = titrations.ph_of(c, titrations.acetic_constants)
    mixed = titrations.ph_of(
        c, titrations.acetic_constants, others=[(c, titrations.carbonic_constants)]
    )
    assert mixed.value < alone.value
