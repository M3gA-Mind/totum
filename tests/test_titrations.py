"""What the program on titrations refuses, and cases beyond its theorems."""

import pytest

from totum import ChemError, exact, quantity, use

t = use("titrations")


def test_a_negative_amount_is_refused() -> None:
    with pytest.raises(ChemError, match="total must not be below zero"):
        t.hydrogen_between(exact(-1), t.phosphoric_constants)
    with pytest.raises(ChemError, match="base must not be below zero"):
        t.hydrogen_between(exact(1), t.phosphoric_constants, base=exact(-1))


def test_a_solution_beyond_the_search_is_refused_and_not_guessed() -> None:
    with pytest.raises(ChemError, match="more basic than pH 15"):
        t.hydrogen_between(exact(0), (), base=exact(100))
    with pytest.raises(ChemError, match="more acidic than pH -1"):
        t.hydrogen_between(exact(0), (), strong_acid=exact(100))


def test_a_missing_activity_coefficient_is_named() -> None:
    gammas = t.davies_ions(quantity("0.1 mol/kg"), 1)
    with pytest.raises(ChemError, match="no activity coefficient is given for charge 2"):
        t.hydrogen_between(exact("0.05"), t.carbonic_constants, gammas=gammas)


def test_a_titration_needs_concentrations_and_volumes_with_units() -> None:
    with pytest.raises(ChemError):
        t.titration_ph(
            exact("0.1"),
            quantity("25 mL"),
            t.acetic_constants,
            quantity("0.1 mol/L"),
            quantity("1 mL"),
        )


def test_the_ionic_strength_of_a_negative_molality_is_refused() -> None:
    with pytest.raises(ChemError, match="must not be below zero"):
        t.davies_coefficient(quantity("-0.1 mol/kg"), 1, 1)


def test_the_enclosure_is_narrow_and_holds_the_ph_of_pure_water() -> None:
    low, high = t.hydrogen_between(exact(0), ())
    # H+ times OH- is the constant of water, so the root squared is that constant.
    assert low * low < exact("0.991e-14") < high * high
    assert (high - low) / low < exact("1e-5")


def test_the_laws_of_activity_refuse_ions_of_larger_charge_and_stronger_solutions() -> None:
    one = quantity("0.05 mol/kg")
    assert t.davies.applies(exact("0.8"), one, 1, 1)
    assert not t.davies.applies(exact("0.8"), one, 2, 2)
    assert not t.extended_debye_hueckel.applies(exact("0.8"), quantity("0.15 mol/kg"), 1, 1)


def test_a_negative_total_of_a_second_acid_is_refused() -> None:
    with pytest.raises(ChemError, match="total must not be below zero"):
        t.hydrogen_between(
            exact("0.1"), t.acetic_constants, others=[(exact(-1), t.carbonic_constants)]
        )


def test_a_second_acid_lowers_the_ph_of_the_first() -> None:
    # Adding 0.1 mol/L of a second acid lowers the pH from what the first has alone.
    c = exact("0.1")
    alone = t.ph_of(c, t.acetic_constants)
    mixed = t.ph_of(c, t.acetic_constants, others=[(c, t.carbonic_constants)])
    assert mixed.value < alone.value
