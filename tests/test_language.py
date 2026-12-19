from fractions import Fraction

import pytest

from totum import (
    C,
    ChemError,
    Fe,
    H,
    Mn,
    N,
    Na,
    O,
    Reaction,
    S,
    Structure,
    Tc,
    TheoremError,
    amount,
    balance,
    balanced,
    charge,
    conserved,
    count,
    describe,
    electron,
    exact,
    ion,
    mass,
    measured,
    molecule,
    quantity,
    reaction,
    simulate,
    theorem,
)
from totum.elements import ELEMENTS

HYDROGEN, OXYGEN, WATER = molecule(H * 2), molecule(O * 2), molecule(H * 2 + O)
METHANE, CARBON_DIOXIDE = molecule(C + H * 4), molecule(C + O * 2)
IRON_2, IRON_3 = ion(Fe, +2), ion(Fe, +3)
PAIR, SINGLE = molecule(N * 2 + O * 4), molecule(N + O * 2)
SULFATE = ion(S + O * 4, -2)
BURN = METHANE + 2 * OXYGEN >> CARBON_DIOXIDE + 2 * WATER
VESSEL = 5 * METHANE + 6 * OXYGEN


def test_the_element_table_is_complete() -> None:
    assert len(ELEMENTS) == 118
    known = {"H": 1, "Fe": 26, "Ag": 47, "Nd": 60, "Au": 79, "U": 92, "Og": 118}
    assert {symbol: ELEMENTS[symbol].number for symbol in known} == known
    weights = {"Cl": "35.45", "Ag": "107.87", "Au": "196.97", "U": "238.03"}
    assert {symbol: ELEMENTS[symbol].weight for symbol in weights} == {
        symbol: Fraction(weight) for symbol, weight in weights.items()
    }


def test_mass_is_exact() -> None:
    assert mass(H * 2 + S + O * 4) == exact("98.072")
    assert mass(2 * WATER) == 2 * mass(WATER)


def test_mass_needs_a_standard_weight() -> None:
    with pytest.raises(ChemError, match="Tc has no standard atomic weight"):
        mass(Tc + O * 2)
    assert "unknown (Tc has no standard atomic weight)" in describe(Tc + O * 2)


def test_counts_atoms_charge_and_amounts() -> None:
    assert count(O, 2 * molecule(H * 2 + S + O * 4)) == 8
    assert count(N, WATER) == 0
    assert charge(2 * ion(Na, +1) + SULFATE) == 0
    assert amount(OXYGEN, 2 * HYDROGEN + 3 * OXYGEN) == 3
    assert amount(N * 2, OXYGEN) == 0


@pytest.mark.parametrize("value", [O * 2, O + H, WATER, "O"])
def test_count_needs_an_element(value: Structure) -> None:
    with pytest.raises(ChemError, match="name one element"):
        count(value, WATER)


def test_describe() -> None:
    expected = "SO4^2-\n  atoms: S: 1, O: 4\n  charge: -2\n  mass: 96.056 g/mol"
    assert describe(SULFATE) == expected
    assert "atoms: none" in describe(electron)


def test_rejects_unbalanced_atoms_and_charge() -> None:
    with pytest.raises(ChemError, match="H: 4 on the left, 2 on the right"):
        reaction(METHANE + OXYGEN >> CARBON_DIOXIDE + WATER)
    with pytest.raises(ChemError, match="charge: 2 on the left, 3 on the right"):
        reaction(IRON_2 >> IRON_3)
    assert not balanced(IRON_2 >> IRON_3)


@pytest.mark.parametrize(
    ("unbalanced", "answer"),
    [
        (
            molecule(C * 3 + H * 8) + OXYGEN >> CARBON_DIOXIDE + WATER,
            "C3H8 + 5 O2 -> 3 CO2 + 4 H2O",
        ),
        (
            molecule(C * 2 + H * 6) + OXYGEN >> CARBON_DIOXIDE + WATER,
            "2 C2H6 + 7 O2 -> 4 CO2 + 6 H2O",
        ),
        (
            ion(Mn + O * 4, -1) + IRON_2 + ion(H, +1) >> ion(Mn, +2) + IRON_3 + WATER,
            "MnO4^- + 5 Fe^2+ + 8 H^+ -> Mn^2+ + 5 Fe^3+ + 4 H2O",
        ),
        (IRON_2 >> IRON_3 + electron, "Fe^2+ -> Fe^3+ + e^-"),
    ],
)
def test_balance_finds_the_coefficients(unbalanced: Reaction, answer: str) -> None:
    assert str(balance(unbalanced)) == answer


@pytest.mark.parametrize(
    ("impossible", "message"),
    [
        (HYDROGEN >> OXYGEN, "no coefficients"),
        (WATER + HYDROGEN >> OXYGEN, "no positive coefficients"),
        (molecule(C) + OXYGEN >> molecule(C + O) + CARBON_DIOXIDE, "not unique"),
    ],
)
def test_balance_explains_failure(impossible: Reaction, message: str) -> None:
    with pytest.raises(ChemError, match=message):
        balance(impossible)


def test_simulation_stops_when_a_reactant_runs_out() -> None:
    after = simulate([BURN], VESSEL, steps=100)
    assert after == 2 * METHANE + 3 * CARBON_DIOXIDE + 6 * WATER
    assert conserved(VESSEL, after)


def test_simulation_respects_the_step_limit_and_order() -> None:
    assert simulate([BURN], VESSEL, steps=0) == VESSEL
    forward = reaction(PAIR >> 2 * SINGLE)
    assert simulate([forward, forward.reverse()], PAIR, steps=2) == 1 * PAIR


def test_simulation_rejects_bad_input() -> None:
    with pytest.raises(ChemError, match="not balanced"):
        simulate([HYDROGEN >> WATER], HYDROGEN, steps=1)
    with pytest.raises(ChemError, match="negative"):
        simulate([BURN], METHANE, steps=-1)


@pytest.mark.parametrize("value", ["ten", "1/0", 18.015])
def test_exact_rejects_what_it_cannot_represent(value: str) -> None:
    with pytest.raises(ChemError):
        exact(value)


def test_theorem_keeps_its_name_and_statement() -> None:
    @theorem
    def neutral() -> bool:
        """Water is neutral."""
        return charge(WATER) == 0

    assert (neutral.name, neutral.statement) == ("neutral", "Water is neutral.")


def test_theorem_rejects_false_and_non_boolean_claims() -> None:
    with pytest.raises(TheoremError, match="is false"):
        theorem(lambda: False)
    with pytest.raises(TheoremError, match="must return True or False"):
        theorem(lambda: 1)  # type: ignore[arg-type, return-value]


def test_exact_keeps_a_number_that_is_already_exact() -> None:
    third = exact("1/3")
    assert exact(third) == third
    assert exact(exact(90)) == 90


def test_exact_asks_for_quotes_only_where_digits_could_be_lost() -> None:
    with pytest.raises(ChemError, match=r'write exact\("0.5"\) with quotes'):
        exact(0.5)  # type: ignore[arg-type]
    for value in (quantity("3 m"), measured("1.0(1)", "a test"), None, True):
        with pytest.raises(ChemError, match="is not an exact number") as caught:
            exact(value)  # type: ignore[arg-type]
        assert "quotes" not in str(caught.value)


def test_the_words_of_the_proofs_are_words_of_the_language() -> None:
    """Each new word is in `totum.language` with the rest of the vocabulary, and is the same."""
    import totum
    from totum import language

    for word in (
        "integral",
        "least",
        "greatest",
        "geometric_sum",
        "counted_geometric_sum",
        "power_series_tail",
        "encloses",
        "enclosure",
        "comes_back",
        "increases",
        "mean_value",
        "taylor_bound",
    ):
        assert getattr(language, word) is getattr(totum, word)
