"""Building molecules, mixtures, and reactions out of variables."""

from collections.abc import Callable
from typing import Any

import pytest

import totum
from totum import (
    Ca,
    ChemError,
    Cl,
    Fe,
    H,
    N,
    Na,
    O,
    P,
    S,
    Structure,
    electron,
    ion,
    molecule,
    reaction,
)
from totum.chemistry.atoms import C, __all__
from totum.chemistry.elements import ELEMENTS

HYDROGEN, OXYGEN, WATER = molecule(H * 2), molecule(O * 2), molecule(H * 2 + O)


def atoms(structure: Structure) -> dict[str, int]:
    return {element.symbol: n for element, n in structure.atoms.items()}


def test_every_element_is_a_variable_named_by_its_symbol() -> None:
    assert set(ELEMENTS) == set(__all__)
    for symbol in ELEMENTS:
        assert atoms(getattr(totum, symbol)) == {symbol: 1}


def test_adding_atoms_builds_one_molecule() -> None:
    methyl = C + H * 3
    assert atoms(Ca + (O + H) * 2) == {"Ca": 1, "O": 2, "H": 2}
    assert atoms((methyl * 2 + N) * 3 + P) == {"C": 6, "H": 18, "N": 3, "P": 1}
    assert str(Ca + (O + H) * 2) == "Ca(OH)2"
    assert str(methyl + C + H * 2 + O + H) == "CH3CH2OH"


def test_there_is_one_way_to_write_a_run_of_atoms() -> None:
    assert H + H + O == H * 2 + O == 2 * H + O
    assert (O + H) * 1 == O + H
    assert str(H * 2 * 3) == "(H2)3"


def test_formulas_compare_by_their_atoms_and_charge() -> None:
    assert H * 2 + O == WATER
    assert WATER == H * 2 + O
    assert hash(H * 2 + O) == hash(WATER)
    assert Na != ion(Na, +1)
    assert ion(Na, +1) != ion(Na, +2)
    assert molecule(C + O) == molecule(O + C)
    assert hash(molecule(C + O)) == hash(O + C)
    assert Ca + (O + H) * 2 == H * 2 + O * 2 + Ca
    assert WATER != 18


def test_charges_print_after_the_formula() -> None:
    assert str(ion(S + O * 4, -2)) == "SO4^2-"
    assert str(ion(Na, +1)) == "Na^+"
    assert str(electron) == "e^-"


def test_adding_molecules_makes_a_mixture() -> None:
    assert str(2 * ion(Cl, -1) + WATER) == "2 Cl^- + H2O"
    assert HYDROGEN + OXYGEN + HYDROGEN == OXYGEN + 2 * HYDROGEN
    assert HYDROGEN * 2 == 2 * HYDROGEN
    assert 2 * (HYDROGEN + OXYGEN) == 2 * HYDROGEN + 2 * OXYGEN
    assert str(WATER >> WATER) == "H2O -> H2O"


# These stand for mistakes that a type checker would also catch, so they have no type.
loose: Any = H * 2
water: Any = WATER
text: Any = "H2O"


@pytest.mark.parametrize(
    "action",
    [
        lambda: loose >> water,
        lambda: loose + water,
        lambda: water + loose,
        lambda: 2 * water + loose,
        lambda: water >> loose,
        lambda: 2 * water >> loose,
    ],
)
def test_loose_atoms_cannot_react(action: Callable[[], object]) -> None:
    with pytest.raises(ChemError, match=r"H2 is a group of atoms.*wrap it in molecule"):
        action()


@pytest.mark.parametrize(
    ("action", "message"),
    [
        (lambda: H * 0, "the number of atoms must be positive, not 0"),
        (lambda: 0 * water, "a coefficient must be positive, not 0"),
        (lambda: ion(Fe, 0), "use molecule"),
        (lambda: molecule(text), r"cannot use 'H2O' here; build it from variables"),
        (lambda: molecule(water), "build it from variables"),
        (lambda: ion(text, 1), "build it from variables"),
        (lambda: reaction(text), r"such as 2 \* hydrogen \+ oxygen >> 2 \* water"),
    ],
)
def test_rejects_what_is_not_chemistry(action: Callable[[], object], message: str) -> None:
    with pytest.raises(ChemError, match=message):
        action()


@pytest.mark.parametrize(
    "action",
    [
        lambda: loose * 0.5,
        lambda: loose + 1,
        lambda: 0.5 * water,
        lambda: water + 1,
        lambda: water >> 1,
    ],
)
def test_operators_reject_plain_numbers(action: Callable[[], object]) -> None:
    with pytest.raises(TypeError):
        action()
