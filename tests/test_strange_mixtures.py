"""How `mix` in `examples/` picks between heats from bonds and from electrons.

The electrons here are a small made-up table in the place of `reaction_heats`, which takes minutes.
`carbon_monoxide_and_steam` uses the real one.
"""

from types import SimpleNamespace
from typing import Any

import pytest

from totum import ChemError, Quantity, Reaction, Species, quantity
from totum.checking.library import LIBRARY, check_once
from totum.chemistry.molecules import (
    ammonia,
    carbon_dioxide,
    carbon_monoxide,
    hydrogen,
    nitrogen,
    water,
)

KJ = quantity("1 kJ/mol")
STEAM = carbon_monoxide + water
SHIFTED = carbon_dioxide + hydrogen


@pytest.fixture(scope="module")
def mixtures() -> Any:
    path = LIBRARY.parents[1] / "examples" / "strange_mixtures.totum.py"
    result = check_once(path)
    assert result.ok, result.problems
    return result.public


def _electrons(**energies: int) -> Any:
    """Something that answers like `reaction_heats`, with these made-up energies in kJ/mol."""
    names = {
        "CO": carbon_monoxide,
        "H2O": water,
        "CO2": carbon_dioxide,
        "H2": hydrogen,
        "N2": nitrogen,
        "NH3": ammonia,
    }
    table: dict[Species, Quantity] = {names[name]: n * KJ for name, n in energies.items()}

    def swinging(species: Species) -> Quantity:
        if species not in table:
            raise ChemError(f"{species} is not listed")
        return table[species]

    def heat(r: Reaction) -> Quantity:
        after, before = (
            sum((n * table[s] for s, n in side.amounts.items()), 0 * KJ)
            for side in (r.products, r.reactants)
        )
        return after - before

    return SimpleNamespace(swinging=swinging, heat=heat)


def test_electrons_decide_where_every_molecule_is_listed(mixtures: Any) -> None:
    """The heat is theirs alone: that from bonds, +90, is in no part of it."""
    found = mixtures.mix(STEAM, electrons=_electrons(CO=0, H2O=0, CO2=-30, H2=-7))
    assert found.end == SHIFTED
    assert found.heat == -37 * KJ
    assert found.rests_on == mixtures.by_electrons
    assert found.unlisted == []


def test_electrons_may_also_say_that_nothing_happens(mixtures: Any) -> None:
    for uphill in (0, 5):
        found = mixtures.mix(STEAM, electrons=_electrons(CO=0, H2O=0, CO2=uphill, H2=0))
        assert found.end == STEAM
        assert found.heat == 0 * KJ
        assert found.rests_on == mixtures.by_electrons


def test_one_molecule_that_is_not_listed_sends_the_whole_answer_back_to_bonds(
    mixtures: Any,
) -> None:
    found = mixtures.mix(STEAM, electrons=_electrons(CO=0, H2O=0, H2=-1000))
    plain = mixtures.mix(STEAM)
    assert found.unlisted == [carbon_dioxide]
    assert found.rests_on == plain.rests_on == mixtures.by_bonds
    assert (found.end, found.heat) == (plain.end, plain.heat) == (STEAM, 0 * KJ)


def test_a_molecule_that_could_not_come_out_need_not_be_listed(mixtures: Any) -> None:
    """Hydrogen peroxide fits into CO and steam, but then a lone carbon would be left over."""
    found = mixtures.mix(STEAM, electrons=_electrons(CO=0, H2O=0, CO2=0, H2=0))
    assert found.rests_on == mixtures.by_electrons


def test_hydrazine_keeps_ammonia_on_bonds(mixtures: Any) -> None:
    found = mixtures.mix(nitrogen + 3 * hydrogen, electrons=_electrons(N2=0, H2=0, NH3=0))
    assert found.unlisted == [mixtures.hydrazine]
    assert found.rests_on == mixtures.by_bonds
    assert found.end == 2 * ammonia


def test_each_mixture_of_the_same_atoms_is_tried_once(mixtures: Any) -> None:
    """Ten hydrogens as H2, and as a made-up H4: 5 and 0, 3 and 1, or 1 and 2."""
    ways = mixtures.mixtures((10,), [("H2", (2,)), ("H4", (4,))])
    assert sorted((way.get("H2", 0), way.get("H4", 0)) for way in ways) == [(1, 2), (3, 1), (5, 0)]
