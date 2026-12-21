"""Drawing molecules with bonds, and telling them apart."""

from collections.abc import Callable
from typing import Any

import pytest

from totum import (
    B,
    Br,
    C,
    ChemError,
    Cl,
    F,
    Fe,
    H,
    I,
    Li,
    N,
    Na,
    O,
    P,
    S,
    Species,
    anticlockwise,
    bond,
    charge,
    clockwise,
    count,
    describe,
    double,
    formula,
    ion,
    mass,
    molecule,
    reaction,
    read_smiles,
    ring,
    same_bonds,
    simulate,
    single,
    triple,
    water,
)
from totum.chemistry.bonding import electrons_outside_the_core
from totum.chemistry.elements import ELEMENTS
from totum.chemistry.graphs import Graph, holds, match

METHYL = C(H * 3)
ETHANOL, ETHER = molecule(METHYL - C(H * 2) - O - H), molecule(METHYL - O - METHYL)


def graph(value: Species) -> Graph:
    assert value.graph is not None
    return value.graph


def test_one_molecule_can_be_drawn_in_many_ways() -> None:
    for drawing in (O(H * 2), O(H, H), H - O(H), H - O - H, H - single - O - single - H):
        assert molecule(drawing) == water
        assert drawing == H - O - H
        assert hash(molecule(drawing)) == hash(water)
    assert H - O - C(H * 2) - METHYL == ETHANOL != ETHER


def test_a_drawing_with_no_wrapper_counts_as_a_molecule() -> None:
    assert mass(H - O - H) == mass(water)
    assert count(O, H - O - O - H) == 2
    assert "H2O" in describe(H - O - H)


def test_both_drawings_of_benzene_are_one_molecule() -> None:
    first = ring(C(H) - double - C(H) - C(H) - double - C(H) - C(H) - double - C(H))
    second = ring(C(H) - C(H) - double - C(H) - C(H) - double - C(H) - C(H), double)
    assert molecule(first) == molecule(second)


def test_moving_charges_around_a_drawing_changes_nothing() -> None:
    acetate = METHYL - C(double - O) - O(charge=-1)
    assert ion(acetate) == ion(METHYL - C(O(charge=-1)) - double - O)
    azide = N(charge=-1) - double - N(charge=1) - double - N(charge=-1)
    assert ion(azide) == ion(N - triple - N(charge=1) - N(charge=-2))


def test_unpaired_electrons_make_a_different_molecule() -> None:
    assert O - double - O != O(unpaired=1) - O(unpaired=1)


def test_a_formula_and_a_drawing_with_the_same_atoms_cannot_be_compared() -> None:
    with pytest.raises(ChemError, match=r"one is the formula C2H6O.*compare formula\(\.\.\.\)"):
        assert molecule(C * 2 + H * 6 + O) == ETHANOL
    with pytest.raises(ChemError, match="several molecules can share a formula"):
        water + molecule(H * 2 + O)
    assert formula(ETHANOL) == C * 2 + H * 6 + O
    assert water != molecule(H * 2 + O * 2)
    assert water != ion(H * 2 + O, 1)


def test_a_single_atom_is_the_same_with_or_without_a_drawing() -> None:
    assert ion(Na(charge=1)) == ion(Na, 1)
    assert hash(ion(Na(charge=1))) == hash(ion(Na, 1))
    with pytest.raises(ChemError, match="cannot tell"):
        assert molecule(Cl(unpaired=1)) == molecule(Cl)


def test_formula_keeps_the_charge() -> None:
    ammonium = ion(N(H * 4, charge=1))
    assert formula(ammonium) == ion(N + H * 4, 1)
    assert str(ammonium) == "NH4^+"


def test_isomers_stay_apart_in_mixtures_and_reactions() -> None:
    turn = reaction(ETHANOL >> ETHER)
    after = simulate([turn], 3 * ETHANOL, steps=2)
    assert after == ETHANOL + 2 * ETHER


def hands() -> tuple[Species, Species]:
    return (
        molecule(C(METHYL, H, F, Cl, turn=clockwise)),
        molecule(C(METHYL, H, F, Cl, turn=anticlockwise)),
    )


def test_mirror_images_differ_but_have_the_same_bonds() -> None:
    one, other = hands()
    assert one != other
    assert same_bonds(one, other)
    assert not same_bonds(ETHANOL, ETHER)
    # Swapping two neighbours in the text swaps the hand too.
    assert one == C(METHYL, F, H, Cl, turn=anticlockwise)
    assert one == C(METHYL, F, Cl, H, turn=clockwise)
    assert one == C(F, METHYL, H, Cl, turn=clockwise)


def test_a_hand_that_only_one_drawing_states_leaves_them_undecided() -> None:
    plain = molecule(C(METHYL, H, F, Cl))
    with pytest.raises(ChemError, match=r"one says which way round.*same_bonds"):
        assert hands()[0] == plain
    assert same_bonds(hands()[0], plain)


def test_tartaric_acid_has_three_forms() -> None:
    def acid(first: Any, second: Any) -> Species:
        half = C(double - O, O - H)
        return molecule(
            half - C(H, O - H, turn=first) - C(H, O - H, turn=second) - C(double - O, O - H)
        )

    turns = (clockwise, anticlockwise)
    forms = {acid(a, b) for a in turns for b in turns}
    assert len(forms) == 3


def test_cis_and_trans_differ() -> None:
    cis, trans = (molecule(F - C(H) - order - C(H) - Cl) for order in (double.cis, double.trans))
    assert cis != trans
    assert same_bonds(cis, trans)
    assert cis == Cl - C(H) - double.cis - C(H) - F
    assert cis == H - C(F) - double.cis - C(Cl) - H
    assert cis == H - C(F) - double.trans - C(H) - Cl


def test_bonds_close_rings() -> None:
    a, b = bond(), bond()
    cyclopropane = C(H * 2, a) - C(H * 2) - C(H * 2, a)
    assert cyclopropane == ring(C(H * 2) - C(H * 2) - C(H * 2))
    with pytest.raises(ChemError, match="or to an atom twice"):
        C(H, a, b) - C(H * 2) - C(H, a, b)
    phenyl = ring(C - double - C(H) - C(H) - double - C(H) - C(H) - double - C(H))
    assert phenyl - phenyl == read_smiles("c1ccccc1-c1ccccc1")
    assert METHYL - phenyl == phenyl - METHYL == read_smiles("Cc1ccccc1")


def test_isotopes_are_their_own_kind_of_atom() -> None:
    heavy = molecule(H(isotope=2) - O - H(isotope=2))
    assert heavy != water
    assert str(heavy) == "[2H]2O"
    assert count(H, heavy) == count(H(isotope=2), heavy) == 2
    assert count(H(isotope=2), water) == 0
    with pytest.raises(ChemError, match=r"\[2H\] has no standard atomic weight; look its mass up"):
        mass(heavy)
    with pytest.raises(ChemError, match="C has no isotope 5: it has 6 protons"):
        C(isotope=5)


@pytest.mark.parametrize(
    "drawing",
    [
        B(H * 3),
        B(F * 4, charge=-1),
        S(F * 6),
        S(F * 4),
        P(Cl * 5),
        O(H * 3, charge=1),
        C(H * 3, charge=1),
        C(H * 3, charge=-1),
        C(H * 3, unpaired=1),
        C(H * 2, unpaired=2),
        I(I, I, charge=-1),
        Li - H,
        Fe(Cl, Cl),
        Cl(double - O, double - O, double - O, O - H),
    ],
)
def test_accepts_what_atoms_can_form(drawing: Any) -> None:
    assert formula(drawing) == formula(drawing)


loose: Any = O(H * 2)
text: Any = "H2O"
mistakes: list[tuple[Callable[[], object], str]] = [
    (lambda: molecule(C(H * 3)), "C cannot have 3 bonds and 0 unpaired electrons in CH3"),
    (lambda: molecule(C(H * 5)), "C cannot have 5 bonds"),
    (lambda: molecule(N(H * 4)), "N cannot have 4 bonds"),
    (lambda: molecule(N(H * 4, charge=1)), r"add up to \+1; use ion"),
    (lambda: ion(N(H * 4, charge=1), 2), "add up to 1, not 2"),
    (lambda: ion(O(H * 2)), r"use molecule\(...\) for neutral"),
    (lambda: ion(S + O * 4), "say which charge SO4 has"),
    (lambda: molecule(C(H * 3, turn=clockwise)), "C with 3 neighbours does not keep a hand|bonds"),
    (lambda: molecule(N(H, F, Cl, turn=clockwise)), "N with 3 neighbours does not keep a hand"),
    (lambda: molecule(C(H, H, F, Cl, turn=clockwise)), "means nothing"),
    (lambda: molecule(C(H * 2) - double.cis - C(H) - F), "one atom before the double bond"),
    (lambda: molecule(H - C(H) - double.cis - C(H) - F), "means nothing"),
    (lambda: molecule(C(H, F) - double.cis - C(H, F)), "one atom before the double bond"),
    (lambda: triple.cis, "only a double bond has sides, not a triple one"),
    (lambda: C - double - (double - O), "two bonds follow each other"),
    (lambda: (C - double) - double, "two bonds follow each other"),
    (lambda: double - (double - O), "two bonds follow each other"),
    (lambda: molecule(double - O), "leads nowhere"),
    (lambda: C(C - double), "leads nowhere"),
    (lambda: molecule(C(H * 2, bond()) - C(H * 3)), "hangs from only one atom"),
    (lambda: (lambda a: C(a) - C - C(a) - C(a))(bond()), "hangs from more"),
    (lambda: (lambda a: C(a, a))(bond()), "cannot join C to itself"),
    (lambda: bond(double.cis), "cannot say which side"),
    (lambda: bond(text), r"write bond\(\), or bond\(double\)"),
    (lambda: ring(text), "ring closes a chain of atoms"),
    (lambda: C(H * 3) - H * 2, r"cannot join H2 with `-`.*C\(H \* 2\)"),
    (lambda: C(O + H), "cannot hang from C OH: it does not say how"),
    (lambda: (O + H)(H), "only a single atom"),
    (lambda: C(text), "cannot hang 'H2O' from C"),
    (lambda: C(H, turn=text), "turn must be clockwise or anticlockwise"),
    (lambda: C(unpaired=-1), "cannot be negative"),
    (lambda: loose + water, "not a substance yet"),
    (lambda: water + loose, "not a substance yet"),
    (lambda: water >> loose, "not a substance yet"),
    (lambda: 2 * loose, "not a substance yet"),
    (lambda: H + loose, "join them with `-`"),
    (lambda: same_bonds(water, molecule(H * 2 + O)), "only substances drawn with bonds"),
    (lambda: molecule(ring(C(H) - double.cis - C(H) - C(H * 2))), "ring of three|one atom before"),
]


@pytest.mark.parametrize(("action", "message"), mistakes)
def test_explains_what_is_wrong_with_a_drawing(action: Callable[[], object], message: str) -> None:
    with pytest.raises(ChemError, match=message):
        action()


def test_a_match_says_which_atom_became_which() -> None:
    a, b = graph(ETHANOL), graph(molecule(H - O - C(H * 2) - METHYL))
    found = match(a, b)
    assert found is not None
    assert holds(a, b, found)
    assert [a.atoms[i].element for i in range(9)] == [b.atoms[j].element for j in found]
    # The check does not trust the search, so a wrong answer is refused.
    ether, peroxide = graph(ETHER), graph(molecule(H - O - O - H))
    assert not any(holds(a, ether, order) for order in (range(9), found))
    assert not holds(peroxide, graph(molecule(H - S - S - H)), range(4))
    wrong = list(found)
    wrong[0], wrong[1] = wrong[1], wrong[0]
    assert not holds(a, b, wrong)
    assert not holds(a, b, [0] * 9)
    assert not holds(a, b, found[:-1])


def test_the_check_notices_the_wrong_hand_and_side() -> None:
    one, other = map(graph, hands())
    assert holds(one, one, range(8))
    assert not holds(one, other, range(8))
    cis, trans = (
        graph(molecule(F - C(H) - order - C(H) - F)) for order in (double.cis, double.trans)
    )
    assert holds(cis, cis, range(6))
    assert not holds(cis, trans, range(6))


def test_charge_and_formula_rules_still_apply_to_drawings() -> None:
    assert charge(ion(O(H, charge=-1))) == -1
    assert str(molecule(Br - Br)) == "Br2"


@pytest.mark.parametrize(
    ("symbol", "count"), [("H", 1), ("C", 4), ("Sc", 3), ("Zn", 12), ("La", 3), ("Hf", 4), ("U", 6)]
)
def test_electrons_outside_the_core_leave_out_full_f_shells(symbol: str, count: int) -> None:
    assert electrons_outside_the_core(ELEMENTS[symbol]) == count


def test_hydrogen_holds_two_electrons_at_most() -> None:
    """H with a charge of -1, a bond, and an unpaired electron has three, and was allowed."""
    with pytest.raises(ChemError, match="cannot have 1 bonds"):
        molecule(H(Cl, charge=-1, unpaired=1))
