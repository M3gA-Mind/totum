"""Kinds of reactions: sites, arrows, and what they do to molecules."""

from collections.abc import Callable
from dataclasses import replace

import pytest

from totum import (
    Br,
    C,
    ChemError,
    Cl,
    Fe,
    H,
    I,
    Mechanism,
    Mg,
    N,
    Na,
    O,
    Reaction,
    Sc,
    Species,
    Ti,
    acetic_acid,
    anticlockwise,
    arrow,
    bromine,
    caffeine,
    clockwise,
    double,
    ethanol,
    ethylene,
    ion,
    mechanism,
    methane,
    molecule,
    propane,
    read_smiles,
    ring,
    site,
    triple,
    water,
)
from totum.chemistry.mechanism_graphs import _graph, _together
from totum.chemistry.mechanisms import _check_moved, _check_placed
from totum.chemistry.species import Structure

METHYL, ETHYL = C(H * 3), C(H * 2) - C(H * 3)
HYDROXIDE, BROMIDE, PROTON = ion(O(H, charge=-1)), ion(Br, -1), ion(H, 1)


def substitution(**hand: str) -> Mechanism:
    coming, carbon, leaving = site(O, charge=-1), site(C, joined=4), site(Cl, Br, I)
    return mechanism(
        (coming, carbon - leaving),
        arrow(coming, coming - carbon),
        arrow(carbon - leaving, leaving),
        **dict.fromkeys(hand.values(), carbon),
    )


def elimination() -> Mechanism:
    base, hydrogen, near, far, leaving = site(O, charge=-1), site(H), site(C), site(C), site(Br)
    return mechanism(
        (base, hydrogen - near - far - leaving),
        arrow(base, base - hydrogen),
        arrow(hydrogen - near, near - far),
        arrow(far - leaving, leaving),
    )


def products(found: tuple[Reaction, ...]) -> list[list[Species]]:
    return [list(reaction.products.amounts) for reaction in found]


def test_electrons_that_move_make_the_bonds_and_the_charges() -> None:
    (found,) = substitution()(HYDROXIDE, molecule(METHYL - Br))
    assert found == HYDROXIDE + molecule(METHYL - Br) >> molecule(METHYL - O - H) + BROMIDE
    assert not found.imbalances


def test_one_molecule_can_react_in_several_ways() -> None:
    found = elimination()(HYDROXIDE, molecule(METHYL - C(H, Br) - ETHYL))
    end = molecule(C(H * 2) - double - C(H) - ETHYL)
    middle = molecule(METHYL - C(H) - double - C(H) - METHYL)
    assert [set(made) for made in products(found)] == [
        {water, BROMIDE, end},
        {water, BROMIDE, middle},
    ]


def test_alike_atoms_count_once() -> None:
    chlorine, hydrogen, carbon = site(Cl, unpaired=1), site(H), site(C)
    take = mechanism(
        (chlorine, hydrogen - carbon),
        arrow(chlorine, chlorine - hydrogen, electrons=1),
        arrow(hydrogen - carbon, hydrogen - chlorine, electrons=1),
        arrow(hydrogen - carbon, carbon, electrons=1),
    )
    atom = molecule(Cl(unpaired=1))
    assert len(take(atom, methane)) == 1
    ends, middle = products(take(atom, propane))
    assert molecule(C(H * 2, unpaired=1) - ETHYL) in ends
    assert molecule(METHYL - C(H, unpaired=1) - METHYL) in middle


def test_a_bond_can_break_into_two_atoms_with_an_electron_each() -> None:
    one, other = site(Br), site(Br)
    apart = mechanism(
        one - other, arrow(one - other, one, electrons=1), arrow(one - other, other, electrons=1)
    )
    (found,) = apart(bromine)
    assert found == bromine >> 2 * molecule(Br(unpaired=1))


def test_the_hand_flips_stays_or_is_lost_as_the_mechanism_says() -> None:
    def butanol(turn: object) -> Species:
        return molecule(C(H, METHYL, ETHYL, O - H, turn=turn))  # type: ignore[arg-type]

    start = molecule(C(H, METHYL, ETHYL, Br, turn=clockwise))
    for said, left in (
        ({"a": "flips"}, anticlockwise),
        ({"a": "keeps"}, clockwise),
        ({}, None),
    ):
        (found,) = substitution(**said)(HYDROXIDE, start)
        assert found == HYDROXIDE + start >> butanol(left) + BROMIDE


def test_a_hand_away_from_the_reaction_is_kept() -> None:
    start = molecule(C(H, METHYL, ETHYL, C(H * 2) - Br, turn=clockwise))
    (found,) = substitution(a="flips")(HYDROXIDE, start)
    kept = molecule(C(H, METHYL, ETHYL, C(H * 2) - O - H, turn=clockwise))
    assert found.products == kept + BROMIDE


def test_a_hand_that_stops_mattering_is_dropped() -> None:
    """The product has two groups C(H * 2) - O - H on one carbon, so it has no hand."""
    start = molecule(C(H, METHYL, C(H * 2) - O - H, C(H * 2) - Br, turn=clockwise))
    (found,) = substitution(a="flips")(HYDROXIDE, start)
    assert found.products == BROMIDE + molecule(C(H, METHYL, C(H * 2) - O - H, C(H * 2) - O - H))


def test_sides_of_a_double_bond_stay_until_something_there_changes() -> None:
    def made(start: object) -> list[Species]:
        (found,) = substitution(a="flips")(HYDROXIDE, molecule(start))  # type: ignore[arg-type]
        return list(found.products.amounts)

    far = METHYL - C(H) - double.cis - C(H) - C(H * 2) - C(H * 2)
    assert molecule(far - O - H) in made(far - Br)
    hydrogen, carbon, next_ = site(H, charge=1), site(C), site(C)
    add = mechanism(
        (hydrogen, carbon - double - next_),
        arrow(carbon - next_, carbon - hydrogen),
    )
    (found,) = add(PROTON, molecule(METHYL - C(H) - double.cis - C(H) - METHYL))
    assert list(found.products.amounts) == [ion(METHYL - C(H * 2) - C(H, METHYL, charge=1))]


def test_a_molecule_can_react_with_itself_and_close_a_ring() -> None:
    chain = ion(Br - C(H * 2) - C(H * 2) - C(H * 2) - C(H * 2) - O(charge=-1))
    (found,) = substitution()(chain)
    assert found.products == BROMIDE + molecule(ring(O - C(H * 2) - C(H * 2) - C(H * 2) - C(H * 2)))


def test_every_molecule_given_takes_part() -> None:
    """With water beside it the ring still closes, but water does nothing, so it is no answer."""
    chain = ion(Br - C(H * 2) - C(H * 2) - O(charge=-1))
    assert len(substitution()(chain)) == 1
    assert substitution()(chain, water) == ()


def test_the_same_molecule_twice_reacts_in_pairs() -> None:
    giving, proton, taking = site(O, joined=2), site(H), site(O, joined=2)
    share = mechanism(
        (giving - proton, taking),
        arrow(taking, taking - proton),
        arrow(giving - proton, giving),
    )
    (found,) = share(water, water)
    assert found == 2 * water >> ion(O(H * 3, charge=1)) + HYDROXIDE
    assert share(water) == ()


def test_a_site_stands_for_every_isotope_unless_it_names_one() -> None:
    labelled = ion(O(H, charge=-1, isotope=18))
    (found,) = substitution()(labelled, molecule(METHYL - Br))
    assert molecule(METHYL - O(H, isotope=18)) in found.products.amounts
    heavy = site(O(isotope=18), charge=-1)
    carbon, leaving = site(C), site(Br)
    only = mechanism(
        (heavy, carbon - leaving), arrow(heavy, heavy - carbon), arrow(carbon - leaving, leaving)
    )
    assert only(HYDROXIDE, molecule(METHYL - Br)) == ()
    assert len(only(labelled, molecule(METHYL - Br))) == 1


def test_a_site_can_ask_what_is_around_it() -> None:
    proton, oxygen, carbon = site(H, charge=1), site(O), site(C, hydrogens=2, joined=4)
    take = mechanism((proton, oxygen - carbon), arrow(oxygen, oxygen - proton))
    assert len(take(PROTON, ethanol)) == 1
    assert take(PROTON, molecule(METHYL - O - H)) == ()
    assert take(PROTON, acetic_acid) == ()


def test_bonds_that_are_not_described_rule_a_place_out() -> None:
    """The two carbons of ethylene are joined, so they are not two separate ones."""
    proton, one, other = site(H, charge=1), site(C), site(C)
    apart = mechanism((one, other), arrow(one, one - other))
    assert apart(ethylene) == ()
    single = mechanism((proton, one - other), arrow(one - other, one - proton))
    assert single(PROTON, ethylene) == ()


def test_a_large_molecule_is_searched_quickly() -> None:
    proton, taking = site(H, charge=1), site(N)
    take = mechanism((proton, taking), arrow(taking, taking - proton))
    assert len(take(PROTON, caffeine)) == 4


def refused(sites: object, *arrows: object) -> Callable[[], object]:
    return lambda: mechanism(sites, *arrows)  # type: ignore[arg-type]


A, B, K = site(C), site(C), site(O)
BREAK = arrow(A - B, B)


@pytest.mark.parametrize(
    ("build", "message"),
    [
        (lambda: site(), "say which element"),
        (lambda: site(C * 2), "a site is one atom"),
        (lambda: site(C(H * 3)), "a site is an atom"),
        (lambda: site(O(charge=-1)), r"say it of the site: site\(O, charge="),
        (lambda: site(water), "a site is an atom"),  # type: ignore[arg-type]
        (lambda: A - Br, "make a site of each atom"),
        (lambda: A - double - double - B, "two bonds follow each other"),
        (lambda: A - double.cis - B, "cannot say which side"),
        (lambda: arrow(A, B), "cannot go from C to C"),
        (lambda: arrow(A, K - B), "cannot go from"),
        (lambda: arrow(A - B, B - A), "cannot go from"),
        (lambda: arrow(A, A - B, electrons=3), "one electron or a pair"),
        (lambda: arrow(A - B - K, K), "an arrow joins sites and bonds"),
        (refused(A - B), "say how the electrons move"),
        (refused(A - B, BREAK, A), "after the sites come arrows"),
        (refused((A - B, water), BREAK), "a mechanism is about sites"),
        (refused(A - B - double, BREAK), "leads nowhere"),
        (refused((A - B, B - double - A), BREAK), "in two ways"),
        (refused(A - A, BREAK), "cannot be joined to itself"),
        (refused(A - B, BREAK, arrow(K, K - A)), "not among the sites"),
        (lambda: mechanism(A - B, BREAK, flips=K), "not among the sites"),
        (lambda: mechanism(A - B, BREAK, flips=A, keeps=A), "cannot both flip"),
    ],
)
def test_a_description_that_makes_no_sense_is_refused(
    build: Callable[[], object], message: str
) -> None:
    with pytest.raises(ChemError, match=message):
        build()


def test_electrons_must_be_there_before_they_move() -> None:
    carbon, hydrogen, proton = site(C), site(H), site(H, charge=1)
    lone = mechanism((carbon, proton), arrow(carbon, carbon - proton))
    with pytest.raises(ChemError, match="no pair of its own"):
        lone(methane, PROTON)
    single = mechanism(
        carbon - hydrogen,
        arrow(carbon, carbon - hydrogen, electrons=1),
        arrow(hydrogen, carbon - hydrogen, electrons=1),
    )
    with pytest.raises(ChemError, match="no unpaired electron"):
        single(methane)


def test_a_bond_holds_whole_pairs_and_at_most_three() -> None:
    one, other = site(C), site(C)
    with pytest.raises(ChemError, match="leaves 1 electrons in the bond between C and C"):
        mechanism(one - other, arrow(one - other, one, electrons=1))
    near, far = site(N), site(N)
    with pytest.raises(ChemError, match="leaves 8 electrons in the bond between N and N"):
        mechanism(near - triple - far, arrow(near, near - far))


def test_a_carbon_with_five_bonds_is_refused() -> None:
    coming, carbon = site(O, charge=-1), site(C, joined=4)
    stuck = mechanism((coming, carbon), arrow(coming, coming - carbon))
    with pytest.raises(ChemError, match="C with charge -1 cannot have 5 bonds"):
        stuck(HYDROXIDE, methane)


def test_only_drawn_molecules_react_by_a_mechanism() -> None:
    react = substitution()
    with pytest.raises(ChemError, match="say which molecules react"):
        react()
    with pytest.raises(ChemError, match="only a formula"):
        react(HYDROXIDE, molecule(C + H * 3 + Br))
    with pytest.raises(ChemError, match="needs molecules"):
        react(HYDROXIDE, C + H * 3)  # type: ignore[arg-type]


def test_metals_may_take_electrons_without_a_rule_for_their_bonds() -> None:
    iron, oxygen = site(Fe, charge=3), site(O, joined=2)
    hold = mechanism((iron, oxygen), arrow(oxygen, oxygen - iron))
    (found,) = hold(ion(Fe, 3), water)
    assert found.products.charge == 3


def test_a_lone_ion_is_the_same_before_and_after() -> None:
    """The ion that one step makes and the next uses up could not be compared with itself."""
    coming, carbon = site(Br, charge=-1), site(C, charge=1)
    capture = mechanism((coming, carbon), arrow(coming, coming - carbon))
    (found,) = capture(BROMIDE, ion(C(H * 3, charge=1)))
    assert found.reactants == BROMIDE + ion(C(H * 3, charge=1))
    assert BROMIDE in found.reactants.amounts


@pytest.mark.parametrize("electrons", [2.0, 1.0, "2", True, 3])
def test_an_arrow_moves_a_whole_number_of_electrons(electrons: object) -> None:
    """2.0 was taken, and the products then had a charge that was a float."""
    a, b = site(C), site(Br)
    with pytest.raises(ChemError, match="one electron or a pair"):
        arrow(a - b, b, electrons=electrons)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "wrong",
    [
        {"charge": -1.0},
        {"charge": "-1"},
        {"unpaired": -1},
        {"joined": True},
        {"joined": -1},
        {"hydrogens": "2"},
    ],
)
def test_a_site_counts_in_whole_numbers(wrong: dict[str, object]) -> None:
    """A wrong type was taken, and the site then matched nothing in silence."""
    with pytest.raises(ChemError, match=f"the {next(iter(wrong))} of a site is a whole number"):
        site(C, **wrong)  # type: ignore[arg-type]


@pytest.mark.parametrize(("metal", "charge"), [(Sc, 3), (Ti, 4)])
def test_a_metal_ion_with_no_electrons_left_cannot_give_a_pair(
    metal: Structure, charge: int
) -> None:
    """Sc(3+) and a proton gave ScH(4+)."""
    giver, proton = site(metal, charge=charge), site(H, charge=1)
    give = mechanism((giver, proton), arrow(giver, giver - proton))
    with pytest.raises(ChemError, match="has no pair of its own"):
        give(ion(metal, charge), ion(H, 1))


def test_a_metal_with_electrons_can_give_a_pair() -> None:
    giver, proton = site(Fe), site(H, charge=1)
    (found,) = mechanism((giver, proton), arrow(giver, giver - proton))(molecule(Fe), ion(H, 1))
    assert found.products.charge == 1


def test_arrows_that_cancel_are_refused() -> None:
    a, b = site(C), site(Br)
    with pytest.raises(ChemError, match="nothing changes"):
        mechanism(a - b, arrow(a - b, b), arrow(b, a - b))


def test_sites_that_no_arrow_reaches_are_refused() -> None:
    """Formaldehyde was said to take part where only a bond of the other molecule broke."""
    a, b, c, d = site(C), site(Mg), site(C), site(O)
    with pytest.raises(ChemError, match="no arrow reaches C - O"):
        mechanism((a - b, c - double - d), arrow(a - b, a))


def test_a_mechanism_says_when_its_sites_are_missing_or_no_sites() -> None:
    a, b = site(C), site(Br)
    for wrong in (5, None):
        with pytest.raises(ChemError, match="a mechanism is about sites"):
            mechanism(wrong, arrow(a - b, b))  # type: ignore[arg-type]
        with pytest.raises(ChemError, match="flips and keeps name sites"):
            mechanism(a - b, arrow(a - b, b), flips=wrong)  # type: ignore[arg-type]
    with pytest.raises(ChemError, match="a mechanism is about sites"):
        mechanism((), arrow(a - b, b))


def test_an_arrow_from_a_bond_that_is_not_there_is_refused_at_once() -> None:
    """It was taken, and then found nothing in any molecule."""
    a, b = site(C), site(Br)
    with pytest.raises(ChemError, match="leaves -2 electrons in the bond between C and Br"):
        mechanism((a, b), arrow(a - b, b))


def test_a_metal_drawn_with_no_lone_electron_cannot_give_one() -> None:
    """It was left with -1 unpaired electrons."""
    iron, oxygen = site(Fe, charge=2), site(O, unpaired=1)
    share = mechanism(
        (iron, oxygen),
        arrow(iron, iron - oxygen, electrons=1),
        arrow(oxygen, iron - oxygen, electrons=1),
    )
    with pytest.raises(ChemError, match="Fe has no unpaired electron"):
        share(ion(Fe, 2), molecule(O(H, unpaired=1)))


@pytest.mark.parametrize("text", ["[Cl]", "[H]", "[Na]"])
def test_a_lone_atom_with_an_odd_electron_must_say_so(text: str) -> None:
    """It was read as having none, and then found no reaction, without a word."""
    atom, hydrogen, carbon = site(Cl, H, Na, unpaired=1), site(H), site(C)
    take = mechanism(
        (atom, hydrogen - carbon),
        arrow(atom, atom - hydrogen, electrons=1),
        arrow(hydrogen - carbon, atom - hydrogen, electrons=1),
        arrow(hydrogen - carbon, carbon, electrons=1),
    )
    with pytest.raises(ChemError, match=r"odd number of electrons.*unpaired=1"):
        take(read_smiles(text), methane)


def test_products_are_held_against_the_arrows_by_counting_again() -> None:
    """Moving a bond to the wrong atom keeps every atom and charge, and must still be seen."""
    coming, carbon, leaving = site(O, charge=-1), site(C, joined=4), site(Br)
    swap = mechanism(
        (coming, carbon - leaving),
        arrow(coming, coming - carbon),
        arrow(carbon - leaving, leaving),
    )
    start, _ = _together([_graph(s) for s in (HYDROXIDE, molecule(METHYL - Br))])
    (where,) = (w for w, _ in swap._ways(start, ()))
    good = swap._after(start, where)
    _check_moved(swap, start, where, good)
    oxygen, middle, bromine = where
    orders = {e: n for e, n in good.orders.items() if e != frozenset((oxygen, middle))}
    wrong = replace(good, orders={**orders, frozenset((oxygen, bromine)): 1})
    with pytest.raises(AssertionError, match="does not match its arrows"):
        _check_moved(swap, start, where, wrong)


def test_a_mechanism_can_be_hashed() -> None:
    assert len({substitution(), substitution()}) == 2


def test_an_error_names_the_site_and_the_atom() -> None:
    carbon, proton = site(C), site(H, charge=1)
    lone = mechanism((carbon, proton), arrow(carbon, carbon - proton))
    with pytest.raises(ChemError, match=r"site 1, C, was placed on C joined to H, H, H, H"):
        lone(methane, PROTON)


def test_where_the_sites_are_is_checked_apart_from_the_search() -> None:
    swap = substitution()
    start, _ = _together([_graph(s) for s in (HYDROXIDE, molecule(METHYL - Br))])
    (where,) = (w for w, _ in swap._ways(start, ()))
    _check_placed(swap, start, start, where)
    oxygen, middle, bromine = where
    hydrogen = next(i for i, a in enumerate(start.atoms) if a.element.symbol == "H")
    for wrong in (
        (bromine, middle, oxygen),
        (oxygen, middle, hydrogen),
        (oxygen, oxygen, bromine),
    ):
        with pytest.raises(AssertionError, match="where its sites do not fit"):
            _check_placed(swap, start, start, wrong)
    other = replace(start, orders={**start.orders, frozenset((middle, bromine)): 2})
    with pytest.raises(AssertionError, match="where its sites do not fit"):
        _check_placed(swap, start, other, where)


def test_a_molecule_that_no_site_is_on_is_noticed_apart_from_the_search() -> None:
    """The ion closes into a ring by itself, so the water beside it takes no part."""
    coming, carbon, leaving = site(O, charge=-1), site(C, joined=4), site(Br)
    close = mechanism(
        (coming, carbon - leaving),
        arrow(coming, coming - carbon),
        arrow(carbon - leaving, leaving),
    )
    ion_, water_ = read_smiles("[O-]CCCBr"), read_smiles("O")
    assert len(close(ion_)) == 1
    assert close(ion_, water_) == ()
    alone, _ = _together([_graph(ion_)])
    both, _ = _together([_graph(ion_), _graph(water_)])
    (where,) = (w for w, _ in close._ways(both, ()))
    _check_placed(close, alone, alone, where)
    with pytest.raises(AssertionError, match="where its sites do not fit"):
        _check_placed(close, both, both, where)
