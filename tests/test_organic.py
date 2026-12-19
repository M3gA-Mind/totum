"""Tests for the programs on organic reactions: where each law stops, and what it refuses."""

from collections.abc import Callable

import pytest

from totum import (
    Br,
    C,
    ChemError,
    Cl,
    F,
    H,
    I,
    O,
    anticlockwise,
    clockwise,
    double,
    exact,
    ion,
    measured,
    molecule,
    quantity,
    read_smiles,
    same_bonds,
    source,
    use,
    water,
)


def _refused(message: str, ask: Callable[[], object]) -> None:
    with pytest.raises(ChemError, match=message):
        ask()


ETHOXIDE = ion(O(C(H * 2) - C(H * 3), charge=-1))
HYDROXIDE = ion(O(H, charge=-1))


def test_a_substitution_turns_one_hand_into_the_other_and_back() -> None:
    k = use("reaction_kinds")
    right, left = (
        molecule(C(H, F, C(H * 3), Br, turn=turn)) for turn in (clockwise, anticlockwise)
    )
    bromide = ion(Br, -1)
    (once,) = k.substitution(bromide, right)
    assert left in once.products.amounts
    (back,) = k.substitution(bromide, left)
    assert right in back.products.amounts


def test_a_halide_on_a_double_bond_has_no_substitution_from_behind() -> None:
    """The carbon of vinyl bromide has three neighbours, and the arrows ask for four."""
    k = use("reaction_kinds")
    assert k.substitution(HYDROXIDE, read_smiles("C=CBr")) == ()


def test_zaitsev_is_not_asked_of_rings_fluorides_or_crowded_bases() -> None:
    k = use("reaction_kinds")
    crowded = ion(O(C(C(H * 3), C(H * 3), C(H * 3)), charge=-1))
    open_chain = read_smiles("CCC(C)Br")
    assert k.zaitsev.applies(open_chain, ETHOXIDE, {})
    assert not k.zaitsev.applies(open_chain, crowded, {})
    for text in ("CCC(C)F", "CCC(C)Cl", "BrC1CCCCC1C", "C=CCC(C)Br", "BrCCC(C)Br"):
        assert not k.zaitsev.applies(read_smiles(text), ETHOXIDE, {})


def test_zaitsev_refuses_an_alkene_that_the_bromide_cannot_give() -> None:
    k = use("reaction_kinds")
    bromide = read_smiles("CCC(C)Br")
    _refused("must name alkenes", lambda: k.zaitsev(bromide, ETHOXIDE, {}))
    _refused(
        "must name alkenes", lambda: k.zaitsev(bromide, ETHOXIDE, {read_smiles("C=C"): exact(1)})
    )


def test_the_turning_of_light_needs_a_rate_and_a_time() -> None:
    k = use("reaction_kinds")
    assert not k.rotation_left.applies(1, 2)
    assert not k.rotation_left.applies(quantity("1 s"), quantity("1 s"))


def test_acids_of_two_solvents_are_not_compared() -> None:
    a = use("carbon_acids")
    acetic, water_ = a.in_water["acetic acid"], a.in_water["water"]
    assert a.proton_transfer.applies(0, acetic, water_)
    other = a.Acid(acetic.species, acetic.pka, "DMSO")
    assert not a.proton_transfer.applies(0, other, water_)
    assert not a.lowest_pka_leaves.applies([other, water_], other)


def test_hammett_stops_at_groups_that_share_electrons_through_the_ring() -> None:
    a = use("carbon_acids")
    case = exact(1), exact("0.5"), exact(1), exact("0.7")
    assert a.hammett.applies(*case, "meta")
    assert not a.hammett.applies(*case, "para")
    assert not a.hammett.applies(*case, "ortho")
    assert not a.hammett.applies(*case, "meta", "DMSO")


def test_markovnikov_is_not_asked_where_a_cation_has_no_measured_energy() -> None:
    c = use("carbon_cations")
    isopropyl = ion(C(H * 3) - C(H, charge=1) - C(H * 3))
    n_propyl = ion(C(H * 3) - C(H * 2) - C(H * 2, charge=1))
    propene = read_smiles("CC=C")
    assert c.markovnikov(propene, isopropyl)
    assert not c.markovnikov(propene, n_propyl)
    assert not c.markovnikov.applies(read_smiles("CC=CCC"), isopropyl)
    _refused("no radical is listed", lambda: c.cation_energy("cyclopropyl"))


def test_exact_cation_walk_counts_absorbing_starts_and_refuses_bad_reach() -> None:
    c = use("carbon_cations")
    raw = c.inverted_share.raw(1)
    assert raw.value == exact("1/2")
    assert raw.error < exact("5e-9")
    assert c.inverted_share.gap(1).most < exact("1.1e-8")
    _refused("the box reach must be a whole number from 1 up", lambda: c.inverted_share.raw(0))
    _refused("the box reach must be a whole number from 1 up", lambda: c.inverted_share.raw(True))


def test_both_hands_come_out_of_the_road_through_a_cation() -> None:
    c, k = use("carbon_cations"), use("reaction_kinds")
    cation = ion(C(H, F, C(H * 3), charge=1))
    (caught,) = k.capture(ion(Br, -1), cation)
    (product,) = caught.products.amounts
    stated = molecule(C(H, F, C(H * 3), Br, turn=clockwise))
    assert same_bonds(product, stated)
    _refused("which way round", lambda: product == stated)
    assert c.shifted(ion(C(H * 3, charge=1))) == []


@pytest.mark.parametrize(
    ("atoms", "dark"), [(4, "conrotatory"), (6, "disrotatory"), (8, "conrotatory")]
)
def test_a_chain_closes_the_other_way_in_light(atoms: int, dark: str) -> None:
    r = use("closing_rings")
    assert r.thermal_motion(atoms) == dark
    assert r.thermal_motion(atoms, lit=True) != dark


def test_ring_closings_refuse_odd_chains_and_odd_electrons() -> None:
    r = use("closing_rings")
    _refused("even number of atoms", lambda: r.closing(5))
    _refused("even number of atoms", lambda: r.opening(2))
    _refused("even number of electrons", lambda: r.steady(6, 5))
    assert not r.electrocyclic_closing.applies(5)
    assert not r.huckel_and_mobius.applies(2, 2, 0)
    assert r.huckel_and_mobius(3, 2, 0)


def test_a_chain_closes_to_a_ring_that_opens_to_the_chain() -> None:
    r = use("closing_rings")
    chain = read_smiles("C=CC=CC=C")
    (closed,) = r.closing(6)(chain)
    (ring_,) = closed.products.amounts
    assert any(chain in found.products.amounts for found in r.opening(6)(ring_))


def test_a_rate_is_not_carried_further_than_a_fifth_of_the_temperature() -> None:
    r = use("closing_rings")
    known, rate = quantity("800 K"), quantity("0.01 s^-1")
    energy = quantity("280 kJ/mol")
    assert r.a_rate_carries_to_another_temperature.applies(rate, known, rate, energy, known)
    far = quantity("961 K")
    assert not r.a_rate_carries_to_another_temperature.applies(rate, known, rate, energy, far)


def test_hydrogens_are_counted_by_the_carbon_they_are_on() -> None:
    r = use("radical_chains")
    assert r.hydrogens_by_kind(read_smiles("CC(C)C")) == {1: 9, 3: 1}
    assert r.hydrogens_by_kind(read_smiles("CCC")) == {1: 6, 2: 2}
    _refused("draw the bonds", lambda: r.hydrogens_by_kind(molecule(C * 3 + H * 8)))


def test_shares_need_a_reactivity_for_each_kind_and_one_product_of_each() -> None:
    r = use("radical_chains")
    _refused("give a reactivity", lambda: r.product_shares(read_smiles("CCC"), {1: exact(1)}))
    alike = {1: exact(1), 2: exact(3), 3: exact(5)}
    _refused("several products", lambda: r.product_shares(read_smiles("CCC(C)C"), alike))


def test_a_small_share_is_outside_the_rule_of_count_times_reactivity() -> None:
    r = use("radical_chains")
    room, rates = quantity("298 K"), {1: exact(1), 2: exact(4)}
    law, propane = r.share_follows_count_times_reactivity, read_smiles("CCC")
    assert law.applies(exact("0.43"), propane, 1, rates, room, room)
    assert law(exact("0.43"), propane, 1, rates, room, room)
    assert not law(exact("0.25"), propane, 1, rates, room, room)
    assert not law.applies(exact("0.05"), propane, 1, rates, room, room)
    assert not law.applies(exact("0.43"), propane, 1, rates, quantity("330 K"), room)


def test_iodide_and_chloride_leave_too() -> None:
    k = use("reaction_kinds")
    for halogen in (Cl, I):
        (found,) = k.substitution(HYDROXIDE, molecule(C(H * 3) - halogen))
        assert ion(halogen, -1) in found.products.amounts
    assert k.by_way_of_four(read_smiles("CC(=O)O"), water)
    assert k.by_way_of_four(molecule(C(H * 2) - double - C(H * 2)), water) == []


def test_the_ratio_of_barriers_stops_when_products_turn_back() -> None:
    p = use("competing_products")
    way = [quantity(f"{n} kJ/mol") for n in (75, 75, -4, -8)]
    room = quantity("298 K")
    lasts = p.kinetic_lasts(*way, room)
    assert p.kinetic_ratio.applies(*way, room, lasts * exact("0.9"))
    assert not p.kinetic_ratio.applies(*way, room, lasts * exact("1.1"))
    assert not p.thermodynamic_ratio.applies(*way, room, lasts)


def test_a_time_too_short_to_count_is_refused() -> None:
    """So little had formed that the raw run rounded it to nothing and divided by it."""
    p = use("competing_products")
    way = [quantity(f"{n} kJ/mol") for n in (30, 10, 15, 5)]
    short = quantity("1e-30 s")
    assert not p.kinetic_ratio.applies(*way, quantity("298 K"), short)
    _refused("too short", lambda: p.kinetic_ratio.raw(*way, quantity("298 K"), short))


def test_a_gap_needs_a_temperature_and_a_ratio_above_zero() -> None:
    p = use("competing_products")
    gap = quantity("2 kJ/mol")
    _refused("temperature must be above zero", lambda: p.ratio_from_gap(gap, quantity("0 K")))
    _refused("ratio of products", lambda: p.gap_from_ratio(exact(0), quantity("298 K")))


def test_bad_numbers_and_names_are_refused_with_a_reason() -> None:
    """Each of these gave a wrong answer or a bare Python error."""
    r, a, k, c = (
        use(name) for name in ("radical_chains", "carbon_acids", "reaction_kinds", "closing_rings")
    )
    one, propane_ = exact(1), read_smiles("CCC")
    _refused("must not be below zero", lambda: r.product_shares(propane_, {1: one, 2: -2 * one}))
    _refused("must react", lambda: r.product_shares(propane_, {1: 0 * one, 2: 0 * one}))
    _refused("no hydrogens of the kinds", lambda: r.reactivities_from(propane_, {1: one, 3: one}))
    _refused("above zero", lambda: r.reactivities_from(propane_, {1: 0 * one, 2: one}))
    _refused("add up to 1", lambda: r.reactivities_from(propane_, {1: one / 2, 2: one / 4}))
    _refused("too, so that they add up", lambda: r.reactivities_from(propane_, {1: one}))
    _refused("no bond energies", lambda: r.first_step_heat("At"))
    _refused("whole number", lambda: c.steady("6", 6))
    _refused("give the `mechanism`", lambda: c.ring_of(3))
    _refused("no phenol with", lambda: a.phenol_shift("NH2", "para"))
    _refused("give an Acid", lambda: a.transfer_log(4, 9))
    _refused("give an Acid", lambda: a.proton_transfer(5, 4, 9))
    _refused("give an Acid", lambda: a.lowest_pka_leaves([4, 9], 4))
    _refused("digits are lost", lambda: a.hammett(0.1, 0.1, 1.5, 0.7, "meta"))
    _refused("one double bond", lambda: k.carbons_around(read_smiles("C=CC=C")))
    _refused("one double bond", lambda: k.carbons_around(read_smiles("CC")))
    _refused("drawn molecule", lambda: k.zaitsev([], ETHOXIDE, {}))
    _refused("drawn molecule", lambda: k.zaitsev(None, ETHOXIDE, {}))
    _refused("drawn molecule", lambda: k.zaitsev("CBr", ETHOXIDE, {}))


def test_zaitsev_speaks_only_of_the_base_that_was_measured() -> None:
    """Neopentoxide has O- on a CH2 as ethoxide does, and is crowded one atom further on."""
    k = use("reaction_kinds")
    bromide = read_smiles("CCC(C)Br")
    assert k.zaitsev.applies(bromide, ETHOXIDE, {})
    for base in ("CC(C)(C)C[O-]", "CC(C)(C)C(C)(C)C[O-]", "CCC[O-]", "C[O-]", "CC(C)[O-]"):
        assert not k.zaitsev.applies(bromide, read_smiles(base), {})


def test_shares_of_alkenes_are_measured_and_named() -> None:
    k = use("reaction_kinds")
    bromide, inner, end = (read_smiles(text) for text in ("CCC(C)Br", "CC=CC", "CCC=C"))
    _refused("a dictionary", lambda: k.zaitsev(bromide, ETHOXIDE, [inner, end]))
    _refused("made with measured", lambda: k.zaitsev(bromide, ETHOXIDE, {inner: 81, end: 19}))
    shares = {
        inner: measured("81(1)", source("test-organic-a-test", "A test")),
        end: measured("19(1)", source("test-organic-a-test", "A test")),
    }
    assert k.zaitsev(bromide, ETHOXIDE, shares)


def test_hammett_takes_plain_numbers_and_not_energies() -> None:
    a = use("carbon_acids")
    plain, energy = exact("0.7"), quantity("0.7 kJ/mol")
    for at in range(4):
        case = [energy if i == at else plain for i in range(4)]
        _refused("unit", lambda case=case: a.hammett.applies(*case, "meta"))  # type: ignore[misc]
