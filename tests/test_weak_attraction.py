"""The pull between atoms and molecules that share no bond, on cases the library does not try."""

import random
from typing import Any

import pytest

from totum import ChemError, H, He, N, exact, quantity, use


def test_the_constant_of_hydrogen_stays_between_its_bounds_with_more_terms() -> None:
    """Every fraction below must stay below every one above, as the true value is in between."""
    far = use("far_atoms")
    bounds = [far.london_constant(terms) for terms in range(1, 7)]
    published = exact("6.499026705405839")
    assert max(low for low, _ in bounds) < published < min(high for _, high in bounds)
    low, high = bounds[-1]
    assert high - low < exact("0.000002")


@pytest.mark.parametrize("terms", [1, 2, 4])
def test_the_pull_carries_what_is_not_known_of_its_constant(terms: int) -> None:
    """It took the middle of the two bounds on the constant, and dropped how far apart they are."""
    far = use("far_atoms")
    distance = quantity("0.5 nm")
    found = far.pull(distance, terms)
    unit = far.hartree * (use("hydrogen").bohr_radius / distance) ** 6
    for bound in far.london_constant(terms):
        edge = -bound * unit
        assert abs(found.value - edge.value) <= found.error + edge.error


@pytest.mark.parametrize("terms", [0, 9, -1, "3", exact("1/2")])
def test_a_number_of_terms_that_makes_no_sense_is_refused(terms: object) -> None:
    with pytest.raises(ChemError, match="a whole number from 1 to 8"):
        use("far_atoms").london_constant(terms)


def test_the_energy_of_three_atoms_matches_an_independent_calculation() -> None:
    """The swings of nine coupled charges with a right angle between them, once with numpy."""
    weak = use("weak_attractions")
    side, zero = quantity("1 nm"), quantity("0 nm")
    places = (zero, zero, zero), (side, zero, zero), (zero, side, zero)
    atoms = [(quantity("1e-29 m^3"), quantity("1e16 s^-1"), place) for place in places]
    sway = use("constants").reduced_planck * quantity("1e16 s^-1")
    found = weak.axilrod_teller.raw(atoms) / sway
    assert abs(found / exact("1.8926877e-7") - 1) < exact("1e-6")


def test_the_order_of_three_atoms_and_their_place_do_not_matter() -> None:
    weak = use("weak_attractions")
    nm = quantity("1 nm")
    atoms = [
        (quantity("1e-30 m^3"), quantity("1e16 s^-1"), (0 * nm, 0 * nm, 0 * nm)),
        (quantity("2e-30 m^3"), quantity("2e16 s^-1"), (1 * nm, 0 * nm, 0 * nm)),
        (quantity("3e-30 m^3"), quantity("3e16 s^-1"), (0 * nm, 2 * nm, 0 * nm)),
    ]
    moved = [(a, w, tuple(x + 5 * nm for x in place)) for a, w, place in atoms[::-1]]
    first, second = weak.axilrod_teller.formula(atoms), weak.axilrod_teller.formula(moved)
    assert abs(first / second - 1) < exact("1e-20")


def _three(volumes: list[str], speeds: list[str], third: tuple[str, str], side: str) -> list[Any]:
    """Three atoms: volumes in 1e-30 m^3, speeds in 1e16 per second, and places in angstroms."""
    unit, zero = quantity("1e-10 m"), quantity("0 m")
    x, y = (exact(part) * unit for part in third)
    places = (zero, zero, zero), (exact(side) * unit, zero, zero), (x, y, zero)
    return [
        (exact(a) * quantity("1e-30 m^3"), exact(w) * quantity("1e16 s^-1"), place)
        for a, w, place in zip(volumes, speeds, places, strict=True)
    ]


def test_one_large_atom_among_small_ones_is_outside_the_range_of_three() -> None:
    """The range looked at two volumes at a time, and let this pass, 10% off.

    The next term grows with the volume of one atom alone, and here one is 19 times the others.
    """
    formula = use("weak_attractions").axilrod_teller
    volumes, speeds = ["0.175", "0.206", "3.30"], ["0.163", "0.159", "0.219"]
    near = _three(volumes, speeds, ("7.17", "-1.75"), "13.51")
    assert formula.gap(near) > exact("0.1")
    assert not formula.applies(near)
    far = _three(volumes, speeds, ("14.34", "-3.5"), "27.02")
    assert formula.applies(far)
    assert formula.gap(far) < exact("0.02")


def test_three_unlike_atoms_at_random_keep_the_promise_of_the_range() -> None:
    """Volumes and speeds differ up to a hundredfold, and places are anywhere."""
    formula = use("weak_attractions").axilrod_teller
    dice, inside = random.Random(84), 0
    for _ in range(600):
        volumes = [f"{10 ** dice.uniform(-1, 1):.4f}" for _ in range(3)]
        speeds = [f"{10 ** dice.uniform(-1, 1):.4f}" for _ in range(3)]
        third = f"{dice.uniform(-20, 20):.3f}", f"{dice.uniform(-20, 20):.3f}"
        atoms = _three(volumes, speeds, third, f"{dice.uniform(4, 20):.3f}")
        if formula.applies(atoms):
            inside += 1
            assert formula.gap(atoms) <= formula.within, (volumes, speeds, third)
    assert 100 < inside < 500


def test_a_part_of_a_molecule_keeps_the_orbitals_and_not_the_nuclei() -> None:
    orbitals = use("molecular_orbitals")
    whole = orbitals.Molecule([(He, (0, 0, 0)), (H, (0, 0, 6)), (H, (0, 0, exact("7.4")))])
    helium = whole.part([0])
    alone = orbitals.Molecule([(He, (0, 0, 0))])
    assert helium.protons == [2, 0, 0]
    assert helium.integrals.count == whole.integrals.count
    assert helium.integrals.repulsion() == 0
    assert helium.energy < alone.energy
    # Taking a part leaves the whole as it was.
    assert whole.protons == [2, 1, 1]
    assert whole.integrals.repulsion() > 0
    hydrogen = whole.part([1, 2])
    assert hydrogen.integrals.repulsion() == whole.part([2, 1]).integrals.repulsion()


def test_a_part_matches_an_independent_program() -> None:
    """As computed once with PySCF 2.15, with empty orbitals ("ghost" atoms)."""
    orbitals = use("molecular_orbitals")
    chain = orbitals.Molecule(
        [(H, (0, 0, 0)), (H, (0, 0, exact("1.4"))), (H, (0, 0, 4))], unpaired=1, rich=True
    )
    assert abs(chain.part([0, 1]).energy - exact("-1.1268504630")) < exact("1e-6")


def test_a_mirror_must_take_nuclei_to_nuclei() -> None:
    """Orbitals alone look the same from both sides, so half of the points would be left out."""
    orbitals, grids = use("molecular_orbitals"), use("molecular_grids")
    pair = orbitals.in_pairs(H, H, exact("1.4"), rich=True)
    assert grids.Grid(pair.integrals).flipped == [0, 1, 2]
    assert grids.Grid(pair.part([0], unpaired=1).integrals).flipped == [0, 1]


def test_shares_agree_with_an_independent_program() -> None:
    """As computed once with PySCF 2.15 in the same orbitals, for both functionals."""
    functionals, pull = use("density_functionals"), use("cloud_attraction")
    nitrogen = use("electron_correlation").rich_nitrogen
    for rule, share, known in (
        (functionals.sloped, "0.946", "86.56"),
        (functionals.mixed, "0.954", "88.13"),
    ):
        found = pull.Swaying(functionals.Density(nitrogen, rule))
        assert all(abs(x - exact(share)) < exact("0.001") for x in found.shares)
        assert abs(pull.constant(found, found) / exact(known) - 1) < exact("0.001")


def test_turning_a_molecule_changes_its_pull_little() -> None:
    """A slanted molecule has no mirrors, so its points are all kept, and the shares agree."""
    orbitals, functionals = use("molecular_orbitals"), use("density_functionals")
    pull = use("cloud_attraction")
    length = exact("1.8")
    straight = orbitals.Molecule([(N, (0, 0, 0)), (N, (0, 0, length))], rich=True)
    third = length / 3
    slanted = orbitals.Molecule([(N, (0, 0, 0)), (N, (third, 2 * third, 2 * third))], rich=True)
    a, b = (pull.Swaying(functionals.Density(m, functionals.sloped)) for m in (straight, slanted))
    assert abs(a.shares[0] - b.shares[0]) < exact("0.002")
    assert abs(b.shares[0] - b.shares[1]) < exact("0.002")


def test_two_alike_molecules_are_solved_once_and_give_the_same() -> None:
    """Two hydrogens side by side are mirror images. Crossed ones are not, and take both."""
    orbitals, pull = use("molecular_orbitals"), use("cloud_attraction")
    functionals = use("density_functionals")
    half = exact("0.7")
    flat = [(H, (half, 0, 0)), (H, (-half, 0, 0))]
    beside = orbitals.Molecule(flat + [(H, (x, 0, 6)) for x in (half, -half)], rich=True)
    crossed = orbitals.Molecule(flat + [(H, (0, x, 6)) for x in (half, -half)], rich=True)
    for pair in (beside, crossed):
        plain, weak = pull.hold(pair, 2, functionals.sloped)
        assert weak < 0
        assert abs(plain) < exact("0.001")


def test_the_pull_explains_what_is_wrong() -> None:
    orbitals, functionals = use("molecular_orbitals"), use("density_functionals")
    pull = use("cloud_attraction")
    hydrogen = orbitals.in_pairs(H, H, exact("1.4"), rich=True)
    with pytest.raises(ChemError, match="start from a Density"):
        pull.Swaying(hydrogen)
    with pytest.raises(ChemError, match="`sloped` and `mixed` only"):
        pull.Swaying(functionals.Density(hydrogen, functionals.local))
    small = orbitals.in_pairs(H, H, exact("1.4"))
    with pytest.raises(ChemError, match="with `rich` orbitals"):
        pull.Swaying(functionals.Density(small, functionals.sloped))
    with pytest.raises(ChemError, match="from 1 to 1 of the atoms, not 2"):
        pull.hold(hydrogen, 2, functionals.sloped)
    charged = orbitals.in_pairs(H, H, exact("1.4"), charge=1, unpaired=1, rich=True)
    with pytest.raises(ChemError, match="all its spins in pairs, and no charge"):
        pull.hold(charged, 1, functionals.sloped)
    with pytest.raises(ChemError, match="atoms from 0 to 1 to keep"):
        hydrogen.part([2])
    with pytest.raises(ChemError, match="cannot leave 0 unpaired"):
        hydrogen.part([0])


def test_orbitals_that_lean_have_a_free_atom_of_their_own() -> None:
    """Hydrogen with p functions has more functions than without, and its free atom has too."""
    orbitals, functionals = use("molecular_orbitals"), use("density_functionals")
    pull = use("cloud_attraction")
    shares = []
    for leaning in (False, True):
        pair = orbitals.in_pairs(H, H, exact("1.4"), rich=True, leaning=leaning)
        shares.append(pull.Swaying(functionals.Density(pair, functionals.sloped)).shares[0])
    assert exact("0.68") < min(shares) <= max(shares) < exact("0.74")


@pytest.mark.parametrize("distance", ["-0.5 nm", "0 nm"])
def test_two_hydrogens_need_a_distance_above_zero(distance: str) -> None:
    """The sixth power hid the sign, so a distance below zero gave the energy of one above."""
    with pytest.raises(ChemError, match="the distance must be above zero"):
        use("far_atoms").pull(quantity(distance))


def test_two_hydrogens_need_a_distance_with_a_unit_of_length() -> None:
    with pytest.raises(ChemError, match="units"):
        use("far_atoms").pull(exact(3))


def test_sways_have_energies_above_zero() -> None:
    far = use("far_atoms")
    good, bad = [(exact(1), exact(1))], [(exact(-1), exact(1))]
    with pytest.raises(ChemError, match="each sway needs an energy above zero"):
        far.constant_of_sways(bad, good)
    with pytest.raises(ChemError, match="each sway needs an energy above zero"):
        far.constant_of_three(good, good, bad)
    with pytest.raises(ChemError, match="at least one sway"):
        far.constant_of_sways([], good)


@pytest.mark.parametrize(
    ("volumes", "speeds", "message"),
    [
        (["-1", "1", "1"], ["1", "1", "1"], "first_volume must be above zero"),
        (["1", "0", "1"], ["1", "1", "1"], "second_volume must be above zero"),
        (["1", "1", "-1"], ["1", "1", "1"], "third_volume must be above zero"),
        (["1", "1", "1"], ["1", "-1", "1"], "second_speed must be above zero"),
    ],
)
def test_three_atoms_need_volumes_and_speeds_above_zero(
    volumes: list[str], speeds: list[str], message: str
) -> None:
    """A volume below zero was within the range, and turned a push into a pull."""
    weak = use("weak_attractions")
    atoms = _three(volumes, speeds, ("0", "30"), "30")
    assert not weak.axilrod_teller.applies(atoms)
    for ask in (weak.axilrod_teller.formula, weak.axilrod_teller.raw):
        with pytest.raises(ChemError, match=message):
            ask(atoms)
    with pytest.raises(ChemError, match=message):
        weak.three_constant(*((volume, speed) for volume, speed, _ in atoms))


def test_three_atoms_are_three_in_different_places() -> None:
    formula = use("weak_attractions").axilrod_teller
    ones = ["1", "1", "1"]
    atoms = _three(ones, ones, ("0", "30"), "30")
    flat = [(volume, speed, place[:2]) for volume, speed, place in atoms]
    for wrong, message in (
        (atoms[:2], "give three atoms, not 2"),
        ([*atoms, atoms[0]], "give three atoms, not 4"),
        (flat, "must have 3 components"),
        (_three(ones, ones, ("0", "0"), "30"), "two of the atoms are in the same place"),
    ):
        assert not formula.applies(wrong)
        for ask in (formula.formula, formula.raw):
            with pytest.raises(ChemError, match=message):
                ask(wrong)


def test_a_part_has_no_more_electrons_than_places_for_them() -> None:
    """Two spare electrons had no orbital and vanished, and the energy was that of the others."""
    helium = use("molecular_orbitals").Molecule([(He, (0, 0, 0))])
    with pytest.raises(ChemError, match="more electrons than places"):
        helium.part([0], charge=-2)
    with pytest.raises(ChemError, match="atoms from 0 to 0 to keep"):
        helium.part(0)


def test_the_pull_takes_only_what_it_is_made_for() -> None:
    functionals, pull = use("density_functionals"), use("cloud_attraction")
    hydrogen = use("molecular_orbitals").in_pairs(H, H, exact("1.4"), rich=True)
    with pytest.raises(ChemError, match="start from a Molecule"):
        pull.hold("methane", 1, functionals.sloped)
    with pytest.raises(ChemError, match="`count` must be a number, not True"):
        pull.hold(hydrogen, True, functionals.sloped)
    with pytest.raises(ChemError, match="give two Swaying"):
        pull.constant(hydrogen, hydrogen)


def test_nobody_can_change_the_sways_that_are_kept() -> None:
    """It kept a list and gave it away, so taking a sway out of it changed every later answer."""
    far = use("far_atoms")
    found = far.sways(3)
    with pytest.raises((AttributeError, TypeError)):
        found.pop()
    assert len(far.sways(3)) == 3


@pytest.mark.parametrize("kept", [None, 0, "0", [[0]], [None], [exact("1/2")], [-1], [1], []])
def test_a_part_names_atoms_by_their_number(kept: object) -> None:
    helium = use("molecular_orbitals").Molecule([(He, (0, 0, 0))])
    with pytest.raises(ChemError, match="atoms from 0 to 0 to keep"):
        helium.part(kept)


@pytest.mark.parametrize("kept", [[0], (0,), {0}, range(1), iter([0])])
def test_a_part_takes_any_list_of_numbers(kept: object) -> None:
    helium = use("molecular_orbitals").Molecule([(He, (0, 0, 0))])
    assert helium.part(kept).protons == [2]


@pytest.mark.parametrize("ask", ["polarizability", "london_constant", "sways"])
def test_true_is_not_a_number_of_terms(ask: str) -> None:
    """Python takes `True` for 1, so each of these answered as if for one term."""
    answer = getattr(use("far_atoms"), ask)
    answer(1)  # Now it is kept, and that must not answer for `True`.
    with pytest.raises(ChemError, match="`terms` must be a number, not True"):
        answer(True)


def test_true_is_not_a_number_of_terms_for_the_pull() -> None:
    with pytest.raises(ChemError, match="`terms` must be a number, not True"):
        use("far_atoms").pull(quantity("1 nm"), True)


def test_true_is_not_the_number_of_an_atom_or_of_electrons() -> None:
    orbitals = use("molecular_orbitals")
    pair = orbitals.in_pairs(H, H, exact("1.4"))
    for kept in ([True], [False], [0, True]):
        with pytest.raises(ChemError, match="atoms from 0 to 1 to keep"):
            pair.part(kept, unpaired=len(kept) % 2)
    for wrong in ({"charge": True}, {"unpaired": True}):
        with pytest.raises(ChemError, match="are whole numbers"):
            pair.part([0], **wrong)
        with pytest.raises(ChemError, match="are whole numbers"):
            orbitals.Molecule([(H, (0, 0, 0))], **wrong)
    with pytest.raises(ChemError, match="`rounds` is a whole number from 1 up, not True"):
        pair.part([0, 1], rounds=True)


def test_dispersion_choices_use_the_same_counterpoise_fragments() -> None:
    orbitals, pull = use("molecular_orbitals"), use("cloud_attraction")
    functionals = use("density_functionals")
    half = exact("0.7")
    pair = orbitals.Molecule([(H, (x, 0, z)) for z in (0, 6) for x in (half, -half)], rich=True)
    plain, ts = pull.hold(pair, 2, functionals.sloped)
    same_plain, d3 = pull.hold(pair, 2, functionals.sloped, dispersion="d3")
    # simple-dftd3 1.7.0 at the same positions, with ATM disabled.
    assert abs(d3 - exact("-0.00016872583510943445")) < exact("1e-11")
    assert abs(plain - same_plain) < exact("1e-12")
    assert abs(d3 - ts) > exact("1e-6")
    many_body_plain, many_body = pull.hold(pair, 2, functionals.sloped, dispersion="many_body")
    assert abs(plain - many_body_plain) < exact("1e-12")
    assert many_body < 0
    assert many_body.error < exact("1e-11")
    with pytest.raises(ChemError, match="choose dispersion"):
        pull.hold(pair, 2, functionals.sloped, dispersion="unknown")


def test_a_least_energy_cluster_keeps_its_closest_pair_apart_at_any_size() -> None:
    weak = use("weak_attractions")
    for sigma in (quantity("0.34 nm"), quantity("3.4 nm"), quantity("1 m")):
        bound = weak.closest_fraction * weak.lowest_point(sigma)
        assert not weak.no_two_atoms_crowd(bound * exact("0.999"), sigma)
        assert weak.no_two_atoms_crowd(bound * exact("1.001"), sigma)
        assert not weak.no_two_atoms_crowd.applies(-bound, sigma)
