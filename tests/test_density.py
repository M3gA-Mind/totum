"""Densities of electrons: columns of numbers, points in space, and the rules that use them."""

import operator

import pytest

from totum import ChemError, H, He, Li, N, O, exact, log, quantity, use


def test_functionals_agree_with_an_independent_program() -> None:
    """As computed once with PySCF 2.15, with over 10,000 points for each atom."""
    correlation, functionals = use("electron_correlation"), use("density_functionals")
    rules = (functionals.local, functionals.sloped, functionals.mixed)
    for molecule, expected in (
        (correlation.rich_water, ("-75.8415725", "-76.3218460", "-76.3255812")),
        (functionals.rich_atoms[O], ("-74.4857554", "-74.9737961", "-74.9849993")),
        (functionals.rich_oxygen, ("-149.2535485", "-150.1800207", "-150.1683971")),
    ):
        for rule, energy in zip(rules, expected, strict=True):
            found = functionals.Density(molecule, rule)
            assert abs(found.energy - exact(energy)) < exact("1e-4")


def test_more_points_come_closer_to_the_independent_program() -> None:
    functionals, correlation = use("density_functionals"), use("electron_correlation")
    nitrogen = correlation.rich_nitrogen
    found = functionals.Density(nitrogen, functionals.sloped, radii=50, angles=194)
    assert abs(found.energy - exact("-109.4043206")) < exact("1e-5")


def test_the_search_for_orbitals_settles_where_it_used_to_swing() -> None:
    """Mixing in a quarter of the last field let water swing for ever, a quarter hartree off."""
    correlation, functionals = use("electron_correlation"), use("density_functionals")
    found = functionals.Density(correlation.rich_water, functionals.local, rounds=15)
    assert abs(found.energy - exact("-75.8415725")) < exact("1e-4")


def test_functionals_explain_what_is_wrong() -> None:
    orbitals, functionals = use("molecular_orbitals"), use("density_functionals")
    hydrogen = orbitals.in_pairs(H, H, exact("1.4"))
    with pytest.raises(ChemError, match="did not settle in 1 rounds"):
        functionals.Density(hydrogen, functionals.local, rounds=1)
    with pytest.raises(ChemError, match="there is no atom of He here"):
        functionals.alone(He, functionals.local)
    with pytest.raises(ChemError, match="110 and 194 points, not 100"):
        functionals.Density(hydrogen, functionals.local, angles=100)


def test_a_cloud_that_leans_gets_points_on_all_sides() -> None:
    """The nucleus looks the same in every mirror, but a slanted orbital on it does not."""
    orbitals, grids = use("molecular_orbitals"), use("molecular_grids")
    atom = orbitals.Molecule([(O, (0, 0, 0))], unpaired=2)
    grid = grids.Grid(atom.integrals)
    assert grid.flipped == [0, 1, 2]
    straight = [atom._cloud(shapes) for shapes in atom.shapes]
    assert grid.suits(straight)
    n, one = atom.integrals.count, 2**128
    slanted = [[0] * n for _ in range(n)]
    for i in (2, 3):
        for j in (2, 3):
            slanted[i][j] = one // 2  # One electron in x + y.
    assert not grid.suits([straight[0], slanted])


def test_an_atom_with_a_leaning_cloud_has_the_same_energy() -> None:
    """Turning the empty place of nitrogen's ion costs nothing but the error of the points."""
    orbitals, functionals = use("molecular_orbitals"), use("density_functionals")

    class Turned(functionals.Density):  # type: ignore[misc, name-defined]
        """Starts with the electrons of one spin in x + y and z."""

        def _start(self) -> list[list[list[int]]]:
            clouds: list[list[list[int]]] = super()._start()
            up = clouds[0]
            for i in (2, 3):
                for j in (2, 3):
                    up[i][j] = 2**128 // 2
            return [up, clouds[1]]

    ion = orbitals.Molecule([(N, (0, 0, 0))], charge=1, unpaired=2)
    straight = functionals.Density(ion, functionals.sloped)
    turned = Turned(ion, functionals.sloped)
    assert not turned._grid.flipped
    assert abs(straight.energy - turned.energy) < exact("2e-4")


def test_columns_explain_what_is_wrong() -> None:
    columns = use("columns")
    x = columns.Column([1, 2])
    with pytest.raises(ChemError, match="columns of 2 and 3 numbers do not match"):
        x * columns.Column([1, 2, 3])
    with pytest.raises(ChemError, match="whole powers from 1 up"):
        x**-1
    with pytest.raises(ChemError, match="with a zero in it cannot divide"):
        1 / columns.Column([1, 0])
    for function, name in (
        (columns.logarithm, "the logarithm"),
        (columns.root, "the square root"),
        (columns.cube_root, "the cube root"),
    ):
        with pytest.raises(ChemError, match=f"{name} of a column needs numbers above zero"):
            function(columns.Column([1, -1]))


def test_logarithms_of_tiny_numbers_are_as_good_as_the_steps_allow() -> None:
    columns = use("columns")
    for number, error in (("1e-30", "2e-19"), ("1e-45", "4e-4")):
        found = columns.logarithm(columns.Column([exact(number)])).numbers()[0]
        assert abs(log(exact(number)) - found) < exact(error)


def test_slopes_by_what_did_not_matter_are_zero() -> None:
    columns = use("columns")
    x, y = columns.Column([2, 3]), columns.Column([5, 7])
    by_x, by_y = columns.slopes(x * x + x, x, y)
    assert by_x.numbers() == [5, 7]
    assert by_y.numbers() == [0, 0]


def test_lithium_hydride_leans_less_with_functionals() -> None:
    """Dipoles come with the density, and the gas spreads the cloud more evenly than orbitals."""
    orbitals, functionals = use("molecular_orbitals"), use("density_functionals")
    molecule = orbitals.in_pairs(Li, H, exact(3))
    found = functionals.Density(molecule, functionals.local)
    assert abs(found.dipole[2]) < abs(molecule.dipole[2])


def test_slopes_are_right_where_hardly_any_electrons_are() -> None:
    """Steps of 2^-96 were too coarse there: the slope by the density came out as 0.012.

    The slope by the steepness pulls at an electron too, with the steepness over the density. Both
    must be right to a millionth of the whole pull.
    """
    calculus, columns = use("calculus"), use("columns")
    rule = use("density_functionals").sloped.paired
    for density, steep in (("1e-13", "3"), ("1e-13", "1000"), ("1e-10", "3"), ("0.01", "1000")):
        case = exact(density), exact(steep)
        inputs = [columns.Column([x]) for x in case]
        known = rule(*calculus.variables(*case, order=1))
        right = [calculus.derivative(known, k).value.value for k in range(2)]
        found = [x.numbers()[0] for x in columns.slopes(rule(*inputs), *inputs)]
        least = abs(right[0]) / 10**6
        assert abs(found[0] - right[0]) < least, case
        assert abs(found[1] - right[1]) * case[1] / case[0] < least, case


def test_bonds_are_claimed_only_where_the_rule_was_found_to_hold() -> None:
    """Hydrogen pulled to 3.5 Bohr radii has a gap over 3 eV, and half of the bond it should have.

    The true energies are from PySCF 2.15, with all ways to share two electrons among the orbitals
    of aug-cc-pVQZ.
    """
    orbitals, functionals = use("molecular_orbitals"), use("density_functionals")
    law, rule = functionals.gives_the_bond, functionals.sloped
    for distance, right, inside in (("1.401", "4.73", True), ("3.5", "0.86", False)):
        density = functionals.Density(orbitals.in_pairs(H, H, exact(distance), rich=True), rule)
        bond = 2 * functionals.alone(H, rule) - density.energy
        found, right_ = bond * functionals.hartree, exact(right) * quantity("1 eV")
        assert law.applies(found, right_, density) == inside
        assert law.test(found, right_, density) == inside
    known = quantity("498 kJ/mol")
    few = orbitals.in_pairs(H, H, exact("1.401"))
    for density in (
        functionals.Density(functionals.rich_oxygen, functionals.local),
        functionals.Density(few, rule),
        functionals.Density(orbitals.in_pairs(Li, H, exact(3)), rule),
    ):
        assert not law.applies(known, known, density)


def test_a_gap_needs_an_empty_orbital() -> None:
    orbitals, functionals = use("molecular_orbitals"), use("density_functionals")
    helium = functionals.Density(orbitals.Molecule([(He, (0, 0, 0))]), functionals.sloped)
    with pytest.raises(ChemError, match="no empty orbital"):
        helium.gap()
    assert not functionals.gives_the_bond.applies(exact(1), exact(1), helium)


def test_a_torn_bond_is_two_atoms_only_if_its_electrons_may_part() -> None:
    """Kept in a pair, the electrons of two hydrogens 10 Bohr radii apart cost 2 eV too much."""
    orbitals, functionals = use("molecular_orbitals"), use("density_functionals")
    rule = functionals.sloped
    paired, parted = (
        functionals.Density(orbitals.in_pairs(H, H, exact(10), unpaired=n, rich=True), rule)
        for n in (0, 2)
    )
    atoms = 2 * functionals.alone(H, rule)
    assert abs(parted.energy - atoms) < exact("2e-4")
    assert paired.energy - atoms > exact("0.06")


def test_wrong_choices_for_a_density_are_explained() -> None:
    orbitals, functionals = use("molecular_orbitals"), use("density_functionals")
    grids, rule = use("molecular_grids"), functionals.local
    hydrogen = orbitals.in_pairs(H, H, exact("1.4"))
    for share in (2, -1):
        with pytest.raises(ChemError, match="a share of the exchange is from 0 to 1"):
            functionals.Functional(sloped=True, exchange=share)
    with pytest.raises(ChemError, match="True or False"):
        functionals.Functional("PBE")
    with pytest.raises(ChemError, match="such as `sloped`, not 'PBE'"):
        functionals.Density(hydrogen, "PBE")
    with pytest.raises(ChemError, match="a Molecule of `molecular_orbitals`"):
        functionals.Density("H2", rule)
    for radii in (0, -1, "many"):
        with pytest.raises(ChemError, match="`radii` is a whole number from 1 up"):
            functionals.Density(hydrogen, rule, radii=radii)
    for angles in (0, [110]):
        with pytest.raises(ChemError, match="balls of 110 and 194 points"):
            grids.Grid(hydrogen.integrals, angles=angles)
    with pytest.raises(ChemError, match="the integrals of a molecule"):
        grids.Grid(hydrogen)
    for rounds in (0, -2, "x"):
        with pytest.raises(ChemError, match="`rounds` is a whole number from 1 up"):
            functionals.Density(hydrogen, rule, rounds=rounds)
        with pytest.raises(ChemError, match="`rounds` is a whole number from 1 up"):
            orbitals.in_pairs(H, H, exact("1.4"), rounds=rounds)


def test_columns_hold_plain_numbers() -> None:
    columns = use("columns")
    x = columns.Column([1, 2])
    with pytest.raises(ChemError, match="plain numbers"):
        columns.Column([quantity("2 m")])
    for combine in (operator.mul, operator.add, operator.truediv):
        with pytest.raises(ChemError, match="plain numbers"):
            combine(x, quantity("2 m"))
    with pytest.raises(ChemError, match="cannot divide a column by zero"):
        x / 0
    with pytest.raises(ChemError, match="at least one number"):
        columns.Column([])
    with pytest.raises(ChemError, match="too small to tell from zero"):
        columns.logarithm(columns.Column([exact("1e-60")]))
    for pair in ((5, x), (x, 5)):
        with pytest.raises(ChemError, match="slopes are of a column, by columns"):
            columns.slopes(*pair)


def test_a_gas_of_electrons_explains_what_is_wrong() -> None:
    gas = use("electron_gas")
    for parts in ((1, 0), (-1, 3), (exact("1.5"), 1)):
        for formula in (gas.energy, gas.motion, gas.exchange, gas.correlation):
            with pytest.raises(ChemError, match="from 0 to 2 and add up to 2"):
                formula(exact(2), *parts)
    for formula in (gas.exchange, gas.correlation):
        with pytest.raises(ChemError, match="both spins or of none"):
            formula(exact(2), 1)
    with pytest.raises(ChemError, match="a number per volume"):
        gas.spacing_in(5)


def test_the_gas_agrees_with_each_simulation_to_its_own_error() -> None:
    gas = use("electron_gas")
    law = gas.matches_simulation
    right = gas.energy(exact(100))
    assert law(exact(100), right)
    assert not law(exact(100), right + exact("0.0001"))


def test_a_sheet_plasmon_in_a_semiconductor_well_follows_stern() -> None:
    """With 1e15 electrons a square metre, a fifteenth of the electron's mass and a mean
    permittivity of 7, omega^2 = n e^2 q / (2 epsilon_0 epsilon m); a sheet with no electrons is
    refused with a message."""
    gas = use("electron_gas")
    constants, particles = use("constants"), use("particles")
    n, q, epsilon = quantity("1e15 m^-2"), quantity("2e6 m^-1"), exact(7)
    mass = particles.electron.mass / 15
    omega = gas.sheet_plasmon(n, q, mass, epsilon)
    charge = constants.elementary_charge
    expected = n * charge**2 * q / (2 * constants.vacuum_permittivity * epsilon * mass)
    assert abs(omega**2 / expected - 1) < exact("1e-6")
    assert gas.two_dimensional_plasmon(omega, n, q, mass, epsilon)
    assert not gas.two_dimensional_plasmon(omega * exact("1.1"), n, q, mass, epsilon)
    assert not gas.two_dimensional_plasmon.applies(omega, n, quantity("1e9 m^-1"), mass, epsilon)
    with pytest.raises(ChemError, match="needs electrons and a ripple"):
        gas.sheet_plasmon(quantity("0 m^-2"), q, mass, epsilon)
