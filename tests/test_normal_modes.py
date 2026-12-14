"""Swings of molecules of any shape: what is refused, and the exact parts, without long runs."""

import pytest

from totum import C, ChemError, H, N, O, exact, use


def _globals() -> dict[str, object]:
    return use("normal_modes").analyse.__globals__  # type: ignore[no-any-return]


def test_swings_need_isotopes_a_place_for_each_atom_and_known_orbitals() -> None:
    modes = use("normal_modes")
    atoms, places = ((H, 1), (H, 1)), ((0, 0, 0), (0, 0, 1))
    with pytest.raises(ChemError, match="`orbitals` is one of few or rich, and not 'best'"):
        modes.analyse(atoms, places, orbitals="best")
    with pytest.raises(ChemError, match=r"pair of an element and its mass number, such as \(H"):
        modes.analyse((H, H), places)
    with pytest.raises(ChemError, match="give one place"):
        modes.analyse(atoms, places[:1])
    with pytest.raises(ChemError, match="at least two atoms"):
        modes.analyse(((H, 1),), places[:1])


def test_a_molecule_out_of_its_axes_is_refused_before_any_electron_is_solved() -> None:
    """Bent water with nothing along an axis has no turn or mirror among those it can name."""
    places = ((0, 0, 0), (exact("1.4"), exact("0.3"), 0), (exact("-0.4"), exact("1.7"), 0))
    with pytest.raises(ChemError, match="put the molecule in its axes"):
        use("normal_modes").analyse(((O, 16), (H, 1), (H, 1)), places)


def test_nuclei_that_are_pushed_are_sent_to_at_rest() -> None:
    """Hydrogen at 1.2 Bohr radii is pushed together: the answer says what to call."""
    places = ((0, 0, 0), (0, 0, exact("1.2")))
    with pytest.raises(ChemError, match=r"not at rest.*use `at_rest`"):
        use("normal_modes").analyse(((H, 1), (H, 1)), places)


def test_hydrogen_rests_and_swings_once_as_a_symmetric_swing() -> None:
    """Two atoms are the simplest case: 3N - 5 = 1 swing, with 5 slides and turns, and it is Ag."""
    modes = use("normal_modes")
    atoms = ((H, 1), (H, 1))
    places = modes.at_rest(atoms, ((0, 0, 0), (0, 0, exact("1.4"))))
    found = modes.analyse(atoms, places)
    assert (len(found.modes), found.slides) == (1, 5)
    assert found.modes[0].species == "Ag"
    assert found.modes[0].least < found.modes[0].wavenumber < found.modes[0].most


def test_a_table_with_a_way_to_fall_is_a_ridge_and_not_swings() -> None:
    only_swings = _globals()["_only_swings"]
    one = [[exact(1), exact(0)], [exact(0), exact(-1)]]
    mass = [[exact(1), exact(0)], [exact(0), exact(1)]]
    with pytest.raises(ChemError, match="rest on a ridge"):
        only_swings(one, mass)  # type: ignore[operator]
    flat = [[exact(1), exact(0)], [exact(0), exact(0)]]
    with pytest.raises(ChemError, match="rest on a ridge"):
        only_swings(flat, mass)  # type: ignore[operator]


def test_eigenvalues_of_a_pair_of_tables_are_counted_and_bounded_exactly() -> None:
    below = _globals()["_below"]
    eigenvalue = _globals()["_eigenvalue"]
    h = [[exact(2), exact(1)], [exact(1), exact(2)]]
    m = [[exact(1), exact(0)], [exact(0), exact(1)]]
    assert [below(h, m, exact(x)) for x in (0, 2, "2.5")] == [0, None, 1]  # type: ignore[operator]
    low, high = eigenvalue(h, m, 1, exact(10))  # type: ignore[operator]
    assert low <= 3 <= high and high - low < exact("1e-5")


def test_a_stretched_bond_shows_a_pivot_that_vanishes_and_is_moved_off() -> None:
    """If `x` is an eigenvalue of a corner, the count has no sign there. Ask a little higher."""
    counted = _globals()["_counted"]
    h = [[exact(2), exact(0)], [exact(0), exact(5)]]
    m = [[exact(1), exact(0)], [exact(0), exact(1)]]
    where, count = counted(h, m, exact(2))  # type: ignore[operator]
    assert where > 2 and count == 1


def test_only_straight_places_leave_five_slides_and_turns() -> None:
    external = _globals()["_external"]
    line = [(0, 0, exact(z)) for z in (0, 1, 5)]
    plane = [(0, 0, 0), (1, 0, 0), (0, 1, 0)]
    assert len(external(line)) == 5  # type: ignore[operator]
    assert len(external(plane)) == 6  # type: ignore[operator]


def test_symmetry_is_found_with_masses_and_not_only_elements() -> None:
    """A hydrogen and a heavy hydrogen cannot swap, so a mirror between them is not a symmetry."""
    symmetry = _globals()["_symmetry"]
    places = [(0, 0, exact(-1)), (0, 0, exact(1))]
    same = symmetry([H, H], [exact(1836), exact(1836)], places)  # type: ignore[operator]
    different = symmetry([H, H], [exact(1836), exact(3670)], places)  # type: ignore[operator]
    assert "C2(y)" in same and "C2(y)" not in different
    assert set(different) == {"E", "C2(z)", "s(xz)", "s(yz)"}


def test_carbon_and_nitrogen_atoms_swapping_places_are_not_a_symmetry() -> None:
    """Hydrogen cyanide lies on z, with no turn that puts H where N is."""
    symmetry = _globals()["_symmetry"]
    places = [(0, 0, exact(-3)), (0, 0, exact(-1)), (0, 0, exact(1))]
    found = symmetry([H, C, N], [exact(1836), exact(21874), exact(25520)], places)  # type: ignore[operator]
    assert set(found) == {"E", "C2(z)", "s(xz)", "s(yz)"}
