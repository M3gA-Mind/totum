"""Library programs at the edges of their range: bounds that must hold, and where they stop."""

from typing import Any

import pytest

from totum import ChemError, agrees, exact, log, measured, quantity, source, sqrt, thing, use


def _setting() -> tuple[Any, Any]:
    """The program and the Sun's pull, loaded as a test runs so that `conftest` sees the checks."""
    return use("curved_spacetime"), use("orbits").sun.pull


def _path(rounds: str, eccentricity: str) -> object:
    curved, gravity = _setting()
    radius = curved.schwarzschild_radius(gravity)
    return thing("a path", half_length=exact(rounds) * radius, eccentricity=exact(eccentricity))


def test_a_lifted_parcel_needs_a_heat_capacity() -> None:
    """Air that holds no heat has no temperature to lose on the way up."""
    air = use("greenhouse")
    cools = air.unsaturated_air_cools_at_gravity_over_its_heat
    heat = air.dry_air_heat
    rate = quantity("9.80665 m s^-2") / heat
    assert cools.applies(rate, heat)
    assert cools(rate, heat)
    assert not cools.applies(rate, 0 * heat)
    # Condensing water slows the cooling, and no water leaves it unchanged.
    moist = air.saturated_lapse_rate(quantity("280 K"), exact("0.006"), heat, air.dry_air_gas)
    assert moist < rate


def test_geodesic_turns_with_different_step_counts_agree_in_strong_gravity() -> None:
    """The sum over steps leaves out a quadrature error, which the bound must include."""
    curved, gravity = _setting()
    path = _path("5", "1/2")
    coarse = curved.turn_from_geodesic(gravity, path, 24)
    fine = curved.turn_from_geodesic(gravity, path, 96)
    assert agrees(coarse, fine)
    # The two differ by about 2e-20 here, so a bound of rounding size would not do.
    assert abs(coarse.value - fine.value) > 10**-22
    assert coarse.error > abs(coarse.value - fine.value)


def test_geodesic_turn_of_a_circle_has_no_quadrature_error() -> None:
    curved, gravity = _setting()
    circle = _path("50", "0")
    assert curved.turn_from_geodesic(gravity, circle, 4).error < exact("1e-30")


@pytest.mark.parametrize(("rounds", "eccentricity"), [("2", "1/2"), ("2.5", "0")])
def test_geodesic_turn_refuses_a_path_its_bound_cannot_cover(
    rounds: str, eccentricity: str
) -> None:
    """Comes within 1 radius; and a circle at 2.5 radii stays out yet has s (2 near + far) = 1.2."""
    curved, gravity = _setting()
    with pytest.raises(ChemError, match="too close to the mass"):
        curved.turn_from_geodesic(gravity, _path(rounds, eccentricity))


def test_single_slit_brightness_straight_ahead_is_one() -> None:
    optics = use("optics")
    width, light = quantity("1 um"), quantity("550 nm")
    assert optics.one_slit_brightness(width, 0, light) == 1
    nearly = optics.one_slit_brightness(width, exact("1e-9"), light)
    assert exact("0.999999") < nearly < 1


def test_single_slit_brightness_straight_ahead_keeps_the_mark_of_a_measured_width() -> None:
    width = measured("1.00(1) um", source("test-library_edges-a-ruler", "A ruler"))
    found = use("optics").one_slit_brightness(width, 0, quantity("550 nm"))
    assert found == 1 and found.measured


def test_strong_coupling_error_holds_the_true_solution() -> None:
    """Solve the same equation to 60 halvings, far past the 24 of `strength`, and compare."""
    force = use("strong_force")
    start, at, energy = quantity("0.118"), quantity("100 GeV"), quantity("10 GeV")
    found = force.strength(energy, start=start, at=at)
    first, second = force.slope_terms(5)
    ratio = second / first

    def clock(s: Any) -> Any:
        return 1 / s + ratio * log(ratio * s / (1 + ratio * s))

    target = clock(start) + first * (log(energy / at) * 2)
    low, high = exact("0.01"), exact("1.5")
    for _ in range(60):
        middle = (low + high) / 2
        low, high = (middle, high) if clock(middle).value > target.value else (low, middle)
    # The clock falls with the coupling, so the true answer is between `low` and `high`.
    assert found.least <= low and high <= found.most


def test_a_light_boson_needs_a_scale_and_an_anomaly_that_mean_something() -> None:
    """Its mass times its scale is fixed, so neither may be zero, and E/N carries its own sign."""
    axions = use("axions")
    scale = quantity("1e12 GeV")
    mass = axions.mass_at(scale)
    assert axions.mass_from_the_scale.applies(mass, scale)
    assert axions.mass_from_the_scale(mass, scale)
    assert not axions.mass_from_the_scale.applies(mass, quantity("0 GeV"))
    assert not axions.mass_from_the_scale.applies(0 * mass, scale)
    # Ten times the scale is a tenth of the mass, so the first mass no longer fits the second scale.
    assert not axions.mass_from_the_scale(mass, 10 * scale)
    coupling = axions.coupling_at(scale, 0)
    assert axions.photon_coupling.applies(coupling, scale, 0)
    assert not axions.photon_coupling.applies(coupling, scale, -1)
    assert not axions.photon_coupling.applies(coupling, quantity("0 GeV"), 0)


def test_strong_coupling_refuses_energies_beyond_the_searched_range() -> None:
    with pytest.raises(ChemError, match=r"too weak here"):
        use("strong_force").strength(
            quantity("1e40 GeV"), start=quantity("0.118"), at=quantity("100 GeV")
        )


@pytest.mark.parametrize(("start", "end", "area"), [(0, 1, "1/3"), (1, 4, "21"), (-2, 3, "35/3")])
def test_integral_with_whole_number_limits_stays_exact(start: int, end: int, area: str) -> None:
    found = use("calculus").integral(lambda x: x * x, start, end)
    assert found == exact(area)


def test_levels_of_any_links_need_a_table_of_whole_steps() -> None:
    electrons = use("conjugation")
    with pytest.raises(ChemError, match="only a table of whole numbers"):
        electrons.levels_of([[exact(0), exact("1/2")], [exact("1/2"), exact(0)]])
    with pytest.raises(ChemError, match="must be symmetric"):
        electrons.levels_of([[0, 1], [2, 0]])
    # Three levels at the same place, and one that no whole number hits.
    assert (
        electrons.levels_of([[0, 1, 1, 1], [1, 0, 1, 1], [1, 1, 0, 1], [1, 1, 1, 0]])[:3]
        == [-1] * 3
    )
    low = electrons.levels_of(electrons.chain(3))[0]
    assert low.least < -sqrt(2) < low.most


@pytest.mark.parametrize("rows", [[], [[]], [[0, 1], [1]], [[0, 1]], [[0], [1]], 5, [5, 5]])
def test_levels_need_as_many_rows_as_columns(rows: object) -> None:
    with pytest.raises(ChemError, match="as many rows as columns"):
        use("conjugation").levels_of(rows)


def test_levels_far_apart_are_found_without_counting_at_every_whole_number() -> None:
    far = 10**30
    low, high = use("conjugation").levels_of(iter([[far, 1], [1, -far]]))
    # The true ones are 5e-31 further out than `far`, so a bound may end right at it.
    assert low.least < -far <= low.most
    assert high.least <= far < high.most
    assert use("conjugation").levels_of([[far, 0], [0, -far]]) == [-far, far]


def test_levels_around_a_value_are_counted_exactly() -> None:
    electrons = use("conjugation")
    # A chain of three has levels at 0 and at plus and minus the square root of 2.
    assert electrons.levels_around(electrons.chain(3), 0) == (1, 1, 1)
    assert electrons.levels_around(electrons.chain(3), exact("141421356/100000000")) == (2, 0, 1)
    with pytest.raises(ChemError, match="only a table of whole numbers"):
        electrons.levels_around([[exact("1/2")]], 0)


def test_links_that_can_be_read_only_once_are_refused() -> None:
    flat = use("flat_molecules")
    count, links = flat.row(3)
    for count_levels in (flat.high_levels, flat.low_levels, flat.weak_levels, flat.levels_at_zero):
        with pytest.raises(ChemError, match="as a list"):
            count_levels(2, (link for link in [(0, 1), (1, 0)]))
    for ask in (
        flat.double_bonds,
        flat.one_high_level_takes_three_links,
        flat.weak_levels_and_double_bonds_share_the_links,
        flat.weak_levels_take_two_links,
        flat.levels_at_zero_take_three_links,
        flat.levels_at_zero_cost_double_bonds,
        flat.outer_levels_need_double_bonds,
    ):
        assert ask(count, links) == ask(count, tuple(links))
        with pytest.raises(ChemError, match="as a list"):
            ask(count, iter(links))


def test_flat_molecules_refuse_links_that_make_no_sense() -> None:
    flat = use("flat_molecules")
    with pytest.raises(ChemError, match="linked twice"):
        flat.high_levels(2, [(0, 1), (1, 0)])
    with pytest.raises(ChemError, match="not two different atoms"):
        flat.double_bonds(2, [(0, 2)])
    with pytest.raises(ChemError, match="at least 3 atoms"):
        flat.ring(2)


def test_most_double_bonds_are_found_where_a_hasty_choice_fails() -> None:
    flat = use("flat_molecules")
    assert flat.double_bonds(*flat.row(4)) == 2
    assert flat.double_bonds(*flat.star(3)) == 1
    assert flat.double_bonds(*flat.ring(7)) == 3
    assert flat.double_bonds(*flat.heawood) == 7
    # Two triangles joined by a link have a double bond on it and one in each.
    triangles = [(0, 1), (1, 2), (0, 2), (2, 3), (3, 4), (4, 5), (3, 5)]
    assert flat.double_bonds(6, triangles) == 3


def test_no_laws_about_a_molecule_without_atoms() -> None:
    flat = use("flat_molecules")
    with pytest.raises(ChemError, match="does not cover this case"):
        flat.one_high_level_takes_three_links(0, [])


@pytest.mark.parametrize("most", [0, -1, 2.0, True])
def test_skeletons_need_at_least_one_atom(most: object) -> None:
    flat = use("flat_molecules")
    assert list(flat.skeletons(1)) == [(1, ())]
    message = "`most` must be a number, not True" if most is True else "at least 1 atom"
    with pytest.raises(ChemError, match=message):
        list(flat.skeletons(most))


@pytest.mark.parametrize(
    ("count", "links"),
    [
        (2, [("a", "b")]),
        (3, [(0, 1, 2)]),
        (2, [(0,)]),
        (2, [0]),
        (2, 5),
        (2, [(0, 1.0)]),
        (2, [(False, True)]),
        (2, [(1, 1)]),
        (2, [(0, -1)]),
    ],
)
def test_links_must_be_pairs_of_numbered_atoms(count: int, links: object) -> None:
    for build in (use("conjugation").linked, use("flat_molecules").high_levels):
        with pytest.raises(ChemError, match=r"pair of atoms|two different atoms|as a list"):
            build(count, links)


@pytest.mark.parametrize("count", [2.0, "2", True, -1, None])
def test_the_number_of_atoms_is_a_whole_number(count: object) -> None:
    for build in (use("conjugation").linked, use("flat_molecules").high_levels):
        message = "`count` must be a number, not True" if count is True else "number of atoms"
        with pytest.raises(ChemError, match=message):
            build(count, [])


def test_membrane_bending_compares_with_the_round_sphere() -> None:
    bending = use("membranes").sphere_minimizes_bending
    assert bending(1, 0, True)
    assert bending(exact("3/2"), 0, True)
    assert not bending(exact("99/100"), 0, True)


@pytest.mark.parametrize(
    "case", [(1, 1, True), (1, False, True), (1, 0, False), (1, 0, 1), (True, 0, True)]
)
def test_membrane_bending_refuses_cases_outside_the_sphere_comparison(
    case: tuple[object, ...],
) -> None:
    bending = use("membranes").sphere_minimizes_bending
    message = "genus-zero surface"
    if case[0] is True:
        message = "`energy_ratio` must be a number, not True"
    elif case[1] is False:
        message = "`genus` must be a number, not False"
    with pytest.raises(ChemError, match=message):
        bending(*case)


def test_lattice_foam_face_count_cuts_off_at_fourteen() -> None:
    faces = use("foams").minimum_faces_in_lattice_foam
    assert faces((14,), True, True)
    assert faces([15, 15], True, True)
    assert not faces((13, 13), True, True)


@pytest.mark.parametrize(
    "case",
    [
        ((14,), False, True),
        ((14,), True, False),
        ((14,), 1, True),
        ((14,), True, 1),
        ((13, 15), True, True),
        ((), True, True),
        ((True,), True, True),
        ((exact("29/2"),), True, True),
    ],
)
def test_lattice_foam_face_count_requires_the_average_to_describe_every_cell(
    case: tuple[object, ...],
) -> None:
    faces = use("foams").minimum_faces_in_lattice_foam
    with pytest.raises(ChemError, match="same positive integer face count"):
        faces(*case)


@pytest.mark.library_program("cosmos/kasner_evolution")
def test_kasner_evolution_bounds_a_perturbed_nonuniform_history() -> None:
    kasner = use("kasner_evolution")
    nodes = [(0, 1, 1), ("1/4", "3/4", "7/8"), ("3/4", "5/8", "3/4")]
    result = kasner.check_expansion(1, nodes)
    assert result.expansion == exact("11/24")
    assert abs(result.expansion - exact("8/21")) <= result.error
    assert result.trace_residual == exact("7/16")
    assert result.shear_residual >= exact("1/2")
    assert result.constraint == exact("13/192")
    assert result.discretization == exact("43/256")
    assert result.error == (
        2 * (result.initial_error + result.step_defect + result.discretization) / 3
        + result.constraint / exact("11/8")
    )


@pytest.mark.library_program("cosmos/kasner_evolution")
def test_kasner_constraint_bound_covers_interior_of_a_step() -> None:
    result = use("kasner_evolution").check_expansion(6, [(0, 5, 4), (1, 4, 1)])
    # At u = 7/8 the constraint exceeds both nodal values, 3 and 5.
    trace, shear = exact("33/8"), exact("11/8")
    assert 5 < (trace**2 - shear**2) / 3 <= result.constraint
    assert result.initial_error == 1


@pytest.mark.library_program("cosmos/kasner_evolution")
def test_kasner_time_discretization_bound_decreases_with_euler_refinement() -> None:
    kasner = use("kasner_evolution")
    errors = []
    for count in (1, 2, 4):
        h = exact("1/4") / count
        trace = exact(1)
        nodes = [(exact(0), trace, trace)]
        for i in range(1, count + 1):
            trace -= h * trace**2
            nodes.append((i * h, trace, trace))
        result = kasner.check_expansion(1, nodes)
        assert result.initial_error == result.step_defect == result.constraint == 0
        assert 0 < abs(result.expansion - exact("8/15")) <= result.error
        errors.append(result.error)
    assert errors[0] > errors[1] > errors[2]


@pytest.mark.parametrize(
    ("initial_trace", "nodes", "message"),
    [
        (0, [(0, 1, 1), (1, 1, 1)], "positive initial trace"),
        (1, [(0, 1, 1)], "at least two"),
        (1, [(0, 1), (1, 1, 1)], "each Kasner node"),
        (1, [(1, 1, 1), (2, 1, 1)], "start at zero"),
        (1, [(0, 1, 1), (0, 1, 1)], "strictly increase"),
        (1, [(0, 1, 1), (1, 1, -1)], "positive trace and shear"),
        (1, [(0, 1, 1), (1, True, 1)], "is not an exact number"),
    ],
)
@pytest.mark.library_program("cosmos/kasner_evolution")
def test_kasner_evolution_refuses_invalid_data(
    initial_trace: int, nodes: list[tuple[int, ...]], message: str
) -> None:
    kasner = use("kasner_evolution")
    with pytest.raises(ChemError, match=message):
        kasner.check_expansion(initial_trace, nodes)
