"""What the programs on many particles, spins, light, and real qubits refuse or estimate."""

from typing import Any

import pytest

from totum import ChemError, exact, quantity, turn, use

HALF = exact("1/2")


def test_a_place_must_be_there() -> None:
    many = use("many_particles")
    for make in (many.add_fermion, many.remove_fermion, many.add_boson, many.remove_boson):
        for place in (-1, 2):
            with pytest.raises(ChemError, match="no place"):
                make(place)(many.empty(2))


def test_an_operator_needs_every_state_it_leads_to() -> None:
    many = use("many_particles")
    with pytest.raises(ChemError, match="not in the list"):
        many.as_matrix(many.add_fermion(0), [(0, 0)])


def test_a_wave_fills_a_state_for_one_particle_only() -> None:
    """A second fermion in the same wave cancels completely, whatever the wave."""
    many = use("many_particles")
    add = many.in_wave([turn(0), turn(exact("1/5")), turn(exact("3/7"))], many.add_fermion)
    once = add(many.empty(3))
    assert len(once) == 3
    assert add(once) == {}


def test_light_refuses_what_makes_no_sense() -> None:
    light = use("quantum_light")
    with pytest.raises(ChemError, match="no beams with"):
        light.photons(1, -1)
    with pytest.raises(ChemError, match="a share from 0 to 1"):
        light.mirror(light.photons(1, 0), exact("3/2"))
    with pytest.raises(ChemError, match="no light here"):
        light.companions({0: 1})


def test_a_dicke_state_needs_a_step_of_its_ladder_and_atoms_to_count() -> None:
    light = use("quantum_light")
    with pytest.raises(ChemError, match="with r = 1 it cannot be 1/2"):
        light.dicke_rate(exact(1), HALF)
    with pytest.raises(ChemError, match="an angular momentum is 0, 1/2, 1"):
        light.dicke_rate(exact("1/3"), exact("1/3"))
    with pytest.raises(ChemError, match="a whole number of atoms, at least one: not 0"):
        light.brightest(0)
    assert not light.dicke_ladder.applies(1, True, HALF)


def test_a_mirror_leaves_other_beams_alone() -> None:
    light = use("quantum_light")
    after = light.chances(light.mirror(light.photons(0, 2, 1), HALF, 1, 2))
    assert sum(after.values()) == 1
    assert all(numbers[0] == 0 and sum(numbers) == 3 for numbers in after)


def test_only_two_levels_make_a_qubit() -> None:
    physical, particles = use("physical_qubits"), use("particles")
    field = quantity("1 T")
    with pytest.raises(ChemError, match="has 3 levels"):
        physical.frequency(particles.w_boson, exact(2), field)
    with pytest.raises(ChemError, match="needs 1 or -1"):
        physical.levels(particles.neutron, exact(2), field)


def test_a_gate_is_the_same_whatever_the_phase_of_the_whole() -> None:
    physical, m = use("physical_qubits"), use("matrices")
    one = m.identity(2)
    assert physical.same_but_for_a_phase(one * turn(exact("1/3")), one)
    assert not physical.same_but_for_a_phase(m.pauli_z, one)
    assert not physical.same_but_for_a_phase(one * 2, one)


def test_large_rings_have_a_formula_only_where_it_was_compared() -> None:
    chains = use("spin_chains")
    for case in ((8, exact(1)), (2, exact(1)), (5, exact("-1/20")), (HALF, exact(1))):
        with pytest.raises(ChemError, match="does not cover this case"):
            chains.lowest_energy(*case)


def test_operators_for_fermions_refuse_a_place_with_two() -> None:
    """Such a state belongs to bosons, and used to lose both particles at once."""
    many = use("many_particles")
    for make in (many.add_fermion, many.remove_fermion):
        for place in (0, 1):
            with pytest.raises(ChemError, match="at most one fermion"):
                make(place)({(2, 0): turn(0)})


def test_places_and_particles_are_counted_from_zero() -> None:
    many, light = use("many_particles"), use("quantum_light")
    for places in (-1, HALF):
        with pytest.raises(ChemError, match="whole number of places"):
            many.empty(places)
        with pytest.raises(ChemError, match="whole number of places"):
            many.fillings(places, 1)
    with pytest.raises(ChemError, match="no beams with"):
        light.photons(HALF)


def test_a_determinant_needs_as_many_rows_as_columns() -> None:
    many = use("many_particles")
    with pytest.raises(ChemError, match="as many rows as columns"):
        many.determinant([[1, 2, 3], [4, 5, 6]])
    with pytest.raises(ChemError, match="at most 7 rows"):
        many.determinant([[1] * 8] * 8)
    assert many.determinant([[1, 2], [3, 4]]) == -2


def test_a_ring_has_at_least_two_spins_one_half() -> None:
    chains = use("spin_chains")
    with pytest.raises(ChemError, match="at least two spins"):
        chains.swapping({(0,): turn(0)})
    with pytest.raises(ChemError, match="0 for up or 1 for down"):
        chains.swapping({(0, 2): turn(0)})


def test_only_whole_waves_fit_a_ring() -> None:
    chains = use("spin_chains")
    with pytest.raises(ChemError, match="whole number of waves"):
        chains.one_flipped(4, HALF)
    assert not chains.flips_travel.applies(2, 1, -1)
    assert chains.flips_travel.applies(3, 1, -1)


def test_the_gap_does_not_depend_on_which_way_the_field_points() -> None:
    chains = use("spin_chains")
    assert chains.gap(exact(-1)) == 0
    assert chains.gap(exact(-3)) == chains.gap(exact(3)) == 4


def test_a_mirror_joins_two_beams_that_are_there() -> None:
    light = use("quantum_light")
    pair = light.photons(1, 0)
    for first, second in ((0, 0), (0, -1), (0, 2)):
        with pytest.raises(ChemError, match="two different beams"):
            light.mirror(pair, HALF, first, second)
    for beam in (-1, 2):
        with pytest.raises(ChemError, match="no beam"):
            light.delayed(pair, HALF, beam)
    with pytest.raises(ChemError, match="nothing is in this state"):
        light.mirror({}, HALF)


def test_chances_of_light_are_chances() -> None:
    light = use("quantum_light")
    for wrong in ({1: exact(3)}, {1: exact(2), 2: exact(-1)}, {}):
        with pytest.raises(ChemError, match="chances"):
            light.companions(wrong)


def test_warm_light_leaves_out_no_more_than_it_says() -> None:
    """The first 200 numbers hold only 86% of all chances if the mean is 100."""
    light = use("quantum_light")
    assert abs(sum(light.warm(exact(2)).values()) - 1) < exact("1e-25")
    assert abs(sum(light.warm(exact(20)).values()) - 1) < exact("1e-25")
    assert light.warm(exact(0)) == {0: 1}
    with pytest.raises(ChemError, match="at most 20"):
        light.warm(exact(100))
    with pytest.raises(ChemError, match="at most 20"):
        light.warm(-HALF)


def test_two_photons_cannot_be_more_than_alike() -> None:
    with pytest.raises(ChemError, match="from 0 to 1"):
        use("quantum_light").alike(2)


def test_a_box_holds_at_least_one_quantum() -> None:
    with pytest.raises(ChemError, match="at least one"):
        use("quantum_light").atom_in_a_box(exact(1), exact(0), 0)


def test_a_pulse_needs_a_wave_and_a_share() -> None:
    physical = use("physical_qubits")
    one = quantity("1 s^-1")
    for share, rate in ((HALF, 0 * one), (-HALF, one), (HALF, -one)):
        with pytest.raises(ChemError, match="above zero"):
            physical.pulse_time(share, rate)
    assert not physical.circuit_gap.applies(exact(0), exact(0))


def test_the_sum_over_paths_refuses_what_it_cannot_settle() -> None:
    paths = use("path_integrals")

    def spring(x: Any) -> Any:
        return x**2 / 2

    for reach, slice_, message in (
        (exact(1), exact("1/10"), "reach the edge"),
        (exact(20), exact("1/10"), "too far apart"),
        (exact(4), exact(0), "above zero"),
        (exact(4), exact("-1/10"), "above zero"),
    ):
        with pytest.raises(ChemError, match=message):
            paths.energy_from_paths(spring, reach, slice_)
    # A well so wide and flat that nothing settles within 400 short slices.
    with pytest.raises(ChemError, match="do not settle"):
        paths.energy_from_paths(lambda x: x**2 / 2000, exact(8), exact("1/10"))


def test_there_are_not_too_many_ways_to_add_up() -> None:
    paths = use("path_integrals")
    steps = {1: turn(0) / 2, -1: turn(0) / 2}
    with pytest.raises(ChemError, match="too many ways"):
        paths.every_way(steps, 0, 17)
    with pytest.raises(ChemError, match="whole number of slices"):
        paths.every_way(steps, 0, -1)
    with pytest.raises(ChemError, match="between its two ends"):
        paths.phase_stands_still([exact(0), exact(1)], lambda x: x, exact(1))


def test_the_chance_to_arrive_stops_before_all_paths_meet() -> None:
    chance = use("path_integrals").chance_to_arrive
    for time in (exact(0), exact("31/10"), exact(4)):
        with pytest.raises(ChemError, match="does not cover this case"):
            chance(time)


def test_short_waves_are_refused_for_low_levels_and_odd_wells() -> None:
    wells = use("wells")
    for case in ((0, 4), (1, 6), (2, 3), (9, 2)):
        with pytest.raises(ChemError, match="does not cover this case"):
            wells.level_by_area(*case)


def test_an_estimate_from_paths_claims_no_bound() -> None:
    """It used to carry an error of 1e-48, while the energy was 4e-4 off."""
    paths, wells = use("path_integrals"), use("wells")
    level = wells.level_by_area.raw(0, 4)
    errors = []
    for slice_ in (exact("1/10"), exact("1/20")):
        found = paths.energy_from_paths(lambda x: x**4, exact("5/2"), slice_)
        assert found.error == 0
        assert found.value.denominator < 10**40  # Rounded, as estimates are, and not a ball.
        errors.append(level - found.value)
    assert 3 < errors[0] / errors[1] < 5  # Half the slice leaves about a quarter of the error.


def test_operators_need_whole_places() -> None:
    many = use("many_particles")
    for make in (many.add_fermion, many.remove_fermion, many.add_boson, many.remove_boson):
        for place in (HALF, "a", None):
            with pytest.raises(ChemError, match="no place"):
                make(place)(many.empty(2))


def test_operators_need_numbers_of_particles() -> None:
    many = use("many_particles")
    for make in (many.add_boson, many.remove_boson):
        for wrong in (-1, HALF):
            with pytest.raises(ChemError, match="whole number of particles"):
                make(0)({(wrong, 0): turn(0)})
    for make in (many.add_fermion, many.remove_fermion, many.add_boson, many.remove_boson):
        with pytest.raises(ChemError, match="same places"):
            make(0)({(1, 0): turn(0), (1,): turn(0)})


def test_an_operator_is_made_of_something() -> None:
    many = use("many_particles")
    with pytest.raises(ChemError, match="at least one part"):
        many.mixed([])
    with pytest.raises(ChemError, match="at least one place"):
        many.in_wave([], many.add_boson)


def test_a_matrix_names_each_state_once() -> None:
    many = use("many_particles")
    with pytest.raises(ChemError, match="named twice"):
        many.as_matrix(many.mixed([(turn(0), lambda state: state)]), [(0, 1), (0, 1)])


def test_light_needs_beams_that_fit_together() -> None:
    light = use("quantum_light")
    with pytest.raises(ChemError, match="at least one beam"):
        light.photons()
    with pytest.raises(ChemError, match="same beams"):
        light.mirror({(1, 0): turn(0), (1,): turn(0)}, HALF)
    for passed in ("x", None, quantity("1 m")):
        with pytest.raises(ChemError, match="a share from 0 to 1"):
            light.mirror(light.photons(1, 0), passed)
    for beam in (HALF, "a"):
        with pytest.raises(ChemError, match="no beam"):
            light.delayed(light.photons(1, 0), HALF, beam)


def test_steps_and_slices_are_counted_and_above_zero() -> None:
    paths = use("path_integrals")
    steps = {1: turn(0) / 2, -1: turn(0) / 2}
    for walk in (paths.every_way, paths.step_by_step):
        for length in (-1, HALF, "a"):
            with pytest.raises(ChemError, match="whole number of slices"):
                walk(steps, 0, length)
    for slice_ in (exact(-1), exact(0)):
        with pytest.raises(ChemError, match="slice of time is above zero"):
            paths.action([exact(0), exact(1)], lambda x: x, slice_)


def test_springs_too_weak_for_the_places_are_refused() -> None:
    """Below 0.18 the 61 places, which must reach far, lie too far apart for slices of 1/10."""
    swing = use("path_integrals").lowest_swing
    assert swing.applies(exact("1/4"))
    assert not swing.applies(exact("1/5"))
    with pytest.raises(ChemError, match="too far apart"):
        swing.raw(exact("1/10"))


def test_spins_take_energies_in_units_of_the_link() -> None:
    chains = use("spin_chains")
    energy = quantity("1 eV")
    with pytest.raises(ChemError, match="in units of the link"):
        chains.swapping({(0, 1): turn(0)}, energy)
    with pytest.raises(ChemError, match="in units of the link"):
        chains.flips_travel(4, 1, energy)
    for wrong in (energy, "a", None):
        with pytest.raises(ChemError, match="in units of the link"):
            chains.gap(wrong)
    with pytest.raises(ChemError, match="same number of spins"):
        chains.swapping({(0, 1): turn(0), (0, 1, 1): turn(0)})


def test_a_wire_needs_a_pairing_and_at_least_two_sites() -> None:
    """Its ends keep an operator free only while the band is open and the pairing is real."""
    chains = use("spin_chains")
    free = chains.the_ends_keep_an_operator_free
    assert free.applies(True, 1, 1, exact("1/2"))
    assert free(True, 1, 1, exact("1/2"))
    assert free(False, 1, 1, 3)
    # No pairing is a plain metal, and |mu| = 2 w closes the band.
    assert not free.applies(True, 1, 0, 0)
    assert not free.applies(True, 1, 1, -2)
    with pytest.raises(ChemError, match="at least two sites"):
        chains.majorana_couplings(1, 1, 1, 0)
    with pytest.raises(ChemError, match="in units of the link"):
        chains.band_energy(0, quantity("1 eV"), 1, 0)


def test_a_ring_may_be_in_any_field_that_is_not_below_zero() -> None:
    """Rings with an odd number of spins have another lowest state if the field is reversed."""
    ring = use("spin_chains").lowest_energy
    assert ring.applies(5, exact(0))
    assert ring(5, exact(0)) == -5
    assert ring.gap(4, exact("1/20")) < exact("1e-20")
    assert not ring.applies(5, exact("-1/10"))


def test_only_so_many_roots_are_kept() -> None:
    """A program that asks for ever new roots must not fill the memory."""
    matrices = use("matrices")
    kept = matrices.root.__globals__["_found_root"].cache_info
    limit = kept().maxsize
    assert limit is not None
    for k in range(1, limit + 10):
        matrices.root(exact(k * k))
    assert kept().currsize == limit


def test_a_pulse_has_units_and_a_spin_needs_a_field() -> None:
    physical, particles = use("physical_qubits"), use("particles")
    with pytest.raises(ChemError, match="angle per time"):
        physical.pulse_time(HALF, exact(1))
    with pytest.raises(ChemError, match="magnetic field"):
        physical.turning_rate(exact(2), exact(1), exact(1))
    with pytest.raises(ChemError, match="without a field"):
        physical.frequency(particles.electron, exact(2), quantity("0 T"))
    for rounds in ("a", None, quantity("1 s")):
        with pytest.raises(ChemError, match=r"not a(n exact)? number"):
            physical.linked(rounds)


def test_pulses_and_circuits_are_refused_where_they_were_not_compared() -> None:
    physical = use("physical_qubits")
    flipped, gap = physical.chance_flipped, physical.circuit_gap
    assert flipped.applies(exact("1/41"), exact("1/5"))
    for share in (exact("1/10"), exact("9/10")):
        assert not flipped.applies(exact("1/41"), share)
        # The chance is small there, so the same stray push is a larger share of it.
        assert flipped.gap(exact("1/41"), share) > flipped.within
    assert gap.applies(exact(1000), exact(1))
    assert not gap.applies(exact(1001), exact(1))


def test_superexchange_closes_in_on_4t2_over_u_as_the_push_grows() -> None:
    many = use("many_particles")
    hop = exact(1)
    assert many.exchange_splitting(0, exact(5)) == 0
    for push in (exact(4), exact(40), exact(400)):
        gap = many.exchange_splitting(hop, push)
        assert many.superexchange(gap, hop, push)
        assert abs(gap * push / 4 - 1) < 4 / push**2 + exact("1e-9")
    assert not many.superexchange.applies(exact("0.1"), hop, exact(-2))
