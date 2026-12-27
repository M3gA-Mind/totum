"""What the programs on quantum states that change in time refuse, and the bounds they promise."""

from collections.abc import Callable
from typing import Any

import pytest

from totum import (
    ChemError,
    agrees,
    amplitude,
    cos,
    exact,
    measured,
    phase,
    pi,
    quantity,
    sin,
    source,
    turn,
    use,
)

HALF = exact("1/2")
REFERENCE = source("test-dynamics", "Synthetic dynamics readings")


@pytest.fixture
def m() -> Any:
    return use("matrices")


@pytest.fixture
def evolution() -> Any:
    return use("time_evolution")


@pytest.mark.parametrize("time", ["1/7", "3", "40", "-40", "390"])
def test_the_true_state_lies_within_the_stated_error(m: Any, evolution: Any, time: str) -> None:
    """The answer for one Pauli matrix is a cosine and a sine, which share no code with it.

    The error must also stay small for long times. Bounds on each entry would grow without end.
    """
    (x,), (y,) = evolution.evolved(m.column(1, 0), m.pauli_x, exact(time)).rows
    for found, right in ((x.re, cos(exact(time))), (y.im, -sin(exact(time)))):
        assert 0 < found.error < exact("1e-20")
        assert abs(found - right).least <= 0


def test_an_evolution_error_cannot_cancel_between_components(m: Any, evolution: Any) -> None:
    start = m.column(m.root(HALF), m.root(HALF))
    after = evolution.evolved(start, m.pauli_z, pi / 2)
    assert agrees(m.average(m.pauli_x, after), -1)


def test_a_measured_energy_keeps_its_source_and_conditions(m: Any, evolution: Any) -> None:
    gap = measured("2.00(1)", REFERENCE, sample="test level")
    (x,), _ = evolution.evolved(m.column(1, 0), m.diagonal(gap, -gap), exact(1)).rows
    assert x.re.error > exact("0.001")
    assert x.re.sources == {REFERENCE}
    assert x.re.contexts == gap.contexts


def test_separately_bounded_state_coordinates_can_err_in_opposite_directions(
    m: Any, evolution: Any
) -> None:
    reading = measured("0.0(1)", REFERENCE)
    state = m.column(amplitude(reading, -reading), 0)
    (x,), _ = evolution.evolved(state, m.pauli_z, exact(0)).rows
    assert (x.re - x.im).most >= 2 * reading.most


def test_rejects_energies_and_states_that_do_not_fit(m: Any, evolution: Any) -> None:
    up = m.column(1, 0)
    with pytest.raises(ChemError, match="can be an energy"):
        evolution.evolved(up, m.Matrix([[0, 1], [0, 0]]), exact(1))
    with pytest.raises(ChemError, match="a column of 3 rows"):
        evolution.evolved(up, m.identity(3), exact(1))
    with pytest.raises(ChemError, match="at most 400 can be followed"):
        evolution.evolved(up, m.pauli_z, exact(401))


def test_units_must_cancel_in_energy_times_time(m: Any, evolution: Any) -> None:
    energy = m.diagonal(quantity("1 eV"), quantity("-1 eV"))
    with pytest.raises(ChemError, match="give the `reduced_planck`"):
        evolution.evolved(m.column(1, 0), energy, quantity("1 fs"))


def test_ladder_states_refuse_what_they_cannot_hold() -> None:
    ladder = use("ladder_states")
    with pytest.raises(ChemError, match="no states with -1 quanta"):
        ladder.quanta(-1)
    with pytest.raises(ChemError, match="over 100 quanta"):
        ladder.steady(exact(11))
    for share in (exact(-1), exact("9/10")):
        with pytest.raises(ChemError, match="from 0 to below 9/10"):
            ladder.squeezed(share)
    assert ladder.lowered(ladder.quanta(0)) == {}


def test_a_steady_state_keeps_nearly_all_of_its_chance() -> None:
    ladder = use("ladder_states")
    for size in (exact(0), turn(exact("1/3")) * 3, amplitude(6, 8)):
        total = sum(x.probability for x in ladder.steady(size).values())
        assert abs(total - 1) < exact("1e-28")


def test_a_steady_state_takes_a_size_with_an_error() -> None:
    state = use("ladder_states").steady(phase(1) * 2)
    assert abs(sum(x.probability for x in state.values()) - 1) < exact("1e-20")


def test_leaks_take_shares_from_0_to_1() -> None:
    open_systems = use("open_systems")
    for make in (open_systems.loss, open_systems.blur, open_systems.scramble):
        for share in (exact("-1/10"), exact("11/10")):
            with pytest.raises(ChemError, match="from 0 to 1"):
                make(share)


def test_a_phase_cannot_outlast_twice_the_energy() -> None:
    open_systems, mixed = use("open_systems"), use("mixed_states")
    rho = mixed.from_arrow(exact(1), exact(0), exact(0))
    with pytest.raises(ChemError, match="twice as long as its energy"):
        open_systems.relaxed(rho, exact(1), exact(1), exact(3))
    last = open_systems.relaxed(rho, exact(1), exact(1), exact(2))
    assert mixed.is_state(last)


def test_half_a_turn_is_not_read_as_a_small_phase() -> None:
    with pytest.raises(ChemError, match="does not cover this case"):
        use("geometric_phase").phase_of_a_round_trip(exact("1/4"))


def test_the_golden_rule_is_refused_outside_its_range(evolution: Any) -> None:
    for case in (("1/2", "1", "4"), ("1/2", "1", "1/10"), ("9/8", "1", "1/2")):
        with pytest.raises(ChemError, match="does not cover this case"):
            evolution.chance_to_stay(*(exact(x) for x in case))


@pytest.mark.parametrize("time", ["3", "10", "30"])
def test_an_uncertain_energy_spoils_the_state_only_in_step_with_time(
    m: Any, evolution: Any, time: str
) -> None:
    """Two energies that differ by d lead to states that differ by at most d times the time.

    Both ends of the range must still lie within the stated error.
    """
    (least, most), off = (exact("0.997"), exact("1.003")), exact("0.003")
    strength = (least + most) / 2 + off * measured("0(1)", REFERENCE) / 3
    x = evolution.evolved(m.column(1, 0), m.pauli_x * strength, exact(time)).rows[0][0].re
    assert x.measured
    assert x.error < exact("1.01") * strength.error * exact(time) + exact("1e-20")
    for end in (strength.least, strength.most):
        assert abs(x - cos(end * exact(time))).least <= 0


def test_an_uncertain_time_counts_like_an_uncertain_energy(m: Any, evolution: Any) -> None:
    time = measured("10.000(1)", REFERENCE)
    x = evolution.evolved(m.column(1, 0), m.pauli_x, time).rows[0][0].re
    assert x.measured and x.error < exact("1.01") * time.error
    for end in (time.least, time.most):
        assert abs(x - cos(end)).least <= 0


def test_a_hopeless_energy_still_gives_a_number_of_the_right_size(m: Any, evolution: Any) -> None:
    """Whatever the energy is, no state is longer than it was, so no error exceeds twice that."""
    strength = measured("1.00(1)", REFERENCE)
    x = evolution.evolved(m.column(1, 0), m.pauli_x * strength, exact(300)).rows[0][0].re
    assert x.error < exact("2.001")


def test_hbar_is_above_zero(m: Any, evolution: Any) -> None:
    """With hbar below zero, time would silently run backwards."""
    for hbar in (0, -1, quantity("-1 J s")):
        with pytest.raises(ChemError, match="hbar is above zero"):
            evolution.evolved(m.column(1, 0), m.pauli_x, exact(1), hbar)
        with pytest.raises(ChemError, match="hbar is above zero"):
            evolution.changing(m.pauli_x, m.pauli_z, hbar)


def test_states_and_energies_are_matrices(m: Any, evolution: Any) -> None:
    for state, energy in (([1, 0], m.pauli_x), (m.column(1, 0), [[0, 1], [1, 0]])):
        with pytest.raises(ChemError, match=r"a `Matrix`, as made by `matrices`"):
            evolution.evolved(state, energy, exact(1))
    with pytest.raises(ChemError, match=r"a `Matrix`, as made by `matrices`"):
        evolution.change([[0, 1], [1, 0]], exact(1))


def test_a_crowd_needs_levels_that_are_apart(evolution: Any) -> None:
    for spacing in (exact(0), exact(-1)):
        assert not evolution.chance_to_stay.applies(HALF, spacing, exact(1))
        with pytest.raises(ChemError, match="does not cover this case"):
            evolution.chance_to_stay(HALF, spacing, exact(1))


def test_the_sweep_formula_holds_up_to_the_edge_of_its_range(evolution: Any) -> None:
    for case in ((exact(1), exact("0.912")), (exact("1/100"), exact(1))):
        assert evolution.chance_to_jump.gap(*case) < exact("0.007")
    assert not evolution.chance_to_jump.applies(exact(1), exact("0.91"))


def test_the_bell_curve_holds_up_to_the_edge_of_its_range() -> None:
    phase_left = use("open_systems").phase_left
    for links in ((exact("0.316"),) * 10, (exact("0.3"),) * 11, (exact("0.316"),)):
        assert phase_left.gap(links, exact(1)) < exact("0.009")
    assert not phase_left.applies((exact("0.317"),) * 10, exact(1))
    assert not phase_left.applies((), exact(1))


def test_times_to_lose_energy_and_phase_are_above_zero() -> None:
    open_systems, mixed = use("open_systems"), use("mixed_states")
    rho = mixed.from_arrow(exact(1), exact(0), exact(0))
    one = exact(1)
    calls: list[Callable[[Any], Any]] = [
        lambda t: open_systems.times_fit(t, one),
        lambda t: open_systems.times_fit(one, t),
        lambda t: open_systems.times_fit(t, 5 * t),
        lambda t: open_systems.phase_time(t, one),
        lambda t: open_systems.phase_time(one, t),
        lambda t: open_systems.relaxed(rho, one, t, one),
        lambda t: open_systems.relaxed(rho, one, one, t),
    ]
    for bad in (exact(0), exact(-1)):
        for call in calls:
            with pytest.raises(ChemError, match="above zero"):
                call(bad)
    with pytest.raises(ChemError, match="cannot run backwards"):
        open_systems.relaxed(rho, exact(-1), one, one)
    assert mixed.arrow(open_systems.relaxed(rho, exact(0), one, one)) == (1, 0, 0)


def test_only_the_state_of_one_qubit_relaxes(m: Any) -> None:
    open_systems = use("open_systems")
    with pytest.raises(ChemError, match="not a state"):
        open_systems.relaxed(m.identity(2), exact(1), exact(1), exact(1))
    with pytest.raises(ChemError, match="one qubit"):
        open_systems.relaxed(m.identity(3) / 3, exact(1), exact(1), exact(1))


def test_the_length_of_a_state_does_not_change_its_averages() -> None:
    """Only the direction of a state has a meaning, so half of one is as uncertain as all of it."""
    ladder = use("ladder_states")
    short = ladder.scaled(ladder.quanta(0), HALF)
    assert ladder.uncertain(short)
    assert ladder.spread_squared(ladder.placed, short) == HALF
    assert ladder.average(ladder.counted, ladder.scaled(ladder.quanta(3), 2)) == 3
    for nothing in ({}, {0: turn(0) * 0}):
        with pytest.raises(ChemError, match="The state has some length"):
            ladder.uncertain(nothing)
        with pytest.raises(ChemError, match="nothing is in this state"):
            ladder.spread_squared(ladder.placed, nothing)


def test_quanta_are_whole() -> None:
    with pytest.raises(ChemError, match="no states with 1/2 quanta"):
        use("ladder_states").quanta(HALF)


def test_a_way_has_corners() -> None:
    with pytest.raises(ChemError, match="at least two corners"):
        use("geometric_phase").way_sum([], exact(1))


def test_dyson_orders_later_hamiltonians_on_the_left(m: Any, evolution: Any) -> None:
    time = exact("1/10")
    x, z = m.pauli_x, m.pauli_z
    segments = ((x, time), (z, time))
    result, remainder = evolution.dyson_second_order(segments)
    reverse, _ = evolution.dyson_second_order(tuple(reversed(segments)))
    assert m.same(result - reverse, (x @ z - z @ x) * time**2)
    assert exact("1/750") <= remainder < exact("1/750") + exact("1e-40")
    assert evolution.dyson_remainder(segments, 1)
    assert not evolution.dyson_remainder.applies((*segments, (m.identity(3), time)), 1)
    with pytest.raises(ChemError, match="durations are nonnegative"):
        evolution.dyson_second_order(((x, -time),))


def test_dyson_refuses_segments_without_a_hermitian_energy_and_duration(
    m: Any, evolution: Any
) -> None:
    for bad in (((m.pauli_x,),), ((m.Matrix([[0, 1], [0, 0]]), 1),)):
        assert not evolution.dyson_remainder.applies(bad, 1)
        with pytest.raises(ChemError, match="Hermitian energy matrix and duration"):
            evolution.dyson_second_order(bad)


def test_driven_spatial_schrodinger_uses_the_potential_at_each_time() -> None:
    schrodinger, calculus = use("schrodinger"), use("calculus")

    def real(x: Any, t: Any) -> Any:
        return calculus.cosine(t**2 / 2) + 0 * x

    def imaginary(x: Any, t: Any) -> Any:
        return -calculus.sine(t**2 / 2) + 0 * x

    points = [(exact(0), exact(t)) for t in (0, 1, 2)]
    assert schrodinger.moves_as_schrodinger_says(
        real, imaginary, lambda x, t: t, points, time_dependent=True
    )
    assert not schrodinger.moves_as_schrodinger_says(real, imaginary, lambda x: 1, points)


def test_oblique_collision_keeps_tangential_velocity_and_reverses_normal_approach() -> None:
    mechanics = use("mechanics")
    kg, speed = quantity("1 kg"), quantity("1 m/s")
    a, b = (5 * speed, 5 * speed), (0 * speed, 0 * speed)
    normal = (exact("3/5"), exact("4/5"))
    first, second = mechanics.collision_velocities(kg, 3 * kg, a, b, normal, HALF)
    assert first == (exact("11/40") * speed, exact("-13/10") * speed)
    assert second == (exact("63/40") * speed, exact("21/10") * speed)
    assert mechanics.oblique_collision(first, second, kg, 3 * kg, a, b, normal, HALF)
    assert not mechanics.oblique_collision(a, b, kg, 3 * kg, a, b, normal, HALF)
    assert -4 * first[0] + 3 * first[1] == -4 * a[0] + 3 * a[1]
    assert -4 * second[0] + 3 * second[1] == 0 * speed
    for coefficient in (0, HALF, 1):
        first, second = mechanics.collision_velocities(kg, 3 * kg, a, b, normal, coefficient)
        assert tuple(x + 3 * y for x, y in zip(first, second, strict=True)) == a
        separation = sum(n * (y - x) for n, x, y in zip(normal, first, second, strict=True))
        assert separation == coefficient * 7 * speed
    with pytest.raises(ChemError, match="unit normal"):
        mechanics.collision_velocities(kg, kg, a, b, (1, 1), HALF)
    with pytest.raises(ChemError, match="approach"):
        mechanics.collision_velocities(kg, kg, b, a, normal, HALF)


def test_each_bounce_flight_is_restitution_times_the_last_until_an_elastic_ball() -> None:
    mechanics = use("mechanics")
    speed, gravity = quantity("1 m/s"), quantity("1 m s^-2")
    times = mechanics.flight_times(exact("4/5"), 5 * speed, 10 * gravity, 4)
    assert times[1:] == tuple(exact("4/5") * t for t in times[:-1])
    assert times[0] == exact("4/5") * quantity("1 s")
    assert mechanics.repeated_impacts(exact("4/5"), 5 * speed, 10 * gravity, 4)
    with pytest.raises(ChemError, match="up to \\(not including\\) 1"):
        mechanics.flight_times(1, 5 * speed, 10 * gravity, 4)
    with pytest.raises(ChemError, match="`count` must be a number"):
        mechanics.flight_times(exact("4/5"), 5 * speed, 10 * gravity, True)
    for unreadable in (None, "half"):
        assert not mechanics.repeated_impacts.applies(unreadable, 5 * speed, 10 * gravity, 4)
        with pytest.raises(ChemError, match="give restitution"):
            mechanics.flight_times(unreadable, 5 * speed, 10 * gravity, 4)
    uncertain = measured("10.0(1)", REFERENCE) * speed
    assert mechanics.repeated_impacts(exact("1/2"), uncertain, 10 * gravity, 1)


def test_rocket_burns_add_and_reverse_mass_change_is_refused() -> None:
    mechanics = use("mechanics")
    m, u = quantity("1 kg"), quantity("2 km/s")
    whole = mechanics.rocket_velocity_gain(4 * m, m, u)
    split = mechanics.rocket_velocity_gain(4 * m, 2 * m, u) * 2
    assert abs(whole - split) < quantity("1e-20 m/s")
    assert mechanics.rocket_equation(whole, 4 * m, m, u)
    assert mechanics.rocket_velocity_gain(m, m, u) == 0 * u
    assert not mechanics.rocket_equation(u, 4 * m, m, u)
    with pytest.raises(ChemError, match="initial mass"):
        mechanics.rocket_velocity_gain(m, 4 * m, u)


def test_power_law_virial_keeps_surface_and_finite_time_terms() -> None:
    mechanics = use("mechanics")
    energy = quantity("1 J")
    assert mechanics.power_law_virial(2 * energy, -4 * energy, -1, 0 * energy, 0 * energy)
    assert mechanics.power_law_virial(3 * energy, -4 * energy, -1, 2 * energy, 0 * energy)
    assert mechanics.power_law_virial(3 * energy, 2 * energy, 2, energy, energy)
    assert not mechanics.power_law_virial(3 * energy, -4 * energy, -1, 0 * energy, 0 * energy)
    assert not mechanics.power_law_virial.applies(-energy, energy, 2, 0 * energy, 0 * energy)
    assert not mechanics.power_law_virial.applies(energy, energy, energy, 0 * energy, 0 * energy)
