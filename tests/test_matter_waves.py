"""Waves and cold atoms that the library once got wrong: scattering, condensates, and antennas."""

import math
from typing import Any

import pytest

from totum import ChemError, agrees, cos, exact, pi, quantity, sqrt, use

NM = quantity("1 nm")
PER_NM = quantity("1 nm^-1")


def _mott_over_rutherford(degrees: float, eta: float, spin_term: float) -> float:
    """Mott's area over Rutherford's, for two identical particles (spin_term: -1 for spin 1/2).

    From the Mott formula in the centre-of-mass frame, as written by Mott (1930) and in the notes
    by Suzuki (Binghamton), eq. 36: 1/sin^4 + 1/cos^4 + c cos(eta ln tan^2) / (sin^2 cos^2).
    """
    half = math.radians(degrees) / 2
    sin2, cos2 = math.sin(half) ** 2, math.cos(half) ** 2
    phase = eta * math.log(math.tan(half) ** 2)
    bracket = 1 / sin2**2 + 1 / cos2**2 + spin_term * math.cos(phase) / (sin2 * cos2)
    return bracket * sin2**2


def test_two_identical_protons_are_outside_the_rutherford_range() -> None:
    """For two protons at 2.5 MeV, Mott's area is 22% under Rutherford's at 60 degrees."""
    scattering, constants, particles = use("scattering"), use("constants"), use("particles")
    electrostatics = use("electrostatics")
    proton = particles.proton
    charge = proton.charge * constants.elementary_charge
    coupling = electrostatics.potential_energy(charge, charge, NM) * NM
    energy, reduced = quantity("2.5 MeV"), proton.mass / 2
    k = sqrt(2 * reduced * energy) / constants.reduced_planck
    eta = float((coupling / constants.reduced_planck / sqrt(2 * energy / reduced)).value)
    assert _mott_over_rutherford(60, eta, -1) == pytest.approx(0.779, abs=0.002)
    assert _mott_over_rutherford(120, eta, -1) == pytest.approx(7.01, abs=0.02)

    def case(angle: Any, identical: bool) -> tuple[Any, ...]:
        area = scattering.screened_charge_area(coupling, energy, reduced, angle, 100 / k)
        return area, coupling, energy, reduced, angle, 100 / k, identical

    assert scattering.rutherford.applies(*case(pi / 3, False))
    assert not scattering.rutherford.applies(*case(pi / 3, True))
    assert not scattering.rutherford.applies(*case(2 * pi / 3, True))


def test_the_blockade_and_the_vortex_density_are_refused_where_they_mean_nothing() -> None:
    """A pair at no distance, an empty superatom, and a superfluid at rest are all refused."""
    cold = use("cold_atoms")
    drive = quantity("1 MHz") * quantity("6.62607015e-34 J s")
    radius = quantity("3.67 um")
    coefficient = drive * radius**6
    blockade = cold.the_blockade_radius_is_where_the_shift_matches_the_drive
    assert blockade.applies(coefficient, drive, radius)
    assert blockade(coefficient, drive, radius)
    assert not blockade(2 * coefficient, drive, radius)
    assert not blockade.applies(coefficient, drive, 0 * radius)
    assert not blockade.applies(coefficient, 0 * drive, radius)
    together = cold.a_blockaded_ensemble_is_driven_faster_by_the_root_of_its_count
    assert together(3 * drive, drive, 9)
    assert not together.applies(3 * drive, drive, 0)
    assert not together.applies(3 * drive, drive, exact("9/2"))
    mass = quantity("1.443e-25 kg")
    rotation = quantity("628.3185307 rad/s")
    whirls = cold.rotation_sets_the_vortex_density
    density = cold.vortex_density(mass, rotation)
    assert whirls.applies(density, mass, rotation)
    assert whirls(density, mass, rotation)
    assert not whirls.applies(density, mass, 0 * rotation)
    assert not whirls.applies(density, 0 * mass, rotation)
    with pytest.raises(ChemError):
        cold.vortex_density(mass, quantity("1 m"))


def test_the_fraction_of_a_trap_follows_the_counted_transition_and_not_the_large_n_one() -> None:
    """With the large-N temperature the formula was off by 0.069 at 0.8 of it, against 0.02."""
    cold = use("cold_atoms")
    number, frequency = 10_000, 2 * pi * quantity("100 Hz")
    large = cold.critical_temperature(number, frequency)
    counted = cold.transition_temperature(number, frequency)
    assert counted < large * exact("0.97")
    assert abs(cold.excited_atoms(frequency, counted) / number - 1) < exact("0.01")

    def share(temperature: Any) -> Any:
        return 1 - cold.excited_atoms(frequency, temperature) / number

    at = large * exact("4/5")
    assert not cold.trap_condensate_fraction(share(at), number, at, large)
    at = counted * exact("4/5")
    assert cold.trap_condensate_fraction(share(at), number, at, counted)


def test_a_hard_ball_is_outside_the_range_where_tan_delta_is_infinite_or_zero() -> None:
    """At ka = 1.5708 (a pole) and 3.1416 (a zero) the steps were 3.5e-5 and 1.8e-5 off."""
    ball = use("scattering").hard_ball_tan_shift
    for edge in ("1.5708 nm", "4.7124 nm", "3.1416 nm"):
        assert not ball.applies(0, PER_NM, quantity(edge))
        assert ball.gap(0, PER_NM, quantity(edge)) > exact("1e-5")
    assert ball.applies(0, PER_NM, quantity("1.4 nm"))
    assert ball.applies(0, PER_NM, quantity("1.7 nm"))


def test_a_well_with_almost_no_scattering_length_does_not_give_four_pi_a_squared() -> None:
    """At k a = 0.05 and a length of 4.5e-5 nm the area was 105 times the formula, and applied."""
    scattering = use("scattering")
    k, zero = quantity("0.05 nm^-1"), quantity("4.4934 nm^-1")
    depth = zero + quantity("1e-5 nm^-1")
    length = scattering.scattering_length(depth, NM)
    area = scattering.area_of_partial_waves(
        [scattering.square_well_tan_shift.formula(k, zero, NM)], k
    )
    assert area > 4 * pi * length**2 * 10
    assert not scattering.low_energy_area.applies(area, k, length, NM)
    assert scattering.low_energy_area.applies(4 * pi * NM**2, k / 10, NM, NM)


def test_the_doppler_floor_is_asked_only_of_atoms_with_two_levels() -> None:
    cold = use("cold_atoms")
    life = quantity("16.2492 ns")
    floor = cold.doppler_limit(life)
    assert cold.doppler_floor.applies(floor * 2, life, 1)
    assert not cold.doppler_floor.applies(floor / 6, life, 4)
    assert cold.doppler_floor(floor * 2, life, 1)
    assert not cold.doppler_floor(floor / 2, life, 1)


def test_no_partial_waves_gives_no_area_and_is_refused() -> None:
    scattering = use("scattering")
    for call in (
        scattering.area_of_partial_waves,
        scattering.forward_part_in_step,
        scattering.area_by_angle,
    ):
        with pytest.raises(ChemError, match="at least one partial wave"):
            call([], PER_NM)


def test_a_wrong_unit_is_refused_by_rutherford_area_and_landau_speed() -> None:
    scattering, cold = use("scattering"), use("cold_atoms")
    with pytest.raises(ChemError, match="the energy must be a quantity in J"):
        scattering.rutherford_area(quantity("1 J m"), quantity("1 m"), pi / 3)
    with pytest.raises(ChemError, match="the coupling must be a quantity in J m"):
        scattering.rutherford_area(quantity("1 m"), quantity("1 J"), pi / 3)
    with pytest.raises(ChemError, match="the momentum must be a quantity in kg m/s"):
        cold.landau_speed([(quantity("1 m"), quantity("1 J"))])
    with pytest.raises(ChemError, match="the energy must be a quantity in J"):
        cold.landau_speed([(quantity("1 kg m/s"), quantity("1 m"))])
    with pytest.raises(ChemError, match="a pair"):
        cold.landau_speed([1, 2])


def test_the_whirl_range_is_false_and_does_not_raise_for_turns_that_are_not_a_number() -> None:
    """`int(turns)` raised a bare TypeError for a quantity."""
    cold, mass = use("cold_atoms"), use("particles").proton.mass
    quantum = cold.circulation_quantum(mass)
    assert not cold.quantized_whirls.applies(quantum, mass, quantity("1 m"))
    assert not cold.quantized_whirls.applies(quantum, quantity("1 m"), 1)
    assert not cold.quantized_whirls.applies(quantum, mass, "a")
    assert cold.quantized_whirls.applies(quantum, mass, 1)


def test_an_antenna_current_that_is_not_even_radiates_the_sum_of_its_parts() -> None:
    """The sine part of the field was dropped: even plus odd gave 73.20 ohm and not 74.44."""
    radiating = use("radiating_charges")
    wavelength = quantity("1 m")
    half = wavelength / 2

    def even(u: Any) -> Any:
        return cos(pi * u / 2)

    def odd(u: Any) -> Any:
        return u * cos(pi * u / 2)

    both = radiating.radiation_resistance(half, wavelength, lambda u: even(u) + odd(u))
    each = radiating.radiation_resistance(half, wavelength, even) + radiating.radiation_resistance(
        half, wavelength, odd
    )
    assert agrees(both, each)
    assert both > quantity("74 ohm")


def test_an_antenna_needs_a_length_and_a_wavelength_in_metres() -> None:
    radiating = use("radiating_charges")
    with pytest.raises(ChemError, match="the length must be a quantity in m"):
        radiating.radiation_resistance(quantity("1 s"), quantity("1 m"), lambda u: 1)
    with pytest.raises(ChemError, match="the wavelength must be a quantity in m"):
        radiating.radiation_resistance(quantity("1 m"), 3, lambda u: 1)


def test_morse_levels_satisfy_the_action_rule_only_below_dissociation() -> None:
    semiclassical, constants = use("semiclassical"), use("constants")
    depth, step = quantity("8 J"), quantity("4 J")
    energy = semiclassical.morse_level(3, depth, step)
    action = semiclassical.morse_action(energy, depth, step)
    assert energy == quantity("7.875 J")
    ground = semiclassical.morse_level(0, depth, step)
    assert semiclassical.morse_transition(0, 3, depth, step) == energy - ground
    with pytest.raises(ChemError, match="upper Morse level must exceed the lower level"):
        semiclassical.morse_transition(3, 0, depth, step)
    assert semiclassical.bohr_sommerfeld(3, action)
    assert not semiclassical.bohr_sommerfeld(2, action)
    with pytest.raises(ChemError, match="outside"):
        semiclassical.morse_level(4, depth, step)
    assert not semiclassical.bohr_sommerfeld.applies(True, constants.planck)
    assert not semiclassical.bohr_sommerfeld.applies(0, quantity("1 J"))


def test_the_quantum_virial_law_distinguishes_coulomb_and_harmonic_averages() -> None:
    virial = use("semiclassical").quantum_virial
    kinetic, potential = quantity("1 J"), quantity("-2 J")
    assert virial(-1, kinetic, potential)
    assert not virial(2, kinetic, potential)
    assert virial(2, kinetic, kinetic)
    assert not virial.applies(2, -kinetic, potential)
    assert not virial.applies(2, kinetic, quantity("1 m"))


def test_wkb_transmission_refuses_a_shallow_or_dimensionally_wrong_action() -> None:
    semiclassical, constants = use("semiclassical"), use("constants")
    hbar = constants.reduced_planck
    assert not semiclassical.wkb_transmission.applies(exact("1/2"), hbar / 2)
    assert not semiclassical.wkb_transmission.applies(exact("1/2"), quantity("1 J"))
    with pytest.raises(ChemError, match=r"barrier action.*exceed.* hbar"):
        semiclassical.tunnelling_probability(hbar / 2)
    with pytest.raises(ChemError, match=r"barrier action.*exceed.* hbar"):
        semiclassical.wkb_transmission(exact("1/2"), hbar / 2)


@pytest.mark.library_program("quantum/semiclassical")
def test_the_wigner_function_refuses_a_level_that_is_not_a_whole_number() -> None:
    semiclassical = use("semiclassical")
    place, push = quantity("0 m"), quantity("0 kg m/s")
    gram, per_second = quantity("1 g"), quantity("1 s^-1")
    with pytest.raises(ChemError, match="whole number that is not negative"):
        semiclassical.wigner_oscillator(-1, place, push, gram, per_second)
    with pytest.raises(ChemError, match="whole number that is not negative"):
        semiclassical.wigner_oscillator(exact("1/2"), place, push, gram, per_second)
    with pytest.raises(ChemError, match="the mass must be above zero"):
        semiclassical.wigner_oscillator(1, place, push, 0 * gram, per_second)
    with pytest.raises(ChemError, match="the frequency must be above zero"):
        semiclassical.wigner_oscillator(1, place, push, gram, -per_second)


@pytest.mark.library_program("quantum/semiclassical")
def test_the_brackets_refuse_a_point_that_carries_units() -> None:
    """The brackets work on scaled phase space, where a vanishing derivative keeps its meaning."""
    semiclassical = use("semiclassical")
    cube = semiclassical.position_to_the(3)
    push_cube = semiclassical.momentum_to_the(3)
    with pytest.raises(ChemError, match="the position must be a plain number"):
        semiclassical.poisson_bracket(cube, push_cube, quantity("2 m"), 3)
    with pytest.raises(ChemError, match="the momentum must be a plain number"):
        semiclassical.poisson_bracket(cube, push_cube, 2, quantity("3 kg m/s"))
    with pytest.raises(ChemError, match="hbar must be a plain number"):
        semiclassical.moyal_bracket(cube, push_cube, 2, 3, quantity("1 J s"))


@pytest.mark.library_program("quantum/semiclassical")
def test_the_moyal_bracket_parts_from_the_poisson_one_only_above_the_second_power() -> None:
    """Both sides of the law's range, and the exact size of the gap where it fails."""
    semiclassical = use("semiclassical")
    assert semiclassical.moyal_matches_poisson.applies(2, 3, 2, 3, 1)
    assert semiclassical.moyal_matches_poisson(2, 3, 2, 3, 1)
    assert not semiclassical.moyal_matches_poisson.applies(3, 3, 2, 3, 1)
    assert not semiclassical.moyal_matches_poisson.applies(3, 3, 2, 3, quantity("1 J s"))
    cube = semiclassical.position_to_the(3)
    push_cube = semiclassical.momentum_to_the(3)
    classical = semiclassical.poisson_bracket(cube, push_cube, 2, 3)
    quantum = semiclassical.moyal_bracket(cube, push_cube, 2, 3, 2)
    assert classical - quantum == 6
