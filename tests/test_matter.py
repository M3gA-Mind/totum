"""What the matter programs of the library refuse, and the cases that they used to get wrong."""

import math
from typing import Any

import pytest

from totum import Ar, ChemError, agrees, exact, measured, pi, quantity, source, sqrt, tan, use

NM = quantity("1 nm")
EV = quantity("1 eV")
ROOM = quantity("300 K")


def test_graphenes_cone_ladder_and_barrier_are_refused_where_they_say_nothing() -> None:
    """No cone at the touching point or at the zone's edge, no ladder without a field, and no
    transmission for an electron travelling along the barrier."""
    bands = use("crystal_bands")
    speed = bands.fermi_velocity
    wavenumber, field = quantity("0.1 nm^-1"), quantity("12 T")
    cone = bands.the_bands_of_graphene_meet_in_a_cone
    energy = bands.dirac_energy(speed, wavenumber)
    assert cone.applies(energy, speed, wavenumber)
    assert cone(energy, speed, wavenumber)
    assert not cone(2 * energy, speed, wavenumber)
    assert not cone.applies(energy, speed, 0 * wavenumber)
    assert not cone.applies(energy, speed, quantity("10 nm^-1"))
    ladder = bands.a_magnetic_field_stacks_graphene_as_the_root_of_the_level
    squared = bands.squared_landau_energy(speed, field, 2)
    assert ladder(squared, speed, field, 2)
    assert not ladder(squared, speed, field, 3)
    assert not ladder.applies(squared, speed, 0 * field, 2)
    assert not ladder.applies(squared, speed, field, -1)
    through = bands.a_tall_barrier_lets_a_dirac_electron_straight_through
    assert through(exact(1), 0 * pi, pi / 2)
    assert not through.applies(exact(1), pi / 2, pi / 2)
    assert agrees(bands.barrier_transmission(0 * pi, pi / 3), 1)


def test_a_mott_lobe_needs_atoms_a_coupling_and_a_chemical_potential_in_range() -> None:
    """No lobe for an empty well, none at a coupling of 1, and no expansion about a well at a
    chemical potential that would empty or fill it."""
    lattice = use("lattice_bosons")
    closes = lattice.a_mott_lobe_reaches_down_to_this_coupling
    edge = lattice.the_lobe_edge_is_where_order_costs_nothing
    first = 3 + 2 * sqrt(exact(2))
    assert closes.applies(first, 1)
    assert closes(first, 1)
    assert not closes(first, 2)
    assert not closes.applies(first, 0)
    assert not closes.applies(exact(1), 1)
    assert not closes.applies(first, exact("3/2"))
    spread = sqrt(exact(41)) / 2
    assert edge.applies(exact(10), exact("9/2") - spread, 1)
    assert edge(exact(10), exact("9/2") - spread, 1)
    assert not edge(exact(10), exact("9/2"), 1)
    assert not edge.applies(exact(10), exact(-1), 1)
    assert not edge.applies(exact(10), exact(12), 1)
    assert 1 - lattice.order_parameter_weight(exact(10), exact("9/2"), 1) > 0


def test_the_three_plasma_limits_need_something_to_measure() -> None:
    """A beta needs a field, a runaway needs electrons, and a cutoff needs a colour."""
    gas = use("plasma")
    pressure, field = quantity("1 Pa"), quantity("1 T")
    density, coulomb_log = quantity("1e20 m^-3"), exact("17.2")
    leads = gas.the_field_leads_below_a_beta_of_one
    assert leads.applies(True, pressure, field)
    assert leads(True, pressure, field)
    assert not leads.applies(True, pressure, 0 * field)
    runs = gas.electrons_run_away_above_the_critical_field
    strong = 10 * gas.connor_hastie_field(density, coulomb_log)
    assert runs(True, strong, density, coulomb_log)
    assert runs(False, strong / 100, density, coulomb_log)
    assert not runs.applies(True, 0 * strong, density, coulomb_log)
    stops = gas.light_stops_above_the_critical_density
    micron = quantity("1 um")
    assert stops(True, 10 * gas.critical_density(micron), micron)
    assert stops(False, gas.critical_density(micron) / 10, micron)
    assert not stops.applies(True, density, 0 * micron)


def test_a_wake_needs_electrons_and_the_push_needs_a_frequency() -> None:
    """No electrons, no wave to break; no frequency, no light to push with."""
    laser = use("laser_plasma")
    wake, push = laser.wave_breaking_caps_the_wake, laser.light_holds_an_electron_at_this_energy
    density = quantity("1e18 cm^-3")
    field = laser.wave_breaking_field(density)
    frequency = 2 * pi * quantity("299792458 m/s") / quantity("800 nm")
    energy = laser.ponderomotive_energy(field, frequency)
    assert wake.applies(field, density)
    assert wake(field, density)
    assert not wake.applies(field, 0 * density)
    assert not wake.applies(0 * field, density)
    assert push.applies(energy, field, frequency)
    assert push(energy, field, frequency)
    assert not push.applies(energy, field, 0 * frequency)
    assert not push.applies(-energy, field, frequency)
    strong = 2 * laser.wave_breaking_field(density) / laser.normalized_amplitude(field, frequency)
    assert laser.normalized_amplitude(strong, frequency) > 1
    assert not push.applies(laser.ponderomotive_energy(strong, frequency), strong, frequency)


def test_stationary_energy_shares_are_counted_exactly() -> None:
    raw = use("statistical_mechanics").chance_of_quanta.raw
    assert raw(0, 1) == exact("499/999")
    assert raw(0, 0) == 1
    assert raw(501, 1) == 0


def test_a_ring_needs_cells_and_a_band_needs_a_hop_and_a_spacing() -> None:
    bands = use("bands")
    with pytest.raises(ChemError, match="whole number of cells, at least 1: it is 0"):
        bands.bloch_wave(1, 0)
    with pytest.raises(ChemError, match="the hop must be above zero"):
        bands.band_mass(0 * EV, NM)
    with pytest.raises(ChemError, match="the spacing must be above zero"):
        bands.band_energy(1 / NM, -NM, -6 * EV, EV)
    with pytest.raises(ChemError, match="at least one cell"):
        bands.bloch([], 1 / NM, NM)


def test_a_temperature_below_zero_gives_no_thermal_voltage_and_no_carriers() -> None:
    bands = use("bands")
    with pytest.raises(ChemError, match="the temperature must be above zero: it is -300 K"):
        bands.thermal_voltage(-ROOM)
    with pytest.raises(ChemError, match="the temperature must be above zero"):
        bands.silicon_gap(0 * ROOM)
    with pytest.raises(ChemError, match="donors and the acceptors cannot be fewer than none"):
        bands.doped_electrons(-quantity("1e16 cm^-3"), quantity("0 cm^-3"), quantity("1e10 cm^-3"))
    with pytest.raises(ChemError, match="the current must be above zero"):
        bands.forward_voltage(0 * quantity("1 mA"), quantity("1 pA"), ROOM)


def test_a_band_bottom_at_exactly_zero_wave_number_is_within_its_law() -> None:
    """The law used to say False at k = 0, where both sides are 0 and `<` is never true."""
    bands = use("bands")
    on_site, hop, spacing = quantity("-6 eV"), EV, quantity("0.3 nm")
    bottom = on_site - 2 * hop
    assert bands.effective_mass(bottom, 0 / spacing, spacing, on_site, hop)


def test_ranges_are_false_and_do_not_raise_for_sizes_that_make_no_sense() -> None:
    bands = use("bands")
    near, far = quantity("1.5 eV"), quantity("0.5 eV")
    assert not bands.counting.applies(-1, near, far, True)
    assert not bands.counting.applies(5, near, far, True)
    assert not bands.counting.applies(1, -near, far, True)
    assert bands.counting.applies(4, near, far, False)
    assert not bands.band_states.applies(use("particles").electron.mass, -ROOM)
    assert not bands.shockley.applies(
        0, quantity("1 pA"), quantity("0.1 V"), -ROOM, quantity("0.7 V")
    )


def test_a_chain_needs_positive_masses_springs_and_spacings() -> None:
    waves = use("waves_of_atoms")
    gram, spring, metre = quantity("1 g"), quantity("10 N/m"), quantity("1 m")
    with pytest.raises(ChemError, match="the stiffness must be above zero: it is 0"):
        waves.chain_frequency(gram, 0 * spring, metre, 1 / metre)
    with pytest.raises(ChemError, match="the mass must be above zero"):
        waves.chain_speed_of_sound(-gram, spring, metre)
    with pytest.raises(ChemError, match="the heavy must be above zero"):
        waves.diatomic_frequency(gram, 0 * gram, spring, 2 * metre, 1 / metre, True)
    with pytest.raises(ChemError, match="the temperature must be above zero"):
        waves.debye_heat_capacity(0 * ROOM, quantity("300 K"))


def test_the_dynamical_matrix_refuses_a_chain_with_nothing_to_hold_it() -> None:
    waves = use("waves_of_atoms")
    gram, spring, metre = quantity("1 g"), quantity("10 N/m"), quantity("1 m")
    with pytest.raises(ChemError, match="at least one other"):
        waves.onsite_constant(())
    with pytest.raises(ChemError, match="the coupling must be a quantity in N/m"):
        waves.onsite_constant((exact(1),))
    assert waves.onsite_constant((-spring, -2 * spring, spring)) == 2 * spring
    with pytest.raises(ChemError, match="the far must be above zero"):
        waves.two_atom_dynamical_matrix(gram, gram, spring, 0 * spring, metre, 1 / metre)
    with pytest.raises(ChemError, match="the second must be above zero"):
        waves.two_atom_frequency(gram, -gram, spring, spring, metre, 1 / metre, True)
    # Equal atoms and springs at the edge of the zone: the branches meet, and the root of a gap
    # of zero cannot be told from that of a number below it.
    with pytest.raises(ChemError, match="could be below zero"):
        waves.two_atom_frequency(gram, gram, spring, spring, metre, pi / metre, True)
    sum_rule = waves.acoustic_sum_rule
    assert sum_rule(2 * spring, -spring, -spring)
    assert not sum_rule(spring, -spring, -spring)
    assert not sum_rule.applies(2 * spring, -spring, 0 * spring)


def test_the_speed_of_sound_law_was_not_asked_about_a_wave_of_no_length() -> None:
    """A wavenumber of zero divided by zero, where the range now says no."""
    waves = use("waves_of_atoms")
    metre = quantity("1 m")
    assert not waves.sound_speed.applies(
        quantity("1 s^-1"), 0 / metre, metre / quantity("1 s"), metre
    )
    assert not waves.sound_speed.applies(
        quantity("1 s^-1"), 1 / metre / 100, -metre / quantity("1 s"), metre
    )


def test_the_range_of_the_crystal_does_not_raise_at_its_edge() -> None:
    """At exactly half the Debye temperature the two bounds overlapped, and the range raised."""
    waves = use("waves_of_atoms")
    mass, spring, spacing = (
        quantity("63.5 g/mol") / use("constants").avogadro,
        quantity("14 N/m"),
        quantity("255 pm"),
    )
    debye = waves.debye_temperature(
        waves.chain_speed_of_sound(mass, spring, spacing), 1 / spacing**3
    )
    assert isinstance(waves.crystal_heat_capacity.applies(mass, spring, spacing, debye / 2), bool)


def test_a_bond_with_a_faint_lopsided_part_is_outside_the_range_of_its_steps() -> None:
    """With a shift of 1e-7 the steps are off by 7%, so the range stops at 1e-4 of the spring."""
    waves = use("waves_of_atoms")
    gram, spring = quantity("1 g"), quantity("10 N/m")
    assert not waves.lopsided_stretch.applies(
        gram, spring, quantity("1e-3 N/m^2"), quantity("1e-3 m")
    )
    assert not waves.lopsided_stretch.applies(gram, spring, quantity("0 N/m^2"), quantity("0.1 m"))
    assert waves.lopsided_stretch.applies(gram, spring, quantity("1e-2 N/m^2"), quantity("1 m"))


def test_a_plasma_needs_a_density_and_a_temperature_above_zero() -> None:
    plasma = use("plasma")
    with pytest.raises(ChemError, match="the density must be above zero: it is 0"):
        plasma.plasma_frequency(0 * quantity("1 m^-3"))
    with pytest.raises(ChemError, match="the temperature must be above zero"):
        plasma.debye_length(quantity("1e19 m^-3"), -quantity("1 eV") / use("constants").boltzmann)
    with pytest.raises(ChemError, match="the mass_density must be above zero"):
        plasma.alfven_speed(quantity("1 T"), 0 * quantity("1 kg m^-3"))
    assert not plasma.plasma_period.applies(-quantity("1e12 m^-3"))


def test_a_sheath_needs_ions_that_are_fast_enough_and_a_gap_that_is_real() -> None:
    sheaths, constants = use("plasma_sheaths"), use("constants")
    argon = use("isotopes").isotope(Ar, 40).mass
    hot = 3 * quantity("1 V") * constants.elementary_charge / constants.boltzmann
    speed = sheaths.sound_speed(hot, argon)
    assert abs(speed - quantity("2.7 km/s")) < quantity("50 m/s")
    assert sheaths.sheath_forms(False, speed / 2, hot, argon)
    assert sheaths.sheath_forms(True, 2 * speed, hot, argon)
    assert not sheaths.sheath_forms.applies(True, 0 * speed, hot, argon)
    gap, volt = quantity("1 mm"), quantity("1 V")
    assert abs(sheaths.space_charge_current(gap, volt) - quantity("2.334 A/m^2")) < quantity(
        "0.001 A/m^2"
    )
    with pytest.raises(ChemError, match="the gap must be above zero"):
        sheaths.space_charge_current(0 * gap, volt)
    with pytest.raises(ChemError, match="the voltage must be a quantity in V"):
        sheaths.space_charge_current(gap, quantity("1 m"))
    with pytest.raises(ChemError, match="the temperature must be above zero"):
        sheaths.floating_potential(0 * hot, argon)


def test_a_field_pointing_the_other_way_has_the_same_alfven_speed() -> None:
    plasma = use("plasma")
    field, density = quantity("13 T"), quantity("6370 kg m^-3")
    assert agrees(plasma.alfven_speed(-field, density), plasma.alfven_speed(field, density))


def test_a_fully_ionized_gas_keeps_its_digits() -> None:
    """The old form subtracted a number near 1e30 from one almost as big."""
    plasma = use("plasma")
    share = plasma.saha_share(quantity("1e20 m^-3"), quantity("1e6 K"))
    assert 1 - share < exact("1e-9")


def test_a_hard_ball_of_a_high_orbital_is_outside_the_range_of_its_steps() -> None:
    scattering, k = use("scattering"), quantity("1 nm^-1")
    assert scattering.hard_ball_tan_shift.applies(6, k, 2 * NM)
    assert not scattering.hard_ball_tan_shift.applies(7, k, 3 * NM)
    assert not scattering.hard_ball_tan_shift.applies(-1, k, NM)
    with pytest.raises(ChemError, match="does not cover this case"):
        scattering.hard_ball_tan_shift(7, k, 3 * NM)


def test_a_faint_well_is_outside_the_range_of_its_steps() -> None:
    """With k = 0.01 / nm and k0 = 0.001 / nm the steps were off by 4%."""
    scattering = use("scattering")
    assert not scattering.square_well_tan_shift.applies(
        quantity("0.01 nm^-1"), quantity("0.001 nm^-1"), NM
    )
    assert scattering.square_well_tan_shift.applies(
        quantity("0.01 nm^-1"), quantity("0.1 nm^-1"), NM
    )


def test_the_sum_over_angles_needs_enough_slices_for_its_waves() -> None:
    scattering = use("scattering")
    shifts = [exact("1/2")] * 5
    with pytest.raises(ChemError, match="5 partial waves need at least 75 slices"):
        scattering.area_by_angle(shifts, quantity("1 nm^-1"), 60)
    with pytest.raises(ChemError, match="even number of slices"):
        scattering.area_by_angle(shifts, quantity("1 nm^-1"), 0)


def test_scattering_refuses_an_angle_or_energy_that_makes_no_sense() -> None:
    scattering = use("scattering")
    energy, coupling = quantity("2.5 MeV"), quantity("1 MeV fm")
    with pytest.raises(ChemError, match="the angle must be above 0 and at most pi"):
        scattering.rutherford_area(coupling, energy, 0 * pi)
    with pytest.raises(ChemError, match="the energy must be above zero"):
        scattering.rutherford_area(coupling, -energy, pi / 2)
    with pytest.raises(ChemError, match="the k must be above zero"):
        scattering.area_of_partial_waves([exact(1)], 0 * quantity("1 nm^-1"))


def test_a_deuteron_needs_a_scattering_length_above_twice_the_range() -> None:
    scattering = use("scattering")
    mass = use("particles").proton.mass / 2
    with pytest.raises(ChemError, match="more than twice the effective range"):
        scattering.deuteron_binding(quantity("3 fm"), quantity("2 fm"), mass)


def test_dipolar_gas_stability_turns_on_eps_dd_and_the_roton_on_the_coupling() -> None:
    """Dysprosium-like moments of 10 Bohr magnetons on 164 daltons give a_dd near 130 a0, so a
    gas with a = 100 a0 falls apart and one with 200 a0 holds; a ripple at k = 7/5 in a slab is
    stable at coupling 2 and grows at 5; a moment in the wrong unit is refused."""
    cold = use("cold_atoms")
    constants = use("constants")
    a0 = constants.bohr_radius_codata
    electron = use("particles").electron.mass
    magneton = constants.elementary_charge * constants.reduced_planck / (2 * electron)
    dy = cold.dipolar_length(10 * magneton, quantity("164 Da"))
    assert 125 * a0 < dy < 135 * a0
    assert cold.a_dipolar_gas_holds_together(False, dy, 100 * a0)
    assert cold.a_dipolar_gas_holds_together(True, dy, 200 * a0)
    assert not cold.a_dipolar_gas_holds_together(True, dy, 100 * a0)
    roton = cold.the_roton_softens
    assert roton(False, exact(2), exact("7/5"))
    assert roton(True, exact(5), exact("7/5"))
    assert not roton.applies(True, exact(0), exact("7/5"))
    with pytest.raises(ChemError, match="moment must be a quantity in J/T"):
        cold.dipolar_length(exact(1), quantity("164 Da"))


def test_a_gas_of_bosons_needs_a_real_atom_and_a_spectrum_that_is_not_empty() -> None:
    cold = use("cold_atoms")
    with pytest.raises(ChemError, match="whole number of protons, 1 or more"):
        cold.atom_is_boson(0, 1)
    with pytest.raises(ChemError, match="at least one excitation"):
        cold.landau_speed([])
    with pytest.raises(ChemError, match="at least one excitation"):
        cold.landau_criterion(quantity("1 m/s"), [], False)
    with pytest.raises(ChemError, match="the speed is not below zero"):
        cold.landau_criterion(-quantity("1 m/s"), [(quantity("1 kg m/s"), quantity("1 J"))], False)
    with pytest.raises(ChemError, match="the gap must be above zero"):
        cold.roton_spectrum(
            0 * quantity("1 J"),
            quantity("1.9e10 m^-1"),
            exact("0.16"),
            quantity("1 kg"),
            quantity("240 m/s"),
        )


def test_a_condensate_needs_a_critical_temperature_and_a_temperature_that_is_not_below_zero() -> (
    None
):
    cold = use("cold_atoms")
    with pytest.raises(ChemError, match="the temperature cannot be below zero"):
        cold.condensed_share(-quantity("1 nK"), quantity("1 uK"))
    with pytest.raises(ChemError, match="the critical must be above zero"):
        cold.condensed_share(quantity("1 nK"), 0 * quantity("1 uK"))
    assert not cold.trap_condensate_fraction.applies(0, 30_000, -quantity("1 nK"), quantity("1 uK"))


def test_a_trap_with_too_many_atoms_to_count_is_outside_the_range() -> None:
    cold, frequency = use("cold_atoms"), 2 * pi * quantity("60 Hz")
    assert cold.critical_temperature.applies(100_000_000, frequency)
    assert not cold.critical_temperature.applies(100_000_001, frequency)
    assert not cold.critical_temperature.applies(30_000, -frequency)


def test_a_charge_moving_backwards_fast_is_not_slow() -> None:
    """The range read `speed * 40 < c`, which a speed of -2 c passed."""
    radiating = use("radiating_charges")
    charge, push, c = (
        use("constants").elementary_charge,
        quantity("1e20 m/s^2"),
        use("constants").speed_of_light,
    )
    assert not radiating.larmor_power.applies(charge, push, -2 * c)
    assert radiating.larmor_power.applies(charge, push, -c / 50)


def test_a_velocity_needs_three_components_and_a_ring_needs_a_moving_particle() -> None:
    radiating, constants = use("radiating_charges"), use("constants")
    charge, rest = constants.elementary_charge, use("particles").electron.mass
    with pytest.raises(ChemError, match="the velocity needs three components"):
        radiating.lienard_power(
            charge, (quantity("1 m/s"), quantity("0 m/s")), (quantity("0 m/s^2"),) * 3
        )
    with pytest.raises(ChemError, match="must be above m c"):
        radiating.energy_lost_per_turn(
            charge, rest * constants.speed_of_light**2, rest, quantity("1 m")
        )
    with pytest.raises(ChemError, match="the energy must be above zero"):
        radiating.energy_lost_per_turn(charge, -quantity("1 GeV"), rest, quantity("1 m"))
    with pytest.raises(ChemError, match="the field must be above zero"):
        radiating.thomson_area_from_radiation(0 * quantity("1 V/m"), quantity("500 nm"))


def test_synchrotron_power_and_cooling_refuse_a_slow_or_fieldless_electron() -> None:
    radiating = use("radiating_charges")
    field = quantity("1 uT")
    with pytest.raises(ChemError, match="the Lorentz factor must be at least one: it is 1/2"):
        radiating.synchrotron_mean_power(exact("1/2"), field)
    with pytest.raises(ChemError, match="must be a number, not True"):
        radiating.synchrotron_cooling_time(True, field)
    with pytest.raises(ChemError, match="the field must be above zero"):
        radiating.synchrotron_mean_power(2, 0 * field)
    with pytest.raises(ChemError, match="the field_across must be a quantity in T"):
        radiating.synchrotron_cooling_time(100, quantity("1 m"))
    assert not radiating.synchrotron_spectral_index.applies(1, True)
    assert not radiating.synchrotron_power.applies(quantity("1 W"), True, field)
    assert not radiating.synchrotron_cooling.applies(quantity("1 s"), True, field)


def test_a_brighter_radio_source_loses_more_to_scattering_and_refuses_a_silent_one() -> None:
    radiating = use("radiating_charges")
    turnover = quantity("2 GHz")
    dim, bright = (
        radiating.compton_to_synchrotron(turnover, quantity(f"{t} K")) for t in (1e10, 1e11)
    )
    assert dim < bright < 1
    assert radiating.brightness_temperature_limit(bright, turnover, quantity("1e11 K"))
    temperature = radiating.brightness_temperature(quantity("1e-12 W m^-2 Hz^-1"), turnover)
    assert agrees(
        radiating.brightness_temperature(quantity("4e-12 W m^-2 Hz^-1"), turnover), 4 * temperature
    )
    with pytest.raises(ChemError, match="the frequency must be above zero"):
        radiating.compton_to_synchrotron(0 * turnover, quantity("1e11 K"))
    with pytest.raises(ChemError, match="temperature must be a quantity in K"):
        radiating.compton_to_synchrotron(turnover, exact(10**11))


def test_an_antenna_cut_into_pieces_longer_than_a_fifth_of_a_wavelength_is_refused() -> None:
    radiating = use("radiating_charges")
    with pytest.raises(ChemError, match="each piece must be at most a fifth of a wavelength"):
        radiating.radiation_resistance(quantity("10 m"), quantity("1 m"), lambda u: 1)
    with pytest.raises(ChemError, match="the length must be above zero"):
        radiating.radiation_resistance(0 * quantity("1 m"), quantity("1 m"), lambda u: 1)


def test_the_classical_fall_range_does_not_raise_at_its_edge_and_refuses_a_negative_radius() -> (
    None
):
    radiating = use("radiating_charges")
    assert not radiating.fall_time.applies(100 * radiating.classical_electron_radius)
    assert not radiating.fall_time.applies(-radiating.classical_electron_radius)


def _silicon() -> tuple[Any, Any, Any, Any]:
    """The intrinsic density and the states of silicon at room temperature, as `bands` has them."""
    bands, mass = use("bands"), use("particles").electron.mass
    heavy = bands.valley_mass(6, exact("0.98"), exact("0.19")) * mass
    nc, nv = bands.band_states(heavy, ROOM), bands.band_states(exact("0.81") * mass, ROOM)
    gap = bands.silicon_gap(ROOM)
    return bands.intrinsic_density(ROOM, gap, nc, nv), nc, nv, gap


def test_a_junction_doped_the_same_inexact_amount_on_both_sides_has_a_range() -> None:
    """Both dopings 1.0(1)e17: their bounds overlap, and the range used to raise on `min`."""
    bands = use("bands")
    ni, nc, nv, gap = _silicon()
    doping = measured(
        "1.0(1)e17 cm^-3",
        source("test-matter-a-doped-wafer-for-this-test", "A doped wafer, for this test"),
    )
    assert bands.junction_voltage.applies(quantity("0.8 V"), ROOM, doping, doping, ni, nc, nv)
    assert bands.junction_step.applies(ROOM, doping, doping, nc, nv, gap)
    assert not bands.junction_step.applies(ROOM, ni, ni, nc, nv, gap)


def test_the_junction_law_holds_across_its_range_against_the_step_found_from_the_bands() -> None:
    """Germanium at 1500 n_i and at the edge of the range: the carriers that heat makes change
    the step by parts in a million, and the law has to carry that, not only its rounding."""
    bands = use("bands")
    nc = nv = quantity("1e25 m^-3")
    gap = quantity("0.66 eV")
    ni = bands.intrinsic_density(ROOM, gap, nc, nv)
    for times in (501, 1500, 10000):
        side = ni * times
        step = bands.junction_step.raw(ROOM, side, side, nc, nv, gap)
        assert bands.junction_voltage.applies(step, ROOM, side, side, ni, nc, nv)
        assert bands.junction_voltage(step, ROOM, side, side, ni, nc, nv)


def test_the_junction_law_still_refuses_a_step_that_is_off_by_more_than_the_carriers_of_heat() -> (
    None
):
    bands = use("bands")
    nc = nv = quantity("1e25 m^-3")
    ni = bands.intrinsic_density(ROOM, quantity("0.66 eV"), nc, nv)
    side = ni * 1500
    formula = bands.built_in_voltage(ROOM, side, side, ni)
    assert bands.junction_voltage(formula, ROOM, side, side, ni, nc, nv)
    assert not bands.junction_voltage(formula + quantity("1 uV"), ROOM, side, side, ni, nc, nv)


def test_a_band_that_is_crowded_makes_the_junction_and_mass_action_ranges_false() -> None:
    """Each carrier is held against the states of its own band, and not only of the valence band."""
    bands = use("bands")
    ni, _, _, _ = _silicon()
    side, plenty, few = quantity("1e20 m^-3"), quantity("1e25 m^-3"), quantity("1e21 m^-3")
    volts = quantity("0.8 V")
    assert bands.junction_voltage.applies(volts, ROOM, side, side * 2, ni, plenty, plenty)
    assert not bands.junction_voltage.applies(volts, ROOM, side, side * 2, ni, few, plenty)
    assert not bands.junction_voltage.applies(volts, ROOM, side, side * 2, ni, plenty, few)
    assert bands.mass_action.applies(side, ni**2 / side, ni, plenty, plenty)
    assert not bands.mass_action.applies(side, ni**2 / side, ni, few, plenty)
    assert not bands.mass_action.applies(ni**2 / side, side, ni, plenty, few)


def _simpson_of_the_debye_integrand(top: float, steps: int = 20000) -> float:
    def f(t: float) -> float:
        return 0.0 if t == 0 else t**4 * math.exp(t) / math.expm1(t) ** 2

    h = top / steps
    odd = sum(f(i * h) for i in range(1, steps, 2))
    even = sum(f(i * h) for i in range(2, steps, 2))
    return h / 3 * (f(0) + f(top) + 4 * odd + 2 * even)


@pytest.mark.parametrize("ratio", [1, 5, 0.2287])
def test_the_debye_heat_capacity_bound_covers_the_steps_of_its_sum(ratio: float) -> None:
    """The sum was off by 4e-7 at x = 1 while its bound said 1e-47."""
    waves = use("waves_of_atoms")
    gas = use("constants").gas_constant
    kelvin = quantity("1 K")
    cap = waves.debye_heat_capacity(kelvin, kelvin * exact(str(ratio)))
    integral = cap / (9 * gas) * exact(str(ratio)) ** 3
    reference = _simpson_of_the_debye_integrand(ratio)
    assert abs(float(integral.value) - reference) <= float(integral.error)
    assert integral.error > exact("1e-12")


def test_half_ionized_temperature_refuses_an_end_of_its_bracket_and_bounds_its_answer() -> None:
    plasma = use("plasma")
    with pytest.raises(ChemError, match="high end of the search"):
        plasma.half_ionized_temperature(lambda t: quantity("1e40 m^-3"))
    with pytest.raises(ChemError, match="low end of the search"):
        plasma.half_ionized_temperature(lambda t: quantity("1e-20 m^-3"))
    found = plasma.half_ionized_temperature(plasma.early_hydrogen_density)
    assert exact("0.001") < found.error < exact("0.01")


def test_wrong_kinds_of_input_are_refused_with_a_message_that_says_what_to_change() -> None:
    plasma, bands, waves = use("plasma"), use("bands"), use("waves_of_atoms")
    with pytest.raises(ChemError, match="the density must be a quantity in m"):
        plasma.debye_length("a", ROOM)
    with pytest.raises(ChemError, match="the before must be a pair of the field and the density"):
        plasma.frozen_in_field(1, 2, 100)
    with pytest.raises(ChemError, match="the hop_inside must be a quantity in J"):
        bands.chain_conducts(1, 1, 2)
    metre = quantity("1 m")
    with pytest.raises(ChemError, match="the donors must be a quantity in m"):
        bands.doped_electrons(metre, 0 * metre, quantity("1e10 cm^-3"))
    with pytest.raises(ChemError, match="the hop must be a quantity in J"):
        bands.band_mass(metre, quantity("1 kg"))
    with pytest.raises(ChemError, match="the field must be a quantity in T"):
        plasma.magnetic_pressure(metre)
    with pytest.raises(ChemError, match="the field must be a quantity in T"):
        plasma.alfven_speed(metre, quantity("1 kg m^-3"))
    with pytest.raises(ChemError, match="the temperature must be a quantity in J"):
        plasma.ignition_product(metre, quantity("1 m^3/s"))
    with pytest.raises(ChemError, match="the mass must be a quantity in kg"):
        waves.chain_speed_of_sound(metre, quantity("10 N/m"), metre)


def test_hops_that_differ_by_a_hair_are_outside_the_counting_rule_and_refused_by_the_ring() -> None:
    """At 1e-10 apart the ring cannot tell a gap from none, and said that 2 electrons conduct."""
    bands = use("bands")
    hop = quantity("1.5 eV")
    near = hop * (1 + exact("1e-10"))
    assert not bands.counting.applies(2, hop, near, False)
    with pytest.raises(ChemError, match="differ by less than 2% but are not equal"):
        bands.chain_conducts(2, hop, near)
    assert bands.counting.applies(2, hop, hop * exact("1.1"), False)
    assert bands.counting.applies(1, hop, near, True)


def test_a_ring_of_many_atoms_is_outside_the_range_of_the_raw_sum_for_its_time() -> None:
    """32 atoms took 17 s to follow."""
    waves = use("waves_of_atoms")
    args = (quantity("1 g"), quantity("10 N/m"), quantity("1 m"))
    assert waves.standing_wave_frequency.applies(*args, 16, 1)
    assert not waves.standing_wave_frequency.applies(*args, 32, 1)


def test_a_plasma_range_decides_when_a_bound_straddles_its_limit() -> None:
    """A measured 100(5) keV raised an error that the bounds overlap, and gave no answer."""
    plasma = use("plasma")
    made_up = source("test-matter-plasma", "Made up for this test")
    density, time = quantity("1e20 m^-3"), quantity("10 s")
    rate = quantity("8.5e-22 m^3/s")
    hot, hotter = measured("99(5) keV", made_up), measured("101(5) keV", made_up)
    assert plasma.lawson_criterion.applies(True, density, hot, time, rate)
    assert not plasma.lawson_criterion.applies(True, density, hotter, time, rate)
    case = (quantity("1 T"), quantity("1 kg m^-3"))
    assert plasma.frozen_in_field.applies(case, case, measured("100(5)", made_up))
    assert not plasma.frozen_in_field.applies(case, case, measured("99(5)", made_up))
    warm, share = quantity("10000 K"), measured("0.9(1)", made_up)
    assert plasma.saha_equation.applies(share, quantity("1e18 m^-3"), warm)


def test_retarded_point_charge_fields_include_the_transverse_acceleration() -> None:
    radiation = use("radiating_charges")
    constants = use("constants")
    origin = quantity("0 m")
    displacement = (quantity("2 m"), origin, origin)
    velocity = (quantity("0 m/s"),) * 3
    acceleration = (quantity("0 m/s^2"), quantity("1e12 m/s^2"), quantity("0 m/s^2"))
    charge = quantity("1 nC")
    voltage, magnetic_potential = radiation.retarded_potentials(charge, displacement, velocity)
    electric, magnetic = radiation.retarded_fields(charge, displacement, velocity, acceleration)
    assert agrees(voltage, constants.coulomb * charge / displacement[0])
    assert all(agrees(component, quantity("0 V s/m")) for component in magnetic_potential)
    assert agrees(electric[0], voltage / displacement[0])
    assert agrees(electric[1], -voltage * acceleration[1] / constants.speed_of_light**2)
    assert agrees(magnetic[2], electric[1] / constants.speed_of_light)
    assert radiation.larmor_at_rest.standing == "derived"
    with pytest.raises(ChemError, match="speed below the speed of light"):
        radiation.retarded_fields(
            charge, displacement, (constants.speed_of_light, *velocity[1:]), acceleration
        )


def test_cherenkov_cone_disappears_at_the_phase_speed() -> None:
    radiation = use("radiating_charges")
    index = exact("4/3")
    assert radiation.cherenkov_angle(exact("5/6"), index, exact("9/10"))
    assert not radiation.cherenkov_angle.applies(1, index, exact("3/4"))
    assert not radiation.cherenkov_angle.applies(1, index, exact("2/3"))
    assert radiation.cherenkov_threshold(index) == exact("3/4")


def test_wave_pressure_is_the_negative_normal_maxwell_stress() -> None:
    fields = use("electromagnetism")
    wave = fields.plane_wave(quantity("100 V/m"), quantity("500 nm"))
    zero_e, zero_b = 0 * wave.electric, 0 * wave.magnetic
    tensor = fields.maxwell_stress((wave.electric, zero_e, zero_e), (zero_b, wave.magnetic, zero_b))
    pressure = fields.light_pressure(fields.intensity(wave))
    assert agrees(pressure, -tensor[2][2] / 2)
    assert fields.radiation_pressure.standing == "derived"
    assert fields.radiation_pressure(pressure, fields.intensity(wave))
    assert not fields.radiation_pressure.applies(pressure, -fields.intensity(wave))


def test_electric_multipoles_fall_with_successive_powers_of_distance() -> None:
    statics = use("electrostatics")
    origin = quantity("0 m")
    charges = [
        (quantity("1 nC"), (quantity("1 cm"), origin, origin)),
        (quantity("-1 nC"), (-quantity("1 cm"), origin, origin)),
    ]
    at = (quantity("1 m"), origin, origin)
    monopole, dipole, quadrupole = statics.multipole_fields(charges, at)
    assert all(agrees(x, quantity("0 V/m")) for x in (*monopole, *quadrupole))
    assert dipole[0] > quantity("0 V/m")
    _, farther, _ = statics.multipole_fields(charges, tuple(2 * x for x in at))
    assert agrees(dipole[0], 8 * farther[0])
    with pytest.raises(ChemError, match="outside the source"):
        statics.multipole_fields(charges, charges[0][1])


def test_breit_wigner_keeps_the_wavenumber_factor_and_refuses_nearby_channels() -> None:
    scattering = use("scattering")
    center, width, clearance = 100 * EV, 2 * EV, 4 * EV
    peak_scale = 4 * pi * NM**2
    assert agrees(
        scattering.breit_wigner_cross_section(center, center, width, clearance, peak_scale),
        peak_scale,
    )
    assert agrees(
        scattering.breit_wigner_cross_section(
            center + width / 2, center, width, clearance, peak_scale / 2
        ),
        peak_scale / 4,
    )
    with pytest.raises(ChemError, match="isolated pole"):
        scattering.breit_wigner_cross_section(center, center, width, clearance / 2, peak_scale)
    with pytest.raises(ChemError, match="isolated pole"):
        scattering.breit_wigner_cross_section(
            center + 2 * width, center, width, clearance, peak_scale
        )


def test_breit_wigner_fraction_rejects_boolean_or_mixed_units() -> None:
    fraction = use("scattering").breit_wigner_fraction
    with pytest.raises(ChemError, match="`energy` must be a number, not True"):
        fraction(True, 1, 2, 4)
    with pytest.raises(ChemError, match="exact numbers or quantities with matching units"):
        fraction(100 * EV, 100 * EV, 2 * NM, 4 * EV)


def test_square_well_phase_retains_bound_state_turns_and_half_bound_thresholds() -> None:
    scattering = use("scattering")
    k = exact("1/100000")
    for depth, threshold in (
        ("1/4", "0"),
        ("1/2", "1/2"),
        ("3/4", "1"),
        ("3/2", "3/2"),
        ("7/4", "2"),
    ):
        d, expected = exact(depth), exact(threshold)
        assert scattering.square_well_threshold_phase(d) == expected
        assert scattering.levinson_square_well(d)
        assert abs(scattering.square_well_phase(k, d) / pi - expected) < exact("1/1000")
    with pytest.raises(ChemError, match="well depth"):
        scattering.levinson_square_well(-1)


def test_continuous_square_well_phase_agrees_with_radial_matching() -> None:
    scattering = use("scattering")
    wave_number = quantity("1 nm^-1")
    tangent = scattering.square_well_tan_shift(wave_number, wave_number, NM)
    assert agrees(tan(scattering.square_well_phase(1 / pi, 1 / pi)), tangent)
    assert abs(scattering.square_well_phase(100, 1)) < exact("1/50")
