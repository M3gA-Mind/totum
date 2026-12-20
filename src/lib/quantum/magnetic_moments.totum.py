"""Spins are magnets: how they turn, split energy levels, and answer to radio waves.

A particle with spin S has a magnetic moment g (charge / 2 mass) S. For an orbit, g is 1. For
the electron it is 2 by the Dirac equation, and a little more because of virtual photons, which
`quantum_electrodynamics` works out. The unit for electrons is the Bohr magneton, and for nuclei
the nuclear magneton, about 1836 times smaller.
"""

_calculus = use("calculus")
_constants = use("constants")

# The elementary charge e, hbar, and Planck's constant h.
_e, _hbar, _planck = (
    _constants.elementary_charge,
    _constants.reduced_planck,
    _constants.planck,
)
_dirac = use("dirac")
_matrices = use("matrices")
_particles = use("particles")
_statistical = use("statistical_mechanics")

# The g factors below are CODATA's recommended values of 2022.
_CODATA = use("sources").codata_2022
_half = exact("1/2")

# The g factors of the electron, the proton, and the neutron: the moment over
# spin times the magneton. The neutron's is negative: its moment points against
# its spin.
electron_g = measured("2.00231930436092(36)", _CODATA)
proton_g = measured("5.5856946893(16)", _CODATA)
neutron_g = measured("-3.82608552(90)", _CODATA)

# Moments of light nuclei, in nuclear magnetons.
deuteron_moment = measured("0.8574382335(22)", _CODATA)
triton_moment = measured("2.9789624650(59)", _CODATA)
helion_moment = measured("-2.1276253498(17)", _CODATA)


def magneton(mass_):
    """The natural size of the magnetic moment of a particle with one elementary charge."""
    return _e * _hbar / (2 * mass_)


# The magnetons of the electron and of the proton.
bohr_magneton = magneton(_particles.electron.mass)
nuclear_magneton = magneton(_particles.proton.mass)


def level_energy(g, unit, m, field):
    """The energy of a spin whose part along a magnetic field is m. Minus for a positive g.

    The electron is negative, so give its g with a minus sign, as CODATA does.
    """
    return -g * unit * m * field


def resonance(g, unit, field):
    """The frequency that flips a spin: it matches the gap between neighbouring levels.

    It is also how often the spin circles the field, like a tilted top (Larmor).
    """
    return abs(g) * unit * field / _planck


def _a_gap_between_levels(gap, g, unit, field):
    """The unit and the field are not below zero."""
    return unit >= 0 * unit and field >= 0 * field


@law(
    when=_a_gap_between_levels,
    source=(
        "David Tong, Topics in Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/topics-in-quantum-mechanics/, §4.2, The Zeeman "
        "Effect"
    ),
)
def levels_split_evenly(gap, g, unit, field):
    """A magnetic field splits the levels of a spin into equal steps (Zeeman)."""
    return agrees(gap, abs(g) * unit * field)


def flip_chance(drive, offset, time):
    """The chance that a steady radio wave has flipped a spin after a time (Rabi).

    `drive` is how fast the wave turns the spin, and `offset` is how far the wave is from
    resonance. Both are angles per time.
    """
    # The spin turns at the drive and the offset together, as the two sides of a
    # right triangle.
    whole = sqrt(drive**2 + offset**2)
    return (drive / whole) ** 2 * sin(whole * time / 2) ** 2


def push(moment, field_slope):
    """The force on a magnet where the field grows stronger along one direction."""
    return moment * field_slope


def imbalance(g, unit, field, temperature):
    """The share of spin-1/2 particles by which the lower level outnumbers the higher."""
    # The higher level holds fewer, by the Boltzmann factor of the gap.
    gap = abs(g) * unit * field
    ratio = _statistical.boltzmann_ratio(gap, temperature)
    return (1 - ratio) / (1 + ratio)


def turning_round(charge_, mass_, field):
    """How fast a slow charge circles in a magnetic field, as an angle per time."""
    return abs(charge_) * field / mass_


# One tesla, a strong magnetic field.
_tesla = quantity("1 T")


@theorem
def both_magnetons_match_their_published_values():
    """The Bohr and nuclear magnetons, e hbar / 2m, agree with the values CODATA
    quotes."""
    return agrees(bohr_magneton, measured("9.2740100657(29)e-24 J/T", _CODATA)) and agrees(
        nuclear_magneton, measured("5.0507837393(16)e-27 J/T", _CODATA)
    )


@theorem
def hospital_scanners_listen_near_64_megahertz():
    """Hydrogen nuclei flip at 42.577 MHz for each tesla, and scanners often use 1.5 T."""
    each = resonance(proton_g, nuclear_magneton, _tesla)
    return agrees(each, _constants.proton_resonance_per_tesla_codata * _tesla) and abs(
        each * exact("1.5") - quantity("63.87 MHz")
    ) < quantity("0.01 MHz")


@theorem
def electrons_answer_658_times_faster_than_protons():
    """A spin of an electron turns about 658 times faster in a field than one of
    a proton.

    That is why electron resonance uses microwaves, and nuclear resonance radio
    waves.
    """
    ratio = resonance(electron_g, bohr_magneton, _tesla) / resonance(
        proton_g, nuclear_magneton, _tesla
    )
    return abs(ratio - exact("658.21")) < exact("0.01")


@theorem
def almost_as_many_spins_point_the_wrong_way():
    """At body temperature in 1.5 T the excess is 5 in a million, yet it makes the whole image."""
    # In a field of 1.5 T, at 310 K, about body temperature.
    share = imbalance(proton_g, nuclear_magneton, exact("1.5") * _tesla, quantity("310 K"))
    return exact("4.9e-6") < share < exact("5.0e-6")


@theorem
def the_flip_chance_solves_schrodinger():
    """Two linked states, a and b, obey i da/dt = (offset a + drive b) / 2, and likewise for b.

    Check the solution behind `flip_chance` by taking its slope, with an offset and without.
    """
    c = _calculus

    def holds(drive, offset, at):
        """Whether a and b solve the two equations at time `at`, and b gives
        `flip_chance`."""
        whole = sqrt(drive**2 + offset**2)
        (t,) = c.variables(at)
        turn = whole * t / 2

        # The solution: a starts at 1 and b at 0, and both turn at half the
        # whole rate.
        a = c.cosine(turn) * amplitude(1) - c.sine(turn) * (amplitude(0, 1) * (offset / whole))
        b = c.sine(turn) * (amplitude(0, -1) * (drive / whole))

        # Each slope should equal -i / 2 times the right side; the gaps should
        # all be zero.
        half_i = amplitude(0, -_half)
        ways = (
            (c.derivative(a, 0), (a * offset + b * drive) * half_i),
            (c.derivative(b, 0), (a * drive - b * offset) * half_i),
        )
        small = [(x.value - y.value).probability for x, y in ways]
        flipped = b.value.probability
        return all(agrees(x, 0) for x in small) and agrees(flipped, flip_chance(drive, offset, at))

    return holds(exact(3), exact(4), exact("1/3")) and holds(exact(2), exact(0), exact(1))


@theorem
def a_half_turn_pulse_flips_every_spin():
    """On resonance, a pulse of length pi over the drive is sure to flip it."""
    # A drive of 5 radians per unit time, on resonance and 50 off it.
    drive = exact(5)
    return agrees(flip_chance(drive, exact(0), pi / drive), 1) and flip_chance(
        drive, exact(50), pi / drive
    ) < exact("0.01")


@theorem
def spin_outruns_the_orbit_by_the_anomaly():
    """With g exactly 2, spin and motion would circle a field together.

    The small difference, over a thousandth of the orbit, is how g - 2 is measured.
    """
    orbit = turning_round(_e, _particles.electron.mass, _tesla)

    # The spin circles at g / 2 times the rate of the orbit; the excess is (g -
    # 2) / 2.
    spin = 2 * pi * resonance(electron_g, bohr_magneton, _tesla)
    return agrees(spin / orbit - 1, measured("1.15965218046(18)e-3", _CODATA))


@theorem
def two_is_the_value_for_a_point_particle():
    """The `dirac` program proves it. The proton and neutron are far off, so they have parts."""
    # Two levels of a point particle with g = 2, and how far the proton and
    # neutron are from it.
    energies = [level_energy(-2, bohr_magneton, m, _tesla) for m in (_half, -_half)]
    up, down = (abs(g - sign) for g, sign in ((proton_g, 2), (neutron_g, 0)))

    # Dirac's spin matrix along z, times 2, squares to 1.
    squares = _matrices.same(_dirac.spin_parts[2] @ _dirac.spin_parts[2] * 4, _matrices.identity(4))
    return (
        squares
        and levels_split_evenly(energies[0] - energies[1], 2, bohr_magneton, _tesla)
        and up > 3
        and down > 3
    )


@theorem
def a_deuteron_is_nearly_a_proton_and_a_neutron_side_by_side():
    """The sum is 2.6% too large, because the two circle each other part of the time.

    If the share of time with two units of orbit is D, the moment falls by 3/2 (sum - 1/2) D,
    which gives a share of 4%.
    """
    # A proton and a neutron with their spins in line: their moments add to (g_p
    # + g_n) / 2.
    added = (proton_g + neutron_g) / 2
    share = (added - deuteron_moment) / (exact("3/2") * (added - _half))
    return exact("0.02") < added / deuteron_moment - 1 < exact("0.03") and (
        exact("0.038") < share < exact("0.041")
    )


@theorem
def the_odd_nucleon_carries_the_moment():
    """In tritium the neutrons pair off and leave the proton; in helium-3, the neutron.

    Each is within 12% of the single particle, as the shell model expects.
    """
    tritium, helium = triton_moment / (proton_g / 2), helion_moment / (neutron_g / 2)
    return all(1 < x < exact("1.12") for x in (tritium, helium))


@theorem
def stern_and_gerlach_could_see_the_split():
    """A silver atom in a field that grows by 10 T/cm, over 3.5 cm, ends up 0.1 mm aside.

    It moves at about 550 m/s. The atom has the moment of one electron,
    and half of the atoms go each way.
    """
    # The moment of one electron, in a field that grows by 10 T/cm.
    force = push(electron_g / 2 * bohr_magneton, quantity("1000 T/m"))

    # The mass of one silver atom, and the time it takes to fly through the
    # magnet.
    silver = mass(Ag) * quantity("1 g/mol") / _constants.avogadro
    time = quantity("3.5 cm") / quantity("550 m/s")

    # Pushed steadily, it moves aside by half the push over the mass, times the
    # time squared.
    aside = force / silver * time**2 / 2
    return quantity("0.10 mm") < aside < quantity("0.11 mm")


@theorem
def a_gap_needs_a_unit_and_a_field_not_below_zero():
    """A field below zero, and a unit below zero, are refused, and not found to fail."""
    gap = level_energy(-2, bohr_magneton, _half, _tesla) - level_energy(
        -2, bohr_magneton, -_half, _tesla
    )
    return levels_split_evenly.applies(gap, 2, bohr_magneton, _tesla) and not any(
        levels_split_evenly.applies(gap, 2, unit, field)
        for unit, field in ((bohr_magneton, -_tesla), (-bohr_magneton, _tesla))
    )
