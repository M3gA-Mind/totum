"""Bose-Einstein condensation, laser cooling, and flow without friction.

Identical bosons crowd into the lowest state once they are cold and dense enough. Counting how
many atoms the excited levels of a trap can hold gives the temperature where that happens. The
same idea, with the wrong interactions, gives helium 4 a transition at 3.14 K that is really
at 2.17 K. Light cools atoms down to a floor set by how long an excited state lasts, and recoil
sets another. A fluid whose excitations all cost more than speed times momentum cannot slow
anything down (Landau), and its whirls come in steps of h / m. Atoms that are small magnets
hold together only while that pull is weaker than their contact push, and a slab of them breaks
up at its roton.
"""

from totum.numbers.units import middle

use("sources")

# Planck's constant h, hbar = h / (2 pi), and Boltzmann's constant k, which
# turns a temperature into an energy.
_constants = use("constants")
_h, _hbar, _k = _constants.planck, _constants.reduced_planck, _constants.boltzmann
_identical = use("identical_particles")
_isotopes = use("isotopes")
_lasers = use("lasers")

# Where the measured numbers below come from.


def _need(**values):
    """Refuse a value that is not above zero, saying which it was."""
    for name, x in values.items():
        # Compared with zero of its own kind, so that a number and a quantity
        # are both fine.
        try:
            fine = x > 0 * x
        except TypeError, ChemError:
            raise ChemError(
                f"the {name} must be a number or a quantity above zero: {x!r}"
            ) from None
        if not fine:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def _in(unit, **values):
    """Refuse a value that is not a quantity in `unit`, or in a unit of its kind."""
    want = quantity(f"1 {unit}").dimension
    for name, x in values.items():
        if not (isinstance(x, Quantity) and x.dimension == want):
            raise ChemError(f"the {name} must be a quantity in {unit} or a unit of its kind: {x!r}")


def _like(x, unit):
    """Whether x is a quantity in this unit. It never raises, so that a range can use it."""
    return isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension


def _above_zero(*values):
    """Whether every value is above zero. It never raises, so that a range can use it."""
    return all(x > 0 * x for x in values)


def _root(x, up, down):
    """The power x^(up/down), for a positive x."""
    return exp(log(x) * exact(up) / down)


def _zeta_three():
    """The sum of 1/n^3, from the first 19 terms and the Euler-Maclaurin tail (error below 1e-8)."""
    cut = 20
    head = sum(exact(1) / n**3 for n in range(1, cut))

    # The tail is the rest of the sum, estimated by Euler-Maclaurin; what that
    # misses is allowed for by a bound of 1e-8, as the docstring says.
    tail = exact(1) / (2 * cut**2) + exact(1) / (2 * cut**3) + exact(3) / (12 * cut**4)
    return head + tail + Quantity.bounded(0, (0,) * 7, exact("1e-8"))


def _zeta_three_halves():
    """The sum of 1/n^(3/2), by the same method (error below 1e-8)."""
    cut = 50
    head = sum(1 / (n * sqrt(n)) for n in range(1, cut))
    root = sqrt(exact(cut))

    # The tail, estimated the same way, with the same bound for what it misses.
    tail = 2 / root + 1 / (2 * cut * root) + exact("3/2") / (12 * cut**2 * root)
    return head + tail + Quantity.bounded(0, (0,) * 7, exact("1e-8"))


zeta_three = _zeta_three()
"""The sum of 1/n^3, which counts the states of a three-dimensional trap."""

zeta_three_halves = _zeta_three_halves()
"""The sum of 1/n^(3/2), which counts the states of a box."""


def atom_is_boson(protons, neutrons):
    """Whether an atom is a boson: it has an even number of protons, neutrons, and electrons."""
    if not (
        (isinstance(protons, int) and not isinstance(protons, bool))
        and (isinstance(neutrons, int) and not isinstance(neutrons, bool))
        and protons >= 1
        and neutrons >= 0
    ):
        raise ChemError(
            f"an atom has a whole number of protons, 1 or more, and of neutrons, 0 or more: "
            f"it has {protons} and {neutrons}"
        )

    # An atom has as many electrons as protons, so its count of particles is 2 p
    # + n: a spin of half that is whole, and the atom a boson, when the count is
    # even.
    return not _identical.is_fermion(thing("atom", spin=exact(2 * protons + neutrons) / 2))


def thermal_wavelength(mass_, temperature):
    """The de Broglie wavelength of an atom with the thermal momentum: h / sqrt(2 pi m k T)."""
    _need(mass_=mass_, temperature=temperature)
    return _h / sqrt(2 * pi * mass_ * _k * temperature)


def phase_space_density(density, mass_, temperature):
    """How many atoms there are in a cube whose side is the thermal wavelength."""
    return density * thermal_wavelength(mass_, temperature) ** 3


def _a_gas_with_density_and_temperature(condensed, density, mass_, temperature):
    """The density, the mass, and the temperature are above zero."""
    return density > 0 * density and mass_ > 0 * mass_ and temperature > 0 * temperature


@law(
    when=_a_gas_with_density_and_temperature,
    source=(
        "D. Tong, Lectures on Statistical Physics (Cambridge Part II), section 3.5.3, "
        "eqs (3.26)-(3.29): n lambda^3 = g_3/2(z) cannot pass zeta(3/2) = 2.612, "
        "https://www.damtp.cam.ac.uk/user/tong/statphys/statphys.pdf"
    ),
)
def degenerate_gas_condenses(condensed: bool, density, mass_, temperature):
    """A uniform ideal Bose gas condenses once that number is 2.612 or more.

    The number is the sum of 1/n^(3/2). Atoms are then too close to be told apart.
    """
    return condensed == (phase_space_density(density, mass_, temperature) >= zeta_three_halves)


def box_critical_temperature(density, mass_):
    """Where a uniform ideal Bose gas starts to condense: 2 pi hbar^2 / (m k) (n / 2.612)^(2/3)."""
    _need(density=density, mass_=mass_)

    # (n / 2.612)^(2/3): the power is taken of a plain number, then the units
    # are put back.
    spacing = _root(density * quantity("1 m^3") / zeta_three_halves, 2, 3) / quantity("1 m^2")
    return 2 * pi * _hbar**2 / (mass_ * _k) * spacing


def excited_atoms(frequency, temperature):
    """How many atoms the excited levels of an isotropic trap hold at most, by adding them up.

    The level n has energy n hbar w above the lowest, and (n+1)(n+2)/2 states. Bosons fill each
    state as `identical_particles.mean_occupation` says, with the lowest state as filling
    level. Levels are added up until one state holds less than 1e-14 of an atom. The rest hold
    under a millionth of an atom together.
    """
    _need(frequency=frequency, temperature=temperature)
    quantum = _hbar * frequency
    total, n = exact(0), 1
    while True:
        each = _identical.mean_occupation(n * quantum, 0 * quantum, temperature, fermions=False)

        # Stop once one state holds almost nothing; the levels above hold less
        # still.
        if each < exact("1e-14"):
            return total
        total += (n + 1) * (n + 2) // 2 * each
        n += 1


def _add_up_levels_until_full(number, frequency):
    """Warm a trap until its excited levels hold all the atoms, and give that temperature.

    The temperature doubles from the level spacing, then the span is halved ten times.
    The answer is the middle of the last span, so it is known to a part in 1,000.
    """
    low = _hbar * frequency / _k

    # Double the temperature until the excited levels can hold every atom.
    while excited_atoms(frequency, 2 * low) < number:
        low = 2 * low
    high = 2 * low

    # Then halve the span: too few atoms in the excited levels means it is still
    # too cold.
    for _ in range(10):
        middle = (low + high) / 2
        if excited_atoms(frequency, middle) < number:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def _many_atoms(number, frequency):
    """There are from ten thousand to a hundred million atoms, so that levels lie close enough for
    a smooth sum, and the sum over levels is short enough to run."""
    return isinstance(number, int) and 10_000 <= number <= 100_000_000 and _above_zero(frequency)


# The formula is compared with counting for two traps, and may be off by 4% at
# most.
@reduction(
    of=_add_up_levels_until_full,
    when=_many_atoms,
    tried=[
        (10_000, 2 * pi * quantity("100 Hz")),
        (50_000, 2 * pi * quantity("60 Hz")),
    ],
    within=exact("0.04"),
)
def critical_temperature(number, frequency):
    """Atoms in a harmonic trap start to condense at k T = hbar w (N / 1.202)^(1/3).

    `frequency` is the angular frequency of the trap, the same in all directions or the
    geometric mean. Approximate: a finite number of levels lowers the true value by
    0.73 N^(-1/3), which is 3.4% for ten thousand atoms (3.5% by counting).

    `within` is that gap at the edge of the range with a little room: 0.035 for 10,000 atoms, and
    less for more (0.0015 at a hundred million). The counting halves its span ten times, so
    the answer is known to 1 part in 2048: with more halvings it moves by 0.0005 at most.
    """
    _need(frequency=frequency)
    if not isinstance(number, int) or isinstance(number, bool) or number < 1:
        raise ChemError(f"the number of atoms must be a whole number, 1 or more: it is {number}")
    return _hbar * frequency / _k * _root(exact(number) / zeta_three, 1, 3)


def transition_temperature(number, frequency):
    """Where a trap of this many atoms starts to condense, counting its levels: the large-N value
    of `critical_temperature` times (1 - 0.7275 N^(-1/3)) (Ketterle and van Druten, eq. 11).

    It agrees with the counted temperature to 0.1% for 10,000 to 100,000 atoms.
    """
    _need(frequency=frequency)
    if not isinstance(number, int) or number < 10_000:
        raise ChemError(f"the formula needs at least 10,000 atoms, a whole number: it is {number}")

    # The finite-size shift: zeta(2) / (2 zeta(3)^(2/3)) = 0.7275, times
    # N^(-1/3).
    shift = (pi**2 / 6) / (2 * _root(zeta_three, 2, 3))
    return critical_temperature(number, frequency) * (1 - shift / _root(exact(number), 1, 3))


def condensed_share(temperature, critical):
    """The share of atoms in the lowest state of a trap: 1 - (T / Tc)^3, and 0 above Tc."""
    _need(critical=critical)
    if temperature < 0 * temperature:
        raise ChemError(f"the temperature cannot be below zero: it is {temperature}")
    if temperature >= critical:
        return exact(0)
    return 1 - (temperature / critical) ** 3


def _below_transition(share, number, temperature, critical):
    """The temperature is at or below the transition temperature that counting gives, which is
    `transition_temperature` and not the large-N `critical_temperature`, and there are at least
    10,000 atoms.

    With the large-N value the formula is off by 0.069 at 0.8 of it and 0.105 at 0.99, for 10,000
    atoms and 100 Hz, which is the finite-size shift of 3.4% in the temperature.
    """
    return (
        _above_zero(critical)
        and temperature >= 0 * temperature
        and temperature <= critical
        and number >= 10_000
    )


@law(
    when=_below_transition,
    source=(
        "Dalfovo, Giorgini, Pitaevskii and Stringari, Rev. Mod. Phys. 71, 463 (1999), "
        "arXiv:cond-mat/9806038, section II.B, eq (15): N0/N = 1 - (T/Tc0)^3 in a "
        "harmonic trap, and section II.C for finite-size shifts"
    ),
)
def trap_condensate_fraction(share, number, temperature, critical):
    """Below the transition temperature the lowest state holds 1 - (T / Tc)^3 of the atoms.

    Tc is the counted one, as `transition_temperature` gives it (Ketterle and van Druten, eq. 9
    and 11). Approximate: to 0.02 of the atoms. Counted, the formula is off by at most 0.0157 for
    10,000 atoms, 0.0107 for 30,000 and 0.0071 for 100,000, most at 0.65 of Tc. With the formula's
    `transition_temperature` in its place they are 0.0161, 0.0112 and 0.0074.
    """
    return abs(share - condensed_share(temperature, critical)) < exact("0.02")


def _a_flow_past_excitations(speed, spectrum, loses_energy):
    """The spectrum lists at least one excitation, and the speed is not below zero."""
    return len(spectrum) > 0 and speed >= 0 * speed


@law(when=_a_flow_past_excitations)
def landau_criterion(speed, spectrum, loses_energy: bool):
    """An object slows down only if it can create an excitation: speed x momentum >= energy.

    `spectrum` lists the momentum and energy of excitations. At lower speeds, energy and
    momentum cannot both be kept, so the flow is free of friction (Landau).
    """
    return loses_energy == any(speed * p >= energy for p, energy in spectrum)


def landau_speed(spectrum):
    """The speed below which nothing is slowed: the least energy over momentum."""
    if not spectrum:
        raise ChemError("a spectrum needs at least one excitation")
    for pair in spectrum:
        if not isinstance(pair, tuple | list) or len(pair) != 2:
            raise ChemError(f"each excitation is a pair (momentum, energy): it is {pair!r}")
        _in("kg m/s", momentum=pair[0])
        _in("J", energy=pair[1])
        _need(momentum=pair[0], energy=pair[1])
    return min(energy / p for p, energy in spectrum)


def roton_spectrum(gap, wave_number, effective_mass, atom_mass, sound):
    """Excitations of helium 4: one sound wave, and the dip called the roton, listed by momentum.

    The roton energy is gap + hbar^2 (k - k0)^2 / (2 M*), with M* a share of the atom's mass.
    """
    _need(
        gap=gap,
        wave_number=wave_number,
        effective_mass=effective_mass,
        atom_mass=atom_mass,
        sound=sound,
    )

    # Momenta from half to one and a half times hbar k0, across the roton dip.
    momenta = [_hbar * wave_number * (exact(j) / 20) for j in range(10, 31)]
    rotons = [
        (p, gap + (p - _hbar * wave_number) ** 2 / (2 * effective_mass * atom_mass))
        for p in momenta
    ]

    # One phonon, a sound wave at a tenth of k0, whose energy is the speed of
    # sound times p.
    phonon = _hbar * wave_number / 10
    return [(phonon, sound * phonon), *rotons]


def free_spectrum(atom_mass):
    """Excitations of a gas without interactions: single atoms, with energy p^2 / 2 m."""
    _need(atom_mass=atom_mass)

    # A few momenta: h over 1, 2, 4, and 8 metres, so the atoms move very
    # slowly.
    momenta = [_h / (quantity("1 m") * 2**j) for j in range(0, 4)]
    return [(p, p**2 / (2 * atom_mass)) for p in momenta]


def _end(x, side):
    """One end of the bounds of a measured number, as a quantity with none of its own."""
    return Quantity(x.least if side < 0 else x.most, x.dimension)


def circulation_quantum(atom_mass):
    """The circulation of a superfluid around a whirl: h / m, once."""
    _need(atom_mass=atom_mass)
    return _h / atom_mass


def _whole_turns(circulation, atom_mass, turns):
    """The phase of the condensate turns a whole number of times around the loop."""
    if not _like(atom_mass, "kg") or not _like(circulation, "m^2/s"):
        return False
    plain = isinstance(turns, int | type(exact(1))) and not isinstance(turns, bool)
    return _above_zero(atom_mass) and plain and turns == int(turns)


@law(
    when=_whole_turns,
    source=(
        "Dalfovo, Giorgini, Pitaevskii and Stringari, Rev. Mod. Phys. 71, 463 (1999), "
        "arXiv:cond-mat/9806038, section VI.A, eqs (133)-(134): the phase factor exp(i "
        "kappa phi) with whole kappa gives speed hbar kappa / (m r)"
    ),
)
def quantized_whirls(circulation, atom_mass, turns):
    """Around any loop the circulation is a whole number of h / m (Onsager, Feynman).

    The speed is hbar / m times the slope of the phase, and the phase must come back to itself.
    The circulation is in m^2/s, the mass in kg, and the turns are a plain whole number.
    """
    return agrees(circulation, turns * circulation_quantum(atom_mass))


def doppler_limit(lifetime):
    """The lowest temperature of two-level atoms cooled by light: hbar / (2 k tau)."""
    _need(lifetime=lifetime)
    return _h * _lasers.natural_width(lifetime) / (2 * _k)


def recoil_limit(wavelength, atom_mass):
    """The temperature at which atoms have the momentum of one photon: h^2 / (lambda^2 m k)."""
    _need(wavelength=wavelength, atom_mass=atom_mass)
    return _h**2 / (wavelength**2 * atom_mass * _k)


def _two_levels(temperature, lifetime, ground_sublevels):
    """The atom has two levels: one ground state, so that `ground_sublevels` is 1.

    An atom with several ground sublevels has an atomic structure that the two-level theory leaves
    out, and other ways of cooling follow from it. They took sodium to 40 uK, six times below its
    floor (Rolston, NIST SP 958).
    """
    return ground_sublevels == 1 and not isinstance(ground_sublevels, bool)


@law(
    when=_two_levels,
    source=(
        "D. A. Steck, Quantum and Atom Optics (rev. 0.16.11), "
        "https://steck.us/teaching, section 1.4.3.1, eq (1.112): k_B T_D = hbar gamma / "
        "2"
    ),
)
def doppler_floor(temperature, lifetime, ground_sublevels):
    """Light cannot cool two-level atoms below hbar / (2 k tau) (Doppler cooling).

    Approximate: atoms with several sublevels can be cooled further, and the range leaves them out.
    """
    return temperature >= doppler_limit(lifetime)


# The masses of rubidium 87 and helium 4, how long the excited state of rubidium
# 87 and of sodium lasts, and the wavelength of the light that cools rubidium
# 87.
_rubidium = _isotopes.isotope(Rb, 87).mass
_helium = _isotopes.isotope(He, 4).mass
_rb_lifetime = measured("26.2348(77) ns", "steck-rubidium-87")
_na_lifetime = measured("16.2492(77) ns", "steck-sodium")
_rb_wavelength = measured("780.241209686(13) nm", "steck-rubidium-87")
# Vasiliev, arXiv:1101.1229, section 3.1.2 (quoting the measured density and lambda point)

# The lowest temperatures two groups reached with sodium in optical molasses,
# light from all sides that slows the atoms like syrup.
_chu_molasses = measured("240(1) uK", "rolston-nist-sp958")
_lett_molasses = measured("40(1) uK", "rolston-nist-sp958")

# Liquid helium 4: atoms per volume near the lambda point, and the lambda point,
# the temperature where it turns superfluid.
_helium_density = measured("0.145(1) g cm^-3", "vasiliev-1101-1229") / _helium
_lambda_point = measured("2.172(1) K", "vasiliev-1101-1229")

# The roton and the sound of helium 4, as Fetter gives them. He quotes each to its last digit and
# no error, so one unit of it is taken as the error. That is an assumption, not his number.
_roton_gap = measured("8.7(1) K", "fetter-1203-3183") * _constants.boltzmann
_roton_wave_number = measured("1.9(1)e10 m^-1", "fetter-1203-3183")
_roton_mass = measured("0.16(1)", "fetter-1203-3183")
_helium_sound = measured("240(10) m/s", "fetter-1203-3183")


@theorem
def atoms_with_an_even_count_are_bosons():
    """Rubidium 87 and helium 4 can condense. Helium 3 is a fermion and cannot."""
    return atom_is_boson(37, 50) and atom_is_boson(2, 2) and not atom_is_boson(2, 1)


@theorem
def the_sums_of_the_levels_are_known():
    """The sum of 1/n^3 is 1.2020569 (Apery), and of 1/n^(3/2) is 2.6123753 (Riemann)."""
    return abs(zeta_three - quantity("1.2020569032")) < exact("1e-7") * quantity("1") and abs(
        zeta_three_halves - quantity("2.6123753487")
    ) < exact("1e-7") * quantity("1")


# One trap, counted once: 30,000 atoms in a trap of 60 Hz.
_NUMBER, _FREQUENCY = 30_000, 2 * pi * quantity("60 Hz")
_critical = _add_up_levels_until_full(_NUMBER, _FREQUENCY)

# How full the lowest state is at half and at 0.8 of the counted temperature,
# and at 0.8 of the large-N one.
_half = 1 - excited_atoms(_FREQUENCY, _critical / 2) / _NUMBER
_four_fifths = 1 - excited_atoms(_FREQUENCY, _critical * exact("4/5")) / _NUMBER
_large = critical_temperature(_NUMBER, _FREQUENCY)
_large_four_fifths = 1 - excited_atoms(_FREQUENCY, _large * exact("4/5")) / _NUMBER


@theorem
def the_excited_levels_of_a_trap_hold_what_the_critical_temperature_says():
    """At the critical temperature found, they hold the 30,000 atoms; at half of it, few."""
    return abs(excited_atoms(_FREQUENCY, _critical) - _NUMBER) < 100 and (
        excited_atoms(_FREQUENCY, _critical / 2) < _NUMBER / 7
    )


@theorem
def a_thousand_atoms_are_too_few_for_the_formula():
    """A thousand atoms are 7% off the formula, so it is refused. `gap` says how far."""
    case = (1_000, 2 * pi * quantity("100 Hz"))
    return (
        critical_temperature.applies(_NUMBER, _FREQUENCY)
        and not critical_temperature.applies(*case)
        and exact("0.05") < critical_temperature.gap(*case) < exact("0.09")
    )


@theorem
def below_the_transition_the_lowest_state_fills_up():
    """Counted at half and at 0.8 of the transition temperature, 1 - (T / Tc)^3 is right to 0.02.

    The transition temperature is the counted one, and `transition_temperature` gives it to 0.1%.
    The large-N `critical_temperature` is 2.4% higher for 30,000 atoms. In its place the formula is
    off by 0.047 at 0.8 of it, and the law refuses: that is the finite-size shift, which the
    formula does not have. Ketterle and van Druten say to use the lower one.
    """
    transition = transition_temperature(_NUMBER, _FREQUENCY)
    return (
        trap_condensate_fraction(_half, _NUMBER, _critical / 2, _critical)
        and trap_condensate_fraction(_four_fifths, _NUMBER, _critical * exact("4/5"), _critical)
        and abs(transition - _critical) < _critical / 1000
        and trap_condensate_fraction(_four_fifths, _NUMBER, transition * exact("4/5"), transition)
        and not trap_condensate_fraction(_large_four_fifths, _NUMBER, _large * exact("4/5"), _large)
    )


@theorem
def the_wrong_power_of_the_temperature_is_refused():
    """Two instead of three would give 0.75 at half the temperature, where counting gives 0.87."""
    return (
        not trap_condensate_fraction(1 - exact("1/4"), _NUMBER, _critical / 2, _critical)
        and not trap_condensate_fraction.applies(_half, _NUMBER, 2 * _critical, _critical)
        and not trap_condensate_fraction.applies(_half, 1_000, _critical / 2, _critical)
        and condensed_share(2 * _critical, _critical) == 0
    )


@theorem
def the_cloud_at_the_edge_of_the_first_condensate_had_a_ninth_of_the_ideal_phase_space_density():
    """Anderson et al. saw the cloud at 4.25 MHz, just above the transition at 4.23 MHz.

    It held 2e4 rubidium 87 atoms at 2.6e12 per cm^3 and 170 nK. The text gives these to two or
    three digits and no error, so 2.6(1)e12 and 170(1) nK are assumed: they are not the authors'
    errors. They give its phase-space
    density as 0.3, well below 2.612, and say that modest errors in the size calibration, which
    counts to the sixth power, could explain much of this. The formula gives 0.24 from these
    rounded numbers. The ideal gas says there is no condensate here, so nature and the formula
    disagree by a factor of 9 or so, unless the size of the cloud was off by about 2.
    """
    density = measured("2.6(1)e12 cm^-3", "anderson-1995")
    temperature = measured("170(1) nK", "anderson-1995")

    # Atoms in a cube whose side is the thermal wavelength: an ideal gas needs
    # 2.612 to condense.
    start = phase_space_density(density, _rubidium, temperature)
    return (
        quantity("0.15") < start < quantity("0.5")
        and zeta_three_halves / start > 5
        and not degenerate_gas_condenses(True, density, _rubidium, temperature)
        and degenerate_gas_condenses(False, density, _rubidium, temperature)
    )


@theorem
def helium_would_condense_at_3_1_kelvin_as_an_ideal_gas_but_does_so_at_2_17():
    """Liquid helium 4 holds 0.145 g/cm^3 near the lambda point (Vasiliev, arXiv:1101.1229).

    As an ideal gas it would condense at 3.14 K (arXiv:1204.2918), but the measured lambda
    point is 2.172 K, 31% lower. Atoms in a liquid repel each other, so they are not ideal.
    """
    ideal = box_critical_temperature(_helium_density, _helium)
    return (
        agrees(ideal, quantity("3.14 K"), within=quantity("0.1 K"))
        and exact("0.4") < ideal / _lambda_point - 1 < exact("0.5")
        and degenerate_gas_condenses(True, _helium_density, _helium, _lambda_point)
    )


@theorem
def laser_cooling_reaches_145_microkelvin_for_rubidium():
    """Steck gives 145.57 uK, worked out from the same lifetime, so this checks the formula."""
    return abs(doppler_limit(_rb_lifetime) - quantity("145.57 uK")) < quantity("0.4 uK")


@theorem
def one_photon_of_recoil_is_362_nanokelvin_for_rubidium():
    """Steck gives 361.96 nK from the same wavelength and mass, so this checks the formula."""
    return abs(recoil_limit(_rb_wavelength, _rubidium) - quantity("361.96 nK")) < quantity("0.5 nK")


@theorem
def sodium_atoms_cooled_below_the_doppler_floor():
    """Sodium has a floor of 235 uK. Chu's group saw 240 uK, in accord with Doppler theory.

    Lett's group saw 40 uK, six times lower than the theory's limit (NIST SP 958, Rolston).
    Each number is given to two digits in the source, so one unit of the last, three times the
    bracket, is the error, and it is an assumption: the source gives no error. Sodium has several
    ground sublevels, so the law of the two-level floor is not asked about it: only the floor is
    compared with the two numbers. A two-level atom is asked, and the law holds there.
    """
    floor = doppler_limit(_na_lifetime)
    return (
        abs(floor - quantity("235.03 uK")) < quantity("0.5 uK")
        and not doppler_floor.applies(_lett_molasses, _na_lifetime, 4)
        and floor < _chu_molasses < 2 * floor
        and _lett_molasses < floor / 5
        and doppler_floor.applies(_chu_molasses, _na_lifetime, 1)
        and doppler_floor(_chu_molasses, _na_lifetime, 1)
        and not doppler_floor(floor / 2, _na_lifetime, 1)
    )


def _landau_speeds_at_the_corners():
    """The least and greatest Landau speed of helium over the bounds of Fetter's numbers.

    The bounds of the three numbers cannot be carried through the sum: k0 enters twice, so the
    answer would be 590 plus or minus 1100 m/s. The speed is found at each of the 8 corners of the
    gap, the wave number and the effective mass instead. The sound does not set the minimum.
    """
    speeds = []

    # Each of the gap, k0, and M* at the low or the high end of its bounds: 8
    # corners.
    for gap, k0, mass_ in [(a, b, c) for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)]:
        spectrum = roton_spectrum(
            _end(_roton_gap, gap),
            _end(_roton_wave_number, k0),
            _end(_roton_mass, mass_),
            _helium,
            middle(_helium_sound),
        )
        speeds.append(landau_speed(spectrum).value)
    return min(speeds), max(speeds)


@theorem
def helium_flows_below_60_metres_a_second():
    """Roton gap 8.7 K, k0 1.9e10 per metre, M* 0.16 of the atom (Fetter, arXiv:1203.3183).

    Fetter writes 50 m/s for the Landau speed, but his numbers give 59 m/s, as Varoquaux
    (arXiv:cond-mat/0611405) writes: 60 m/s, seen for ions at low pressure.

    Fetter gives each number to its last digit and no error, so one unit of it is assumed as the
    bracket, three times that as the bound. The sum at their middles gives 59 m/s, which checks
    the arithmetic. With the bounds, taken at the 8 corners, the speed is from 49.8 to 72.5 m/s: too
    wide to settle a comparison, but it holds both Fetter's 50 and Varoquaux's 60 m/s. Varoquaux
    gives about 60 m/s and no error, so 60(1) m/s is assumed.
    """
    spectrum = roton_spectrum(
        middle(_roton_gap),
        middle(_roton_wave_number),
        middle(_roton_mass),
        _helium,
        middle(_helium_sound),
    )
    speed = landau_speed(spectrum)
    # Varoquaux, arXiv:cond-mat/0611405: v_L about 60 m/s at low pressure; the error is assumed
    seen = measured(
        "60(1) m/s",
        "varoquaux-0611405",
    )
    least, most = _landau_speeds_at_the_corners()

    # One metre a second as a plain number, to compare with the speeds at the
    # corners.
    metre = quantity("1 m/s").value
    return (
        quantity("57 m/s") < speed < quantity("61 m/s")
        and agrees(seen, speed)
        and 49 * metre < least < 50 * metre
        and 72 * metre < most < 73 * metre
        and least < seen.least
        and seen.most < most
        and landau_criterion(quantity("30 m/s"), spectrum, False)
        and landau_criterion(quantity("70 m/s"), spectrum, True)
        and not landau_criterion(quantity("70 m/s"), spectrum, False)
    )


@theorem
def a_gas_of_free_bosons_has_no_critical_speed():
    """Single atoms can always be set moving, so even a creeping object loses energy."""
    spectrum = free_spectrum(_helium)
    return landau_speed(spectrum) < quantity("1 um/s") and landau_criterion(
        quantity("1 um/s"), spectrum, True
    )


@theorem
def a_whirl_in_helium_carries_a_thousandth_of_a_square_centimetre_a_second():
    """Varoquaux gives h / m4 as about 1e-3 cm^2/s (arXiv:cond-mat/0611405); this is 9.97e-4."""
    quantum = circulation_quantum(_helium)
    return (
        abs(quantum - quantity("1e-3 cm^2/s")) < quantity("0.05e-3 cm^2/s")
        and quantized_whirls(2 * quantum, _helium, 2)
        and not quantized_whirls(quantum / 2, _helium, 1)
        and not quantized_whirls.applies(quantum / 2, _helium, exact("1/2"))
        and not quantized_whirls.applies(quantum, _helium, quantity("1 m"))
        and not quantized_whirls.applies(quantum, quantity("1 m"), 1)
    )


@theorem
def a_size_that_is_not_above_zero_is_outside_every_range_and_refused_by_the_formula():
    """A trap of 1,000 atoms or a thousand million, a temperature below zero, a mass of zero or
    a spectrum with nothing in it are outside the ranges, which do not raise."""
    mass, frequency = _helium, 2 * pi * quantity("60 Hz")
    return (
        critical_temperature.applies(100_000_000, frequency)
        and not critical_temperature.applies(100_000_001, frequency)
        and not critical_temperature.applies(30_000, -frequency)
        and not critical_temperature.applies(30_000, 0 * frequency)
        and not trap_condensate_fraction.applies(0, 30_000, -quantity("1 nK"), quantity("1 uK"))
        and not trap_condensate_fraction.applies(0, 30_000, quantity("1 nK"), 0 * quantity("1 uK"))
        and not quantized_whirls.applies(0 * _constants.planck / mass, -mass, 1)
        and quantized_whirls.applies(0 * _constants.planck / mass, mass, 1)
    )


@theorem
def a_gas_needs_atoms_with_a_mass_and_a_temperature_above_zero():
    """No atoms, no mass, and no temperature are refused, and not found to fail."""
    density, temperature = quantity("2.6e12 cm^-3"), quantity("170 nK")
    return degenerate_gas_condenses.applies(False, density, _rubidium, temperature) and not any(
        degenerate_gas_condenses.applies(False, *case)
        for case in (
            (0 * density, _rubidium, temperature),
            (density, 0 * _rubidium, temperature),
            (density, _rubidium, 0 * temperature),
        )
    )


@theorem
def a_flow_needs_an_excitation_to_lose_energy_to_and_a_speed_not_below_zero():
    """An empty spectrum and a speed below zero are refused, and not found to fail."""
    spectrum, speed = [(quantity("1 kg m/s"), quantity("1 J"))], quantity("1 m/s")
    return (
        landau_criterion.applies(speed, spectrum, False)
        and not landau_criterion.applies(speed, [], False)
        and not landau_criterion.applies(-speed, spectrum, False)
    )


# The force of light, which is what cools. Each photon an atom absorbs from a beam gives it the
# photon's momentum hbar k along the beam, and each one it emits a kick in a random direction,
# which averages away. So a beam pushes with hbar k times the rate of scattering. Two beams from
# opposite sides, tuned below the line, push hardest against an atom that runs into one of them,
# whose light it sees shifted toward the line: a drag (optical molasses). A field that grows away
# from the middle shifts the line too, and the drag becomes a trap (Raab et al., 1987).
_calculus = use("calculus")
_driven = use("driven_atoms")
_light = use("light")
_magneton = _constants.elementary_charge * _hbar / (2 * use("particles").electron.mass)

_LETT = (
    "Lett et al., Optical molasses, J. Opt. Soc. Am. B 6, 2084 (1989), "
    "doi:10.1364/JOSAB.6.002084, eqs. 1, 4, 12, 13, 14 and 16; Raab et al., Phys. Rev. Lett. "
    "59, 2631 (1987), doi:10.1103/PhysRevLett.59.2631"
)


def beam_force(wavelength, saturation, detuning, decay):
    """The push of one beam on a two-level atom:
    hbar k (Gamma / 2) s / (1 + s + (2 delta / Gamma)^2).

    `saturation` is s = I / I_sat = 2 (Omega / Gamma)^2; `detuning` delta is the laser's angular
    frequency less the line's, as the atom sees it; `decay` is Gamma. At most hbar k Gamma / 2,
    when the beam is far stronger than I_sat."""
    x = 2 * detuning / decay
    return _light.photon_momentum(wavelength) * decay / 2 * saturation / (1 + saturation + x**2)


def molasses_force(wavelength, saturation, detuning, decay, speed):
    """Two weak beams from opposite sides on an atom running at `speed` along them: each sees its
    light shifted by k v, toward the line for the beam it runs into."""
    shift = 2 * pi / wavelength * speed
    return beam_force(wavelength, saturation, detuning - shift, decay) - beam_force(
        wavelength, saturation, detuning + shift, decay
    )


def molasses_damping(wavelength, saturation, detuning, decay, axes=1):
    """The drag coefficient of optical molasses, F = -alpha v:
    -4 hbar k^2 s (2 delta / Gamma) / (1 + 2 N s + (2 delta / Gamma)^2)^2 for N pairs of beams.

    The saturation term, 2 N s for the light of all 2 N beams, is Lett's simple guess; for weak
    light it does not matter."""
    x = 2 * detuning / decay
    k = 2 * pi / wavelength
    return -4 * _hbar * k**2 * saturation * x / (1 + 2 * axes * saturation + x**2) ** 2


def molasses_temperature(detuning, decay):
    """The temperature at which the heating of random kicks balances the drag of weak light:
    k T = (hbar Gamma / 4) (1 + (2 delta / Gamma)^2) / (2 |delta| / Gamma)."""
    x = 2 * detuning / decay
    return _hbar * decay / 4 * (1 + x**2) / abs(x) / _k


def trap_spring(damping, wavelength, moment_difference, gradient):
    """The spring constant of a magneto-optical trap: kappa = alpha mu' b / (hbar k), where b is
    the field's gradient and mu' the difference of the magnetic moments of the two levels along it,
    so that a step x shifts the line by mu' b x / hbar."""
    return damping * moment_difference * gradient / (_hbar * 2 * pi / wavelength)


def _red_and_weak(damping, wavelength, saturation, detuning, decay, axes):
    """The light is tuned below the line, the line has a width, and 1, 2 or 3 pairs of beams
    cool along as many axes.

    Tuned above the line, the same beams push the atom along its motion and heat it: there is
    no drag. Approximate: light weak against I_sat, and the atom slow, k v below both delta and
    Gamma."""
    return (
        detuning < 0 * detuning
        and decay > 0 * decay
        and saturation > 0
        and axes in (1, 2, 3)
        and not isinstance(axes, bool)
    )


@law(when=_red_and_weak, source=_LETT)
def optical_molasses(damping, wavelength, saturation, detuning, decay, axes):
    """Light tuned below the line drags an atom with F = -alpha v, alpha as in `molasses_damping`.

    Approximate: a two-level atom, and the beams added as if they did not interfere; the standing
    wave they make, and the sublevels of a real atom, change the drag and the temperature."""
    return agrees(damping, molasses_damping(wavelength, saturation, detuning, decay, axes))


def _cooled_by_red_light(temperature, detuning, decay):
    """The light is tuned below the line, which has a width; tuned above it, it heats."""
    return detuning < 0 * detuning and decay > 0 * decay


@law(when=_cooled_by_red_light, source=_LETT)
def doppler_cooling_temperature(temperature, detuning, decay):
    """Weak red light cools two-level atoms to k T = (hbar Gamma / 4) (1 + (2 delta / Gamma)^2) /
    (2 |delta| / Gamma), and no lower.

    Approximate: weak light and a two-level atom, with each kick along the beams; atoms with
    several ground sublevels go colder, as `doppler_floor` says."""
    return agrees(temperature, molasses_temperature(detuning, decay))


def _a_trap(spring, damping, wavelength, moment_difference, gradient):
    """The field grows away from the middle, and the drag is a drag. With no gradient there is no
    trap, only molasses."""
    return gradient > 0 * gradient and damping > 0 * damping


@law(when=_a_trap, source=_LETT)
def magneto_optical_trap(spring, damping, wavelength, moment_difference, gradient):
    """A field gradient turns molasses into a damped spring: F = -alpha v - kappa x with
    kappa = alpha mu' b / (hbar k).

    Approximate: near the middle, where the Zeeman shift mu' b x / hbar is small against the
    detuning, as the Doppler shift is."""
    return agrees(spring, trap_spring(damping, wavelength, moment_difference, gradient))


# Sodium's D2 line (Steck): the light that cooled the first molasses.
_na_wavelength = measured("589.1583264(15) nm", "steck-sodium")
_sodium = _isotopes.isotope(Na, 23).mass
# The same line as plain numbers, for the theorems that test the shape of a formula and not
# nature: a slope taken through measured inputs would carry their errors into a ratio of 1.
_NA_WAVELENGTH, _NA_LIFETIME = quantity("589.1583264 nm"), quantity("16.2492 ns")


@theorem
def a_beam_pushes_with_hbar_k_for_each_photon_scattered():
    """One beam's push is the photon's momentum times the steady scattering rate of `driven_atoms`,
    with s = 2 (Omega / Gamma)^2; it reaches half of hbar k Gamma / 2 on the line at s = 1, and
    for sodium the most it gives is 9.1e5 m/s^2, about 10^6 as Lett et al. say."""
    decay = 1 / _na_lifetime
    drive = decay / 3
    detuning = -decay / 2
    s = 2 * (drive / decay) ** 2
    push = beam_force(_na_wavelength, s, detuning, decay)
    most = _light.photon_momentum(_na_wavelength) * decay / 2
    return (
        agrees(
            push,
            _light.photon_momentum(_na_wavelength)
            * _driven.scattering_rate(drive, detuning, decay),
        )
        and agrees(beam_force(_na_wavelength, 1, 0 * decay, decay), most / 2)
        and quantity("9.0e5 m/s^2") < most / _sodium < quantity("9.2e5 m/s^2")
    )


@theorem
def two_weak_red_beams_drag_an_atom_like_syrup():
    """The slope of the push of two weak beams at rest is -alpha: for s = 1/1000 and
    delta = -Gamma / 2 it agrees with `molasses_damping` to 1 part in 500. Tuned above the line the
    same slope pushes the atom along, and the law refuses it."""
    decay = 1 / _NA_LIFETIME
    s = exact("1/1000")
    red = -decay / 2

    def push(speed):
        """The push of the two beams on a sodium atom at this speed."""
        return molasses_force(_NA_WAVELENGTH, s, red, decay, speed)

    slope = _calculus.slope(push, quantity("0 m/s"))
    alpha = molasses_damping(_NA_WAVELENGTH, s, red, decay)
    law = optical_molasses
    return (
        exact("0.998") < -slope / alpha < exact("1.002")
        and alpha > 0 * alpha
        and law(alpha, _NA_WAVELENGTH, s, red, decay, 1)
        and not law.applies(alpha, _NA_WAVELENGTH, s, -red, decay, 1)
    )


@theorem
def the_strongest_drag_on_sodium_stops_it_in_13_microseconds():
    """With 2 delta / Gamma = -1 and s = 1 / N, Lett's alpha is hbar k^2 / 4 for one pair of beams,
    and hbar k^2 / 12 for three: sodium's speed falls by e in M / alpha, 12.7 us and 38 us, which
    Lett et al. give as 13 us and 40 us."""
    decay = 1 / _na_lifetime
    red = -decay / 2
    k = 2 * pi / _na_wavelength
    one = molasses_damping(_na_wavelength, 1, red, decay, 1)
    three = molasses_damping(_na_wavelength, exact("1/3"), red, decay, 3)
    return (
        agrees(one, _hbar * k**2 / 4)
        and agrees(three, _hbar * k**2 / 12)
        and quantity("12.5 us") < _sodium / one < quantity("13 us")
        and quantity("37.5 us") < _sodium / three < quantity("39 us")
    )


@theorem
def molasses_is_coldest_at_half_a_linewidth_below_the_line():
    """At delta = -Gamma / 2 weak molasses reaches hbar Gamma / (2 k), the Doppler limit; half or
    twice as far from the line it is warmer. For sodium the limit is 235 uK, which Lett et al.
    round to 240. Blue light is refused, as it heats."""
    decay = 1 / _na_lifetime
    best = molasses_temperature(-decay / 2, decay)
    law = doppler_cooling_temperature
    return (
        agrees(best, doppler_limit(_na_lifetime))
        and molasses_temperature(-decay / 4, decay) > best
        and molasses_temperature(-decay, decay) > best
        and quantity("233 uK") < best < quantity("237 uK")
        and law(best, -decay / 2, decay)
        and not law.applies(best, decay / 2, decay)
    )


@theorem
def a_field_gradient_turns_the_drag_into_a_trap():
    """In a field growing by b away from the middle, a step x shifts the line for the two beams by
    -+ mu' b x / hbar, as a speed v shifts it by -+ k v; so the push's slope in x is the drag's
    slope in v times mu' b / (hbar k): the spring kappa. With no gradient there is no trap."""
    decay = 1 / _NA_LIFETIME
    s = exact("1/1000")
    red = -decay / 2
    moment = _magneton  # mu' = g mu_B with g = 1, for a J = 0 to J = 1 line
    gradient = quantity("0.1 T/m")
    k = 2 * pi / _NA_WAVELENGTH

    def push(step):
        """The push of the two beams on an atom at rest a step from the middle."""
        return molasses_force(_NA_WAVELENGTH, s, red, decay, moment * gradient * step / (_hbar * k))

    def drag(speed):
        """The push of the two beams on an atom running at the middle."""
        return molasses_force(_NA_WAVELENGTH, s, red, decay, speed)

    alpha = -_calculus.slope(drag, quantity("0 m/s"))
    kappa = -_calculus.slope(push, quantity("0 m"))
    law = magneto_optical_trap
    return (
        agrees(kappa, trap_spring(alpha, _NA_WAVELENGTH, moment, gradient))
        and law(kappa, alpha, _NA_WAVELENGTH, moment, gradient)
        and not law.applies(kappa, alpha, _NA_WAVELENGTH, moment, 0 * gradient)
    )


# Two sizes that a cold gas sets for itself. One Rydberg atom shifts its
# neighbours' levels so far that the laser can no longer reach them, which fixes
# a radius; a rotating superfluid can only turn by making whirls, which fixes
# how many of them a square metre holds.
_BLOCKADE = (
    "Low, Weimer, Nipper, Balewski, Butscher, Buchler and Pfau, An experimental and theoretical "
    "guide to strongly interacting Rydberg gases, arXiv:1202.2871, section 2.4: equating the van "
    "der Waals energy with hbar Omega_R, and the collective sqrt(N) form; the sqrt(N) enhancement "
    "and the superatom are as in Saffman, Walker and Molmer, Rev. Mod. Phys. 82, 2313 (2010), "
    "arXiv:0909.4777, section I.B"
)
_VORTEX_DENSITY = (
    "Fetter, Rotating trapped Bose-Einstein condensates, Rev. Mod. Phys. 81, 647 (2009), "
    "arXiv:0801.2952, section IV.A: matching the circulation h/M of each whirl to the classical "
    "value 2 Omega A gives the areal density n_v = M Omega/(pi hbar), and the area per vortex "
    "pi hbar/(M Omega) = pi l^2"
)

# The van der Waals coefficient of two rubidium atoms both in the 43S state,
# quoted as h times 2441 MHz um^6; the sign is negative, the size is what sets
# the blockade.
_RB_43S_C6 = _h * quantity("2441 MHz") * quantity("1 um") ** 6


def blockade_energy(coefficient, radius):
    """C6/R^6: how far one Rydberg atom shifts its neighbour's level at that distance."""
    _need(coefficient=coefficient, radius=radius)
    return coefficient / radius**6


def _a_pair_at_a_distance(coefficient, drive, radius):
    """The coefficient, the drive and the distance are above zero, so a radius at which the shift
    matches the drive exists and is unique.
    """
    return (
        _like(radius, "m")
        and _above_zero(radius)
        and _above_zero(coefficient)
        and _above_zero(drive)
    )


@law(when=_a_pair_at_a_distance, source=_BLOCKADE)
def the_blockade_radius_is_where_the_shift_matches_the_drive(coefficient, drive, radius):
    """A second atom within the blockade radius cannot be excited: the radius is where the van der
    Waals shift C6/R^6 equals the energy hbar Omega the laser can bridge, so C6 = hbar Omega R^6.

    Stated as the sixth power, because the radius itself is a sixth root and not an exact quantity.
    It is a scale, not a wall: the suppression is strong well inside the radius and weak well
    outside, and the shift is only spherical for a pair of s-state atoms. A coefficient, a drive or
    a distance of zero is refused, there being nothing to compare.
    """
    return agrees(coefficient, drive * radius**6)


def _a_driven_ensemble(collective, single, count):
    """The drive is above zero and the atoms are a whole number of at least one."""
    plain = isinstance(count, int | type(exact(1))) and not isinstance(count, bool)
    return (
        _above_zero(single)
        and plain
        and count == int(count)
        and int(count) >= 1
        and _like(collective, "J")
        and _like(single, "J")
    )


@law(when=_a_driven_ensemble, source=_BLOCKADE)
def a_blockaded_ensemble_is_driven_faster_by_the_root_of_its_count(collective, single, count):
    """Inside one blockade sphere the atoms share a single excitation, so the laser drives that
    superatom at sqrt(N) times the single-atom rate: Omega_N^2 = N Omega^2.

    Squared, to keep it exact. The enhancement is in the amplitude, not the energy: it is the one
    symmetric singly excited state the light couples to, and the other N - 1 states are dark.
    """
    return agrees(collective**2, exact(count) * single**2)


def vortex_density(atom_mass, rotation):
    """2 m Omega/h: the whirls a rotating superfluid holds per unit area (Feynman).

    A superfluid cannot rotate like a solid body, so it mimics rigid rotation by filling itself
    with whirls, each carrying one quantum of circulation. The rate alone fixes their density: not
    the atom count, not the trap, not the interactions.
    """
    _need(atom_mass=atom_mass)
    _in("rad/s", rotation=rotation)
    return 2 * atom_mass * rotation / _h


def vortex_spacing_squared(atom_mass, rotation):
    """hbar/(m Omega) = l^2, the square of the length that the area per vortex, pi l^2, defines."""
    return _hbar / (atom_mass * rotation)


def _a_rotating_superfluid(density, atom_mass, rotation):
    """The mass and the rotation rate are above zero, so the superfluid turns at all."""
    return _like(atom_mass, "kg") and _like(rotation, "rad/s") and _above_zero(atom_mass, rotation)


@law(when=_a_rotating_superfluid, source=_VORTEX_DENSITY)
def rotation_sets_the_vortex_density(density, atom_mass, rotation):
    """A superfluid turning at Omega holds 2 m Omega / h whirls per unit area, arranged in a
    triangular lattice.

    Matching the circulation h/m of each whirl around a loop to the classical 2 Omega A gives the
    density; the lattice is Abrikosov's and Tkachenko's, the same one the flux lines of a type II
    superconductor take. A mass or a rotation of zero is refused: a fluid that does not turn makes
    no whirls, and the density is then zero rather than a ratio.
    """
    return agrees(density, vortex_density(atom_mass, rotation))


@theorem
def the_blockade_radius_of_rubidium_in_the_43s_state_is_under_four_microns():
    """Two rubidium atoms in the 43S state, with C6 = h x 2441 MHz um^6, are blockaded out to
    3.67 um by a drive of h x 1 MHz, which caps the Rydberg density at 2e10 atoms a cubic
    centimetre - far below the 1e12 a cubic centimetre of the cloud they sit in.

    So only one atom in about fifty can be excited, which is the blockade seen as a number.
    """
    drive = _h * quantity("1 MHz")
    radius = quantity("3.67 um")
    capped = 1 / radius**3
    return (
        abs(blockade_energy(_RB_43S_C6, radius) - drive) < drive / 500
        and abs(capped - quantity("2e10 cm^-3")) < quantity("0.1e10 cm^-3")
        and the_blockade_radius_is_where_the_shift_matches_the_drive.applies(
            _RB_43S_C6, drive, radius
        )
        and not the_blockade_radius_is_where_the_shift_matches_the_drive.applies(
            _RB_43S_C6, drive, 0 * radius
        )
    )


@theorem
def a_superatom_of_a_hundred_atoms_is_driven_ten_times_as_fast():
    """One blockade sphere holding 100 atoms is driven at ten times the single-atom rate, and one
    holding 10,000 at a hundred times; the enhancement is the square root of the count, so it takes
    a hundredfold ensemble to double it twice over.
    """
    single = _h * quantity("1 MHz")
    return (
        a_blockaded_ensemble_is_driven_faster_by_the_root_of_its_count(10 * single, single, 100)
        and a_blockaded_ensemble_is_driven_faster_by_the_root_of_its_count(
            100 * single, single, 10_000
        )
        and not a_blockaded_ensemble_is_driven_faster_by_the_root_of_its_count(
            10 * single, single, 101
        )
        and not a_blockaded_ensemble_is_driven_faster_by_the_root_of_its_count.applies(
            10 * single, single, 0
        )
    )


@theorem
def the_vortex_density_follows_from_the_circulation_of_one_whirl():
    """Take a patch of area A holding N whirls. Each carries one h/m of circulation, so the patch
    carries N h/m; a solid body turning at Omega would carry 2 Omega A around the same loop. Setting
    the two equal gives N/A = 2 m Omega / h, which is what the law says.
    """
    mass = _rubidium
    rotation = 2 * pi * quantity("100 Hz") / turn(1)
    area = quantity("1 mm^2")
    whirls = vortex_density(mass, rotation) * area
    return (
        agrees(whirls * circulation_quantum(mass), 2 * rotation * area * turn(1))
        and rotation_sets_the_vortex_density(whirls / area, mass, rotation)
        and not rotation_sets_the_vortex_density(2 * whirls / area, mass, rotation)
    )


@theorem
def a_rubidium_condensate_spun_at_a_hundred_turns_a_second_is_filled_with_whirls():
    """Rubidium 87 turning at 100 revolutions a second holds 27 whirls in a hundred square microns,
    about one every 1.08 microns, so a cloud 25 microns across carries some five hundred of them.

    That is the dense triangular array the rotating condensates were imaged in: the whirls are then
    far closer together than the cloud is wide, and far further apart than each whirl's own core.
    """
    mass = _rubidium
    rotation = 2 * pi * quantity("100 Hz") / turn(1)
    density = vortex_density(mass, rotation)
    patch = quantity("100 um^2")
    radius = quantity("25 um")
    spacing_squared = vortex_spacing_squared(mass, rotation)
    return (
        abs(density * patch - exact(27)) < exact(1)
        and abs(spacing_squared - quantity("1.08 um") ** 2) < quantity("0.02 um^2")
        and abs(density * pi * radius**2 - exact(537)) < exact(10)
        and agrees(density * pi * spacing_squared, exact(1))
    )


@theorem
def a_fluid_that_does_not_turn_and_a_pair_at_no_distance_are_refused():
    """A superfluid at rest makes no whirls, so its density is zero rather than a ratio, and two
    atoms at no distance have no shift to compare with the drive.
    """
    mass = _rubidium
    rotation = 2 * pi * quantity("100 Hz") / turn(1)
    density = vortex_density(mass, rotation)
    drive = _h * quantity("1 MHz")
    radius = quantity("3.67 um")
    return (
        rotation_sets_the_vortex_density.applies(density, mass, rotation)
        and not rotation_sets_the_vortex_density.applies(density, mass, 0 * rotation)
        and not rotation_sets_the_vortex_density.applies(density, 0 * mass, rotation)
        and the_blockade_radius_is_where_the_shift_matches_the_drive.applies(
            _RB_43S_C6, drive, radius
        )
        and not the_blockade_radius_is_where_the_shift_matches_the_drive.applies(
            _RB_43S_C6, 0 * drive, radius
        )
    )


# Dipolar gases (Lahaye, Menotti, Santos, Lewenstein and Pfau, Rep. Prog. Phys. 72, 126401
# (2009), arXiv:0905.0386). Atoms with a large magnetic moment also pull and push on each other
# as small magnets, in a way that depends on direction and reaches far. Its strength is a length,
# a_dd = C_dd m / (12 pi hbar^2), with C_dd = mu0 mu^2 for a magnetic moment mu (eqs. 2.1, 3.2),
# set against the scattering length a of the contact force: eps_dd = a_dd / a (eq. 3.3).
_LAHAYE = (
    "Lahaye, Menotti, Santos, Lewenstein and Pfau, The physics of dipolar bosonic quantum gases, "
    "Rep. Prog. Phys. 72, 126401 (2009), doi:10.1088/0034-4885/72/12/126401, arXiv:0905.0386"
)
_mu0 = _constants.vacuum_permeability
_bohr_magneton = _constants.elementary_charge * _hbar / (2 * use("particles").electron.mass)


def dipolar_length(moment, atom_mass):
    """How strongly two atoms with magnetic moment mu act on each other as magnets, as a length:
    a_dd = mu0 mu^2 m / (12 pi hbar^2) (Lahaye et al. 2009, eqs. 2.1 and 3.2)."""
    _in("J/T", moment=moment)
    _in("kg", atom_mass=atom_mass)
    _need(moment=moment, atom_mass=atom_mass)
    return _mu0 * moment**2 * atom_mass / (12 * pi * _hbar**2)


def sound_squared(density, coupling, ratio, angle, atom_mass):
    """The square of the speed of a long sound wave in a uniform dipolar condensate, moving at
    `angle` to the dipoles: n g (1 + eps_dd (3 cos^2 angle - 1)) / m (Lahaye et al. 2009,
    eq. 5.1 as k goes to zero, with C_dd / 3 = g eps_dd). Below zero, the wave grows instead."""
    return density * coupling * (1 + ratio * (3 * cos(angle) ** 2 - 1)) / atom_mass


def _two_lengths_above_zero(stable: bool, dipolar, scattering):
    """A uniform gas, with a dipolar length and a scattering length, both lengths above zero."""
    return _like(dipolar, "m") and _like(scattering, "m") and _above_zero(dipolar, scattering)


@law(when=_two_lengths_above_zero, source=_LAHAYE + ", section 3 and section 5.1")
def a_dipolar_gas_holds_together(stable: bool, dipolar, scattering):
    """A uniform dipolar condensate is `stable` exactly when its dipolar length is below its
    scattering length: eps_dd < 1.

    Sound along the dipoles always has a real speed, but across them the square of its speed is
    n g (1 - eps_dd) / m. Past eps_dd = 1 it is below zero, long waves grow, and the gas
    collapses. A trap changes this, since its shape decides which way the gas can squeeze, and
    the range leaves traps out.
    """
    return stable == (dipolar < scattering)


def _erfc(x):
    """1 - erf x, for any x from 0 up, as 1 - (2 / sqrt pi) times the area under e^(-t^2) from 0
    to x. The language's own erf stops at 1, and the roton needs x near 1.4."""
    calculus = use("calculus")
    area = calculus.integral(lambda t: calculus.exponential(-t * t), 0 * x, x, 8, 12)
    return 1 - 2 / sqrt(pi) * area


def slab_softening(wave_number):
    """How a slab of dipoles at right angles to it feels a ripple of wave number k, in units of
    one over the slab's Gaussian width l: V = 1 - (3/2) sqrt(pi / 2) k erfc(k / sqrt 2)
    e^(k^2 / 2) (Lahaye et al. 2009, eq. 5.15). It is 1 for long ripples, where the dipoles
    side by side push apart, and falls towards -1/2 for short ones, where they line up and
    pull."""
    k = wave_number
    return 1 - exact(3) / 2 * sqrt(pi / 2) * k * _erfc(k / sqrt(2)) * exp(k**2 / 2)


def slab_spectrum_squared(coupling, wave_number):
    """The square of the frequency of a ripple of wave number k in the slab, both in the units
    of the slab: k^4 / 4 + g V(k) k^2, with g = m C_dd n l / (4 pi hbar^2) (eq. 5.16). Its dip
    at k of about 2 is the roton."""
    k = wave_number
    return k**4 / 4 + coupling * slab_softening(k) * k**2


def _a_slab_and_a_ripple(unstable: bool, coupling, wave_number):
    """A slab of dipoles at right angles to it, with a coupling and a wave number above zero."""
    return _above_zero(coupling, wave_number)


@law(when=_a_slab_and_a_ripple, source=_LAHAYE + ", section 5.6, eqs. 5.15 and 5.16")
def the_roton_softens(unstable: bool, coupling, wave_number):
    """A ripple of wave number k in a slab of dipoles is `unstable` exactly when the square of
    its frequency is below zero: the roton instability (Santos, Shlyapnikov and Lewenstein).

    Long ripples are always stable here, since V is near 1. As the coupling grows the dip near
    k = 2 falls, and past a critical coupling it goes below zero and the slab breaks up into
    ripples. The source takes the slab as Gaussian across, with width l, which holds when the
    chemical potential is well below the trap's hbar omega; it warns that the instability lies
    beyond that, so the coupling where it sets in is a guide and not exact.
    """
    return unstable == (slab_spectrum_squared(coupling, wave_number) < 0)


@theorem
def rubidium_is_barely_dipolar_and_chromium_is_six_times_more():
    """With one Bohr magneton and 87 daltons, a_dd is 0.70 Bohr radii, the 0.7 a0 of Lahaye et
    al., Table 1. Chromium 52, with six, has 36 x 52 / 87 times as much: 15.1 a0. The table gives
    16 a0; the formula with today's constants gives 15.1, and with the table's scattering length of
    about 100 a0, eps_dd = 0.15, not 0.16. Either way the gas holds together."""
    a0 = _constants.bohr_radius_codata
    rubidium = dipolar_length(_bohr_magneton, _rubidium) / a0
    chromium52 = _isotopes.isotope(Cr, 52).mass
    chromium = dipolar_length(6 * _bohr_magneton, chromium52) / a0
    return (
        exact("0.65") < rubidium < exact("0.75")
        and exact(15) < chromium < exact("15.2")
        and agrees(chromium / rubidium, 36 * chromium52 / _rubidium)
        and a_dipolar_gas_holds_together(True, chromium * a0, 100 * a0)
    )


@theorem
def sound_across_the_dipoles_fails_past_eps_dd_of_one():
    """With n g / m = 1, sound along the dipoles has a speed squared of 1 + 2 eps_dd, and across
    them 1 - eps_dd. At eps_dd = 1/2 both are real; at 3/2 the one across is -1/2, and the law
    says the gas falls apart."""
    one = exact(1)
    along, across = exact(0), pi / 2
    length = quantity("1 nm")
    return (
        agrees(sound_squared(one, one, exact("1/2"), along, one), exact(2))
        and agrees(sound_squared(one, one, exact("1/2"), across, one), exact("1/2"))
        and agrees(sound_squared(one, one, exact("3/2"), along, one), exact(4))
        and agrees(sound_squared(one, one, exact("3/2"), across, one), exact("-1/2"))
        and a_dipolar_gas_holds_together(True, length / 2, length)
        and a_dipolar_gas_holds_together(False, 3 * length / 2, length)
    )


@theorem
def the_area_under_the_bell_agrees_with_erf():
    """Where the language's erf works, at 1/2 and at 1, 1 minus it is the area found here."""
    return all(agrees(_erfc(x), 1 - erf(x)) for x in (exact("1/2"), exact(1)))


@theorem
def a_slab_of_dipoles_breaks_up_at_its_roton():
    """V is 1 for the longest ripples and -0.26 at k = 2. With a coupling of 2 the ripple at
    k = 2 has a frequency squared of 1.9 and is stable; with 5 it is -1.3 and grows, while at
    k = 1/2 it is still stable."""
    k = exact(2)
    return (
        agrees(slab_softening(exact(0)), exact(1))
        and exact("-0.27") < slab_softening(k) < exact("-0.26")
        and the_roton_softens(False, exact(2), k)
        and the_roton_softens(True, exact(5), k)
        and the_roton_softens(False, exact(5), exact("1/2"))
    )


@theorem
def a_gas_needs_two_lengths_and_a_slab_a_ripple():
    """The laws apply to two lengths above zero, and to a coupling and a ripple above zero; a
    scattering length of zero, a pure number, or a ripple of no length are outside them."""
    length = quantity("1 nm")
    return (
        a_dipolar_gas_holds_together.applies(True, length, length)
        and not a_dipolar_gas_holds_together.applies(True, length, 0 * length)
        and not a_dipolar_gas_holds_together.applies(True, exact(1), length)
        and the_roton_softens.applies(True, exact(5), exact(2))
        and not the_roton_softens.applies(True, exact(5), exact(0))
    )
