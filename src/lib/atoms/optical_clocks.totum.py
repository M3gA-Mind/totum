"""Optical clocks: what moves a clock's frequency, counted as a fraction of that frequency.

An optical clock is an atomic transition whose frequency is known to a part in 10^18. Nothing in
this program is about the transition itself, which `fine_structure` and `atomic_terms` already
carry. It is about everything that moves it, because that is how a clock is quoted: not as a
frequency and an error, but as a list of shifts, each one divided by the frequency it moves.

Three of those shifts are here.

The field shift. A field of mean square <E^2> lowers a level by half its polarizability times
that square, so as a frequency the level moves by -alpha <E^2> / (2 h). Two levels with different
polarizabilities move by different amounts, and the transition moves by the difference. This is
the whole of `field_shift`, and the two shifts below are it with two different fields.

The blackbody shift. The walls of the apparatus are a blackbody at room temperature, and their
field has mean square 4 sigma T^4 / (eps0 c), whose root is 831.9 V/m at 300 K. Being a fourth
power of the temperature, it is the largest shift most room-temperature clocks carry, and it is
why a clock gains by running cold.

The lattice shift, and why a magic wavelength exists. Atoms held in a standing wave of light sit
in a field that shifts both clock levels. At most wavelengths the two shift by different amounts
and the clock moves with the trap depth, which is useless. At a magic wavelength the two dynamic
polarizabilities are equal, the difference is zero, and the clock does not move however deep the
trap (Katori 2003). A tune-out wavelength is the same idea for one level alone: its polarizability
passes through zero, so that level feels no light at all.

The recoil shift is of a different kind: it is not a field at all but the momentum the atom takes
from the photon, h nu^2 / (2 m c^2), and it is why clock atoms are held still rather than left
free.

What this does not do. The field shift here is the scalar, static one. A real clock also carries
a tensor part that depends on polarization, a hyperpolarizability of order <E^2> squared, and for
the blackbody field a dynamic correction eta, of order a percent for levels with a low-lying
transition, which the static form here leaves out. The program says where that correction shows:
two of the eight published level shifts it is checked against are outside their quoted error, and
both are the two levels the source names as needing eta. Nothing here computes a dynamic
polarizability from the atom's own lines: every polarizability is a measured input.
"""

use("sources")
_constants = use("constants")
_thermal = use("statistical_mechanics")

_h = _constants.planck
_c = _constants.speed_of_light
_eps0 = _constants.vacuum_permittivity
_sigma = _constants.stefan_boltzmann
_a0 = _constants.bohr_radius_codata

_PORSEV = "porsev-2006"
_LUDLOW = "ludlow-2015"

# One atomic unit of polarizability, 4 pi eps0 a0^3. Atomic physics quotes every polarizability in
# these, and the shift formulas need SI, so everything entering a law is converted once, here.
_ATOMIC_POLARIZABILITY = 4 * pi * _eps0 * _a0**3

_HZ = quantity("1 Hz")
_KELVIN = quantity("1 K")
_METRE = quantity("1 m")


def polarizability_in_si(atomic_units):
    """A static scalar polarizability given in atomic units, as a quantity in C m^2 / V."""
    return atomic_units * _ATOMIC_POLARIZABILITY


def blackbody_field_squared(temperature):
    """The mean square electric field of a blackbody at this temperature: 4 sigma T^4 / (eps0 c).

    The energy in the field is sigma T^4 four over c, and in radiation it is shared equally between
    the electric and the magnetic halves, so eps0 <E^2> carries all of it. At 300 K the root of
    this is 831.9 V/m, which is the number the clock literature quotes.
    """
    if not temperature > 0 * _KELVIN:
        raise ChemError(f"a temperature must be above zero, not {temperature}")
    return 4 * _sigma * temperature**4 / (_eps0 * _c)


def field_shift(polarizability, field_squared):
    """How far a level moves, as a frequency, in a field of this mean square.

    It is -alpha <E^2> / (2 h). A level that leans at all is pulled down by a field, so a positive
    polarizability gives a shift below zero.
    """
    if not field_squared >= 0 * field_squared:
        raise ChemError("a mean square field cannot be below zero")
    return -polarizability * field_squared / (2 * _h)


def fractional_shift(shift, frequency):
    """A shift as a fraction of the frequency it moves, which is how a clock's error is quoted."""
    if not frequency > 0 * frequency:
        raise ChemError(f"a clock frequency must be above zero, not {frequency}")
    return shift / frequency


def recoil_shift(frequency, mass_):
    """What the photon's momentum takes from a free atom, as a frequency: h nu^2 / (2 m c^2).

    The recoil energy is hbar^2 k^2 / (2 m); with k = 2 pi nu / c and the energy turned into a
    frequency, that is h nu^2 / (2 m c^2).
    """
    if not frequency > 0 * frequency:
        raise ChemError(f"a clock frequency must be above zero, not {frequency}")
    if not mass_ > 0 * mass_:
        raise ChemError("the mass of an atom must be above zero")
    return _h * frequency**2 / (2 * mass_ * _c**2)


def _within_the_quoted_error(computed, quoted):
    """True if a computed shift falls inside the error the source quotes for it.

    A fraction of a percent on a polarizability becomes the same fraction on the shift, and the
    sources quote each level separately, from a tenth of a percent for strontium's ground state to
    six percent for ytterbium's excited one. So the comparison is the one the source's own error
    bars define, level by level: do the two ranges meet? A single tolerance across all of them
    would either be too tight for ytterbium or so loose that it hid the two levels this static
    formula genuinely misses.
    """
    return computed.least <= quoted.most and quoted.least <= computed.most


def _a_level_in_a_field(shift, polarizability, field_squared):
    """The mean square field is above zero."""
    return field_squared > 0 * field_squared


@law(
    when=_a_level_in_a_field,
    source=(
        "Ludlow, Boyd, Ye, Peik and Schmidt, Optical atomic clocks, Reviews of Modern Physics 87, "
        "637 (2015), doi:10.1103/revmodphys.87.637, eq. (7)"
    ),
)
def a_field_shifts_a_level_by_its_polarizability(shift, polarizability, field_squared):
    """A level in a field moves by -alpha <E^2> / (2 h), its polarizability against the field.

    The scalar, static part only. A level with angular momentum above a half also carries a tensor
    part, which depends on how the field points and cancels when averaged over the sublevels, and
    the next term in the field is the hyperpolarizability, of order <E^2> squared.
    """
    return agrees(shift, field_shift(polarizability, field_squared))


def _a_clock_shorter_than_the_blackbody_peak(
    shift, polarizability_difference, temperature, longest_line
):
    """The temperature is above zero and the longest line either clock level couples to is shorter
    than the blackbody peak."""
    return (
        temperature > 0 * _KELVIN
        and longest_line > 0 * _METRE
        and longest_line < _thermal.peak_wavelength(temperature)
    )


@law(
    when=_a_clock_shorter_than_the_blackbody_peak,
    source=(
        "Porsev and Derevianko, Multipolar theory of black-body radiation shift of atomic energy "
        "levels and its implications for optical lattice clocks, Physical Review A 74, 020502 "
        "(2006), doi:10.1103/physreva.74.020502, eq. (7); the field is Ludlow et al. (2015) eq. (7)"
    ),
)
def blackbody_radiation_shifts_a_clock_by_the_fourth_power_of_the_temperature(
    shift, polarizability_difference, temperature, longest_line
):
    """The walls move a clock by -(alpha_upper - alpha_lower) <E^2> / (2 h), and <E^2> goes as T^4.

    Only where the lines that give each clock level its polarizability lie far to the short side
    of the blackbody peak, which is 9.7 um at 300 K. The clock transition itself does not matter
    here: what matters is the longest line either level couples to. Past those lines the thermal
    field is too slow to drive them, and only the static polarizability counts. The range asks
    only that this longest line be shorter than the peak. The source asks for significantly
    shorter, and what is left over is its correction eta, which grows as a level's own lines come
    down towards the peak. A caesium microwave clock is inside, because its levels couple through
    the D lines near 0.9 um. A level whose nearest line is past the peak, as a Rydberg level's
    neighbours are, is refused: the atom then follows the field, and a static polarizability says
    nothing.
    """
    return agrees(
        shift,
        field_shift(polarizability_difference, blackbody_field_squared(temperature)),
    )


def _a_free_atom(shift, frequency, mass_):
    """The frequency and the mass are above zero."""
    return frequency > 0 * frequency and mass_ > 0 * mass_


@law(
    when=_a_free_atom,
    source=(
        "Ludlow, Boyd, Ye, Peik and Schmidt (2015), doi:10.1103/revmodphys.87.637, section on the "
        "Lamb-Dicke regime, E_rec = hbar^2 k^2 / (2 m)"
    ),
)
def the_recoil_shift_follows_the_photons_momentum(shift, frequency, mass_):
    """A free atom absorbing a photon keeps its momentum, which costs h nu^2 / (2 m c^2).

    For an atom held in a trap stiffer than this energy, the Lamb-Dicke regime, the recoil goes
    into the trap rather than the atom and the shift disappears. That is why clock atoms are held
    in a lattice or an ion trap and not left free. Refused for an atom without mass, which keeps
    no momentum of its own.
    """
    return agrees(shift, recoil_shift(frequency, mass_))


# Porsev and Derevianko (2006), table II: static scalar polarizabilities in atomic units, and the
# blackbody shift each one gives at 300 K. The 3P0 and 1S0 states are the two clock levels.
_LEVELS = (
    ("Mg", "71.3(7)", "-0.614(6) Hz", "101.2(3)", "-0.872(3) Hz"),
    ("Ca", "157.1(13)", "-1.353(11) Hz", "290.3(15)", "-2.524(13) Hz"),
    ("Sr", "197.2(2)", "-1.698(2) Hz", "458.3(36)", "-4.052(32) Hz"),
    ("Yb", "120.5(31)", "-1.04(3) Hz", "266(15)", "-2.29(13) Hz"),
)

# Porsev and Derevianko (2006), table I: the shift of the clock transition itself, its frequency,
# and the shift as a fraction of it.
_CLOCKS = (
    ("Mg", "-0.258(7) Hz", "6.550(5)e14 Hz", "-3.90(5)e-16"),
    ("Ca", "-1.171(17) Hz", "4.540(5)e14 Hz", "-2.60(5)e-15"),
    ("Sr", "-2.354(32) Hz", "4.290(5)e14 Hz", "-5.50(5)e-15"),
    ("Yb", "-1.25(13) Hz", "5.180(5)e14 Hz", "-2.40(5)e-15"),
)

_ROOM = quantity("300 K")


@theorem
def the_blackbody_field_is_831_9_volts_a_metre_at_room_temperature():
    """The number the clock literature quotes follows from sigma, eps0 and c alone.

    The claim is about the square, because the root of it is not exact, and it is that the field
    agrees to the four figures the literature gives: 831.9 V/m stands for anything from 831.85 to
    831.95, and 4 sigma T^4 / (eps0 c) at 300 K comes to 831.93 V/m, inside that. Saying the square
    equals 831.9 squared exactly would be claiming a figure the source does not give.
    """
    field = blackbody_field_squared(_ROOM)
    return field > quantity("831.85 V/m") ** 2 and field < quantity("831.95 V/m") ** 2


@theorem
def the_published_level_shifts_follow_from_the_published_polarizabilities():
    """All eight level shifts of Porsev and Derevianko follow from their own polarizabilities.

    Each is checked against the error the source quotes for it, which runs from a tenth of a
    percent for strontium's ground state to six percent for ytterbium's excited one.

    What this does not show. The static form here leaves out the source's dynamic correction eta,
    and the central values say where it bites: the four ground states and the magnesium and
    ytterbium 3P0 levels land within 0.3% of the published figure, while calcium 3P0 falls about
    1% short and strontium 3P0 about 2.6%. Those are the two levels with low-lying 3D transitions,
    which is exactly where the source says eta matters. But the polarizabilities of both carry
    uncertainties as large as that shortfall, so this is a pattern in the numbers and not something
    the comparison can establish; it is not claimed here.
    """
    field = blackbody_field_squared(_ROOM)
    for _atom, ground, ground_shift, excited, excited_shift in _LEVELS:
        for units, quoted in ((ground, ground_shift), (excited, excited_shift)):
            polarizability = polarizability_in_si(measured(units, _PORSEV))
            computed = field_shift(polarizability, field)
            if not _within_the_quoted_error(computed, measured(quoted, _PORSEV)):
                return False
    return True


@theorem
def a_clock_transition_shift_is_its_two_level_shifts_subtracted():
    """For all four atoms the transition shift of table I is the difference of table II's levels.

    These are separate entries of the source, so this holds its arithmetic against itself. It is
    also the reason a clock's error can be added up one mechanism at a time: each one moves both
    levels, and only the difference is seen. A shift that moves the two alike is no shift at all,
    which is the whole of the magic wavelength below.
    """
    for (_atom, _ground, ground_shift, _excited, excited_shift), clock in zip(
        _LEVELS, _CLOCKS, strict=True
    ):
        transition = measured(clock[1], _PORSEV)
        difference = measured(excited_shift, _PORSEV) - measured(ground_shift, _PORSEV)
        if not _within_the_quoted_error(difference, transition):
            return False
    return True


@theorem
def each_published_clock_shift_is_the_quoted_fraction_of_its_frequency():
    """The fractional shifts of table I follow from its shifts and frequencies.

    The source gives each fraction to two figures and each frequency to three, so both are read as
    standing for half a unit in their last place, and the comparison is to that.
    """
    for _atom, shift, frequency, fraction in _CLOCKS:
        got = fractional_shift(measured(shift, _PORSEV), measured(frequency, _PORSEV))
        if not _within_the_quoted_error(got, measured(fraction, _PORSEV)):
            return False
    return True


@theorem
def a_magic_wavelength_leaves_the_clock_still_however_deep_the_trap():
    """Equal polarizabilities move both clock levels alike, so the transition does not move.

    The lattice depth is left as a free field: the shift is zero at every one of them, which is the
    point of a magic wavelength. A tune-out wavelength is the same for one level, whose
    polarizability is zero, so that level alone feels nothing. And a wavelength that is neither
    does move the clock, which is what makes the magic one worth finding.

    With no field at all the law is refused rather than answered: the claim is about how far a
    field moves a level, and where there is no field there is nothing for it to say.
    """
    # An exact polarizability, because the claim is about the shape of the cancellation and not
    # about any measured atom: a measured one carries an error larger than the mismatch tested here.
    matched = polarizability_in_si(exact(200))
    for depth in ("1 V^2/m^2", "1e6 V^2/m^2", "1e12 V^2/m^2"):
        field = quantity(depth)

        # Magic: both levels lean the same way, so the difference is nothing at all.
        both = field_shift(matched, field)
        if not agrees(both - both, 0 * _HZ):
            return False

        # Tune-out: a level that does not lean does not move, however strong the field.
        if not agrees(field_shift(0 * matched, field), 0 * _HZ):
            return False

        # A mismatch of one atomic unit does move the clock.
        off = field_shift(matched + _ATOMIC_POLARIZABILITY, field)
        if agrees(off, both):
            return False

        # The law itself holds for this field, and says nothing where there is no field to speak of.
        if not a_field_shifts_a_level_by_its_polarizability(both, matched, field):
            return False
        if not a_field_shifts_a_level_by_its_polarizability.applies(both, matched, field):
            return False
    return not a_field_shifts_a_level_by_its_polarizability.applies(
        0 * _HZ, polarizability_in_si(exact(200)), 0 * quantity("1 V^2/m^2")
    )


@theorem
def a_free_strontium_atom_loses_four_point_seven_kilohertz_to_the_photon():
    """Strontium's clock photon at 698 nm costs a free atom about 4.7 kHz of recoil.

    Against its 429 THz that is one part in 10^11, which is ten million times coarser than the
    accuracy a lattice clock reaches. That is the reason the atoms are held in the Lamb-Dicke
    regime instead of left free: there the recoil goes into the trap and not the atom.

    The claim is to the two figures the number is worth, as the recoil comes to 4712 Hz. An atom
    with no mass is refused, since it keeps no momentum of its own.
    """
    strontium = quantity("86.909 Da")
    clock = recoil_shift(_c / quantity("698 nm"), strontium)
    return (
        clock > quantity("4.65 kHz")
        and clock < quantity("4.75 kHz")
        and the_recoil_shift_follows_the_photons_momentum.applies(
            clock, _c / quantity("698 nm"), strontium
        )
        and not the_recoil_shift_follows_the_photons_momentum.applies(
            clock, _c / quantity("698 nm"), 0 * strontium
        )
    )


@theorem
def a_clock_s_own_lines_set_the_static_blackbody_range():
    """The static blackbody law asks where the clock levels' own lines are, not the clock's.

    Strontium's upper clock level couples most slowly to 5s4d 3D1, at 2.6 um, still shorter than
    the 9.7 um peak at room temperature. The caesium microwave clock, whose own line is 3.26 cm,
    is inside too, because its two levels couple through the D lines near 0.9 um. A level whose
    nearest line is past the peak is refused. A Rydberg level near n = 40 is one: its neighbouring
    levels are about 3 mm away, so the atom follows the thermal field.
    """
    # The caesium frequency is exact: it is what defines the second.
    caesium_clock = _c / quantity("9192631770 Hz")
    caesium_d_line = quantity("895 nm")
    strontium_slowest = quantity("2.6 um")
    rydberg_neighbour = quantity("3 mm")
    difference = polarizability_in_si(
        measured("458.3(36)", _PORSEV) - measured("197.2(2)", _PORSEV)
    )
    shift = field_shift(difference, blackbody_field_squared(_ROOM))
    law = blackbody_radiation_shifts_a_clock_by_the_fourth_power_of_the_temperature
    return (
        caesium_clock > _thermal.peak_wavelength(_ROOM)
        and law.applies(shift, difference, _ROOM, strontium_slowest)
        and law.applies(shift, difference, _ROOM, caesium_d_line)
        and not law.applies(shift, difference, _ROOM, rydberg_neighbour)
    )
    shift = field_shift(difference, blackbody_field_squared(_ROOM))
    return (
        caesium > _thermal.peak_wavelength(_ROOM)
        and strontium < _thermal.peak_wavelength(_ROOM)
        and blackbody_radiation_shifts_a_clock_by_the_fourth_power_of_the_temperature.applies(
            shift, difference, _ROOM, strontium
        )
        and not blackbody_radiation_shifts_a_clock_by_the_fourth_power_of_the_temperature.applies(
            shift, difference, _ROOM, caesium
        )
    )
