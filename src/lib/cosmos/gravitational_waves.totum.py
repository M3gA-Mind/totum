"""Ripples of gravity, made by masses that circle each other.

A changing arrangement of mass sends out waves at the speed of light. They carry energy away,
so the two masses come closer and circle faster, until they merge. The formulas here are for
masses that move slowly compared with light (Einstein 1918; Peters and Mathews 1963).
"""

from totum.numbers.units import middle

use("sources")

_calculus = use("calculus")
_constants = use("constants")
_c, _gravity = _constants.speed_of_light, _constants.gravitational
_einstein = use("einstein_equations")
_expansion = use("expansion")
_orbits = use("orbits")
_stars = use("stars")

# The Sun's mass, a year of 365.25 days, and where the measurements come from.
solar_mass = _stars.solar_mass
_year = quantity("1 yr")
_HULSE = "weisberg-huang-2016"


def power_from_shape(shape, at):
    """The power of the waves from the third slopes of the masses' arrangement.

    `shape` gives the six sums of mass times position times position, xx, yy, zz, xy, xz, and
    yz, as functions of time with three derivatives. This is the leading power for an isolated,
    slow source in weak gravity. Those physical conditions cannot be checked from the six moments
    alone. The part that is the same in all directions sends out nothing.

    For the conservation argument against mass monopole and dipole radiation, see
    `linear_gravity.source_mass_and_dipole_divergence_identities`.
    `linear_gravity.source_tensor_virial_divergence_identity` relates the second mass moment
    to the stress integral. The power formula is taken from Maggiore, Gravitational Waves,
    vol. 1, §3.3, following Einstein (1918). The retarded field and its energy flux are
    additional steps in the derivation and are outside these checks.
    """
    # The arrangement, with its first three slopes in time, at this moment.
    moving = shape(_calculus.variables(at, order=3)[0])
    xx, yy, zz, xy, xz, yz = (_calculus.derivative(m, 0, 0, 0) for m in moving)

    # Take out the part that is the same in all directions, and add up the
    # squares of what is left.
    middle = (xx + yy + zz) / 3
    squares = (xx - middle) ** 2 + (yy - middle) ** 2 + (zz - middle) ** 2
    squares = squares + 2 * (xy**2 + xz**2 + yz**2)

    # The power is G / (5 c^5) times that sum.
    return _gravity * squares.value / (5 * _c**5)


def circle_power(mass_a, mass_b, distance):
    """The power of the waves from two masses on circles."""
    both = mass_a**2 * mass_b**2 * (mass_a + mass_b)
    return 32 * _gravity**4 * both / (5 * _c**5 * distance**5)


def stretch_gain(eccentricity):
    """How much more a long thin orbit sends out than a circle of the same length."""
    e = eccentricity
    return (1 + 73 * e**2 / 24 + 37 * e**4 / 96) / sqrt(1 - e**2) ** 7


def chirp_mass(mass_a, mass_b):
    """The one mix of two masses that sets how fast the pitch rises."""
    return (
        # (m1 m2)^(3/5) / (m1 + m2)^(1/5), in suns, by way of logarithms.
        exp((3 * log(mass_a * mass_b / solar_mass**2) - log((mass_a + mass_b) / solar_mass)) / 5)
        * solar_mass
    )


def _power(x, top, bottom):
    """x to the power top / bottom."""
    return exp(log(x) * top / bottom)


def pitch_rise(chirp, frequency):
    """How fast the frequency of the waves grows."""
    # G M f / c^3, a plain number that grows as the pair closes in.
    size = _gravity * chirp / _c**3 * frequency
    return 96 * frequency**2 / 5 * _power(pi, 8, 3) * _power(size, 5, 3)


def time_left(chirp, frequency):
    """The time from this frequency until the two meet, if the formula held to the end."""
    size = _gravity * chirp / _c**3 * frequency
    return 5 / (256 * frequency) / _power(pi, 8, 3) / _power(size, 5, 3)


def stretch(chirp, frequency, distance):
    """By what share a length changes, seen face-on, at this distance (the strain)."""
    size = _gravity * chirp / _c**3 * frequency * pi
    return 4 * _gravity * chirp / (_c**2 * distance) * _power(size, 2, 3)


def _slow(change, mass_a, mass_b, period, eccentricity):
    """The masses move slowly: one orbit takes over 10,000 times G M / c^3.

    Kepler's law then keeps their speed below 9% of the speed of light.
    """
    return _c**3 * period > 10**4 * _gravity * (mass_a + mass_b)


@law(
    when=_slow,
    source=(
        "Peters, Gravitational Radiation and the Motion of Two Point Masses (1964), "
        "doi:10.1103/PhysRev.136.B1224"
    ),
)
def orbits_shrink(change, mass_a, mass_b, period, eccentricity):
    """Check the decrease in orbital period per unit time from the radiated power.

    Peters's leading quadrupole prediction assumes a bound binary in weak gravity with slow
    motion throughout the orbit. The period guard requires one orbit to take over 10,000 times
    G M / c^3. The source-moment identities
    `linear_gravity.source_mass_and_dipole_divergence_identities` explain why the mass monopole
    and dipole give no radiation. `linear_gravity.source_tensor_virial_divergence_identity`
    relates the second mass moment to the stress integral. The orbital decay law takes
    the radiated power and orbital energy balance as inputs to the prediction.
    """
    chirp = chirp_mass(mass_a, mass_b)

    # The waves have twice the pitch of the orbit, 2 / period.
    rise = pitch_rise(chirp, 2 / period) * stretch_gain(eccentricity)

    # As the pitch 2 / P rises, the period falls by P^2 / 2 times as much.
    expected = -rise * period**2 / 2
    return abs(change / expected - 1) < exact("0.015")


@theorem
def two_circling_masses_send_out_the_known_power():
    """Found from the slopes themselves, at any moment, for two masses one light-second apart."""
    # Two suns and one, a light-second apart, circling at this pace.
    a, b, apart = 2 * solar_mass, solar_mass, _c * quantity("1 s")
    rate = sqrt(_gravity * (a + b) / apart**3)

    # The reduced mass times the distance squared.
    size = a * b / (a + b) * apart**2

    def shape(time):
        """The six sums at this time, as the pair circles in the x-y plane."""
        x, y = _calculus.cosine(rate * time), _calculus.sine(rate * time)
        return size * x**2, size * y**2, 0 * size * x, size * x * y, 0 * size * x, 0 * size * x

    expected = circle_power(a, b, apart)
    return all(agrees(power_from_shape(shape, quantity(t)) / expected, 1) for t in ("1 s", "17 s"))


@theorem
def a_star_that_only_pulses_sends_out_nothing():
    """The quadrupole power of a round shape vanishes when its only change is in size."""

    def shape(time):
        """The six sums of a round body that swells as time^4."""
        size = solar_mass * quantity("1 m^2 s^-4") * time**4
        return size, size, size, 0 * size, 0 * size, 0 * size

    return agrees(power_from_shape(shape, quantity("3 s")), quantity("0 W"))


@theorem
def waves_come_at_twice_the_pace_of_the_orbit():
    """Half a turn brings two equal masses to where the other one was."""
    turn = exact("1/3")

    # The xx sum at an angle, and half a turn later.
    xx, later = cos(turn) ** 2, cos(turn + pi) ** 2
    return agrees(xx, later) and agrees(xx, (1 + cos(2 * turn)) / 2)


@theorem
def thin_orbits_send_out_more():
    """Added up over one turn of the orbit, for e = 0.617, the gain is 11.86."""
    e = exact("0.617")

    def part(angle):
        """What the orbit sends out at this angle, before the average."""
        near = 1 + e * _calculus.cosine(angle)
        return near**2 * (12 * near**2 + e**2 * _calculus.sine(angle) ** 2)

    # The average over half a turn, which is that over a whole one.
    average = _calculus.integral(part, exact(0), pi, 6) / pi
    gain = average / (12 * sqrt(1 - e**2) ** 7)
    return agrees(gain, stretch_gain(e)) and exact("11.8") < gain < exact("11.9")


_hulse_period = measured("0.322997448918(3) day", _HULSE)


@theorem
def a_pair_of_neutron_stars_loses_the_right_energy():
    """The pulsar that Hulse and Taylor found in 1974. Its orbit of 7.75 h shrinks as it should.

    Measured over 30 years: -2.398(4)e-12, after the pull of our galaxy is taken out.
    """
    seen = measured("-2.398(4)e-12", "weisberg-huang-2016")

    # The masses of the two neutron stars, and the period of their orbit.
    a, b = (measured(m, _HULSE) * solar_mass for m in ("1.438(1)", "1.390(1)"))
    return orbits_shrink(seen, a, b, _hulse_period, measured("0.6171340(4)", _HULSE))


@theorem
def the_last_moments_of_a_merger_are_outside_the_rule():
    """Two holes of 30 suns, circling ten times a second, move at a quarter of light speed."""
    each, period = 30 * solar_mass, quantity("0.1 s")

    # The speed of one around the other, as a share of light, by Kepler.
    share_of_light = _power(2 * pi * _gravity * 2 * each / (_c**3 * period), 1, 3)
    return not orbits_shrink.applies(exact(0), each, each, period, exact(0)) and (
        exact("0.26") < share_of_light < exact("0.27")
    )


@theorem
def that_orbit_shrinks_by_three_and_a_half_metres_a_year():
    """Kepler turns the change in time into one in size: 2/3 as large a share."""
    period = middle(_hulse_period)

    # Both neutron stars together, 2.828 suns, and the size of their orbit by
    # Kepler's third law.
    pull = _gravity * exact("2.828") * solar_mass
    cubed = pull * (period / (2 * pi)) ** 2
    size = _power(cubed / quantity("1 m^3"), 1, 3) * quantity("1 m")

    # A share of the period lost each second is 2/3 that share of the size.
    yearly = size * exact(2) / 3 * exact("2.398e-12") * _year / period
    return quantity("3.4 m") < yearly < quantity("3.6 m")


@theorem
def the_first_waves_came_from_black_holes():
    """GW150914 rose from 35 Hz to 250 Hz in a fifth of a second.

    The pitch gives a chirp mass of 30 suns, so the two weigh at least 70 together. Two bodies
    that still circle at 75 turns a second must then be closer than 350 km, and only black
    holes are that small.
    """
    # The chirp mass and the total mass of GW150914.
    chirp = exact("30.4") * solar_mass
    both = exact("70.6") * solar_mass
    left = time_left(chirp, quantity("35 Hz"))

    # The orbit goes round at half the pitch of 150 Hz: pi times it as an angle.
    turn = pi * quantity("150 Hz")

    # Kepler's third law gives how far apart they are, and `edge` is twice the
    # Schwarzschild radius of the two.
    apart = _power(_gravity * both / turn**2 / quantity("1 m^3"), 1, 3) * quantity("1 m")
    edge = 2 * _gravity * both / _c**2
    return quantity("0.15 s") < left < quantity("0.25 s") and edge < apart < 2 * edge


@theorem
def they_shook_the_earth_by_less_than_a_proton():
    """The waves changed the 4 km arms of the detector by about 4e-18 m."""
    distance = 410 * _expansion.megaparsec
    share = stretch(exact("30.4") * solar_mass, quantity("150 Hz"), distance)
    moved = share * quantity("4 km")
    return exact("0.5e-21") < share < exact("2.5e-21") and moved < quantity("1e-17 m")


@theorem
def three_suns_of_energy_went_out():
    """36 and 29 suns made 62. At its peak it gave 3.5e49 W, over 1e22 times the sun's light."""
    lost = measured("3.0(3)", "abbott-2016") * solar_mass * _c**2
    peak = quantity("3.5e49 W")
    return (
        quantity("5e47 J") > lost / 2
        and lost > quantity("3e47 J")
        and (peak / _stars.sun.brightness > 10**22)
    )


@theorem
def neutron_stars_sang_for_minutes():
    """GW170817 had a chirp mass of 1.1977 suns, and took about 100 s from 24 Hz."""
    left = time_left(exact("1.1977") * solar_mass, quantity("24 Hz"))
    return quantity("95 s") < left < quantity("115 s")


@theorem
def gravity_moves_at_the_speed_of_light():
    """Its light came 1.74 s after the waves, from 130 million light-years away.

    Even if all of the delay were due to the way, the speeds would agree to a part in 1e15.
    """
    # The time that light takes to cross 40 megaparsecs.
    way = 40 * _expansion.megaparsec / _c
    return quantity("1.74 s") / way < exact("1e-15")


@theorem
def the_earth_sends_out_200_watts():
    """At that rate its orbit lasts 1e23 years."""
    orbit = _orbits.earth_orbit.half_length

    # The Earth's mass, its power in waves, and the energy that binds its orbit.
    earth = _orbits.earth.pull / _gravity
    power = circle_power(solar_mass, earth, orbit)
    energy = _gravity * solar_mass * earth / (2 * orbit)
    return quantity("190 W") < power < quantity("200 W") and (
        energy / power / 4 > exact("1e23") * _year
    )


@theorem
def weak_waves_are_the_limit_of_exact_ones():
    """The exact wave of `einstein_equations` pulls apart by the second slope of the stretch."""
    # The exact wave, with a shape that grows in step with time.
    far = _einstein.Curvature(_einstein.wave(lambda u: u), (3, 1, 1, 1))
    return far.riemann[1][0][1][0] == -far.riemann[2][0][2][0] and _einstein.empty_space(far)


# A background of waves from many sources, or from the early universe, is told by how its energy
# spreads over frequency. Maggiore, Gravitational wave experiments and early universe cosmology,
# Phys. Rep. 331, 283 (2000), doi:10.1016/S0370-1573(99)00102-7, arXiv:gr-qc/9909001, section 2.
_MAGGIORE = (
    "Maggiore, Gravitational wave experiments and early universe cosmology, Phys. Rep. 331, "
    "283 (2000), doi:10.1016/S0370-1573(99)00102-7, section 2.1, equations 16 and 17"
)
_PLAIN = pi.dimension  # the dimension of a number with no unit


def _plain(x):
    """Whether `x` is a number with no unit."""
    whole = isinstance(x, int | type(exact(1))) and not isinstance(x, bool)
    return whole or (isinstance(x, Quantity) and x.dimension == _PLAIN)


def _per_second(x):
    """Whether `x` is a rate, such as a frequency in Hz or an expansion rate."""
    return isinstance(x, Quantity) and x.dimension == quantity("1 s^-1").dimension


def _check_background(frequency, strain, rate=None):
    """Refuse a frequency or a rate that is not per time, or a strain that is not a plain number."""
    if not _per_second(frequency):
        raise ChemError(f"the frequency must be a quantity in Hz or its kind: it is {frequency!r}")
    if rate is not None and not _per_second(rate):
        raise ChemError(f"the expansion rate must be a quantity per time: it is {rate!r}")
    if not _plain(strain):
        raise ChemError(f"the characteristic strain must be a plain number: it is {strain!r}")


def background_energy_per_log_frequency(frequency, strain):
    """d rho_gw / d ln f = pi f^2 h_c^2 / (4 G), as a mass density, Maggiore's equation 16.

    It follows from the energy of the waves, the time average of the square of their rate of
    stretch over 32 pi G, spread over frequency with `strain` the characteristic strain h_c(f).
    """
    _check_background(frequency, strain)
    return pi * frequency**2 * strain**2 / (4 * _gravity)


def background_share(frequency, strain, rate):
    """Omega_gw(f): the energy per unit of ln f over the critical density for the expansion rate.

    The critical density is `expansion.critical_density`, 3 H0^2 / (8 pi G).
    """
    _check_background(frequency, strain, rate)
    if not (frequency > 0 * frequency and rate > 0 * rate):
        raise ChemError("the frequency and the expansion rate must be above zero")
    energy = background_energy_per_log_frequency(frequency, strain)
    return energy / _expansion.critical_density(rate)


def strain_squared_from_spectral_density(frequency, density):
    """h_c(f)^2 = 2 f S_h(f), from the one-sided spectral density of the strain, equation 12."""
    if not _per_second(frequency) or not frequency > 0 * frequency:
        raise ChemError(f"the frequency must be a quantity in Hz above zero: it is {frequency!r}")
    if not (isinstance(density, Quantity) and density.dimension == quantity("1 s").dimension):
        raise ChemError(f"the spectral density must be a quantity in Hz^-1: it is {density!r}")
    return 2 * frequency * density


def _a_background(share, frequency, strain, rate):
    """The frequency and the expansion rate are above zero, and the share and the strain are
    not below zero."""
    _check_background(frequency, strain, rate)
    if not _plain(share):
        raise ChemError(f"the share must be a plain number: it is {share!r}")
    return frequency > 0 * frequency and rate > 0 * rate and share >= 0 and strain >= 0


@law(when=_a_background, source=_MAGGIORE)
def background_spectrum(share, frequency, strain, rate):
    """Omega_gw(f) = 2 pi^2 f^2 h_c(f)^2 / (3 H0^2): the share of the critical density in waves
    per unit of ln f, from the characteristic strain.

    `share` is Omega_gw(f), `frequency` f, `strain` h_c(f), and `rate` the Hubble rate H0. It
    holds for a background that is the same in every direction, steady and unpolarised, with
    wavelengths short enough that its energy can be averaged over several of them.
    """
    return agrees(share, 2 * pi**2 * frequency**2 * strain**2 / (3 * rate**2))


@theorem
def a_share_of_one_at_one_hertz_strains_space_by_1_263e_minus_18():
    """Maggiore's equation 19: h_c(f) ~ 1.263e-18 (1 Hz / f) sqrt(h0^2 Omega_gw(f)), with
    H0 = h0 x 100 km/s/Mpc. So at 1 Hz, with h0 = 1 and a share of 1, h_c^2 is (1.263e-18)^2 to
    within the rounding of the last digit. This is the source's own number, worked from the
    formula, and not an independent measurement."""
    rate = quantity("100 km/s") / _expansion.megaparsec
    frequency = quantity("1 Hz")
    strain_squared = 3 * rate**2 / (2 * pi**2 * frequency**2)
    return abs(strain_squared / exact("1.263e-18") ** 2 - 1) < exact("1e-3")


@theorem
def the_share_from_the_critical_density_keeps_the_spectrum():
    """Equation 16 over the critical density of `expansion` gives equation 17, at a background
    of h_c = 1e-24 at 1 Hz with today's measured expansion rate."""
    frequency, strain, rate = quantity("1 Hz"), exact("1e-24"), _expansion.hubble_constant
    share = background_share(frequency, strain, rate)
    density = exact("1e-48") / quantity("2 Hz")
    return background_spectrum(share, frequency, strain, rate) and agrees(
        strain_squared_from_spectral_density(frequency, density), strain**2
    )


@theorem
def a_spectrum_needs_a_frequency_and_an_expansion_above_zero():
    """A case on each side of the range: the law applies to a background at 1 Hz in an
    expanding universe, and not at zero frequency or with no expansion."""
    frequency, rate = quantity("1 Hz"), _expansion.hubble_constant
    return (
        background_spectrum.applies(exact(0), frequency, exact(0), rate)
        and not background_spectrum.applies(exact(0), 0 * frequency, exact(0), rate)
        and not background_spectrum.applies(exact(0), frequency, exact(0), 0 * rate)
    )


# What the waves leave behind. A detector that the waves have passed does not return to the length
# it started at: the strain long after differs from the strain long before, and that difference is
# the memory. Unbound pieces flying off leave one (Braginsky and Thorne, 1987), and so do the waves
# themselves, through the energy they carry away (Christodoulou, 1991), which is the larger effect
# for a merging pair. The size in front depends on the whole history of the source, so the laws
# below state the two things that do not: how the memory sits on the sky, and how it grows.
_MEMORY = (
    "Christodoulou, Nonlinear nature of gravitation and gravitational-wave experiments, "
    "Phys. Rev. Lett. 67, 1486 (1991), doi:10.1103/PhysRevLett.67.1486; the linear memory of "
    "Braginsky and Thorne, Nature 327, 123 (1987), doi:10.1038/327123a0; in the forms of "
    "equations (1), (19a) and (21) of Favata, The gravitational-wave memory effect, "
    "Class. Quantum Grav. 27, 084036 (2010), doi:10.1088/0264-9381/27/8/084036"
)


def memory_tilt(cosine):
    """sin^2 x (17 + cos^2 x): how the lasting strain depends on the angle to the orbit's axis.

    Zero along the axis and 17 in the plane of the orbit, the opposite way round from the
    oscillating strain, which is loudest along the axis and half as strong in the plane.
    """
    return (1 - cosine**2) * (17 + cosine**2)


def wave_tilt(cosine):
    """(1 + cos^2 x) / 2: how the oscillating strain of a circling pair depends on that angle."""
    return (1 + cosine**2) / 2


def _two_views_of_one_pair(first_offset, second_offset, first_cosine, second_cosine, circling):
    """Two views of one pair on a nearly circular orbit, from the same distance.

    Use cosines of the angle to the orbit's axis between -1 and 1, with at least one of the two
    off the axis, and offsets that are not below zero.
    """
    return (
        circling is True
        and -1 <= first_cosine <= 1
        and -1 <= second_cosine <= 1
        and (memory_tilt(first_cosine) > 0 or memory_tilt(second_cosine) > 0)
        and first_offset >= 0
        and second_offset >= 0
    )


@law(when=_two_views_of_one_pair, source=_MEMORY)
def memory_sits_on_the_sky(
    first_offset, second_offset, first_cosine, second_cosine, circling: bool
):
    """The lasting strain follows sin^2 x (17 + cos^2 x) with the angle to the orbit's axis.

    Approximate: this is the leading piece, which comes from the loudest mode of the waves alone,
    and higher modes add to it. The law compares two views of one source rather than giving the
    size of either, because the size depends on the whole history of the source, while the shape
    on the sky does not. Seen down the axis the lasting strain is exactly zero, which is where the
    oscillating strain is loudest. The caller attests the nearly circular orbit.
    """
    return agrees(
        first_offset * memory_tilt(second_cosine), second_offset * memory_tilt(first_cosine)
    )


def _a_pair_still_spiralling_in(first_offset, second_offset, first_left, second_left, circling):
    """A pair still spiralling in, seen twice, with less time left to the meeting at the second.

    Use offsets above zero and times to the meeting above zero, the second shorter than the first.
    """
    return (
        circling is True
        and first_offset > 0
        and second_offset > 0
        and second_left > 0 * second_left
        and first_left > second_left
    )


@law(when=_a_pair_still_spiralling_in, source=_MEMORY)
def memory_builds_as_the_meeting_nears(
    first_offset, second_offset, first_left, second_left, circling: bool
):
    """The lasting strain grows as the fourth root of one over the time left: h^4 t is kept.

    Approximate, and for the spiralling-in part only: the memory grows like (t_c - t)^(-1/4) while
    the two still circle, and then stops growing through the merger and the ringing that follow,
    which this does not describe. The fourth power is written out because a fourth root is not
    exact. The caller attests the nearly circular orbit.
    """
    return agrees(first_offset**4 * first_left, second_offset**4 * second_left)


@theorem
def a_pair_seen_down_its_axis_leaves_nothing_behind():
    """The lasting strain is zero on the axis and largest in the plane; the shaking is the reverse.

    sin^2 x (17 + cos^2 x) is 0 at either pole and 17 at the equator, while (1 + cos^2 x) / 2 is 1
    at the poles and 1/2 at the equator. So the memory is hardest to see exactly where a merger is
    loudest, which is part of why no single event has shown one. Two views both down the axis
    leave nothing to compare and are refused.
    """
    pole, middle, plane = 1, exact("1/2"), 0
    law = memory_sits_on_the_sky
    return (
        memory_tilt(pole) == 0
        and memory_tilt(-pole) == 0
        and memory_tilt(plane) == 17
        and memory_tilt(middle) == exact("207/16")
        and wave_tilt(pole) == 1
        and wave_tilt(plane) == exact("1/2")
        and memory_tilt(plane) > memory_tilt(middle) > memory_tilt(pole)
        and wave_tilt(plane) < wave_tilt(middle) < wave_tilt(pole)
        and law(17 * exact("1e-22"), exact("207/16") * exact("1e-22"), plane, middle, True)
        and not law(exact("1e-22"), exact("2e-22"), plane, middle, True)
        and not law.applies(0, 0, pole, -pole, True)
    )


@theorem
def the_lasting_strain_doubles_as_the_time_left_falls_sixteenfold():
    """h^4 t is kept, so the memory doubles only when sixteen times less time remains.

    GW150914 rose from 35 Hz, which the rule for the shrinking orbit puts about 0.2 s from the
    meeting. A quarter of a second of spiralling in doubles the memory once; doubling it again
    would take fifteen sixteenths of what was left.
    """
    chirp = exact("30.4") * solar_mass
    early = time_left(chirp, quantity("35 Hz"))
    late = early / 16
    offset = exact("1e-22")
    law = memory_builds_as_the_meeting_nears
    return (
        law(offset, 2 * offset, early, late, True)
        and not law(offset, 2 * offset, early, early / 8, True)
        and not law.applies(offset, 2 * offset, late, early, True)
    )


@theorem
def three_suns_of_energy_set_the_scale_of_what_was_left_behind():
    """What GW150914 left behind is set by G E / (c^4 R), between a tenth of its shaking and all.

    The lasting strain is this scale times a number of order one, which depends on the angle and
    on the whole history of the source and is not claimed here. What the comparison gives is the
    size: the scale is above a tenth of the strain the waves swung the detector by, and below all
    of it, so whatever was left behind hides inside the same signal rather than standing apart
    from it. The scale comes out at 3.5e-22, but the radiated energy is measured to a tenth, so
    only the comparison with the swing is decided, not that figure.
    """
    lost = measured("3.0(3)", "abbott-2016") * solar_mass * _c**2
    distance = 410 * _expansion.megaparsec
    scale = _gravity * lost / (_c**4 * distance)
    shaking = stretch(exact("30.4") * solar_mass, quantity("150 Hz"), distance)
    return shaking / 10 < scale < shaking
