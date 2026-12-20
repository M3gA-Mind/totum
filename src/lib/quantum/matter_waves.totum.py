"""Moving particles as waves (de Broglie), for particles that are not made or destroyed."""

_constants = use("constants")
_counting = use("counting")
_particles = use("particles")
_relativity = use("relativity")
_superposition = use("superposition")


def wavelength(momentum):
    """The wavelength of a particle with this momentum."""
    return _constants.planck / momentum


def wavelength_at_energy(mass_, kinetic_energy):
    """The wavelength of a particle that was given this energy of motion, at any speed."""
    return wavelength(_relativity.momentum_from_kinetic_energy(mass_, kinetic_energy))


def _a_wave_that_travels(wavelength_, momentum):
    """The wavelength and the momentum are above zero."""
    return wavelength_ > 0 * wavelength_ and momentum > 0 * momentum


@law(
    when=_a_wave_that_travels,
    source="OpenStax, University Physics Volume 3, §6.5, De Broglie's Matter Waves",
)
def de_broglie(wavelength_, momentum):
    """Wavelength times momentum is the Planck constant."""
    return agrees(wavelength_ * momentum, _constants.planck)


def path_amplitude(length, wavelength_):
    """The amplitude along a path: its phase makes one full turn per wavelength.

    Only differences between paths matter. Give each length relative to some fixed length,
    because the error in the phase grows with the number of wavelengths.
    """
    return phase(2 * pi * length / wavelength_)


def _widen(x, error):
    """The same quantity, with the largest value of `error` added to its
    bound."""
    return Quantity.bounded(x.value, x.dimension, x.error + error.most)


def opening_amplitude(centre, width, spot, distance, wavelength_, strips=40):
    """The amplitude to reach a spot on a screen through one long narrow opening.

    It adds the paths through every point of the opening, as an average over its width, and
    each length is relative to `distance`. The opening and the spot are measured across from
    the same axis. How amplitude weakens with distance and angle is neglected, which suits
    spots close to the axis.

    The sum uses the middle of each strip. With k = 2 pi / wavelength, the wave's second
    derivative across the opening is below (k s)^2 + k / distance, where s is the steepest
    slope of a path. The midpoint rule is then off by at most that times (strip width)^2 / 24,
    which is added to the error.
    """
    _counting.no_truth_values(strips=strips)
    # Cut the opening into strips, and start at the middle of the first one.
    strip = width / strips
    start = centre - width / 2 + strip / 2
    total = sum(
        path_amplitude(sqrt(distance**2 + (spot - start - i * strip) ** 2) - distance, wavelength_)
        for i in range(strips)
    )

    # The bound on the error of the midpoint rule, as the docstring above
    # explains.
    k = 2 * pi / wavelength_
    slope = (abs(spot - centre) + width / 2) / distance
    missed = ((k * slope) ** 2 + k / distance) * strip**2 / 24
    average = total / strips
    return amplitude(_widen(average.re, missed), _widen(average.im, missed))


def _two_spreads(position_spread, momentum_spread):
    """Both spreads are not below zero."""
    return position_spread >= 0 * position_spread and momentum_spread >= 0 * momentum_spread


@law(
    when=_two_spreads,
    source=("OpenStax, University Physics Volume 3, §7.2, The Heisenberg Uncertainty Principle"),
)
def uncertainty(position_spread, momentum_spread):
    """No state has both a sharp position and a sharp momentum (Heisenberg).

    Both are standard deviations, along the same line.
    """
    least = _constants.reduced_planck / 2
    product = position_spread * momentum_spread
    return agrees(product, least) or product > least


def spread_after(start_spread, mass_, time):
    """How wide the smoothest possible free wave packet has become."""
    growth = _constants.reduced_planck * time / (2 * mass_ * start_spread**2)
    return start_spread * sqrt(1 + growth**2)


_electron = _particles.electron


@theorem
def electrons_at_600_electronvolts_have_a_wavelength_of_50_picometres():
    """Bach et al. (New J. Phys. 15, 033018, 2013) give 50.07 +- 0.13 pm for their beam."""
    # Electrons given 600 electronvolts of energy of motion, as in that beam.
    found = wavelength_at_energy(_electron.mass, quantity("600 eV"))
    return abs(found - quantity("50.07 pm")) < quantity("0.13 pm")


@theorem
def everyday_things_have_no_visible_wavelength():
    """A 100 g ball at 10 m/s has a wavelength below 1e-30 m, far too small to
    see."""
    return wavelength(quantity("0.1 kg") * quantity("10 m/s")) < quantity("1e-30 m")


@theorem
def half_a_wavelength_of_difference_cancels():
    """This is where `superposition` takes over: two paths, one amplitude each."""
    # Any wavelength will do: 50 pm, about that of the electrons above.
    size = quantity("50 pm")
    paths = [path_amplitude(0 * size, size), path_amplitude(size / 2, size)]
    return _superposition.amplitudes_add(0, paths)


@theorem
def one_opening_is_dark_where_its_paths_cancel():
    """A single slit has its first dark line where its edges differ by a whole wavelength."""
    # Electrons of 50 pm through a slit 62 nm wide, onto a screen 1 m away. The
    # first dark line lies where the two edges of the slit differ in length by
    # one wavelength.
    size, width, distance = quantity("50 pm"), quantity("62 nm"), quantity("1 m")
    dark = distance * size / width
    centre = 0 * width
    at_middle = opening_amplitude(centre, width, centre, distance, size).probability
    at_dark = opening_amplitude(centre, width, dark, distance, size).probability
    return at_middle > exact("0.99") and at_dark < exact("0.0001")


@theorem
def an_electron_in_an_atom_cannot_sit_still():
    """An electron held within 50 pm, as in an atom, cannot have a speed as
    sharp as 1 km/s."""
    atom, slow = quantity("50 pm"), _electron.mass * quantity("1 km/s")
    return not uncertainty(atom, slow)


@theorem
def a_free_electron_spreads_within_femtoseconds():
    """A packet for an electron, 0.1 nm wide, is more than 5 times as wide after
    a femtosecond."""
    start = quantity("0.1 nm")
    return spread_after(start, _electron.mass, quantity("1 fs")) > 5 * start


@theorem
def the_wavelength_undoes_the_momentum():
    """A momentum turned into a wavelength and back is the same momentum, and
    not twice it."""
    push = quantity("1e-24 kg m/s")
    return de_broglie(wavelength(push), push) and not de_broglie(wavelength(push), 2 * push)


@theorem
def halfway_to_the_dark_line_an_opening_gives_four_over_pi_squared():
    """That is what `optics` finds for light, where the waves are summed exactly.

    Finer strips must agree with coarser ones, within the error that each one states.
    """
    size, width, distance = quantity("50 pm"), quantity("62 nm"), quantity("1 m")

    # An opening centred 10 nm off the axis, and a spot halfway from its middle
    # to its first dark line.
    place = (quantity("10 nm"), width, quantity("10 nm") + distance * size / (2 * width))
    coarse = opening_amplitude(*place, distance, size)
    fine = opening_amplitude(*place, distance, size, strips=160)
    return (
        agrees(coarse.re, fine.re)
        and agrees(coarse.im, fine.im)
        and abs(fine.probability - 4 / pi**2) < exact("0.001")
    )


@theorem
def the_smoothest_packet_just_meets_the_limit():
    """After a long time it is as wide as its spread in speed has carried it."""
    start, time = quantity("0.1 nm"), quantity("1 ns")

    # The least spread in momentum that the limit allows for this width, and how
    # far a spread in speed that size carries the packet in this time.
    push = _constants.reduced_planck / (2 * start)
    carried = push / _electron.mass * time
    return (
        uncertainty(start, push)
        and not uncertainty(start, push * exact("0.999"))
        and abs(spread_after(start, _electron.mass, time) / carried - 1) < exact("1e-8")
    )


@theorem
def a_wave_has_a_wavelength_and_a_momentum_above_zero_and_spreads_not_below():
    """A momentum below zero, a wavelength of nothing, and a spread below zero are refused."""
    push = quantity("1e-24 kg m/s")
    start = quantity("0.1 nm")
    return (
        de_broglie.applies(wavelength(push), push)
        and not de_broglie.applies(wavelength(push), -push)
        and not de_broglie.applies(0 * wavelength(push), push)
        and uncertainty.applies(start, push)
        and not uncertainty.applies(-start, push)
        and not uncertainty.applies(start, -push)
    )
