"""A particle held in a box or a harmonic well, or meeting a barrier, in one dimension."""

from totum.units import middle

_calculus = use("calculus")
_constants = use("constants")

# Planck's constant h, its reduced form
# hbar = h / 2 pi, and the speed of light c.
_h, _hbar, _c = _constants.planck, _constants.reduced_planck, _constants.speed_of_light
_matter_waves = use("matter_waves")
_electron = use("particles").electron


def _slow(energy, mass_):
    """True if the energy is below a thousandth
    of the rest energy m c^2, so slow formulas hold.
    """
    return energy * 1000 < mass_ * _c**2


def _whole(level, least):
    """Refuse a level that is not a whole number from `least` up."""
    if not isinstance(level, int) or isinstance(level, bool) or level < least:
        raise ChemError(f"an energy level is a whole number from {least} up, not {level}")


def box_energy(level, mass_, width):
    """The energy of a level, from 1 up, of a particle between two hard walls."""
    _whole(level, 1)

    # Only whole numbers of half waves fit between
    # the walls, so only these energies are allowed.
    return (level * _h) ** 2 / (8 * mass_ * width**2)


def chance_in_box(level, width, start, end):
    """The chance to find that particle between two points in the box."""
    _whole(level, 1)

    # The particle is only ever between the walls,
    # so both points must lie between them.
    if not 0 * width <= start <= end <= width:
        raise ChemError(f"{start} to {end} must lie between 0 and the width, {width}, in order")

    def before(x):
        """The chance to find it between the left
        wall and x: the integral of (2/width) sin^2.
        """
        turn = 2 * pi * level * x / width
        return x / width - sin(turn) / (2 * pi * level)

    return before(end) - before(start)


def harmonic_energy(level, frequency):
    """The energy of a level, from 0 up, of a particle that swings at this frequency."""
    _whole(level, 0)

    # The levels are evenly spaced, one h f
    # apart, and the lowest keeps half a step.
    return (level + exact("1/2")) * _h * frequency


def _slow_in_box(energy, level, mass_, width):
    """The particle's energy is below a thousandth of its rest energy."""
    return _slow(energy, mass_)


@law(when=_slow_in_box)
def box_levels(energy, level, mass_, width):
    """A trapped particle may have only certain energies, and the lowest is not zero."""
    return agrees(energy, box_energy(level, mass_, width))


# One, give or take 1e-45. Exact fractions grow at every step, and a tiny error stops that.
_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-45"))


def _send_a_wave_through(energy, height, thickness, mass_):
    """Follow the wave of a particle through the barrier, one thin slice at a time.

    It starts behind the barrier, where there is only a wave that leaves, and goes back to the
    front. There the wave is split into the part that came and the part that was thrown back.
    """
    slices = 1000

    # The wave number outside, and how sharply the wave
    # bends inside, where it cannot move freely.
    free = sqrt(2 * mass_ * energy) / _hbar
    bend = 2 * mass_ * (height - energy) / _hbar**2
    step = thickness / slices * _ROUND
    front = []

    # The wave is cos(k x) + i sin(k x) behind. Each part obeys the equation by itself.
    # Each part starts and ends with half a change
    # of slope, which keeps the steps accurate.
    for wave, slope in ((exact(1), 0 * free), (exact(0), free)):
        slope -= bend * wave * step / 2
        for _ in range(slices):
            wave -= slope * step
            slope -= bend * wave * step
        front.append((wave, slope + bend * wave * step / 2))
    (a, a_slope), (b, b_slope) = front

    # Match the wave and its slope at the front to a wave that came and
    # one thrown back. The wave that leaves has size 1, so the chance
    # to get through is 1 over the chance of the one that came.
    came = amplitude((a + b_slope / free) / 2, (b - a_slope / free) / 2)
    return 1 / came.probability


def _slow_and_below(energy, height, thickness, mass_):
    """The energy is above zero and below the barrier, which is far below the rest energy."""
    return 0 * energy < energy < height and _slow(height, mass_)


@reduction(
    of=_send_a_wave_through,
    when=_slow_and_below,
    tried=[
        # An electron at 5 eV meets a 10 eV wall half
        # a nanometre thick, then a lower, thinner one.
        (quantity("5 eV"), quantity("10 eV"), quantity("0.5 nm"), _electron.mass),
        (quantity("1 eV"), quantity("1.5 eV"), quantity("0.1 nm"), _electron.mass),
    ],
    within=exact("1e-4"),
)
def tunnelling_chance(energy, height, thickness, mass_):
    """The chance to pass a flat barrier that is higher than the particle's energy.

    This solves the wave equation exactly for a barrier with steep sides.
    """
    # Inside the barrier the wave does not swing but
    # dies away, by e every 1 / decay of length.
    decay = sqrt(2 * mass_ * (height - energy)) / _hbar
    growth = exp(decay * thickness)
    half_difference = (growth - 1 / growth) / 2
    return 1 / (1 + height**2 * half_difference**2 / (4 * energy * (height - energy)))


# Wells of other shapes, with energies and lengths for which hbar and the mass are 1.


def _share_of_area(power):
    """The integral of sqrt(1 - u^power) from -1 to 1, with u = sin(a), for an even power."""

    def part(angle):
        """The part under the integral, after
        the change of variable u = sin(angle).
        """
        across = _calculus.sine(angle)
        inner = sum(across ** (2 * k) for k in range(1, power // 2)) + 1
        return _calculus.cosine(angle) ** 2 * _calculus.root(inner)

    return 2 * _calculus.integral(part, exact(0), pi / 2)


def _high_enough(level, power):
    """The level is from 2 to 8, and the well grows as the 2nd, 4th, or 6th power."""
    return level in range(2, 9) and power in (2, 4, 6)


def _swing_until_it_fits(level, power):
    """Guess an energy, follow the wave out from the middle, and count where it crosses zero.

    A wave for too high an energy crosses once more than it should before it runs off.
    """

    def crossings(energy):
        """How many times the wave of this energy
        crosses zero, on both sides of the middle.
        """
        edge = exp(log(2 * energy) / power)  # Here the energy is half of what it would take.

        # So far out that a wave of this energy has long run off to one side.
        steps, step = 1000, middle(edge * exact("3/2") + 1).value / 1000

        # The wave is either the same on both sides of the middle or opposite.
        wave, slope = (exact(0), exact(1)) if level % 2 else (exact(1), exact(0))
        slope += (0 - energy) * wave * step
        found = level % 2
        for k in range(1, steps + 1):
            before, wave = wave, middle(wave + slope * step)
            slope = middle(slope + 2 * ((k * step) ** power - energy) * wave * step)
            found += 2 * (before * wave < 0)
        return found

    low, high = exact(0), exact(4 * (level + 1) ** 2)

    # Halve the range of energies 18 times. A guess
    # that is too high crosses zero too often.
    for _ in range(18):
        guess = (low + high) / 2
        low, high = (low, guess) if crossings(guess) > level else (guess, high)
    return (low + high) / 2


@reduction(
    of=_swing_until_it_fits,
    when=_high_enough,
    tried=[(2, 2), (2, 4), (5, 4), (2, 6)],
    within=exact("0.02"),
)
def level_by_area(level, power):
    """The energy of a level in the well V = x^power, counted from 0 (Wentzel, Kramers, Brillouin).

    A wave that is short next to the well fits if the area that the particle goes around in place
    and momentum is 2 pi hbar times the level and a half. The half stands for how the wave leaks out
    at both ends.

    The waves of low levels are not short: level 1 is already 4% off in the well x^6, and level 2 is
    1.3% off. From there on the rule gets better with each level. It was compared up to level 8.
    """
    _whole(level, 0)

    # The area rule, solved for the energy: the area grows as E^(1/2 + 1/power).
    share = (level + exact("1/2")) * pi / (sqrt(2) * _share_of_area(power))
    return exp(log(share) * 2 * power / (power + 2))


# One nanometre, a billionth of a metre: a few atoms across.
_nanometre = quantity("1 nm")


@theorem
def a_box_holds_whole_numbers_of_half_waves():
    """The same energies follow from `matter_waves`, with waves that fit between the walls."""

    def from_wave(level):
        """The energy of an electron whose wave
        fits `level` half waves into the box.
        """
        momentum = _h / (2 * _nanometre / level)
        return momentum**2 / (2 * _electron.mass)

    return all(
        box_levels(from_wave(level), level, _electron.mass, _nanometre) for level in (1, 2, 3)
    )


@theorem
def a_box_the_size_of_a_nucleus_is_too_small_for_an_electron():
    """Its energy would be far above its rest energy, so the slow formula cannot be used."""
    tight = quantity("1 fm")
    lowest = box_energy(1, _electron.mass, tight)
    return not box_levels.applies(lowest, 1, _electron.mass, tight)


@theorem
def an_electron_in_a_nanometre_box_has_at_least_0_376_electronvolts():
    """An electron held in a box one nanometre
    wide can never have less than 0.376 eV.

    That is h^2 / (8 m L^2), and so it can never sit still.
    """
    lowest = box_energy(1, _electron.mass, _nanometre)
    return abs(lowest - quantity("0.376 eV")) < quantity("0.001 eV")


@theorem
def the_lowest_level_obeys_the_uncertainty_principle():
    """For level 1 the position spread is the width times sqrt(1/12 - 1/(2 pi^2))."""
    position = _nanometre * sqrt(exact("1/12") - 1 / (2 * pi**2))
    momentum = _h / (2 * _nanometre)
    return _matter_waves.uncertainty(position, momentum)


@theorem
def the_second_level_is_never_found_in_the_middle():
    """The wave of level 2 is zero in the middle
    of the box, so the particle is never found there.

    The whole box still holds it with certainty.
    """
    near_middle = chance_in_box(2, _nanometre, _nanometre * exact("0.49"), _nanometre / 2)
    whole = chance_in_box(2, _nanometre, 0 * _nanometre, _nanometre)
    return near_middle < exact("0.0001") and agrees(whole, 1)


@theorem
def even_the_lowest_swing_has_energy():
    """A spring's lowest level still has half
    a step of energy, hbar times 2 pi f over 2.
    """
    return agrees(harmonic_energy(0, quantity("1 THz")), _hbar * 2 * pi * quantity("1 THz") / 2)


@theorem
def tunnelling_falls_steeply_with_thickness():
    """A tenth of a nanometre more cuts it about tenfold, which lets microscopes see atoms."""
    energy, height = quantity("5 eV"), quantity("10 eV")
    thin = tunnelling_chance(energy, height, quantity("0.5 nm"), _electron.mass)
    thick = tunnelling_chance(energy, height, quantity("0.6 nm"), _electron.mass)
    return 9 < thin / thick < 11


@theorem
def flying_over_a_barrier_is_not_tunnelling():
    """A particle with more energy than the barrier
    goes over it, and the formula refuses it.
    """
    over = quantity("11 eV"), quantity("10 eV"), _nanometre, _electron.mass
    return not tunnelling_chance.applies(*over)


@theorem
def short_waves_fit_a_spring_exactly():
    """For a spring the area rule gives levels 2 to 8 right, with nothing left over.

    The other wells in this program are only met within 1.4%.
    """
    return all(agrees(level_by_area(n, 2), sqrt(2) * (n + exact("1/2"))) for n in range(2, 9))


@theorem
def the_lowest_wave_is_not_short():
    """In the well x^4 the rule is 18% too low for level 0, and so it is refused there."""
    return (
        not level_by_area.applies(0, 4) and abs(level_by_area.gap(0, 4) - exact("0.18")) < 1 / 100
    )


@theorem
def the_lowest_level_crowds_the_middle():
    """The middle half of the box holds the particle 82% of the time: 1/2 + 1/pi."""
    width = _nanometre
    return agrees(chance_in_box(1, width, width / 4, 3 * width / 4), exact("1/2") + 1 / pi)


@theorem
def tunnelling_has_the_right_limits():
    """No barrier stops nothing. A thick one lets through 16 (E/V) (1 - E/V) exp(-2 k d)."""
    height, thick, mass_ = quantity("8 eV"), quantity("2 nm"), _electron.mass
    low = height / 4
    decay = sqrt(2 * mass_ * (height - low)) / _hbar
    opaque = 3 * exp(-2 * decay * thick)
    return agrees(tunnelling_chance(low, height, 0 * thick, mass_), 1) and (
        abs(tunnelling_chance(low, height, thick, mass_) / opaque - 1) < exact("1e-6")
    )
