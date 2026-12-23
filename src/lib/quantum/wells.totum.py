"""A particle held in a box, a well, or a spike, or meeting a barrier, in one dimension.

A box has walls that nothing passes. A flat well has a floor and a rim: the wave leaks out of it, so
its levels are lower than those of a box, and there are only so many. A well so narrow that only its
depth times its width counts holds one level (a delta well).
"""

from math import isqrt as _isqrt

from totum.numbers.units import middle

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


@law(
    when=_slow_in_box,
    source=(
        "David Tong, Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/quantum-mechanics/, §2.1.2, The Infinite "
        "Potential Well"
    ),
)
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


# A flat well: no push inside, and a rim at the same height on both sides.


def _strength(depth, width, mass_):
    """How strongly a flat well holds: the phase that a wave at the height of the rim gains from the
    middle to the edge, squared. It is m V w^2 / (2 hbar^2), without a unit.
    """
    if not (depth > 0 * depth and width > 0 * width and mass_ > 0 * mass_):
        raise ChemError("the depth, the width, and the mass of a well must be above zero")
    return mass_ * depth * width**2 / (2 * _hbar**2)


def levels_in_well(depth, width, mass_):
    """How many levels a flat well holds: one, and one more for each quarter turn of that phase."""
    quarters = sqrt(_strength(depth, width, mass_)) / (pi / 2)
    count = int(middle(quarters).value) + 1
    if not count - 1 < quarters.least <= quarters.most < count:
        raise ChemError(f"too close to call whether the well holds {count - 1} or {count} levels")
    return count


# A well of no named shape is given by two integrals along the line: the area of its potential,
# in joule metres, and the pull of its attractive part weighted by distance, in joule metre
# squared.
_AREA, _PULL = quantity("1 J m"), quantity("1 J m^2")


def flat_well_area(depth, width):
    """The area of a flat well's potential along the line: minus its depth times its width."""
    if not (depth > 0 * depth and width > 0 * width):
        raise ChemError("the depth and the width of a well must be above zero")
    return -depth * width


def flat_well_pull(depth, width):
    """The integral of |x| times a flat well's attractive part, about its middle: V w^2 / 4.

    Twice the integral of x V from the middle to an edge, which is V (w/2)^2 / 2 on each side.
    """
    if not (depth > 0 * depth and width > 0 * width):
        raise ChemError("the depth and the width of a well must be above zero")
    return depth * width**2 / 4


def most_levels_on_a_line(pull, mass_):
    """How many levels a well on a line can hold at most: 1 + 2 m pull / hbar^2.

    The sources write the zero-energy equation as -psi'' + V psi = 0, that is in units where
    hbar^2 / 2m is one, so their integral of |x| times the attractive part is 2 m pull / hbar^2
    here.

    The bound is not a strict one: the source states it as the count less one being at most the
    integral. A spike shows that it can be met exactly, holding its one level with no pull at all,
    and `narrow_well_binding` here is what a well comes to as it narrows towards one. A spike is
    not itself a bounded potential, so this does not settle whether a bounded well can sit on the
    bound; the claim is kept to what the source proves. The practical upshot is that a count is
    below two only when 2 m pull / hbar^2 is itself below one, and not when it merely reaches one.
    """
    if not pull > 0 * _PULL:
        raise ChemError(f"the pull of a well must be above zero, not {pull}")
    if not mass_ > 0 * mass_:
        raise ChemError("the mass must be above zero")
    return 1 + 2 * mass_ * pull / _hbar**2


def _a_well_of_any_shape(levels, area):
    """The count of levels is a whole number from zero up."""
    return isinstance(levels, int) and not isinstance(levels, bool) and levels >= 0


@law(
    when=_a_well_of_any_shape,
    source=(
        "Simon, The bound state of weakly coupled Schroedinger operators in one and two "
        "dimensions (1976), doi:10.1016/0003-4916(76)90038-5"
    ),
)
def an_attractive_well_holds_a_level(levels, area):
    """A well on a line whose potential adds up to below zero holds at least one level.

    For one dimension, and for a potential that is bounded, piecewise continuous and zero outside
    some finite stretch, which is enough for Simon's condition that (1 + x^2) V can be integrated.
    In three dimensions it is not so: `nuclear_force` has a round well that holds nothing.

    The sources settle it for an area of zero too, so long as the well is really there, but a
    potential that is zero everywhere also has an area of zero and holds nothing. The claim is made
    only below zero, where no such case can creep in.
    """
    return area >= 0 * _AREA or levels >= 1


def _a_well_with_a_pull(levels, pull, mass_):
    """The count of levels is a whole number from zero up, and the pull and the mass are above
    zero.
    """
    return (
        isinstance(levels, int)
        and not isinstance(levels, bool)
        and levels >= 0
        and pull > 0 * _PULL
        and mass_ > 0 * mass_
    )


@law(
    when=_a_well_with_a_pull,
    source=(
        "Breteaux, Faupin and Grasselli, On the number of bound states for fractional "
        "Schroedinger operators with critical and super-critical exponent, eq. (1.2), after "
        "Bargmann, arXiv:2405.01903"
    ),
)
def a_well_on_a_line_holds_no_more_than_its_pull_allows(levels, pull, mass_):
    """A well on a line holds at most 1 + 2 m pull / hbar^2 levels, counting each once.

    The same one dimension and the same bounded, piecewise continuous potential of finite reach.
    The pull is taken over the attractive part only, so a barrier beside the well does not raise
    the bound; that is sound, because taking the barrier away can only add levels.
    """
    return levels <= most_levels_on_a_line(pull, mass_)


_FINE = 10**30  # The raw physics counts in units of 1 / _FINE, rounding down.
_INSIDE, _OUTSIDE = 500, 600  # Steps from the middle to the edge, and from there out.


def _follow_out_of_the_well(strength, odd, share):
    """How often the wave crosses zero from the middle out, if its energy is this far below the rim.

    `share` is the part of the depth that the energy lacks. Lengths are in half widths, so the wave
    bends by strength (1 - share) towards zero inside, and by strength share away from it outside.
    """
    step = _FINE // _INSIDE
    wave, slope = (0, _FINE) if odd else (_FINE, 0)
    inward = strength * (_FINE - share) // _FINE
    crossed = 0

    # Half a change of slope at each end of a stretch keeps the steps accurate, as for a barrier.
    slope -= inward * wave // _FINE * step // _FINE // 2
    for _ in range(_INSIDE):
        before, wave = wave, wave + slope * step // _FINE
        slope -= inward * wave // _FINE * step // _FINE
        crossed += (before < 0) != (wave < 0)
    slope += inward * wave // _FINE * step // _FINE // 2

    # Outside the wave grows or fades by e over 1 / sqrt(strength share). 50 steps for each.
    outward = strength * share // _FINE
    step = _FINE * _FINE // _isqrt(outward * _FINE) // 50
    slope += outward * wave // _FINE * step // _FINE // 2
    for _ in range(_OUTSIDE):
        before, wave = wave, wave + slope * step // _FINE
        slope += outward * wave // _FINE * step // _FINE
        crossed += (before < 0) != (wave < 0)
    return crossed


def _binding_by_stepping(level, depth, width, mass_):
    """Guess how far below the rim a level lies, follow the wave out, and count its crossings.

    A wave that lies too high crosses once more than it should before it runs off.
    """
    strength = int(middle(_strength(depth, width, mass_)).value * _FINE)
    low, high = 1, _FINE
    for _ in range(60):
        guess = (low + high) // 2
        too_high = _follow_out_of_the_well(strength, level % 2, guess) > level // 2
        low, high = (guess, high) if too_high else (low, guess)
    return depth * exact(low + high) / (2 * _FINE)


def _energy_by_stepping(level, depth, width, mass_):
    """Guess the energy of a level, follow the wave out, and count where it crosses zero."""
    return depth - _binding_by_stepping(level, depth, width, mass_)


def _held_in_the_well(level, depth, width, mass_):
    """The well holds this level and 8 at most, and its depth is far below the rest energy."""
    return _slow(depth, mass_) and level < levels_in_well(depth, width, mass_) <= 8


@reduction(
    of=_energy_by_stepping,
    when=_held_in_the_well,
    tried=[
        # An electron in a well of 1 eV that is a nanometre wide, and in a deeper one.
        (0, quantity("1 eV"), quantity("1 nm"), _electron.mass),
        (1, quantity("1 eV"), quantity("1 nm"), _electron.mass),
        (0, quantity("10 eV"), quantity("1 nm"), _electron.mass),
        (3, quantity("10 eV"), quantity("1 nm"), _electron.mass),
        (7, quantity("20 eV"), quantity("1 nm"), _electron.mass),
    ],
    within=exact("1e-4"),
)
def well_energy(level, depth, width, mass_):
    """The energy of a level, from 0 up, above the floor of a flat well of this depth.

    Inside, the wave swings by some phase z from the middle to the edge, and outside it fades. Both
    meet without a bend if z = level pi/2 + arccos(z / r), where r is the phase of a wave at the
    height of the rim. The energy is the depth times (z / r)^2. The answer is found by halving, and
    its bound covers where the halving stops and the errors of what was given.
    """
    _whole(level, 0)
    rim = sqrt(_strength(depth, width, mass_))
    turned = level * pi / 2

    def end(rim_, side):
        """Halve until r cos(z - level pi/2) - z, which falls with z, changes its sign."""
        low, high = middle(turned).value, middle(turned + pi / 2).value
        for _ in range(60):
            guess = (low + high) / 2
            found = middle(rim_ * cos(guess - turned)).value
            low, high = (guess, high) if found > guess else (low, guess)
        return low - exact("1e-15") if side < 0 else high + exact("1e-15")

    # z grows with r, so the ends of r give the ends of z. Each is tried once more, for sure.
    least, most = end(rim.least, -1), end(rim.most, 1)
    if not (rim.least * cos(least - turned) > least and rim.most * cos(most - turned) < most):
        raise ChemError("this level lies too close to the rim of the well to be found")
    phase = Quantity.bounded((least + most) / 2, pi.dimension, (most - least) / 2)
    return 2 * _hbar**2 * phase**2 / (mass_ * width**2)


def _narrow(depth, width, mass_):
    """The phase to the edge, squared, is from 1e-6 to 0.01, and the depth is far below m c^2."""
    return _slow(depth, mass_) and (
        exact("1e-6") <= _strength(depth, width, mass_) <= exact("0.01")
    )


def _lowest_by_stepping(depth, width, mass_):
    """Guess how far below the rim the lowest level lies, and follow the wave out of the well."""
    return _binding_by_stepping(0, depth, width, mass_)


@reduction(
    of=_lowest_by_stepping,
    when=_narrow,
    tried=[
        (quantity("0.5 eV"), quantity("0.05 nm"), _electron.mass),
        (quantity("10 eV"), quantity("0.01 nm"), _electron.mass),
        (quantity("0.1 eV"), quantity("0.01 nm"), _electron.mass),
    ],
    within=exact("0.015"),
)
def narrow_well_binding(depth, width, mass_):
    """How far below the rim the only level of a narrow well lies: m (V w)^2 / (2 hbar^2).

    Only the depth times the width counts, so this is also the level of a well without any width,
    the delta well of strength V w. A well with a width binds less, by 4/3 of m V w^2 / (2 hbar^2)
    of this.
    """
    return mass_ * (depth * width) ** 2 / (2 * _hbar**2)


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


@theorem
def a_flat_well_holds_what_the_textbook_condition_asks():
    """Inside the wave is a cosine or a sine, and outside it fades. Both must have the same bend.

    With z the phase from the middle to the edge, and f the same for how it fades, z tan(z) = f for
    levels 0, 2, and -z / tan(z) = f for levels 1, 3. The formula was found without dividing by a
    sine or a cosine, and this does. An electron, 10 eV deep and a nanometre wide, has 6 levels.
    """
    depth, width, mass_ = quantity("10 eV"), _nanometre, _electron.mass

    def bends_alike(level):
        energy = well_energy(level, depth, width, mass_)
        z = width / 2 * sqrt(2 * mass_ * energy) / _hbar
        fades = width / 2 * sqrt(2 * mass_ * (depth - energy)) / _hbar
        tangent = sin(z) / cos(z)
        return agrees(-z / tangent if level % 2 else z * tangent, fades)

    return levels_in_well(depth, width, mass_) == 6 and all(bends_alike(n) for n in range(6))


@theorem
def a_flat_well_holds_its_levels_lower_than_a_box():
    """The wave leaks out, so it is longer. A deeper well is more like a box, whose levels are the
    limit: the lowest is at 51%, 72%, and 85% of it for 1, 5, and 20 eV."""
    box = box_energy(1, _electron.mass, _nanometre)
    shares = [
        well_energy(0, quantity(f"{depth} eV"), _nanometre, _electron.mass) / box
        for depth in (1, 5, 20)
    ]
    return shares[0] < shares[1] < shares[2] < 1


@theorem
def a_flat_well_always_holds_one_level():
    """However shallow it is. A second needs a depth of h^2 / (8 m w^2), the lowest level of a box.

    In three dimensions it is not so: `nuclear_force` has a round well that holds nothing.
    """
    lowest = box_energy(1, _electron.mass, _nanometre)
    wells = [
        (lowest * exact(share), _nanometre, _electron.mass) for share in ("1e-6", "0.999", "1.001")
    ]
    return [levels_in_well(*well) for well in wells] == [1, 1, 2] and (
        # So the energy of a second level is refused in the first two.
        [well_energy.applies(1, *well) for well in wells] == [False, False, True]
    )


@theorem
def a_flat_wells_own_integrals_agree_with_the_levels_it_holds():
    """The two integrals of a flat well, taken without using its shape, know what it holds.

    A flat well's pull is V w^2 / 4, so 2 m pull / hbar^2 is exactly m V w^2 / (2 hbar^2), the
    strength that `levels_in_well` counts quarter turns of. The bound is therefore 1 + that
    strength, and it is loose: the well holds one level where the bound allows nearly two, and two
    where it allows hundreds. Its area is below zero for every well, so the existence law gives at
    least one level, which is what `levels_in_well` says for the shallowest well here.
    """
    mass_ = _electron.mass
    lowest = box_energy(1, mass_, _nanometre)
    wells = [(lowest * exact(share), _nanometre) for share in ("1e-6", "0.999", "1.001")]
    for depth, width in wells:
        held = levels_in_well(depth, width, mass_)
        pull, area = flat_well_pull(depth, width), flat_well_area(depth, width)

        # The bound from the integrals alone is the strength the shape-wise count uses, plus one.
        if not agrees(most_levels_on_a_line(pull, mass_), 1 + _strength(depth, width, mass_)):
            return False
        if not a_well_on_a_line_holds_no_more_than_its_pull_allows(held, pull, mass_):
            return False
        if not an_attractive_well_holds_a_level(held, area):
            return False
        if not area < 0 * _AREA:
            return False

    # A potential with no area holds nothing, and the law does not claim otherwise. Below zero it
    # does, so a count of none there is a failure. Neither law takes a count below zero.
    return (
        an_attractive_well_holds_a_level(0, 0 * _AREA)
        and not an_attractive_well_holds_a_level(0, -quantity("1 J m"))
        and not an_attractive_well_holds_a_level.applies(-1, -quantity("1 J m"))
        and not a_well_on_a_line_holds_no_more_than_its_pull_allows.applies(
            -1, quantity("1 J m^2"), mass_
        )
    )


@theorem
def a_spike_is_what_a_narrow_deep_well_comes_to():
    """Halve the width and double the depth, and the gap to the delta well halves each time.

    The gap is 4/3 of m V w^2 / (2 hbar^2), to a fiftieth of itself here.
    """
    depth, width = quantity("1 eV"), quantity("0.02 nm")
    for _ in range(3):
        spike = narrow_well_binding(depth, width, _electron.mass)
        gap = 1 - (depth - well_energy(0, depth, width, _electron.mass)) / spike
        expected = exact("4/3") * _strength(depth, width, _electron.mass)
        if not (gap > 0 and abs(gap / expected - 1) < exact("0.02")):
            return False
        depth, width = 2 * depth, width / 2
    return True


@theorem
def a_narrow_well_is_refused_when_it_is_wide():
    """For an electron, 1 eV deep and a nanometre wide is no spike: the formula is far too large."""
    wide = quantity("1 eV"), _nanometre, _electron.mass
    return not narrow_well_binding.applies(*wide) and narrow_well_binding.gap(*wide) > 3


@theorem
def the_wave_at_a_spike_bends_as_sharply_as_its_strength_says():
    """For every mass and strength: exp(-k |x|) fits a delta well only for k = m a / hbar^2.

    Beside the spike the wave falls off at the rate k on both sides, so its slope drops by 2 k. The
    wave equation, summed across the spike, asks for a drop of 2 m a / hbar^2. Then the energy
    hbar^2 k^2 / (2 m) below the rim is m a^2 / (2 hbar^2), which is `narrow_well_binding`.
    """
    fall, mass_, spike, planck = (unknown(x, above=0) for x in ("k", "m", "a", "hbar"))
    with given(2 * fall == 2 * mass_ * spike / planck**2):
        return show(planck**2 * fall**2 / (2 * mass_) == mass_ * spike**2 / (2 * planck**2))
