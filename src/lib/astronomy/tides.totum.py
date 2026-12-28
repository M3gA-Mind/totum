"""Tides: what gravity does to a body because its near side is closer than its far side.

The Moon pulls harder on the sea below it than on the middle of the Earth, and harder on that than
on the far side. So the Earth is stretched, and the sea rises on both sides. The same stretching
tears comets apart, keeps Saturn's rings from becoming a moon, and makes the Earth turn slower.

`pull` is a mass times the gravitational constant, as in `orbits`.
"""

from totum.numbers.units import middle

use("sources")

_calculus = use("calculus")
_constants = use("constants")
_counting = use("counting")
_orbits = use("orbits")
_simulation = use("simulation")
_system = use("solar_system")

_gravity = _constants.gravitational

# The Sun, the Earth, the Moon, Jupiter, and Saturn.
_sun, _earth, _moon = _orbits.sun, _orbits.earth, _system.moon
_jupiter, _saturn = _system.planets["jupiter"], _system.planets["saturn"]


def _side_of_cube(volume):
    """The cube root of a volume."""
    return quantity("1 m") * exp(log(volume / quantity("1 m^3")) / 3)


def _pull_halves_apart(pull, radius, distance):
    """Cut a round body into small blocks, add up the pull on each half, and compare the two."""
    # Each half is cut into 24 slices, and each slice into 24 rings.
    count = 24

    def half(side):
        """The mean pull on the near half (side 1) or the far half (side -1)."""
        pulled, whole = 0 * pull / distance**2, exact(0)
        for i in range(count):
            # Slices across the line to the other body, and in each slice rings of equal area.
            along = exact(2 * i + 1) / (2 * count)
            area = 1 - along**2
            for j in range(count):
                beside = area * exact(2 * j + 1) / (2 * count)

                # A point of this ring, and its distance from the other body.
                gap = distance - side * along * radius
                square = gap**2 + beside * radius**2
                pulled += area * pull * gap / middle(square * sqrt(square))
                whole += area
        return pulled / whole

    # Half of the difference between the two halves is the stretch.
    return middle((half(1) - half(-1)) / 2)


def _far_off(pull, radius, distance):
    """The other body is at least 10 times as far away as the radius of this one."""
    return 0 * radius < radius and distance >= 10 * radius


@reduction(
    of=_pull_halves_apart,
    when=_far_off,
    tried=[
        (_moon.pull, _earth.radius, _moon.half_length),
        (_jupiter.pull, _system.io.radius, _system.io.half_length),
        (_sun.pull, _sun.radius, 10 * _sun.radius),
    ],
    within=exact("0.01"),
)
def tidal_stretch(pull, radius, distance):
    """How hard each half of a round body is pulled away from its middle, per mass.

    It falls off as the cube of the distance, and not as the square. The body has the same density
    throughout.
    """
    if not pull > 0 * pull:
        raise ChemError(f"the other body needs a pull above zero, not {pull}")

    # Averaged over each half, the change in G M / d^2 is 3 G M r / (4 d^3).
    return 3 * pull * radius / (4 * distance**3)


def _has_density(own):
    """Refuse a body whose density is not above zero."""
    if not own > 0 * own:
        raise ChemError(f"a body needs a density above zero, not {own}")


def halves_part_at(pull, own):
    """The distance at which a tide pulls a round body in two, if only gravity holds it together.

    The halves of a ball attract each other with 3/16 of G m^2 / r^2. The tide wins closer in than
    this. The body does not turn and has no time to change its shape, like a comet that rushes by.
    `own` is its density.
    """
    _has_density(own)

    # The tide on a half, 3 G M r m / (8 d^3), is 3/16 of G m^2 / r^2 here.
    return _side_of_cube(3 * pull / (2 * pi * _gravity * own))


def _hold(b, c):
    """How hard a body shaped like an egg pulls on its own matter along each of its three axes.

    The axes are 1, b, and c long. The pull is in units of 2 pi G times density times distance, so
    the three add up to 2 (Chandrasekhar, Ellipsoidal Figures of Equilibrium, 1969).
    """
    parts, axes = 16, (exact(1), b**2, c**2)
    totals = [exact(0)] * 3
    for k in range(1, parts + 1):
        square = exact(k) ** 2 / parts**2

        # The usual integral runs to infinity. With u = b^2 (1 / w^2 - 1), w runs from 0 to 1.
        ends = [axis * square + axes[1] * (1 - square) for axis in axes]
        share = exact(1 if k == parts else 4 if k % 2 else 2) / (3 * parts)  # Simpson's rule.
        height = 2 * axes[1] * square / middle(sqrt(ends[0] * ends[1] * ends[2])).value
        totals = [t + share * height / end for t, end in zip(totals, ends, strict=True)]
    return [b * c * total for total in totals]


def _tide_held(c):
    """The tide that a fluid body of this thickness bears, in units of pi G times its density.

    It always turns the same face to what pulls on it. Its surface is level, which takes
    `A1 - 3 m / 2 = A2 b^2 = (A3 + m / 2) c^2`. The first two give the tide for any width b, and
    the width is then found so that the last one holds too.
    """
    # Halve the range of widths 24 times, until the surface is level.
    low, high = c, exact(1)
    for _ in range(24):
        b = (low + high) / 2
        along, across, up = _hold(b, c)

        # The tide that levels the first two, and whether that is too much for
        # the third.
        level = across * b**2
        tide = 2 * (along - level) / 3
        if tide > 2 * (level / c**2 - up):
            low = b
        else:
            high = b
    return tide


def _strongest_tide():
    """The most that any shape bears, from a parabola through three shapes next to the best."""
    # Three thicknesses, 0.46, 0.48, and 0.50, around the best.
    step = exact("0.02")
    before, best, after = (_tide_held(exact("0.48") + k * step) for k in (-1, 0, 1))
    if not before < best > after:
        raise ChemError("the best shape is not between these")

    # The top of the parabola through them.
    return best + (before - after) ** 2 / (8 * (2 * best - before - after))


# The strongest tide that a fluid moon bears, found once.
_strongest = _strongest_tide()


def breakup_distance(pull, own):
    """How close a loose moon can circle before the tide pulls it apart (Roche, 1849).

    `own` is its density. It gives way like a fluid, stretches towards the planet, and always turns
    the same face to it. Closer in than this, no shape holds. A moon of solid rock or ice that is
    smaller than some hundred kilometres also has its strength, and can come closer.
    """
    _has_density(own)
    return _side_of_cube(pull / (pi * _gravity * own * _strongest))


def _balance_by_trying(heavy, light, distance, side):
    """Put a third body on the line, and move it until it keeps its distance from both."""
    # The pair turns with this pace squared, about a middle this far from the
    # heavier body.
    turning = (heavy + light) / distance**3
    centre = distance * light / (heavy + light)

    def drawn_in(gap):
        """How much harder the pulls draw it in than circling needs."""
        out = distance + side * gap
        return middle(heavy / out**2 + side * light / gap**2 - turning * (out - centre))

    # Halve the range 40 times, from a 10,000th of the distance to a quarter.
    low, high = distance / 10_000, distance / 4
    for _ in range(40):
        gap = middle((low + high) / 2)
        if side * drawn_in(gap).value > 0:
            low = gap
        else:
            high = gap
    return gap


def _light_enough(heavy, light, distance, side):
    """The lighter body has less than a thousandth of the mass of the other, and side is 1 or -1."""
    return 0 * heavy < light and 1000 * light < heavy and side in (1, -1)


@reduction(
    of=_balance_by_trying,
    when=_light_enough,
    tried=[
        (_sun.pull, _earth.pull, quantity("1 au"), -1),
        (_sun.pull, _earth.pull, quantity("1 au"), 1),
        (_sun.pull, _orbits.jupiter.pull, _orbits.jupiter_orbit.half_length, -1),
        (_sun.pull, _orbits.jupiter.pull, _orbits.jupiter_orbit.half_length, 1),
    ],
    within=exact("0.03"),
)
def balance_point(heavy, light, distance, side):
    """How far from the lighter of two bodies a third one can stay in line with them.

    `side` is -1 for the place between the two, and 1 for the one behind the lighter body. Further
    out than this, a moon of the lighter body would be lost to the heavier one.
    """
    _counting.no_truth_values(side=side)
    if not distance > 0 * distance:
        raise ChemError(f"two bodies are a distance above zero apart, not {distance}")
    return distance * exp(log(light / (3 * heavy)) / 3)


def sea_rise(pull, distance, own_pull, radius):
    """How much higher the sea stands below the Moon than where the Moon is on the horizon.

    This is for water that has time to settle and covers the whole planet. Real coasts and the
    turning of the Earth make tides of anything from centimetres to 16 metres.
    """
    return 3 * pull / (2 * own_pull) * (radius / distance) ** 3 * radius


# The Earth and Moon as two turning things.
# The tidal model uses the central inertia as a fixed input.
_hard_to_turn = middle(_constants.earth_moment_of_inertia)
_day = _constants.earth_sidereal_day


def _turns(distance):
    """How many times the Earth turns per time, after the Moon has moved to this distance."""
    # How much turning the Moon's orbit has now.
    both = _earth.pull + _moon.pull
    now = _earth.pull * _moon.pull / (_gravity * both) * sqrt(both * _moon.half_length)

    # The turning of a circling pair grows as the root of their distance.
    gained = now * (_calculus.root(distance / _moon.half_length) - 1)

    # What the Moon gained, the Earth lost.
    return 1 / _day - gained / (2 * pi * _hard_to_turn)


def day_when_moon_is_at(distance):
    """How long the Earth takes to turn, if the Moon took all the turning that the Earth lost.

    Approximate: the Moon is taken to circle above the equator, and the Sun to raise no tides.
    """
    turns = _turns(distance) if distance > 0 * distance else None
    if turns is None or not middle(turns) > 0 / _day:
        raise ChemError(f"the turning of the Earth cannot take the Moon to {distance}")
    return 1 / turns


def energy_when_moon_is_at(distance):
    """The energy of the turning Earth and the circling Moon, with the turning shared the same."""
    # The Earth's energy of turning, and the energy of the Moon's orbit.
    speed = 2 * pi * _turns(distance)
    return _hard_to_turn * speed**2 / 2 - _earth.pull * _moon.pull / (2 * _gravity * distance)


def _locked_distance():
    """Where the Moon will be when the day is as long as the month."""
    # Halve the range 40 times, between where the Moon is now and twice as far.
    low, high = _moon.half_length, 2 * _moon.half_length
    for _ in range(40):
        there = middle((low + high) / 2)

        # The month there, as turns per time.
        months = 1 / _orbits.orbit_period(there, _earth.pull + _moon.pull)
        low, high = (there, high) if middle(_turns(there)) > middle(months) else (low, there)
    return there


@theorem
def the_moon_lifts_the_open_sea_by_half_a_metre():
    """The Sun does a little under half of that. Together they make spring tides."""
    by_moon = sea_rise(_moon.pull, _moon.half_length, _earth.pull, _earth.radius)
    by_sun = sea_rise(_sun.pull, quantity("1 au"), _earth.pull, _earth.radius)
    return quantity("0.53 m") < by_moon < quantity("0.54 m") and exact(
        "0.45"
    ) < by_sun / by_moon < exact("0.47")


@theorem
def the_surface_of_the_sea_is_level():
    """Level means that nothing is gained by going along it.

    Going up by `sea_rise` costs as much as the tide gives back between the two places. The tide
    gives `pull x^2 / d^3` along the line to the Moon and takes half of that across it.
    """
    rise = sea_rise(_moon.pull, _moon.half_length, _earth.pull, _earth.radius)

    # What the tide gives back, from the horizon to below the Moon.
    given = 3 * _moon.pull * _earth.radius**2 / (2 * _moon.half_length**3)
    return agrees(_earth.pull / _earth.radius**2 * rise, given)


@theorem
def tides_fall_off_as_the_cube_of_the_distance():
    """Twice as far away, the tide is eight times weaker."""
    near, far = (tidal_stretch(_moon.pull, _earth.radius, k * _moon.half_length) for k in (1, 2))
    return agrees(near / far, 8)


@theorem
def close_by_the_simple_stretch_does_not_apply():
    """At twice the radius of Jupiter the formula for the stretch is refused."""
    return not tidal_stretch.applies(_jupiter.pull, _jupiter.radius, 2 * _jupiter.radius)


@theorem
def halves_part_where_the_tide_equals_their_own_pull():
    """Each half has the mass m / 2 and is held by 3/16 of G m^2 / r^2."""
    # A small body, half as dense as water and 1 km in radius.
    own, radius = quantity("0.5 g/cm^3"), quantity("1 km")
    mass_ = own * 4 * pi * radius**3 / 3
    held = 3 * _gravity * mass_**2 / (16 * radius**2)
    there = halves_part_at(_jupiter.pull, own)
    return agrees(tidal_stretch(_jupiter.pull, radius, there) * mass_ / 2, held)


@theorem
def a_comet_that_passed_jupiter_had_to_break():
    """Shoemaker-Levy 9 passed at 1.33 times the radius of Jupiter in 1992, and came out in pieces.

    They hit Jupiter two years later. Models of the breakup give it 300 to 400 kg/m^3 (Movshovitz
    et al., arXiv:1207.3386). Ice without gaps would have held.
    """
    passed = exact("1.33") * _orbits.jupiter.radius

    # Loose stuff of a comet, and ice without gaps.
    loose, solid = quantity("400 kg/m^3"), quantity("1200 kg/m^3")
    return halves_part_at(_jupiter.pull, loose) > passed > halves_part_at(_jupiter.pull, solid)


@theorem
def roche_found_2_46_radii():
    """For a moon as dense as its planet. Chandrasekhar's tables give a tide of 0.090068."""
    planet = _system.planets["earth"]
    ratio = breakup_distance(planet.pull, _system.density(planet)) / planet.radius
    return abs(ratio - exact("2.455")) < exact("0.002") and abs(
        _strongest - exact("0.090068")
    ) < exact("0.0001")


@theorem
def a_round_body_pulls_alike_in_every_direction():
    """The three pulls always add up to 2, whatever the shape (Poisson)."""
    # A ball, and an egg with axes 1, 0.51, and 0.48.
    ball, egg = _hold(exact(1), exact(1)), _hold(exact("0.51"), exact("0.48"))
    return all(abs(one - exact("2/3")) < exact("1e-9") for one in ball) and abs(
        sum(egg) - 2
    ) < exact("0.0001")


@theorem
def saturn_has_rings_where_snow_cannot_become_a_moon():
    """The main rings end at 136,780 km, and the moon Mimas is at 186,000 km.

    Both are from NASA and JPL (https://nssdc.gsfc.nasa.gov/planetary/factsheet/satringfact.html,
    https://ssd.jpl.nasa.gov/sats/elem/). Snow here has half the density of water, and Mimas 1.15
    times it.
    """
    snow = breakup_distance(_saturn.pull, quantity("0.5 g/cm^3"))
    mimas = breakup_distance(_saturn.pull, quantity("1.1501 g/cm^3"))
    return quantity("136780 km") < snow < quantity("186000 km") and mimas < quantity("186000 km")


@theorem
def a_telescope_waits_1_5_million_kilometres_behind_the_earth():
    """The James Webb telescope circles that place, and SOHO watches the Sun from the other one."""
    behind = balance_point(_sun.pull, _earth.pull, quantity("1 au"), 1)
    return quantity("1.48e6 km") < behind < quantity("1.52e6 km") and behind > 3 * _moon.half_length


@theorem
def two_equal_stars_have_no_small_balance():
    """With two equal bodies the formula is refused: one must be lighter."""
    return not balance_point.applies(_sun.pull, _sun.pull, quantity("1 au"), 1)


@theorem
def a_triangle_of_three_bodies_turns_as_one():
    """Put a light body at the same distance from two others as they are from each other.

    Their pulls then add up to exactly what keeps it circling with them, whatever they weigh
    (Lagrange, 1772). Over ten thousand rocks go around with Jupiter in this way.
    """

    def balances(heavy, light):
        """Whether the pulls on the light body are what keeps it circling."""
        # They stand at the corners of a triangle with sides of length 1, and circle `centre`.
        corners, rock = (
            [(exact(0), exact(0)), (exact(1), exact(0))],
            (exact("1/2"), sqrt(exact("3/4"))),
        )
        centre = light / (heavy + light), exact(0)

        # The pull of both on the light body.
        pulls = [exact(0)] * 2
        for weight, corner in zip((heavy, light), corners, strict=True):
            away = [c - r for c, r in zip(corner, rock, strict=True)]
            gap = sqrt(sum(x**2 for x in away))
            pulls = [p + weight * x / gap**3 for p, x in zip(pulls, away, strict=True)]

        # What circling `centre` needs: the pace squared, heavy + light, times
        # the distance.
        needed = [(heavy + light) * (c - r) for c, r in zip(centre, rock, strict=True)]
        return all(agrees(p, n) for p, n in zip(pulls, needed, strict=True))

    return balances(exact(1000), exact(1)) and balances(exact(3), exact(2))


def _wanders(ratio, rounds=8, steps=64):
    """Nudge a speck at the third corner, and see how far it gets from there in a few rounds.

    The other two are 1 apart and circle once in 2 pi, and one weighs `ratio` times the other. The
    speck is followed as someone sees it who turns with them.
    """
    # The share of the light body, and the third corner, as seen turning.
    light = 1 / (1 + exact(ratio))
    corner = exact("1/2") - light, middle(sqrt(exact("3/4"))).value

    def rule(state):
        """How place and velocity change, as seen by someone who turns along."""
        x, y, u, v = state
        pulls = [x + 2 * v, y - 2 * u]  # What turning does: it throws outwards and sideways.
        for weight, at in ((1 - light, -light), (light, 1 - light)):
            square = (x - at) ** 2 + y**2
            hold = weight / middle(square * sqrt(square)).value
            pulls = [pulls[0] - hold * (x - at), pulls[1] - hold * y]
        return u, v, *pulls

    # Nudged by a thousandth, and followed for this many rounds.
    start = corner[0] + exact("0.001"), corner[1], exact(0), exact(0)
    states = _simulation.follow(rule, start, middle(2 * pi / steps).value, rounds * steps)
    return max(middle(sqrt((x - corner[0]) ** 2 + (y - corner[1]) ** 2)) for x, y, _, _ in states)


@theorem
def the_triangle_holds_if_one_body_is_much_heavier():
    """Balance is not enough, as a pencil on its tip shows. The speck has to stay when nudged.

    It does if one body weighs over 24.96 times as much as the other (Routh, 1875). The Sun weighs
    1047 Jupiters. Moved by a thousandth and followed for eight rounds, a speck stays within a
    twentieth with 26 times, and gets a third of the distance away with 24.
    """
    return _wanders(26) < exact("0.05") and _wanders(24) > exact("0.3")


@theorem
def the_moon_makes_the_day_longer():
    """Light sent to mirrors on the Moon shows that it leaves by 38.30 mm a year.

    The turning that it gains is lost by the Earth, and the day grows by 2.1 milliseconds in a
    century. The same model of the tides gives 2.395 with the tides of the Sun, which take turning
    away too (Williams and Boggs, Celest. Mech. Dyn. Astron. 126, 89, 2016).
    """
    # How far the Moon moves away in a century.
    gone = measured("38.30(8) mm", "williams-boggs-2016") * 100
    longer = day_when_moon_is_at(_moon.half_length + gone) - _day
    return quantity("2.0 ms") < longer < quantity("2.395 ms")


@theorem
def in_the_end_the_day_is_as_long_as_the_month():
    """Both will be 47 of our days, with the Moon 1.4 times further away.

    Friction takes energy and leaves the turning, and this is where no more can be taken. That is
    why moons end up with one face to their planet. The lighter body gets there first, as ours has.
    """
    there = _locked_distance()

    # The energy stops falling as the Moon moves out there, and falls now.
    slope = _calculus.slope(energy_when_moon_is_at, there)
    nearby = _calculus.slope(energy_when_moon_is_at, _moon.half_length)
    return (
        quantity("46 day") < day_when_moon_is_at(there) < quantity("48 day")
        and exact("1.4") < there / _moon.half_length < exact("1.5")
        and agrees(slope / nearby, 0, within=exact("0.0001"))
        and nearby < 0 * nearby
    )


_EGGLETON = (
    "Eggleton, Approximations to the radii of Roche lobes, Astrophys. J. 268, 368 (1983), "
    "doi:10.1086/160960, equation 2: r_L = 0.49 q^(2/3) / (0.6 q^(2/3) + ln(1 + q^(1/3))), "
    "0 < q < infinity, to better than 1% of the integrated lobe volumes"
)


def _third_power_of(ratio, power):
    """q^(power / 3), for a mass ratio q above zero."""
    return exp(power * log(ratio) / 3)


_LENGTH, _DENSITY = quantity("1 m"), quantity("1 kg/m^3")

# Eggleton's fit is good to 1%: the lobe it gives, with that much either way.
_FIT = 1 + exact("0.01") * Quantity.bounded(exact(0), (0,) * 7, exact(1))


def _of_kind(x, unit):
    """Whether x is a quantity of the same dimension as unit."""
    return isinstance(x, Quantity) and x.dimension == unit.dimension


def _plain_ratio(ratio):
    """Refuse a mass ratio that is not a plain number."""
    if isinstance(ratio, bool) or not isinstance(ratio, int | type(exact(1))):
        raise ChemError(f"the mass ratio must be a plain number, not {ratio!r}")


def _mass_ratio(ratio):
    """Refuse a mass ratio that is not a plain number above zero."""
    _plain_ratio(ratio)
    if not ratio > 0:
        raise ChemError(f"the mass ratio must be above zero, not {ratio!r}")


def roche_lobe_share(ratio):
    """r_L / a = 0.49 q^(2/3) / (0.6 q^(2/3) + ln(1 + q^(1/3))): the radius of the sphere with
    the volume of a star's Roche lobe, as a share of the distance a between the two stars. `ratio`
    q is the mass of this star over the mass of the other."""
    _mass_ratio(ratio)
    two_thirds = _third_power_of(ratio, 2)
    return (
        exact("0.49")
        * two_thirds
        / (exact("0.6") * two_thirds + log(1 + _third_power_of(ratio, 1)))
    )


def filling_period(density, ratio):
    """The period of a pair whose star just fills its Roche lobe at mean density rho: Kepler's
    law with M = 4/3 pi rho (r_L a)^3 gives P = sqrt(3 pi / (G rho) q / (1 + q)) r_L^(-3/2), so
    P rho^(1/2) depends on q alone (Eggleton 1983, equation 3)."""
    if not (_of_kind(density, _DENSITY) and density > 0 * density):
        raise ChemError(f"a star needs a mass per volume above zero, not {density!r}")
    share = roche_lobe_share(ratio)
    return sqrt(3 * pi / (_gravity * density) * ratio / (1 + ratio)) / sqrt(share**3)


def _lobe_range(radius, separation, ratio):
    """The mass ratio is a number above zero, the radius and the distance are lengths, the radius
    is not below zero, and the stars are a distance above zero apart: two points of mass on a
    circular orbit, each turning with it."""
    _plain_ratio(ratio)
    return (
        ratio > 0
        and _of_kind(radius, _LENGTH)
        and _of_kind(separation, _LENGTH)
        and 0 * separation < separation
        and 0 * radius <= radius
    )


@law(when=_lobe_range, source=_EGGLETON)
def roche_lobe(radius, separation, ratio):
    """A star in a close pair can swell only to its Roche lobe, whose volume is that of a sphere
    of radius r_L a, with r_L = 0.49 q^(2/3) / (0.6 q^(2/3) + ln(1 + q^(1/3))).

    `radius` is the radius of the sphere, `separation` a the distance between the two stars, and
    `ratio` q the mass of this star over the mass of the other. Approximate: a fit, to better
    than 1%, to lobe volumes found for two points of mass on a circular orbit, each turning with
    it; past its lobe, the star's gas flows to the other star.
    """
    return agrees(radius / separation, roche_lobe_share(ratio) * _FIT)


@theorem
def eggletons_fit_keeps_within_one_percent_of_his_integrated_lobes():
    """Eggleton's table 1, from his integrations of the lobe volumes: 0.7817 for q = 1000, 0.5803
    for 10, 0.3799 for 1, 0.2054 for 0.1, and 0.0482 for 0.001. The fit is within 1% of each, so
    the law takes his lobe for equal stars as well as its own, and not one half the distance."""
    table = [
        (1000, exact("0.7817")),
        (10, exact("0.5803")),
        (1, exact("0.3799")),
        (exact("0.1"), exact("0.2054")),
        (exact("0.001"), exact("0.0482")),
    ]
    apart = quantity("1 au")
    return (
        all(abs(roche_lobe_share(q) / r - 1) < exact("0.01") for q, r in table)
        and roche_lobe(exact("0.3799") * apart, apart, 1)
        and roche_lobe(roche_lobe_share(1) * apart, apart, 1)
        and not roche_lobe(exact("0.5") * apart, apart, 1)
    )


@theorem
def a_star_that_fills_its_lobe_has_a_period_set_by_its_density():
    """Kepler's law gives P rho^(1/2) = 0.1375 days (g/cm^3)^(1/2) (q / (1 + q))^(1/2)
    r_L^(-3/2), Eggleton's equation 3, and for 0.01 <= q <= 1, as in cataclysmic binaries, it is
    within 0.41 to 0.45 days (g/cm^3)^(1/2), near the 0.43 of the paper."""
    gram_per_cc = quantity("1 g/cm^3")
    unit = quantity("1 day") ** 2 * gram_per_cc
    constant = 3 * pi / (_gravity * gram_per_cc) / quantity("1 day") ** 2
    steps = [exact("0.01"), exact("0.03"), exact("0.1"), exact("0.3"), 1]
    squares = [filling_period(gram_per_cc, q) ** 2 * gram_per_cc for q in steps]
    return abs(constant - exact("0.1375") ** 2) < exact("0.00005") and all(
        exact("0.41") ** 2 * unit < v < exact("0.45") ** 2 * unit for v in squares
    )


@theorem
def the_lobe_needs_a_mass_ratio_above_zero():
    """A case on each side of the range: for equal stars the lobe is 0.379 of the distance, and
    a ratio of zero, a pair with no distance between them, or a distance in seconds is outside
    it."""
    apart = quantity("1 au")
    share = roche_lobe_share(1)
    return (
        exact("0.378") < share < exact("0.380")
        and roche_lobe.applies(share * apart, apart, 1)
        and not roche_lobe.applies(share * apart, 0 * apart, 1)
        and not roche_lobe.applies(share * apart, apart, 0)
        and not roche_lobe.applies(share * quantity("1 s"), quantity("1 s"), 1)
    )
