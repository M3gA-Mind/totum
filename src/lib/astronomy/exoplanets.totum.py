"""Planets of other stars, and how they are found without being seen.

A star and its planet both circle the point between them, so the star comes and goes a little. Its
light shows how fast, and that gives the mass of the planet. If the planet also passes in front of
the star, the light dips, and that gives its size. Mass and size together tell gas from rock.

`pull` is a mass times the gravitational constant, as in `orbits`.
"""

from totum.numbers.units import middle

use("sources")

_bodies = use("interacting_bodies")
_constants = use("constants")
_orbits = use("orbits")
_stars = use("stars")
_system = use("solar_system")

# The Sun, Jupiter, and the Earth, as `orbits` gives them.
_sun, _jupiter, _earth = _orbits.sun, _orbits.jupiter, _orbits.earth


def _follow_the_star(star, planet, half_length, eccentricity):
    """Let a star and a planet circle each other, step by step, and watch how fast the star goes."""
    # Start with the planet nearest to the star, where it is fastest.
    both = star + planet
    near = half_length * (1 - eccentricity)
    fast = _orbits.orbit_speed(near, half_length, both)
    still = 0 * fast

    # Seen from the point between them. Weighing each by its own pull makes gravity 1.
    pair = [
        _bodies.body(star, (-near * planet / both, 0 * near), (still, -fast * planet / both)),
        _bodies.body(planet, (near * star / both, 0 * near), (still, fast * star / both)),
    ]

    # The star's speed along one line, as both are followed through an orbit.
    # Half the spread of those speeds is the wobble.
    speeds = [middle(pair[0].velocity[1])]
    speeds += [middle(now[0].velocity[1]) for _, _, now in _orbits.follow_past(pair, both, 100)]
    return (max(speeds) - min(speeds)) / 2


def _bound(star, planet, half_length, eccentricity):
    """The eccentricity is at most 0.9, and the orbit is over 1000 times larger than pull / c^2."""
    return 0 <= eccentricity <= exact("0.9") and (star + planet) * 1000 < half_length * (
        _constants.speed_of_light**2
    )


# The size of the orbit of HD 209458 b, the planet below: one case to try.
_hd = quantity("0.04707 au")


@reduction(
    of=_follow_the_star,
    when=_bound,
    tried=[
        (
            _sun.pull,
            _jupiter.pull,
            _orbits.jupiter_orbit.half_length,
            _orbits.jupiter_orbit.eccentricity,
        ),
        (_sun.pull, _earth.pull, quantity("1 au"), exact(0)),
        (_sun.pull, _jupiter.pull, _hd, exact("1/2")),
        (_sun.pull, 4 * _jupiter.pull, quantity("0.45 au"), exact("0.9")),
    ],
    within=exact("0.001"),
)
def wobble_speed(star, planet, half_length, eccentricity):
    """How fast a star comes and goes because of its planet, for someone who sees the orbit edge-on.

    It is half of the difference between its largest and smallest speed towards us. If the orbit is
    tilted, less of it is seen.
    """
    both = star + planet

    # The star moves planet / both as fast as the two move against each other.
    return sqrt(both / (half_length * (1 - eccentricity**2))) * planet / both


def orbit_size(star, year, planet=None):
    """The size of an orbit, from the mass of the star and the time that one round takes."""
    if not year > 0 * year:
        raise ChemError(f"a year has to last longer than nothing, not {year}")
    both = star if planet is None else star + planet

    # Kepler's third law: a^3 = G M (T / 2 pi)^2. Then its cube root, in metres.
    cube = both * (year / (2 * pi)) ** 2
    return quantity("1 m") * exp(log(cube / quantity("1 m^3")) / 3)


def planet_from_wobble(star, speed, year, eccentricity=0):
    """The pull of a planet, from how its star comes and goes.

    Speed shows only the part of the motion that is towards us. So this is the least that the planet
    can have, and it is the true value if the orbit is seen edge-on.
    """
    if not 0 <= eccentricity < 1:
        raise ChemError(f"a closed orbit has an eccentricity from 0 to below 1, not {eccentricity}")
    if not (star > 0 * star and speed > 0 * speed):
        raise ChemError("this needs a star with a pull above zero, and a speed above zero")
    planet = 0 * star

    # The planet pulls on the star too, so its own pull is needed to find it. Each round leaves at
    # most two thirds of the error, and far less if the planet is light.
    for _ in range(200):
        size = orbit_size(star, year, planet)

        # The planet's pull that gives this speed, with the orbit of the last
        # guess.
        found = speed * sqrt((star + planet) * size * (1 - exact(eccentricity) ** 2))

        # Settled once a round changes it by under a part in 10^15.
        settled = abs(middle(found - planet)) < middle(found) / 10**15
        planet = found
        if settled:
            return planet
    raise ChemError("the planet would be far heavier than the star, so they have swapped roles")


def _in_front(dip, planet_radius, star_radius):
    """The planet is smaller than the star."""
    return planet_radius < star_radius


@law(when=_in_front, source="Winn, Transits and Occultations (2010), arXiv:1001.2010, Eq. (22)")
def a_planet_hides_its_share_of_the_star(dip, planet_radius, star_radius):
    """When a planet is wholly in front of its star, the light drops by the ratio of their areas.

    Approximate: stars are brighter in the middle than at the edge, so a dip is up to a few tenths
    deeper or shallower than this. The planet is taken to give off no light.
    """
    return agrees(dip, hidden_share(planet_radius, star_radius))


def _has_size(radius):
    """Refuse a body whose radius is not above zero."""
    if not radius > 0 * radius:
        raise ChemError(f"a body needs a radius above zero, not {radius}")


def hidden_share(planet_radius, star_radius):
    """The share of the light of a star that a planet in front of it hides."""
    _has_size(planet_radius)
    if not planet_radius < star_radius:
        raise ChemError("this is for a planet that is smaller than its star")
    return (planet_radius / star_radius) ** 2


def chance_to_pass(star_radius, half_length):
    """The chance that a planet on a circle passes in front of its star, as seen from here."""
    _has_size(star_radius)
    if not star_radius < half_length:
        raise ChemError("the planet would be inside the star")
    return star_radius / half_length


def warmth(star_temperature, star_radius, half_length, reflected_share=0):
    """How warm a planet is on average, without air that keeps heat in."""
    if not star_temperature > 0 * star_temperature:
        raise ChemError(f"a star needs a temperature above zero, not {star_temperature}")
    _has_size(star_radius)

    # Only the brightness of the star is needed.
    star = thing("star", brightness=_stars.brightness(star_radius, star_temperature))
    return _stars.planet_temperature(star, half_length, reflected_share)


# A star in Pegasus and its planet. The mass of the star is from how stars of its colour work. The
# rest of the first block is from its light (Torres, Winn, and Holman, ApJ 677, 1324, 2008).
hd_209458 = thing(
    "HD 209458",
    pull=measured("1.119(33)", "torres-winn-holman-2008") * _sun.pull,
    temperature=measured("6065(50) K", "torres-winn-holman-2008"),
    year=quantity("3.524746 day"),
    speed=measured("84.67(70) m/s", "torres-winn-holman-2008"),
    planet_over_star=measured("0.12086(10)", "torres-winn-holman-2008"),
    orbit_over_star=measured("8.76(4)", "torres-winn-holman-2008"),
)


@theorem
def jupiter_moves_the_sun_at_walking_pace_and_the_earth_at_that_of_a_snail():
    """12.5 m/s, about as fast as a sprinter, and 9 cm/s."""
    by_jupiter = wobble_speed(
        _sun.pull,
        _jupiter.pull,
        _orbits.jupiter_orbit.half_length,
        _orbits.jupiter_orbit.eccentricity,
    )
    by_earth = wobble_speed(_sun.pull, _earth.pull, quantity("1 au"), exact("0.0167"))
    return quantity("12.4 m/s") < by_jupiter < quantity("12.6 m/s") and quantity(
        "8.9 cm/s"
    ) < by_earth < quantity("9 cm/s")


@theorem
def the_wobble_gives_the_planet_back():
    """Work out the speed for a heavy planet on a long orbit, and find the planet from it."""
    # Five Jupiters, on an orbit with a half-length of 2 au and eccentricity
    # 0.3.
    planet, e = 5 * _jupiter.pull, exact("0.3")
    size = quantity("2 au")
    year = _orbits.two_body_period(size, e, _sun.pull, planet)
    speed = wobble_speed(_sun.pull, planet, size, e)
    return abs(planet_from_wobble(_sun.pull, speed, year, e) / planet - 1) < exact("1e-9")


@theorem
def a_planet_that_leaves_makes_no_steady_wobble():
    """With an eccentricity of 1 the planet never comes back.

    So the formula for the wobble is refused.
    """
    return not wobble_speed.applies(_sun.pull, _earth.pull, quantity("1 au"), exact(1))


@theorem
def two_ways_to_measure_a_star_agree():
    """How wide is HD 209458? Its planet and its light give the same answer, to 5%.

    The time that the planet takes gives the size of its orbit, and the shape of the dip says that
    this is 8.76 times the radius of the star. Its light and its distance give 1.20(5) suns (del
    Burgo and Allende Prieto, MNRAS 463, 1400, 2016).
    """
    star = hd_209458

    # By the planet: the size of its orbit, over 8.76 radii of the star.
    by_planet = orbit_size(star.pull, star.year) / star.orbit_over_star / _sun.radius
    by_light = measured("1.20(5)", "del-burgo-allende-prieto-2016")
    return agrees(by_planet, by_light, within=exact("1/4")) and (
        abs(middle(by_planet / by_light) - 1) < exact("0.05")
    )


@theorem
def a_planet_lighter_than_cork_would_float():
    """HD 209458 b has 0.69 of the mass of Jupiter, and 1.4 times its radius.

    So it has about a third of the density of water, and is a ball of gas that is swollen by heat.
    """
    star = hd_209458

    # The planet's mass from the wobble, and its radius from the dip.
    pull = planet_from_wobble(star.pull, star.speed, star.year)
    star_radius = orbit_size(star.pull, star.year) / star.orbit_over_star
    made = thing("planet", pull=pull, radius=star.planet_over_star * star_radius)
    return (
        abs(middle(pull / _jupiter.pull) - exact("0.685")) < exact("0.015")
        and abs(middle(made.radius / _jupiter.radius) - exact("1.359")) < exact("0.02")
        and quantity("0.3 g/cm^3") < middle(_system.density(made)) < quantity("0.37 g/cm^3")
    )


@theorem
def a_year_of_three_days_is_hot():
    """It should be at about 1450 K, as hot as lava.

    Its glow was the first that was seen of such a planet, and has the brightness of 1130(150) K at
    a wavelength of 24 um (Deming et al., Nature 434, 740, 2005). That is cooler, but within a
    third. Its air does not let light of every colour out from the same depth.
    """
    star = hd_209458

    # The star's radius is the size of the orbit over 8.76.
    size = orbit_size(star.pull, star.year)
    found = warmth(star.temperature, size / star.orbit_over_star, size)
    seen = measured("1130(150) K", "deming-2005")
    return quantity("1430 K") < middle(found) < quantity("1470 K") and middle(found) / middle(
        seen
    ) < exact("4/3")


@theorem
def another_earth_is_hard_to_find():
    """It would hide 84 millionths of a star like the Sun, for one star in 215."""
    radius = _system.planets["earth"].radius

    # The share it hides, and the chance that its orbit passes in front.
    dip = hidden_share(radius, _sun.radius)
    chance = chance_to_pass(_sun.radius, quantity("1 au"))
    return (
        exact("83e-6") < dip < exact("85e-6")
        and 214 < 1 / chance < 216
        and a_planet_hides_its_share_of_the_star(dip, radius, _sun.radius)
        and not a_planet_hides_its_share_of_the_star.applies(dip, 2 * _sun.radius, _sun.radius)
    )


@theorem
def the_nearest_planet_of_another_star_is_cooler_than_ours():
    """Proxima b goes around a star of 2900 K and 0.141 suns of radius, at 0.04848 au.

    The numbers are from Suarez Mascareno et al. (2025). It is twenty times closer to its star than
    we are to ours, and still gets less warmth than the Earth, as that star is so dim.
    """
    # Proxima b: the size of its orbit, and the radius of its star.
    size, radius = quantity("0.04848 au"), exact("0.141") * _sun.radius
    there = warmth(quantity("2900 K"), radius, size)
    here = warmth(_sun.temperature, _sun.radius, quantity("1 au"))
    return quantity("200 K") < there < here


# How long a transit lasts, and how far from the middle of the star the planet crosses.
_TRANSIT = (
    "Seager and Mallen-Ornelas, A unique solution of planet and star parameters from an"
    " extrasolar planet transit light curve, ApJ 585, 1038 (2003), doi:10.1086/346105,"
    " arXiv:astro-ph/0206228, eqs. 2 to 4, 7 and 18"
)


def _arcsin(x):
    """The angle whose sine is x, for x from 0 to below 1."""
    return atan(x / sqrt(1 - x**2))


def impact_parameter(half_length, cosine, star_radius):
    """b = a cos i / R*: how far from the star's middle the planet crosses, in radii (eq. 7)."""
    _has_size(star_radius)
    if not (half_length > star_radius and 0 <= cosine <= 1):
        raise ChemError("the orbit must be wider than the star, and cos i from 0 to 1")
    return half_length * cosine / star_radius


def transit_duration(year, half_length, star_radius, planet_radius, impact, inside=False):
    """t = (P / pi) arcsin((R* / a) sqrt((1 +- Rp / R*)^2 - b^2) / sin i), for a circular orbit.

    With `inside` it is the flat bottom, from second to third contact, with 1 - Rp / R*;
    otherwise the whole transit, first to fourth contact, with 1 + Rp / R* (eqs. 2 and 3).
    """
    hidden_share(planet_radius, star_radius)  # refuses a planet that is not smaller than its star
    k = planet_radius / star_radius
    if not (year > 0 * year and half_length > star_radius + planet_radius and impact >= 0):
        raise ChemError("this needs a year, an orbit wider than star and planet, and b from 0 up")
    edge = (1 - k if inside else 1 + k) ** 2 - impact**2
    if not edge > 0:
        raise ChemError(f"with b = {impact} the planet does not cross that far onto the star")
    sine_i = sqrt(1 - (impact * star_radius / half_length) ** 2)
    return year / pi * _arcsin(star_radius / half_length * sqrt(edge) / sine_i)


def _a_planet_that_crosses(duration, year, half_length, star_radius, planet_radius, impact):
    """The orbit is a circle wider than the star and planet together, the planet is smaller
    than the star, and b is from 0 to below 1 + Rp / R*, so that it crosses the disc."""
    try:
        transit_duration(year, half_length, star_radius, planet_radius, impact)
    except ChemError, TypeError, AttributeError:
        return False
    return duration > 0 * year


@law(when=_a_planet_that_crosses, source=_TRANSIT)
def transit_lasts(duration, year, half_length, star_radius, planet_radius, impact):
    """A planet on a circle crosses its star in (P / pi) arcsin(R* sqrt((1 + k)^2 - b^2) / a sin i).

    The orbit is a circle wider than the star and planet together, the planet is smaller
    than the star, and b is from 0 to below 1 + Rp / R*, so that it crosses the disc. Here
    k = Rp / R*, b = a cos i / R* and sin i = sqrt(1 - (b R* / a)^2). The planet covers the arc
    of its orbit along which its disc touches the star's, a chord of half length
    R* sqrt((1 + k)^2 - b^2) seen from a distance a, so a crossing far from the middle is
    shorter. The star is a sharp disc: limb darkening rounds the edges of a real light curve.
    """
    found = transit_duration(year, half_length, star_radius, planet_radius, impact)
    return agrees(duration, found)


# Seager and Mallen-Ornelas's example (section 4): a three-day planet round a star like the Sun,
# hiding 2% of it.
_THREE_DAYS = quantity("3 day")
_SUN_R = _sun.radius
_CLOSE = orbit_size(_sun.pull, _THREE_DAYS)
_HIDING = sqrt(exact("0.02")) * _SUN_R


@theorem
def a_planet_crossing_further_out_has_a_shorter_flatter_dip():
    """For b = 0.2 the flat bottom is 0.74 of the transit, and for b = 0.7 it is 0.55 (section 4).

    The whole transit is 2.95 hours at b = 0.2 and 2.37 hours at b = 0.7.
    """
    shares = []
    for b in (exact("0.2"), exact("0.7")):
        whole = transit_duration(_THREE_DAYS, _CLOSE, _SUN_R, _HIDING, b)
        flat = transit_duration(_THREE_DAYS, _CLOSE, _SUN_R, _HIDING, b, inside=True)
        shares.append((whole, flat / whole))
    (near, near_share), (far, far_share) = shares
    hour = quantity("1 h")
    return (
        abs(near_share - exact("0.74")) < exact("0.01")
        and abs(far_share - exact("0.55")) < exact("0.01")
        and exact("2.9") < near / hour < exact("3.0")
        and exact("2.3") < far / hour < exact("2.4")
        and transit_lasts(near, _THREE_DAYS, _CLOSE, _SUN_R, _HIDING, exact("0.2"))
        and not transit_lasts(far, _THREE_DAYS, _CLOSE, _SUN_R, _HIDING, exact("0.2"))
    )


@theorem
def the_light_curve_gives_back_the_density_of_the_star():
    """Eq. 18, a / R* = (2 P / pi) dF^(1/4) / sqrt(t_T^2 - t_F^2), gives 8.71 for the true 8.75.

    With Kepler's law (eq. 4) that is a density of 3 pi (a / R*)^3 / (G P^2), within 2% of the
    Sun's 1.41 g/cm^3, from the transit at b = 0.2 alone. The formula takes the star to be
    small beside the orbit.
    """
    whole = transit_duration(_THREE_DAYS, _CLOSE, _SUN_R, _HIDING, exact("0.2"))
    flat = transit_duration(_THREE_DAYS, _CLOSE, _SUN_R, _HIDING, exact("0.2"), inside=True)
    reach = 2 * _THREE_DAYS / pi * sqrt(sqrt(exact("0.02"))) / sqrt(whole**2 - flat**2)
    # G times a density: what the light curve gives, and the Sun's pull over its volume.
    found = 3 * pi * reach**3 / _THREE_DAYS**2
    sun = _sun.pull / (4 * pi * _SUN_R**3 / 3)
    return (
        abs(reach / (_CLOSE / _SUN_R) - 1) < exact("0.01")
        and abs(found / sun - 1) < exact("0.02")
        and exact("8.7") < _CLOSE / _SUN_R < exact("8.8")
    )


@theorem
def a_planet_that_misses_the_disc_makes_no_transit():
    """At b = 1.2 a planet with k = 0.14 passes beside the star and the law refuses it."""
    hour = quantity("1 h")
    return (
        not transit_lasts.applies(hour, _THREE_DAYS, _CLOSE, _SUN_R, _HIDING, exact("1.2"))
        and not transit_lasts.applies(hour, _THREE_DAYS, _SUN_R / 2, _SUN_R, _HIDING, 0)
        and not transit_lasts.applies(hour, _THREE_DAYS, _CLOSE, _SUN_R, 2 * _SUN_R, 0)
        and impact_parameter(_CLOSE, 0, _SUN_R) == 0
    )
