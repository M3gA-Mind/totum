"""Pairs of stars seen through one of them: the spectroscopic mass function.

When only one star of a pair shows its lines, its light gives two numbers: the period P of the
orbit, and K, the largest speed at which the star comes toward us or goes away. Kepler's third
law turns them into a mass, the mass function f = P K^3 / (2 pi G) = (M_x sin i)^3 /
(M_x + M_c)^2, where M_c is the star that is seen, M_x its unseen partner, and i the tilt of the
orbit, 90 degrees when we see it edge on. As sin i is at most 1 and M_c at least 0, f is the
least that the unseen star can weigh. A mass function far above the mass of any neutron star is
the mark of a black hole: V404 Cygni's is about six suns.
"""

_constants = use("constants")
_G = _constants.gravitational
_stars = use("stars")
_degree = pi / 180

# Where the measured numbers of V404 Cygni come from.
use("sources")

_CASARES = (
    "Casares and Charles, Optical studies of V404 Cyg, the X-ray transient GS 2023+338 - IV. The "
    "rotation speed of the companion star, Mon. Not. R. Astron. Soc. 271, L5 (1994), "
    "doi:10.1093/mnras/271.1.L5, eq. 1 and table 2; Casares and Jonker, Mass measurements of "
    "stellar and intermediate-mass black holes, Space Sci. Rev. 183, 223 (2014), "
    "doi:10.1007/s11214-013-0030-6, arXiv:1311.5118, eq. 1"
)


def _need_above_zero(**values):
    """Refuse a value that is zero or less, and say which."""
    for name, value in values.items():
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")


def _tilted(tilt):
    """Refuse a tilt that is not above 0 and at most 90 degrees."""
    if not 0 < tilt <= 90:
        raise ChemError(f"the tilt must be above 0 and at most 90 degrees: it is {tilt}")


def mass_function(period, speed):
    """f = P K^3 / (2 pi G): the mass that the period and the largest line-of-sight speed of the
    seen star give, for a circular orbit (Casares and Charles 1994, eq. 1)."""
    for value, unit, name in ((period, "s", "period"), (speed, "m/s", "speed")):
        if not (isinstance(value, Quantity) and value.dimension == quantity(f"1 {unit}").dimension):
            raise ChemError(f"the {name} must be a quantity in {unit} or its kind: {value!r}")
    _need_above_zero(period=period, speed=speed)
    return period * speed**3 / (2 * pi * _G)


def mass_function_of(unseen, seen, tilt):
    """(M_x sin i)^3 / (M_x + M_c)^2: the same number from the two masses and the tilt, in
    degrees."""
    _need_above_zero(unseen=unseen)
    if seen < 0 * seen:
        raise ChemError(f"the seen mass must not be below zero: it is {seen}")
    _tilted(tilt)
    return (unseen * sin(tilt * _degree)) ** 3 / (unseen + seen) ** 2


def unseen_mass(function, ratio, tilt):
    """M_x = f (1 + q)^2 / sin^3 i: the unseen mass, given the mass function, the ratio
    q = M_c / M_x of the seen mass to it, and the tilt in degrees."""
    _need_above_zero(function=function)
    if ratio < 0:
        raise ChemError(f"the mass ratio must not be below zero: it is {ratio}")
    _tilted(tilt)
    return function * (1 + ratio) ** 2 / sin(tilt * _degree) ** 3


def _seen_going_round(function, period, speed):
    """A period and a speed above zero, in units of time and of speed: a star seen going round."""
    return all(
        isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension and x > 0 * x
        for x, unit in ((period, "s"), (speed, "m/s"))
    )


@law(when=_seen_going_round, source=_CASARES)
def spectroscopic_mass_function(function, period, speed):
    """The mass function of a single-lined pair is P K^3 / (2 pi G).

    Approximate: the orbit is a circle, as the orbits of close pairs soon become, and K is the
    speed of the centre of the seen star; a star that fills its Roche lobe and is lit by its
    partner can show a K a little off its centre's.
    """
    return agrees(function, mass_function(period, speed))


# V404 Cygni, a black hole and a K0 star in 6.47 days (Casares and Charles 1994, table 2).
_PERIOD = measured("6.4714(1) day", "casares-charles-1994")
_SPEED = measured("208.5(7) km/s", "casares-charles-1994")
_FUNCTION = measured("6.08(6)", "casares-charles-1994")


@theorem
def keplers_third_law_turns_the_speed_of_one_star_into_the_mass_function():
    """Two stars of 7 and 1/2 suns a distance a apart go round in P^2 = 4 pi^2 a^3 / (G M). The
    seen one circles the centre at a M_x / M, and at a tilt i its speed along our line of sight
    is K = 2 pi (a M_x / M) sin i / P. P K^3 / (2 pi G) is then (M_x sin i)^3 / M^2, at tilts of
    90, 60 and 30 degrees."""
    unseen, seen = 7 * _stars.solar_mass, _stars.solar_mass / 2
    gap, total = quantity("2e10 m"), unseen + seen
    period = 2 * pi * sqrt(gap**3 / (_G * total))
    for tilt in (90, 60, 30):
        speed = 2 * pi * gap * unseen / total * sin(tilt * _degree) / period
        if not agrees(mass_function(period, speed), mass_function_of(unseen, seen, tilt)):
            return False
    return True


@theorem
def v404_cygni_holds_more_than_six_suns_in_the_dark():
    """P = 6.4714 days and K = 208.5 km/s give a mass function of 6.08 suns, as measured. With
    the seen star at least 0.055 of the unseen one and a tilt of at most 80 degrees, which the
    lack of X-ray eclipses sets, the unseen star holds more than 6.5 suns: no neutron star is so
    heavy (Casares and Charles 1994, sections 3 and 4). A speed given as a length is not a star
    going round, and the law does not apply to it."""
    function = mass_function(_PERIOD, _SPEED) / _stars.solar_mass
    law = spectroscopic_mass_function
    return (
        agrees(function, _FUNCTION)
        and law(_FUNCTION * _stars.solar_mass, _PERIOD, _SPEED)
        and not law.applies(_FUNCTION * _stars.solar_mass, _PERIOD, quantity("208.5 km"))
        and unseen_mass(function, exact("0.055"), 80) > exact("6.5")
    )


@theorem
def the_mass_function_is_the_least_the_unseen_star_can_weigh():
    """f (1 + q)^2 / sin^3 i is f itself when the seen star weighs nothing and the orbit is edge
    on, and more for any heavier seen star or smaller tilt."""
    f = exact(6)
    return agrees(unseen_mass(f, 0, 90), f) and all(
        unseen_mass(f, ratio, tilt) > f
        for ratio, tilt in ((exact("0.1"), 90), (0, 60), (exact("0.5"), 30))
    )
