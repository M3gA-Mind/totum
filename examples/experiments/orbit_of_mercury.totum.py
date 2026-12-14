"""The orbit of Mercury, whose last 43 arcseconds per century Newton could not explain.

The closest point of the orbit moves forward by about 575 arcseconds per century. The pull of
the other planets explains 532 of them. Einstein's curved spacetime gives the rest, which this
program finds by following Mercury along its path.
"""

# Einstein's curved spacetime, and Newton's orbits of the planets.
curved = use("curved_spacetime")
orbits = use("orbits")

# The Sun, a century of 36525 days, and the four planets nearest to it.
sun = orbits.sun
century = 36525 * quantity("1 day")
planets = {
    "Mercury": orbits.mercury_orbit,
    "Venus": orbits.venus_orbit,
    "Earth": orbits.earth_orbit,
    "Mars": orbits.mars_orbit,
}


def turn_per_century(path):
    """How far an orbit turns in a hundred years, in arcseconds, from the exact path."""
    laps = century / orbits.orbit_period(path.half_length, sun.pull)
    return curved.turn_from_geodesic(sun.pull, path) * laps / curved.arcsecond


# How far each orbit turns in a century, from curved spacetime alone. This is
# the prediction.
turns = {name: turn_per_century(path) for name, path in planets.items()}


@theorem
def einstein_gives_the_missing_43_arcseconds():
    """Park et al. (Astron. J. 153, 121, 2017) work out 42.98 for the same orbit.

    That is a prediction as well. What was seen is in `solar_system`, with its errors.
    """
    return abs(turns["Mercury"] - exact("42.98")) < exact("0.01")


@theorem
def newtons_orbit_closes():
    """In flat space with Newton's gravity, Mercury returns to where it began."""
    path = orbits.mercury_orbit
    return agrees(orbits.distance_at(path, 0 * pi), orbits.distance_at(path, 2 * pi))


@theorem
def mercury_turns_most():
    """It is closest to the Sun, where space is curved most."""
    return all(turns[name] < turns["Mercury"] / 4 for name in ("Venus", "Earth", "Mars"))


@theorem
def the_short_formula_is_good_enough_here():
    """The short formula of weak gravity is within 1% for Mercury."""
    path = orbits.mercury_orbit
    return curved.orbits_turn(curved.turn_from_geodesic(sun.pull, path), sun.pull, path)


# Prints:
#
#     Mercury: 42.98 arcseconds per century
#     Venus: 8.62 arcseconds per century
#     Earth: 3.84 arcseconds per century
#     Mars: 1.35 arcseconds per century
#
@main
def follow_the_planets():
    """Print how far each orbit turns in a century, by curved spacetime."""
    for name, turn in turns.items():
        print(f"{name}: {float(turn.value):.2f} arcseconds per century")
