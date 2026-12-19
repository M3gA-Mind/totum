"""Starlight bends around the Sun: the eclipse that made Einstein famous.

When the Sun is covered, stars beside it can be photographed, and they seem to have moved outwards.
There were three forecasts. Light feels nothing; it falls like any other body, as Newton would
have it; or, as Einstein says, space is curved as well as time, which doubles the angle.

Two teams went to Sobral in Brazil and to the island of Principe, on 29 May 1919 (Dyson,
Eddington, and Davidson, Phil. Trans. R. Soc. A 220, 291).

Here a ray is followed past the Sun under each rule, one small turn after another. Then seven stars
are put where they stood that day, their light is sent past the Sun, and the plates are made and
measured again a thousand times, with the errors of the real ones.
"""

# Library programs: curved space and time, the equation of Einstein, the Sun,
# and tools to simulate. c is the speed of light.
source("dyson-1920", "Dyson, Eddington and Davidson, eclipse of 29 May 1919 (1920)", year=1920)
source("shapiro-2004", "Shapiro et al., PRL 92, 121101 (2004)", year=2004)

curved = use("curved_spacetime")
einstein = use("einstein_equations")
orbits = use("orbits")
simulation = use("simulation")
c = use("constants").speed_of_light

# The Sun, with its pull and radius, and an arcsecond: a 3600th of a degree.
sun, arcsecond = orbits.sun, curved.arcsecond


def follow_past(pull, closest, rule, steps=400):
    """The angle by which a ray is turned that comes this close to a mass.

    A path around a centre is told by 1 / distance, here `near`, which is 1 at the closest point.
    Without a mass it changes as near'' = -near, a straight line, and it is at 0, endlessly far
    away, after a quarter turn. `rule` adds what the mass does. How far the ray has turned when it
    gets to 0 is half of the answer, as it came in the same way.
    """
    # How strong the pull is where the ray passes, with no unit. For the Sun it
    # is about 2e-6.
    small = simulation.middle(pull / (c**2 * closest)).value
    start, step = (exact(1), exact(0)), simulation.middle(pi / 2 / steps).value

    def bending(state):
        """How fast `near` and its slope change, as the ray turns."""
        near, slope = state
        return slope, -near + rule(small, near)

    # Follow it for a quarter turn, where a straight ray would be at 0. The turn
    # that it still needs to get there, twice over, is the bend.
    near, slope = simulation.follow(bending, start, step, steps)[-1]
    return 2 * near / -slope


def with_einstein(small, near):
    """In the spacetime around a mass (Schwarzschild), light is pulled more where it is nearer."""
    return 3 * small * near**2


def with_newton(small, near):
    """A body that passes at the speed of light, and falls as Newton says."""
    return small / (1 + 2 * small)


# The two predictions, for a ray that grazes the edge of the Sun, in arcseconds.
bend = follow_past(sun.pull, sun.radius, with_einstein) / arcsecond
newton = follow_past(sun.pull, sun.radius, with_newton) / arcsecond

# The seven stars on the plates from Sobral: the distance from the middle of the Sun, in radii of
# the Sun, how far outwards each seemed to move, in arcseconds, and the probable error of that
# (Bauer, Science 51, 581, 1920, from the numbers of the expedition).
stars = [
    tuple(exact(x) for x in row.split())
    for row in (
        "1.99 1.02 0.02",
        "2.04 0.97 0.05",
        "2.35 0.84 0.03",
        "3.27 0.54 0.05",
        "4.34 0.56 0.04",
        "5.19 0.32 0.05",
        "5.38 0.20 0.06",
    )
]
probable = exact("1.48")  # A standard error is this many probable ones, which hold half of all.


def at_the_edge(moved):
    """The shift that a star at the edge of the Sun would have, from those of the seven.

    Both rules make it fall off as one over the distance. This is the best such curve.
    """
    top = sum(shift / far for (far, *_), shift in zip(stars, moved, strict=True))
    return top / sum(1 / far**2 for far, *_ in stars)


# What the seven measured stars give at the edge of the Sun.
read_off = at_the_edge([moved for _, moved, _ in stars])


def plates(angle, seed):
    """Make and measure the plates a thousand times, in a world where light turns by this angle."""
    # Each star moves by the angle over its distance, plus a random error like
    # that of its plate.
    dice, angle = simulation.Dice(seed), simulation.middle(angle).value
    return [
        at_the_edge([angle / far + probable * error * dice.scatter() for far, _, error in stars])
        for _ in range(1000)
    ]


# A thousand sets of plates in each of three worlds: light does not bend, bends
# as Newton says, or bends as Einstein says. Each world has its own seed, so the
# dice are the same every run.
worlds = {
    "nothing": plates(quantity("0 m") / quantity("1 m"), 1),
    "Newton": plates(newton, 2),
    "Einstein": plates(bend, 3),
}

# The paper gives probable errors, which hold half of all results. A standard error is 1.48 times
# that. These are in arcseconds, at the edge of the Sun.
# Dyson et al. 1920, 4-inch lens: 1.98 with a probable error of 0.12
sobral = measured("1.98(18)", "dyson-1920")
# Dyson et al. 1920: 1.61 with a probable error of 0.30
principe = measured("1.61(45)", "dyson-1920")

# Radio telescopes across the Earth measured 541 distant sources, as a share of the forecast.
radio = measured("0.99992(23)", "shapiro-2004")


@theorem
def the_spacetime_used_here_solves_the_equation_of_einstein():
    """Around a mass, the curvature that the equation speaks of is zero. It is worked out here."""
    return einstein.empty_space(einstein.Curvature(einstein.kerr(1, 0), (0, 10, 0, 0)))


@theorem
def einstein_forecasts_1_75_arcseconds():
    """The exact path and his short formula agree to a few parts in a million."""
    short = curved.bend_of_light(sun.pull, sun.radius) / arcsecond
    return abs(bend - exact("1.75")) < exact("0.002") and abs(bend / short - 1) < exact("1e-5")


@theorem
def newton_forecasts_half_of_that():
    """A body falling as Newton says turns by 0.87 arcseconds, half as much."""
    return abs(newton - exact("0.87")) < exact("0.01") and abs(bend / newton - 2) < exact("1e-4")


@theorem
def following_the_ray_and_summing_its_turn_agree():
    """`curved_spacetime` adds up the same path as one integral, with a guaranteed bound."""
    return abs(curved.bend_from_path(sun.pull, sun.radius) / arcsecond / bend - 1) < exact("1e-6")


@theorem
def the_seven_stars_give_the_angle_at_the_edge():
    """1.95 from this simple curve, where the authors found 1.98 with more care for each plate."""
    return abs(read_off - exact("1.98")) < exact("0.05")


@theorem
def no_world_of_newton_makes_plates_like_these():
    """In a thousand tries none came near. But the plates do not sit well with Einstein either.

    By the scatter of the stars alone they are 3 errors too high for him, and 17 for Newton. So they
    had a fault common to all stars, and the authors did give the whole an error three times as
    large.
    """
    _, scatter = simulation.average(worlds["Einstein"])
    error = scatter * sqrt(len(worlds["Einstein"]))
    return (
        max(worlds["nothing"]) < max(worlds["Newton"]) < read_off - exact("0.8")
        and 3 < (read_off - bend) / error < 4
        and (read_off - newton) / error > 15
    )


@theorem
def sobral_agrees_with_einstein_and_rules_out_newton():
    """The best plates fit Einstein, and neither half of his angle nor none."""
    return (
        agrees(sobral, bend, within=exact("0.6"))
        and not agrees(sobral, newton)
        and not agrees(sobral, 0)
    )


@theorem
def principe_could_not_have_decided_it_alone():
    """Clouds left two plates. They fit Einstein better, but do not exclude Newton.

    A third instrument gave 0.93, which is nearer to Newton. Its stars were out of focus, and the
    authors set it aside and said so.
    """
    return (
        agrees(principe, bend, within=exact("1.4"))
        and agrees(principe, newton, within=exact("1.4"))
        and abs(principe.value - bend) < abs(principe.value - newton)
    )


@theorem
def radio_waves_have_settled_it_since():
    """Half the angle is now ruled out by a thousand times the error."""
    return agrees(radio, 1) and radio - newton / bend > 1000 * exact("0.00023")


# Prints:
#
#     Newton:    0.88 arcseconds
#     Einstein:  1.75
#     Sobral:    1.98 ± 0.55
#     Principe:  1.61 ± 1.4
#     seven stars at Sobral: 1.95
#     plates made in the world of nothing:  -0.20 to 0.22
#     plates made in the world of Newton:   0.67 to 1.05
#     plates made in the world of Einstein: 1.52 to 1.94
#
@main
def compare_the_plates():
    """Print the forecasts, the measurements, and the plates of each world."""
    print(f"Newton:    {float(newton.value):.2f} arcseconds")
    print(f"Einstein:  {float(bend.value):.2f}")
    print(f"Sobral:    {sobral}")
    print(f"Principe:  {principe}")
    print(f"seven stars at Sobral: {float(read_off):.2f}")
    for name, found in worlds.items():
        low, high = float(min(found)), float(max(found))
        print(f"plates made in the world of {name + ':':9} {low:.2f} to {high:.2f}")
