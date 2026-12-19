"""A star that circles the black hole in the middle of our galaxy (2002 to 2020).

In the middle of the Milky Way something gives off radio waves and hardly any light. A star called
S2 goes around it once in 16 years. Two groups followed it for decades, led by Reinhard Genzel and
Andrea Ghez, who shared the Nobel Prize in 2020.

The size of the orbit and its period give the mass in the middle, as they do for the Sun. In May
2018 the star came closest, at almost 3% of the speed of light. That was a test of Einstein: its
light had to come out redder than its speed explains, and its orbit had to turn a little.

The numbers are the fit of the GRAVITY Collaboration, A&A 636, L5 (2020), table E.1. The mass below
is worked out from the size and the period in that fit, so it has to agree with the mass given
there, and only shows that Kepler's law was at work. The two tests are different: there they let
the strength of each effect vary, and asked the star how strong it is.
"""

# The laws it builds on, the speed of light, and a degree in radians.
source("gravity-2018", "GRAVITY Collaboration, A&A 615, L15 (2018)", year=2018)
source("gravity-2020", "GRAVITY Collaboration, A&A 636, L5 (2020)", year=2020)

constants = use("constants")
curved = use("curved_spacetime")
expansion = use("expansion")
orbits = use("orbits")
relativity = use("relativity")
simulation = use("simulation")
c = constants.speed_of_light
middle = simulation.middle
degree = pi / 180

# The measured orbit of S2, from the fit: how far away it is, half the length of
# the orbit as an angle in the sky, its shape, its period, the year when it came
# closest, and three angles that set the orbit in space.
# GRAVITY Collaboration, A&A 636, L5 (2020), table E.1
away = measured("8246.7(93)", "gravity-2020") * expansion.parsec
half_length = measured("0.125058(44)", "gravity-2020") * curved.arcsecond * away
eccentricity = measured("0.884649(79)", "gravity-2020")
period = measured("16.0455(13) yr", "gravity-2020")
closest_in = exact("2018.379")
tilt, node, pericentre = (exact(x) * degree for x in ("134.567", "228.171", "66.263"))

# Kepler's third law, the other way round. The star weighs too little to matter.
pull = (2 * pi / period) ** 2 * half_length**3
suns = pull / orbits.sun.pull

# How close it comes, and how fast it goes there:
# `v^2 = G M (1 + e) / (a (1 - e))`.
closest = half_length * (1 - eccentricity)
fastest = sqrt(pull / half_length * (1 + eccentricity) / (1 - eccentricity))

# The path in curved spacetime with the same closest and furthest points, and how far it turns. That
# is followed without errors, and they are put in after. The mass comes from the size and the
# period, so the turn grows with size^2 / period^2 / (1 - eccentricity^2).
path = thing("orbit of S2", half_length=middle(half_length), eccentricity=middle(eccentricity))
grows = half_length**2 / period**2 / (1 - eccentricity**2)
turn = curved.turn_from_geodesic(middle(pull), path) / degree * 60 * (grows / middle(grows))

# Clocks run slow deep in the gravity of the hole, and slow if they move fast. Light is a clock.
deep = 1 - middle(curved.clock_rate(pull, closest))
moving = 1 - middle(sqrt(1 - (fastest / c) ** 2))

# Both grow with the square of the speed at the closest point, and so does their error. Written with
# the size and the period, so that no error counts twice.
squared = half_length**2 / period**2 * (1 + eccentricity) / (1 - eccentricity)
redder = (deep + moving) * c * (squared / middle(squared))


def plain(x):
    """The middle of a number, as an estimate without a bound."""
    found = middle(x)
    return found.value if isinstance(found, Quantity) else found


def place(year):
    """Where the star is in the sky, to the north and east of the hole, in arcseconds."""
    # The share of an orbit since it came closest, and the angle it would have
    # at an even pace.
    share = (year - closest_in) / exact("16.0455") % 1
    e = middle(eccentricity)
    around = middle(2 * pi * share)
    angle = around + e * middle(sin(around))
    for _ in range(12):  # Kepler's equation, with Newton's way to find a root.
        off = angle - e * middle(sin(angle)) - around
        angle = middle(angle - off / (1 - e * middle(cos(angle))))

    # Where it is along the orbit and across it, in arcseconds, then turned as
    # the three angles say.
    long = exact("0.125058")
    along = long * (cos(angle) - e)
    aside = long * sqrt(1 - e**2) * sin(angle)
    x = along * cos(pericentre) - aside * sin(pericentre)
    y = (along * sin(pericentre) + aside * cos(pericentre)) * cos(tilt)
    return middle(x * cos(node) - y * sin(node)), middle(x * sin(node) + y * cos(node))


def drawing(width=40, height=15):
    """The sky around the hole, north up and east left. Digits are the years from 2009 to 2018."""
    # A dot every two months from 2003, a digit at the start of each year, and
    # the hole in the middle.
    marks = [(place(exact(2003) + exact(n) / 6), ".") for n in range(96)]
    marks += [(place(exact(year)), str(year % 10)) for year in range(2009, 2019)]
    marks.append(((exact(0), exact(0)), "#"))

    # Rows of 0.015 arcseconds, columns of 0.0045, and each mark in its place.
    rows = [[" "] * width for _ in range(height)]
    for (north, east), mark in marks:
        row = round(plain((exact("0.2") - north) / exact("0.015")))
        column = round(plain((exact("0.06") - east) / exact("0.0045")))
        rows[row][column] = mark
    return ["".join(row).rstrip() for row in rows]


@theorem
def something_dark_weighs_4_million_suns():
    """As many suns would shine there, and nearly nothing does. The fit gives 4.261(12) million."""
    return agrees(suns, measured("4.261(12)e6", "gravity-2020"), within=100_000)


@theorem
def it_fits_between_the_planets():
    """The star passes at 119 times the distance of the Earth from the Sun, and hits nothing.

    That is still 1400 times the radius of a black hole with this mass.
    """
    radii = closest / curved.schwarzschild_radius(pull)
    return 118 < closest / quantity("1 au") < 121 and 1350 < radii < 1450


@theorem
def its_light_is_redder_than_its_speed_explains():
    """By 200 km/s, to within a tenth.

    The strength that the star itself asked for is 0.90, where Einstein says 1. Its errors
    are 0.09 by chance and 0.15 by method, and are combined here (GRAVITY Collaboration, A&A 615,
    L15, 2018). Newton says 0, which is five errors away.
    """
    # How strong the effect is next to Einstein's, as the light of the star
    # measured it.
    strength = measured("0.90(17)", "gravity-2018")
    return (
        abs(redder - quantity("200 km/s")) < quantity("20 km/s")
        and agrees(strength, exact(1), within=1)
        and strength > 0
    )


@theorem
def its_orbit_turns_by_a_fifth_of_a_degree_each_time():
    """It is 12.2 arcminutes, and the errors of the orbit allow for 0.14 more or less.

    The same paper works out 12.10 for Einstein. The strength that they found is 1.10(21) of that,
    and Newton says 0.
    """
    # How strong the turn is next to Einstein's, as measured, and the short
    # formula for weak gravity.
    strength = measured("1.10(21)", "gravity-2020")
    weak = curved.turn_per_orbit(middle(pull), path) / degree * 60
    return (
        abs(turn - 12) < exact("1/2")
        and agrees(turn, exact("12.10"), within=exact("0.2"))
        and abs(middle(turn) / middle(weak) - 1) < exact("0.002")
        and agrees(strength, exact(1), within=1)
        and strength > 0
    )


# Prints:
#     mass in the middle: 4.26 million suns
#     closest: 119 au, at 7738 km/s
#     redder by 206 km/s, of which 106 from gravity
#     the orbit turns by 12.2 arcminutes each time
#
#     the sky, 0.2 arcseconds across: # is the hole, digits are 2009 to 2018
#
#                     .9.0
#                .....    ..1.2
#             ...             ..3
#            ..                 ..
#           ..                   4.
#          ..                     5
#          .                      .
#          .                      6
#          .                      .
#          .                     7
#           .                   ..
#            .                ..
#              .   #        8.
#                    .   .
@main
def follow_the_star():
    """Print what the orbit says of the hole, and draw the star in the sky."""
    print(f"mass in the middle: {float(middle(suns / 1_000_000).value):.2f} million suns")
    print(f"closest: {float(middle(closest / quantity('1 au')).value):.0f} au,", end=" ")
    print(f"at {float(middle(fastest / quantity('1 km/s')).value):.0f} km/s")
    print(f"redder by {float(middle(redder / quantity('1 km/s')).value):.0f} km/s", end=", ")
    print(f"of which {float(middle(deep * c / quantity('1 km/s')).value):.0f} from gravity")
    print(f"the orbit turns by {float(middle(turn).value):.1f} arcminutes each time")
    print()
    print("the sky, 0.2 arcseconds across: # is the hole, digits are 2009 to 2018")
    print("\n".join(drawing()))
