"""The first pictures of black holes: a ring of light around a shadow (2019 and 2022).

A black hole gives off no light, but the gas around it does. Light that comes too close is caught,
and light that just gets away is bent around the hole. So a dark disc should appear inside a bright
ring, about five times wider than the hole's own radius in units of G M / c^2, whatever it weighs.

Eight radio telescopes, as far apart as the Earth is wide, looked at two holes in April 2017. One
is in the galaxy M87, and the other, 1400 times lighter and 2000 times closer, is in the middle of
our own (Event Horizon Telescope, ApJL 875, L1, 2019, and ApJL 930, L12, 2022).

Here light is followed backwards, from each point of a picture to where it came from, as Luminet did
in 1979. The picture shows a thin disc of gas seen nearly from its edge. The gas of the real ones is
thick and stormy, so only the size of the ring is compared and not how it looks.
"""

from itertools import pairwise

# The library's constants, and its laws of space, of black holes, of orbits, and
# of light near a hole. A parsec is about 3.26 light years, and an arcsecond is
# 1/3600 of a degree.
constants = use("constants")
expansion = use("expansion")
holes = use("rotating_black_holes")
orbits = use("orbits")
paths = use("black_hole_paths")
simulation = use("simulation")
c = constants.speed_of_light
arcsecond = use("curved_spacetime").arcsecond


def plain(x):
    """The middle of a number, as an estimate without a bound."""
    # The picture is only an estimate, so bounds are dropped to keep the
    # arithmetic fast.
    found = simulation.middle(x)
    return found.value if isinstance(found, Quantity) else found


# Distances are in units of G M / c^2 from here on. The disc goes from its last orbit to 20.
inner, outer = plain(paths.last_orbit(0, 1)), exact(20)
seen_from = 80 * pi / 180  # How far we are from looking straight down on the disc.
tilt = plain(sin(seen_from))

# All light with the same aim moves alike, so each path is followed once and used all round. It is
# kept as how near the light is, and the cosine of how far round it has gone.
rays = [
    [(near, plain(cos(angle)), angle < pi) for near, _, angle, _ in paths.light_path(exact(n) / 2)]
    for n in range(1, 47)
]


def where_it_meets(ray, cosine, at_first):
    """How far out a ray is when it has gone round this far, in its first half turn or the next."""
    # Find the step in which the ray passes this cosine, and take a straight
    # line between its ends. A ray is kept as one over its distance, so turn
    # that back into a distance.
    for (near, before, _), (nearer, after, half) in pairwise(ray):
        if half == at_first and min(before, after) <= cosine <= max(before, after):
            found = near + (nearer - near) * (cosine - before) / (after - before)
            return 1 / found if found > 0 else None
    return None


def light_from(distance, right):
    """How bright the disc looks there. Gas that comes towards us looks brighter (Doppler).

    Light also loses energy on its way out. What arrives goes as the fourth power of both. How much
    the disc shines at each distance is as in `accretion`.
    """
    # How much the disc gives off at this distance, then how much its light is
    # shifted on the way.
    glow = (1 - sqrt(inner / distance)) / distance**3
    changed = sqrt(1 - 3 / distance) / (1 + right * tilt / sqrt(distance) ** 3)
    return plain(glow * changed**4)


def look(right, up):
    """The light that arrives at a point of the picture."""
    # How far the point is from the middle, and the ray that was followed with
    # the nearest aim.
    aim = plain(sqrt(right**2 + up**2))
    ray = rays[min(int(2 * aim + exact("1/2")), len(rays)) - 1]

    # The disc is first met when the ray has gone round this far, and again half a turn later.
    cosine = -up * tilt / aim / plain(sqrt(cos(seen_from) ** 2 + (up * tilt / aim) ** 2))
    for at_first, wanted in ((True, cosine), (False, -cosine)):
        distance = where_it_meets(ray, wanted, at_first)
        if distance and inner < distance < outer:
            return light_from(distance, right)
    return exact(0)


# The picture: 64 columns and 11 rows, from -22.05 to 22.05 across and -7.7 to
# 7.7 up and down. A row is twice as tall as a column is wide, as letters on a
# screen are.
columns = [exact(2 * n + 1) * exact("0.35") for n in range(-32, 32)]
rows = [exact(2 * n + 1) * exact("0.7") for n in range(5, -6, -1)]
picture = [[look(right, up) for right in columns] for up in rows]
brightest = max(max(row) for row in picture)


def across(mass_, distance):
    """How wide the shadow is, in millionths of an arcsecond, for suns and parsecs."""
    # The pull of a mass is G times it, so this is G M for that many suns.
    pull = mass_ * orbits.sun.pull
    return paths.shadow_across(pull, distance * expansion.parsec) / arcsecond * 1_000_000


def errors_apart(told, seen):
    """How far two measured numbers are from each other, in standard errors of both together."""
    both = (told.error + seen.error) / 3  # What is measured carries three standard errors.
    return abs(simulation.middle(told - seen)) / both


# M87: the mass was in dispute before the picture. Motions of stars gave 6.2 (+1.1, -0.6) billion
# suns and those of gas 3.5 (+0.9, -0.3), both for 16.8(8) million parsecs. The larger error of each
# is used here.
m87 = "Event Horizon Telescope, ApJL 875, L1 (2019)"
far = measured("16.8(8)e6", m87)
by_stars = across(measured("6.2(11)e9", m87), far)
by_gas = across(measured("3.5(9)e9", m87), far)

# The measurement: the ring seen in the picture of M87, 42 millionths of an
# arcsecond across.
ring = measured("42(3)", m87)

# Our galaxy: from stars that circle the hole. They give its distance as 8275 parsecs, with errors
# of 9 from chance and 33 from the instrument, and its mass as 4.297 million suns. The size of an
# orbit is seen as an angle, so the mass goes as the cube of the distance, which adds 0.052 to its
# error of 0.013.
stars = "GRAVITY Collaboration, A&A 647, A59 (2021)"
ours = across(measured("4.297(54)e6", stars), measured("8275(34)", stars))

# The measurement: the ring seen in the picture of our own hole. The line above
# is the prediction.
our_ring = measured("51.8(23)", "Event Horizon Telescope, ApJL 930, L12 (2022), table 1")


@theorem
def a_shadow_is_wider_than_the_hole():
    """Light is caught from 2.6 times as far out as the edge of the hole, where it could return."""
    # For a hole that does not turn, the root of 27 over 2, in G M / c^2.
    ratio = paths.shadow_edge(0, 1) / holes.horizon(1, 0)
    return exact("2.59") < ratio < exact("2.60")


@theorem
def turning_hardly_changes_the_shadow():
    """One side moves in and the other out. At nine tenths of full turn the width changes by 7%.

    So the size of the ring tells the mass, although nobody knows how fast these holes turn.
    """
    # The width from edge to edge, for light that goes round with the hole and
    # against it.
    turned = sum(paths.shadow_edge(exact("9/10"), way) for way in (1, -1))
    return exact("0.93") < turned / (2 * paths.shadow_edge(0, 1)) < 1


@theorem
def the_ring_of_our_own_hole_has_the_size_that_its_stars_foretold():
    """Nothing in the forecast comes from the picture. They are within one standard error."""
    return agrees(ours, our_ring, within=10) and errors_apart(ours, our_ring) < 1


@theorem
def the_picture_of_m87_sided_with_the_stars():
    """Stars foretold 38(10), and gas 21(8). The ring of 42(3) is closer to the first.

    It is a third of a standard error from what stars say, and nearly two from what gas says. That
    favours the stars, and does not rule out the gas by itself. The picture then gave the mass with
    a smaller error than either.
    """
    return errors_apart(by_stars, ring) < exact("1/2") and errors_apart(by_gas, ring) > exact("3/2")


@theorem
def two_holes_1400_times_apart_in_mass_cast_the_same_shadow():
    """Measured in units of G M / c^2, both rings are 10 to 12 wide, and theory says 10.4.

    Gravity has no scale of its own. The ring need not match the shadow exactly, as it is made by
    gas around it.
    """
    # Seen over foretold is the ring in units of the shadow; times the shadow,
    # it is in G M / c^2.
    wide = 2 * paths.shadow_edge(0, 1)
    ratios = [wide * seen / told for seen, told in ((ring, by_stars), (our_ring, ours))]
    return all(10 < simulation.middle(ratio) < 12 for ratio in ratios)


@theorem
def the_middle_of_the_picture_is_dark():
    """No light comes from well inside the shadow, above the part of the disc that is in front."""
    return all(look(exact(right), exact(2)) == 0 for right in (-2, -1, 1, 2))


@theorem
def the_side_that_comes_towards_us_is_brighter():
    """The gas on the left comes towards us, and shines more than ten times as
    bright as the right.

    This is why the rings in the real pictures are brighter on one side.
    """
    left, right = look(exact(-8), exact("0.7")), look(exact(8), exact("0.7"))
    return left > 10 * right > 0


# Prints:
#
#                      +++************++++++++++=====
#                    ++****######*+      ==++++++======
#                 ++****#####%*              -=++=========
#              *****####%%%%%*                -==============
#         ******#####%%%@@@%                    -================-
#       *****####%%%%@@@@@@#  +              =  :-================--
#        ******######%%%%%%%%##              -===================--
#              +********************+*++++++++++=============
#                          +*##+++  =  =  ====++=
#                           +###            =++=
#                            +***#*+++===+++++=
#
#     width in millionths of an arcsecond   foretold         seen
#     our own galaxy, from its stars       53.3 +- 0.9   51.8 +- 2.3
#     M87, if the stars are right          37.9 +- 9.9   42.0 +- 3.0
#     M87, if the gas is right             21.4 +- 7.6   42.0 +- 3.0
#
@main
def look_at_the_hole():
    """Prints the picture, then each width foretold from a mass and a distance,
    against the ring.
    """
    # Ten shades, from no light to the brightest.
    shades = " .:-=+*#%@"
    for row in picture:
        # The eye sees equal ratios as equal steps, so faint parts are lifted.
        lifted = [sqrt(sqrt(light / brightest)) if light else exact(0) for light in row]
        print("".join(shades[int(10 * plain(x) * exact("0.999"))] for x in lifted).rstrip())

    # Each error is printed as one standard error, a third of the bound that is
    # kept.
    print()
    print("width in millionths of an arcsecond   foretold         seen")
    for name, told, seen in (
        ("our own galaxy, from its stars", ours, our_ring),
        ("M87, if the stars are right", by_stars, ring),
        ("M87, if the gas is right", by_gas, ring),
    ):
        one, other = (f"{float(x.value):.1f} +- {float(x.error / 3):.1f}" for x in (told, seen))
        print(f"{name:<35}{one:>13}{other:>14}")
