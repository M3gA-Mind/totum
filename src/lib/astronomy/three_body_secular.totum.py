"""A wide third body, averaged over many orbits, trades an inner orbit's tilt for its stretch.

A planet or a star that circles one member of a wide pair on a tilted orbit does not keep its
shape. Averaged over both orbits, the outer body's pull feeds the inner orbit's tilt into its
eccentricity and back: the orbit stretches as it settles towards the outer plane, and rounds again
as it tilts away. Kozai (1962) found this for asteroids pushed by Jupiter and Lidov (1962) for
satellites, and it is why a planet on a tilted wide orbit can end up skimming its star. The cycle
only runs if the orbit starts tilted by more than about 39 degrees from the outer plane.

Everything here is the quadrupole order of the averaged pull, with the inner body too light to
count (the test-particle limit) and the outer orbit circular. Outside that limit the inner orbit's
own share of the angular momentum matters, the part of it along the outer orbit stops being
conserved, and the eccentric Kozai-Lidov effect can turn the orbit right over; none of that is
here. The tilt is given throughout as its cosine, which is what the averaged motion is rational
in, and the claims are made about squares, because the conserved quantity itself carries a square
root and would not be exact.

What this does not do: it is checked against the closed forms of the paper it comes from, and not
against an observed triple or against the unaveraged three bodies of `interacting_bodies`. One
cycle runs over thousands of inner orbits, which is far too long to follow step by step here, so
no `@reduction` holds the averaging against the motion it replaces.
"""

# cos^2 of the tilt that the cycle needs, from Naoz (2016) eq. (21). The angles themselves,
# 39.2 and 140.77 degrees, are the Kozai angles.
kozai_tilt_squared = exact("3/5")


def _a_cosine(**named):
    """Refuse a tilt that is not the cosine of an angle."""
    for name, value in named.items():
        if not -1 <= value <= 1:
            raise ChemError(f"the {name.replace('_', ' ')} is a cosine, from -1 to 1, not {value}")


def _an_eccentricity(**named):
    """Refuse an eccentricity that is not that of a closed orbit."""
    for name, value in named.items():
        if not 0 <= value < 1:
            raise ChemError(
                f"the {name.replace('_', ' ')} is that of a closed orbit, from 0 below 1,"
                f" not {value}"
            )


def tilt_constant(eccentricity, tilt):
    """The square of what the cycle keeps: (1 - e^2) cos^2 i.

    Naoz (2016) eq. (17) keeps sqrt(1 - e^2) cos i, the part of the inner orbit's angular momentum
    along the outer orbit. That root is not exact, so claims are made about this square of it.
    """
    _an_eccentricity(eccentricity=eccentricity)
    _a_cosine(tilt=tilt)
    return (1 - eccentricity**2) * tilt**2


def greatest_eccentricity_squared(start_tilt):
    """The square of the furthest an orbit that starts round is stretched: 1 - (5/3) cos^2 i_0.

    Naoz (2016) eq. (20), for an orbit that starts round with its closest point along the line of
    nodes. The eccentricity itself is a square root, which is not exact, so claims are made about
    this. It is negative, and the cycle does not run, for a tilt whose cosine squared is above 3/5.
    """
    _a_cosine(start_tilt=start_tilt)
    return 1 - 5 * start_tilt**2 / 3


def _two_moments_of_one_cycle(eccentricity, tilt, start_eccentricity, start_tilt):
    """Both eccentricities are those of a closed orbit, from 0 below 1, and both tilts are
    cosines, from -1 to 1.
    """
    return (
        0 <= eccentricity < 1
        and 0 <= start_eccentricity < 1
        and -1 <= tilt <= 1
        and -1 <= start_tilt <= 1
    )


@law(
    when=_two_moments_of_one_cycle,
    source=(
        "Naoz, The Eccentric Kozai-Lidov Effect and Its Applications (2016), "
        "doi:10.1146/annurev-astro-081915-023315, eq. (17)"
    ),
)
def a_cycle_trades_tilt_for_stretch(eccentricity, tilt, start_eccentricity, start_tilt):
    """Through the cycle (1 - e^2) cos^2 i does not change: an orbit buys stretch with tilt.

    So the orbit is at its most stretched just as it is at its least tilted. For the test-particle
    limit at quadrupole order, with the outer orbit circular; outside it this is not conserved.
    """
    return agrees(tilt_constant(eccentricity, tilt), tilt_constant(start_eccentricity, start_tilt))


def _tilted_enough_to_run(greatest, start_tilt):
    """The orbit is tilted far enough for the cycle to run, so the cosine of the starting tilt
    squared is under 3/5, and the greatest eccentricity is that of a closed orbit, from 0 below 1.
    """
    return -1 <= start_tilt <= 1 and start_tilt**2 < kozai_tilt_squared and 0 <= greatest < 1


@law(
    when=_tilted_enough_to_run,
    source=(
        "Naoz, The Eccentric Kozai-Lidov Effect and Its Applications (2016), "
        "doi:10.1146/annurev-astro-081915-023315, eq. (20)"
    ),
)
def a_round_start_fixes_the_greatest_stretch(greatest, start_tilt):
    """An orbit that starts round stretches to e^2 = 1 - (5/3) cos^2 i_0 and no further.

    For an orbit that starts round with its closest point along the line of nodes; starting with
    some stretch already, or at another angle, the cycle reaches somewhere else.
    """
    return agrees(greatest**2, greatest_eccentricity_squared(start_tilt))


@theorem
def the_cycle_needs_a_tilt_of_39_2_degrees():
    """The Kozai angles: cos^2 i = 3/5 is 39.2 and 140.77 degrees, as Naoz (2016) eq. (21) says.

    Totum has no inverse cosine, so each quoted angle is bracketed instead: the cosine squared is
    taken at both ends of the rounding of the figure in the paper, 39.2 give or take half of the
    last digit and 140.77 give or take half of its last, and 3/5 is shown to lie between them.
    Right at the critical tilt an orbit that starts round stays round, and beyond it the cycle has
    no greatest stretch to reach, so the law refuses the case.
    """
    half_circle = 180

    # 39.2 degrees, at the half-digit each side of the figure as the paper quotes it. The cosine
    # squared falls as the angle grows, so the wider angle gives the smaller value.
    near_small = cos(exact("39.25") * pi / half_circle) ** 2
    near_large = cos(exact("39.15") * pi / half_circle) ** 2

    # 140.77 degrees, the same way. Past the critical angle the cosine grows in size again, so
    # here it is the wider angle that gives the larger value.
    far_small = cos(exact("140.765") * pi / half_circle) ** 2
    far_large = cos(exact("140.775") * pi / half_circle) ** 2

    brackets = (
        near_small.most < kozai_tilt_squared < near_large.least
        and far_small.most < kozai_tilt_squared < far_large.least
    )

    # At the critical tilt an orbit that starts round stays round. Its cosine is the root of 3/5,
    # which is not exact, so the greatest stretch there is only shown to be consistent with zero.
    stays_round = agrees(greatest_eccentricity_squared(sqrt(kozai_tilt_squared)), 0)

    # Tilted further than that, at a cosine of 1/2, the orbit does stretch, to 7/12.
    inside = a_round_start_fixes_the_greatest_stretch(sqrt(exact("7/12")), exact("1/2"))

    return (
        brackets
        and stays_round
        and inside
        and not a_round_start_fixes_the_greatest_stretch(0, exact("1/2"))
        and not a_round_start_fixes_the_greatest_stretch.applies(0, exact("4/5"))
    )


@theorem
def an_orbit_that_starts_round_is_most_stretched_at_the_kozai_angle():
    """Whatever tilt it starts from, a round orbit reaches its greatest stretch at cos^2 i = 3/5.

    This holds the two laws against each other. Keeping (1 - e^2) cos^2 i from a round start gives
    cos^2 i_0, and eq. (20) gives 1 - e_max^2 = (5/3) cos^2 i_0, so the tilt at the greatest
    stretch is 3/5 exactly and does not depend on where the cycle began. Checked at three starting
    tilts, with the perpendicular case, where the orbit stretches all the way to a fall straight
    in, shown to be refused as an orbit that is no longer closed.
    """
    for start_tilt in (exact("1/2"), exact("3/5"), exact("1/5")):
        greatest_squared = greatest_eccentricity_squared(start_tilt)

        # The tilt at the greatest stretch, from what the cycle keeps.
        kept = tilt_constant(0, start_tilt)
        tilt_there_squared = kept / (1 - greatest_squared)
        if tilt_there_squared != kozai_tilt_squared:
            return False

        # The two laws agree about that moment.
        greatest = sqrt(greatest_squared)
        if not a_round_start_fixes_the_greatest_stretch(greatest, start_tilt):
            return False
        if not a_cycle_trades_tilt_for_stretch(greatest, sqrt(tilt_there_squared), 0, start_tilt):
            return False

    # Straight up from the outer plane the orbit stretches to a fall straight in, which is no
    # longer a closed orbit, so neither law will take that moment.
    return (
        greatest_eccentricity_squared(0) == 1
        and not a_round_start_fixes_the_greatest_stretch.applies(1, 0)
        and not a_cycle_trades_tilt_for_stretch.applies(1, 0, 0, 0)
    )
