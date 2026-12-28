"""Lattice gases: particles that hop between the sites of a lattice and never share a site.

In the symmetric exclusion process each particle tries to hop to each neighbouring site at the
same rate, and the hop is made only if that site is empty. On a line the particles can never pass
each other, so a tagged one is hemmed in by its neighbours: it spreads not as t^(1/2), as a lone
walker does, but as t^(1/4). Late, the mean square of how far it has gone is
2 (1 - rho) / rho * sqrt(r t / pi) sites squared, with rho the share of the sites that are full
and r the rate of a hop to each side (Arratia, 1983). The line starts in equilibrium, each site
full at random with chance rho, and the mean is over those starts as well as over the hops. A line
filled in a set pattern, such as every other site, is not covered.
"""

use("sources")

_ARRATIA = (
    "Arratia, Ann. Probab. 11, 362 (1983), doi:10.1214/aop/1176993602; in the form of eq. (1) "
    "of Imamura, Mallick and Sasamoto, Phys. Rev. Lett. 118, 160601 (2017), "
    "doi:10.1103/PhysRevLett.118.160601, arXiv:1702.05824, with a hop to each side at rate 1"
)

# How many hops a tagged particle has tried, rho^2 r t, before it counts as late:
# by then it has met its neighbours many times. Chosen here, not from the source.
_LATE = 100


def _a_share(density):
    """Refuse a share of full sites that is not above 0 and below 1."""
    if not 0 < density < 1:
        raise ChemError(f"the share of full sites must be above 0 and below 1: it is {density}")


def tracer_spread(density, rate, time):
    """The mean square distance, in sites squared, that a tagged particle has gone:
    2 (1 - rho) / rho * sqrt(r t / pi).

    This is the leading term late on, from a start in equilibrium, not a formula for every time:
    early it can come out above the lone walker's 2 r t. The law takes it only once rho^2 r t is at
    least 100, a cutoff chosen here.
    """
    _a_share(density)
    if not (rate > 0 * rate and time > 0 * time):
        raise ChemError(f"the rate and the time must be above zero: {rate}, {time}")
    return 2 * (1 - density) / density * sqrt(rate * time / pi)


def free_spread(rate, time):
    """The mean square distance of a lone walker that hops each way at rate r: 2 r t."""
    return 2 * rate * time


def _late_on_a_line(spread, density, rate, time):
    """The share of full sites is above 0 and below 1, the rate is above zero, and it is late:
    rho^2 r t is at least 100, so that the particle has met its neighbours many times. The line
    starts in equilibrium, each site full at random with chance rho.
    """
    if not (0 < density < 1 and rate > 0 * rate and time > 0 * time):
        return False
    return density**2 * rate * time >= _LATE


@law(when=_late_on_a_line, source=_ARRATIA)
def single_file_spread(spread, density, rate, time):
    """On a line, a tagged particle among others that it cannot pass spreads as t^(1/2) in mean
    square, not t: <X^2> = 2 (1 - rho) / rho * sqrt(r t / pi).

    Approximate: the leading term late on, from a start in equilibrium, with the mean taken over
    the random starts as well as the hops.
    """
    return agrees(spread, tracer_spread(density, rate, time))


_RATE = quantity("1 s^-1")
_LONG = quantity("1e4 s")


@theorem
def a_tagged_particle_spreads_as_the_fourth_root_of_time():
    """On a line half full, after 10,000 tries each way, a tagged particle has gone 113 sites
    squared in mean square, where a lone walker goes 20,000. Four times the time only doubles
    it, so the distance itself grows as t^(1/4).
    """
    half = exact("1/2")
    spread = tracer_spread(half, _RATE, _LONG)
    return (
        exact(112) < spread < exact(113)
        and free_spread(_RATE, _LONG) > 150 * spread
        and agrees(tracer_spread(half, _RATE, 4 * _LONG), 2 * spread)
        and single_file_spread(spread, half, _RATE, _LONG)
        and not single_file_spread(2 * spread, half, _RATE, _LONG)
    )


@theorem
def a_fuller_line_holds_its_particles_tighter():
    """With a tenth of the sites full a tagged particle spreads 9 times as far in mean square as
    on a line half full, and with nine tenths full a ninth as far.
    """
    half = tracer_spread(exact("1/2"), _RATE, _LONG)
    return agrees(tracer_spread(exact("1/10"), _RATE, _LONG), 9 * half) and agrees(
        tracer_spread(exact("9/10"), _RATE, _LONG), half / 9
    )


@theorem
def an_empty_or_full_line_or_an_early_time_is_outside_the_law():
    """No particles, no holes, or too few tries to have met the neighbours, and the law is out."""
    spread = tracer_spread(exact("1/2"), _RATE, _LONG)
    return (
        single_file_spread.applies(spread, exact("1/2"), _RATE, _LONG)
        and not single_file_spread.applies(spread, 0, _RATE, _LONG)
        and not single_file_spread.applies(spread, 1, _RATE, _LONG)
        and not single_file_spread.applies(spread, exact("1/2"), _RATE, quantity("10 s"))
    )
