"""Percolation: when do the open bonds of a lattice, each open by chance, join up from end to end?

Open each bond of a lattice with chance p, on its own. Below a threshold p_c every cluster of open
bonds is finite; above it one cluster runs on forever. For the bonds of the square lattice the
threshold is exactly 1/2 (Kesten). The reason is that the lattice is its own dual: a rectangle
one bond wider than it is tall is crossed from side to side by open bonds exactly when its dual
is not crossed from top to bottom by closed ones, so at p = 1/2 the two are equally likely.

Near the threshold the size of things goes as powers of |p - p_c|, with exponents that are expected
not to depend on the lattice of a plane: the chance that a site is in the endless cluster grows as
(p - p_c)^(5/36), the mean size of a finite cluster as |p - p_c|^(-43/18), and the width of one as
|p - p_c|^(-4/3). These are proved only for sites on the triangular lattice (Smirnov and Werner),
from Kesten's scaling relations and the chances at p_c that one arm, or four arms of alternating
colour (two clusters apart), reach out to a distance R: R^(-5/48) and R^(-5/4). On other lattices of
a plane they are expected, not proved.
"""

use("sources")

_KESTEN = (
    "Kesten, Commun. Math. Phys. 74, 41 (1980), doi:10.1007/BF01197577, "
    "'The critical probability of bond percolation on the square lattice equals 1/2'"
)
_SMIRNOV_WERNER = (
    "Smirnov and Werner, Math. Res. Lett. 8, 729 (2001), doi:10.4310/MRL.2001.v8.n6.a4, "
    "arXiv:math/0109120, theorem 1 and eqs. (1) and (2), for sites on the triangular lattice"
)

# The exponents of a plane, and the one-arm and four-arm (alternating) exponents
# at p_c that Kesten's relations turn them into: (j^2 - 1) / 12 for j = 4 arms.
BETA, GAMMA, NU = exact("5/36"), exact("43/18"), exact("4/3")
ONE_ARM, FOUR_ARMS = exact("5/48"), exact("5/4")


def crossing_counts(height):
    """For a rectangle of bonds one wider than it is tall, how many of its states of open and
    closed bonds, with each number of open bonds, cross it from left to right.

    The sites are (x, y) with x from 0 to height + 1 and y from 0 to height. Every bond across is
    there; the bonds up and down are there except on the left and right edges, where they would
    not help to cross. Every state is visited, so the height is 1 or 2.
    """
    if height not in (1, 2):
        raise ChemError(f"the height must be 1 or 2, since every state is visited: it is {height}")
    height = int(height)
    across = [((x, y), (x + 1, y)) for x in range(height + 1) for y in range(height + 1)]
    up = [((x, y), (x, y + 1)) for x in range(1, height + 1) for y in range(height)]
    bonds = across + up
    counts = [0] * (len(bonds) + 1)
    for state in range(1 << len(bonds)):
        # Join the ends of each open bond, and see whether a left site and a
        # right site end up joined.
        joined = {}

        def root(site, joined=joined):
            while joined.get(site, site) != site:
                site = joined[site]
            return site

        for n, (a, b) in enumerate(bonds):
            if state >> n & 1:
                joined[root(a)] = root(b)
        left = {root((0, y)) for y in range(height + 1)}
        if any(root((height + 1, y)) in left for y in range(height + 1)):
            counts[state.bit_count()] += 1
    return counts


def crossing_chance(counts, share):
    """The chance of a crossing when each bond is open with chance `share`."""
    if not 0 <= share <= 1:
        raise ChemError(f"the share of open bonds must be from 0 to 1: it is {share}")
    bonds = len(counts) - 1
    return sum(c * share**n * (1 - share) ** (bonds - n) for n, c in enumerate(counts))


def _a_share(threshold):
    """The threshold is a share from 0 to 1."""
    return 0 <= threshold <= 1


@law(when=_a_share, source=_KESTEN)
def kesten_threshold(threshold):
    """An endless cluster of open bonds forms on the square lattice above a share of 1/2."""
    return agrees(threshold, exact("1/2"))


def _three_exponents(beta, gamma, nu):
    """Each exponent is above zero."""
    return beta > 0 and gamma > 0 and nu > 0


@law(when=_three_exponents, source=_SMIRNOV_WERNER)
def planar_cluster_exponents(beta, gamma, nu):
    """Near p_c in a plane, the endless cluster grows as the power beta = 5/36, the mean finite
    cluster as gamma = 43/18, and its width as nu = 4/3.

    Proved for sites on the triangular lattice; on other lattices of a plane the same numbers are
    expected and not proved.
    """
    return agrees(beta, BETA) and agrees(gamma, GAMMA) and agrees(nu, NU)


_SMALL = crossing_counts(2)


@theorem
def a_square_lattice_is_crossed_half_the_time_at_one_half():
    """At p = 1/2 the 13 bonds of a rectangle 3 wide and 2 tall are crossed in exactly half of
    their 8,192 states, and at p and 1 - p the chances add to 1, because the lattice is its own
    dual. More bonds open, more crossings.
    """
    third = exact("1/3")
    return (
        sum(_SMALL) * 2 == 1 << 13
        and crossing_chance(_SMALL, exact("1/2")) == exact("1/2")
        and crossing_chance(_SMALL, third) + crossing_chance(_SMALL, 1 - third) == 1
        and crossing_chance(crossing_counts(1), exact("1/2")) == exact("1/2")
        and crossing_chance(_SMALL, exact("0.4"))
        < exact("1/2")
        < crossing_chance(_SMALL, exact("0.6"))
        and kesten_threshold(exact("1/2"))
        and not kesten_threshold(exact("0.6"))
    )


@theorem
def kestens_relations_give_the_exponents_from_the_arms():
    """beta = nu * 5/48, gamma = nu (2 - 2 * 5/48), and 1/nu = 2 - 5/4.

    Together they give 2 nu = 2 beta + gamma, which a plane has to obey (hyperscaling).
    """
    return (
        BETA == NU * ONE_ARM
        and GAMMA == NU * (2 - 2 * ONE_ARM)
        and 1 / NU == 2 - FOUR_ARMS
        and 2 * NU == 2 * BETA + GAMMA
        and planar_cluster_exponents(BETA, GAMMA, NU)
    )


@theorem
def a_tree_has_other_exponents():
    """On a tree (mean field) the exponents are 1, 1 and 1/2, which are not those of a plane."""
    return planar_cluster_exponents.applies(1, 1, exact("1/2")) and not planar_cluster_exponents(
        1, 1, exact("1/2")
    )


@theorem
def a_share_must_be_a_chance_and_an_exponent_above_zero():
    """A threshold of 3/2 is no share, and an exponent of zero is outside the law."""
    return (
        kesten_threshold.applies(exact("1/2"))
        and not kesten_threshold.applies(exact("3/2"))
        and not planar_cluster_exponents.applies(0, GAMMA, NU)
    )
