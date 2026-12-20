"""How the links of a flat molecule limit where the levels of its shared electrons can lie.

`conjugation` finds the levels of one molecule at a time. The laws here hold for all of them at
once: they count levels, and bound the count by the number of links or of double bonds. The unit is
the step from atom to atom, so a lone atom has its level at 0 and a double bond has -1 and +1. A
level above 1 is high, one between -1 and 1 is weak, and one at 0 holds an electron with no partner.

A search guessed these laws, on every way to link up to 14 atoms. Then an AI wrote a proof of each,
which no mathematician and no proof checker has checked. The proofs, and what the search got wrong,
are in `docs/research/flat-molecules`. They are about the model of Huckel, so they are as
approximate about real molecules as `conjugation` is.
"""

from itertools import combinations, permutations

_counting = use("counting")
_electrons = use("conjugation")


def _links(count, links):
    """The links as pairs in order, each once."""
    # A law reads them several times, and what can be read only once would then look empty.
    if not isinstance(links, list | tuple):
        raise ChemError("give the links as a list, such as [(0, 1), (1, 2)]")
    rows = _electrons.linked(count, links)  # refuses what is not a pair of atoms
    found = [(a, b) for b in range(count) for a in range(b) if rows[a][b] != 0]
    if len(found) < len(links):
        raise ChemError("two atoms are linked twice; a link is listed once, however strong it is")
    return found


def _neighbours(count, links):
    """For each atom, the set of atoms linked to it."""
    links = _links(count, links)
    beside = [set() for _ in range(count)]
    for a, b in links:
        beside[a].add(b)
        beside[b].add(a)
    return beside


def _in_one_piece(count, links):
    """Every atom can be reached from every other along links."""
    beside, seen, to_visit = _neighbours(count, links), {0}, [0]
    if not beside:
        return False

    # Spread out from atom 0 along links, and see whether every atom is reached.
    while to_visit:
        found = beside[to_visit.pop()] - seen
        seen |= found
        to_visit.extend(found)
    return len(seen) == count


def _few_links(count, links):
    """No atom has more than three links, as for carbon in a flat molecule."""
    neighbours = _neighbours(count, links)
    return bool(neighbours) and all(len(beside) <= 3 for beside in neighbours)


def _skeleton(count, links):
    """Every atom can be reached from every other along links, and has at most three."""
    return _few_links(count, links) and _in_one_piece(count, links)


def _around(count, links, value):
    """How many levels lie below this value, at it, and above it, exactly."""
    return _electrons.levels_around(_electrons.linked(count, _links(count, links)), value)


def high_levels(count, links):
    """How many levels lie above 1, higher than the empty level of a double bond."""
    return _around(count, links, 1)[2]


def low_levels(count, links):
    """How many levels lie below -1, lower than the full level of a double bond."""
    return _around(count, links, -1)[0]


def weak_levels(count, links):
    """How many levels lie between -1 and 1, where electrons are held less than in a double bond."""
    # Those below 1, less those below -1 and those at -1.
    return _around(count, links, 1)[0] - sum(_around(count, links, -1)[:2])


def levels_at_zero(count, links):
    """How many levels lie exactly where that of a lone atom does."""
    return _around(count, links, 0)[1]


def double_bonds(count, links):
    """The most double bonds that can be drawn, with no atom in two of them."""
    # The best answer for each set of atoms still free is kept, as many paths
    # reach the same set.
    beside, known = _neighbours(count, links), {}

    def most(left):
        """The most double bonds among the atoms in `left`, none in two."""
        if left not in known:
            # An atom with one neighbour left may as well be bonded to it. Otherwise try each way.
            atom = min(left, key=lambda a: (len(beside[a] & left), a), default=None)
            near = sorted(beside[atom] & left) if left else []
            ways = [1 + most(left - {atom, b}) for b in near]
            if len(near) != 1 and left:
                ways.append(most(left - {atom}))
            known[left] = max(ways, default=0)
        return known[left]

    return most(frozenset(range(count)))


def _one_way_to_write(count, links):
    """The same for two graphs if they differ only in how their atoms are numbered."""
    # Number the atoms every possible way, and keep the list of links that sorts
    # first.
    return min(
        tuple(sorted(tuple(sorted((order[a], order[b]))) for a, b in links))
        for order in permutations(range(count))
    )


def skeletons(most):
    """Every way to link up to this many atoms in one piece, with at most three links for each.

    Each is a number of atoms and its links, smallest first. There are 49 with up to 6 atoms. It
    tries all ways to number them, so it is slow from 8 on.
    """
    if type(most) is not int or most < 1:
        raise ChemError(f"ask for molecules of at least 1 atom, and not {most!r}")

    # A lone atom first. Then each graph of `count` atoms grows a new atom,
    # linked to one, two, or three atoms that have room, and copies that differ
    # only in numbering are kept once.
    graphs = [()]
    yield 1, ()
    for count in range(1, most):
        found = set()
        for links in graphs:
            # Some atom can always be taken off again, so it is enough to add one.
            free = [a for a in range(count) if sum(a in link for link in links) < 3]
            for n in (1, 2, 3):
                for chosen in combinations(free, n):
                    grown = [*links, *((a, count) for a in chosen)]
                    found.add(_one_way_to_write(count + 1, grown))
        graphs = sorted(found)
        yield from ((count + 1, links) for links in graphs)


@law(
    when=_in_one_piece,
    fitted_on=(
        "every way to link up to 14 atoms, in the Hückel model (Hückel, Z. Phys. 70:204 "
        "(1931), doi:10.1007/BF01339530), by exhaustive search; the written proof in "
        "docs/research/flat-molecules is not machine-checked"
    ),
    fitted_on=(
        "every way to link up to 14 atoms, in the Hückel model (Hückel, Z. Phys. 70:204 "
        "(1931), doi:10.1007/BF01339530), by exhaustive search; the written proof in "
        "docs/research/flat-molecules is not machine-checked"
    ),
)
def one_high_level_takes_three_links(count, links):
    """Three times the number of levels above 1 is at most the number of links and one more.

    Why: walk from atom to atom as deep as possible. Near the end there is always an atom whose
    removal takes three links away and leaves the rest in one piece, or three atoms in a row that
    can be swapped for one link. Either lowers the number of high levels by one at most.

    The same is not true of the levels below -1: a ring of seven has three, and only seven links.
    """
    return 3 * high_levels(count, links) <= len(links) + 1


@law(
    when=_in_one_piece,
    fitted_on=(
        "every way to link up to 14 atoms, in the Hückel model (Hückel, Z. Phys. 70:204 "
        "(1931), doi:10.1007/BF01339530), by exhaustive search; the written proof in "
        "docs/research/flat-molecules is not machine-checked"
    ),
    fitted_on=(
        "every way to link up to 14 atoms, in the Hückel model (Hückel, Z. Phys. 70:204 "
        "(1931), doi:10.1007/BF01339530), by exhaustive search; the written proof in "
        "docs/research/flat-molecules is not machine-checked"
    ),
)
def weak_levels_and_double_bonds_share_the_links(count, links):
    """Weak levels and double bonds together are at most one more than the links.

    Why: an atom in a ring can go with at most one weak level and one double bond. It takes more
    links along than the number of pieces it leaves. Trees are counted from their ends.
    """
    return weak_levels(count, links) + double_bonds(count, links) <= len(links) + 1


@law(
    when=_skeleton,
    fitted_on=(
        "every way to link up to 14 atoms, in the Hückel model (Hückel, Z. Phys. 70:204 "
        "(1931), doi:10.1007/BF01339530), by exhaustive search; no proof of it is "
        "machine-checked"
    ),
    fitted_on=(
        "every way to link up to 14 atoms, in the Hückel model (Hückel, Z. Phys. 70:204 "
        "(1931), doi:10.1007/BF01339530), by exhaustive search; no proof of it is "
        "machine-checked"
    ),
)
def weak_levels_take_two_links(count, links):
    """At most half the links, and one more, is the number of levels between -1 and 1."""
    return 2 * weak_levels(count, links) <= len(links) + 2


@law(
    when=_skeleton,
    fitted_on=(
        "every way to link up to 14 atoms, in the Hückel model (Hückel, Z. Phys. 70:204 "
        "(1931), doi:10.1007/BF01339530), by exhaustive search; no proof of it is "
        "machine-checked"
    ),
    fitted_on=(
        "every way to link up to 14 atoms, in the Hückel model (Hückel, Z. Phys. 70:204 "
        "(1931), doi:10.1007/BF01339530), by exhaustive search; no proof of it is "
        "machine-checked"
    ),
)
def levels_at_zero_take_three_links(count, links):
    """At most a third of the links, and one more, is the number of levels at zero."""
    return 3 * levels_at_zero(count, links) <= len(links) + 3


@law(
    when=_skeleton,
    fitted_on=(
        "every way to link up to 14 atoms, in the Hückel model (Hückel, Z. Phys. 70:204 "
        "(1931), doi:10.1007/BF01339530), by exhaustive search; no proof of it is "
        "machine-checked"
    ),
    fitted_on=(
        "every way to link up to 14 atoms, in the Hückel model (Hückel, Z. Phys. 70:204 "
        "(1931), doi:10.1007/BF01339530), by exhaustive search; no proof of it is "
        "machine-checked"
    ),
)
def levels_at_zero_cost_double_bonds(count, links):
    """Twice the levels at zero and the double bonds are together at most the links and two more."""
    return 2 * levels_at_zero(count, links) + double_bonds(count, links) <= len(links) + 2


@law(
    when=_few_links,
    source=(
        "Acharya, Jeter and Jiang, Median eigenvalues of subcubic graphs, arXiv:2502.13139 (2025)"
    ),
    source=(
        "Acharya, Jeter and Jiang, Median eigenvalues of subcubic graphs, arXiv:2502.13139 (2025)"
    ),
)
def outer_levels_need_double_bonds(count, links):
    """No more levels lie above 1, or below -1, than double bonds can be drawn.

    This one rests on a theorem of 2025 about the levels in the middle of such molecules, which is
    taken as given: https://arxiv.org/abs/2502.13139
    """
    # The levels of a flat molecule come in mirror pairs only when it has no odd
    # ring, so both ends are checked.
    most = double_bonds(count, links)
    return high_levels(count, links) <= most and low_levels(count, links) <= most


def star(ends):
    """One atom in the middle, linked to this many others that have no other link."""
    _counting.no_truth_values(ends=ends)
    return ends + 1, [(0, a) for a in range(1, ends + 1)]


def row(count):
    """Atoms in a row."""
    _counting.no_truth_values(count=count)
    return count, [(a, a + 1) for a in range(count - 1)]


def ring(count):
    """Atoms in a ring, three or more."""
    if count < 3:
        raise ChemError("a ring needs at least 3 atoms")
    return count, [(a, (a + 1) % count) for a in range(count)]


# Heawood's graph: a ring of 14 atoms, and every second one is also linked to the fifth after it.
heawood = (14, ring(14)[1] + [(i, (i + 5) % 14) for i in range(0, 14, 2)])

# Three atoms, each linked to each of three others.
three_to_three = (6, [(a, b) for a in range(3) for b in range(3, 6)])


# Fifteen atoms in one piece, with at most four links each.
_four_links = (
    "0-1 0-5 0-6 0-13 1-8 1-13 1-14 2-3 2-5 2-8 3-4 3-8 3-12 4-6 4-7 4-12 5-6 6-7 "
    "7-9 7-10 8-14 9-10 9-11 9-14 10-13 11-12 11-14"
)


def _with_longer_link(count, links, which):
    """The same molecule with three more atoms inside one of its links."""
    # The link a-b becomes a row a, x, y, z, b, through three new atoms numbered
    # after the rest.
    a, b = links[which]
    new = [(a, count), (count, count + 1), (count + 1, count + 2), (count + 2, b)]
    return count + 3, [*links[:which], *links[which + 1 :], *new]


# The six laws, in the order the theorems below refer to: the first two need
# only one piece, the next three also at most three links for each atom, and the
# last only that.
_laws = (
    one_high_level_takes_three_links,
    weak_levels_and_double_bonds_share_the_links,
    weak_levels_take_two_links,
    levels_at_zero_take_three_links,
    levels_at_zero_cost_double_bonds,
    outer_levels_need_double_bonds,
)


@theorem
def every_small_molecule_obeys():
    """All six laws, for each of the 49 ways to link up to 6 atoms in one piece."""
    small = list(skeletons(6))
    return len(small) == 49 and all(law(*molecule) for molecule in small for law in _laws)


@theorem
def the_molecule_that_breaks_other_rules_obeys():
    """Heawood's graph is the only one whose middle levels lie further out than 1."""
    weak, high, low = weak_levels(*heawood), high_levels(*heawood), low_levels(*heawood)
    return all(law(*heawood) for law in _laws) and weak == 0 and high == low == 7


@theorem
def no_bound_can_be_lowered():
    """Each is reached by some molecule, so none holds with a smaller number in it."""
    # One molecule for each bound, where both sides are equal: three atoms in a
    # row for the high levels, a branched chain of five for the weak ones, and
    # three linked to three for zero.
    branched = (5, [(0, 1), (0, 2), (0, 3), (1, 4)])
    three, six = row(3), three_to_three
    return (
        3 * high_levels(*three) == 2 + 1
        and high_levels(*three) == low_levels(*three) == double_bonds(*three)
        and weak_levels(*branched) + double_bonds(*branched) == 4 + 1
        and 2 * weak_levels(*branched) == 4 + 2
        and 3 * levels_at_zero(*six) == 9 + 3
        and 2 * levels_at_zero(*six) + double_bonds(*six) == 9 + 2
    )


@theorem
def three_atoms_inside_a_link_add_one_high_level():
    """The step of the proof that is not obvious: the levels above 1 go up by exactly one."""
    # Tried on every link of every molecule of up to five atoms, and of three
    # linked to three.
    return all(
        high_levels(*_with_longer_link(count, links, which)) == high_levels(count, links) + 1
        for count, links in [*skeletons(5), three_to_three]
        for which in range(len(links))
    )


@theorem
def an_odd_ring_tells_high_from_low():
    """A ring of seven has two levels above 1, and three below -1, which is one too many."""
    return high_levels(*ring(7)) == 2 and low_levels(*ring(7)) == 3 and 3 * 3 > 7 + 1


@theorem
def two_molecules_are_not_one():
    """Two rows of three atoms have two high levels and only four links, so they must be joined."""
    # Atoms 0-1-2 and 3-4-5, with nothing between the rows. The laws that need
    # one piece refuse it, and rightly, as the first would be false for it.
    apart = (6, [(0, 1), (1, 2), (3, 4), (4, 5)])
    return (
        not one_high_level_takes_three_links.applies(*apart)
        and not weak_levels_and_double_bonds_share_the_links.applies(*apart)
        and 3 * high_levels(*apart) > 4 + 1
    )


@theorem
def four_links_allow_more_high_levels_than_double_bonds():
    """Eight levels lie above 1 here, and only seven double bonds can be drawn."""
    # Read "0-1 0-5 ..." into pairs. One atom has four links, so the last law
    # does not apply, and indeed it would be false here.
    links = [tuple(int(atom) for atom in link.split("-")) for link in _four_links.split()]
    return (
        not outer_levels_need_double_bonds.applies(15, links)
        and max(sum(a in link for link in links) for a in range(15)) == 4
        and high_levels(15, links) == 8
        and double_bonds(15, links) == 7
    )


@theorem
def three_links_are_the_limit():
    """An atom with five others on it has four levels at zero, which breaks three of the laws.

    The two laws without that limit still hold.
    """
    # Six atoms and five links. The laws that need at most three links each
    # refuse it, each of their bounds fails, and the two that need only one
    # piece still hold.
    five = star(5)
    zero, weak = levels_at_zero(*five), weak_levels(*five)
    return (
        not any(law.applies(*five) for law in _laws[2:])
        and zero == weak == 4
        and 2 * weak > 5 + 2
        and 3 * zero > 5 + 3
        and 2 * zero + double_bonds(*five) > 5 + 2
        and all(law(*five) for law in _laws[:2])
    )
