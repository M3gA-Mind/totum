"""Electrons that belong to a whole chain or ring of atoms, and why benzene is so stable.

In molecules with alternating double bonds, each carbon has one electron left in a p orbital
that stands up from the plane. Huckel (1931) let these electrons step from each atom to its
neighbours and left out everything else. Then one number is left, the energy of a step, which is
the unit here, and the rest follows from how the atoms are linked.

Very approximate: electrons do not push each other, and all links are alike. It is right about
which states lie lower and which are equal, and poor for energies.
"""

from fractions import Fraction
from itertools import pairwise

_counting = use("counting")
_matrices = use("matrices")
_orbitals = use("molecular_orbitals")
_variation = use("variation")


def linked(count, links):
    """The table of steps between atoms, for a list of pairs of linked atoms, counted from 0."""
    if type(count) is not int or count < 0:
        raise ChemError(f"the number of atoms is a whole number, not {count!r}")
    try:
        pairs = [tuple(link) for link in links]
    except TypeError:
        raise ChemError("links are a list, and each is a pair of atoms, such as (0, 1)") from None
    rows = [[exact(0)] * count for _ in range(count)]
    for pair in pairs:
        if len(pair) != 2 or any(type(atom) is not int for atom in pair):
            raise ChemError(f"a link is a pair of atoms, such as (0, 1), and not {pair}")
        a, b = pair
        if a == b or not (0 <= a < count and 0 <= b < count):
            raise ChemError(f"{a} and {b} are not two different atoms out of {count}")

        # A link lets an electron step either way, and each step lowers its
        # energy by one unit.
        rows[a][b] = rows[b][a] = exact(-1)
    return rows


def chain(count):
    """Atoms in a row, such as 4 for butadiene."""
    return linked(count, [(i, i + 1) for i in range(count - 1)])


def ring(count):
    """Atoms in a ring, such as 6 for benzene."""
    if count < 3:
        raise ChemError("a ring needs at least 3 atoms")
    return linked(count, [(i, (i + 1) % count) for i in range(count)])


def chain_levels(count):
    """The energies in a chain, lowest first: waves that end just beyond both ends."""
    _counting.no_truth_values(count=count)
    # Level k is -2 cos(pi k / (n + 1)) for n atoms: a standing wave with k - 1
    # places at rest.
    return [-2 * cos(pi * k / (count + 1)) for k in range(1, count + 1)]


def ring_levels(count):
    """The energies in a ring, lowest first: waves that close on themselves.

    All but the lowest come in pairs, one for each way around. If the number of atoms is even,
    the highest is single too.
    """
    _counting.no_truth_values(count=count)
    # The waves turn 0, 1, 1, 2, 2, ... times around the ring, so (k + 1) // 2
    # times for level k.
    return [-2 * cos(2 * pi * ((k + 1) // 2) / count) for k in range(count)]


def _a_table_that_can_be_measured(rows, levels):
    """The rows are equally long, and the table is equal to its own dagger."""
    return (
        len(rows) > 0
        and len({len(row) for row in rows}) == 1
        and _matrices.observable(_matrices.Matrix(rows))
    )


@law(
    when=_a_table_that_can_be_measured,
    source="Hückel, Z. Phys. 70:204 (1931), doi:10.1007/BF01339530",
    source="Hückel, Z. Phys. 70:204 (1931), doi:10.1007/BF01339530",
)
def are_levels(rows, levels):
    """The list has exactly the energies of this table, as `matrices` counts them."""
    # Level k, counted from 0, is within 1e-12 of the k-th value: no more than k
    # levels lie below the value less 1e-12, and more than k lie below the value
    # plus 1e-12.
    matrix, close = _matrices.Matrix(rows), exact("1e-12")
    return len(rows) == len(levels) and all(
        _matrices.levels_below(matrix, level.value - close)
        <= k
        < _matrices.levels_below(matrix, level.value + close)
        for k, level in enumerate(levels)
    )


def levels_of(rows):
    """Every level of a table of whole steps, lowest first. Use it where no formula is known.

    A whole level comes out exactly, and any other with a bound of 2^-40.
    """
    table = _whole_table(rows)
    polynomial, counts = _polynomial(table), {}

    # No level is further from zero than the largest sum along a row.
    reach = max(sum(abs(x) for x in row) for row in table)
    return [_level(polynomial, counts, reach, k) for k in range(len(table))]


def levels_around(rows, value):
    """How many levels of a table of whole steps lie below a value, at it, and above it.

    The answer is exact, as it comes from signs and not from the levels themselves.
    """
    table = _whole_table(rows)
    below, not_above = _below(_polynomial(table), exact(value))
    return below, not_above - below, len(table) - not_above


def _whole_table(rows):
    """The table as whole numbers, if it is square and symmetric."""
    try:
        rows = [list(row) for row in rows]
    except TypeError:
        rows = []
    size = len(rows)
    if not size or any(len(row) != size for row in rows):
        raise ChemError("a table of steps is a list of rows, with as many rows as columns")
    if any(not isinstance(x, int | Fraction) or x.denominator != 1 for row in rows for x in row):
        raise ChemError("only a table of whole numbers can be solved in this way")
    table = [[int(x) for x in row] for row in rows]
    if any(table[i][j] != table[j][i] for i in range(size) for j in range(i)):
        raise ChemError("a step must be as likely back as forth, so the table must be symmetric")
    return table


def _polynomial(table):
    """The polynomial whose roots are the levels, highest power first (Faddeev and Le Verrier)."""
    size = len(table)
    product, found = [[0] * size for _ in range(size)], [1]

    # Each step adds the last coefficient along the diagonal, multiplies by the
    # table, and reads the next coefficient from the trace, the sum along the
    # diagonal, divided by the step.
    for step in range(1, size + 1):
        for i in range(size):
            product[i][i] += found[-1]
        product = [
            [sum(x * row[j] for x, row in zip(line, product, strict=True)) for j in range(size)]
            for line in table
        ]

        # This is always a whole number, so nothing is lost.
        found.append(-sum(product[i][i] for i in range(size)) // step)
    return found


def _below(polynomial, value):
    """How many roots lie below a value, and how many do not lie above it.

    All levels are real. Then the roots above zero are as many as the changes of sign among the
    coefficients (Descartes), so move the value to zero first.
    """
    # Dividing again and again by (x - value) turns p(x) into p(x + value),
    # whose roots are the levels less the value.
    moved = [exact(x) for x in polynomial]
    for end in range(len(moved) - 1, 0, -1):
        for i in range(1, end + 1):
            moved[i] += value * moved[i - 1]

    # Roots above zero: one for each change of sign, leaving out zeros.
    signs = [x > 0 for x in moved if x != 0]
    above = sum(a != b for a, b in pairwise(signs))

    # Roots at zero: one for each zero coefficient at the low end.
    at = next(i for i, x in enumerate(reversed(moved)) if x != 0)
    size = len(polynomial) - 1
    return size - above - at, size - above


def _level(polynomial, counts, reach, k):
    """The level with `k` others before it. `counts` keeps what was asked at each whole number."""

    def count(n):
        """How many roots lie below a whole number and not above it, asked only
        once each."""
        if n not in counts:
            counts[n] = _below(polynomial, exact(n))
        return counts[n]

    # Halve the whole numbers from -reach to reach + 1 until the level is
    # between two neighbours.
    low, high = -reach, reach + 1
    while high - low > 1:
        half = (low + high) // 2
        low, high = (half, high) if count(half)[0] <= k else (low, half)

    # At most k roots lie below `low`, and more than k not above it: the level
    # is `low` itself.
    if count(low)[1] > k:
        return Quantity(exact(low))

    # Otherwise halve the gap 40 times more, and the level lies in what is left.
    low, high = exact(low), exact(high)
    for _ in range(40):
        half = (low + high) / 2
        low, high = (half, high) if _below(polynomial, half)[0] <= k else (low, half)
    return Quantity((low + high) / 2, error=(high - low) / 2)


def total_energy(levels, electrons):
    """The energy of electrons that fill the lowest levels, two in each."""
    _counting.no_truth_values(electrons=electrons)
    if not 0 <= electrons <= 2 * len(levels):
        raise ChemError(f"{len(levels)} levels cannot hold {electrons} electrons")

    # Electron i goes into level i // 2. The sum starts from a zero of the same
    # kind as a level.
    return sum((levels[i // 2] for i in range(electrons)), exact(0) * levels[0])


def shared_energy(levels, electrons):
    """How much lower the energy is than with each pair in a double bond of its own."""
    _counting.no_truth_values(electrons=electrons)
    # A lone double bond, as in ethylene, holds its two electrons at -1 each: -1
    # per electron.
    return -electrons - total_energy(levels, electrons)


def gap(levels, electrons):
    """The energy to lift one electron to the next level, which light can do."""
    _counting.no_truth_values(electrons=electrons)
    # The highest level with an electron in it is (electrons - 1) // 2; the gap
    # is to the next.
    return levels[(electrons - 1) // 2 + 1] - levels[(electrons - 1) // 2]


def bond_order(rows, electrons, a, b):
    """How much of a double bond there is between two atoms: 1 in ethylene. This is a guess.

    Electrons fill the lowest levels in pairs, and an odd one sits alone in the next. Where the
    last electrons could choose between equal levels, the answer is only one of several.
    """
    _counting.no_truth_values(electrons=electrons, a=a, b=b)
    if not 0 <= electrons <= 2 * len(rows):
        raise ChemError(f"{len(rows)} levels cannot hold {electrons} electrons")

    # Find the states with `variation`, in its whole steps of 2^-128. The
    # orbitals of different atoms are taken not to overlap at all.
    steps = [[_variation.whole(x) for x in row] for row in rows]
    apart = [[_variation.ONE if i == j else 0 for j in range(len(rows))] for i in range(len(rows))]
    states = [state for _, state in _variation.states(steps, apart)]

    # For each filled state, its share on one atom times its share on the other,
    # times the electrons in it: 2, or 1 for an odd one left over.
    return sum(
        min(2, electrons - 2 * k)
        * _variation.as_fraction(state[a])
        * _variation.as_fraction(state[b])
        for k, state in enumerate(states[: (electrons + 1) // 2])
    )


def _even_ring(count):
    """The ring has an even number of atoms, so each electron can have a partner."""
    return count >= 4 and count % 2 == 0


@law(
    when=_even_ring,
    source=(
        "Hückel, Z. Phys. 70:204 (1931), doi:10.1007/BF01339530; Wikipedia, Hückel's "
        "rule, https://en.wikipedia.org/wiki/H%C3%BCckel%27s_rule, read on 2026-12-20"
    ),
    source=(
        "Hückel, Z. Phys. 70:204 (1931), doi:10.1007/BF01339530; Wikipedia, Hückel's "
        "rule, https://en.wikipedia.org/wiki/H%C3%BCckel%27s_rule, read on 2026-12-20"
    ),
)
def aromatic(count):
    """A ring with one electron for each atom is special if it has 4 k + 2 of them (Huckel).

    Its electrons then lie lower than in an endless chain, where each has -4 / pi, and they fill
    their levels. Otherwise they lie higher, and the top two levels are only half full. The rule
    is for flat rings. Large ones bend, or their bonds alternate.
    """
    levels = ring_levels(count)

    # Lower than the same number of electrons in an endless chain.
    low = total_energy(levels, count) < -4 * count / pi

    # Full: a real gap above the last electron, and no level left half full.
    full = not agrees(gap(levels, count), 0)

    # Both hold for 4 k + 2 electrons, and neither for any other even number.
    return low == full == (count % 4 == 2)


@theorem
def waves_give_every_level():
    """For chains and rings of up to 10 atoms, checked against the table of steps itself."""
    return all(are_levels(chain(n), chain_levels(n)) for n in range(2, 11)) and all(
        are_levels(ring(n), ring_levels(n)) for n in range(3, 11)
    )


@theorem
def counting_roots_gives_the_same_levels():
    """For chains and rings of up to 10 atoms, and exactly where a level is a whole number."""
    tables = [(chain(n), chain_levels(n)) for n in range(2, 11)]
    tables += [(ring(n), ring_levels(n)) for n in range(3, 11)]
    return all(
        agrees(one, other, within=exact("1e-9"))
        for rows, known in tables
        for one, other in zip(levels_of(rows), known, strict=True)
    ) and levels_of(ring(6)) == [-2, -1, -1, 1, 1, 2]


@theorem
def levels_can_be_counted_without_finding_them():
    """Benzene has one level below -1, two at it, and three above. None of them is at 0."""
    return levels_around(ring(6), -1) == (1, 2, 3) and levels_around(ring(6), 0) == (3, 0, 3)


@theorem
def six_is_special():
    """Benzene has 6 electrons, 2 steps lower than three double bonds. Butadiene gains 0.47."""
    benzene, butadiene = ring_levels(6), chain_levels(4)

    # 2 sqrt(5) - 4 is 0.472, to three places.
    return agrees(shared_energy(benzene, 6), 2) and agrees(
        shared_energy(butadiene, 4), 2 * sqrt(5) - 4
    )


@theorem
def the_rule_of_huckel_holds_for_even_rings():
    """Rings of 6, 10, and 14 atoms are special, and those of 4, 8, and 12 are not."""
    # `aromatic` itself says which rings should be special, so it is enough that
    # it holds.
    return all(aromatic(n) for n in range(4, 16, 2))


@theorem
def the_rule_does_not_cover_odd_rings():
    """In a ring of 5, one electron is left without a partner, unless the ring has a charge."""
    return not aromatic.applies(5) and aromatic.applies(6)


@theorem
def a_square_gains_nothing():
    """Cyclobutadiene is no better than two double bonds, and its top level is half full."""
    levels = ring_levels(4)

    # The two middle levels of a square are equal, so its last two electrons
    # have two places.
    equal = agrees(levels[1], levels[2], within=exact("1e-30"))
    return agrees(shared_energy(levels, 4), 0) and equal


@theorem
def all_bonds_in_benzene_are_alike():
    """Each is two thirds of a double bond. In butadiene the outer ones are stronger."""
    rows = ring(6)
    orders = [bond_order(rows, 6, i, (i + 1) % 6) for i in range(6)]
    outer, middle, last = (bond_order(chain(4), 4, i, i + 1) for i in range(3))
    tiny = exact("1e-10")

    # In butadiene the two outer bonds are alike, about 0.89 of a double bond,
    # and the middle one about 0.45.
    return (
        all(abs(order - exact("2/3")) < tiny for order in orders)
        and abs(outer - last) < tiny
        and outer > exact("0.89") > exact("0.45") > middle
    )


@theorem
def longer_chains_absorb_redder_light():
    """The gap shrinks with the length. Carotene has 22 such atoms, and takes in blue light."""
    # A chain of n atoms has n electrons. For ethylene, with 2, the gap is
    # exactly 2 units.
    gaps = [gap(chain_levels(n), n) for n in (2, 4, 6, 10, 22)]
    return all(gaps[i + 1] < gaps[i] for i in range(4)) and agrees(gaps[0], 2)


@theorem
def charged_rings_follow_the_same_rule():
    """Five atoms want a sixth electron, and seven want to lose one. Both ions are stable."""
    five, seven = ring_levels(5), ring_levels(7)

    # With 6 electrons, each ring has a gap above its last one. With 4, the ring
    # of 5 would have its top pair of levels only half full.
    return gap(five, 6) > 1 and gap(seven, 6) > 1 and agrees(gap(five, 4), 0)


@theorem
def real_orbitals_come_in_the_same_pattern():
    """Six hydrogen atoms in a ring, with every push counted by `molecular_orbitals`.

    Their levels are single, double, double, and single too, so the pattern is due to the ring.
    """
    # A regular hexagon with sides of 1.8 Bohr radii, the unit of length of
    # `molecular_orbitals`. Its half height is rounded to 6 places, so that
    # every place is an exact fraction.
    side = exact("1.8")
    tall = exact(round((side * sqrt(3) / 2).value * 10**6)) / 10**6
    corners = [(2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1)]
    atoms = [(H, (x * side / 2, y * tall, 0)) for x, y in corners]
    found = _orbitals.Molecule(atoms)

    # Two neighbouring levels within 1e-5 hartree of each other count as one
    # double level.
    levels = [found.level(k) for k in range(1, 7)]
    same = [levels[k + 1] - levels[k] < exact("1e-5") for k in range(5)]
    return same == [False, True, False, True, False]


@theorem
def a_table_that_is_not_its_own_dagger_has_no_levels_to_count():
    """A table that is not symmetric, and one with rows of unequal length, are refused."""
    return (
        are_levels.applies(chain(2), chain_levels(2))
        and not are_levels.applies([[0, 1], [2, 0]], chain_levels(2))
        and not are_levels.applies([[0, 1], [1]], chain_levels(2))
    )
