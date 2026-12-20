"""How electrons in molecules dodge each other, and why that holds molecules together.

In `molecular_orbitals` each electron has an orbital of its own, and feels the others only on
average. In truth they avoid each other from moment to moment, which is called correlation. A
state that can do so is a mixture of many arrangements, each with the electrons in different
orbitals. With every arrangement, the mixture is as good as the orbitals allow. But their number
explodes: nitrogen has ten billion of them in 30 orbitals.

Few of them matter. So the search starts from one arrangement, adds those that are pulled in by
more than a cutoff, mixes them, and repeats (heat-bath configuration interaction: Holmes,
Tubman, and Umrigar, J. Chem. Theory Comput. 12, 3674 (2016)). By the rule of Ritz any mixture
has an energy above the true one, so the choice may be rough. What was found is then worked out
with bounds. `coupled_clusters` reaches larger molecules, but without a bound.

The innermost electrons of each atom heavier than helium stay in pairs, as bonds hardly touch
them. Nuclei stand still, and electrons are slow. Lengths are in Bohr radii and energies in
hartrees.
"""

from bisect import bisect_left as _bisect_left
from itertools import combinations as _combinations
from itertools import compress as _compress
from itertools import islice as _islice
from math import isqrt as _isqrt
from operator import itemgetter as _itemgetter

_bonds = use("covalent_bonds")
_constants = use("constants")
_identical = use("identical_particles")
_molecules = use("molecules")
_orbitals = use("molecular_orbitals")
_tensors = use("tensors")
_variation = use("variation")

# The integrals come in whole steps of 2^-128, which `_nearest` rounds to
# coarser steps.
_BITS, _ONE = _variation.BITS, _variation.ONE
_nearest = _tensors.nearest

# The unit of energy: twice the energy that holds the electron of a hydrogen
# atom.
hartree = _orbitals.hartree

# From the integrals on, everything is in whole steps of 2^-64, which is much faster.
_SMALL = 64
_UNIT = 1 << _SMALL


class Orbitals:
    """Orbitals for both spins alike, and how electrons in them push each other.

    `single` is the energy of one electron between two active orbitals, among the nuclei and the
    inner electrons. `push` is a table over pairs of active orbitals, and `pair` gives the place
    of each. `core` is the energy of the nuclei and the inner electrons. Every entry of `single`
    and `push` is within `off` steps of 2^-64 of the truth.
    """

    def __init__(self, molecule_, inner):
        """Use the levels in the mean field of `molecule_`. The lowest `inner` stay full."""
        # The mean field of each spin, averaged, so that both spins get the same
        # orbitals.
        table = molecule_.integrals
        size = range(table.count)
        average = [
            [(x + y) // 2 for x, y in zip(p, q, strict=True)]
            for p, q in zip(*molecule_.fields, strict=True)
        ]

        # Any orbitals would do, but they must not overlap. Made so, they have small bounds.
        guess = [state for _, state in _variation.states(average, table.overlaps)]
        exactly = _variation.independent(guess, table.overlaps, table.computed)
        shapes = [[x for x, _ in shape] for shape in exactly]
        wrong = max(e for shape in exactly for _, e in shape)

        def turned(square):
            """The same table between orbitals, for each two with the first not after the last."""
            half = [
                [sum(map(int.__mul__, row, c, strict=True)) >> _BITS for row in square]
                for c in shapes
            ]
            return [
                sum(map(int.__mul__, half[p], shapes[q], strict=True)) >> _BITS
                for p in size
                for q in range(p + 1)
            ]

        # The energy of one electron, from functions to orbitals.
        single = turned(table.energies)

        # The pushes are many more, and are done in the coarser steps of `tensors`.
        coarse = _BITS - _tensors.BITS
        n, many = len(size), len(table.pushes)
        rough = [_nearest(x, coarse) for shape in shapes for x in shape]
        mixed = _tensors.Table((n, n), rough)
        push = [[_nearest(x, coarse) for x in row] for row in table.pushes]
        for _ in range(2):
            # Two indices become those of orbitals, and then the other two come first.
            rows = [x for i in size for j in size for x in push[table.pair[i][j]]]
            part = _tensors.sums("pi, ijx -> pjx", mixed, _tensors.Table((n, n, many), rows))
            part = _tensors.sums("qj, pjx -> pqx", mixed, part).entries
            kept = [(p * n + q) * many for p in size for q in range(p + 1)]
            push = list(zip(*[part[k : k + many] for k in kept], strict=True))

        # Back to the finer steps of the rest.
        push = [[x << coarse for x in row] for row in push]

        # Each of the four sums multiplies an error by at most `reach`, the most that the sizes
        # in an orbital add up to. An error in a shape counts once for each function in the sum.
        # Rounding to coarser steps is an error of one more step in the shapes and in the table,
        # and each sum of products is off by two.
        step = 1 << coarse
        reach = max(sum(map(abs, shape)) + n * (wrong + step) for shape in shapes) // _ONE + 1
        largest = max(max(map(abs, row)) for row in table.pushes) // _ONE + 1
        strongest = max(max(map(abs, row)) for row in table.energies) // _ONE + 1
        loose = n * wrong
        off = (table.computed + step) * reach**4 + 4 * (loose + n * step) * reach**3 * largest

        # Pushes that `screen` left out are zero, and each block is off by its own bound.
        off += table.orbital_gap(shapes, wrong + step)
        off += 4 * 2 * step * reach**3

        # `off` bounds the error of each push, and `alone` that of each energy
        # of one electron.
        alone = table.computed * reach**2 + 2 * loose * reach * strongest + 2 * reach
        self._without(inner, single, push, off, alone, table.pair, molecule_.integrals.repulsion())

    def _without(self, inner, single, push, off, alone, pair, nuclei):
        """Put two electrons in each inner orbital, and make their field part of `single`."""
        # The energy of the inner pairs: each electron's own, then every push
        # between two of them, less the exchange between those of equal spin.
        # The nuclei repel on top of that.
        core, full = 0, range(inner)
        for i in full:
            core += 2 * single[pair[i][i]]
            for j in full:
                core += 2 * push[pair[i][i]][pair[j][j]] - push[pair[i][j]][pair[i][j]]
        self.core = nuclei + _variation.number((core, 2 * inner * alone + 3 * inner**2 * off))

        # Each active electron feels the inner pairs as a fixed field, added to
        # its own energy. Everything is then rounded to the coarser steps of
        # 2^-64.
        rest = range(inner, len(pair))
        self.count = len(rest)
        self.single = [
            [
                _nearest(
                    single[pair[p][q]]
                    + sum(
                        2 * push[pair[p][q]][pair[k][k]] - push[pair[p][k]][pair[q][k]]
                        for k in full
                    ),
                    _BITS - _SMALL,
                )
                for q in rest
            ]
            for p in rest
        ]

        # Only the pushes among the active orbitals are kept.
        kept = [pair[p][q] for p in rest for q in rest if q <= p]
        self.push = [[_nearest(push[x][y], _BITS - _SMALL) for y in kept] for x in kept]
        self.pair = [row[: self.count] for row in pair[: self.count]]

        # `single` is off by the first of these, and `push` by the second, also if `inner` is 0.
        self.off = (max(alone + 3 * inner * off, off) >> _BITS - _SMALL) + 2


class Mixture:
    """The best mixture found of arrangements of electrons.

    An arrangement is a whole number whose bits say which places are taken: first those with
    spin up, and then those with spin down.
    """

    def __init__(self, orbitals, filled, cutoff, start=None, limit=20000):
        """`filled` says how many active electrons have spin up and how many down.

        Arrangements that pull on the state by less than `cutoff` hartrees are left out. The
        search starts with the lowest orbitals full, or with the places in `start`. It never
        leaves the symmetry of its start, so another one can find a higher state.
        """
        # Each spin has n places, one in each orbital.
        n = orbitals.count
        if not all(0 <= number <= n for number in filled):
            raise ChemError(f"{filled} electrons do not fit in {n} orbitals")
        self.orbitals, self._lists, self._left_out = orbitals, {}, {}

        # Which places an electron passes on its way between two others.
        self._passed = [
            [sum(1 << p for p in range(min(i, a) + 1, max(i, a))) for a in range(2 * n)]
            for i in range(2 * n)
        ]

        # How hard a cloud in orbital a pushes one in orbital b, which every
        # arrangement uses.
        push, pair = orbitals.push, orbitals.pair
        self._across = [[push[pair[a][a]][pair[b][b]] for b in range(n)] for a in range(n)]
        self._halves = {}

        # The start: the lowest orbitals full, unless told otherwise, with a
        # weight of 1.
        up, down = start or (range(filled[0]), range(filled[1]))
        if (len(set(up)), len(set(down))) != tuple(filled):
            raise ChemError(f"the start must have {filled} electrons in different places")
        self.arrangements = [sum(1 << p for p in up) | sum(1 << p + n for p in down)]
        self.weights = [_UNIT]

        # The table of energies between arrangements, row by row: which columns
        # are not zero (`_rows`), and what is there (`_cells`).
        self._rows = [[0]]
        self._cells = [[self._own(self.arrangements[0])]]
        self._level = self._cells[0][0]

        # Pull in, mix, and repeat, until a round adds under 1% more
        # arrangements, or the energy falls by less than 2^-20 hartrees.
        cut = round(cutoff * _UNIT)
        while True:
            more = self._pulled_in(cut)
            if len(self.arrangements) + len(more) > limit:
                raise ChemError(f"that needs over {limit} arrangements: use a larger cutoff")
            self._add(sorted(more))
            before = self._level
            self._mix()
            if len(more) * 100 <= len(self.arrangements) or before - self._level < _UNIT >> 20:
                break
        self.energy = self._energy(sum(filled))

    # --- The energy between arrangements (the rules of Slater and Condon) ---

    def _places(self, arrangement):
        """The places taken in an arrangement, lowest first."""
        return _ones(arrangement)

    def _half(self, bits):
        """The energy of electrons with equal spins in these orbitals, and their push on others."""
        n, push, pair = self.orbitals.count, self.orbitals.push, self.orbitals.pair
        places = _ones(bits)

        # Each electron's own energy, then each two push each other, less their
        # exchange, which electrons of equal spin feel.
        energy = sum(self.orbitals.single[a][a] for a in places)
        for a, b in _combinations(places, 2):
            energy += self._across[a][b] - push[pair[a][b]][pair[a][b]]

        # The push of all of them on an electron in each orbital: their rows of
        # the table, added up.
        rows = [self._across[a] for a in places]
        return energy, list(map(sum, zip(*rows, strict=True))) if rows else [0] * n, places

    def _own(self, arrangement):
        """The energy of one arrangement."""
        # Spin up and spin down, each worked out once and kept, as many
        # arrangements share them.
        n, halves = self.orbitals.count, []
        for bits in (arrangement & (1 << n) - 1, arrangement >> n):
            half = self._halves.get(bits)
            if not half:
                half = self._halves[bits] = self._half(bits)
            halves.append(half)

        # Both halves, and the push of the spin-up electrons on the spin-down
        # ones.
        (energy, field, _), (other, _, places) = halves
        return energy + other + sum(map(field.__getitem__, places))

    def _sign(self, arrangement, i, a):
        """-1 if an electron that goes from i to a passes an odd number of others.

        Swapping two electrons changes the sign of the state, and each one passed is a swap.
        """
        return 1 - 2 * ((arrangement & self._passed[i][a]).bit_count() & 1)

    def _one_moves(self, arrangement, i, a):
        """The energy between an arrangement and the one with the electron in i moved to a."""
        n, pair = self.orbitals.count, self.orbitals.pair

        # The orbitals of the two places, whatever the spin. The moving electron
        # feels its own energy, the push of every other electron, and exchange
        # with those of its spin, which are in the same half of the bits.
        x, y, push = i % n, a % n, self.orbitals.push
        row = push[pair[x][y]]
        total = self.orbitals.single[x][y]
        rest, half = arrangement & ~(1 << i), (1 << n) - 1
        mine, others = (rest >> n, rest & half) if i // n else (rest & half, rest >> n)
        for b in _ones(mine):
            total += row[pair[b][b]] - push[pair[x][b]][pair[y][b]]
        for b in _ones(others):
            total += row[pair[b][b]]
        return total * self._sign(arrangement, i, a)

    def _two_move(self, i, j, a, b):
        """The same for two that move, from i to a and from j to b, up to the sign."""
        n, push, pair = self.orbitals.count, self.orbitals.push, self.orbitals.pair

        # The push that moves both, less the one with the targets swapped if the
        # spins are equal.
        x, y, u, v = i % n, j % n, a % n, b % n
        value = push[pair[x][u]][pair[y][v]]
        return value if i // n ^ j // n else value - push[pair[x][v]][pair[y][u]]

    def _between(self, one, two):
        """The energy between two arrangements that differ in one or two places."""
        # The places left, and the places taken. One of each means one electron
        # moves.
        gone, new = one & ~two, two & ~one
        i, a = _lowest(gone), _lowest(new)
        if gone == 1 << i:
            return self._one_moves(one, i, a)

        # Two move: the sign comes from moving one, and then the other.
        j, b = gone.bit_length() - 1, new.bit_length() - 1
        value = self._two_move(i, j, a, b)
        after = one ^ (1 << i) ^ (1 << a)
        return value * self._sign(one, i, a) * self._sign(after, j, b)

    def between(self, one, two):
        """The energy between any two arrangements, in steps of 2^-64."""
        apart = (one ^ two).bit_count()
        if not apart:
            return self._own(one)

        # Electrons push each other two at a time, so arrangements that differ
        # in more than two electrons, or four places, have nothing between them.
        return self._between(one, two) if apart <= 4 else 0

    # --- The search, which may be rough ---

    def _moves(self, i, j):
        """Where two electrons can go from i and j, and how hard that pulls, the hardest first."""
        if (i, j) not in self._lists:
            n, push, pair = self.orbitals.count, self.orbitals.push, self.orbitals.pair
            x, y, alike = i % n, j % n, (i < n) == (j < n)

            # Every pair of target orbitals u and v, with the pull as for
            # `_two_move`. Places keep the spin of the electron that moves
            # there. A negative size sorts the largest first.
            found = []
            for u in range(n):
                row, swapped = push[pair[x][u]], push[pair[y][u]]
                for v in range(u + 1 if alike else 0, n):
                    value = row[pair[y][v]] - (swapped[pair[x][v]] if alike else 0)
                    found.append((-abs(value), u + i - x, v + j - y, value))

            # Moves that pull with nothing, or land where the electrons already
            # are, are dropped.
            kept = [
                (size, 1 << a | 1 << b, a, b, value)
                for size, a, b, value in found
                if size and not {a, b} & {i, j}
            ]
            kept.sort()
            self._lists[i, j] = [size for size, *_ in kept], kept
        return self._lists[i, j]

    def _strong(self, i, j, least):
        """The moves from i and j whose pull is at least this."""
        sizes, moves = self._lists.get((i, j)) or self._moves(i, j)

        # The list is sorted, so the strong moves are a beginning of it, found
        # by halving. They are read from the list, not copied.
        return _islice(moves, _bisect_left(sizes, 1 - least))

    def _pulled_in(self, cut):
        """Which arrangements would join the state, if `cut` is the least pull that counts."""
        known, found, n = set(self.arrangements), set(), self.orbitals.count

        # A new arrangement joins if its energy with one already in, times that
        # one's weight, is over the cutoff. So the heavier an arrangement, the
        # weaker the moves from it that count.
        for arrangement, weight in zip(self.arrangements, self.weights, strict=True):
            least = cut * _UNIT // max(abs(weight), 1)
            places = self._places(arrangement)

            # Every two electrons that can move together.
            for i, j in _combinations(places, 2):
                left = arrangement ^ (1 << i) ^ (1 << j)
                found.update(
                    [left | bits for _, bits, *_ in self._strong(i, j, least) if not left & bits]
                )

            # Single moves have no sorted list, so they are tried one by one,
            # and only from arrangements with a weight over 2^-6. An electron
            # keeps its spin.
            if abs(weight) > _UNIT >> 6:
                for i in places:
                    side = ((1 << n) - 1) << n * (i // n)
                    for a in _ones(side & ~arrangement):
                        if abs(self._one_moves(arrangement, i, a)) > least:
                            found.add(arrangement ^ (1 << i) ^ (1 << a))
        return found - known

    def _add(self, more):
        """Put new arrangements in the table of energies, which holds only what is not zero."""
        for new in more:
            at = len(self.arrangements)

            # At most two electrons can move at once, so up to four places may differ.
            apart = map(int.bit_count, map(new.__xor__, self.arrangements))
            near = list(_compress(range(at), map(_WITHIN_FOUR.__getitem__, apart)))
            cells = [self._between(new, self.arrangements[k]) for k in near]

            # The table is symmetric: the new row, and a new column in each old
            # row it meets.
            for k, cell in zip(near, cells, strict=True):
                self._rows[k].append(at)
                self._cells[k].append(cell)
            self._rows.append([*near, at])
            self._cells.append([*cells, self._own(new)])
            self.arrangements.append(new)
            self.weights.append(0)

    def _mix(self, rounds=40):
        """Find the mixture with the lowest energy.

        Each round looks at the state, the change that its error calls for, and the last change,
        and takes the best mixture of these three (Knyazev, SIAM J. Sci. Comput. 23, 517 (2001)).
        """
        # One more place than needed, so that the getter always returns a list. It is not used.
        getters = [_itemgetter(*row, 0) for row in self._rows]

        # The energy of each arrangement by itself: the middle of the table.
        own = [
            cells[row.index(k)]
            for k, (row, cells) in enumerate(zip(self._rows, self._cells, strict=True))
        ]

        def applied(x):
            """The table of energies times a list of weights."""
            pairs = zip(self._cells, getters, strict=True)
            # Each getter gives the extra place above last, and `map` stops before it.
            return [
                sum(map(int.__mul__, cells, get(x), strict=False)) >> _SMALL for cells, get in pairs
            ]

        state = _scaled(self.weights)
        pulled, last = applied(state), None
        for _ in range(rounds):
            # The energy of the state, and how far it is from keeping its
            # energy: the error is zero only for a state that the table merely
            # scales.
            level = _dot(state, pulled)
            error = [y - (level * x >> _SMALL) for x, y in zip(state, pulled, strict=True)]
            if _dot(error, error) < _UNIT >> 34:
                self.weights, self._level = state, level
                return

            # Each part of the error, over how far that arrangement's own energy
            # lies from the level, as if the table had nothing else. Gaps under
            # 2^-5 are raised to that.
            step = []
            for x, d in zip(error, own, strict=True):
                gap = d - level
                step.append(x * _UNIT // (gap if abs(gap) > _UNIT >> 5 else _UNIT >> 5))

            # The small tables of energy and overlap among the two or three
            # directions, made symmetric against rounding, and their lowest
            # state.
            span = [state, _scaled(step)] + ([last] if last else [])
            raised = [pulled, applied(span[1])] + ([applied(last)] if last else [])
            h = [[_dot(x, y) << _BITS - _SMALL for y in raised] for x in span]
            h = [[(h[i][j] + h[j][i]) // 2 for j in range(len(span))] for i in range(len(span))]
            s = [[_dot(x, y) << _BITS - _SMALL for y in span] for x in span]
            shares = [x >> _BITS - _SMALL for x in _variation.states(h, s)[0][1]]

            # The new state, and the change it made, which the next round may
            # use again.
            last = _scaled(_joined(shares[1:], span[1:]))
            state = _scaled(_joined(shares, span))
            pulled = applied(state)
        raise ChemError(
            f"the mixture did not settle in {rounds} rounds, so its energy would mean little; use "
            "a larger `cutoff`, or a molecule that is less stretched"
        )

    # --- What the state is worth ---

    def _energy(self, electrons):
        """The energy of the mixture with a bound. The weights are whole numbers, so exact."""
        # The energy is x . table . x over x . x, worked out with whole numbers.
        x = self.weights
        above = sum(
            weight * sum(cell * x[k] for k, cell in zip(row, cells, strict=True))
            for weight, row, cells in zip(x, self._rows, self._cells, strict=True)
        )
        below = sum(weight * weight for weight in x)

        # No cell adds more than one `single` for each electron, and two `push` for each two.
        off = (electrons + electrons**2) * self.orbitals.off

        # Each cell is off by `off` at most, and the weights multiply that.
        missing = off * sum(map(abs, x)) ** 2
        value = _variation.number(
            ((above << _BITS - _SMALL) // below, (missing << _BITS - _SMALL) // below + 2)
        )
        return self.orbitals.core + value

    def left_out(self, cutoff):
        """How much the arrangements that were left out would still lower the energy.

        An estimate by second-order perturbation, as in `perturbation`. It is not a bound.
        """
        # The mixture never changes, so each cutoff is worked out once.
        cut = round(cutoff * _UNIT)
        if cut not in self._left_out:
            self._left_out[cut] = self._missing(cut)
        return self._left_out[cut]

    def _missing(self, cut):
        """`left_out` for a cutoff in steps of 2^-64."""
        # Gather how hard the state pulls on each arrangement outside it, from
        # every two electrons that move, down to this cutoff, which is usually
        # finer than the one the search used.
        pulls = {}
        found, passing, small = pulls.get, self._passed, _SMALL
        for arrangement, weight in zip(self.arrangements, self.weights, strict=True):
            least = cut * _UNIT // max(abs(weight), 1)
            for i, j in _combinations(self._places(arrangement), 2):
                left = arrangement ^ (1 << i) ^ (1 << j)

                # The sign counts the electrons passed: by the first, then by
                # the second, once the first has moved. Only whether the total
                # is odd matters, so the places that both pass, which count
                # twice, can be left out.
                first, second, moved = passing[i], passing[j], arrangement ^ (1 << i)
                for _, bits, a, b, value in self._strong(i, j, least):
                    if left & bits:
                        continue
                    passed = (arrangement & first[a]) ^ (moved ^ (1 << a)) & second[b]
                    pull = value * weight >> small
                    new = left | bits
                    pulls[new] = found(new, 0) + (-pull if passed.bit_count() & 1 else pull)

        # Those already in the state are not left out. Each of the rest lowers
        # the energy by its pull squared, over how far its own energy lies above
        # the state's.
        for arrangement in self.arrangements:
            pulls.pop(arrangement, None)
        level, own = self._level, self._own
        total = sum((pull * pull) // (level - own(new)) for new, pull in pulls.items())
        return exact(total) / _UNIT


# Whether two arrangements that differ in this many places can have energy
# between them.
_WITHIN_FOUR = [True] * 5 + [False] * 200


def _lowest(bits):
    """The place of the lowest bit that is set."""
    return (bits & -bits).bit_length() - 1


def _ones(bits):
    """The places of the bits that are set, lowest first."""
    found = []
    while bits:
        low = bits & -bits
        found.append(low.bit_length() - 1)
        bits ^= low
    return found


def _dot(x, y):
    """The sum of the products of two lists, in steps of 2^-64."""
    return sum(map(int.__mul__, x, y, strict=True)) >> _SMALL


def _scaled(x):
    """The list made to have length 1, unless it is all zeros."""
    size = _isqrt(sum(map(int.__mul__, x, x, strict=True)))
    return [v * _UNIT // size for v in x] if size else list(x)


def _joined(shares, states):
    """The states added up, each times its share."""
    return [
        sum(map(int.__mul__, shares, xs, strict=True)) >> _SMALL for xs in zip(*states, strict=True)
    ]


def correlated(molecule_, cutoff, start=None):
    """The best mixture for a molecule, with two inner electrons for each atom beyond helium."""
    # The inner pair of each heavier atom takes one electron of each spin out of
    # the search.
    inner = sum(1 for z in molecule_.protons if z > 2)
    filled = tuple(number - inner for number in molecule_.filled)
    return Mixture(Orbitals(molecule_, inner), filled, cutoff, start)


def estimate(mixture):
    """The energy with what was left out, to about a thousandth of a hartree. Not a bound."""
    return mixture.energy + mixture.left_out(exact("5e-5"))


def _electrons_in_pairs(mixture, molecule_):
    """The molecule has as many electrons with spin up as with spin down."""
    return molecule_.filled[0] == molecule_.filled[1]


@law(
    when=_electrons_in_pairs,
    source=(
        "Wikipedia, Configuration interaction, "
        "https://en.wikipedia.org/wiki/Configuration_interaction, read on 2026-12-20; "
        "Wikipedia, Variational method (quantum mechanics), "
        "https://en.wikipedia.org/wiki/Variational_method_(quantum_mechanics), read on "
        "2026-12-20"
    ),
    source=(
        "Wikipedia, Configuration interaction, "
        "https://en.wikipedia.org/wiki/Configuration_interaction, read on 2026-12-20; "
        "Wikipedia, Variational method (quantum mechanics), "
        "https://en.wikipedia.org/wiki/Variational_method_(quantum_mechanics), read on "
        "2026-12-20"
    ),
)
def mixing_never_hurts(mixture, molecule_):
    """Electrons that may dodge each other have less energy than in one arrangement.

    For molecules whose electrons are all in pairs. With unpaired ones, `molecular_orbitals` may
    give the two spins different orbitals, which a mixture of a few arrangements may not match.
    """
    return mixture.energy <= molecule_.energy


def _richer_orbitals_for_light_atoms(found, measured_, molecule_):
    """The molecule has the richer orbitals, which exist only for hydrogen, carbon, nitrogen, and
    oxygen.
    """
    return molecule_.rich


@law(
    when=_richer_orbitals_for_light_atoms,
    source=(
        "Wikipedia, Configuration interaction, "
        "https://en.wikipedia.org/wiki/Configuration_interaction, read on 2026-12-20"
    ),
    source=(
        "Wikipedia, Configuration interaction, "
        "https://en.wikipedia.org/wiki/Configuration_interaction, read on 2026-12-20"
    ),
)
def gives_the_bond(found, measured_, molecule_):
    """Approximate: the energy to take a molecule apart is at most 15% below what is measured.

    With the richer orbitals, and for molecules of hydrogen, carbon, nitrogen, and oxygen. What
    is still missing needs more orbitals. The zero-point motion of the nuclei, about 2% of it in
    nitrogen and 6% in water, is not taken off.
    """
    return exact("0.85") < found / measured_ < 1


# A hartree for each molecule, as an energy for a mole of them, to compare with
# measured heats.
kilojoules = hartree * _constants.avogadro

# Nitrogen and water at their measured shapes, as in `molecular_orbitals`.
# Nitrogen is 2.074353 Bohr radii long, or 1.0977 angstroms. Water has an O-H
# bond of about 0.9578 angstroms and an angle of about 104.48 degrees; the
# hydrogens sit to each side and above.
_length = exact("2.074353")
_nitrogen = _orbitals.in_pairs(N, N, _length)
rich_nitrogen = _orbitals.in_pairs(N, N, _length, rich=True)
_side, _up = exact("1.430901"), exact("1.108351")
rich_water = _orbitals.Molecule(
    [(O, (0, 0, 0)), (H, (_side, 0, _up)), (H, (-_side, 0, _up))], rich=True
)


def _alone(atom, unpaired, rich=True):
    """The estimated energy of an atom with this many unpaired electrons.

    Its electrons dodge each other, as in a molecule.
    """
    place = [(atom, (0, 0, 0))]
    found = _orbitals.Molecule(place, unpaired=unpaired, rich=rich)
    return estimate(correlated(found, exact("0.001")))


# The atoms and molecules that the theorems below take apart. Hydrogen has one
# unpaired electron, nitrogen three, and oxygen two, as in their lowest states.
hydrogen_atom, nitrogen_atom, oxygen_atom = _alone(H, 1), _alone(N, 3), _alone(O, 2)
mixed_nitrogen = correlated(rich_nitrogen, exact("0.003"))
mixed_water = correlated(rich_water, exact("0.003"))


@theorem
def two_electrons_match_the_direct_way():
    """For H2, `covalent_bonds` mixes pairs with other code, and finds the same energy."""
    # A stand-in molecule with the 22 functions of `covalent_bonds`, and a
    # cutoff so small that every arrangement joins. Both are then exact in those
    # functions, so they must agree.
    distance = exact("1.4")
    table = _bonds.integrals(distance)
    model = thing("H2", integrals=table, fields=[table.energies] * 2)
    every = Mixture(Orbitals(model, 0), (1, 1), exact("1e-8"))
    return abs(every.energy - _bonds.two_electrons(distance)) < exact("1e-8")


@theorem
def dodging_triples_the_bond_of_nitrogen():
    """From the same few orbitals, the bond grows from under 1/5 to over 1/2 of what is measured."""
    # The bond is the energy of two atoms less that of the molecule: in one
    # arrangement, and then in a mixture. The measured bond is the triple bond
    # of nitrogen in `molecules`.
    mixture = correlated(_nitrogen, exact("1e-5"))
    parts = 2 * _orbitals.alone(N, 3)
    before, after = ((parts - energy) * kilojoules for energy in (_nitrogen.energy, mixture.energy))
    whole_bond = _molecules.bond_energy(N, N, 3)
    return (
        mixing_never_hurts(mixture, _nitrogen)
        and before < whole_bond / 5
        and whole_bond / 2 < after < whole_bond
        and after > 3 * before
    )


@theorem
def more_orbitals_give_most_of_the_bond():
    """Nitrogen and water, to 15%. No property of a molecule went in but its shape.

    Without counting how electrons dodge, the same orbitals give half of it for nitrogen.
    """
    # The bond of nitrogen in one arrangement, then with dodging for nitrogen
    # and for water. Water has two O-H bonds, so it is compared with twice the
    # measured one.
    atom = _orbitals.Molecule([(N, (0, 0, 0))], unpaired=3, rich=True)
    plain = (2 * atom.energy - rich_nitrogen.energy) * kilojoules
    nitrogen = (2 * nitrogen_atom - estimate(mixed_nitrogen)) * kilojoules
    water_ = (oxygen_atom + 2 * hydrogen_atom - estimate(mixed_water)) * kilojoules
    return (
        plain < _molecules.bond_energy(N, N, 3) / 2
        and gives_the_bond(nitrogen, _molecules.bond_energy(N, N, 3), rich_nitrogen)
        and gives_the_bond(water_, 2 * _molecules.bond_energy(O, H), rich_water)
    )


@theorem
def few_arrangements_matter():
    """Nitrogen has ten billion ways to place its outer electrons. Under 3000 are used."""
    # Five outer electrons of each spin, in 28 orbitals: the 30 of the rich set,
    # less the two inner ones. Spin up and spin down are placed independently,
    # hence the square.
    ways = _identical.arrangements(5, 28, fermions=True) ** 2
    return ways > 9 * 10**9 and len(mixed_nitrogen.arrangements) < 3000


@theorem
def what_is_left_out_is_found_again():
    """A finer search finds lower energies, and less is left out. The sum stays the same."""
    # Half the cutoff of `mixed_water`. The estimates of both must agree to a
    # thousandth.
    finer = correlated(rich_water, exact("0.0015"))
    both = [estimate(x) for x in (mixed_water, finer)]
    return finer.energy < mixed_water.energy and abs(both[0] - both[1]) < exact("0.001")


@theorem
def nitrogen_comes_apart_into_atoms():
    """Far apart, the energy is that of two atoms, each with three unpaired electrons.

    With one orbital for each pair it would be over 25 eV too high: half of the electrons would
    often be on the wrong atom.
    """
    # Two nitrogen atoms 8 Bohr radii apart, which hardly touch.
    far = _orbitals.in_pairs(N, N, exact(8))
    parts = 2 * _orbitals.alone(N, 3)
    gap = correlated(far, exact("1e-5")).energy - parts
    return abs(gap) < exact("1e-4") and (far.energy - parts) * hartree > quantity("25 eV")


@theorem
def oxygen_can_be_excited():
    """Pairing the two lone electrons of oxygen costs 1.04 eV. Measured: 0.98 (7918 cm^-1).

    `molecular_orbitals` finds more than twice that. The state is known as singlet oxygen. The
    search starts from a pair in one of the two orbitals, and so stays in that symmetry.
    """
    # Oxygen at its length of 2.281844 Bohr radii, or 1.2075 angstroms, in its
    # lowest state with two unpaired electrons. Then the same orbitals with six
    # active electrons of each spin.
    lowest = _orbitals.in_pairs(O, O, exact("2.281844"), unpaired=2)
    ground = correlated(lowest, exact("1e-5"))
    paired = Mixture(ground.orbitals, (6, 6), exact("1e-5"), start=(range(6), range(6)))
    cost = (paired.energy - ground.energy) * hartree
    return quantity("0.95 eV") < cost < quantity("1.1 eV")


@theorem
def a_search_that_makes_no_sense_is_refused():
    """Too many electrons, a start with the wrong number, and too many arrangements."""
    # Nine electrons of one spin in eight orbitals; a start with two electrons
    # in one place; and a limit of ten arrangements. Each must be refused.
    orbitals = Orbitals(_nitrogen, 2)
    cases = [
        {"filled": (9, 0), "cutoff": exact(1)},
        {"filled": (2, 2), "cutoff": exact(1), "start": ((0, 0), (0, 1))},
        {"filled": (5, 5), "cutoff": exact("1e-4"), "limit": 10},
    ]
    for case in cases:
        try:
            Mixture(orbitals, **case)
        except ChemError:
            continue
        return False
    return True


@theorem
def the_bond_is_judged_only_for_rich_orbitals():
    """Plain orbitals are refused: only the richer ones were compared with measurements."""
    bond = _molecules.bond_energy(N, N, 3)
    return gives_the_bond.applies(bond, bond, rich_nitrogen) and not gives_the_bond.applies(
        bond, bond, _nitrogen
    )


@theorem
def mixing_is_judged_only_for_electrons_in_pairs():
    """An atom of nitrogen, with three unpaired electrons, is refused, and a molecule is not."""
    atom = _orbitals.Molecule([(N, (0, 0, 0))], unpaired=3)
    return mixing_never_hurts.applies(mixed_nitrogen, _nitrogen) and not (
        mixing_never_hurts.applies(mixed_nitrogen, atom)
    )
