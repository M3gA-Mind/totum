"""Electrons that dodge each other in larger molecules, where arrangements are too many to list.

In `electron_correlation` a state is a mixture of arrangements, and those that matter grow without
end as a molecule grows. But most of them are several separate events at once: two electrons
dodge each other here while two others do so there. How often both happen is the product of how
often each does. So it is enough to know the single events. With T for all ways in which one or
two electrons leave their orbitals, the state is

    e^T = 1 + T + T^2 / 2 + ...

applied to the arrangement with one orbital for each pair (Coester; Cizek, J. Chem. Phys. 45,
4256 (1966)). Then two molecules far apart have exactly the energy of each added up, which no
short list of arrangements gives.

The amounts in T follow from asking that H e^T, seen from each arrangement with one or two
electrons moved, is e^T times the energy. The equations are those of Helgaker, Jorgensen, and
Olsen, Molecular Electronic-Structure Theory (2000), section 13.7, for molecules whose electrons
are all in pairs. Three electrons that dodge at once are then added approximately (Raghavachari,
Trucks, Pople, and Head-Gordon, Chem. Phys. Lett. 157, 479 (1989)).

The price is that the rule of Ritz does not hold: the energy may be below the true one, and it is
not a bound. It fails where one arrangement is no longer a fair start, such as in molecules that
are pulled apart. Lengths are in Bohr radii and energies in hartrees.
"""

from itertools import combinations as _combinations
from itertools import permutations as _permutations

_bonds = use("covalent_bonds")
_correlation = use("electron_correlation")
_molecules = use("molecules")
_orbitals = use("molecular_orbitals")
_tensors = use("tensors")
_sums, _Table, _ONE = _tensors.sums, _tensors.Table, _tensors.ONE
_nearest = _tensors.nearest

hartree = _orbitals.hartree

# In the rules below, i to n are orbitals that start full, and a to d those that start empty.


def _swapped(both, two, less):
    """Twice one table, minus the same table with two indices swapped."""
    return both.times(2) - _sums(f"{two} -> {less}", both)


class Clusters:
    """How electrons in pairs leave their orbitals, one or two at a time.

    `energy` is that of the whole molecule. `singles` and `doubles` hold the amounts in T, with
    indices "ai" and "aibj". `missed` is how far the equations are from being fulfilled, at most.
    """

    def __init__(self, molecule_, inner=None, rounds=60, close=None):
        """Solve for the amounts, until no equation is off by more than `close` hartrees.

        The lowest `inner` orbitals stay full: by default, one for each atom beyond helium.
        """
        if molecule_.filled[0] != molecule_.filled[1]:
            raise ChemError("coupled clusters need electrons that are all in pairs here")

        # An atom beyond helium has one pair close to its nucleus, which takes
        # no part in bonds.
        if inner is None:
            inner = sum(1 for z in molecule_.protons if z > 2)
        orbitals = _correlation.Orbitals(molecule_, inner)

        # Count the pairs that may move, and the empty orbitals they may move
        # to.
        self.full = molecule_.filled[0] - inner
        self.empty = orbitals.count - self.full
        if self.full < 1 or self.empty < 1:
            raise ChemError("there must be active electrons, and empty orbitals for them")

        # `electron_correlation` keeps its tables in steps of 2^-64, and
        # `tensors` in coarser ones. Round each entry, and add 2 steps to the
        # bound `off` on how far it is from the truth.
        self.core, n = orbitals.core, orbitals.count
        shift = 64 - _tensors.BITS
        self._off = (orbitals.off >> shift) + 2
        self._single = _Table((n, n), [_nearest(x, shift) for row in orbitals.single for x in row])

        # The pushes between electrons, with four indices: two for each
        # electron's orbitals.
        pairs = [k for row in orbitals.pair for k in row]
        short = [[_nearest(x, shift) for x in row] for row in orbitals.push]
        self._push = _Table((n,) * 4, [short[k][m] for k in pairs for m in pairs])
        self._levels = self._field(self._single, self._push)

        # Start with no moves at all, and solve until each equation is off by at
        # most `close`.
        o, v = self.full, self.empty
        self._three = None
        self.singles = _Table((v, o), [0] * (v * o))
        self.doubles = _Table((v, o, v, o), [0] * (v * o) ** 2)
        self._solve(rounds, round((close or exact("1e-7")) * _ONE))
        self.energy = self.core + self._worth()

    def _ranges(self, kinds):
        """Ranges of orbitals, for letters such as "ovov": full, empty, full, empty."""
        return [slice(None, self.full) if k == "o" else slice(self.full, None) for k in kinds]

    def _field(self, single, push):
        """The energy of one electron in the field of all pairs."""
        n, full = single.sizes[0], range(self.full)
        entries, flat = list(single.entries), push.entries

        # Each full orbital k holds two electrons, and both push on this one.
        # The one with the same spin also swaps places with it, which takes off
        # one push of the form (p k | k q).
        for k in full:
            near = flat[k * n + k :: n * n]
            for p in range(n):
                for q in range(n):
                    entries[p * n + q] += 2 * near[p * n + q] - flat[((p * n + k) * n + k) * n + q]
        return _Table((n, n), entries)

    def _dressed(self):
        """Both tables of energies, as seen by electrons after the single moves: e^-T H e^T.

        An electron may be put in a only as far as it did not come from i, and can be taken from
        i also where it went.
        """
        n, full = self._single.sizes[0], self.full
        old, new = range(full), range(full, n)
        out = _sums("ai -> ia", self.singles)

        def dressed(table):
            """Dress each index in turn: the first as "a", the next as "i", and so on."""
            entries, count = list(table.entries), len(table.sizes)
            for place in range(count):
                before, after = n**place, n ** (count - place - 1)
                if place % 2:
                    _carried(entries, (before, n, after), new, old, out, int.__add__)
                else:
                    _carried(entries, (before, n, after), old, new, self.singles, int.__sub__)
            return _Table(table.sizes, entries)

        # Dress each index of each table once: the two of `single`, and the four
        # of `push`.
        return dressed(self._single), dressed(self._push)

    def _wrong(self):
        """By how much each equation is off, for one electron that moves and for two."""
        single, push = self._dressed()
        field = self._field(single, push)

        def g(kinds):
            """The part of the dressed pushes with indices of these kinds, such
            as "ovov"."""
            return push.part(*self._ranges(kinds))

        def f(kinds):
            """The part of the dressed field with indices of these kinds, such
            as "vo"."""
            return field.part(*self._ranges(kinds))

        # Two electrons of opposite spin see the amounts `t`. Those of equal
        # spin also see them swapped, with the opposite sign: `u` holds both at
        # once, and `crossed` does so for pushes.
        t = self.doubles
        u = _swapped(t, "aibj", "ajbi")
        ovov = g("ovov")
        crossed = _swapped(ovov, "ldkc", "lckd")

        # One electron moves: the field that moves it, and how the pairs that
        # move pull on it.
        one = f("vo") + _sums("ckdi, adkc -> ai", u, g("vvov"))
        one -= _sums("akcl, kilc -> ai", u, g("ooov"))
        one += _sums("aick, kc -> ai", u, f("ov"))

        # Two electrons push each other out, and push each other on in their new places.
        two = g("vovo") + _sums("cidj, acbd -> aibj", t, g("vvvv"))
        stay = g("oooo") + _sums("cidj, kcld -> kilj", t, ovov)
        two += _sums("akbl, kilj -> aibj", t, stay)

        # One of them, and one of another pair. What follows holds for both ways around.
        past = g("oovv") - _sums("aldi, kdlc -> kiac", t, ovov).half()
        past = _sums("bkcj, kiac -> aibj", t, past)
        half = -past.half() - _sums("ajbi -> aibj", past)
        near = g("voov").times(2) - _sums("acki -> aikc", g("vvoo"))
        near += _sums("aidl, ldkc -> aikc", u, crossed).half()
        half += _sums("bjck, aikc -> aibj", u, near).half()

        # Each of them alone, in the field of all others.
        new = f("vv") - _sums("bkdl, ldkc -> bc", u, ovov)
        old = f("oo") + _sums("cldj, kdlc -> kj", u, ovov)
        half += _sums("aicj, bc -> aibj", t, new) - _sums("aibk, kj -> aibj", t, old)

        # `half` was for one way around only, so add it again with the two
        # electrons swapped.
        return one, two + half + _sums("bjai -> aibj", half)

    def _solve(self, rounds, close):
        """Change each amount by its error over the energy of the move, again and again.

        The best mixture of the last few rounds is used each time (Pulay, Chem. Phys. Lett. 73,
        393 (1980)). None of this has to be trusted, as `missed` says how good the result is.
        """
        # The energy of each orbital, along the diagonal of the field. A move
        # costs the energy of the empty orbital less that of the full one, and
        # two moves cost the sum of both.
        n = self._levels.sizes[0]
        level = self._levels.entries[:: n + 1]
        gaps = [a - i for a in level[self.full :] for i in level[: self.full]]
        if min(gaps) <= 0:
            raise ChemError("an empty orbital is below a full one, so this is no fair start")
        both = [gap + other for gap in gaps for other in gaps]

        tried, changes = [], []
        for _ in range(rounds):
            # Stop once no equation is off by more than `close`.
            one, two = self._wrong()
            self.missed = exact(max(map(abs, one.entries + two.entries))) / _ONE
            if self.missed * _ONE <= close:
                return

            # Change each amount by its error over the cost of its move.
            step = [-x * _ONE // gap for x, gap in zip(one.entries, gaps, strict=True)]
            step += [-x * _ONE // gap for x, gap in zip(two.entries, both, strict=True)]

            # Keep the last 6 tries and their changes, and go on from the best
            # mixture of them.
            now = self.singles.entries + self.doubles.entries
            tried = [*tried, list(map(int.__add__, now, step, strict=True))][-6:]
            changes = [*changes, step][-6:]
            found = _best(tried, changes)
            some = len(gaps)
            self.singles = _Table(self.singles.sizes, found[:some])
            self.doubles = _Table(self.doubles.sizes, found[some:])
        raise ChemError(f"the equations are not solved after {rounds} rounds")

    # --- What the amounts are worth ---

    def _worth(self):
        """The energy of the active electrons for these amounts, with a bound on the rounding.

        The amounts are used exactly as they are, so only the tables of energies are off. This
        says nothing about how far the amounts are from the right ones: see `missed`.
        """
        # The energy of the first arrangement: two electrons in each full
        # orbital, each pair pushed by every other, less what electrons of equal
        # spin gain by swapping places.
        full, n, flat = range(self.full), self._single.sizes[0], self._push.entries
        total = 2 * sum(self._single.entries[i * n + i] for i in full) * _ONE
        for i in full:
            for j in full:
                both, apart = ((i * n + i) * n + j) * n + j, ((i * n + j) * n + i) * n + j
                total += (2 * flat[both] - flat[apart]) * _ONE

        # What the moves add: each single move through the field, and each pair
        # of moves, two single ones at once among them, through the pushes.
        field = self._levels.part(*self._ranges("ov"))
        singles = _sums("ai -> ia", self.singles)
        total += 2 * sum(map(int.__mul__, field.entries, singles.entries, strict=True))
        push = _swapped(self._push.part(*self._ranges("ovov")), "iajb", "ibja")
        pairs = self.doubles + _sums("ai, bj -> aibj", self.singles, self.singles)
        pairs = _sums("aibj -> iajb", pairs)
        total += sum(map(int.__mul__, push.entries, pairs.entries, strict=True))

        # An entry of `push` counts up to three times for each two electron pairs and for each
        # amount, and one of `field` holds three for each pair. Amounts were rounded by 2 steps.
        reach = 2 * self.full + 3 * self.full**2
        reach += 2 * (1 + 3 * self.full) * (sum(map(abs, singles.entries)) // _ONE + 1)
        reach += 3 * (sum(map(abs, pairs.entries)) // _ONE + 1)
        missing = reach * self._off + 2 * (sum(map(abs, push.entries)) // _ONE + 1)
        return Quantity.bounded(exact(total) / _ONE**2, (0,) * 7, exact(missing) / _ONE)

    def triples(self):
        """About what three electrons gain by dodging each other at once. Not a bound.

        This is the correction known as (T), in the form of Rendell, Lee, and Komornicki, Chem.
        Phys. Lett. 178, 462 (1991). It is worked out once, as the amounts do not change.
        """
        if self._three is None:
            self._three = self._at_once()
        return self._three

    def _at_once(self):
        """What `triples` gives, worked out."""
        # The energy of each orbital, and a slice for each full orbital to hold
        # it fixed.
        o, v = range(self.full), self.empty
        n = self._levels.sizes[0]
        level = self._levels.entries[:: n + 1]
        each, every = [slice(i, i + 1) for i in o], slice(None)

        def cut(table, *ranges):
            """The part of a table with some indices held fixed, which are then left out."""
            found = table.part(*ranges)
            kept = [len(range(m)[r]) for m, r in zip(table.sizes, ranges, strict=True)]
            fixed = [r in each for r in ranges]
            return _Table([m for m, x in zip(kept, fixed, strict=True) if not x], found.entries)

        # Only three kinds of push take part.
        push = {k: self._push.part(*self._ranges(k)) for k in ("vvvo", "vooo", "vovo")}
        t = self.doubles

        # With i, or j and k, held fixed.
        rise = [cut(push["vvvo"], every, every, every, i) for i in each]
        fall = [[cut(push["vooo"], every, k, j, every) for j in each] for k in each]
        near = [[cut(push["vovo"], every, j, every, k) for k in each] for j in each]
        pair = [[cut(t, every, k, every, j) for j in each] for k in each]
        some = [cut(t, every, i, every, every) for i in each]
        alone = [cut(self.singles, every, i) for i in each]

        # The energy of every three empty orbitals together, in the order of the
        # tables below.
        high = [a + b + c for a in level[-v:] for b in level[-v:] for c in level[-v:]]
        total = 0

        # Each three full orbitals i <= j <= k at once, taken once.
        for i, j, k in _triples(o):
            # `joined` is what the pairs pass on to a third electron. `apart`
            # adds a single move beside a pair that the pushes make.
            joined = apart = _Table((v,) * 3, [0] * v**3)
            for (p, x), (q, y), (r, z) in _permutations(zip((i, j, k), "abc", strict=True)):
                # p takes x, and so on. One of three pushes another on to y, or is pushed back.
                back = f"{x}{y}{z} -> abc"
                part = _sums(f"{y}d{x}, {z}d -> {x}{y}{z}", rise[p], pair[r][q])
                part -= _sums(f"{z}l, {x}{y}l -> {x}{y}{z}", fall[r][q], some[p])
                joined += _sums(back, part)
                if y < z:
                    apart += _sums(f"{x}, {y}{z} -> abc", alone[p], near[q][r])
            apart += joined

            # The mixtures of the orders of a, b, c that the form of Rendell,
            # Lee, and Komornicki asks for, once the spins of the electrons are
            # added up.
            one = joined.times(4) + _sums("bca -> abc", joined) + _sums("cab -> abc", joined)
            two = apart.times(3) - _sums("cba -> abc", apart)
            two = two - _sums("bac -> abc", apart) - _sums("acb -> abc", apart)

            # Divide by the energy of the three full orbitals less that of the
            # three empty ones, which is below zero, so three electrons that
            # dodge at once lower the energy.
            low = level[i] + level[j] + level[k]
            share = sum(
                x * y // (low - top)
                for x, y, top in zip(one.entries, two.entries, high, strict=True)
            )

            # i, j, k stand for every order of themselves: 6 if all differ, 3 if
            # two are alike.
            total += share * (1 if i == k else 6 if i < j < k else 3)
        return exact(total) / (9 * _ONE)


def _carried(entries, sizes, source, target, amounts, work):
    """Change the rows `target` of one index of a table by `amounts` times its rows `source`.

    `entries` change in place. `sizes` says how many places there are before the index, along it,
    and after it. `amounts` has a row for each target and a column for each source, and `work`
    puts what is moved together with what was there. Each moved entry is one sum, rounded to the
    nearest step by `sums`, so it is the same however the places around the index are grouped.
    Nothing is put in another order but the rows that move.
    """
    # With no amounts, as at the start, nothing moves: each sum is zero.
    if not any(amounts.entries):
        return
    before, _, after = sizes
    step = len(entries) // before

    # Long runs: for each place before the index, its rows lie one after another.
    if before <= after:
        for p in range(0, len(entries), step):
            rows = entries[p + source.start * after : p + source.stop * after]
            moved = _sums("ts, sy -> ty", amounts, _Table((len(source), after), rows))
            low, high = p + target.start * after, p + target.stop * after
            entries[low:high] = map(work, entries[low:high], moved.entries, strict=True)
        return

    # Short runs: each place of the index and each place after it, across all places before it.
    rows = []
    for s in source:
        for y in range(after):
            rows += entries[s * after + y :: step]
    moved = _sums("ts, syp -> typ", amounts, _Table((len(source), after, before), rows)).entries
    for k, t in enumerate(target):
        for y in range(after):
            start = (k * after + y) * before
            spots = slice(t * after + y, None, step)
            entries[spots] = map(work, entries[spots], moved[start : start + before], strict=True)


def _triples(places):
    """Every three places i <= j <= k, each set of three once, with places
    counted from 0."""
    return [(i, j, k) for i in places for j in places[i:] for k in places[j:] if i <= j <= k]


def _best(tried, changes):
    """The mixture of tries whose changes cancel as well as possible."""
    # How much each change goes along each other one.
    size = range(len(tried))
    products = [[sum(map(int.__mul__, x, y, strict=True)) for y in changes] for x in changes]

    # A little more for using each, which also helps where two are alike.
    rows = [
        [
            exact(products[i][j] + (products[i][i] >> 30) + 1 if i == j else products[i][j])
            for j in size
        ]
        + [exact(1)]
        for i in size
    ]

    # Solve those products times the shares = 1, exactly, by eliminating row by
    # row.
    for i in size:
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for k in size:
            if k != i:
                rows[k] = [x - rows[k][i] * y for x, y in zip(rows[k], rows[i], strict=True)]

    # Scale the shares to add up to 1. Then their changes, mixed, are the
    # smallest they can be.
    whole = sum(row[-1] for row in rows)
    shares = _Table((len(tried),), [round(row[-1] / whole * _ONE) for row in rows])
    table = _Table((len(tried), len(tried[0])), [x for one in tried for x in one])
    return _sums("k, kx -> x", shares, table).entries


def estimate(clusters):
    """The energy with what three electrons gain at once. Not a bound."""
    return clusters.energy + clusters.triples()


def largest(clusters):
    """The largest amount with which two electrons leave their orbitals."""
    return exact(max(map(abs, clusters.doubles.entries))) / _ONE


def _fair_start(clusters, plain, lowest):
    """No two electrons leave their orbitals with an amount over 1/4, as in bonds at rest."""
    return largest(clusters) <= exact("0.25")


@law(
    when=_fair_start,
    source=(
        "Čížek, J. Chem. Phys. 45:4256 (1966), doi:10.1063/1.1727484; Bartlett and "
        "Musiał, Rev. Mod. Phys. 79:291 (2007), doi:10.1103/RevModPhys.79.291"
    ),
    source=(
        "Čížek, J. Chem. Phys. 45:4256 (1966), doi:10.1063/1.1727484; Bartlett and "
        "Musiał, Rev. Mod. Phys. 79:291 (2007), doi:10.1103/RevModPhys.79.291"
    ),
)
def dodging_is_found(clusters, plain, lowest):
    """Approximate: of the energy that electrons gain by dodging, all but 5% is found.

    `plain` is the energy with one orbital for each pair, and `lowest` the one with every
    arrangement, both from the same orbitals.
    """
    return abs(estimate(clusters) - lowest) < (plain - lowest) / 20


# Nitrogen and water at their measured shapes, in Bohr radii, as in
# `molecular_orbitals` (NIST CCCBDB): N2 is 1.0977 angstroms long, and water has
# bonds of 0.9578 angstroms at 104.478 degrees. Water is solved here once, for
# the theorems below.
_length = exact("2.074353")
_nitrogen = _orbitals.in_pairs(N, N, _length)
_water = _orbitals.water("104.478", exact("1.80998"))
_water_clusters = Clusters(_water)


def _moved(state, i, a):
    """The state with one electron taken from i and put in a, for arrangements as whole numbers."""
    found = {}
    for arrangement, weight in state.items():
        # Only if place i is taken and place a is free.
        if arrangement >> i & 1 and not arrangement >> a & 1:
            # Electrons change sign when two swap, so count those the moving one
            # passes over.
            low, high = min(i, a), max(i, a)
            passed = (arrangement >> low + 1 & (1 << high - low - 1) - 1).bit_count()
            found[arrangement ^ 1 << i ^ 1 << a] = -weight if passed & 1 else weight
    return found


def _written_out(clusters):
    """The state e^T of the first arrangement, as the weight of every arrangement in it."""
    # Places with spin up come first, then those with spin down. At the start,
    # the lowest `o` of each are taken.
    o, v = clusters.full, clusters.empty
    n, first = o + v, (1 << o) - 1 | (1 << o) - 1 << o + v

    # Every double move, for each spin of each of its two electrons: where its
    # amount is in `doubles`, then from where and to where each electron goes.
    moves = [
        (v * o * (a * o + i) + b * o + j, i + s, o + a + s, j + r, o + b + r)
        for a in range(v)
        for i in range(o)
        for b in range(v)
        for j in range(o)
        for s in (0, n)
        for r in (0, n)
    ]

    # e^T is 1 + T + T^2 / 2 + ...: each term is T applied to the last, divided
    # by its power. Stop when the terms round to nothing.
    state, term, power = {first: _ONE}, {first: _ONE}, 0
    while term:
        power, sums = power + 1, {}

        # Single moves, for either spin. They are doubled here, as all is halved
        # below.
        for k, amount in enumerate(clusters.singles.entries):
            for s in (0, n):
                for new, x in _moved(term, k % o + s, o + k // o + s).items():
                    sums[new] = sums.get(new, 0) + 2 * x * amount

        # Double moves. Each comes up twice, once in each order, hence the half
        # below.
        for k, i, a, j, b in moves:
            for new, x in _moved(_moved(term, j, b), i, a).items():
                sums[new] = sums.get(new, 0) + x * clusters.doubles.entries[k]
        term = {new: x // (2 * power * _ONE) for new, x in sums.items()}
        term = {new: x for new, x in term.items() if x}
        for new, x in term.items():
            state[new] = state.get(new, 0) + x
    return first, state


@theorem
def the_equations_are_those_of_the_state():
    """For water, e^T is written out, and H applied to it with the rules for arrangements.

    Seen from each arrangement with up to two electrons moved, the result is the energy times
    e^T. That must hold for all 93, and 62 of them have no weight in the state, since water is
    symmetric. This uses none of the equations that were solved.
    """
    first, state = _written_out(_water_clusters)
    rules = _correlation.Mixture(
        _correlation.Orbitals(_water, 1), (_water_clusters.full,) * 2, exact(1)
    )

    # The energy of the moving electrons only, as `rules` leaves out the inner
    # pair and nuclei.
    energy = (_water_clusters.energy - _water_clusters.core).value
    places, full = _water_clusters.full + _water_clusters.empty, _water_clusters.full
    each = [sum(1 << k for k in some) for some in _combinations(range(places), full)]

    # The first arrangement, and those with one or two electrons moved.
    near = [up | down << places for up in each for down in each]
    near = [one for one in near if (one ^ first).bit_count() <= 4]

    # Apply H to the state, seen from each of those, and compare with the energy
    # times the state. `between` counts in steps of 2^-64.
    worst = exact(0)
    for one in near:
        pulled = sum(rules.between(one, two) * x for two, x in state.items())
        off = exact(pulled) / 2**64 - energy * state.get(one, 0)
        worst = max(worst, abs(off) / _ONE)
    return len(near) == 93 and worst < exact("1e-6")


@theorem
def two_electrons_are_solved_exactly():
    """In H2 no more than two can dodge, so nothing is missing.

    The result is that of `covalent_bonds`, and triples add nothing but the last digits rounded.
    """
    # Two protons 1.4 Bohr radii apart, near the measured bond (0.7414e-10 m in
    # `covalent_bonds`), with the orbitals of `covalent_bonds` and one electron
    # of each spin.
    distance = exact("1.4")
    table = _bonds.integrals(distance)
    model = thing("H2", integrals=table, fields=[table.energies] * 2, filled=(1, 1))
    found = Clusters(model, inner=0, close=exact("1e-10"))
    return abs(found.energy - _bonds.two_electrons(distance)) < exact("1e-8") and (
        abs(found.triples()) < exact("1e-12")
    )


@theorem
def nearly_everything_is_found():
    """In water and nitrogen, compared with every arrangement. Three at once matter in nitrogen."""
    # Nearly every arrangement, mixed by `electron_correlation`, leaving out
    # those that pull on the state by less than 1e-6 hartrees.
    every = [_correlation.correlated(x, exact("1e-6")).energy for x in (_water, _nitrogen)]
    nitrogen = Clusters(_nitrogen)

    # In nitrogen, the three at once take off over 40% of what is left to find.
    return (
        dodging_is_found(_water_clusters, _water.energy, every[0])
        and dodging_is_found(nitrogen, _nitrogen.energy, every[1])
        and abs(estimate(nitrogen) - every[1]) < exact("0.6") * abs(nitrogen.energy - every[1])
    )


@theorem
def far_molecules_do_not_notice_each_other():
    """Two molecules of water, 200 Bohr radii apart, have twice the energy of one."""
    # A second copy of water, moved 200 Bohr radii along y.
    here = _water.atoms
    both = _orbitals.Molecule(here + [(atom, (x, y + 200, z)) for atom, (x, y, z) in here])
    return abs(estimate(Clusters(both)) - 2 * estimate(_water_clusters)) < exact("1e-6")


@theorem
def it_is_no_bound_for_torn_molecules():
    """Nitrogen at 3.5 Bohr radii: the energy is below that of every arrangement together.

    Its bonds are half broken, so no one arrangement is a fair start, and the law says so.
    `electron_correlation` pulls it apart correctly.
    """
    torn = _orbitals.in_pairs(N, N, exact("3.5"))
    clusters, every = Clusters(torn), _correlation.correlated(torn, exact("1e-5"))

    # Over 0.03 hartrees below the mixture of arrangements, and the law refuses
    # the case.
    return clusters.energy < every.energy - exact("0.03") and (
        not dodging_is_found.applies(clusters, torn.energy, every.energy)
    )


@theorem
def both_ways_to_count_agree():
    """With richer orbitals, the two estimates differ by less than 0.003 hartrees.

    They leave out different things. The bonds of nitrogen and water come out within 15%, and
    three electrons at once give over 25 kJ/mol of the one in nitrogen.
    """
    # The same two molecules with richer orbitals, solved here and by mixing
    # arrangements.
    rich = (_correlation.rich_nitrogen, _correlation.rich_water)
    nitrogen, water_ = (Clusters(x, close=exact("1e-5")) for x in rich)
    found = [estimate(x) for x in (nitrogen, water_)]
    mixed = [
        _correlation.estimate(x) for x in (_correlation.mixed_nitrogen, _correlation.mixed_water)
    ]

    # A bond's energy is what the atoms apart have more than the molecule, in kJ
    # per mole.
    parts = [
        2 * _correlation.nitrogen_atom,
        _correlation.oxygen_atom + 2 * _correlation.hydrogen_atom,
    ]
    bonds = [(x - y) * _correlation.kilojoules for x, y in zip(parts, found, strict=True)]

    # The triple bond of N2, and the two O-H bonds of water, against
    # `molecules`.
    return (
        all(abs(x - y) < exact("0.003") for x, y in zip(found, mixed, strict=True))
        and _correlation.gives_the_bond(
            bonds[0], _molecules.bond_energy(N, N, 3), _correlation.rich_nitrogen
        )
        and _correlation.gives_the_bond(
            bonds[1], 2 * _molecules.bond_energy(O, H), _correlation.rich_water
        )
        and (nitrogen.energy - found[0]) * _correlation.kilojoules > quantity("25 kJ/mol")
    )


@theorem
def what_makes_no_sense_is_refused():
    """Unpaired electrons, no empty orbitals, and equations that are given too few rounds."""
    # A nitrogen atom with three unpaired electrons, helium with no empty
    # orbital to move to, and water given only 2 rounds.
    cases = [
        lambda: Clusters(_orbitals.Molecule([(N, (0, 0, 0))], unpaired=3)),
        lambda: Clusters(_orbitals.Molecule([(He, (0, 0, 0))])),
        lambda: Clusters(_water, rounds=2),
    ]
    for case in cases:
        try:
            case()
        except ChemError:
            continue
        return False
    return True


@theorem
def far_molecules_are_found_without_their_pushes():
    """The same two molecules of water, with the pushes that Schwarz puts under 10^-8 left out.

    Most blocks of pushes are never worked out, as the molecules are 200 Bohr radii apart. The
    energy is the same to within the bounds of both, and the bound is below 10^-7 hartrees.
    """
    here = _water.atoms
    atoms = here + [(atom, (x, y + 200, z)) for atom, (x, y, z) in here]
    whole = Clusters(_orbitals.Molecule(atoms))
    screened = Clusters(_orbitals.Molecule(atoms, screen=exact("1e-8")))
    return abs(
        whole.energy.value - screened.energy.value
    ) <= whole.energy.error + screened.energy.error and screened.energy.error < exact("1e-7")
