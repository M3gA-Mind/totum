"""Finding the lowest state: guess freely, and then compute what the guess is worth.

The average energy of any state is at least the lowest energy (Ritz). So the search for a good
state needs no care at all. Here it uses plain whole numbers, which stand for binary fractions
and are rounded at every step, and its result is only ever a guess. The energy of the guess is
then worked out again from the start, exactly or with bounds that are certain.

The search keeps 128 binary digits, and all of them go into that energy. This matters when the
functions are much alike. For a particle in a box, 18 powers of x give the energy to 36 digits.
With 24 or more the search itself runs short of digits, so the energy gets worse again, though
never too low, and 27 are refused as too much alike.

States are lists of numbers: how much of each member of a set of functions they hold. `h` is
the table of the energy between each two functions, and `s` the table of their overlaps.
"""

from itertools import compress as _compress
from math import isqrt as _isqrt

from totum.numbers.exactness import integer_sumprod as _sumprod

# Exact matrices, which count the levels below a value with certainty.
_counting = use("counting")
_matrices = use("matrices")

# The type of an exact fraction.
_fraction = type(exact(1))

# Guesses are whole numbers of steps of
# 2^-128, and ONE is the number 1 in steps.
BITS = 128
ONE = 1 << BITS


def whole(x):
    """The nearest whole number of steps of 2^-128. This is for guesses only."""
    return round((x.value if isinstance(x, Quantity) else x) * ONE)


def _times(a, b):
    """The product of two numbers in steps, rounded down to steps."""
    return a * b >> BITS


def _factor(s):
    """The triangle whose square is `s` (Cholesky), and its inverse."""
    n = len(s)

    # Build the lower triangle L, row by row,
    # so that L times its transpose is s.
    low = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            left = (s[i][j] << BITS) - _sumprod(low[i][:j], low[j][:j])
            if i == j:
                if left <= 0:
                    raise ChemError("two of these functions are too much alike")
                low[i][i] = _isqrt(left)
            else:
                low[i][j] = left // low[j][j]

    # Then invert L, a column at a time, which is easy for a triangle.
    back = [[0] * n for _ in range(n)]
    for j in range(n):
        # The column so far, from row j down, which each next entry needs.
        column = [ONE * ONE // low[j][j]]
        back[j][j] = column[0]
        for i in range(j + 1, n):
            back[i][j] = -_sumprod(low[i][j:i], column) // low[i][i]
            column.append(back[i][j])
    return back


def _product(a, b):
    """The product of two tables in steps, rounded to steps."""
    columns = list(zip(*b, strict=True))
    return [[_sumprod(row, c) >> BITS for c in columns] for row in a]


def _turned(a, rounds=12):
    """Turn a symmetric table until nothing is left off its diagonal (Jacobi)."""
    n = len(a)
    a = [list(row) for row in a]
    turns = [[ONE if i == j else 0 for j in range(n)] for i in range(n)]
    for _ in range(rounds):
        # Stop once what is off the diagonal adds up to almost nothing.
        if sum(abs(a[i][j]) for i in range(n) for j in range(i)) < ONE >> 100:
            break
        for p in range(n):
            for q in range(p + 1, n):
                if not a[p][q]:
                    continue

                # The turn that clears a[p][q]: its tangent
                # is the small root of t^2 + 2 tilt t = 1.
                tilt = (a[q][q] - a[p][p]) * ONE // (2 * a[p][q])
                size = abs(tilt) + _isqrt(tilt * tilt + ONE * ONE)
                tangent = (ONE if tilt >= 0 else -ONE) * ONE // size
                cosine = ONE * ONE // _isqrt(tangent * tangent + ONE * ONE)
                sine = tangent * cosine >> BITS

                # Late in the search many turns are so small that the cosine is
                # exactly 1 in steps. Then cosine * x is x moved up by BITS, so
                # each new entry is the old one plus a rounded part of the
                # other: the same numbers as below, with half the products.
                if cosine == ONE:
                    back = -sine
                    for row in a:
                        x, y = row[p], row[q]
                        row[p], row[q] = x + (back * y >> BITS), y + (sine * x >> BITS)
                    up, down = a[p], a[q]
                    a[p] = [x + (back * y >> BITS) for x, y in zip(up, down, strict=True)]
                    a[q] = [y + (sine * x >> BITS) for x, y in zip(up, down, strict=True)]
                    for row in turns:
                        x, y = row[p], row[q]
                        row[p], row[q] = x + (back * y >> BITS), y + (sine * x >> BITS)
                    continue

                # Turn columns p and q, then rows p and q, by that angle.
                for row in a:
                    x, y = row[p], row[q]
                    row[p], row[q] = cosine * x - sine * y >> BITS, sine * x + cosine * y >> BITS
                up, down = a[p], a[q]
                a[p] = [cosine * x - sine * y >> BITS for x, y in zip(up, down, strict=True)]
                a[q] = [sine * x + cosine * y >> BITS for x, y in zip(up, down, strict=True)]

                # Keep the product of every turn: its columns are the states.
                for row in turns:
                    x, y = row[p], row[q]
                    row[p], row[q] = cosine * x - sine * y >> BITS, sine * x + cosine * y >> BITS
    return [a[i][i] for i in range(n)], turns


# Jacobi alone goes over every pair of functions up to ten times, and each turn changes two whole
# rows and columns. For more than a few functions it is quicker to bring the table down to three
# diagonals first, and to clear those: for 50 functions, about 0.1 s against 0.4 s. That search
# works with this many more bits than the guesses, so that small numbers in its middle still keep
# enough digits to say which way to turn.
_GUARD = 64


def _narrowed(a, bits):
    """The table with nothing left but its diagonal and the entries beside it (Householder).

    Each step mirrors what is below the diagonal in one column onto the entry just below it, and
    the same on the other side. It returns that diagonal, the entries just below it, and the
    columns of the product of every mirror. The numbers are whole numbers of steps of 2^-bits.
    """
    n, one = len(a), 1 << bits

    # The table as its lower half gives it, so
    # that it is exactly the same on both sides.
    t = [[a[i][j] if j <= i else a[j][i] for j in range(n)] for i in range(n)]
    mirrors = [[one if i == j else 0 for j in range(n)] for i in range(n)]
    diagonal, beside = [0] * n, [0] * n
    for k in range(n - 2):
        column = [row[k] for row in t[k + 1 :]]
        diagonal[k], beside[k] = t[k][k], column[0]
        if not any(column[1:]):
            continue

        # The mirror that sends the column to its length, on its first entry, with the sign that
        # keeps digits. It is the plane at right angles to `way`, a list of size 1. The length is
        # found with `bits` more digits, so that a column of small numbers loses none.
        length = _isqrt(_sumprod(column, column) << 2 * bits)
        length = -length if column[0] >= 0 else length
        beside[k] = length >> bits
        way = [x << bits for x in column]
        way[0] -= length
        size = _isqrt(_sumprod(way, way))
        way = [x * one // size for x in way]

        # Mirror the rest of the table on both sides. With p = T u and
        # w = 2 (p - (u . p) u), T becomes T - u w^T - w u^T.
        rest = [row[k + 1 :] for row in t[k + 1 :]]
        pushed = [_sumprod(row, way) >> bits for row in rest]
        along = _sumprod(way, pushed) >> bits
        other = [2 * (p - (along * u >> bits)) for p, u in zip(pushed, way, strict=True)]
        for row, old, u, w in zip(t[k + 1 :], rest, way, other, strict=True):
            row[k + 1 :] = [
                x - (u * y + w * z >> bits) for x, z, y in zip(old, way, other, strict=True)
            ]

        # Keep the product of the mirrors, whose columns turn states back.
        for row in mirrors:
            part = 2 * (_sumprod(row[k + 1 :], way) >> bits)
            row[k + 1 :] = [x - (part * u >> bits) for x, u in zip(row[k + 1 :], way, strict=True)]

    # The last two columns have nothing to mirror.
    for k in range(max(n - 2, 0), n):
        diagonal[k] = t[k][k]
        beside[k] = t[k + 1][k] if k + 1 < n else 0
    return diagonal, beside, [list(column) for column in zip(*mirrors, strict=True)]


def _settled(diagonal, beside, columns, bits, tries=30):
    """Turn neighbouring states until nothing is left beside the diagonal (QL, with shifts).

    `diagonal` and `beside` are as `_narrowed` gives them, and are used up. Each turn of two
    neighbours is also made to `columns`, which are returned. An entry beside the diagonal is
    dropped once it is under 2^-116 times the sizes of the two levels it joins, added to 1. Each
    try is shifted by a level of the two by two corner at the top (Wilkinson), so that the top
    level settles in two or three tries. If one does not settle in `tries`, `_solved` finds out.
    """
    d, e, one = diagonal, beside, 1 << bits
    for low in range(len(d)):
        for _ in range(tries):
            # The first entry beside the diagonal, from `low` on, small enough to
            # drop. The levels from `low` to `high` are then a table by themselves.
            high = low
            while high + 1 < len(d) and abs(e[high]) > abs(d[high]) + abs(d[high + 1]) + one >> 116:
                high += 1
            if high == low:
                break

            # The shift: of the two levels of the corner, the one nearer d[low].
            g = (d[low + 1] - d[low]) * one // (2 * e[low])
            r = _isqrt(g * g + one * one)
            g = d[high] - d[low] + e[low] * one // (g + (r if g >= 0 else -r))

            # Turn each pair, from the bottom up, chasing what the shift puts out of place.
            # Sine and cosine are found with `bits` more digits, so that each turn keeps
            # lengths even when the numbers it is made from are small.
            sine, cosine, moved = one, one, 0
            for i in reversed(range(low, high)):
                f, b = sine * e[i] >> bits, cosine * e[i] >> bits
                r = _isqrt(f * f + g * g << 2 * bits)
                e[i + 1] = r >> bits
                if not r:
                    # Two tables apart after all: start again from `low`.
                    d[i + 1] -= moved
                    e[high] = 0
                    break
                sine, cosine = f * one * one // r, g * one * one // r
                g = d[i + 1] - moved
                r = ((d[i] - g) * sine >> bits) + (2 * cosine * b >> bits)
                moved = sine * r >> bits
                d[i + 1] = g + moved
                g = (cosine * r >> bits) - b
                x, y = columns[i], columns[i + 1]
                columns[i + 1] = [sine * u + cosine * w >> bits for u, w in zip(x, y, strict=True)]
                columns[i] = [cosine * u - sine * w >> bits for u, w in zip(x, y, strict=True)]
            else:
                d[low] -= moved
                e[low] = g
                e[high] = 0
    return columns


def _solved(a):
    """The levels of a symmetric table, and a table whose columns are their states.

    They pass the test that ends `_turned`: turned into the basis of those states, the table has
    under 2^-100 off its diagonal, all added up. That is checked here, by `_turned` itself.
    """
    # A few functions are as quick to turn one pair at a time.
    if len(a) <= 3:
        return _turned(a)

    # Three diagonals, cleared, with more digits than the guesses keep.
    bits = BITS + _GUARD
    wide = [[x << _GUARD for x in row] for row in a]
    columns = _settled(*_narrowed(wide, bits), bits)
    columns = [[x >> _GUARD for x in column] for column in columns]

    # Then the table in the basis found. `_turned` stops at once if it passes the test,
    # and only otherwise turns it further. The levels are the diagonal of that table.
    rows = [list(row) for row in zip(*columns, strict=True)]
    levels, turns = _turned(_product(_product(columns, a), rows))
    return levels, _product(rows, turns)


def states(h, s):
    """Every state that keeps its energy, lowest first, as (energy, list). Only a guess.

    The tables and the results are whole numbers of steps of 2^-128.
    """
    found = []
    for some in _groups(h, s):
        # With s = L L^T, h x = E s x becomes an
        # ordinary problem for the table L^-1 h L^-T.
        back = _factor([[s[i][j] for j in some] for i in some])
        across = [list(row) for row in zip(*back, strict=True)]
        near = [[h[i][j] for j in some] for i in some]
        levels, turns = _solved(_product(_product(back, near), across))

        # Turn each state back into amounts of the
        # functions, and put it in place in the whole list.
        for level, short in zip(levels, zip(*_product(across, turns), strict=True), strict=True):
            state = [0] * len(h)
            for i, x in zip(some, short, strict=True):
                state[i] = x
            found.append((level, state))
    return sorted(found)


def _groups(h, s):
    """Groups of functions without any energy or overlap between one group and another.

    A state never needs functions of two groups, so each group can be solved on its own.
    """
    left, groups = set(range(len(h))), []
    while left:
        # Grow the group from one function, through each
        # energy or overlap that links it to another.
        some = new = {min(left)}
        while new:
            new = {j for i in new for j in left if h[i][j] or s[i][j] or h[j][i] or s[j][i]} - some
            some = some | new
        left -= some
        groups.append(sorted(some))
    return groups


def lowest_state(h, s, near, rounds=4):
    """The state whose energy is closest to `near`, for large tables. Only a guess.

    Solving (h - near s) x = s y again and again brings it out.
    """
    _counting.no_truth_values(rounds=rounds)
    n = len(h)

    # The lower triangle of h - near s, to be factored once.
    low = [[h[i][j] - _times(near, s[i][j]) for j in range(i + 1)] for i in range(n)]
    for i in range(n):  # low = L D L^T, with D on the diagonal.
        row = low[i]
        for j in range(i):
            above = low[j]
            row[j] -= sum(map(int.__mul__, row[:j], above[:j], strict=True)) >> BITS
        for j in range(i):
            shared = row[j]
            row[j] = shared * ONE // low[j][j]
            row[i] -= _times(shared, row[j])

    # Inverse iteration: each round solves (h - near s) x = s y, which grows
    # the state nearest `near` fastest. The solve goes through L, then D,
    # then L^T, and the result is scaled so that its largest entry is 1.
    state = [ONE] * n
    for _ in range(rounds):
        right = [sum(map(int.__mul__, row, state, strict=True)) >> BITS for row in s]
        for i in range(n):
            right[i] -= sum(map(int.__mul__, low[i][:i], right[:i], strict=True)) >> BITS
        right = [x * ONE // low[i][i] for i, x in enumerate(right)]
        for i in reversed(range(n)):
            for j in range(i):
                right[j] -= _times(low[i][j], right[i])
        size = max(map(abs, right))
        state = [x * ONE // size for x in right]
    return state


def as_fraction(steps, digits=BITS):
    """A guess as a fraction, which is exact from here on. It keeps every binary digit.

    Ask for fewer only where nothing cancels. The amounts of functions that are much alike can be
    tiny or almost cancel, and then the last digits decide the energy.
    """
    _counting.no_truth_values(digits=digits)
    return exact(steps >> BITS - digits) / 2**digits


def mean(h, s, state):
    """The average energy of a state: exact for exact tables, and with bounds otherwise."""
    size = range(len(state))

    def summed(table):
        """state . table . state: each entry times
        the amounts of the two functions it joins.
        """
        rows = (sum(table[i][j] * state[j] for j in size) * state[i] for i in size)
        return sum(rows)

    # The energy over the overlap of the state
    # with itself, so its size does not matter.
    return summed(h) / summed(s)


def _alike(x, y):
    """Whether two numbers could be equal, given their errors."""
    gap = x - y
    return abs(gap.value) <= gap.error if isinstance(gap, Quantity) else not gap


def lowest_energy(h, s):
    """The energy of the best mixture of these functions, computed anew for the state found."""
    # Each pair of functions has one energy
    # and one overlap, whichever comes first.
    for table in (h, s):
        if not all(_alike(table[i][j], table[j][i]) for i in range(len(h)) for j in range(i)):
            raise ChemError("these tables must be symmetric: each pair has one energy and overlap")

    # Guess with whole numbers, then work out
    # the energy of the guess again, exactly.
    steps = [[[whole(x) for x in row] for row in table] for table in (h, s)]
    return mean(h, s, [as_fraction(x) for x in states(*steps)[0][1]])


# Adding up many thousands of products with `Quantity` would be slow. These do the same with
# pairs of whole numbers: a value and a bound on its error, both in steps of 2^-128.


def span(x):
    """Write a number as such a pair. Rounding either of the two costs at most one step."""
    if not isinstance(x, Quantity):
        return whole(x), 1

    # Round the error up, and add a step for rounding the value.
    return whole(x), -(-x.error * ONE // 1) + 1


def added_up(first, second):
    """The sum of the products of two lists of pairs.

    If x is within e of v, and y within f of w, then x y is within |v| f + |w| e + e f of v w.
    Nothing is rounded until the end, where each of the two divisions drops under one step.
    """
    v, e = zip(*first, strict=True)
    w, f = zip(*second, strict=True)

    # The bound |v| f + |w| e + e f, summed over every pair, in steps squared.
    missing = sum(map(int.__mul__, map(abs, v), f, strict=True)) + sum(
        map(int.__mul__, map(abs, w), e, strict=True)
    )
    missing += sum(map(int.__mul__, e, f, strict=True))
    return sum(map(int.__mul__, v, w, strict=True)) >> BITS, (missing >> BITS) + 2


def number(pair):
    """Read a pair as a number with its bound."""
    value, error = pair
    return Quantity.bounded(exact(value) / ONE, (0,) * 7, exact(error) / ONE)


def products(first, second):
    """Each number of one list times each of the other, as pairs."""
    return [
        (v * w >> BITS, (abs(v) * f + abs(w) * e + e * f >> BITS) + 2)
        for v, e in first
        for w, f in second
    ]


def between(table, one, two, off=2):
    """one . table . two, for a table of whole numbers that are each off by `off` at most."""
    # What is multiplied by zero adds nothing.
    some = [bool(x) for x, _ in two]
    amounts = [x for x, _ in two if x]
    value = sum(
        x * sum(map(int.__mul__, _compress(row, some), amounts, strict=True))
        for (x, _), row in zip(one, table, strict=True)
        if x
    )
    return bounded(value, [max(max(row), -min(row)) for row in table], one, two, off)


def bounded(value, largest, one, two, off):
    """Such a sum as a number with its bound, from the size of the largest entry in each row."""
    e, (w, f) = [y for _, y in one], zip(*two, strict=True)
    sizes, others = [abs(x) + y for x, y in one], [abs(x) + y for x, y in two]

    # The table's own error, and then the errors of the two lists.
    error = off * sum(sizes) * sum(others)
    error += sum(map(int.__mul__, largest, sizes, strict=True)) * sum(f)
    error += sum(map(int.__mul__, largest, e, strict=True)) * sum(map(abs, w))
    return number((value >> 2 * BITS, (error >> 2 * BITS) + 2))


def independent(states, s, off=1):
    """States as pairs, close to these, of which none overlaps with another and each has size 1.

    Entries of `s` are off by `off` at most. Taking from each state what it shares with the ones
    before (Gram and Schmidt) gives a guess C. Its overlaps are 1 + d, for a small table d that
    is bounded here. Then C (1 + d)^(-1/2) is perfect. If no eigenvalue of d is beyond 1/2,
    (1 + d)^(-1/2) differs from 1 by at most the largest of them, which is at most the size of
    the table times its largest entry. So each number is off by at most that, times all the
    numbers for the same function added up.
    """
    kept = []
    for state in states:
        for _ in range(2):  # The second time removes what rounding left.
            # Take off what the state shares with each
            # one kept, as overlaps in s measure it.
            spread = [sum(map(int.__mul__, row, state, strict=True)) >> BITS for row in s]
            for other in kept:
                shared = sum(map(int.__mul__, other, spread, strict=True)) >> BITS
                state = [x - _times(shared, y) for x, y in zip(state, other, strict=True)]
            spread = [sum(map(int.__mul__, row, state, strict=True)) >> BITS for row in s]

            # Then scale it to size 1.
            size = _isqrt(max(sum(map(int.__mul__, state, spread, strict=True)), 1))
            state = [x * ONE // size for x in state]
        kept.append(state)

    # Measure, with bounds, how far the overlaps of
    # the results are from 1 and 0: the table d.
    worst = 0
    table = [[(x, off) for x in row] for row in s]
    for i, state in enumerate(kept):
        exactly = [(x, 0) for x in state]
        spread = [added_up(row, exactly) for row in table]
        for j, other in enumerate(kept[: i + 1]):
            value, error = added_up(spread, [(x, 0) for x in other])
            worst = max(worst, abs(value - (ONE if i == j else 0)) + error)

    # The largest eigenvalue of d is at most the
    # size of the table times its largest entry.
    worst *= len(kept)
    if 2 * worst > ONE:
        raise ChemError("these states are too much alike to tell apart")

    # Each number is off by at most that, times
    # the numbers for the same function added up.
    errors = [(worst * sum(map(abs, across)) >> BITS) + 1 for across in zip(*kept, strict=True)]
    return [list(zip(state, errors, strict=True)) for state in kept]


@law(
    always=(
        "For a Hermitian Hamiltonian, positive-definite overlaps, and a nonzero state, the "
        "Rayleigh quotient is at least the least energy."
    ),
    source="Ritz (1909), doi:10.1515/crll.1909.135.1",
)
def no_state_is_below_the_lowest(h, s, state, lowest):
    """Whatever the state, its average energy is at least the lowest energy (Ritz)."""
    found = mean(h, s, state)
    return agrees(found, lowest) or found > lowest


# Four sites in a row, each linked to its neighbours:
# an energy of 2 on each, and -1 between.
_table = [
    [exact(x) for x in row]
    for row in ((2, -1, 0, 0), (-1, 2, -1, 0), (0, -1, 2, -1), (0, 0, -1, 2))
]

# The functions do not overlap: s is the identity.
_apart = [[exact(int(i == j)) for j in range(4)] for i in range(4)]


@theorem
def the_search_finds_the_lowest_level():
    """Four linked sites have levels 2 - 2 cos(k pi / 5), and the guess is good to 20 digits."""
    # The lowest of those levels, with k = 1.
    true = 2 - 2 * cos(pi / 5)
    return abs(lowest_energy(_table, _apart) - true) < exact("1e-20") and (
        lowest_energy(_table, _apart) > true - exact("1e-40")
    )


@theorem
def every_level_is_found():
    """The program `matrices` counts levels with certainty, and it agrees."""
    steps = [[[whole(x) for x in row] for row in t] for t in (_table, _apart)]
    matrix = _matrices.Matrix(_table)

    # Just below each level found there are k
    # levels, and just above it there are k + 1.
    return all(
        _matrices.levels_below(matrix, as_fraction(level) - exact("1e-9")) == k
        and _matrices.levels_below(matrix, as_fraction(level) + exact("1e-9")) == k + 1
        for k, (level, _) in enumerate(states(*steps))
    )


@theorem
def a_bad_guess_is_only_too_high():
    """A poor guess at the lowest state never
    gives an energy below the lowest level.

    That is what makes a search safe: any state it finds can only be too high.
    """
    true = 2 - 2 * cos(pi / 5)
    guesses = ([1, 1, 1, 1], [1, 2, 2, 1], [1, 0, 0, 0], [1, -1, 1, -1])
    return all(
        no_state_is_below_the_lowest(_table, _apart, [exact(x) for x in g], true) for g in guesses
    )


@theorem
def both_searches_agree():
    """Also when the functions overlap."""
    # Overlaps that shrink by a factor of 5 for each step apart.
    s = [[exact(1) if i == j else exact("1/5") ** abs(i - j) for j in range(4)] for i in range(4)]
    steps = [[[whole(x) for x in row] for row in t] for t in (_table, s)]
    level = states(*steps)[0][0]

    # Inverse iteration, aimed just below the
    # lowest level that the full search found.
    other = [as_fraction(x) for x in lowest_state(*steps, level - ONE // 1000)]
    return abs(mean(_table, s, other) - lowest_energy(_table, s)) < exact("1e-15")


def _in_a_box(count):
    """The tables of a particle between two walls, at 0 and 1, for x^k (1 - x) with k from 1."""

    def area(power):
        """The integral of x^power from 0 to 1."""
        return exact(1) / (power + 1)

    # The energy is half the overlap of the slopes, k x^(k - 1) - (k + 1) x^k.
    size = range(1, count + 1)
    h = [
        [
            (
                j * k * area(j + k - 2)
                - (j * (k + 1) + k * (j + 1)) * area(j + k - 1)
                + (j + 1) * (k + 1) * area(j + k)
            )
            / 2
            for k in size
        ]
        for j in size
    ]
    s = [[area(j + k) - 2 * area(j + k + 1) + area(j + k + 2) for k in size] for j in size]
    return h, s


@theorem
def functions_that_are_much_alike_still_help():
    """Eighteen powers of x give the energy of a particle in a box, pi^2 / 2, to 36 digits.

    High powers of x look much the same, so the best state takes large amounts of them that
    almost cancel. Dropping digits of those amounts spoils the energy, so none are dropped.
    """
    few, many = (lowest_energy(*_in_a_box(count)) for count in (14, 18))
    return pi**2 / 2 < many < few and many - pi**2 / 2 < exact("1e-36")


@theorem
def pairs_of_whole_numbers_keep_their_promise():
    """Against the same sum with fractions and roots. The bound is small, and it holds."""
    xs, ys = [exact(1) / k for k in range(1, 30)], [sqrt(k) for k in range(1, 30)]
    direct = sum(x * y for x, y in zip(xs, ys, strict=True))
    quick = number(added_up([span(x) for x in xs], [span(y) for y in ys]))
    return agrees(direct, quick) and abs(quick - direct) < exact("1e-35")


@theorem
def states_can_be_made_independent():
    """Three that overlap come out with size 1 and nothing shared, within tight bounds."""
    # Overlaps that shrink as 0.6 to the distance apart.
    s = [[whole(exact("0.6") ** abs(i - j)) for j in range(5)] for i in range(5)]

    # Three guesses, which grow along the five
    # functions as 1, i + 1, and (i + 1)^2.
    guesses = [[ONE * (i + 1) ** k // 7**k for i in range(5)] for k in range(3)]
    found = independent(guesses, s)

    # Each result overlaps itself by 1 and the others by 0, within 1e-30.
    table = [[(x, 1) for x in row] for row in s]
    spread = [[added_up(row, state) for row in table] for state in found]
    return all(
        agrees(number(added_up(one, other)), int(i == j), within=exact("1e-30"))
        for i, one in enumerate(found)
        for j, other in enumerate(spread)
    )


@theorem
def states_that_are_alike_are_refused():
    """Two equal states cannot be made independent, and are refused."""
    same = [[ONE, 0], [ONE, 0]]
    try:
        independent(same, [[ONE, 0], [0, ONE]])
    except ChemError:
        return True
    return False
