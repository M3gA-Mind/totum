"""Finding the lowest state: guess freely, and then compute what the guess is worth.

The average energy of any state is at least the lowest energy (Ritz). So the search for a good
state needs no care at all. Here it uses plain whole numbers, which stand for binary fractions
and are rounded at every step, and its result is only ever a guess. The energy of the guess is
then worked out again from the start, exactly or with bounds that are certain.

States are lists of numbers: how much of each member of a set of functions they hold. `h` is
the table of the energy between each two functions, and `s` the table of their overlaps.
"""

from itertools import compress as _compress
from math import isqrt as _isqrt

from totum import *

_matrices = use("matrices")
_fraction = type(exact(1))

BITS = 128
ONE = 1 << BITS


def whole(x):
    """The nearest whole number of steps of 2^-128. This is for guesses only."""
    return round((x.value if isinstance(x, Quantity) else x) * ONE)


def _times(a, b):
    return a * b >> BITS


def _factor(s):
    """The triangle whose square is `s` (Cholesky), and its inverse."""
    n = len(s)
    low = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            left = (s[i][j] << BITS) - sum(low[i][k] * low[j][k] for k in range(j))
            if i == j:
                if left <= 0:
                    raise ChemError("two of these functions are too much alike")
                low[i][i] = _isqrt(left)
            else:
                low[i][j] = left // low[j][j]
    back = [[0] * n for _ in range(n)]
    for j in range(n):
        back[j][j] = ONE * ONE // low[j][j]
        for i in range(j + 1, n):
            back[i][j] = -sum(low[i][k] * back[k][j] for k in range(j, i)) // low[i][i]
    return back


def _product(a, b):
    columns = list(zip(*b, strict=True))
    return [[sum(map(int.__mul__, row, c, strict=True)) >> BITS for c in columns] for row in a]


def _turned(a, rounds=12):
    """Turn a symmetric table until nothing is left off its diagonal (Jacobi)."""
    n = len(a)
    a = [list(row) for row in a]
    turns = [[ONE if i == j else 0 for j in range(n)] for i in range(n)]
    for _ in range(rounds):
        if sum(abs(a[i][j]) for i in range(n) for j in range(i)) < ONE >> 100:
            break
        for p in range(n):
            for q in range(p + 1, n):
                if not a[p][q]:
                    continue
                tilt = (a[q][q] - a[p][p]) * ONE // (2 * a[p][q])
                size = abs(tilt) + _isqrt(tilt * tilt + ONE * ONE)
                tangent = (ONE if tilt >= 0 else -ONE) * ONE // size
                cosine = ONE * ONE // _isqrt(tangent * tangent + ONE * ONE)
                sine = tangent * cosine >> BITS
                for row in a:
                    x, y = row[p], row[q]
                    row[p], row[q] = cosine * x - sine * y >> BITS, sine * x + cosine * y >> BITS
                up, down = a[p], a[q]
                a[p] = [cosine * x - sine * y >> BITS for x, y in zip(up, down, strict=True)]
                a[q] = [sine * x + cosine * y >> BITS for x, y in zip(up, down, strict=True)]
                for row in turns:
                    x, y = row[p], row[q]
                    row[p], row[q] = cosine * x - sine * y >> BITS, sine * x + cosine * y >> BITS
    return [a[i][i] for i in range(n)], turns


def states(h, s):
    """Every state that keeps its energy, lowest first, as (energy, list). Only a guess.

    The tables and the results are whole numbers of steps of 2^-128.
    """
    found = []
    for some in _groups(h, s):
        back = _factor([[s[i][j] for j in some] for i in some])
        across = [list(row) for row in zip(*back, strict=True)]
        near = [[h[i][j] for j in some] for i in some]
        levels, turns = _turned(_product(_product(back, near), across))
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
    n = len(h)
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


def as_fraction(steps, digits=40):
    """A guess as a short fraction, which is exact from here on."""
    return exact(steps >> BITS - digits) / 2**digits


def mean(h, s, state):
    """The average energy of a state: exact for exact tables, and with bounds otherwise."""
    size = range(len(state))

    def summed(table):
        rows = (sum(table[i][j] * state[j] for j in size) * state[i] for i in size)
        return sum(rows)

    return summed(h) / summed(s)


def _alike(x, y):
    """Whether two numbers could be equal, given their errors."""
    gap = x - y
    return abs(gap.value) <= gap.error if isinstance(gap, Quantity) else not gap


def lowest_energy(h, s):
    """The energy of the best mixture of these functions, computed anew for the state found."""
    for table in (h, s):
        if not all(_alike(table[i][j], table[j][i]) for i in range(len(h)) for j in range(i)):
            raise ChemError("these tables must be symmetric: each pair has one energy and overlap")
    steps = [[[whole(x) for x in row] for row in table] for table in (h, s)]
    return mean(h, s, [as_fraction(x) for x in states(*steps)[0][1]])


# Adding up many thousands of products with `Quantity` would be slow. These do the same with
# pairs of whole numbers: a value and a bound on its error, both in steps of 2^-128.


def span(x):
    """Write a number as such a pair. Rounding either of the two costs at most one step."""
    if not isinstance(x, Quantity):
        return whole(x), 1
    return whole(x), -(-x.error * ONE // 1) + 1


def added_up(first, second):
    """The sum of the products of two lists of pairs.

    If x is within e of v, and y within f of w, then x y is within |v| f + |w| e + e f of v w.
    Nothing is rounded until the end, where each of the two divisions drops under one step.
    """
    v, e = zip(*first, strict=True)
    w, f = zip(*second, strict=True)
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
            spread = [sum(map(int.__mul__, row, state, strict=True)) >> BITS for row in s]
            for other in kept:
                shared = sum(map(int.__mul__, other, spread, strict=True)) >> BITS
                state = [x - _times(shared, y) for x, y in zip(state, other, strict=True)]
            spread = [sum(map(int.__mul__, row, state, strict=True)) >> BITS for row in s]
            size = _isqrt(max(sum(map(int.__mul__, state, spread, strict=True)), 1))
            state = [x * ONE // size for x in state]
        kept.append(state)
    worst = 0
    table = [[(x, off) for x in row] for row in s]
    for i, state in enumerate(kept):
        exactly = [(x, 0) for x in state]
        spread = [added_up(row, exactly) for row in table]
        for j, other in enumerate(kept[: i + 1]):
            value, error = added_up(spread, [(x, 0) for x in other])
            worst = max(worst, abs(value - (ONE if i == j else 0)) + error)
    worst *= len(kept)
    if 2 * worst > ONE:
        raise ChemError("these states are too much alike to tell apart")
    errors = [(worst * sum(map(abs, across)) >> BITS) + 1 for across in zip(*kept, strict=True)]
    return [list(zip(state, errors, strict=True)) for state in kept]


@law
def no_state_is_below_the_lowest(h, s, state, lowest):
    """Whatever the state, its average energy is at least the lowest energy (Ritz)."""
    found = mean(h, s, state)
    return agrees(found, lowest) or found > lowest


_table = [
    [exact(x) for x in row]
    for row in ((2, -1, 0, 0), (-1, 2, -1, 0), (0, -1, 2, -1), (0, 0, -1, 2))
]
_apart = [[exact(int(i == j)) for j in range(4)] for i in range(4)]


@theorem
def the_search_finds_the_lowest_level():
    """Four linked sites have levels 2 - 2 cos(k pi / 5), and the guess is good to 20 digits."""
    true = 2 - 2 * cos(pi / 5)
    return abs(lowest_energy(_table, _apart) - true) < exact("1e-20") and (
        lowest_energy(_table, _apart) > true - exact("1e-40")
    )


@theorem
def every_level_is_found():
    """The program `matrices` counts levels with certainty, and it agrees."""
    steps = [[[whole(x) for x in row] for row in t] for t in (_table, _apart)]
    matrix = _matrices.Matrix(_table)
    return all(
        _matrices.levels_below(matrix, as_fraction(level) - exact("1e-9")) == k
        and _matrices.levels_below(matrix, as_fraction(level) + exact("1e-9")) == k + 1
        for k, (level, _) in enumerate(states(*steps))
    )


@theorem
def a_bad_guess_is_only_too_high():
    true = 2 - 2 * cos(pi / 5)
    guesses = ([1, 1, 1, 1], [1, 2, 2, 1], [1, 0, 0, 0], [1, -1, 1, -1])
    return all(
        no_state_is_below_the_lowest(_table, _apart, [exact(x) for x in g], true) for g in guesses
    )


@theorem
def both_searches_agree():
    """Also when the functions overlap."""
    s = [[exact(1) if i == j else exact("1/5") ** abs(i - j) for j in range(4)] for i in range(4)]
    steps = [[[whole(x) for x in row] for row in t] for t in (_table, s)]
    level = states(*steps)[0][0]
    other = [as_fraction(x) for x in lowest_state(*steps, level - ONE // 1000)]
    return abs(mean(_table, s, other) - lowest_energy(_table, s)) < exact("1e-15")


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
    s = [[whole(exact("0.6") ** abs(i - j)) for j in range(5)] for i in range(5)]
    guesses = [[ONE * (i + 1) ** k // 7**k for i in range(5)] for k in range(3)]
    found = independent(guesses, s)
    table = [[(x, 1) for x in row] for row in s]
    spread = [[added_up(row, state) for row in table] for state in found]
    return all(
        agrees(number(added_up(one, other)), int(i == j), within=exact("1e-30"))
        for i, one in enumerate(found)
        for j, other in enumerate(spread)
    )


@theorem
def states_that_are_alike_are_refused():
    same = [[ONE, 0], [ONE, 0]]
    try:
        independent(same, [[ONE, 0], [0, ONE]])
    except ChemError:
        return True
    return False
