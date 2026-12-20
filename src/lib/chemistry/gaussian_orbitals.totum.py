"""Orbitals spread over several nuclei, and every integral a molecule needs.

Functions like e^(-k r) have no simple integrals when they sit on different nuclei. But a
Gaussian, e^(-k r^2), times a Gaussian elsewhere is one Gaussian in between. So orbitals are
built from Gaussians, alone (s), times x, y, or z (p), or times two or three of these (d, f). All
their integrals reduce to one function of one number, named after Boys:

    F_m(T) = the integral over t from 0 to 1 of t^(2m) e^(-T t^2).

The reduction (McMurchie and Davidson, J. Comput. Phys. 26, 218 (1978)) is algebra. Everything
is computed in whole numbers of steps of 2^-128, and each table comes with one bound on the
error of all its entries. Lengths are in Bohr radii and energies in hartrees.
"""

from copy import copy as _copied
from fractions import Fraction
from functools import lru_cache as _remembered
from itertools import product as _product
from math import isqrt as _isqrt
from operator import itemgetter as _itemgetter

from totum.exactness import integer_sumprod as _sumprod

_counting = use("counting")
_variation = use("variation")


# Tables hold whole numbers of steps of 2^-128.
_BITS, _ONE = _variation.BITS, _variation.ONE

# Exponents are whole numbers of 10^-10, places of 10^-6, and weights of 2^-40.
FINE, GRID, WEIGHT = 10**10, 10**6, 1 << 40

# An exponent times a distance squared is in steps of this, and a step of the tables squared.
_AREA, _SQUARE = FINE * GRID**2, _ONE * _ONE

# --- The function of Boys ---------------------------------------------------------------------

# Its values are within 2^8 steps, or 2^-120. There are three parts.
#
# At T = j / 16, up to 100, the series e^-T (1/(2m+1) + 2T/((2m+1)(2m+3)) + ...) gives m = 31.
# All its terms are positive. Lower m follow from F_(m-1) = (2T F_m + e^-T) / (2m - 1). Going
# down 31 steps can enlarge an error at most 200^31 < 2^237 times, so this part is done in
# steps of 2^-480. Its start is certainly good to 2^-450, and so the rest is to 2^-213.
#
# In between, the slope of F_m is -F_(m+1), so a Taylor series with 20 terms needs nothing new.
# With a distance of at most 1/32, what is left out is below (1/32)^20 / 20! < 2^-160. Rounding
# costs at most 3 steps for each term.
#
# Beyond 100, the integral to infinity is sqrt(pi / T) / 2 and its slopes. The part from 1 on is
# then too much, which is at most e^-T / T < 2^-150.
_BOYS_OFF = 1 << 8

# The highest m asked for, the terms of the Taylor series, the bits of the
# first part, and where the last part begins.
_TOP, _TERMS, _DEEP, _FAR = 12, 20, 480, 100

# Rows of the first part already worked out, by j.
_known = {}


def _row(j):
    """F_m(j / 16) for m from 0 to 31."""
    # e^T as the sum of T^i / i!, until the terms are below one step.
    one = 1 << _DEEP
    grown, term, i = one, one, 0
    while term:
        i += 1
        term = term * j // (16 * i)
        grown += term
    fall = one * one // grown  # e^-T

    # The Taylor series of F_m needs F_m to F_(m+19), so m goes up to 31.
    # Each term of the series is the last times 2T / (2m + 2i + 1).
    highest = _TOP + _TERMS - 1
    total = term = one // (2 * highest + 1)
    i = 1
    while term:
        term = term * j // (8 * (2 * highest + 2 * i + 1))
        total += term
        i += 1

    # F_31, then down to F_0 by the rule above, and back to steps of 2^-128.
    row = [total * fall >> _DEEP]
    for m in range(highest, 0, -1):
        row.append((row[-1] * j // 8 + fall) // (2 * m - 1))
    return [x >> _DEEP - _BITS for x in reversed(row)]


# Pi in steps of 2^-128.
_pi = _variation.whole(pi)


def _boys(t, top):
    """F_0 to F_top at a number of steps `t`."""
    # Far out: F_0 = sqrt(pi / T) / 2, and F_m = (2m - 1) / (2T) F_(m-1).
    if t >= _FAR * _ONE:
        values = [_isqrt((_pi << 2 * _BITS) // t) >> 1]
        for m in range(1, top + 1):
            values.append((2 * m - 1) * values[-1] * _ONE // (2 * t))
        return values

    # Otherwise the nearest step j / 16, which is at most 1/32 away.
    j = (t >> _BITS - 4) + (t >> _BITS - 5 & 1)
    row = _known.get(j)
    if row is None:
        row = _known[j] = _row(j)

    # Going back by `away` from there: the k-th term of F_m is
    # F_(m+k) away^k / k!, as each slope of F is minus the next F.
    away = (j << _BITS - 4) - t
    if not away:
        # Right on the step, as at T = 0: every term but the first is 0, and the first is F_m.
        return row[: top + 1]
    # Once a power is 0, so is every one after it, and the terms they make add nothing.
    powers, power = [_ONE], _ONE
    for k in range(1, _TERMS):
        power = (power * away >> _BITS) // k
        if not power:
            break
        powers.append(power)
    terms, most = len(powers), _PACK[top]
    if most < 2:
        return [_sumprod(row[m : m + terms], powers) >> _BITS for m in range(top + 1)]

    # The sums for all m at once, each in a field of its own: see `_packed`.
    x = _sumprod(_packed(j, most)[:terms], powers) + _LIFT[most]
    return [(x >> _WIDTH * m & _FIELD) - _HALF >> _BITS for m in range(top + 1)]


# The sum for F_m is that of F_(m+k) times the k-th power, over k. Each F is at most 1, which is
# 2^128 steps, and the k-th power is at most 2^128 (1/32)^k / k! steps, and 1 more for rounding,
# either way. So each sum is below 2^128 (2^128 e^(1/32) + 20), which is below 2^257, whatever
# its sign. Written 260 bits apart, with 2^259 added to each, the sums are fields of 260 bits
# that cannot reach each other, and one sum of products adds them all up at once. Taking 2^259
# off a field gives its sum, the same whole number as adding it up alone. For fewer than 2 slopes
# that gains nothing. A top of 2 to 4 shares the fields of 4, and so on, so fewer are kept.
_WIDTH = 260
_FIELD, _HALF = (1 << _WIDTH) - 1, 1 << _WIDTH - 1
_PACK = [0, 1, 4, 4, 4, 8, 8, 8, 8, 12, 12, 12, 12]
_LIFT = [sum(_HALF << _WIDTH * m for m in range(n + 1)) for n in range(_TOP + 1)]


# Each is about 20 numbers of 1300 to 3400 bits, and a limit keeps them from filling the memory.
@_remembered(maxsize=2048)
def _packed(j, most, /):
    """For each k, F_k(j / 16) to F_(k+most)(j / 16), one field of `_WIDTH` bits each."""
    row = _known[j]
    return [sum(row[m + k] << _WIDTH * m for m in range(most + 1)) for k in range(_TERMS)]


def boys(m, t):
    """F_m(t), with its bound."""
    _counting.no_truth_values(m=m)
    if not 0 <= m <= _TOP or t < 0:
        raise ChemError(f"boys needs m from 0 to {_TOP}, and t from 0 up")

    # The slope is at most 1, so rounding t costs at most one step more.
    return _variation.number((_boys(_variation.whole(t), m)[m], _BOYS_OFF + 1))


# --- Shells of functions ----------------------------------------------------------------------


class Shell:
    """Functions on one nucleus that share their Gaussians: 1 for s, 3 for p, 6 for d, 10 for f."""

    def __init__(self, place, exponents, s=None, p=None, d=None, f=None):
        """`s`, `p`, `d`, and `f` give the weight of each Gaussian, when each has size 1.

        The scale that gives them size 1 is rounded, and so are the weights. That only makes
        them slightly different functions, which are then used exactly as they are.
        """
        # Places and exponents as whole numbers, so that they compare exactly.
        self.place = tuple(round(x * GRID) for x in place)
        self.exponents = [round(k * FINE) for k in exponents]

        # (2 k / pi)^(3/4) for s.
        scales = [sqrt(sqrt((2 * k / pi) ** 3)) for k in exponents]

        # Each factor x, y, or z needs 2 sqrt(k) more.
        # The weights of each Gaussian, by how many factors (0 for s to 3 for
        # f), and the list of functions, by their powers of x, y, and z.
        self.weights, self.kinds = [], []
        for factors, part in enumerate((s, p, d, f)):
            self.weights.append(
                [
                    _short(w * n * (2 * sqrt(k)) ** factors)
                    for w, n, k in zip(part or [], scales, exponents if part else [], strict=False)
                ]
            )
            self.kinds += _KINDS[factors] if part else []


# The powers of x, y, and z in s, p, d, and f functions.
_KINDS = [
    [(0, 0, 0)],
    [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
    [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)],
    [(x, y, 3 - x - y) for x in range(4) for y in range(4 - x)],
]


def _short(x):
    """A weight as a whole number of steps of 2^-40."""
    return round((x.value if isinstance(x, Quantity) else x) * WEIGHT)


# The slopes (t, u, v) of a round charge, those with fewer in all first.
_SLOPES = sorted(
    (
        (t, u, v)
        for t in range(_TOP + 1)
        for u in range(_TOP + 1 - t)
        for v in range(_TOP + 1 - t - u)
    ),
    key=sum,
)

# The place of each slope in that list, and how many slopes have at most
# this many in all.
_INDEX = {slope: i for i, slope in enumerate(_SLOPES)}
_COUNTS = [sum(1 for s in _SLOPES if sum(s) <= top) for top in range(_TOP + 1)]

# Whether each slope has an odd number in all, and for each slope, the place
# of it plus each other slope, for as many as keep within the highest order.
_ODD = [sum(slope) % 2 for slope in _SLOPES]
_ADDED = [
    [
        _INDEX[tuple(x + y for x, y in zip(base, slope, strict=True))]
        for slope in _SLOPES[: _COUNTS[_TOP - sum(base)]]
    ]
    for base in _SLOPES
]


def _step(slope):
    """How one more slope follows: along which axis, from which one, and from which other."""
    # Take one off the first axis that has any: that gives the slope below,
    # and taking off one more gives the one below that.
    axis = next(i for i in range(3) if slope[i])
    below = tuple(x - (i == axis) for i, x in enumerate(slope))
    lower = tuple(x - (i == axis) for i, x in enumerate(below))
    return axis, _INDEX[below], below[axis], _INDEX.get(lower, 0)


# The step for each slope; the first, (0, 0, 0), has none.
_STEPS = [None] + [_step(slope) for slope in _SLOPES[1:]]

# The steps that make every slope after the first, up to each order.
_RUNS = [_STEPS[1:count] for count in _COUNTS]


def _push(scaled, offset):
    """How two round charges push each other at this offset, and every slope of it.

    `scaled` holds the push itself, and how it changes with the distance squared, again and
    again. Each slope is a sum of these: R(t+1) = t R'(t-1) + x R'(t).
    """
    # Start from the deepest change, which has only slope (0, 0, 0). Each
    # pass goes one change up, and gives one more order of slopes, built
    # from those of the pass before. Where `times` is 0 there is no slope
    # two below, and the term it multiplies adds nothing.
    top = len(scaled) - 1
    values = [scaled[top]]
    for n in range(top - 1, -1, -1):
        values = [
            scaled[n],
            *[
                (offset[axis] * values[below] >> _BITS) + times * values[lower]
                for axis, below, times, lower in _RUNS[top - n]
            ],
        ]
    return values


# Slopes of sharp charges are large, so what multiplies them is kept in finer steps.
_MORE = _BITS + 32
_PART = 1 << _MORE


class _Pair:
    """The product of two shells, as round charges and their slopes."""

    def __init__(self, first, second):
        """Expand every Gaussian of `first` times every Gaussian of `second`."""
        self.first, self.second = first, second
        self.charges = []  # For each two Gaussians: p, and p times the place of the middle.
        self.functions = [(a, b) for a in first.kinds for b in second.kinds]
        self.order = max(map(sum, first.kinds)) + max(map(sum, second.kinds))
        parts = [[] for _ in self.functions]

        # How much the slopes of each order can matter: see `worst`.
        self.weights = [0] * (self.order + 1)

        # Two Gaussians with exponents a and b make one with exponent a + b,
        # at the mean of their places weighted by a and b.
        apart = [b - a for a, b in zip(first.place, second.place, strict=True)]
        far = sum(x * x for x in apart)
        for i, a in enumerate(first.exponents):
            for j, b in enumerate(second.exponents):
                p = a + b
                number = len(self.charges)
                middle = [a * x + b * y for x, y in zip(first.place, second.place, strict=True)]
                self.charges.append((p, middle))
                self._expand(parts, number, (i, a), (j, b), apart, far)
        self._merge(parts)
        self._kept, self._scales = {}, {}

    def _merge(self, parts):
        """Work out each charge, and each sum of slopes, once, without changing any sum.

        Two charges with the same exponent and middle push alike, as the two Gaussians a and b
        and b and a of a shell with itself do. So `unique` lists each charge once, with where it
        stands among the charges that are used, or None. In each sum of slopes, the weights of
        such charges add up, and one that adds up to 0 is dropped. A charge whose weights all
        drop is used by none of them: its two Gaussians are so far apart, or so sharp, that every
        weight rounds to 0. The sums are of whole numbers, which no order and no grouping changes.

        Two functions whose sums are then the same, such as x y and y x of a shell with itself,
        give the same integrals: `distinct` holds each sum once, and `which` the one of each
        function. Each sum is a tuple of (charge among those used, slope, weight).
        """
        known, numbers = {}, []
        for p, middle in self.charges:
            numbers.append(known.setdefault((p, tuple(middle)), len(known)))
        merged = []
        for part in parts:
            sums = {}
            for k, slope, value in part:
                key = numbers[k], slope
                sums[key] = sums.get(key, 0) + value
            merged.append({key: value for key, value in sums.items() if value})
        used = sorted({k for sums in merged for k, _ in sums})
        place = {k: n for n, k in enumerate(used)}
        self.unique = [(p, list(middle), place.get(k)) for k, (p, middle) in enumerate(known)]
        distinct = {}
        self.which = [
            distinct.setdefault(
                tuple(sorted((place[k], slope, value) for (k, slope), value in sums.items())),
                len(distinct),
            )
            for sums in merged
        ]
        self.distinct = list(distinct)

    def _expand(self, parts, number, one, two, apart, far):
        """Add each product of functions, for these two Gaussians, to `parts`.

        Each is written as a sum of slopes of the round charge between them.
        """
        # The product is smaller by e^(-a b R^2 / p), R the distance apart.
        # The 1 / p is a factor that the pulls and the pushes share.
        (i, a), (j, b) = one, two
        p = a + b
        fall, missing = _PART, 0
        if far:
            fall, missing = _finer(exp(-exact(a * b * far) / (p * FINE * GRID**2)))
        fall = fall * FINE // p
        half = FINE * _PART // (2 * p)

        # From each nucleus to the middle.
        ahead = [b * x * _PART // (p * GRID) for x in apart]
        behind = [-a * x * _PART // (p * GRID) for x in apart]
        largest, slack = [0] * (self.order + 1), 0

        # For each two functions: the product of their weights, then one axis
        # at a time, the powers of x, y, and z become slopes along it.
        for f, (m, n) in enumerate(self.functions):
            weight = self.first.weights[sum(m)][i] * self.second.weights[sum(n)][j]
            start = weight * fall // WEIGHT**2
            found = {(0, 0, 0): start}
            for axis in range(3):
                line = _along(m[axis], n[axis], ahead[axis], behind[axis], half)
                if len(line) == 1:
                    continue
                found = {
                    tuple(x + (k == axis) * t for k, x in enumerate(slope)): value * e >> _MORE
                    for slope, value in found.items()
                    for t, e in enumerate(line)
                    if e
                }
            parts[f] += [(number, _INDEX[slope], value) for slope, value in found.items()]

            # The most that the slopes of each order add up to, for `worst`.
            for k in range(self.order + 1):
                size = sum(abs(value) for slope, value in found.items() if sum(slope) == k)
                largest[k] = max(largest[k], size)
            slack = max(slack, abs(weight) // WEIGHT**2 + 1)

        # Each factor x, y, or z multiplies by at most `size`, and adds up to 3 steps. With the
        # weight and `fall`, the result is off by at most the product of the sizes times 32 steps.
        size = (max(map(abs, ahead + behind)) + half) // _PART + 2 + self.order
        slack *= (32 + missing) * (fall // _PART + 2) * size**self.order

        # Counted in the error of the function of Boys, whose steps are coarser.
        largest[-1] += slack * _PART // (_BOYS_OFF * (_PART // _ONE)) + 1

        # Each order of slope can grow an error by 2 p, as `worst` explains.
        sharp = 2 * p // FINE + 1
        self.weights = [
            x + y * sharp**k for k, (x, y) in enumerate(zip(self.weights, largest, strict=True))
        ]

    def worst(self, far):
        """A bound on how much an error in the function of Boys can grow, in steps.

        The slope of order L between two charges p and q is made in L steps. Each multiplies by
        at most 2 p q / (p + q), or by 1 if that is less, and by the offset plus L. That sharpness
        is below 2 p and below 2 q. So each slope of a charge p can be given a factor 2 p of
        its own, and one of `far`, the offset plus the highest L. Rounding on the way adds less
        than 50 steps in the same proportion, at most 4 for each of up to 12 slopes, and the
        function is off by 256. Four times this bound covers both.
        """
        return sum(x * far**k for k, x in enumerate(self.weights)) >> _MORE - _BITS

    def scales(self, p):
        """What `_scales` gives for a charge p and each charge in `unique`, kept for each p."""
        found = self._scales.get(p)
        if found is None:
            found = self._scales[p] = [_scales(p, q) for q, _, _ in self.unique]
        return found

    def gather(self, count, wide):
        """Which slopes to add up for each two functions, when the other charge has each slope.

        They come slope by slope of the other charge, the first `wide` of them, and for each, in
        the order of the functions.
        """
        key = count, wide
        kept = self._kept.get(key)
        if kept is None:
            kept = []
            for start in range(wide):
                added = _ADDED[start]
                for part in self.distinct:
                    places = [k * count + added[i] for k, i, _ in part]

                    # Moving the second charge is moving the first one back.
                    values = [-v if _ODD[i] else v for _, i, v in part]

                    # With two places or more, the getter always returns a list. The last place
                    # is a 0 that every list of slopes ends in, and it has a weight of 0 too.
                    kept.append((_itemgetter(*(places or [-1]), -1), [*(values or [0]), 0]))
            self._kept[key] = kept
        return kept


def _finer(x):
    """A quantity in finer steps, and its error."""
    return round(x.value * _PART), -(-x.error * _PART // 1) + 1


def _along(m, n, ahead, behind, half):
    """The product of x^m and x^n about two places, as slopes of the round charge between.

    Each factor x takes a slope to `half` of the next one, and to its own number of the last.
    """
    # One factor at a time: m of them measured from the first place, and n
    # from the second.
    line = [_PART]
    for shift in [ahead] * m + [behind] * n:
        longer = [*line, 0, 0]
        line = [
            (longer[t] * shift + (longer[t - 1] * half if t else 0) >> _MORE)
            + (t + 1) * longer[t + 1]
            for t in range(len(line) + 1)
        ]
    return line


# --- Tables -----------------------------------------------------------------------------------

# The constants in front of the integrals: 2 pi^(5/2) for the push between
# two charges, and 2 pi for the pull of a nucleus on one.
_ROOT_PI = sqrt(pi)
_PUSH = _variation.whole(2 * pi * pi * _ROOT_PI)
_PULL = _variation.whole(2 * pi)


class Integrals:
    """Every integral for a set of shells and nuclei.

    `overlaps`, `energies` (of one electron: its motion, and the pull of the nuclei), and
    `pushes` are tables of whole numbers of steps. All their entries are within `off` steps.
    `pushes` is a table between pairs of functions, and `pair` gives the place of each.

    Every two pairs of functions push each other, so the pushes grow with the fourth power of the
    number of functions, and they take most of the time. With `screen`, blocks of pushes that
    are provably small are left at zero, and no table is off by more than `off` still. `computed`
    is how far what was worked out is off, and `left_out` how large a left-out entry can be.
    `dropped` lists the blocks, as numbers of two pairs of shells and a bound for each, so that
    an energy can count them one by one, with `coulomb_gap`, `exchange_gap`, and `orbital_gap`.
    """

    def __init__(self, shells, nuclei, screen=None):
        """`nuclei` lists pairs of a charge and a place.

        `screen` is a number of hartrees, or `None` to work out every push. A block of pushes is
        left out if the bound of Schwarz, which is the law `clouds_push_themselves_the_most`, puts
        every entry of it below `screen`. That bound is the root of what each pair of shells
        pushes itself with, so it costs only the blocks of a pair with itself. Pairs of shells whose
        clouds are far apart, or hardly overlap, push little, so many blocks of a large molecule
        go. A left-out entry is zero, and is off by what the bound says it can be. Anything that
        adds many entries should count the blocks one by one, as the methods below do, for if each
        entry is allowed the largest bound, what the sum can be off by is too large to be of use.
        """
        if screen is not None and not (isinstance(screen, int | Fraction) and screen > 0):
            raise ChemError(f"`screen` is a number of hartrees above 0 or None, not {screen!r}")
        self.shells = shells
        self.screen = screen
        self.nuclei = [(z, tuple(round(x * GRID) for x in place)) for z, place in nuclei]

        # Functions are numbered shell by shell; `starts` is each shell's first.
        self.starts, self.count = [], 0
        for shell in shells:
            self.starts.append(self.count)
            self.count += len(shell.kinds)
        size = range(self.count)

        # Functions i and j, in either order, share one place in a triangle.
        self.pair = [[max(i, j) * (max(i, j) + 1) // 2 + min(i, j) for j in size] for i in size]
        self.off = 1
        self.overlaps = [[0] * self.count for _ in size]
        self.energies = [[0] * self.count for _ in size]
        self.places = [[[0] * self.count for _ in size] for _ in range(3)]

        # Every two shells: their product, where its functions go in the
        # tables, and the integrals of one electron.
        self._pairs, self._shells = [], []
        for a, first in enumerate(shells):
            for b in range(a + 1):
                pair = _pair(first, shells[b])
                spots = [
                    (self.starts[a] + i, self.starts[b] + j)
                    for i in range(len(first.kinds))
                    for j in range(len(shells[b].kinds))
                ]
                self._pairs.append((pair, spots))
                self._shells.append((a, b))
                self._single(pair, spots)

        # Then every two products push each other: the slow part.
        total = self.count * (self.count + 1) // 2
        self.pushes = [[0] * total for _ in range(total)]
        mirrors = self.mirrors()
        reaches = self._reaches(screen)
        self.blocks = len(self._pairs) * (len(self._pairs) + 1) // 2
        left = {}  # The blocks that stay zero, as (i, j) with j not past i, and their bounds.
        for i, (bra, spots) in enumerate(self._pairs):
            for j, (ket, others) in enumerate(self._pairs[: i + 1]):
                # Entries that are surely small stay zero.
                if reaches and reaches[i] * reaches[j] // _ONE + 1 < reaches[-1]:
                    left[i, j] = reaches[i] * reaches[j] // _ONE + 1
                    continue

                # Those that a mirror takes to others, which are done already, are copies of them.
                # If the other stayed zero, so does the copy, and it is as small as the other.
                images = [sorted((pairs[i], pairs[j]), reverse=True) for _, pairs, _ in mirrors]
                first = min(images)
                if first < [i, j]:
                    if tuple(first) in left:
                        left[i, j] = left[tuple(first)]
                    else:
                        self._copy(spots, others, mirrors[images.index(first)][2])
                else:
                    self._double(bra, spots, ket, others)

        # Each entry is either worked out, to within `computed`, or zero, to within `left_out`.
        self.dropped = [(i, j, bound) for (i, j), bound in left.items()]
        self.computed, self.left_out = self.off, max(left.values(), default=0)
        self.off = max(self.computed, self.left_out)
        self._cells = [sorted({self.pair[i][j] for i, j in spots}) for _, spots in self._pairs]

    def _reaches(self, screen):
        """The most that each pair of shells pushes anything, as a root, and last the limit.

        For two pairs of functions, the push is at most the root of the push of the first on
        itself times the root of the second's (Schwarz). The root of the largest of those of a
        pair of shells, rounded up, therefore bounds every push that it takes part in. Each of
        the entries is off by `error`, which is added before the root. Without `screen` it is
        empty.
        """
        if screen is None:
            return []
        found = []
        for bra, _ in self._pairs:
            rows, error = _pushes(bra, bra)
            most = max(max(row[k] for k, row in enumerate(rows)) + error, 0)
            found.append(_isqrt(most * _ONE) + 1)
        return [*found, round(screen * _ONE)]

    def _ordered(self, number):
        """The first and second shell of a pair of shells, and the other way round if it differs."""
        a, b = self._shells[number]
        return [(a, b), (b, a)] if a != b else [(a, b)]

    def coulomb_gap(self, cloud):
        """How far the left-out pushes can move the sum of each pair of places times a cloud.

        `cloud` has a number and a bound, in steps, for each place of a pair of functions, as
        `pushes` has rows. The sum is of the push at (p, q) times the cloud at p and at q. The
        answer is in steps, and counts each left-out block with its own bound.
        """
        # What the cloud adds up to, in the places of each pair of shells.
        weights = [sum(abs(cloud[p][0]) + cloud[p][1] for p in cells) for cells in self._cells]
        both = sum(
            bound * weights[i] * weights[j] * (1 if i == j else 2) for i, j, bound in self.dropped
        )
        return (both >> 2 * _BITS) + 1

    def exchange_gap(self, cloud):
        """The same for the push at (i, k) and (j, m) times the cloud at (i, j) and at (k, m).

        `cloud` is the table between functions, row by row, with a number and a bound each.
        """
        count = self.count
        shells = [
            range(a, a + len(shell.kinds))
            for a, shell in zip(self.starts, self.shells, strict=True)
        ]
        total = [
            [
                sum(abs(cloud[i * count + j][0]) + cloud[i * count + j][1] for i in x for j in y)
                for y in shells
            ]
            for x in shells
        ]

        def weight(first, second):
            """The cloud between the shells of two pairs of shells, in all four ways."""
            return sum(
                total[x][u] * total[y][v]
                for x, y in self._ordered(first)
                for u, v in self._ordered(second)
            )

        both = sum(
            bound * (weight(i, j) + (weight(j, i) if i != j else 0)) for i, j, bound in self.dropped
        )
        return (both >> 2 * _BITS) + 1

    def orbital_gap(self, shapes, wrong):
        """How far the left-out pushes can move a push between four orbitals, in steps.

        `shapes` lists the orbitals, each as its amount of every function, and each amount is off
        by `wrong` at most. An orbital pair's push is the sum of the push of two pairs of functions
        times four amounts, so that of each left-out block is counted with its own bound.
        """
        # For each shell, the most that an orbital holds of its functions, in all.
        reach = [
            max(
                sum(abs(shape[k]) + wrong for k in range(a, a + len(shell.kinds)))
                for shape in shapes
            )
            for a, shell in zip(self.starts, self.shells, strict=True)
        ]

        def weight(number):
            """The amounts of the two shells of a pair, in both orders."""
            return sum(reach[x] * reach[y] for x, y in self._ordered(number))

        both = sum(
            bound * weight(i) * weight(j) * (1 if i == j else 2) for i, j, bound in self.dropped
        )
        return (both >> 4 * _BITS) + 1

    def around(self, nuclei):
        """The same shells around other nuclei, such as only some of those that they belong to.

        How functions overlap and push each other does not depend on nuclei. That takes most of
        the time, so it is used again.
        """
        # The pushes are shared; overlaps and energies are made again.
        found = _copied(self)
        found.nuclei = [(z, tuple(round(x * GRID) for x in place)) for z, place in nuclei]
        size = range(self.count)
        found.overlaps = [[0] * self.count for _ in size]
        found.energies = [[0] * self.count for _ in size]
        found.places = [[[0] * self.count for _ in size] for _ in range(3)]
        for pair, spots in self._pairs:
            found._single(pair, spots)
        return found

    def mirrors(self):
        """Every way to turn left into right, along some axes, that gives the same shells again.

        The nuclei must be the same again too.

        The mirrors stand in the middle of the molecule, and places are whole numbers, so the
        shells are exactly the same or they do not count. Each mirror comes as the axes it flips,
        such as (0, 1, 0), and two lists: where it takes each pair of shells, and where it takes
        each pair of functions, with whether the sign changes.
        """
        # Twice the middle along each axis: a mirror there takes x to ends - x.
        # Shells are alike if their exponents and weights are the same.
        ends = [min(xs) + max(xs) for xs in zip(*(s.place for s in self.shells), strict=True)]
        alike = [(tuple(s.exponents), tuple(map(tuple, s.weights))) for s in self.shells]
        known = {
            (s.place, same): a for a, (s, same) in enumerate(zip(self.shells, alike, strict=True))
        }
        charges = {place: z for z, place in self.nuclei if z}
        found = []

        # Each of the 8 ways to flip some axes. A mirror counts only if it
        # takes the nuclei to themselves, and each shell to a shell alike.
        for flips in _product((0, 1), repeat=3):
            if charges != {
                tuple(
                    e - x if flip else x for x, e, flip in zip(place, ends, flips, strict=True)
                ): z
                for place, z in charges.items()
            }:
                continue
            partners = []
            for shell, same in zip(self.shells, alike, strict=True):
                spot = zip(shell.place, ends, flips, strict=True)
                partners.append(
                    known.get((tuple(e - x if flip else x for x, e, flip in spot), same))
                )
            if len({a for a in partners if a is not None}) < len(self.shells):
                continue

            # Where each pair of shells goes, numbered as in `_pairs`.
            pairs = [
                max(a, b) * (max(a, b) + 1) // 2 + min(a, b)
                for i, a in enumerate(partners)
                for b in partners[: i + 1]
            ]

            # A function that is odd along an axis changes its sign there.
            moved = [
                (self.starts[a] + k, sum(map(int.__mul__, kind, flips, strict=True)) % 2)
                for a in partners
                for k, kind in enumerate(self.shells[a].kinds)
            ]
            found.append(
                (
                    flips,
                    pairs,
                    [
                        (self.pair[i][j], odd != other)
                        for number, (i, odd) in enumerate(moved)
                        for j, other in moved[: number + 1]
                    ],
                )
            )
        return found

    def _copy(self, spots, others, moved):
        """Fill in the pushes between these functions from those that a mirror takes them to."""
        # A push changes sign if just one of its two pairs does.
        columns = [(self.pair[m][n], *moved[self.pair[m][n]]) for m, n in others]
        for i, j in spots:
            mine = self.pair[i][j]
            there, odd = moved[mine]
            row, source = self.pushes[mine], self.pushes[there]
            for column, place, other in columns:
                value = -source[place] if odd ^ other else source[place]
                row[column] = self.pushes[column][mine] = value

    def repulsion(self):
        """The energy of the nuclei among themselves."""
        # Charges z and w at distance d push with z w / d. Places are in
        # millionths, so the distance is the root over GRID.
        total = exact(0)
        for i, (z, place) in enumerate(self.nuclei):
            for w, other in self.nuclei[:i]:
                far = sum((x - y) ** 2 for x, y in zip(place, other, strict=True))
                total = total + exact(z * w * GRID) / sqrt(exact(far))
        return total

    def _single(self, pair, spots):
        """Fill in the one-electron tables for the functions of two shells."""
        # Moments do not depend on the nuclei, so they are worked out once.
        if not hasattr(pair, "moments"):
            pair.moments = self._moments(pair)
        pulls = self._pulls(pair)

        # Each table is symmetric, and `off` grows to the largest error.
        for f, (i, j) in enumerate(spots):
            overlap, motion, *places = pair.moments[f]
            (shared, e), (moving, g) = _variation.span(overlap), _variation.span(motion)
            self.off = max(self.off, e, g + pulls[1])
            self.overlaps[i][j] = self.overlaps[j][i] = shared
            self.energies[i][j] = self.energies[j][i] = moving + pulls[0][f]
            for axis, place in enumerate(places):
                value, e = _variation.span(place)
                self.off = max(self.off, e)
                self.places[axis][i][j] = self.places[axis][j][i] = value

    def _moments(self, pair):
        """The overlap of each two functions, their energy of motion, and their mean place.

        Each is a fraction times e^(-k) (pi / p)^(3/2), for each two Gaussians. The fractions are
        worked out in whole numbers: see `_lines`.
        """
        first, second = pair.first, pair.second
        found = [[exact(0)] * 5 for _ in pair.functions]
        for number, (a, b, apart, lines) in enumerate(self._lines(pair)):
            i, j = divmod(number, len(second.exponents))
            p = a + b

            # Along each axis, many functions have the same powers, and so the same factors.
            axes, sizes = {}, {}
            for f, (m, n) in enumerate(pair.functions):
                factors = []
                for k in range(3):
                    key = k, m[k], n[k]
                    known = axes.get(key)
                    if known is None:
                        known = axes[key] = _factors(lines[k], m[k], n[k], a, b, apart)
                        known[2] += first.place[k] * p * known[0]
                    factors.append(known)
                (x, sx, wx), (y, sy, wy), (z, sz, wz) = factors

                # Overlap, energy of motion, and the mean of x, y, and z: in each, one axis has its
                # own factor, and the other two overlap. An overlap along an axis is in steps of
                # 1 / apart^(m + n), and a mean place in steps of 1 / apart^(m + n + 1), so each
                # share is in steps of 1 / apart^(the powers in all), and one more for a place.
                # Half the product of two slopes is in steps of 1 / (2 FINE^2 apart^(m + n + 2)).
                powers = sum(m) + sum(n)
                shares = [
                    Fraction(x * y * z, apart**powers),
                    Fraction(
                        sx * y * z + x * sy * z + x * y * sz, 2 * FINE**2 * apart ** (powers + 2)
                    ),
                    *(
                        Fraction(share, apart ** (powers + 1))
                        for share in (wx * y * z, x * wy * z, x * y * wz)
                    ),
                ]
                if not any(shares):
                    continue
                kind = sum(m), sum(n)
                size = sizes.get(kind)
                if size is None:
                    weight = first.weights[kind[0]][i] * second.weights[kind[1]][j]
                    size = sizes[kind] = exact(weight) / WEIGHT**2 * self._fall(pair, number)
                found[f] = [
                    total + size * share for total, share in zip(found[f], shares, strict=True)
                ]
        return found

    def _lines(self, pair):
        """Two Gaussians and their means along each axis, for each two that make up a pair.

        A distance along an axis is a whole number of steps of 1 / apart, where apart is p GRID,
        p the sum of the two exponents in steps of 1 / FINE. Each Gaussian comes as its exponent in
        those steps, `apart`, and a table for each axis: see `_line`. They do not depend on which
        two functions of the pair are asked about, so they are kept.
        """
        if not hasattr(pair, "lines"):
            first, second = pair.first, pair.second

            # The slope of a function has one more power than the function itself.
            most = [max(map(sum, shell.kinds)) + 1 for shell in (first, second)]
            pair.lines = []
            for number, (p, middle) in enumerate(pair.charges):
                i, j = divmod(number, len(second.exponents))

                # From each shell to the middle of the two Gaussians, in steps of 1 / (p GRID).
                # Then 1 / (2 (a + b)) = FINE / (2 p) is FINE p GRID^2 / 2 steps squared.
                ahead, behind = (
                    [x - p * y for x, y in zip(middle, shell.place, strict=True)]
                    for shell in (first, second)
                )
                apart, half = p * GRID, FINE * p * GRID**2 // 2
                pair.lines.append(
                    (
                        first.exponents[i],
                        second.exponents[j],
                        apart,
                        [_line(ahead[k], behind[k], half, *most) for k in range(3)],
                    )
                )
        return pair.lines

    def _fall(self, pair, number):
        """e^(-a b R^2 / p) (pi / p)^(3/2) for two Gaussians."""
        if not hasattr(pair, "falls"):
            apart = zip(pair.first.place, pair.second.place, strict=True)
            far = exact(sum((x - y) ** 2 for x, y in apart)) / GRID**2
            pair.falls = []
            for a in pair.first.exponents:
                for b in pair.second.exponents:
                    p = exact(a + b) / FINE
                    drop = exp(-exact(a * b) / FINE**2 / p * far) if far else exact(1)
                    pair.falls.append(drop * pi / p * _ROOT_PI / sqrt(p))
        return pair.falls[number]

    def _pulls(self, pair):
        """The energy of each two functions near all nuclei, and the bound on its error."""
        top, count = pair.order, _COUNTS[pair.order]
        totals = [0] * len(pair.functions)
        missing = 0
        for z, place in self.nuclei:
            values, furthest = [], 0

            # For each round charge: its offset from the nucleus, and T, the
            # exponent times the offset squared.
            for p, middle, used in pair.unique:
                offset = [x - p * y for x, y in zip(middle, place, strict=True)]
                steps = [x * _ONE // (p * GRID) for x in offset]
                furthest = max(furthest, *map(abs, steps))
                if used is None:
                    continue
                far = sum(x * x for x in offset)
                t = far * _ONE // (p * FINE * GRID**2)

                # F_n times (-2p)^n is the n-th change of the pull with the
                # offset squared; `_push` turns those into slopes.
                scaled, factor = [], _PULL
                for value in _boys(t, top):
                    scaled.append(value * factor >> _BITS)
                    factor = -factor * 2 * p // FINE
                values += _push(scaled, steps)

            # Each two functions add up their slopes. A nucleus of charge z
            # pulls, which lowers the energy.
            for f, g in enumerate(pair.which):
                total = sum(v * values[k * count + i] for k, i, v in pair.distinct[g])
                totals[f] -= z * total >> _MORE
            worst = pair.worst(furthest // _ONE + 1 + top)
            missing += z * (worst * 7 * 4 * _BOYS_OFF >> _BITS) + 8
        return totals, missing

    def _double(self, bra, spots, ket, others):
        """Write the push between every two functions and every two others into the table."""
        rows, error = _pushes(bra, ket)
        pair, pushes = self.pair, self.pushes
        columns = [(pair[m][n], pushes[pair[m][n]]) for m, n in others]
        for values, (i, j) in zip(rows, spots, strict=True):
            mine = pair[i][j]
            row = pushes[mine]
            for value, (column, mirrored) in zip(values, columns, strict=True):
                row[column] = mirrored[mine] = value
        self.off = max(self.off, error)


# When one nucleus of a molecule moves, most shells stay where they were. What depends only on
# those is remembered. That changes no number, and a limit keeps old ones from filling the memory.
@_remembered(maxsize=1024)
def _pair(first, second, /):
    """The product of two shells, made once and kept."""
    return _Pair(first, second)


# Room for methane with many orbitals, which has about 3000 of these. Larger molecules push out
# what they would need again, and gain less.
@_remembered(maxsize=4096)
def _pushes(bra, ket, /):
    """The push between each two functions of one pair of shells and each two of another.

    It comes with a bound on the error, for all of them.
    """
    # The slopes needed: up to the orders of both pairs together. For each
    # slope of the first pair, the second pair's slopes are gathered onto it.
    top = bra.order + ket.order
    count, wide = _COUNTS[top], _COUNTS[bra.order]
    gathered = ket.gather(count, wide)
    table, furthest = [], 0

    # When a pair pushes itself, charges a and b give the same T and factors as b and a, as
    # only the sign of their offset differs. Those of the first are kept for the second.
    swapped = {} if bra is ket else None
    for one, (p, (x, y, z), used) in enumerate(bra.unique):
        values = []

        # Two round charges, p and q, push like one charge of exponent
        # p q / (p + q) on a point, at the offset between their middles.
        for other, ((q, (u, v, w), also), (apart, area, factors)) in enumerate(
            zip(ket.unique, ket.scales(p), strict=True)
        ):
            offset = x * q - u * p, y * q - v * p, z * q - w * p
            steps = [d * _ONE // apart for d in offset]
            furthest = max(furthest, *map(abs, steps))
            if used is None or also is None:
                continue
            if swapped is not None and other < one:
                values += _push(swapped.pop((other, one)), steps)
                continue
            t = _sumprod(offset, offset) * _ONE // area

            # The factors go up to the highest order of all, and this push needs up to `top`.
            scaled = [
                value * factor >> _BITS
                for value, factor in zip(_boys(t, top), factors, strict=False)
            ]
            if swapped is not None and other > one:
                swapped[one, other] = scaled
            values += _push(scaled, steps)

        # The second pair's functions, for each slope of the first charge.
        if used is not None:
            values.append(0)
            table += [_sumprod(getter(values), weights) >> _MORE for getter, weights in gathered]

    # The table holds, for each charge of the first pair and each of its slopes, a value for
    # each two functions of the second. Each column is one of those two functions.
    size = len(ket.distinct)
    columns = [[*table[f::size], 0] for f in range(size)]

    # Then the first pair's functions, from those slopes.
    rows = []
    for part in bra.distinct:
        getter = _itemgetter(*[k * wide + slope for k, slope, _ in part] or [-1], -1)
        weights = [*(v for _, _, v in part), 0] if part else [0, 0]
        rows.append([_sumprod(getter(column), weights) >> _MORE for column in columns])

    # Functions that the sums cannot tell apart get the same row and column.
    rows = [[row[g] for g in ket.which] for row in (rows[f] for f in bra.which)]

    # Last, 2 pi^(5/2) / sqrt(p + q), where 2 pi^(5/2) is below 35.
    far = furthest // _ONE + 1 + top
    both = min(p for p, _ in bra.charges) + min(q for q, _ in ket.charges)
    error = bra.worst(far) * ket.worst(far) >> 2 * _BITS
    error = (error + 1) * 4 * 35 * _BOYS_OFF * GRID // _isqrt(both * GRID**2 // FINE)
    return rows, error + 1024 + 2 * (sum(bra.weights) >> _MORE)


@_remembered(maxsize=1 << 16)
def _scales(p, q, /):
    """What the push between two charges p and q needs besides their places.

    The offset between their middles comes as p q times its steps of 10^-6, so this gives what
    divides it into steps of 2^-128, and what divides its square into T, which is p q / (p + q)
    times the distance squared. Then the factor of each change of the push with the distance
    squared, (-2 p q / (p + q))^n times 2 pi^(5/2) / sqrt(p + q), up to the highest n of all.
    They are the same for every pair of places, and so are worked out once.
    """
    both, product = p + q, p * q
    factor = _PUSH * _ONE // _isqrt(both * _SQUARE // FINE)
    twice, shared = 2 * product, both * FINE
    factors = []
    for _ in range(_TOP + 1):
        factors.append(factor)
        factor = -factor * twice // shared
    return product * GRID, product * both * _AREA, factors


def _line(ahead, behind, half, most_m, most_n):
    """The mean of x^m x^n about two places, up to the given m and n, over a Gaussian between.

    `ahead` and `behind` are whole numbers of steps, and `half` is in steps squared. The mean of
    x^m x^n is then a whole number of steps to the power m + n, and so exact.
    """
    # One more factor about a place is the distance from it to the middle,
    # plus `half` for each factor already there that it can pair with.
    table = [[1] + [0] * most_n for _ in range(most_m + 1)]
    for m in range(most_m + 1):
        for n in range(most_n + 1):
            if m:
                value = ahead * table[m - 1][n]
                value += half * (m - 1) * table[m - 2][n] if m > 1 else 0
                table[m][n] = value + (half * n * table[m - 1][n - 1] if n else 0)
            elif n:
                table[m][n] = behind * table[m][n - 1]
                table[m][n] += half * (n - 1) * table[m][n - 2] if n > 1 else 0
    return table


def _factors(table, m, n, a, b, apart):
    """Along one axis: the overlap of x^m and x^n, half the product of their slopes, and x^(m+1).

    They are whole numbers of steps of 1 / apart^(m + n), 1 / (2 FINE^2 apart^(m + n + 2)), and
    1 / apart^(m + n + 1). The exponents a and b of the two Gaussians are in steps of 1 / FINE.
    """
    # The slope of x^m e^(-a x^2) is (m x^(m-1) - 2 a x^(m+1)) e^(-a x^2).
    # Multiplied out with the other, that is four terms.
    square = FINE * apart**2
    moving = 4 * a * b * table[m + 1][n + 1]
    if m:
        moving -= 2 * b * m * square * table[m - 1][n + 1]
    if n:
        moving -= 2 * a * n * square * table[m + 1][n - 1]
    if m and n:
        moving += m * n * square**2 * table[m - 1][n - 1]
    return [table[m][n], moving, table[m + 1][n]]


@law(
    always=(
        "The push between two clouds of charge is an inner product of the clouds, so Schwarz's "
        "inequality holds for every pair of functions."
    ),
    source=(
        "Wikipedia, Cauchy–Schwarz inequality, "
        "https://en.wikipedia.org/wiki/Cauchy%E2%80%93Schwarz_inequality, read on "
        "2026-12-20; Häser and Ahlrichs, J. Comput. Chem. 10:104 (1989), "
        "doi:10.1002/jcc.540100111, an integral bound for prescreening"
    ),
    source=(
        "Wikipedia, Cauchy-Schwarz inequality, "
        "https://en.wikipedia.org/wiki/Cauchy%E2%80%93Schwarz_inequality, read on "
        "2026-12-20; Häser and Ahlrichs, J. Comput. Chem. 10:104 (1989), "
        "doi:10.1002/jcc.540100111, an integral bound for prescreening"
    ),
)
def clouds_push_themselves_the_most(table):
    """Two clouds of charge never push each other more than they push themselves (Schwarz).

    For every two pairs of functions, the square of the push between them is at most the
    product of what each does to itself.
    """
    # Each entry may be off by `off`, so each side gets that much room.
    push, size = table.pushes, range(len(table.pushes))
    own = [push[i][i] + table.off for i in size]
    return all(
        own[i] >= 0 and max(abs(push[i][j]) - table.off, 0) ** 2 <= own[i] * own[j]
        for i in size
        for j in size
    )


def _read(table, steps):
    """An entry of one of the tables, with its bound."""
    return _variation.number((steps, table.off))


@theorem
def the_function_of_boys_obeys_its_own_rule():
    """(2m + 1) F_m = 2T F_(m+1) + e^-T, inside, between the steps, and beyond the last one."""
    # On a step, between steps, on either side of 100, and far beyond.
    return all(
        agrees((2 * m + 1) * boys(m, t), 2 * t * boys(m + 1, t) + exp(-t))
        for t in map(exact, ("0", "0.03", "1", "7.77", "99.98", "100", "300"))
        for m in range(_TOP)
    )


@theorem
def its_bounds_are_tight():
    """F_m(0) = 1 / (2m + 1), and the error is never more than 2^-119."""
    return all(
        agrees(boys(m, exact(0)), exact(1) / (2 * m + 1))
        and boys(m, exact("12.3")).error < exact(1) / 2**119
        for m in range(_TOP + 1)
    )


@theorem
def one_gaussian_gives_what_paper_gives():
    """For e^(-k r^2) of size 1: motion, pull, and push.

    They are 3k/2, -2 sqrt(2k/pi) near a proton, and 2 sqrt(k/pi) for two such electrons.
    """
    # One s function on a proton. Each integral is divided by the overlap,
    # as the rounded function is not quite of size 1.
    k = exact("0.7")
    table = Integrals([Shell((0, 0, 0), [k], [1])], [(1, (0, 0, 0))])
    size = _read(table, table.overlaps[0][0])
    return agrees(
        _read(table, table.energies[0][0]) / size, 3 * k / 2 - 2 * sqrt(2 * k / pi)
    ) and agrees(_read(table, table.pushes[0][0]) / size**2, 2 * sqrt(k / pi))


@theorem
def a_p_orbital_is_the_slope_of_an_s_orbital():
    """Two s functions a little apart, subtracted, push like one p function, to a millionth."""
    # Something to push against: an s function elsewhere. Two s functions a
    # thousandth above and below the middle, and one p shell there.
    k, step = exact("0.9"), exact("0.001")
    other = Shell((exact("0.5"), 1, 2), [exact("0.4")], [1])
    ends = [Shell((0, 0, side * step), [k], [1]) for side in (1, -1)]
    smooth = Integrals([Shell((0, 0, 0), [k], p=[1]), other], [])
    rough = Integrals([*ends, other], [])

    # Function 2 is p along z, and 3 the other; in `rough`, 0 and 1 are the
    # ends, and 2 the other.
    p = smooth.pushes[smooth.pair[2][3]][smooth.pair[3][3]]
    up, down = (rough.pushes[rough.pair[i][2]][rough.pair[2][2]] for i in (0, 1))

    # The slope of e^(-k z^2) is 2 k z e^(-k z^2), and the p function has size 2 sqrt(k) more.
    slope = exact(up - down) / (2 * step) / sqrt(k)
    return abs(slope / p - 1) < exact("1e-6")


@theorem
def an_f_orbital_is_the_slope_of_a_d_orbital():
    """Two functions x y e^(-k r^2) a little apart, subtracted, push like x y z, to a millionth."""
    k, step = exact("0.9"), exact("0.001")
    other = Shell((exact("0.5"), 1, 2), [exact("0.4")], [1])
    ends = [Shell((0, 0, side * step), [k], d=[1]) for side in (1, -1)]
    smooth = Integrals([Shell((0, 0, 0), [k], f=[1]), other], [])
    rough = Integrals([*ends, other], [])

    # The f shell has 10 functions, so the other is function 10; each d
    # shell has 6, so in `rough` the ends start at 0 and 6, the other at 12.
    both, lean = _KINDS[3].index((1, 1, 1)), _KINDS[2].index((1, 1, 0))
    found = smooth.pushes[smooth.pair[both][10]][smooth.pair[10][10]]
    up, down = (rough.pushes[rough.pair[i + lean][12]][rough.pair[12][12]] for i in (0, 6))
    slope = exact(up - down) / (2 * step) / sqrt(k)
    return abs(slope / found - 1) < exact("1e-6")


@theorem
def far_charges_act_from_their_middle():
    """Two clouds 20 Bohr radii apart push each other by 1/20, as if each were a point."""
    # Two s functions on the z axis; each push is divided by both sizes.
    k = exact(1)
    table = Integrals([Shell((0, 0, z), [k], [1]) for z in (0, 20)], [])
    sizes = [_read(table, table.overlaps[i][i]) for i in (0, 1)]
    push = _read(table, table.pushes[table.pair[0][0]][table.pair[1][1]])
    return abs(push / sizes[0] / sizes[1] - exact("1/20")) < exact("1e-15")


def _out_of_line(*more):
    """Integrals for shells on nuclei that share no line, and the bound on their error."""
    # Shells in four places with no line through them: s and p with two
    # Gaussians, s and p with one, a sharp s, and d. Nuclei of charge 8 and
    # 1 sit at the origin and at x = 1.
    shells = [
        Shell((0, 0, 0), [exact("1.1"), exact("0.3")], [1, 1], [1, 2]),
        Shell((exact("1.5"), exact("0.2"), 0), [exact("0.8")], [1], [1]),
        Shell((exact("-0.4"), 1, exact("0.9")), [exact("5.5")], [1]),
        Shell((exact("0.6"), -1, exact("0.2")), [exact("0.8")], d=[1]),
    ]
    table = Integrals([*shells, *more], [(8, (0, 0, 0)), (1, (1, 0, 0))])
    return table, _read(table, 0).error


@theorem
def the_whole_table_is_consistent():
    """Four nuclei out of line, with s, p, and d functions."""
    # Schwarz holds for every two pairs, and the bound is below 10^-20.
    table, bound = _out_of_line()
    return clouds_push_themselves_the_most(table) and bound < exact("1e-20")


@theorem
def with_f_functions_the_bound_is_wider():
    """The table is as consistent, but up to 12 slopes instead of 8 can each enlarge an error.

    The bound takes the worst case for each. It is 3.6e-17 here, and 1e-16 is the next power of ten.
    It depends on the shells and their places. The errors themselves are far smaller.
    """
    # The same shells, and an f shell at a fifth place.
    table, bound = _out_of_line(Shell((exact("0.3"), exact("0.7"), -1), [exact("1.4")], f=[1]))
    return clouds_push_themselves_the_most(table) and bound < exact("1e-16")


@theorem
def screening_leaves_out_only_what_it_bounds():
    """Two pairs of shells 8 Bohr radii apart: what is left out is zero, and within its bound.

    The bound is that of Schwarz, so every entry of the screened table is within `off` of the whole
    one, and the screened table has the same overlaps and energies.
    """
    # Four s shells on a line, 1 and 9 Bohr radii apart, with and without screening.
    places = [(0, 0, 0), (0, 0, 1), (0, 0, 9), (0, 0, 10)]
    shells = [Shell(p, [exact("0.9")], [1]) for p in places]
    nuclei = [(1, p) for p in places]
    whole = Integrals(shells, nuclei)
    screened = Integrals(shells, nuclei, screen=exact("1e-9"))

    # Some blocks were left out, and each entry of one is zero and no more than its bound.
    left = [
        (p, q, bound)
        for i, j, bound in screened.dropped
        for p in screened._cells[i]
        for q in screened._cells[j]
    ]
    return (
        0 < len(screened.dropped) < screened.blocks
        and all(screened.pushes[p][q] == 0 and abs(whole.pushes[p][q]) <= b for p, q, b in left)
        and all(
            abs(x - y) <= screened.off
            for row, other in zip(whole.pushes, screened.pushes, strict=True)
            for x, y in zip(row, other, strict=True)
        )
        and screened.overlaps == whole.overlaps
        and screened.energies == whole.energies
    )
