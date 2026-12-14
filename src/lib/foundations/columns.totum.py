"""Many numbers at once, and the slopes of whatever is computed from them.

A quantity that differs from place to place is a column: one number for each place. A formula
written once works on all of them, and remembers its steps. Going back through the steps then
gives how fast the result changes with each number that went in (the chain rule, from the last
step to the first). That costs about three times the formula itself, for any number of inputs.

    n, g = Column([2, 3]), Column([5, 7])
    energy = n * g + root(n)
    by_n, by_g = slopes(energy, n, g)

Numbers are whole numbers of steps of 2^-160, and each operation rounds by a step or two. No bound
on the error is kept, so use this for searches and estimates, and `calculus` for proofs. Such
small steps are needed on the way back: a tiny number that went in can have a huge slope by it.
A number close to one step keeps few digits: the logarithm of 1e-30 is off by 1e-19, and that of
1e-45 by 0.0003.
"""

from functools import cache as _cache
from math import isqrt as _isqrt

# Exact series, with bounds, for numbers and for checking the slopes found here.
_calculus = use("calculus")

# Every number is a whole count of steps of
# 2^-160, and ONE is the number 1 in steps.
BITS = 160
ONE = 1 << BITS


def steps(x):
    """The nearest whole number of steps. This drops the bound on the error of `x`."""
    if isinstance(x, Quantity):
        if any(x.dimension):
            raise ChemError(f"columns hold plain numbers; divide {x} by a unit first")
        x = x.value
    return round(exact(x) * ONE)


class Column:
    """One number for each place, with the steps that led to it."""

    _made = 0

    def __init__(self, numbers=(), entries=None, after=()):
        """Give numbers, or `entries` that are whole numbers of steps already.

        `after` lists what this was computed from, each with the slope by it.
        """
        self.entries = [steps(x) for x in numbers] if entries is None else entries
        if not self.entries:
            raise ChemError("a column needs at least one number")
        self.after = after
        Column._made += 1
        self.number = Column._made

    def numbers(self):
        """The numbers as exact fractions."""
        return [exact(x) / ONE for x in self.entries]

    def _matching(self, other):
        """The entries of `other`, after checking
        that it has as many as this column.
        """
        if len(other.entries) != len(self.entries):
            raise ChemError(
                f"columns of {len(self.entries)} and {len(other.entries)} numbers do not match"
            )
        return other.entries

    def __add__(self, other):
        """The sum, place by place, with a column or a plain number."""
        if isinstance(other, Column):
            # A sum changes one for one with each
            # of its parts, so each slope is 1.
            found = list(map(int.__add__, self.entries, self._matching(other), strict=True))
            return Column(entries=found, after=((self, ONE), (other, ONE)))

        # A plain number moves every entry; only the column has a slope.
        more = steps(other)
        return Column(entries=[x + more for x in self.entries], after=((self, ONE),))

    __radd__ = __add__

    def __neg__(self):
        """Minus each number, with slope -1."""
        return Column(entries=[-x for x in self.entries], after=((self, -ONE),))

    def __sub__(self, other):
        """This column minus a column or a plain number."""
        return self + -other

    def __rsub__(self, other):
        """A plain number minus this column."""
        return -self + other

    def __mul__(self, other):
        """The product, place by place, with a column or a plain number."""
        if isinstance(other, Column):
            theirs = self._matching(other)

            # A product of two counts of steps is in steps squared, so shift
            # it back by BITS. Its slope by each factor is the other factor.
            found = [x * y >> BITS for x, y in zip(self.entries, theirs, strict=True)]
            return Column(entries=found, after=((self, theirs), (other, self.entries)))

        # A plain number scales every entry, and is the slope.
        times = steps(other)
        return Column(entries=[x * times >> BITS for x in self.entries], after=((self, times),))

    __rmul__ = __mul__

    def __pow__(self, power):
        """A whole power of this column from 1 up, by repeated products."""
        if not isinstance(power, int) or isinstance(power, bool) or power < 1:
            raise ChemError("a column takes whole powers from 1 up; see root and cube_root")

        # Multiplying step by step keeps the slopes of each product.
        found = self
        for _ in range(power - 1):
            found = found * self
        return found

    def __truediv__(self, other):
        """This column divided by a column or a plain number."""
        if isinstance(other, Column):
            return self * (1 / other)
        if not steps(other):
            raise ChemError("cannot divide a column by zero, or by less than half a step")
        return self * (exact(1) / other)

    def __rtruediv__(self, other):
        """A plain number divided by this column, place by place."""
        if not all(self.entries):
            raise ChemError("a column with a zero in it cannot divide")

        # 1 / x at each place, whose slope is -1 / x^2.
        found = [(1 << 2 * BITS) // x for x in self.entries]
        return other * self._through(found, [-x * x >> BITS for x in found])

    def _through(self, found, slope):
        """The result of a function with this slope at each place."""
        return Column(entries=found, after=((self, slope),))


def slopes(result, *inputs):
    """How fast each number of a result changes with those of each input, in the same place."""
    for x in (result, *inputs):
        if not isinstance(x, Column):
            raise ChemError(f"slopes are of a column, by columns, and {x!r} is none")

    # Find every column that led to the result, by
    # walking back through what each came from.
    waiting, met, stack = {}, {result.number: result}, [result]
    while stack:
        for source, _ in stack.pop().after:
            if source.number not in met:
                met[source.number] = source
                stack.append(source)

    # The result changes one for one with itself.
    waiting[result.number] = [ONE] * len(result.entries)

    # What was made later never led to what was made earlier.
    for number in sorted(met, reverse=True):
        mine = waiting[number]
        for source, slope in met[number].after:
            # A slope is one number for all places,
            # or a list with one for each place.
            if isinstance(slope, int):
                more = mine if slope == ONE else [x * slope >> BITS for x in mine]
            else:
                more = [x * y >> BITS for x, y in zip(mine, slope, strict=True)]
            old = waiting.get(source.number)
            waiting[source.number] = (
                more if old is None else list(map(int.__add__, old, more, strict=True))
            )

    # An input that did not lead to the result has slope zero.
    nothing = [0] * len(result.entries)
    return [Column(entries=waiting.get(x.number, nothing)) for x in inputs]


# --- Functions --------------------------------------------------------------------------------


@_cache
def _logarithms():
    """For 128 parts of the numbers from 1 to 2: about 1 / x, and minus the logarithm of that."""
    # The middle of each part, 1 + (j + 1/2) / 128, turned over.
    near = [steps(exact(256) / (2 * j + 257)) for j in range(128)]
    return near, [steps(-log(exact(x) / ONE)) for x in near]


# The logarithm of 2, in steps.
_LOG_2 = steps(log(2))


def _log(x):
    """In steps. The number is 2^k times y, and y times a number from the table is nearly 1."""
    # Split off a power of two, so that y lies between 1 and 2.
    k = x.bit_length() - 1 - BITS
    y = x << -k if k < 0 else x >> k
    near, logs = _logarithms()

    # Find which 128th part of [1, 2) y lies in, and scale y by about its 1 / y.
    j = (y >> BITS - 7) - 128
    z = y * near[j] >> BITS

    # log z = 2 (u + u^3 / 3 + ...) with u = (z - 1) / (z + 1), which is below 2^-8 here.
    u = (z - ONE << BITS) // (z + ONE)
    square = u * u >> BITS
    total, power = u, u
    for m in range(3, 20, 2):
        power = power * square >> BITS
        total += power // m
    return k * _LOG_2 + logs[j] + 2 * total


@_cache
def _exponentials():
    """e^(j / 128) for the parts of the numbers from 0 to log 2."""
    return [steps(exp(exact(j) / 128)) for j in range(90)]


def _exp(x):
    """In steps. The number is k log 2, plus some 128th parts, plus a rest below 1/128."""
    k, rest = divmod(x, _LOG_2)

    # Below 2^-160 the result rounds to zero steps.
    if k < -BITS:
        return 0

    # Take off as many 128ths as the rest holds; the table gives e to those.
    j = rest >> BITS - 7
    rest -= j << BITS - 7
    total = ONE

    # What is left is below 1/128: e^r by its
    # series, 1 + r (1 + r/2 (1 + r/3 (...))).
    for m in range(17, 0, -1):
        total = ONE + (total * rest >> BITS) // m

    # Put back e to the 128ths from the table, then the power of two.
    total = total * _exponentials()[j] >> BITS
    return total << k if k >= 0 else total >> -k


def exp_steps(entries):
    """The exponential of each of these whole numbers of steps, in steps, without slopes."""
    return list(map(_exp, entries))


def _third(x):
    """The cube root in steps, by Newton's rule from above."""
    if not x:
        return 0

    # The cube root of x steps, counted in steps, is that of x * 2^(2 BITS).
    whole = x << 2 * BITS

    # Start above the root, and step down until Newton's rule stops going down.
    root_ = 1 << (whole.bit_length() + 2) // 3
    while True:
        lower = (2 * root_ + whole // (root_ * root_)) // 3
        if lower - root_ >= 0:
            return root_
        root_ = lower


def _positive(x, name):
    """Refuse what has no such function, or no slope of it."""
    if min(x.entries, default=1) <= 0:
        raise ChemError(
            f"{name} of a column needs numbers above zero, and one here is not, or is too small to "
            "tell from zero in steps of 2^-160"
        )


def logarithm(x):
    """The natural logarithm of a number, a series, or a column."""
    if not isinstance(x, Column):
        return _calculus.logarithm(x)
    _positive(x, "the logarithm")

    # The slope of log y is 1 / y.
    return x._through(list(map(_log, x.entries)), [(1 << 2 * BITS) // y for y in x.entries])


def exponential(x):
    """The number e to a power, for a number, a series, or a column."""
    if not isinstance(x, Column):
        return _calculus.exponential(x)
    found = exp_steps(x.entries)

    # e^y is its own slope.
    return x._through(found, found)


def root(x):
    """The square root of a number, a series, or a column."""
    if not isinstance(x, Column):
        return _calculus.root(x)
    _positive(x, "the square root")

    # The slope of the square root of y is 1 / (2 root y).
    found = [_isqrt(y << BITS) for y in x.entries]
    return x._through(found, [(1 << 2 * BITS - 1) // y for y in found])


def cube_root(x):
    """The cube root of a number, a series, or a column."""
    if not isinstance(x, Column):
        # For a number or a series: the cube root of x is e^(log x / 3).
        return _calculus.exponential(_calculus.logarithm(x) / 3)
    _positive(x, "the cube root")
    found = list(map(_third, x.entries))

    # The slope of the cube root of y is 1 / (3 y^(2/3)).
    return x._through(found, [(1 << 3 * BITS) // (3 * y * y) for y in found])


# --- Checks -----------------------------------------------------------------------------------

# Numbers from a billionth to forty, at which the quick functions are tested.
_samples = [exact(x) for x in ("1e-9", "0.03", "0.7", "1", "2.5", "40")]


@theorem
def functions_match_those_with_bounds():
    """To 40 digits after the point, over eleven powers of ten."""
    # Each quick function on a column, beside the exact one that carries bounds.
    pairs = [
        (logarithm, log),
        (root, sqrt),
        (cube_root, lambda x: exp(log(x) / 3)),
        (lambda x: exponential(-x), lambda x: exp(-x)),
    ]
    return all(
        abs(found - known(x)) < exact("1e-40")
        for quick, known in pairs
        for x, found in zip(_samples, quick(Column(_samples)).numbers(), strict=True)
    )


def _formula(x, y):
    """Something with every operation in it."""
    return exponential(-x * y) * root(x + 3) / (1 + y**2) - cube_root(y) * logarithm(2 + x) / x


@theorem
def slopes_are_those_of_calculus():
    """Going back through the steps gives what the exact rules for series give."""
    xs, ys = [exact("0.5"), exact(2), exact(5)], [exact(3), exact("0.1"), exact("0.8")]
    x, y = Column(xs), Column(ys)
    by_x, by_y = slopes(_formula(x, y), x, y)
    for k in range(3):
        # The same formula on series in x and y,
        # to first order, gives the exact slopes.
        known = _formula(*_calculus.variables(xs[k], ys[k], order=1))
        for axis, found in enumerate((by_x, by_y)):
            apart = _calculus.derivative(known, axis).value - found.numbers()[k]
            if not abs(apart) < exact("1e-20"):
                return False
    return True


@theorem
def what_has_no_logarithm_is_refused():
    """Zero has no logarithm, and columns of different lengths do not match."""
    # Each of these must raise ChemError; one that runs makes the theorem false.
    for wrong in (
        lambda: logarithm(Column([1, 0])),
        lambda: 1 / Column([0]),
        lambda: Column([1]) + Column([1, 2]),
    ):
        try:
            wrong()
        except ChemError:
            continue
        return False
    return True
