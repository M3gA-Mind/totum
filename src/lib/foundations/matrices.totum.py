"""Matrices: the language of states and measurements, rotations, and symmetries.

In quantum mechanics, everything that can be measured is a matrix that equals its own
`dagger`. The values that a measurement can give are its eigenvalues. When two matrices do not
commute, the two quantities cannot both be sharp.

Entries may be exact, with `turn` and `root`, and then everything here is exact too.
"""

from functools import lru_cache as _lru_cache
from itertools import pairwise as _pairwise
from math import isqrt as _isqrt

from totum.algebra.spectral import ground_energy_polynomial as _ground_energy_polynomial
from totum.numbers.units import middle

_counting = use("counting")

_LARGEST_PRIME = 257  # The root of a larger one needs more steps around the circle than fit.


def _primes(n):
    """The primes whose product is the part of `n` left after taking out squares, and the rest.

    It gives `None` for them if one is too large, and does not go on to look for it.
    """
    left, outside = [], 1
    for p in range(2, _LARGEST_PRIME + 1):
        power = 0
        while n % p == 0:
            n, power = n // p, power + 1
        outside *= p ** (power // 2)
        left += [p] * (power % 2)

    # What is left must be a square, or it holds a prime too large to try.
    rest = _isqrt(n)
    return (left if rest * rest == n else None), outside * rest


def _root_of_prime(p):
    """The square root of a prime, as a sum of turns (Gauss)."""
    if p == 2:
        return turn(1 / 8) + turn(-1 / 8)

    # Over a whole round, the steps at square distances add up to the root if p is one more than a
    # multiple of 4, and to i times the root if it is three more.
    total = sum(turn(exact(k * k) / p) for k in range(p))
    return total if p % 4 == 1 else total * turn(-1 / 4)


@_lru_cache(maxsize=1024)
def _found_root(x):
    """The root of an exact number, kept for the next time, as a few are asked for often."""
    top, bottom = exact(x).numerator, exact(x).denominator
    primes, outside = _primes(top * bottom) if x else ([], 0)
    if primes is None:
        raise ChemError(
            f"the root of {x} has a prime over {_LARGEST_PRIME} in it, which is too slow to write "
            "exactly; use sqrt(x), which has a bound on its error"
        )

    # The root of top / bottom is that of top * bottom,
    # over bottom. Its square part comes out whole, and
    # the root of each prime left over is a sum of turns.
    found = turn(0) * outside / bottom
    for p in primes:
        found *= _root_of_prime(p)
    if found * found != x or found < 0:
        raise ChemError(f"the root of {x} came out wrong")  # Never trust how it was found.
    return found


def root(x):
    """The exact square root of a whole number or fraction, such as 1/2. It is never negative.

    `sqrt` takes any number and gives a bound on its error. This one has none, so that a claim
    can say `==`. It is refused if `x` has large primes in it, as it would be too slow.
    """
    if x < 0:
        raise ChemError(f"cannot take the root of {x}: it is below zero")
    return _found_root(exact(x))


def best_root(x):
    """The square root of a number that is not negative: exact if that is quick, or with a bound.

    It is exact for a fraction unless large primes are in it, and for nothing else.
    """
    plain = x.fraction if isinstance(x, Algebraic) else x
    if not isinstance(plain, int | type(exact("1/2"))) or plain < 0:
        return sqrt(x)
    primes = _primes(exact(plain).numerator * exact(plain).denominator)[0] if plain else []
    if primes is None:
        return sqrt(x)

    # A rough measure of how long the exact root would
    # take to write; past 64 a bound is quicker.
    size = 1
    for p in primes:
        size *= p - 1 or 4
    return root(plain) if size <= 64 else sqrt(x)


def is_zero(x):
    """Whether a number is surely zero. One whose error only reaches zero is not."""
    if isinstance(x, Amplitude):
        return is_zero(x.re) and is_zero(x.im)
    return not x.error and x.value == 0 if isinstance(x, Quantity) else x == 0


def cuts_that_fit(one, other):
    """The cuts of both, if they can be in one whole, and an error if not.

    A cut says how many states all parts before it have together. Each must divide the next.
    """
    both = tuple(sorted({*one, *other}))
    if any(later % earlier for earlier, later in _pairwise(both)):
        raise ChemError("these were put together from parts in another order, or of other sizes")
    return both


class Matrix:
    """A grid of numbers or amplitudes, written row by row.

    One made by `together` remembers where one part ends and the next begins, for its rows and for
    its columns. These are its `cuts`. A system of two and three states and one of three and two
    both have six, and nothing else could tell them apart. A matrix written by hand has no cuts, and
    fits any.
    """

    def __init__(self, rows, cuts=((), ())):
        """Check that the rows are equally long."""
        self.rows, self.cuts = tuple(tuple(row) for row in rows), cuts
        if not self.rows or len({len(row) for row in self.rows}) != 1:
            raise ChemError("a matrix needs rows of equal length")

    @property
    def shape(self):
        """How many rows and columns there are."""
        return len(self.rows), len(self.rows[0])

    @property
    def dagger(self):
        """Rows and columns swapped, and every phase reversed."""
        return Matrix(
            (
                [x.conjugate if isinstance(x, Amplitude | Algebraic) else x for x in column]
                for column in zip(*self.rows, strict=True)
            ),
            self.cuts[::-1],
        )

    @property
    def transpose(self):
        """Rows and columns swapped."""
        return Matrix(zip(*self.rows, strict=True), self.cuts[::-1])

    @property
    def trace(self):
        """The sum down the diagonal, which is also the sum of the eigenvalues."""
        return sum(self.rows[i][i] for i in range(len(self.rows)))

    def _with(self, other, combine):
        """Combine two matrices of the same shape
        entry by entry, keeping cuts that fit both.
        """
        if not isinstance(other, Matrix) or other.shape != self.shape:
            raise ChemError("only matrices of the same shape can be added")
        pairs = zip(self.rows, other.rows, strict=True)
        cuts = tuple(cuts_that_fit(a, b) for a, b in zip(self.cuts, other.cuts, strict=True))
        return Matrix(([combine(x, y) for x, y in zip(a, b, strict=True)] for a, b in pairs), cuts)

    def __add__(self, other):
        """The sum, entry by entry."""
        return self._with(other, lambda x, y: x + y)

    def __sub__(self, other):
        """The difference, entry by entry."""
        return self._with(other, lambda x, y: x - y)

    def __neg__(self):
        """Minus every entry."""
        return Matrix(([-x for x in row] for row in self.rows), self.cuts)

    def __mul__(self, number):
        """Every entry times a number."""
        return Matrix(([x * number for x in row] for row in self.rows), self.cuts)

    __rmul__ = __mul__

    def __truediv__(self, number):
        """Every entry divided by a number."""
        return Matrix(([x / number for x in row] for row in self.rows), self.cuts)

    def __matmul__(self, other):
        """The matrix product: each entry is a row
        of this one times a column of the other.
        """
        if self.shape[1] != other.shape[0]:
            raise ChemError(f"cannot multiply shapes {self.shape} and {other.shape}")

        # The parts that this one's columns are made
        # of must fit those of the other's rows.
        cuts_that_fit(self.cuts[1], other.cuts[0])
        columns = tuple(zip(*other.rows, strict=True))
        return Matrix(
            ([_dot(row, column) for column in columns] for row in self.rows),
            (self.cuts[0], other.cuts[1]),
        )


def _dot(row, column):
    """A row times a column: the sum of their
    products, skipping those that are surely zero.
    """
    products = [x * y for x, y in zip(row, column, strict=True) if not (is_zero(x) or is_zero(y))]

    # With every term zero, one product still has the right unit.
    return sum(products) if products else row[0] * column[0]


def identity(size):
    """The matrix that changes nothing."""
    _counting.no_truth_values(size=size)
    return Matrix([exact(int(i == j)) for j in range(size)] for i in range(size))


def diagonal(*entries):
    """A matrix with these numbers down its diagonal and zero elsewhere."""
    return Matrix(
        [x if i == j else 0 * x for j in range(len(entries))] for i, x in enumerate(entries)
    )


def column(*entries):
    """A single column: a state, or a direction."""
    return Matrix([x] for x in entries)


def commutator(a, b):
    """AB - BA: zero if the two can be measured together, or done in either order."""
    return a @ b - b @ a


def anticommutator(a, b):
    """AB + BA."""
    return a @ b + b @ a


def together(a, b):
    """The same operators on two systems side by side (the tensor product).

    The result remembers where the first system ends and the second begins.
    """

    def joined(size, before, other, after):
        """The cuts of the whole along one side.

        They are the first system's cuts, its own size, and
        the second's cuts times that size. Cuts at 1 and at
        the whole size mark nothing, so they are dropped.
        """
        found = {*before, size, *(size * cut for cut in after)}
        return tuple(sorted(found - {1, size * other}))

    # Each entry is one of a times one of b:
    # the rows of b run inside each row of a.
    return Matrix(
        ([x * y for x in row for y in other] for row in a.rows for other in b.rows),
        tuple(
            joined(size, before, other, after)
            for size, before, other, after in zip(a.shape, a.cuts, b.shape, b.cuts, strict=True)
        ),
    )


def _size(x):
    """About how large a number is. The size of a complex one is at most 1.5 times this."""
    parts = (x.re, x.im) if isinstance(x, Amplitude | Algebraic) else (x,)
    return max(abs(middle(quantity("1") * part)) for part in parts)


def _may_be_zero(x):
    """Whether `x` is a number with bounds that reach zero."""
    return isinstance(x, Quantity) and x.least <= 0 <= x.most


def same(a, b):
    """Whether every entry agrees. For exact entries this means that they are equal.

    Two entries that may both be zero say nothing alone about how small their errors should be.
    These may add up to a billionth of the largest entry.
    """
    if a.shape != b.shape:
        return False

    def agree(x, y):
        """Whether two numbers agree; within a billionth
        of the largest entry if both may be 0.
        """
        if _may_be_zero(x) and _may_be_zero(y) and x.error and y.error:
            largest = max(_size(z) for m in (a, b) for row in m.rows for z in row)
            return agrees(x, y, within=largest / 10**9)
        return agrees(x, y)

    def alike(x, y):
        """Whether two entries agree, part by part if either is complex."""
        if isinstance(x, Amplitude | Algebraic) or isinstance(y, Amplitude | Algebraic):
            # Make both complex, so that real and
            # imaginary parts can be compared.
            x, y = x * amplitude(1), y * amplitude(1)
            return agree(x.re, y.re) and agree(x.im, y.im)
        return agree(x, y)

    pairs = zip(a.rows, b.rows, strict=True)
    return all(alike(x, y) for p, q in pairs for x, y in zip(p, q, strict=True))


@law(
    always="A Hermitian matrix is exactly the condition for an operator to be observable.",
    source=(
        "Wilde, From Classical to Quantum Shannon Theory, arXiv:1106.1445 (v8, 2019), "
        "§3.4, Measurement"
    ),
)
def observable(a):
    """Everything that can be measured is a matrix equal to its own dagger."""
    return same(a, a.dagger)


@law(
    always=(
        "A unitary matrix is exactly a square transformation that preserves inner products and "
        "total probability."
    ),
    source=(
        "Wilde, From Classical to Quantum Shannon Theory, arXiv:1106.1445 (v8, 2019), "
        "§3.3, Reversible Evolution"
    ),
)
def unitary(a):
    """Everything that can happen to an isolated system keeps the chances adding up to 1.

    Such a matrix is square. One that is not would lose states, or make some up.
    """
    rows, columns = a.shape
    return rows == columns and same(a @ a.dagger, identity(rows))


def _must_be_observable(a):
    """Refuse a matrix that is not equal to its own dagger."""
    if not observable(a):
        raise ChemError(
            "only a matrix equal to its own dagger can be measured, "
            f"and this one of shape {a.shape} is not"
        )


def average(a, state):
    """The average result of measuring `a` in a state, written as a column.

    For a state whose chances add up to less or more than 1, such as a beam that a filter
    has weakened, the result is that many times the average. Divide by the sum to undo it.
    """
    _must_be_observable(a)

    # The average is the state's dagger, times
    # a, times the state: <state| a |state>.
    ((found,),) = (state.dagger @ a @ state).rows
    return found.re if isinstance(found, Amplitude | Algebraic) else found


def is_eigenstate(a, state, value):
    """Whether measuring `a` in this state is sure to give this value."""
    return same(a @ state, state * value)


def ground_energy_polynomial(real, imaginary=None):
    """Certify the least energy of a finite Hermitian Hamiltonian by its characteristic polynomial.

    Pass square tables of exact rational real and imaginary parts. Omit the imaginary part
    for a real symmetric Hamiltonian. The coefficients come highest power first. The root
    meant is the least real root, even when it is irrational or repeated. Every Rayleigh
    quotient is at least this root, with equality precisely in its eigenspace.
    """
    return _ground_energy_polynomial(real, imaginary)


def levels_below(a, value):
    """How many eigenvalues of an observable lie below a value.

    Take the value off the diagonal and eliminate row by row. By Sylvester's law of inertia,
    there is one negative pivot for each eigenvalue below it.
    """
    _must_be_observable(a)
    count = _negative_pivots(a, value)
    if count is None:
        raise ChemError("this value makes a pivot vanish; ask about one slightly different")
    return count


def _negative_pivots(a, value):
    """The same without checking the matrix, or `None` if a pivot is zero or may be."""
    # Take the value off the diagonal, then eliminate below each pivot in turn.
    rows = [list(row) for row in (a - identity(a.shape[0]) * value).rows]
    negative = 0
    for k, pivot_row in enumerate(rows):
        pivot = pivot_row[k].re if isinstance(pivot_row[k], Amplitude) else pivot_row[k]

        # A pivot that is zero, or whose bounds
        # reach zero, has no sign to count.
        if is_zero(pivot) or (isinstance(pivot, Quantity) and pivot.least <= 0 <= pivot.most):
            return None
        negative += pivot < 0

        # Take a multiple of the pivot row from
        # each row below it, to clear its column.
        for row in rows[k + 1 :]:
            if not is_zero(row[k]):
                factor = row[k] / pivot
                for j in range(k + 1, len(rows)):
                    if not is_zero(pivot_row[j]):
                        row[j] = row[j] - factor * pivot_row[j]
    return negative


def _parted(a, low, high):
    """A value about halfway, and how many eigenvalues lie below it.

    A pivot vanishes where some upper left corner of the matrix has an eigenvalue. A matrix of n
    rows has at most n (n + 1) / 2 such values, so one more place than that is always enough.
    """
    rows = a.shape[0]
    for k in range(rows * (rows + 1) // 2 + 1):
        # Try the middle first, then k / (2k + 1) of
        # the way, which nears the middle as k grows.
        value = low + (high - low) * (exact(k) / (2 * k + 1) if k else exact("1/2"))
        count = _negative_pivots(a, value)
        if count is not None:
            return value, count
    raise ChemError("the errors of this matrix are too large to find its eigenvalues this closely")


def eigenvalue(a, index, low, high, halvings=40):
    """An eigenvalue of an observable, counting from 0 for the lowest, with its bounds.

    It must lie between `low` and `high`. Each step about halves the range, and is certain.
    """
    _counting.no_truth_values(index=index, halvings=halvings)
    if levels_below(a, low) > index or levels_below(a, high) <= index:
        raise ChemError("that eigenvalue is not between these two values")
    for _ in range(halvings):
        middle, count = _parted(a, low, high)
        if count > index:
            high = middle
        else:
            low = middle

    # The eigenvalue is somewhere in the last range:
    # its middle, give or take half its width.
    return (low + high) / 2 + (high - low) / 2 * Quantity.bounded(exact(0), (0,) * 7, exact(1))


# The imaginary unit, i.
_i = amplitude(0, 1)

# The Pauli matrices. Half of each is a component of the spin of an electron, in units of hbar.
pauli_x = Matrix([[0, 1], [1, 0]]) * amplitude(1)
pauli_y = Matrix([[0 * _i, -_i], [_i, 0 * _i]])
pauli_z = Matrix([[1, 0], [0, -1]]) * amplitude(1)
pauli = (pauli_x, pauli_y, pauli_z)


@theorem
def the_pauli_matrices_are_observables_with_values_one_and_minus_one():
    """Each Pauli matrix can be measured, is unitary,
    squares to 1, and has eigenvalues -1 and 1.

    So the spin of an electron, measured along
    any axis, gives only +hbar/2 or -hbar/2.
    """
    one = identity(2)
    return all(observable(s) and unitary(s) and same(s @ s, one) for s in pauli) and all(
        # One eigenvalue lies just around -1 and one
        # just around 1, and none anywhere else.
        levels_below(s, exact("-1.01")) == 0
        and levels_below(s, exact("-0.99")) == 1
        and levels_below(s, exact("0.99")) == 1
        and levels_below(s, exact("1.01")) == 2
        for s in pauli
    )


@theorem
def spins_along_two_axes_do_not_commute():
    """Their commutator is the spin along the third axis: [x, y] = 2i z, and so on around."""
    x, y, z = pauli
    return all(
        same(commutator(a, b), c * (2 * _i)) for a, b, c in ((x, y, z), (y, z, x), (z, x, y))
    ) and not any(same(a @ b, b @ a) for a, b in ((x, y), (y, z), (z, x)))


@theorem
def different_pauli_matrices_anticommute():
    """Any two different Pauli matrices anticommute: AB = -BA."""
    x, y, z = pauli
    nothing = identity(2) * 0
    return all(same(anticommutator(a, b), nothing) for a, b in ((x, y), (y, z), (z, x)))


@theorem
def eigenvalues_are_found_within_bounds():
    """The eigenvalues of this matrix are the golden ratio and 1 minus it."""
    golden = eigenvalue(Matrix([[1, 1], [1, 0]]), 1, exact("1.1"), exact(2))
    return agrees(golden, (1 + sqrt(5)) / 2) and abs(golden - (1 + sqrt(5)) / 2) < exact("1e-11")


@theorem
def roots_are_exact():
    """The root of 2 times itself is 2, and not only close to it."""
    tried = [exact(x) for x in ("0", "1", "2", "1/2", "3", "5/7", "12", "2/9", "30")]
    return all(root(x) ** 2 == x and agrees(root(x), sqrt(x)) for x in tried) and (
        # best_root is exact when that is quick, and
        # gives a bound otherwise, as for the prime 1009.
        best_root(1 / 2) == root(1 / 2)
        and agrees(best_root(exact(1009)) ** 2, 1009)
        and agrees(best_root(root(2)) ** 4, 2)
    )


@theorem
def exact_matrices_need_no_agreement():
    """A state halfway between up and sideways is an eigenstate of the mean of z and x."""
    halfway = (pauli_z + pauli_x) * root(1 / 2)

    # The amplitudes cos(pi/8) and sin(pi/8), read off a sixteenth of a turn.
    state = column((turn(1 / 16)).re, (turn(1 / 16)).im)
    return (halfway @ state - state).rows == column(0, 0).rows and unitary(halfway)


@theorem
def the_trace_does_not_depend_on_the_order():
    """The trace of AB equals that of BA,
    although AB and BA are different matrices.
    """
    a, b = Matrix([[1, 2], [3, 4]]), Matrix([[0, 5], [6, 7]])
    return (a @ b).trace == (b @ a).trace == 5 * 3 + 2 * 6 + 4 * 7


@theorem
def a_definite_state_gives_a_definite_value():
    """A state with a sure value is an eigenstate,
    and in another state the value is not sure.

    Up is sure to give 1 for z, and sideways for x. Sideways
    gives 1 and -1 for z equally often, so its average is 0.
    """
    up, sideways = column(exact(1), exact(0)), column(1 / sqrt(2), 1 / sqrt(2))
    return (
        is_eigenstate(pauli_z, up, 1)
        and is_eigenstate(pauli_x, sideways, 1)
        and not is_eigenstate(pauli_z, sideways, 1)
        and agrees(average(pauli_z, sideways), 0)
    )


@theorem
def operators_on_different_particles_commute():
    """Operators on different particles commute,
    even X and Y, which do not on one particle.
    """
    one = identity(2)
    first, second = together(pauli_x, one), together(one, pauli_y)
    return same(commutator(first, second), together(one, one) * 0)


@theorem
def not_every_matrix_is_allowed():
    """A raising matrix is neither observable nor
    unitary, and a single row is not unitary.
    """
    raising = Matrix([[0, 1], [0, 0]])
    one_row = Matrix([[1, 0]])  # Times its own dagger it is 1, but it forgets the second state.
    return not observable(raising) and not unitary(raising) and not unitary(one_row)
