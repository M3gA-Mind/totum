"""Exact polynomials with rational coefficients, and the linear programs that search for proofs.

A polynomial maps each product of powers to its coefficient. The names in it are whole numbers, and
what those stand for is the business of `totum.prover.core`.
"""

import sys
from array import array
from collections.abc import Mapping
from dataclasses import dataclass, replace
from fractions import Fraction
from functools import partial
from itertools import compress
from math import gcd, lcm
from operator import lt

Monomial = tuple[tuple[int, int], ...]
"""The power of each name, in the order of the names. No power is zero."""

Polynomial = Mapping[Monomial, Fraction]
ONE: Monomial = ()


def constant(number: Fraction | int) -> Polynomial:
    """A polynomial that is one number."""
    return {ONE: Fraction(number)} if number else {}


def times(a: Monomial, b: Monomial) -> Monomial:
    """The product of two products of powers."""
    powers = dict(a)
    for name, power in b:
        powers[name] = powers.get(name, 0) + power
    return tuple(sorted(powers.items()))


def over(a: Monomial, b: Monomial) -> Monomial | None:
    """`a` divided by `b`, or `None` if that leaves a power below zero."""
    powers = dict(a)
    for name, power in b:
        powers[name] = powers.get(name, 0) - power
    if any(power < 0 for power in powers.values()):
        return None
    return tuple(sorted((name, power) for name, power in powers.items() if power))


def take_out(a: Monomial, part: Monomial) -> Monomial:
    """`a` divided by a part that it is known to have."""
    rest = over(a, part)
    if rest is None:
        raise ArithmeticError(f"{part} is not a part of {a}")
    return rest


def add(a: Polynomial, b: Polynomial, scale: Fraction | int = 1) -> Polynomial:
    """`a + scale * b`."""
    total = dict(a)
    for monomial, number in b.items():
        found = total.get(monomial, Fraction(0)) + scale * number
        if found:
            total[monomial] = found
        else:
            total.pop(monomial, None)
    return total


def divided(a: Polynomial, by: Polynomial) -> tuple[Polynomial, Polynomial]:
    """What `a` is in terms of `by`: `a = first * by + second`.

    No term of the second can be divided by the largest term of `by`, in the order of a dictionary.
    """
    names = sorted({name for part in (a, by) for monomial in part for name, _ in monomial})

    def size(monomial: Monomial) -> tuple[int, ...]:
        powers = dict(monomial)
        return tuple(powers.get(name, 0) for name in names)

    largest = max(by, key=size)
    first: Polynomial = {}
    second: Polynomial = {}
    while a:
        top = max(a, key=size)
        share = over(top, largest)
        if share is None:
            second = add(second, {top: a[top]})
            a = add(a, {top: a[top]}, -1)
            continue
        number = a[top] / by[largest]
        first = add(first, {share: number})
        a = add(a, {times(share, monomial): number * n for monomial, n in by.items()}, -1)
    return first, second


def solve_nonnegative(
    columns: list[Polynomial], target: Polynomial, preferred: list[bool]
) -> list[Fraction] | None:
    """Numbers, none below zero, with which the columns add up to the target, or `None`.

    If it can, it gives a share to a `preferred` column. This is the simplex method, with the rule
    of Bland, which never goes in circles. Nobody has to trust it: whoever asks can add up the
    columns.

    Each row of the table is kept in whole numbers: it is the row of the textbook, times a number
    above zero that nobody needs to know. So no fraction is brought to its lowest terms on the way.
    `gains` says how much the total would gain by each column, and is kept up to date like a row.
    """
    rows = sorted(set(target).union(*columns))
    if set(target) - set().union(*columns):
        return None
    width = len(columns)
    offset = _offset(width + 1)
    table: list[_Row] = []
    total = [Fraction(0)] * (width + 1)
    for row in rows:
        goal = target.get(row, Fraction(0))
        sign = -1 if goal < 0 else 1
        exact = [sign * column.get(row, Fraction(0)) for column in columns] + [sign * goal]
        total = [sum_ + number for sum_, number in zip(total, exact, strict=True)]
        table.append(_row(_whole(exact), offset))
    # Each row starts with a column of its own, which is not written down. Those have to go.
    basis = [width + i for i in range(len(rows))]
    gains = _row(_whole(total), offset)

    def pivot(at: int, entering: int) -> None:
        nonlocal gains
        # The row is taken out of many lines, so its bound is made as small as it can be first.
        row = table[at] = replace(table[at], bound=_largest(table[at].numbers))
        share = row.numbers[entering]
        for i, line in enumerate(table):
            by = line.numbers[entering]
            if i != at and by:
                table[i] = _without(line, row, share, by, offset)
        if gains.numbers[entering]:
            gains = _without(gains, row, share, gains.numbers[entering], offset)
        basis[at] = entering

    def improve() -> None:
        """Raise the total gain as far as it goes."""
        while True:
            # The first column that gains, in order: the rule of Bland.
            entering = next(compress(range(width), map(_above_zero, gains.numbers)), None)
            if entering is None:
                return
            at = -1
            for i, row in enumerate(table):
                line = row.numbers
                if line[entering] <= 0:
                    continue
                if at >= 0:
                    # The row gives way first for which line[-1] / line[entering] is the least.
                    best = table[at].numbers
                    here, there = line[-1] * best[entering], best[-1] * line[entering]
                    if here > there or (here == there and basis[i] > basis[at]):
                        continue
                at = i
            if at < 0:
                return
            pivot(at, entering)

    improve()
    if any(b >= width and left.numbers[-1] for b, left in zip(basis, table, strict=True)):
        return None
    gains = _row([0] * (width + 1), offset)
    for i in range(len(basis)):
        if basis[i] >= width:
            line = table[i].numbers
            entering = next((j for j in range(width) if line[j] and j not in basis), None)
            if entering is not None:
                if line[entering] < 0:  # The row says that nothing is nothing, either way.
                    table[i] = _negated(table[i])
                pivot(i, entering)
    kept = [i for i, b in enumerate(basis) if b < width]  # The rest say that nothing is nothing.
    table[:], basis[:] = [table[i] for i in kept], [basis[i] for i in kept]
    if any(preferred):
        wanted = [Fraction(int(p)) for p in preferred] + [Fraction(0)]
        for b, kept_row in zip(basis, table, strict=True):
            if preferred[b]:
                line = kept_row.numbers
                wanted = [w - Fraction(x, line[b]) for w, x in zip(wanted, line, strict=True)]
        gains = _row(_whole(wanted), offset)
        improve()
    found = [Fraction(0)] * width
    for b, kept_row in zip(basis, table, strict=True):
        found[b] = Fraction(kept_row.numbers[-1], kept_row.numbers[b])
    return found


_above_zero = partial(lt, 0)
"""Whether a number is above zero."""


def _whole(line: list[Fraction]) -> list[int]:
    """The same row times a number above zero, in whole numbers with no common factor."""
    by = lcm(*(number.denominator for number in line))
    return _lowest([number.numerator * (by // number.denominator) for number in line])


def _lowest(line: list[int]) -> list[int]:
    """The same row with no common factor, so the one row of whole numbers that it stands for."""
    shared = gcd(*line)
    return [number // shared for number in line] if shared > 1 else line


# Most of the time goes into taking one row of the table out of another, entry by entry. So a row
# is also kept as one long whole number, in which each entry has a slot of `_SLOT` bits: the row is
# the sum of each entry times its own power of two. Taking one row out of another is then two
# products and a difference of whole numbers, which Python works out in C, and not a step of Python
# for each entry. The entries are read back all at once, through an `array`. This is exact while no
# entry is `_HALF` or further from zero, so each row carries a bound to show that it is not.
_SLOT = 8 * array("q").itemsize
_HALF = 1 << (_SLOT - 1)


@dataclass(frozen=True, slots=True)
class _Row:
    """A row of the table in whole numbers with no common factor.

    `packed` is the same row as one whole number, or `None` if an entry does not fit in a slot.
    No entry is further from zero than `bound`.
    """

    numbers: list[int]
    packed: int | None
    bound: int


def _largest(numbers: list[int]) -> int:
    """How far from zero the entry furthest from it is."""
    return max(max(numbers), -min(numbers))


def _offset(size: int) -> int:
    """`_HALF` in each of `size` slots."""
    return int.from_bytes(_HALF.to_bytes(_SLOT // 8, sys.byteorder) * size, sys.byteorder)


def _row(numbers: list[int], offset: int) -> _Row:
    """A row of whole numbers with no common factor, packed if every entry fits in a slot."""
    bound = _largest(numbers)
    if bound >= _HALF:
        return _Row(numbers, None, bound)
    # Each slot holds its entry in two's complement. With the top bit turned over, it holds the
    # entry plus `_HALF` instead, which is between 0 and `2 * _HALF`, so slots do not overlap.
    raised = int.from_bytes(array("q", numbers).tobytes(), sys.byteorder) ^ offset
    return _Row(numbers, raised - offset, bound)


def _unpacked(packed: int, offset: int, size: int) -> list[int]:
    """The entries of a packed row, each of which is less than `_HALF` from zero."""
    raised = (packed + offset) ^ offset  # The way back from `_row`.
    return array("q", raised.to_bytes(size * _SLOT // 8, sys.byteorder)).tolist()


def _negated(row: _Row) -> _Row:
    """The row times minus one."""
    packed = None if row.packed is None else -row.packed
    return _Row([-number for number in row.numbers], packed, row.bound)


def _without(line: _Row, row: _Row, share: int, by: int, offset: int) -> _Row:
    """The line with as much of the row taken out as leaves nothing of it in one column.

    `share` is the entry of the row in that column, which is above zero, and `by` is that of the
    line. The answer is `share * line - by * row`, which still stands for the same line, with no
    common factor. What `share` and `by` have in common divides every entry, so it is taken out of
    them first. No entry is further from zero than `share * line.bound + |by| * row.bound`, so if
    that is below `_HALF`, the packed rows give the answer. A bound grows looser as rows are taken
    out of each other, so when it is too large, the true one is worked out before giving up.
    """
    shared = gcd(share, by)
    if shared > 1:
        share, by = share // shared, by // shared
    bound = share * line.bound + abs(by) * row.bound
    if bound >= _HALF:
        bound = share * _largest(line.numbers) + abs(by) * row.bound
    if bound >= _HALF or line.packed is None or row.packed is None:
        numbers = [share * x - by * y for x, y in zip(line.numbers, row.numbers, strict=True)]
        return _row(_lowest(numbers), offset)
    packed = (line.packed if share == 1 else share * line.packed) - by * row.packed
    size = len(line.numbers)
    numbers = _unpacked(packed, offset, size)
    common = gcd(*numbers)
    if common > 1:
        # Each entry is a multiple of `common`, so the packed row is too, slot by slot.
        packed //= common
        numbers = _unpacked(packed, offset, size)
        bound //= common
    return _Row(numbers, packed, bound)
